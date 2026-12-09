//! Division of long dividends by a constant divisor, using a divisor-sized reciprocal.
//!
//! A [`ConstLargeDivisor`][crate::div_const::ConstLargeDivisor] may store `dinv`, the low
//! `n` words of `floor(B² / (d + 1))`, where `d` is the normalized divisor (`n` words, top
//! bit set) and `B = 2^(WORD_BITS·n)` is the base of its representation. Up to rounding,
//! `dinv ≈ B²/(d+1) − B`, so for a `(2n)`-word window `x = H·B + L` the estimate
//!
//! ```text
//! q̂ = H + floor(dinv·H / B)  ≤  floor(x/(d+1))  ≤  floor(x/d)
//! ```
//!
//! never over-shoots the block quotient and misses it by only a handful of units, which
//! conditional subtractions of `d` recover exactly. A dividend at least twice as long as
//! the divisor is thus reduced one `n`-word block at a time, each block costing one
//! high-half product (of `dinv` with the window's high half) and one full product `q̂·d`,
//! instead of a divide-and-conquer recursion of about twice the cost.

use crate::{
    add,
    arch::word::Word,
    buffer::Buffer,
    cmp, div,
    helper_macros::debug_assert_zero,
    high::{memory_requirement_up_to as mul_high_memory_up_to, mul_high_into},
    math::FastDivideNormalized2,
    memory::{self, Memory, MemoryAllocation},
    mul, shift, Sign,
};
use alloc::{alloc::Layout, boxed::Box};

/// Whether the block kernel applies to a division of `lhs_len` words by a divisor of
/// `rhs_len` words: the dividend must span at least two full blocks, so that the per-block
/// saving outweighs the plain divide-and-conquer recursion.
#[inline]
pub(crate) fn is_applicable(lhs_len: usize, rhs_len: usize) -> bool {
    lhs_len >= 2 * rhs_len
}

/// Compute the low `n` words of `floor(B² / (divisor + 1))`, where `B = 2^(WORD_BITS·n)`
/// and `divisor` is normalized (`n` words, top bit set).
///
/// The result is the multiplier for the block quotient estimates described in the module
/// documentation. It costs one ordinary `(2n+1)`-word by `(n+1)`-word division.
pub(crate) fn compute_preinverse(normalized_divisor: &[Word]) -> Box<[Word]> {
    let n = normalized_divisor.len();
    debug_assert!(n >= 2 && normalized_divisor.last().unwrap().leading_zeros() == 0);

    // numerator = B², one bit above the 2n-word buffer
    let mut numerator = Buffer::allocate_exact(2 * n + 1);
    numerator.push_zeros(2 * n + 1);
    numerator[2 * n] = 1;

    // denominator = divisor + 1; a word is added only when divisor = B − 1, where the
    // sum is B itself
    let mut denominator = Buffer::from(normalized_divisor);
    if add::add_one_in_place(&mut denominator) {
        denominator.push(1);
    }
    let denominator_len = denominator.len();

    // normalize the denominator and align the numerator to it; the shift can never push
    // the numerator's top bit out of the buffer
    let (shift, fast_div_top) = div::normalize(&mut denominator);
    debug_assert_zero!(shift::shl_in_place(&mut numerator, shift));

    let mut allocation = MemoryAllocation::new(div::memory_requirement_exact(2 * n + 1, n + 1));
    // The quotient is floor(B² / (divisor + 1)) < 2B, so it needs at most one word beyond
    // the low n words. Dropping that word is exactly the `mod B` in the definition.
    let _overflow =
        div::div_rem_in_place(&mut numerator, &denominator, fast_div_top, &mut allocation.memory());

    Box::from(&numerator[denominator_len..denominator_len + n])
}

/// Memory requirement for [`div_rem_in_place`] on a dividend of `lhs_len` words.
pub(crate) fn memory_requirement_exact(lhs_len: usize, rhs_len: usize) -> Layout {
    debug_assert!(is_applicable(lhs_len, rhs_len));
    // One (rhs_len+3)-word accumulator for the quotient estimate (doubling as the
    // high-half product window), then the scratch of the two multiplication kernels,
    // which run in sequence and can reuse the same region.
    let block_memory = memory::add_layout(
        memory::array_layout::<Word>(rhs_len + 3),
        memory::max_layout(
            mul_high_memory_up_to(rhs_len),
            mul::memory_requirement_exact(2 * rhs_len, rhs_len),
        ),
    );
    // After the full blocks are consumed, `tail_len = rhs_len + (lhs_len % rhs_len)` words
    // remain; the tail division runs after the block loop and reuses the same scratch space.
    let tail_len = rhs_len + (lhs_len % rhs_len);
    if tail_len > rhs_len {
        memory::max_layout(block_memory, div::memory_requirement_exact(tail_len, rhs_len))
    } else {
        block_memory
    }
}

/// Divide the shifted `lhs` by the normalized `rhs` using the divisor-sized reciprocal.
///
/// Afterwards `lhs = [lhs % rhs, lhs / rhs]`. `preinv` must be [`compute_preinverse`] of
/// `rhs`, `rhs` must be normalized and `lhs` must hold at least two blocks
/// ([`is_applicable`]). The caller is responsible for shifting `lhs` (see
/// [`div_rem_unshifted_in_place`]).
///
/// Returns carry in the quotient. It is at most 1 because rhs is normalized.
#[must_use]
pub(crate) fn div_rem_in_place(
    lhs: &mut [Word],
    rhs: &[Word],
    preinv: &[Word],
    fast_div_rhs_top: FastDivideNormalized2,
    memory: &mut Memory,
) -> bool {
    let n = rhs.len();
    debug_assert!(n >= 2 && rhs.last().unwrap().leading_zeros() == 0);
    debug_assert!(preinv.len() == n && is_applicable(lhs.len(), n));

    let mut overflow = false;
    let lhs_len = lhs.len();
    let mut m = lhs_len;
    {
        // Scratch: the high `n` words (`[2..n+2]`) hold the block quotient estimate, first as
        // the high half of `dinv * H`, then as the estimate itself; `[0..2]` and `[n+2]` are
        // the error guard columns of the high-half product.
        let (product, mut memory) = memory.allocate_slice_fill::<Word>(n + 3, 0);

        while m >= 2 * n {
            let window = &mut lhs[m - 2 * n..m];

            // Estimate the block quotient q = H + high-half(dinv * H). Every window but the
            // first has H below the divisor (the previous remainder), so the estimate cannot
            // exceed one block there; on the first window an overflow becomes the top
            // quotient word.
            product.fill(0);
            let _sticky = mul_high_into(product, preinv, &window[n..], &mut memory);
            let mut carry = add::add_same_len_in_place(&mut product[2..n + 2], &window[n..]);
            debug_assert!(!carry || m == lhs_len);

            // Subtract the estimated product. The estimate never over-shoots the quotient, so
            // the remainder stays non-negative; a carried estimate contributes its top block.
            let rem_carry =
                mul::add_signed_mul(window, Sign::Negative, &product[2..n + 2], rhs, &mut memory);
            debug_assert_zero!(rem_carry);
            if carry {
                let underflow = add::sub_in_place(&mut window[n..], rhs);
                debug_assert!(!underflow);
            }

            // Recover the exact quotient: while the remainder exceeds one block, subtract rhs
            // and count up; then at most one more subtraction brings it below rhs. Counting up
            // may carry out of the estimate's words on the first window, where the block
            // quotient can reach two blocks; the carried unit is kept in `carry`.
            while window[n..].iter().any(|&word| word != 0) {
                let underflow = add::sub_in_place(window, rhs);
                debug_assert!(!underflow);
                if add::add_one_in_place(&mut product[2..n + 2]) {
                    debug_assert!(!carry, "block quotient must stay below two blocks");
                    carry = true;
                }
            }
            if cmp::cmp_same_len(&window[..n], rhs).is_ge() {
                let underflow = add::sub_same_len_in_place(&mut window[..n], rhs);
                debug_assert!(!underflow);
                if add::add_one_in_place(&mut product[2..n + 2]) {
                    debug_assert!(!carry, "block quotient must stay below two blocks");
                    carry = true;
                }
            }

            // The exact quotient block replaces the consumed high half of the window.
            window[n..].copy_from_slice(&product[2..n + 2]);
            if carry {
                debug_assert!(m == lhs.len());
                overflow = true;
            }
            m -= n;
        }
    }
    debug_assert_eq!(m, n + (lhs_len % n));
    // At least one block was processed (`is_applicable`), so the top `n` words of `lhs[..m]`
    // hold the previous remainder (< rhs). When `m == n` nothing is left to divide; otherwise
    // `m` is in `(n, 2n)` and `div::div_rem_in_place` dispatches the tail (divide-and-conquer
    // for long tails, schoolbook for short ones).
    if m > n {
        let tail_overflow = div::div_rem_in_place(&mut lhs[..m], rhs, fast_div_rhs_top, memory);
        debug_assert!(!tail_overflow);
    }
    overflow
}

/// Divide the unshifted `lhs` by the normalized `rhs` using the divisor-sized reciprocal.
///
/// Shifts `lhs` first and consumes the possible top carry word, so that afterwards
/// `lhs = [lhs % rhs, lhs / rhs]` for the normalized divisor; shift the bottom words back
/// down by the normalization shift to recover the true remainder.
///
/// Returns the carry in the quotient (as a word, to be pushed as an extra quotient word).
pub(crate) fn div_rem_unshifted_in_place(
    lhs: &mut [Word],
    rhs: &[Word],
    shift: u32,
    preinv: &[Word],
    fast_div_rhs_top: FastDivideNormalized2,
    memory: &mut Memory,
) -> Word {
    // prerequisite: let (shift, fast_div_rhs_top) = normalize(rhs);
    let lhs_carry = shift::shl_in_place(lhs, shift);
    let mut q_top = if lhs_carry > 0 {
        div::div_rem_highest_word(lhs_carry, lhs, rhs, fast_div_rhs_top)
    } else {
        0
    };
    q_top += div_rem_in_place(lhs, rhs, preinv, fast_div_rhs_top, memory) as Word;
    q_top
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        primitive::{WORD_BITS, WORD_BITS_USIZE},
        test_utils::pattern_words,
        ubig::UBig,
    };
    use alloc::vec;
    use alloc::vec::Vec;

    /// Normalized divisor patterns: a carry-rich fixed pattern, the largest divisor
    /// (B − 1, whose preinverse is 0), the smallest normalized divisor (B/2), and a
    /// pattern close to B/2.
    fn divisor_cases(n: usize) -> Vec<Vec<Word>> {
        let mut cases = vec![
            pattern_words(n, 0x0123_4567_89ab_cdef),
            vec![Word::MAX; n],
            {
                let mut one_below = vec![Word::MAX; n];
                one_below[0] -= 1;
                one_below
            },
            {
                let mut half = vec![0 as Word; n];
                half[n - 1] = 1 << (WORD_BITS - 1);
                half
            },
            pattern_words(n, 0x8000_0000_0000_0001),
            {
                let mut top_one = vec![0 as Word; n];
                top_one[n - 1] = 1;
                top_one
            },
        ];
        // normalize everything the same way the divisor constructor does
        for case in &mut cases {
            let sh = case.last().unwrap().leading_zeros();
            debug_assert_zero!(shift::shl_in_place(case, sh));
        }
        cases
    }

    /// Dividend patterns of exactly `m` words: all ones (maximal carries), a fixed
    /// pattern, a multiple of the divisor with remainder d−1, and an exact multiple.
    fn dividend_cases(m: usize, d: &[Word]) -> Vec<Vec<Word>> {
        let d_ubig = UBig::from_words(d);
        let mut cases = vec![vec![Word::MAX; m], pattern_words(m, 0xfedc_ba98_7654_3211)];
        for rem in [1u8, 0u8] {
            let quotient = UBig::from_words(&pattern_words(m - d.len(), 0x1111_2222_3333_4445));
            let x = &quotient * &d_ubig + (&d_ubig - rem);
            let mut words = x.as_words().to_vec();
            words.resize(m, 0);
            cases.push(words);
        }
        cases
    }

    /// Run the block kernel through the unshifted wrapper and check the result against
    /// plain UBig division.
    fn check_block_division(d_words: &[Word], x_words: &[Word]) {
        let mut d_buf = Buffer::from(d_words);
        let (shift, fast_div_top) = div::normalize(&mut d_buf);
        let preinv = compute_preinverse(d_words);
        assert!(is_applicable(x_words.len(), d_words.len()));

        let mut lhs = Buffer::from(x_words);
        let mut allocation =
            MemoryAllocation::new(memory_requirement_exact(lhs.len(), d_words.len()));
        let q_top = div_rem_unshifted_in_place(
            &mut lhs,
            d_words,
            shift,
            &preinv,
            fast_div_top,
            &mut allocation.memory(),
        );

        let n = d_words.len();
        let mut q = Buffer::from(&lhs[n..]);
        q.push_resizing(q_top);
        let q_ubig = UBig::from_words(&q);
        let mut r = Buffer::from(&lhs[..n]);
        debug_assert_zero!(shift::shr_in_place(&mut r, shift));
        let r_ubig = UBig::from_words(&r);

        let x = UBig::from_words(x_words);
        let d = UBig::from_words(d_words);
        assert_eq!(&q_ubig * &d + &r_ubig, x, "x={x:?} d={d:?}");
        assert!(r_ubig < d, "x={x:?} d={d:?}");
        assert_eq!(q_ubig, &x / &d, "x={x:?} d={d:?}");
        assert_eq!(r_ubig, &x % &d, "x={x:?} d={d:?}");
    }

    #[test]
    fn test_preinverse_matches_definition() {
        for n in [3usize, 4, 8, 9, 13, 16, 32, 64, 100] {
            for d in divisor_cases(n) {
                let dinv = compute_preinverse(&d);
                let d_ubig = UBig::from_words(&d);
                let b = UBig::ONE << (n * WORD_BITS_USIZE);
                let expected = &(&b * &b) / (&d_ubig + 1u8) % &b;
                assert_eq!(UBig::from_words(&dinv), expected, "d={d:?} n={n}");
            }
        }
    }

    #[test]
    fn test_block_division_matches_reference() {
        for n in [3usize, 4, 8, 16] {
            for d in divisor_cases(n) {
                let preinv = compute_preinverse(&d);
                assert_eq!(preinv.len(), n);
                for m in [2 * n, 2 * n + 1, 3 * n - 1, 3 * n, 4 * n] {
                    for x in dividend_cases(m, &d) {
                        check_block_division(&d, &x);
                    }
                }
            }
        }
    }

    #[test]
    fn test_block_division_above_thresholds() {
        // Shapes above the schoolbook thresholds, exercising the recursive high-half
        // product, the full multiplication dispatch, and the divide-and-conquer tail path
        // (when m = 3n - 1 leaves n - 1 quotient words for the tail).
        for n in [33usize, 40, 100] {
            for d in divisor_cases(n) {
                for m in [2 * n, 2 * n + 3, 3 * n - 1, 7 * n] {
                    for x in dividend_cases(m, &d) {
                        check_block_division(&d, &x);
                    }
                }
            }
        }
    }

    #[test]
    fn test_is_applicable_bounds() {
        assert!(!is_applicable(0, 3));
        assert!(!is_applicable(5, 3));
        assert!(!is_applicable(2 * 3 - 1, 3));
        assert!(is_applicable(2 * 3, 3));
        assert!(is_applicable(1000, 3));
    }
}
