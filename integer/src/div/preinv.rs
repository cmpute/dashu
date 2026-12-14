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
    high::{
        memory_requirement_up_to_prepared, mul_high_into, mul_low_into,
        mul_low_memory_exact_prepared,
    },
    math::FastDivideNormalized2,
    memory::{self, Memory, MemoryAllocation},
    mul::ss,
    shift,
};
use alloc::{alloc::Layout, boxed::Box};

/// Whether the block kernel applies to a division of `lhs_len` words by a divisor of
/// `rhs_len` words: the dividend must span at least two full blocks, so that the per-block
/// saving outweighs the plain divide-and-conquer recursion.
#[inline]
pub(crate) fn is_applicable(lhs_len: usize, rhs_len: usize) -> bool {
    lhs_len >= 2 * rhs_len
}

/// Per-call views over the packed spectra of the block kernel's two fixed
/// multipliers — the divisor (`d`, the residual step) and the reciprocal's top
/// words (`dinv`, the estimate step). Owned by the constants' keeper (the
/// `ConstDivisor`) and lent here as views, so no reduction pays their
/// transforms; both `None` runs the per-block products with their own
/// transforms.
pub(crate) struct PreparedMultipliers<'a> {
    pub(crate) d: Option<ss::PreparedOperand<'a>>,
    pub(crate) dinv: Option<ss::PreparedOperand<'a>>,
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
    // high-half product window) and one (rhs_len+1)-word buffer for the exact
    // residual, then the scratch of the two multiplication kernels, which run in
    // sequence and can reuse the same region. Both may run against a prepared
    // spectrum of their fixed multiplier (see [`PreparedMultipliers`]), so they
    // are budgeted for that case.
    let block_memory = memory::add_layout(
        memory::array_layout::<Word>(2 * rhs_len + 4),
        memory::max_layout(
            memory_requirement_up_to_prepared(rhs_len),
            mul_low_memory_exact_prepared(rhs_len + 1, rhs_len, rhs_len + 1),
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
    multipliers: &PreparedMultipliers<'_>,
    memory: &mut Memory,
) -> bool {
    let n = rhs.len();
    debug_assert!(n >= 2 && rhs.last().unwrap().leading_zeros() == 0);
    debug_assert!(preinv.len() == n && is_applicable(lhs.len(), n));

    let mut overflow = false;
    let lhs_len = lhs.len();
    let mut m = lhs_len;
    {
        // The fixed multipliers of the two per-block products — the divisor (step 2)
        // and the reciprocal's high words (step 1's exact block) — arrive
        // pre-transformed from the caller: the owner of the constants (the
        // `ConstDivisor`) packs their spectra once and lends a per-call view here,
        // so no reduction pays their transforms. Callers without packed spectra
        // (`None`s, e.g. tests at word widths without transform kernels) run the
        // per-block products with their own transforms.

        // Scratch: `[0..n+3]` is the high-half product frame of the estimate step, whose
        // window `[2..n+2]` then holds the block quotient estimate (`[n+2]` its carry
        // word, making the estimate an `(n+1)`-word number); `[n+3..2n+4]` holds the
        // exact residual `e = x − q̂·d` as an `(n+1)`-word value.
        let (scratch, mut memory) = memory.allocate_slice_fill::<Word>(2 * n + 4, 0);
        let (frame, e) = scratch.split_at_mut(n + 3);
        let e = &mut e[..n + 1];

        while m >= 2 * n {
            let window = &mut lhs[m - 2 * n..m];

            // Estimate the block quotient q = H + high-half(dinv * H). Every window but the
            // first has H below the divisor (the previous remainder), so the estimate cannot
            // exceed one block there; on the first window an overflow becomes the top
            // quotient word.
            frame.fill(0);
            let _sticky =
                mul_high_into(frame, preinv, &window[n..], multipliers.dinv.as_ref(), &mut memory);
            let mut carry = add::add_same_len_in_place(&mut frame[2..n + 2], &window[n..]);
            debug_assert!(!carry || m == lhs_len);

            // Recover the exact residual e = x − q̂·d from the low `n + 1` words of the
            // product alone (the short-product kernel returns them exactly): since the
            // estimate never over-shoots the quotient and misses it by at most a handful of
            // units, `0 ≤ e < (C+1)·d < B^{n+1}`, so the `(n+1)`-word residue of the
            // subtraction pins `e` exactly.
            frame[n + 2] = carry as Word;
            e.fill(0);
            let _sticky_low =
                mul_low_into(e, &frame[2..n + 3], rhs, multipliers.d.as_ref(), &mut memory);
            for word in e.iter_mut() {
                *word = !*word;
            }
            let neg_carry = add::add_one_in_place(e);
            let sub_carry = add::add_same_len_in_place(e, &window[..n + 1]);
            let _ = (neg_carry, sub_carry);

            // Recover the exact quotient: subtract `d` from `e` while it exceeds the divisor,
            // counting up the estimate. The estimate's own analysis bounds `e = x − q̂·d` by
            // `(H/B)·(s + dinv) + d·(B−1)/B + H + L < 5B` (all quantities below `B`), to
            // which the short-product error of the estimate adds at most `n + 2` units of
            // `d`; with `d ≥ B/2` at most `n + 12` rounds occur. Counting up may carry out
            // of the estimate's words on the first window, where the block quotient can
            // reach two blocks; the carried unit is kept in `carry`.
            let mut steps = 0;
            while e[n] != 0 || cmp::cmp_same_len(&e[..n], rhs).is_ge() {
                let borrow = add::sub_same_len_in_place(&mut e[..n], rhs);
                debug_assert!(e[n] >= borrow as Word);
                e[n] -= borrow as Word;
                if add::add_one_in_place(&mut frame[2..n + 2]) {
                    debug_assert!(!carry, "block quotient must stay below two blocks");
                    carry = true;
                }
                steps += 1;
                debug_assert!(steps <= n + 16, "correction steps: {steps}");
            }

            // The exact remainder and quotient block replace the consumed window.
            window[..n].copy_from_slice(&e[..n]);
            window[n..].copy_from_slice(&frame[2..n + 2]);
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
    multipliers: &PreparedMultipliers<'_>,
    memory: &mut Memory,
) -> Word {
    // prerequisite: let (shift, fast_div_rhs_top) = normalize(rhs);
    let lhs_carry = shift::shl_in_place(lhs, shift);
    let mut q_top = if lhs_carry > 0 {
        div::div_rem_highest_word(lhs_carry, lhs, rhs, fast_div_rhs_top)
    } else {
        0
    };
    q_top += div_rem_in_place(lhs, rhs, preinv, fast_div_rhs_top, multipliers, memory) as Word;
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
        let multipliers = PreparedMultipliers {
            d: None,
            dinv: None,
        };
        let q_top = div_rem_unshifted_in_place(
            &mut lhs,
            d_words,
            shift,
            &preinv,
            fast_div_top,
            &multipliers,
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
        // product, the short-product kernel, and the divide-and-conquer tail path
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
    fn test_block_division_transform_fallback() {
        // A divisor above the short product's sweep threshold: the low-product
        // kernel falls back to a full multiplication and the division still goes
        // through the block loop.
        let n = 4201usize;
        for d in divisor_cases(n).into_iter().take(2) {
            for x in dividend_cases(2 * n, &d).into_iter().take(2) {
                check_block_division(&d, &x);
            }
        }
    }

    /// A divisor in the transform band with both engagement gates open (`n` and the
    /// reciprocal's top-`k` words reach the transform threshold): the kernel must
    /// produce identical results whether the fixed multipliers' spectra arrive
    /// packed (what the `ConstDivisor` does) or not.
    #[test]
    #[cfg(all(
        not(any(force_bits = "16", target_pointer_width = "16")),
        not(all(
            feature = "fma-ntt",
            any(
                target_feature = "fma",
                all(target_arch = "aarch64", target_feature = "neon")
            ),
            not(any(
                force_bits = "16",
                force_bits = "32",
                target_pointer_width = "16",
                target_pointer_width = "32"
            ))
        ))
    ))]
    fn test_block_division_with_packed_spectra() {
        let n = 5336usize; // k = n - n/4 = 4002 reaches the transform threshold
        assert!(n >= crate::mul::threshold::ss());
        for d in divisor_cases(n).into_iter().take(2) {
            let l = n / 4;
            let k = n - l;
            let preinv = compute_preinverse(&d);
            let (shift, fast_div_top) = {
                let mut d_buf = Buffer::from(&d[..]);
                div::normalize(&mut d_buf)
            };
            let prepared_d = ss::PackedOperand::pack(n + 1, &d);
            let prepared_dinv = ss::PackedOperand::pack(k, &preinv[l..]);

            for x in dividend_cases(2 * n, &d).into_iter().take(2) {
                // packed
                let mut lhs = Buffer::from(&x[..]);
                let mut allocation = MemoryAllocation::new(memory_requirement_exact(lhs.len(), n));
                let multipliers = PreparedMultipliers {
                    d: Some(prepared_d.prepared()),
                    dinv: Some(prepared_dinv.prepared()),
                };
                let q_top = div_rem_unshifted_in_place(
                    &mut lhs,
                    &d,
                    shift,
                    &preinv,
                    fast_div_top,
                    &multipliers,
                    &mut allocation.memory(),
                );
                // unpacked, through the reference-checked helper
                check_block_division(&d, &x);

                // the packed route matches plain division (the helper asserted the
                // unpacked route against the same oracle already)
                let mut q = Buffer::from(&lhs[n..]);
                q.push_resizing(q_top);
                let mut r = Buffer::from(&lhs[..n]);
                debug_assert_zero!(crate::shift::shr_in_place(&mut r, shift));
                let x_ubig = UBig::from_words(&x);
                let d_ubig = UBig::from_words(&d);
                assert_eq!(UBig::from_words(&q), &x_ubig / &d_ubig, "packed route quotient");
                assert_eq!(UBig::from_words(&r), &x_ubig % &d_ubig, "packed route remainder");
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
