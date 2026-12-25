use crate::{
    add::{add_in_place, add_word_in_place, sub_in_place, sub_one_in_place},
    arch::word::{DoubleWord, Word},
    buffer::Buffer,
    cmp, div,
    math::{bit_len, FastDivideNormalized2},
    memory::{self, Memory},
    mul::add_mul_word_in_place,
    primitive::{
        double_word, extend_word, highest_dword, locate_top_word_plus_one, split_dword, WORD_BITS,
        WORD_BITS_USIZE,
    },
    repr::{
        Repr,
        TypedReprRef::{self, RefLarge, RefSmall},
    },
    shift::{self, shr_in_place_with_carry},
    shift_ops, sqr,
};
use alloc::alloc::Layout;
use dashu_base::{nth_root_approx, DivRem, SquareRootRem};

// n is the size of the output, or half the size of the input
pub fn memory_requirement_sqrt_rem(n: usize) -> Layout {
    if n == 2 {
        memory::zero_layout()
    } else {
        // The Karatsuba recursion below squares at n/2, n/4, ... words
        // under this one reservation, so the squaring budget must be a
        // range bound over the smaller sizes, not the exact budget at n
        // (the exact budget is piecewise-monotone under tuned thresholds).
        memory::max_layout(
            sqr::memory_requirement_envelope(n),
            div::memory_requirement_exact(n, n - n / 2),
        )
    }
}

// Requires a is normalized to 2n words (length must be even)
// Returns the carry of the remainder
pub fn sqrt_rem(b: &mut [Word], a: &mut [Word], memory: &mut Memory) -> bool {
    debug_assert!(a.len() % 2 == 0);
    debug_assert!(a.len() >= 4, "use native sqrt when a has less than 2 words");
    debug_assert!(a.len() == b.len() * 2);

    // shortcut when a has exactly 4 words
    if a.len() == 4 {
        return sqrt_rem_42(b, a);
    }

    /*
     * the "Karatsuba Square Root" algorithm:
     * assume n = a*B^2 + b1*B + b0, B=2^k, a has 2k bits and
     * is normalized (the top two bits of a are not all zeros)
     * 1. calculate sqrt on high part:
     *     s1, r1 = sqrt_rem(a) (r1 <= 2*s1)
     * 2. estimate the root with low part
     *     q, u = div_rem(r1*B + b1, 2*s1)
     *     s = s1*B + q
     *     r = u*B + b0 - q^2
     *    at this step, since a is normalized, we have s1 >= B/2,
     *    therefore q <= floor((r1*B + b1) / B) <= r1 <= 2*s1
     *    also notice b1 < B <= 2*s1, so q <= B
     *
     * 3. if a3 is normalized, then s is either correct or 1 too big.
     *    r is negative in the latter case, needs adjustment
     *     if r < 0 {
     *         r += 2*s - 1
     *         s -= 1
     *     }
     *
     * Reference: Zimmermann, P. (1999). Karatsuba square root (Doctoral dissertation, INRIA).
     * https://hal.inria.fr/inria-00072854/en/
     */
    let n = a.len() / 2; // the length of a
    let split = n / 2; // the length of b0

    // step1: sqrt on the higher half
    // afterwards, s1 = b[split..], r1 = a[2*split..split + n]
    let r1_top = sqrt_rem(&mut b[split..], &mut a[2 * split..], memory);
    if r1_top {
        // if the remainder `r1` has a carry, subtract `s1` from it so that the carry is removed
        // so later when calculate 2*q = (r1*B + b1) / s1, the result is actually one less
        let carry = sub_in_place(&mut a[2 * split..split + n], &b[split..]);
        debug_assert!(carry);
    }

    // step2: estimate the result with lower half
    let fast_div_top = FastDivideNormalized2::new(highest_dword(b));
    let carry = div::div_rem_in_place(&mut a[split..split + n], &b[split..], fast_div_top, memory);
    let (a_lo, a_hi) = a.split_at_mut(n);
    b[..split].copy_from_slice(&a_hi[..split]);
    // by now 2*q = b[..split], u = a[split..n], carry is true only if r1 >= s1.
    // also notice that r1 <= 2 * s1, if r1 was subtracted by s1, then r1 <= s1.
    // so r_top and carry are both true only if r1 == 2 * s1 at the beginning.
    // the top bit of q is true if either r_top or carry is true, but not both
    let _ =
        shr_in_place_with_carry(&mut b[..split], 1, ((r1_top ^ carry) as Word) << (WORD_BITS - 1));
    let q_top = r1_top && carry; // true only when q = B, and then b[..split] = 0

    let mut c = 0i8; // stores final carry (top bit) of the remainder
    if a_hi[0] & 1 != 0 {
        // this step fixes the error in u caused by using s1 as divisor instead of 2*s1
        c = add_in_place(&mut a_lo[split..], &b[split..]) as i8;
    }

    // store q^2 in high part of a, ignoring q_top.
    // afterwards, the q_top flag will be considered in the subtraction,
    a_hi.fill(0);
    if !q_top {
        // if q_top is True, then q^2 = B^2, so we don't need to do squaring
        if split == 1 {
            let (b2_lo, b2_hi) = split_dword(extend_word(b[0]) * extend_word(b[0]));
            a_hi[0] = b2_lo;
            a_hi[1] = b2_hi;
        } else {
            sqr::sqr(&mut a_hi[..2 * split], &b[..split], memory);
        }
    }
    if 2 * split < n {
        a_hi[2 * split] = q_top as Word;
    } else {
        c -= q_top as i8;
    }
    c -= sub_in_place(a_lo, a_hi) as i8;

    // step3: fix the estimation error if necessary
    if c < 0 {
        // r += 2*s - 1; s -= 1;
        // apply the q_top to s first, and then adjust s and r
        let overflow = add_word_in_place(&mut b[split..], q_top as _);
        c += add_mul_word_in_place(a_lo, 2, b) as i8 + 2 * overflow as i8;
        c -= sub_one_in_place(a_lo) as i8;
        let borrow = sub_one_in_place(b);
        debug_assert!(!(overflow ^ borrow)); // borrow should happen if and only if when overflow is true
    }

    c > 0
}

// Special case when a has exactly 4 Words
fn sqrt_rem_42(b: &mut [Word], a: &mut [Word]) -> bool {
    debug_assert!(a.len() == 4 && b.len() == 2);

    // see sqrt_rem() for algorithm explanation
    // step1: sqrt on the higher half
    let (s1, r1) = highest_dword(a).sqrt_rem();
    let s1 = s1 as Word;

    // step2: estimate the result with lower half
    // here r0 = (r1*B + b1) / 2
    let (r1_lo, r1_hi) = split_dword(r1);
    let r0_hi = r1_hi << (WORD_BITS - 1) | r1_lo >> 1;
    let r0_lo = r1_lo << (WORD_BITS - 1) | a[1] >> 1;
    let (mut q, mut u) = double_word(r0_lo, r0_hi).div_rem(s1 as DoubleWord);
    if q >> WORD_BITS > 0 {
        // if q >= B (then q = B), reduce the overestimate
        q -= 1;
        u += s1 as DoubleWord;
    }
    u = u << 1 | (a[1] & 1) as DoubleWord;

    let q = q as Word; // now q must fit in a Word
    let (u_lo, u_hi) = split_dword(u);
    let mut s = double_word(q, s1);
    let q2 = extend_word(q) * extend_word(q);
    let (mut r, borrow) = double_word(a[0], u_lo).overflowing_sub(q2);
    let mut c: i8 = u_hi as i8 - borrow as i8;

    // step3: fix the estimation error if necessary
    if c < 0 {
        let (new_r, c1) = r.overflowing_add(s);
        s -= 1;
        let (new_r, c2) = new_r.overflowing_add(s);
        c += c1 as i8 + c2 as i8;
        r = new_r;
    }

    let (r_lo, r_hi) = split_dword(r);
    let (s_lo, s_hi) = split_dword(s);
    a[0] = r_lo;
    a[1] = r_hi;
    b[0] = s_lo;
    b[1] = s_hi;
    c > 0
}

/// Number of significant bits produced by the binary-float seed estimator.
///
/// The base table estimator is good to about 8 bits of relative accuracy; the
/// extra bit leaves an integer-significand seed in `[2^8, 2^9)` that the first
/// lifting stage corrects to the exact floor root of a small input prefix.
const NTH_ROOT_SEED_BITS: usize = 9;

/// Size of the stage schedule kept on the stack. The ascending lift count is
/// bounded by one halving pass (`usize::BITS`) plus one pass of adding a single
/// bit when the current size is at most `logk` (`<= usize::BITS + 1`).
const MAX_NTH_ROOT_STAGES: usize = 2 * usize::BITS as usize + 2;

/// How much of the root computation's remainder work the caller needs.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum NthRootRemMode {
    /// Only the floor root is needed; skip exactness and the remainder.
    RootOnly,
    /// Report whether the root is exact, without materializing the remainder.
    ExactOnly,
    /// Return the remainder `num - root^n` as well.
    FullRem,
}

/// Result of an nth-root computation with optional exactness/remainder.
pub(crate) struct NthRootResult {
    pub root: Repr,
    pub exact: bool,
    pub rem: Option<Repr>,
}

impl NthRootResult {
    fn root_only(root: Repr) -> Self {
        NthRootResult {
            root,
            exact: false,
            rem: None,
        }
    }
}

// The integer nth root (n > 2) of a positive number with more than n bits, by
// Newton's method with precision doubling.
//
// The root of the leading part of the number (dropping a multiple of n low bits)
// is computed recursively and, scaled back, gives a starting point just above
// the root. From an overestimate the Newton iteration decreases monotonically
// until it reaches the floor of the root, and it converges quadratically once
// the relative error of the estimate is below about 1/n. The recursion therefore
// always keeps more than log2(n) bits of the root, and a root this short is found
// bit by bit instead.
//
// A number that fits in a double word is handled on machine words, without
// allocating.
pub fn nth_root_newton(num: TypedReprRef<'_>, n: usize) -> Repr {
    nth_root_newton_with_rem(num, n, NthRootRemMode::RootOnly).root
}

/// Compute the floor nth root, optionally with exactness and the full remainder.
///
/// Requires `n > 2` and `num.bit_len() > n` (the small and trivial cases are
/// handled by the caller in `root_ops.rs`).
pub(crate) fn nth_root_newton_with_rem(
    num: TypedReprRef<'_>,
    n: usize,
    mode: NthRootRemMode,
) -> NthRootResult {
    let bits = num.bit_len();
    debug_assert!(n > 2 && bits > n);
    match num {
        RefSmall(dword) => nth_root_dword_full(dword, bits, n, mode),
        RefLarge(words) => nth_root_large(words, bits, n, mode),
    }
}

// base^exp, or None when it does not fit in a double word
fn pow_checked_dword(mut base: DoubleWord, mut exp: usize) -> Option<DoubleWord> {
    let mut power: DoubleWord = 1;
    loop {
        if exp & 1 != 0 {
            power = power.checked_mul(base)?;
        }
        exp >>= 1;
        if exp == 0 {
            return Some(power);
        }
        base = base.checked_mul(base)?;
    }
}

// The integer nth root (n > 2) of a positive number of bits > n bits that fits in a double
// word, found by `nth_root_newton` on machine words only, so that nothing is allocated.
fn nth_root_dword(num: DoubleWord, bits: usize, n: usize) -> DoubleWord {
    // 2^(root_bits - 1) <= root < 2^root_bits
    let root_bits = (bits - 1) / n + 1;
    // an estimate with this many correct bits has a relative error of at most 1 / (2n)
    let min_bits = bit_len(n) as usize + 2;

    if root_bits <= min_bits {
        // bit by bit, from the top
        let mut root: DoubleWord = 1 << (root_bits - 1);
        for bit in (0..root_bits - 1).rev() {
            // the candidate is (its odd part) * 2^bit: only the odd part is powered, and
            // the power is compared against the number with its low bit * n bits removed.
            // A power that does not fit in a double word is larger than the number.
            let candidate = root | 1 << bit;
            let odd = candidate >> bit;
            if pow_checked_dword(odd, n).map_or(false, |power| power <= num >> (bit * n)) {
                root = candidate;
            }
        }
        return root;
    }

    // floor(root / 2^low_bits) is the root of floor(num / 2^(low_bits * n))
    let low_bits = root_bits - min_bits.max(root_bits - root_bits / 2);
    let high = nth_root_dword(num >> (low_bits * n), bits - low_bits * n, n);
    let mut guess = (high + 1) << low_bits; // above the root
    loop {
        // next = (guess * (n - 1) + num / guess^(n - 1)) / n, the quotient being 0 once
        // the power does not fit in a double word
        let quotient = pow_checked_dword(guess, n - 1).map_or(0, |power| num / power);
        let next = (guess * (n as DoubleWord - 1) + quotient) / n as DoubleWord;
        if next >= guess {
            return guess;
        }
        guess = next;
    }
}

fn nth_root_dword_full(
    num: DoubleWord,
    bits: usize,
    n: usize,
    mode: NthRootRemMode,
) -> NthRootResult {
    let root = nth_root_dword(num, bits, n);
    if mode == NthRootRemMode::RootOnly {
        return NthRootResult::root_only(Repr::from_dword(root));
    }
    // The floor root's power is at most `num`, so it fits in the double word.
    let power = pow_checked_dword(root, n).unwrap_or(num);
    let rem = num - power;
    NthRootResult {
        root: Repr::from_dword(root),
        exact: rem == 0,
        rem: if mode == NthRootRemMode::FullRem {
            Some(Repr::from_dword(rem))
        } else {
            None
        },
    }
}

// The integer nth root (n > 2) of a positive number of bits > n bits that does not fit in
// a double word.
fn nth_root_large(num: &[Word], bits: usize, n: usize, mode: NthRootRemMode) -> NthRootResult {
    // The order is a usize, so the root of the bit-by-bit search below fits in a double
    // word, and the Newton step can take the order as machine words.
    debug_assert!(bit_len(n) as usize + 2 <= 2 * WORD_BITS_USIZE);

    // 2^(root_bits - 1) <= root < 2^root_bits
    let root_bits = (bits - 1) / n + 1;
    // an estimate with this many correct bits has a relative error of at most 1 / (2n)
    let min_bits = bit_len(n) as usize + 2;
    let seed_bits = min_bits.max(NTH_ROOT_SEED_BITS);

    if root_bits <= seed_bits {
        let root = nth_root_large_bit_by_bit(num, bits, n, root_bits);
        return finish_small_large_root(num, n, root, mode);
    }

    // Build the stage sizes from `root_bits` down to the seed size. Sizes grow in
    // reverse order (from the last array entry towards the first); each next size is
    // at most `2 * cur - ceil_log2(n) - 1`, which keeps the Newton lift's overshoot
    // to at most one unit.
    let logk = bit_len(n - 1) as usize + 1;
    let mut sizes = [0usize; MAX_NTH_ROOT_STAGES];
    let mut count = 0;
    let mut cur = root_bits;
    sizes[count] = cur;
    count += 1;
    while cur > NTH_ROOT_SEED_BITS {
        if cur > logk {
            cur = (cur + logk) / 2;
        } else {
            cur -= 1;
        }
        debug_assert!(count < MAX_NTH_ROOT_STAGES);
        sizes[count] = cur;
        count += 1;
    }
    let base_bits = cur;
    debug_assert!((1..=NTH_ROOT_SEED_BITS).contains(&base_bits));

    // Table-based seed: the top `base_bits` bits of the estimated root significand.
    let root_mantissa = estimate_root_mantissa(num, bits, n);
    let top_seed = root_mantissa >> (64 - base_bits);
    let mut s = Repr::from_word(top_seed as Word);
    debug_assert!(!s.is_zero());

    // Correct the seed to the exact floor root of the top prefix at `base_bits`.
    let m_seed = root_prefix(num, n, root_bits, base_bits);
    let mut s_pow = s.as_typed().pow(n);
    while s_pow.magnitude_cmp(&m_seed).is_gt() {
        s = s.into_typed().sub_one();
        s_pow = s.as_typed().pow(n);
    }
    loop {
        let next_s = s.as_typed().add_one();
        let next_pow = next_s.as_typed().pow(n);
        if next_pow.magnitude_cmp(&m_seed).is_le() {
            s = next_s;
            s_pow = next_pow;
        } else {
            break;
        }
    }
    drop(s_pow);

    let mut m_cur = m_seed;
    cur = base_bits;
    for idx in (0..count - 1).rev() {
        let next = sizes[idx];
        let delta = next - cur;
        debug_assert!(delta > 0);

        // W = S^(n-1), S^n = W·S at the current precision.
        let mut w = s.as_typed().pow(n - 1);
        let mut sn = w.as_typed() * s.as_typed();
        // Correct S if the previous lift overshot the floor root by one.
        while sn.magnitude_cmp(&m_cur).is_gt() {
            s = s.into_typed().sub_one();
            w = s.as_typed().pow(n - 1);
            sn = w.as_typed() * s.as_typed();
        }

        // Next prefix exceeds (S << delta)^n. Compute the residual after scaling
        // `S^n` by 2^(n*delta) and divide by n * S^(n-1) (the 2^((n-1)*delta)
        // factor is removed by shifting the residual right).
        let m_next = root_prefix(num, n, root_bits, next);
        let sn_shifted = sn.into_typed() << (n * delta);
        let residual = m_next.as_typed() - sn_shifted.into_typed();
        let scaled_residual = residual.into_typed() >> ((n - 1) * delta);
        let denominator = w.into_typed() * Repr::from_dword(n as DoubleWord).into_typed();
        let (mut q, _) = scaled_residual
            .into_typed()
            .div_rem(denominator.into_typed());

        // Clamp q to `2^delta - 1`; the true quotient fits, but a rounding edge can
        // push the Newton step to `2^delta`.
        let limit = (Repr::from_word(1).into_typed() << delta)
            .into_typed()
            .sub_one();
        if q.magnitude_cmp(&limit).is_gt() {
            q = limit;
        }

        s = (s.into_typed() << delta).into_typed() + q.into_typed();
        m_cur = m_next;
        cur = next;
    }
    debug_assert_eq!(cur, root_bits);

    // Final correction and exactness/remainder at full input precision.
    let w = s.as_typed().pow(n - 1);
    let mut sn = w.as_typed() * s.as_typed();
    while sn.magnitude_cmp(&m_cur).is_gt() {
        s = s.into_typed().sub_one();
        let w = s.as_typed().pow(n - 1);
        sn = w.as_typed() * s.as_typed();
    }
    let exact = sn.magnitude_cmp(&m_cur).is_eq();
    let rem = if mode == NthRootRemMode::FullRem {
        Some(m_cur.into_typed() - sn.into_typed())
    } else {
        None
    };
    NthRootResult {
        root: s,
        exact,
        rem,
    }
}

// Bit-by-bit search for a root of at most `log2(n) + 2` bits.
fn nth_root_large_bit_by_bit(num: &[Word], bits: usize, n: usize, root_bits: usize) -> Repr {
    let mut root: DoubleWord = 1 << (root_bits - 1);
    // the number with its low bits removed, built when a comparison needs its words
    let mut shifted: Option<Buffer> = None;
    for bit in (0..root_bits - 1).rev() {
        // the candidate is (its odd part) * 2^bit: only the odd part is powered, and
        // the power is compared against the number with its low bit * n bits removed.
        // A shorter power is the smaller one and a longer one the larger; only equal
        // lengths need the words of the shifted number, built in a buffer.
        let candidate = root | 1 << bit;
        let power = RefSmall(candidate >> bit).pow(n);
        let power_bits = power.as_typed().bit_len();
        if power_bits < bits - bit * n {
            root = candidate;
        } else if power_bits == bits - bit * n {
            let shifted = shifted.get_or_insert_with(|| Buffer::from(num));
            shift::shr_words_into(shifted, num, bit * n);
            let len = locate_top_word_plus_one(shifted);
            if cmp::cmp_in_place(power.as_slice(), &shifted[..len]).is_le() {
                root = candidate;
            }
        }
    }
    Repr::from_dword(root)
}

fn finish_small_large_root(
    num: &[Word],
    n: usize,
    root: Repr,
    mode: NthRootRemMode,
) -> NthRootResult {
    if mode == NthRootRemMode::RootOnly {
        return NthRootResult::root_only(root);
    }
    let power = root.as_typed().pow(n);
    let exact = cmp::cmp_in_place(power.as_slice(), num).is_eq();
    let rem = if mode == NthRootRemMode::FullRem {
        let full = Repr::from_ref(RefLarge(num));
        Some(full.into_typed() - power.into_typed())
    } else {
        None
    };
    NthRootResult { root, exact, rem }
}

#[inline]
#[allow(clippy::useless_conversion)]
fn word_to_u64(word: Word) -> u64 {
    u64::from(word)
}

// Extract the leading bits of a word slice as a normalized 64-bit binary float
// significand (`2^63 <= mantissa < 2^64`) and the exponent `exp` such that the
// represented value is `mantissa * 2^exp`.
fn top_u64_normalized(words: &[Word], bits: usize) -> (u64, i128) {
    debug_assert!(!words.is_empty() && bits > 0);
    let take = bits.min(64);
    let start_window = bits - take;
    let mut acc: u64 = 0;
    let mut pos = bits;
    while pos > start_window {
        // Read up to 32 bits ending at `pos` (`[pos - chunk, pos)`), then shift
        // them below the bits already collected from higher positions.
        let chunk = (pos - start_window).min(32);
        let start = pos - chunk;
        let mut word_idx = start / WORD_BITS_USIZE;
        let mut bit_off = (start % WORD_BITS_USIZE) as u32;
        let mut value: u64 = 0;
        let mut need = chunk;
        let mut placed = 0u32;
        while need > 0 {
            let word = word_to_u64(words.get(word_idx).copied().unwrap_or(0));
            let take_w = need.min(WORD_BITS_USIZE - bit_off as usize);
            let mask = (1u64 << take_w) - 1;
            value |= ((word >> bit_off) & mask) << placed;
            placed += take_w as u32;
            need -= take_w;
            word_idx += 1;
            bit_off = 0;
        }
        acc = (acc << chunk) | value;
        pos = start;
    }
    let mantissa = acc << (64 - take);
    (mantissa, bits as i128 - 64)
}

fn estimate_root_mantissa(num: &[Word], bits: usize, n: usize) -> u64 {
    let (mantissa, exponent) = top_u64_normalized(num, bits);
    nth_root_approx(mantissa, exponent, n).0
}

// `floor(num / 2^(n * (root_bits - root_size)))`, the prefix of the input whose
// nth root has `root_size` bits.
fn root_prefix(num: &[Word], n: usize, root_bits: usize, root_size: usize) -> Repr {
    let shift = n * (root_bits - root_size);
    if shift == 0 {
        Repr::from_ref(RefLarge(num))
    } else {
        shift_ops::repr::shr_large_ref(num, shift)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ubig::UBig;

    #[test]
    fn test_top_u64_normalized_all_ones() {
        for bits in [40usize, 63, 64, 65, 100, 193, 421] {
            let x = (UBig::from(1u8) << bits) - UBig::from(1u8);
            let (mantissa, exponent) = top_u64_normalized(x.0.as_slice(), bits);
            let expected = if bits >= 64 {
                u64::MAX
            } else {
                ((1u64 << bits) - 1) << (64 - bits)
            };
            assert_eq!(mantissa, expected, "bits={bits}");
            assert_eq!(exponent, bits as i128 - 64, "bits={bits}");
        }
    }
}
