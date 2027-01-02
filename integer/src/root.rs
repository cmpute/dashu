use crate::{
    add::{add_in_place, add_word_in_place, sub_in_place, sub_one_in_place},
    arch::word::{DoubleWord, Word},
    buffer::Buffer,
    cmp, div,
    error::panic_root_zeroth,
    math::{bit_len, ceil_div_usize, ones_dword, FastDivideNormalized2},
    memory::{self, Memory},
    mul::add_mul_word_in_place,
    primitive::{
        double_word, extend_word, highest_dword, locate_top_word_plus_one, lowest_dword,
        split_dword, WORD_BITS, WORD_BITS_USIZE,
    },
    repr::{
        Repr,
        TypedReprRef::{self, RefLarge, RefSmall},
    },
    shift::{self, shr_in_place_with_carry},
    shift_ops, sqr, UBig,
};
use alloc::alloc::Layout;
use dashu_base::{utils::nth_root_approx, CubicRootRem, DivRem, SquareRootRem};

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

/// Floor cube root of a multi-word input. Only the outermost call can skip
/// the remainder, since every lift uses the remainder of its high part.
pub(crate) fn cbrt_rem_large(words: &[Word], root_only: bool) -> (Repr, Repr) {
    // Split N = A B³ + b2 B² + low, B = 2^k. With this choice of k,
    // N >= 2^(6k+3), so s = floor(cbrt(A)) >= 2B without normalizing N.
    let bits = RefLarge(words).bit_len();
    let k = (bits - 4) / 6;
    let high = if bits - 3 * k <= 2 * WORD_BITS_USIZE {
        Repr::from_dword(shift::shr_to_dword(words, 3 * k))
    } else {
        shift_ops::repr::shr_large_ref(words, 3 * k)
    };
    let (s, r) = UBig(high).cbrt_rem();

    // Read b2 first. A root-only call can often skip the low 2k bits.
    let b2 = cbrt_block(words, 2 * k, k);

    // Write the real cube root as sB + d, 0 <= d < B. The division gives
    // q = floor(d + d²/(sB) + d³/(3s²B²)). The extra terms sum to less
    // than 1/2 + 1/(12B), so q is exact or one too large and can equal B.
    let (q, u) = ((r << k) + b2).div_rem(s.sqr() * 3u8);
    let prefix = s << k;
    let mut c = &prefix + &q;

    // N - c³ = u B² + low - q² (3sB + q). Compare before subtracting
    // so even a negative residual only needs unsigned arithmetic.
    let factor = prefix * 3u8 + &q;
    if root_only && u >= factor {
        // q <= B, so u B² alone covers the entire subtrahend.
        return (c.0, Repr::zero());
    }
    let low = cbrt_block(words, 0, 2 * k);
    let mut lhs = (u << (2 * k)) + low;
    let rhs = q.sqr() * factor;
    if lhs < rhs {
        if !root_only {
            // c³ - (c-1)³ = 3c(c-1) + 1
            lhs += (c.sqr() - &c) * 3u8 + 1u8;
        }
        c -= 1u8;
    }
    let rem = if root_only {
        Repr::zero()
    } else {
        (lhs - rhs).0
    };
    (c.0, rem)
}

/// Extract a block of the input at a bit offset, keeping short suffixes inline.
fn cbrt_block(words: &[Word], offset: usize, width: usize) -> UBig {
    let end = offset + width;
    if end <= 2 * WORD_BITS_USIZE {
        let block = (lowest_dword(words) >> offset) & ones_dword(width as u32);
        UBig(Repr::from_dword(block))
    } else {
        let suffix = &words[..ceil_div_usize(end, WORD_BITS_USIZE)];
        let mut block = UBig(shift_ops::repr::shr_large_ref(suffix, offset));
        block.clear_high_bits(width);
        block
    }
}

/// Number of significant bits produced by the binary-float seed estimator.
///
/// The base table estimator has a relative error below 0.8% (a little over 7
/// bits); the extra bit leaves an integer-significand seed in `[2^8, 2^9)`
/// that the first lifting stage corrects to the exact floor root of a small
/// input prefix.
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

// The integer nth root (n > 2) of a positive number with more than n bits.
//
// The root is lifted from a table-assisted binary-float estimate of the leading
// bits of the input. Each stage doubles the root precision: the current
// approximation is corrected, then the residual of the next input prefix over
// S^n is divided by n·S^(n-1) to obtain the next root bits. A root of at most
// `max(bit_len(n) + 2, NTH_ROOT_SEED_BITS)` bits is found bit by bit instead.
//
// A number that fits in a double word is handled on machine words, without
// allocating.
pub fn nth_root_newton(num: TypedReprRef<'_>, n: usize) -> Repr {
    nth_root_newton_with_rem(num, n, NthRootRemMode::RootOnly).root
}

/// Compute the floor nth root, optionally with exactness and/or the full remainder.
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

    // Build the stage sizes from `root_bits` down to the table seed size
    // (`NTH_ROOT_SEED_BITS`). Sizes grow in reverse order (from the last array
    // entry towards the first); each next size is at most
    // `2 * cur - ceil_log2(n) - 1`, which keeps the Newton lift's overshoot to at
    // most one unit.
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

    // Final correction and optional exactness/remainder at full input precision.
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

// Bit-by-bit search for a root of at most
// `max(bit_len(n) + 2, NTH_ROOT_SEED_BITS)` bits.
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
fn top_u64_normalized(words: &[Word], bits: usize) -> (u64, i64) {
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
    let exponent = i64::try_from(bits).expect("bit length fits in i64") - 64;
    (mantissa, exponent)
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

/// Which small-prime stages to apply after the specialized 2/3 reductions.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum DecompMode {
    /// Pick 5/7 by the size and power-profile heuristic.
    Auto,
    /// Stop after the 2 and 3 stages (tuning only).
    #[cfg(feature = "tuning")]
    Only23,
    /// Always peel 2, 3, 5 and 7 (tests and tuning only).
    #[cfg(any(test, feature = "tuning"))]
    Full,
}

/// Below this reduced input size (after the 2 and 3 stages), only powers of
/// 2 and 3 are peeled off. Calibrated with the `crossover_nth_root_decomp`
/// tuning entry: for n=70 the remaining 35th root is cheaper with `only23`
/// up to `3 << 19` reduced bits and the `full` chain wins at `1 << 21`.
const THRESHOLD_NTH_ROOT_DECOMPOSE_5_7_DEFAULT: u64 = 1 << 21;

/// A multiply-by-S step whose resulting exponent exceeds this fraction of
/// the order makes the direct binary powering profile expensive.
const THRESHOLD_NTH_ROOT_PROFILE_NUM_DEFAULT: u128 = 9;
const THRESHOLD_NTH_ROOT_PROFILE_DEN_DEFAULT: u128 = 20;

/// Environment-variable overrides for the nth-root decomposition heuristics.
///
/// With the `tuning` feature, `DASHU_THRESHOLD_NTH_ROOT_DECOMPOSE_5_7`
/// (reduced input bits), `DASHU_THRESHOLD_NTH_ROOT_PROFILE_NUM` and
/// `DASHU_THRESHOLD_NTH_ROOT_PROFILE_DEN` override the compile-time
/// defaults. Values only select between decomposition plans; they never
/// affect correctness.
mod threshold {
    #[inline]
    pub(super) fn decompose_5_7() -> u64 {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_NTH_ROOT_DECOMPOSE_5_7") {
                if let Ok(v) = s.parse::<u64>() {
                    return v;
                }
            }
        }
        super::THRESHOLD_NTH_ROOT_DECOMPOSE_5_7_DEFAULT
    }

    #[inline]
    pub(super) fn profile_num() -> u128 {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_NTH_ROOT_PROFILE_NUM") {
                if let Ok(v) = s.parse::<u128>() {
                    return v;
                }
            }
        }
        super::THRESHOLD_NTH_ROOT_PROFILE_NUM_DEFAULT
    }

    #[inline]
    pub(super) fn profile_den() -> u128 {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_NTH_ROOT_PROFILE_DEN") {
                if let Ok(v) = s.parse::<u128>() {
                    if v != 0 {
                        return v;
                    }
                }
            }
        }
        super::THRESHOLD_NTH_ROOT_PROFILE_DEN_DEFAULT
    }
}

/// Whether the left-to-right binary exponentiation of `order - 1` has a
/// multiply-an-accumulator-by-S step at a large fraction of the final size.
/// Such a large asymmetric multiplication makes the direct kernel expensive,
/// so peeling 5/7 can pay off; squaring-heavy profiles stay direct.
fn has_large_multiply_step_with(order: usize, num: u128, den: u128) -> bool {
    debug_assert!(order >= 2);
    let exp = order - 1;
    let bit_len = usize::BITS - exp.leading_zeros();
    let mut k: usize = 1;
    for shift in (0..bit_len - 1).rev() {
        k *= 2;
        if (exp >> shift) & 1 != 0 {
            k += 1;
            let lhs = (k as u128).saturating_mul(den);
            let rhs = (order as u128).saturating_mul(num);
            if lhs >= rhs {
                return true;
            }
        }
    }
    false
}

/// Decide whether the remaining 5/7 stages should be peeled off after the
/// 2/3 stages. `remaining` is the odd order left after removing 2s and 3s,
/// and `cur_bits` is the input bit length at that point.
fn should_reduce_5_7(orig_n: usize, remaining: usize, cur_bits: u64) -> bool {
    should_reduce_5_7_with(
        orig_n,
        remaining,
        cur_bits,
        threshold::decompose_5_7(),
        threshold::profile_num(),
        threshold::profile_den(),
    )
}

fn should_reduce_5_7_with(
    orig_n: usize,
    remaining: usize,
    cur_bits: u64,
    min_bits: u64,
    profile_num: u128,
    profile_den: u128,
) -> bool {
    if cur_bits < min_bits {
        return false;
    }
    if remaining % 5 != 0 && remaining % 7 != 0 {
        return false;
    }
    // Repeating 5/7 (25 | n or 49 | n) keeps the direct kernel cheaper.
    if remaining % 25 == 0 || remaining % 49 == 0 {
        return false;
    }
    // Even orders only keep the 5/7 stages after exactly one sqrt; after
    // multiple sqrts the reduced direct kernel is cheaper.
    if orig_n.trailing_zeros() > 0 && orig_n.trailing_zeros() != 1 {
        return false;
    }
    has_large_multiply_step_with(remaining, profile_num, profile_den)
}

pub(crate) fn nth_root_with_policy(num: TypedReprRef<'_>, n: usize, mode: DecompMode) -> Repr {
    match n {
        0 => panic_root_zeroth(),
        1 => return Repr::from_ref(num),
        2 => return num.sqrt(),
        3 => return num.cbrt(),
        _ => {}
    }

    let bits = num.bit_len();
    if bits == 0 {
        return Repr::zero(); // the nth root of 0 is 0, not 1
    }
    if bits <= n {
        return Repr::one();
    }

    let (repr, remaining) = reduce_by_small_factors(num, n, mode);
    finish_reduced_root(repr, remaining)
}

pub(crate) fn finish_reduced_root(repr: Repr, remaining: usize) -> Repr {
    if remaining == 1 {
        return repr;
    }
    let typed = repr.as_typed();
    if remaining == 2 {
        return typed.sqrt();
    }
    nth_root_newton(typed, remaining)
}

/// Strip powers of 2 and 3 from `n`, and (according to `mode`) powers of 5
/// and 7, applying the corresponding root operation at each step. This reduces
/// the order incrementally so the direct kernel's `S^(n-1)` power stays small.
/// Returns `(intermediate_root, remaining_n)`.
pub(crate) fn reduce_by_small_factors(
    num: TypedReprRef<'_>,
    mut n: usize,
    mode: DecompMode,
) -> (Repr, usize) {
    let orig_n = n;
    let mut cur_bits = num.bit_len() as u64;

    // Factor 2 (specialized sqrt)
    let twos = n.trailing_zeros() as usize;
    n >>= twos;
    let mut repr = if twos == 0 {
        Repr::from_ref(num)
    } else {
        let mut r = num.sqrt();
        cur_bits = (cur_bits + 1) / 2;
        for _ in 1..twos {
            r = r.as_typed().sqrt();
            cur_bits = (cur_bits + 1) / 2;
        }
        r
    };

    // Factor 3
    while n % 3 == 0 {
        repr = repr.as_typed().cbrt();
        cur_bits = (cur_bits + 2) / 3;
        n /= 3;
    }

    let split_5_7 = should_split_5_7(orig_n, n, cur_bits, mode);
    if split_5_7 {
        // Factor 5
        while n % 5 == 0 {
            repr = nth_root_newton(repr.as_typed(), 5);
            n /= 5;
        }
        // Factor 7
        while n % 7 == 0 {
            repr = nth_root_newton(repr.as_typed(), 7);
            n /= 7;
        }
    }

    (repr, n)
}

fn should_split_5_7(orig_n: usize, remaining: usize, cur_bits: u64, mode: DecompMode) -> bool {
    match mode {
        #[cfg(feature = "tuning")]
        DecompMode::Only23 => false,
        #[cfg(any(test, feature = "tuning"))]
        DecompMode::Full => true,
        DecompMode::Auto => should_reduce_5_7(orig_n, remaining, cur_bits),
    }
}

/// Like [`reduce_by_small_factors`], while tracking whether every step was
/// an exact root (`exact`). Exactness of the chain is equivalent to
/// exactness of the full order: once any stage truncates, the final root's
/// power is strictly below the original value.
pub(crate) fn reduce_by_small_factors_exact(
    num: TypedReprRef<'_>,
    mut n: usize,
    mode: DecompMode,
) -> (Repr, usize, bool) {
    let orig_n = n;
    let mut cur_bits = num.bit_len() as u64;
    let mut exact = true;

    // Factor 2 (specialized sqrt)
    let twos = n.trailing_zeros() as usize;
    n >>= twos;
    let mut repr = if twos == 0 {
        Repr::from_ref(num)
    } else {
        let (mut r, rem) = num.sqrt_rem();
        exact &= rem.is_zero();
        cur_bits = (cur_bits + 1) / 2;
        for _ in 1..twos {
            let (next, rem) = r.as_typed().sqrt_rem();
            exact &= rem.is_zero();
            cur_bits = (cur_bits + 1) / 2;
            r = next;
        }
        r
    };

    // Factor 3
    while n % 3 == 0 {
        let (root, rem) = repr.as_typed().cbrt_rem();
        exact &= rem.is_zero();
        repr = root;
        cur_bits = (cur_bits + 2) / 3;
        n /= 3;
    }

    if should_split_5_7(orig_n, n, cur_bits, mode) {
        // Factor 5
        while n % 5 == 0 {
            let result = nth_root_newton_with_rem(repr.as_typed(), 5, NthRootRemMode::ExactOnly);
            exact &= result.exact;
            repr = result.root;
            n /= 5;
        }
        // Factor 7
        while n % 7 == 0 {
            let result = nth_root_newton_with_rem(repr.as_typed(), 7, NthRootRemMode::ExactOnly);
            exact &= result.exact;
            repr = result.root;
            n /= 7;
        }
    }

    (repr, n, exact)
}

#[cfg(test)]
mod tests {
    use super::*;

    const MIN_BITS: u64 = THRESHOLD_NTH_ROOT_DECOMPOSE_5_7_DEFAULT;
    const PROFILE_NUM: u128 = THRESHOLD_NTH_ROOT_PROFILE_NUM_DEFAULT;
    const PROFILE_DEN: u128 = THRESHOLD_NTH_ROOT_PROFILE_DEN_DEFAULT;

    fn has_large_multiply_step(n: usize) -> bool {
        has_large_multiply_step_with(n, PROFILE_NUM, PROFILE_DEN)
    }

    fn should_reduce_5_7(orig_n: usize, remaining: usize, cur_bits: u64) -> bool {
        should_reduce_5_7_with(orig_n, remaining, cur_bits, MIN_BITS, PROFILE_NUM, PROFILE_DEN)
    }

    #[test]
    fn test_cbrt_block_crosses_word_boundary() {
        let words = [0, Word::MAX, 5];
        let w = WORD_BITS_USIZE;
        // The same two low bits followed by the bits of the next word.
        assert_eq!(cbrt_block(&words, 2 * w - 2, 2), UBig::from(3u8));
        assert_eq!(cbrt_block(&words, 2 * w - 2, 4), UBig::from(7u8));
    }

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
            assert_eq!(exponent, bits as i64 - 64, "bits={bits}");
        }
    }

    #[test]
    fn test_has_large_multiply_step() {
        for n in [35, 55, 70, 94, 150, 175] {
            assert!(has_large_multiply_step(n), "n={n}");
        }
        for n in [25, 49, 65, 77, 125, 245] {
            assert!(!has_large_multiply_step(n), "n={n}");
        }
    }

    #[test]
    fn test_should_reduce_5_7() {
        // Small inputs keep only 2/3 decomposition.
        assert!(!should_reduce_5_7(70, 35, MIN_BITS - 1));
        assert!(!should_reduce_5_7(50, 25, MIN_BITS - 1));
        // Even orders with one factor 2 keep the 5/7 stages at large size
        // when the remaining direct profile is expensive; the 25 profile is
        // cheap and stays direct.
        assert!(should_reduce_5_7(70, 35, MIN_BITS));
        assert!(!should_reduce_5_7(50, 25, MIN_BITS));
        // More than one sqrt: the reduced direct kernel is cheaper.
        assert!(!should_reduce_5_7(100, 25, MIN_BITS));
        assert!(!should_reduce_5_7(140, 35, MIN_BITS));
        // Odd orders: repeated 5/7 stay direct; large multiply profiles split.
        assert!(!should_reduce_5_7(49, 49, MIN_BITS));
        assert!(!should_reduce_5_7(125, 125, MIN_BITS));
        assert!(!should_reduce_5_7(175, 175, MIN_BITS));
        assert!(!should_reduce_5_7(245, 245, MIN_BITS));
        assert!(!should_reduce_5_7(65, 65, MIN_BITS));
        assert!(!should_reduce_5_7(77, 77, MIN_BITS));
        assert!(should_reduce_5_7(55, 55, MIN_BITS));
        assert!(should_reduce_5_7(35, 35, MIN_BITS));
        // Odd multiples of 3 split the remaining 5/7 factors at large sizes.
        assert!(should_reduce_5_7(105, 35, MIN_BITS));
        assert!(!should_reduce_5_7(105, 35, MIN_BITS - 1));
        // No factor 5/7 left.
        assert!(!should_reduce_5_7(21, 7, MIN_BITS));
        assert!(!should_reduce_5_7(27, 1, MIN_BITS));
    }

    #[test]
    fn test_full_decomposition_matches_direct() {
        // Exercise the actual 5/7 chain (the branch `should_reduce_5_7`
        // selects for large inputs) on a small fixed input.
        let x = (UBig::from(1u8) << 2048) - UBig::from(1u8);
        let typed = x.0.as_typed();
        for n in [35usize, 70, 105] {
            let direct = nth_root_newton(typed, n);
            let split = nth_root_with_policy(typed, n, DecompMode::Full);
            assert!(
                direct.magnitude_cmp(&split).is_eq(),
                "forced 5/7 decomposition changed the root for n={n}"
            );
        }

        // An exact power through the split chain.
        let base = UBig::from(3u8).pow(105);
        let typed = base.0.as_typed();
        let root = nth_root_with_policy(typed, 105, DecompMode::Full);
        assert!(root.magnitude_cmp(&Repr::from_word(3)).is_eq());
    }
}

/// Crossover calibration for the small-factor decomposition strategy.
#[cfg(feature = "tuning")]
pub(crate) mod tuning {
    use super::*;
    use std::time::{Duration, Instant};

    #[derive(Clone, Copy)]
    enum Plan {
        Direct,
        Only23,
        Full,
        Auto,
    }

    impl Plan {
        fn name(self) -> &'static str {
            match self {
                Plan::Direct => "direct",
                Plan::Only23 => "only23",
                Plan::Full => "full",
                Plan::Auto => "auto",
            }
        }
    }

    fn root_with_plan(num: TypedReprRef<'_>, n: usize, plan: Plan) -> Repr {
        let mode = match plan {
            Plan::Direct => {
                if n <= 2 {
                    // Not used by the sweep orders, but keep the helper total.
                    return match n {
                        1 => Repr::from_ref(num),
                        2 => num.sqrt(),
                        _ => panic_root_zeroth(),
                    };
                }
                return nth_root_newton(num, n);
            }
            Plan::Only23 => DecompMode::Only23,
            Plan::Full => DecompMode::Full,
            Plan::Auto => DecompMode::Auto,
        };
        let (repr, remaining) = reduce_by_small_factors(num, n, mode);
        match remaining {
            1 => repr,
            2 => repr.as_typed().sqrt(),
            _ => nth_root_newton(repr.as_typed(), remaining),
        }
    }

    fn time_plan(num: TypedReprRef<'_>, n: usize, plan: Plan, reps: usize) -> (Duration, Repr) {
        let mut best = Duration::MAX;
        let mut out = Repr::zero();
        for _ in 0..reps {
            let t0 = Instant::now();
            out = root_with_plan(num, n, plan);
            best = best.min(t0.elapsed());
        }
        (best, out)
    }

    pub(crate) fn run(name: &str) -> Result<(), String> {
        match name {
            "crossover_nth_root_decomp" => run_sweep(),
            _ => Err(format!("{name} is unavailable on this target or feature set")),
        }
    }

    fn reduced_bits(mut bits: usize, mut n: usize) -> usize {
        while n % 2 == 0 {
            bits = (bits + 1) / 2;
            n /= 2;
        }
        while n % 3 == 0 {
            bits = (bits + 2) / 3;
            n /= 3;
        }
        bits
    }

    fn run_sweep() -> Result<(), String> {
        // Representative composite orders for the 2/3-only vs 5/7 split
        // crossover. Sizes span the small-input regime through the large
        // one where the 5th/7th-root stages first pay off.
        const SIZES: &[u64] = &[
            1 << 15,
            1 << 17,
            1 << 19,
            1 << 20,
            3 << 19,
            1 << 21,
            3 << 20,
            1 << 22,
        ];
        const ORDERS: &[usize] = &[
            15, 21, 25, 35, 45, 49, 50, 55, 70, 75, 100, 105, 125, 175, 245,
        ];
        let plans = [Plan::Direct, Plan::Only23, Plan::Full, Plan::Auto];

        println!(
            "{:>10} {:>10} {:>5} {:>10} {:>10} {:>10} {:>10}  winner",
            "bits", "red_bits", "n", "direct", "only23", "full", "auto"
        );
        for &bits_u64 in SIZES {
            let Ok(bits) = usize::try_from(bits_u64) else {
                continue;
            };
            let x = (UBig::from(1u8) << bits) - UBig::from(1u8);
            let typed = x.0.as_typed();
            let reps = if bits_u64 >= 1 << 21 { 3 } else { 5 };
            for &n in ORDERS {
                if bits_u64 <= 2 * n as u64 {
                    continue;
                }
                let red = reduced_bits(bits, n);
                let mut winners: Vec<Plan> = Vec::new();
                let mut times = [Duration::ZERO; 4];
                let mut expected: Option<Repr> = None;
                for (i, &plan) in plans.iter().enumerate() {
                    let (t, root) = time_plan(typed, n, plan, reps);
                    if let Some(ref e) = expected {
                        if e.magnitude_cmp(&root).is_ne() {
                            return Err(format!(
                                "plan {} produced a different root for n={n}, bits={bits}",
                                plan.name()
                            ));
                        }
                    } else {
                        expected = Some(root);
                    }
                    times[i] = t;
                }
                let best = times.iter().copied().min().unwrap();
                for (i, &plan) in plans.iter().enumerate() {
                    if times[i] == best {
                        winners.push(plan);
                    }
                }
                let winner_names: Vec<&str> = winners.iter().map(|p| p.name()).collect();
                println!(
                    "{:>10} {:>10} {:>5} {:>8.3}ms {:>8.3}ms {:>8.3}ms {:>8.3}ms  {}",
                    bits,
                    red,
                    n,
                    times[0].as_secs_f64() * 1e3,
                    times[1].as_secs_f64() * 1e3,
                    times[2].as_secs_f64() * 1e3,
                    times[3].as_secs_f64() * 1e3,
                    winner_names.join("/")
                );
            }
        }
        Ok(())
    }
}
