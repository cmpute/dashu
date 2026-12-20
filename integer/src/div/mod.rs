//! Division functions.

use crate::{
    arch::word::{DoubleWord, Word},
    helper_macros::debug_assert_zero,
    math::{shl_dword, shr_word, FastDivideNormalized, FastDivideNormalized2},
    memory::{self, Memory},
    primitive::{
        double_word, extend_word, highest_dword, lowest_dword, split_dword, split_hi_word,
        WORD_BITS,
    },
    shift,
};
use alloc::alloc::Layout;
use static_assertions::const_assert;

pub(crate) mod barrett;
mod divide_conquer;
mod simple;
pub(crate) use simple::div_rem_highest_word;

/// If divisor or quotient is at most this length, use the simple division algorithm.
const THRESHOLD_SIMPLE_DEFAULT: usize = 32;
const_assert!(THRESHOLD_SIMPLE_DEFAULT >= simple::MIN_LEN);

/// Smallest power of the radix, in words, that the formatter divides through
/// a prepared reciprocal ([`barrett`]); shorter powers keep the regular
/// division.
///
/// The reciprocal costs one regular division of half its power's length,
/// which the divisions through the power repay: twice per chunk of the
/// level above, four times of the one above that — and once through the
/// highest dividing power, whose single division still comes out ahead
/// (4–5 % of a conversion on its own, from the 8080-word power up). The
/// powers of the radix double in length (1010, 2020, 4040, ... words in
/// base 10 with 64-bit words), so every floor from 1011 to 2020 words
/// selects the same ones.
///
/// Measured on a Ryzen 5 7535U (the decimal conversion of random numbers,
/// three seeds each) against the regular division, default build and
/// `fma-ntt` build: 4100 words 0 / -6 %, 8300 words -6 / -13 %, 16600 words
/// -12 / -20 %, 33300 words -19 / -26 %, 133000 words -31 / -39 %, 266000
/// words -36 / -43 %, `fib(10^8)` -43 / -47 %. With the 1010-word power
/// included as well, the gains grow by at most 1.4 points and a 2050-word
/// number converts 4–6 % slower; with the powers down to the 253-word one,
/// a 4100-word number converts 24 % slower (default build).
#[cfg(not(any(
    force_bits = "16",
    force_bits = "32",
    target_pointer_width = "16",
    target_pointer_width = "32"
)))]
const THRESHOLD_BARRETT_SPLIT_DEFAULT: usize = 2_000;

/// 32-bit words: the radix powers hold half the digits, so the floor rides
/// two rows lower, at 1000 words. Calibrated with `force_bits="32"` (whose
/// kernels the 32-bit-pointer targets share), the same way as above:
/// 4100 words -5 %, 8300 words -12 %, 16600 words -19 %, 33300 words -26 %,
/// 133000 words -37 %, 266000 words -41 %, `fib(10^8)` -46 %, and no change
/// below 4100 words — below 2020 words no power of the tree reaches the
/// floor, so no reciprocal is built at all.
#[cfg(all(
    any(force_bits = "32", target_pointer_width = "32"),
    not(any(force_bits = "16", target_pointer_width = "16"))
))]
const THRESHOLD_BARRETT_SPLIT_DEFAULT: usize = 1_000;
/// Not calibrated for 16-bit words: the formatter keeps every split on the
/// regular division path there.
#[cfg(any(force_bits = "16", target_pointer_width = "16"))]
const THRESHOLD_BARRETT_SPLIT_DEFAULT: usize = usize::MAX;

/// The divisor length, in words, at which a [`crate::fast_div::ConstDivisor`]
/// prepared with a reciprocal (`new_with_reciprocal`) prepares the
/// quotient-sized kind of [`barrett`]: preparation can cost one regular
/// division, and where the engine engages it wins from the first
/// reduction. Below the threshold the plain kernels measure level with or
/// better than a divisor-sized reciprocal, so none is prepared.
///
/// Measured on a Ryzen 5 7535U (64-bit words, reductions of random words,
/// best of three batches, against both the plain divisor and the
/// divisor-sized reciprocal): 505 words is a wash (+9 % for the quotient-sized
/// kind over the plain divisor at twice the length), 640 words a three-way
/// tie, 760 words −12 % against the plain divisor and −8 % against the
/// divisor-sized kind, 1010 words −25 % and −18 %, 4040 words −54 % and −24 %
/// — flat across ratios from twice the length to 32 times it.
#[cfg(not(any(
    force_bits = "16",
    force_bits = "32",
    target_pointer_width = "16",
    target_pointer_width = "32"
)))]
const THRESHOLD_BARRETT_PREPARE_DEFAULT: usize = 760;
/// On narrower words preparation is disabled by default.
#[cfg(any(
    force_bits = "16",
    force_bits = "32",
    target_pointer_width = "16",
    target_pointer_width = "32"
))]
const THRESHOLD_BARRETT_PREPARE_DEFAULT: usize = usize::MAX;

/// Environment-variable overrides for the division thresholds.
///
/// When the `tuning` feature is active the user may set
/// `DASHU_THRESHOLD_SIMPLE_DIV` to override the compile-time default. Values
/// below [`simple::MIN_LEN`] are clamped to that constant.
///
/// `DASHU_THRESHOLD_BARRETT_SPLIT` sets the formatter's reciprocal floor:
/// `0` keeps every split on the regular division path, other values are
/// clamped to [`barrett::MIN_WORDS`].
pub(crate) mod threshold {
    #[inline]
    pub fn simple() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_SIMPLE_DIV") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(super::simple::MIN_LEN);
                }
            }
        }
        super::THRESHOLD_SIMPLE_DEFAULT
    }

    /// The formatter's reciprocal floor, or `0` for no reciprocal splits.
    #[inline]
    pub fn barrett_split() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_BARRETT_SPLIT") {
                if let Ok(v) = s.parse::<usize>() {
                    return if v == 0 {
                        0
                    } else {
                        v.max(super::barrett::MIN_WORDS)
                    };
                }
            }
        }
        super::THRESHOLD_BARRETT_SPLIT_DEFAULT
    }

    /// The divisor length at which a prepared const divisor takes the
    /// quotient-sized reciprocal ([`super::barrett`]); smaller divisors keep
    /// the plain kernels. `0` keeps every divisor on the plain kernels;
    /// other values are clamped to [`super::barrett::MIN_WORDS`].
    #[inline]
    pub fn barrett_prepare() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_BARRETT_PREPARE") {
                if let Ok(v) = s.parse::<usize>() {
                    return if v == 0 {
                        usize::MAX
                    } else {
                        v.max(super::barrett::MIN_WORDS)
                    };
                }
            }
        }
        super::THRESHOLD_BARRETT_PREPARE_DEFAULT
    }
}

/// Normalize a divisor represented as words.
///
/// Returns (shift, fast division for the top words).
#[inline]
pub(crate) fn normalize(words: &mut [Word]) -> (u32, FastDivideNormalized2) {
    let shift = words.last().unwrap().leading_zeros();
    debug_assert_zero!(shift::shl_in_place(words, shift));
    let top_words = highest_dword(words);
    (shift, FastDivideNormalized2::new(top_words))
}

/// words = words / rhs
///
/// rhs must be non-zero
///
/// Returns words % rhs. Panics if `words` is empty.
#[must_use]
pub fn div_by_word_in_place(words: &mut [Word], rhs: Word) -> Word {
    debug_assert!(rhs != 0 && !words.is_empty());

    if rhs == 1 {
        return 0;
    } else if rhs.is_power_of_two() {
        let shift = rhs.trailing_zeros();
        let rem = shift::shr_in_place(words, shift);
        return rem >> (WORD_BITS - shift);
    }

    let shift = rhs.leading_zeros();
    let fast_div_rhs = FastDivideNormalized::new(rhs << shift);
    fast_div_by_word_in_place(words, shift, fast_div_rhs)
}

/// words = words / rhs
///
/// Returns words % rhs.
#[must_use]
pub(crate) fn fast_div_by_word_in_place(
    words: &mut [Word],
    shift: u32,
    fast_div_rhs: FastDivideNormalized,
) -> Word {
    let mut rem = shift::shl_in_place(words, shift);

    for word in words.iter_mut().rev() {
        let a = double_word(*word, rem);
        let (q, r) = fast_div_rhs.div_rem_2by1(a);
        *word = q;
        rem = r;
    }
    rem >> shift
}

/// Panics if `words` is empty
pub const fn rem_by_word(words: &[Word], rhs: Word) -> Word {
    debug_assert!(rhs != 0 && !words.is_empty());

    // shortcut
    if rhs.is_power_of_two() {
        return words[0] & (rhs - 1);
    }

    // calculate remainder without normalizing the words
    let shift = rhs.leading_zeros();
    let fast_div_rhs = FastDivideNormalized::new(rhs << shift);
    let rem = fast_rem_by_normalized_word(words, fast_div_rhs);

    // normalize the remainder
    let a = extend_word(rem) << shift;
    let (_, rem) = fast_div_rhs.div_rem_2by1(a);
    rem >> shift
}

pub(crate) const fn fast_rem_by_normalized_word(
    words: &[Word],
    fast_div_rhs: FastDivideNormalized,
) -> Word {
    debug_assert!(!words.is_empty());

    // first calculate the highest remainder
    let (last, words_lo) = split_hi_word(words);
    let mut rem = fast_div_rhs.div_rem_1by1(last).1;

    // then iterate through the words. Use a manual loop because for loop is not yet const.
    let mut i = words_lo.len();
    while i > 0 {
        i -= 1;
        let a = double_word(words_lo[i], rem);
        rem = fast_div_rhs.div_rem_2by1(a).1;
    }

    rem
}

/// words = words / rhs
///
/// rhs must not fit in a word, there could be one leading zero in words.
///
/// Returns words % rhs. Panics if `words` is too short (<= 2 words)
pub fn div_by_dword_in_place(words: &mut [Word], rhs: DoubleWord) -> DoubleWord {
    debug_assert!(rhs > Word::MAX as DoubleWord, "call div_by_word_in_place when rhs is small");
    debug_assert!(words.len() >= 2);

    if rhs.is_power_of_two() {
        let first = shift::shr_in_place_one_word(words);
        let shift = rhs.trailing_zeros() - WORD_BITS;
        if shift == 0 {
            return extend_word(first);
        } else {
            let n2 = shift::shr_in_place(words, shift);
            let (n1, n0) = shr_word(first, shift);
            return double_word(n0, n1 | n2) >> (WORD_BITS - shift);
        }
    }

    let shift = rhs.leading_zeros();
    debug_assert!(shift < WORD_BITS); // high word of rhs must not be zero
    let fast_div_rhs = FastDivideNormalized2::new(rhs << shift);
    fast_div_by_dword_in_place(words, shift, fast_div_rhs)
}

/// words = words / rhs
///
/// Returns words % rhs.
#[must_use]
pub(crate) fn fast_div_by_dword_in_place(
    words: &mut [Word],
    shift: u32,
    fast_div_rhs: FastDivideNormalized2,
) -> DoubleWord {
    debug_assert!(words.len() >= 2 && shift < WORD_BITS);
    let hi = shift::shl_in_place(words, shift);

    // first div [hi, last word, second last word] by rhs
    let (top_hi, words_lo) = words.split_last_mut().unwrap();
    let (top_lo, words_lo) = words_lo.split_last_mut().unwrap();
    let (q, mut rem) = fast_div_rhs.div_rem_3by2(*top_lo, double_word(*top_hi, hi));
    *top_hi = 0;
    *top_lo = q;

    // chunk the words into double words, and do 4by2 divisions
    let mut dwords = words_lo.rchunks_exact_mut(2);
    for chunk in &mut dwords {
        let dword = lowest_dword(chunk);
        let (q, new_rem) = fast_div_rhs.div_rem_4by2(dword, rem);
        let (new_lo, new_hi) = split_dword(q);
        *chunk.first_mut().unwrap() = new_lo;
        *chunk.last_mut().unwrap() = new_hi;
        rem = new_rem;
    }

    // there might be a single word left, do a 3by2 division
    let r = dwords.into_remainder();
    if !r.is_empty() {
        debug_assert!(r.len() == 1);
        let r0 = r.first_mut().unwrap();
        let (q, new_rem) = fast_div_rhs.div_rem_3by2(*r0, rem);
        *r0 = q;
        rem = new_rem;
    }

    rem >> shift
}

/// words % rhs, panics if `words` is too short (<= 2 words) or rhs fits in a single Word.
pub const fn rem_by_dword(words: &[Word], rhs: DoubleWord) -> DoubleWord {
    debug_assert!(rhs > Word::MAX as DoubleWord, "call div_by_word_in_place when rhs is small");
    debug_assert!(words.len() >= 2);

    if rhs.is_power_of_two() {
        return double_word(words[0], words[1]) & (rhs - 1);
    }

    // calculate remainder without normalizing the words
    let shift = rhs.leading_zeros();
    debug_assert!(shift < WORD_BITS);
    let fast_div_rhs = FastDivideNormalized2::new(rhs << shift);
    let rem = fast_rem_by_normalized_dword(words, fast_div_rhs);

    // normalize the remainder
    let (a0, a1, a2) = shl_dword(rem, shift);
    let (_, rem) = fast_div_rhs.div_rem_3by2(a0, double_word(a1, a2));
    rem >> shift
}

pub(crate) const fn fast_rem_by_normalized_dword(
    words: &[Word],
    fast_div_rhs: FastDivideNormalized2,
) -> DoubleWord {
    debug_assert!(words.len() >= 2);

    // first calculate the highest remainder
    let mut i = words.len() - 1;
    let top_dword = double_word(words[i - 1], words[i]);
    let mut rem = fast_div_rhs.div_rem_2by2(top_dword).1;

    // then iterate through the words
    // chunk the words into double words, and do 4by2 divisions
    while i > 2 {
        i -= 2;
        let top_dword = double_word(words[i - 1], words[i]);
        rem = fast_div_rhs.div_rem_4by2(top_dword, rem).1;
    }

    // there might be a single word left, do a 3by2 division
    if i == 2 {
        rem = fast_div_rhs.div_rem_3by2(words[0], rem).1
    }

    rem
}

/// The division kernel selected for a shape.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum DivRoute {
    Simple,
    DivideConquer,
}

/// Divide-and-conquer is taken when both the divisor and the quotient are
/// longer than the simple threshold; shared by the router and memory budget.
#[inline]
fn div_rem_route(lhs_len: usize, rhs_len: usize) -> DivRoute {
    if rhs_len <= threshold::simple() || lhs_len - rhs_len <= threshold::simple() {
        DivRoute::Simple
    } else {
        DivRoute::DivideConquer
    }
}

/// Memory requirement for division.
pub fn memory_requirement_exact(lhs_len: usize, rhs_len: usize) -> Layout {
    assert!(lhs_len >= rhs_len && rhs_len >= 2);
    match div_rem_route(lhs_len, rhs_len) {
        DivRoute::Simple => memory::zero_layout(),
        DivRoute::DivideConquer => divide_conquer::memory_requirement_exact(lhs_len, rhs_len),
    }
}

/// Divide lhs by rhs, replacing the top words of lhs by the quotient and the
/// bottom words of lhs by the remainder.
///
/// `lhs = [lhs % rhs, lhs / rhs]`
///
/// `rhs` must have at least 2 words and be normalized (the top bit must be 1).
/// `lhs` must be pre-applied the shift from fast_div_rhs_top.
///
/// Returns carry in the quotient. It is at most 1 because rhs is normalized.
#[must_use]
pub(crate) fn div_rem_in_place(
    lhs: &mut [Word],
    rhs: &[Word],
    fast_div_rhs_top: FastDivideNormalized2,
    memory: &mut Memory,
) -> bool {
    debug_assert!(lhs.len() >= rhs.len() && rhs.len() >= 2);

    match div_rem_route(lhs.len(), rhs.len()) {
        DivRoute::Simple => simple::div_rem_in_place(lhs, rhs, fast_div_rhs_top),
        DivRoute::DivideConquer => {
            divide_conquer::div_rem_in_place(lhs, rhs, fast_div_rhs_top, memory)
        }
    }
}

/// Divide lhs by rhs, replacing the top words of lhs by the quotient and the
/// bottom words of lhs by the remainder.
///
/// `lhs = [lhs % rhs, lhs / rhs]`
///
/// `rhs` must have at least 2 words and be normalized (the top bit must be 1).
/// `lhs` should not be preprocessed, it will be shifted by this function
///
/// Returns carry in the quotient. It is at most 1 because rhs is normalized.
/// To get the actual remainder, the remainder should be shifted back.
pub(crate) fn div_rem_unshifted_in_place(
    lhs: &mut [Word],
    rhs: &[Word],
    shift: u32,
    fast_div_rhs_top: FastDivideNormalized2,
    memory: &mut Memory,
) -> Word {
    // prerequisite: let (shift, fast_div_rhs_top) = normalize(rhs);
    let lhs_carry = shift::shl_in_place(lhs, shift);
    let mut q_top = if lhs_carry > 0 {
        div_rem_highest_word(lhs_carry, lhs, rhs, fast_div_rhs_top)
    } else {
        0
    };
    let overflow = div_rem_in_place(lhs, rhs, fast_div_rhs_top, memory);
    q_top += overflow as Word;
    q_top
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::arch::word::Word;
    use crate::memory::MemoryAllocation;
    use crate::test_utils::pattern_words;
    use crate::ubig::UBig;

    /// Dispatch engagement: both sides of the simple/divide-conquer switch
    /// (on either criterion), matching memory layouts, and fixed-operand
    /// quotient/remainder reconstruction.
    #[test]
    fn div_dispatch_engages_both_sides() {
        let t = threshold::simple();
        let long = 2 * t + 10;
        let long_rhs = t + 1;

        // Short divisor criterion.
        assert_eq!(div_rem_route(long, t), DivRoute::Simple);
        assert_eq!(memory_requirement_exact(long, t).size(), 0);
        // Short quotient criterion with a long divisor.
        assert_eq!(div_rem_route(long_rhs + t, long_rhs), DivRoute::Simple);
        // Both divisor and quotient exceed the threshold.
        assert_eq!(div_rem_route(2 * long_rhs, long_rhs), DivRoute::DivideConquer);
        let dc_rhs = 2 * t + 1;
        let dc_lhs = 2 * dc_rhs;
        assert_eq!(div_rem_route(dc_lhs, dc_rhs), DivRoute::DivideConquer);
        assert_eq!(
            memory_requirement_exact(dc_lhs, dc_rhs),
            divide_conquer::memory_requirement_exact(dc_lhs, dc_rhs)
        );
        assert!(memory_requirement_exact(dc_lhs, dc_rhs).size() > 0);

        for (lhs_len, rhs_len, expected) in [
            (long, t, DivRoute::Simple),
            (2 * long_rhs, long_rhs, DivRoute::DivideConquer),
        ] {
            let mut rhs = pattern_words(rhs_len, 0x0123_4567_89ab_cdef);
            let top = rhs.last_mut().unwrap();
            *top |= 1 << (Word::BITS - 1); // normalized divisor
            let mut lhs = pattern_words(lhs_len, 0xfedc_ba98_7654_3211);
            let original = UBig::from_words(&lhs);
            let denom = UBig::from_words(&rhs);

            let mut allocation = MemoryAllocation::new(memory_requirement_exact(lhs_len, rhs_len));
            let carry = div_rem_in_place(
                &mut lhs,
                &rhs,
                FastDivideNormalized2::new(highest_dword(&rhs)),
                &mut allocation.memory(),
            );
            assert_eq!(div_rem_route(lhs_len, rhs_len), expected);

            let remainder = UBig::from_words(&lhs[..rhs_len]);
            let mut quotient = UBig::from_words(&lhs[rhs_len..]);
            if carry {
                quotient += UBig::ONE << (WORD_BITS as usize * (lhs_len - rhs_len));
            }
            assert!(remainder < denom, "remainder too large for {lhs_len}/{rhs_len}");
            assert_eq!(quotient * &denom + &remainder, original);
        }
    }
}
