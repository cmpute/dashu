//! Property tests for `PartialEuclid::partial_euclid` against a naive
//! Euclid-sequence reference walker.
//!
//! Every case verifies the returned pair equals the exact first crossing pair
//! of the standard sequence (`prev > bound >= curr` included), which is what
//! Cornacchia's method requires. Besides uniform operands, near-equal operands
//! and all-ones shapes are covered separately: they produce long runs of small
//! quotients, so the Lehmer guess composes many sub-steps per iteration and
//! the bound-aware margin inside the guess is stressed the most.
//!
//! The blocks on uniform operands are bounded to 24 words to keep the
//! shrinking reference walk fast. Larger operands (up to the recursion of the
//! half reduction) are covered against an oracle that knows the sequence by
//! construction: a Euclid sequence built backwards from generated quotients
//! crosses a bound at a known pair. The double word guess path (operands of
//! 300+ words) is exercised by the fixed tests in `gcd.rs`.

mod helpers;

use dashu_int::ops::PartialEuclid;
use dashu_int::{IBig, UBig, Word};
use helpers::{
    check_against_sequence, check_partial_euclid, euclid_backwards, oracle_bounds,
    partial_euclid_ref,
};
use proptest::prelude::*;

/// Bounds covering the interesting crossing points of the sequence.
fn bounds_for(a: &UBig, b: &UBig) -> Vec<UBig> {
    let mut bounds = vec![UBig::ZERO, a >> 1usize, a >> 2usize];
    bounds.push(a / ubig!(3));
    if b > &UBig::ZERO {
        bounds.push(b - UBig::ONE);
    }
    bounds.push(b.clone());
    bounds
}

const BASE_CASES: u32 = 4096;
/// The large blocks run a few partial Euclid walks of thousands of bits each.
const LARGE_BASE_CASES: u32 = 256;

proptest! {
    #![proptest_config(helpers::proptest_config(BASE_CASES))]

    #[test]
    fn partial_euclid_matches_reference(
        a_words in prop::collection::vec(any::<Word>(), 1..=24),
        b_words in prop::collection::vec(any::<Word>(), 1..=24),
        c_words in prop::collection::vec(any::<Word>(), 1..=24),
        signed_a in proptest::bool::ANY,
        signed_b in proptest::bool::ANY,
    ) {
        let mut a_words = a_words;
        *a_words.last_mut().unwrap() |= 1; // a is non-zero
        let a = UBig::from_words(&a_words);
        let b = UBig::from_words(&b_words) % &a;
        let bound = UBig::from_words(&c_words) % &a;

        for bound in bounds_for(&a, &b) {
            check_partial_euclid(&a, &b, &bound);
        }
        check_partial_euclid(&a, &b, &bound);

        // the IBig path runs the sequence on the magnitudes: any sign
        // combination must return the same unsigned pair
        let ia = if signed_a { -IBig::from(a.clone()) } else { IBig::from(a.clone()) };
        let ib = if signed_b { -IBig::from(b.clone()) } else { IBig::from(b.clone()) };
        let (prev, curr) = ia.partial_euclid(ib, &bound);
        let (ref_prev, ref_curr) = partial_euclid_ref(&a, &b, &bound);
        assert_eq!((prev, curr), (ref_prev, ref_curr));
    }

    #[test]
    fn partial_euclid_near_equal(
        a_words in prop::collection::vec(any::<Word>(), 1..=24),
        delta in 1u64..=4096u64,
    ) {
        let mut a_words = a_words;
        *a_words.last_mut().unwrap() |= 1;
        let a = UBig::from_words(&a_words);
        let delta = UBig::from(delta);
        if a <= delta {
            return Ok(()); // keep b positive and near-equal
        }
        let b = &a - &delta; // small first quotient -> long quotient-1 chains

        for bound in bounds_for(&a, &b) {
            check_partial_euclid(&a, &b, &bound);
        }
    }

    #[test]
    fn partial_euclid_all_ones(k in 4usize..=800usize, j in 0usize..=800usize) {
        // (2^k - 1, 2^j - 1) walks the sequence with many small quotients
        let hi = k.max(j);
        let lo = k.min(j);
        let lo = if lo >= hi { hi - 1 } else { lo }; // keep a > b strictly
        let a = (UBig::ONE << hi) - UBig::ONE;
        let b = (UBig::ONE << lo) - UBig::ONE; // zero when lo == 0

        for bound in bounds_for(&a, &b) {
            check_partial_euclid(&a, &b, &bound);
        }
    }
}

proptest! {
    #![proptest_config(helpers::proptest_config(LARGE_BASE_CASES))]

    /// Uniform operands of 40 to 80 words against the naive walk: the sizes
    /// stay below the double word guess of the Lehmer rounds (300 words) and
    /// the recursion of the half reduction, and extend the shrinking-walk
    /// coverage of the word guess well past the 24 words of the blocks above.
    /// The double word rounds under a certified margin are covered by the
    /// 200-word threshold case of `tuning.rs`.
    #[test]
    fn partial_euclid_large_uniform(
        a_words in prop::collection::vec(any::<Word>(), 40..=80),
        b_words in prop::collection::vec(any::<Word>(), 40..=80),
        c_words in prop::collection::vec(any::<Word>(), 40..=80),
    ) {
        let mut a_words = a_words;
        *a_words.last_mut().unwrap() |= 1;
        let a = UBig::from_words(&a_words);
        let b = UBig::from_words(&b_words) % &a;
        prop_assume!(b > UBig::ZERO);
        let bound = UBig::from_words(&c_words) % &a;

        for bound in bounds_for(&a, &b) {
            check_partial_euclid(&a, &b, &bound);
        }
        check_partial_euclid(&a, &b, &bound);
    }

    /// Generated quotient patterns against the backward-built oracle: the
    /// quotients alternate between small ones (long chains of unit steps,
    /// like the Fibonacci pair) and wide ones (few, huge steps).
    #[test]
    fn partial_euclid_large_quotient_patterns(
        width in 1u32..=60,
        small_mod in 0u64..=3,
        raw in prop::collection::vec(any::<u64>(), 3600),
    ) {
        // Enough quotients for the sequence to exceed 2000 bits (in expectation):
        // a wide quotient contributes at least `width - 2` bits, a small one
        // (1 to 3) about 0.86, and the small ones take every `small_mod`-th place.
        let wide_bits = if width == 1 { 500 } else { (1000 * width as usize - 2000).max(1000) };
        let (wide, small) = match small_mod {
            0 => (1000, 0),
            s => (1000 - 1000 / s as usize, 1000 / s as usize),
        };
        let bits_per_quotient = (wide * wide_bits + small * 861) / 1000;
        let count = (2_600_000 / bits_per_quotient).clamp(60, raw.len());
        let quotients: Vec<UBig> = raw[..count]
            .iter()
            .enumerate()
            .map(|(i, &q)| {
                if small_mod > 0 && i % small_mod as usize == 0 {
                    UBig::from(1 + q % 3)
                } else {
                    UBig::from(1 + q % (1 << width))
                }
            })
            .collect();
        let sequence = euclid_backwards(&quotients, (2, 1));
        // only the unit-quotient chains can still fall short
        prop_assume!(sequence[0].bit_len() > 2000);
        check_against_sequence(&sequence, &oracle_bounds(&sequence));
    }
}
