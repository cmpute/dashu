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
//! Operand sizes are bounded to 24 words to keep the shrinking reference walk
//! fast; the double word guess path (operands of 300+ words) is exercised by
//! the stress tests in `gcd.rs`.

mod helpers;

use dashu_int::{UBig, Word};
use helpers::check_partial_euclid;
use proptest::prelude::*;

/// Bounds covering the interesting crossing points of the sequence.
fn bounds_for(a: &UBig, b: &UBig) -> Vec<UBig> {
    let mut bounds = vec![UBig::ZERO, a >> 1usize, a >> 2usize];
    bounds.push(a / UBig::from(3u8));
    if b > &UBig::ZERO {
        bounds.push(b - UBig::ONE);
    }
    bounds.push(b.clone());
    bounds
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(256))]

    #[test]
    fn partial_euclid_matches_reference(
        a_words in prop::collection::vec(any::<Word>(), 1..=24),
        b_words in prop::collection::vec(any::<Word>(), 1..=24),
        c_words in prop::collection::vec(any::<Word>(), 1..=24),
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
