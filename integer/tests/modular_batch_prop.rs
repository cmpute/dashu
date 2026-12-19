//! Property tests for `invert_batch` against the per-element inverse and the exact gcd.
//!
//! Moduli and elements are generated across the Single, Double and Large representations.
//! About a quarter of the elements are zeros, so the recovery bisection runs as often as
//! the happy path, and elements above the modulus exercise the wrapping reduce.

mod helpers;

use dashu_int::{UBig, Word};
use helpers::{check_batch_barrett, cross_check_batch_monty};
use proptest::prelude::*;

/// An unsigned big number from a little-endian word vector, leading zeros dropped.
fn ubig_from_words(words: Vec<Word>) -> UBig {
    let end = words.iter().rposition(|&w| w != 0).map_or(0, |i| i + 1);
    UBig::from_words(&words[..end])
}

fn moduli() -> impl Strategy<Value = UBig> {
    prop::collection::vec(any::<Word>(), 1..=6).prop_map(|words| match ubig_from_words(words) {
        m if m.is_zero() => UBig::ONE,
        m => m,
    })
}

/// Elements: a uniform value from up to four words (mostly below the modulus, sometimes
/// sharing a factor with it), with a quarter forced to zero.
fn elements() -> impl Strategy<Value = UBig> {
    prop::bool::weighted(0.25).prop_flat_map(|zero| {
        prop::collection::vec(any::<Word>(), 0..=4).prop_map(move |words| {
            if zero {
                UBig::ZERO
            } else {
                ubig_from_words(words)
            }
        })
    })
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(256))]

    #[test]
    fn batch_matches_per_element(
        m in moduli(),
        xs in prop::collection::vec(elements(), 0..=24),
    ) {
        check_batch_barrett(&m, &xs);
        cross_check_batch_monty(&m, &xs);
    }
}
