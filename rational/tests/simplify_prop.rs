//! Property tests for rational simplification and Diophantine approximation.
//!
//! These replace the broad fixed sweeps in `tests/simplify.rs`: the bounded
//! enumerations are kept there as regression anchors, while these properties
//! search the same space with shrinking.

use dashu_base::{Approximation::*, Sign::*};
use dashu_int::{IBig, UBig};
use dashu_ratio::RBig;
use proptest::prelude::*;

mod helpers;

/// A rational in `[-2, 2]` with denominator up to 24, like the fixed Farey sweep.
fn farey_probe() -> impl Strategy<Value = RBig> {
    (1u32..=24).prop_flat_map(|den| {
        (-2 * den as i32..=2 * den as i32)
            .prop_map(move |num| RBig::from_parts(num.into(), den.into()))
    })
}

/// Random finite `f64` bit patterns (NaN and infinities are filtered out).
fn finite_f64() -> impl Strategy<Value = f64> {
    any::<u64>()
        .prop_map(f64::from_bits)
        .prop_filter("finite float", |f| f.is_finite())
}

/// Random finite `f32` bit patterns (NaN and infinities are filtered out).
fn finite_f32() -> impl Strategy<Value = f32> {
    any::<u32>()
        .prop_map(f32::from_bits)
        .prop_filter("finite float", |f| f.is_finite())
}

// Calibrated for the default per-PR run; adjust all blocks together with DASHU_PROPTEST_SCALE.
const BASE_CASES: u32 = 4096;

proptest! {
    #![proptest_config(helpers::proptest_config(BASE_CASES))]

    /// `simplest_in` agrees with the bounded enumeration on both endpoint orders.
    #[test]
    fn simplest_in_against_search(
        lower in helpers::bounded_rbig_strategy(6, 6),
        upper in helpers::bounded_rbig_strategy(6, 6),
    ) {
        prop_assume!(lower != upper);
        let (lower, upper) = if lower < upper { (lower, upper) } else { (upper, lower) };
        let expected = helpers::simplest_in_by_search(&lower, &upper);
        prop_assert_eq!(
            RBig::simplest_in(lower.clone(), upper.clone()),
            expected.clone()
        );
        prop_assert_eq!(RBig::simplest_in(upper.clone(), lower.clone()), expected);
    }

    /// `next_up` / `next_down` / `nearest` agree with the Farey enumeration and
    /// satisfy the documented error bounds.
    #[test]
    fn farey_neighbours_against_search(limit in 1u32..=9, x in farey_probe()) {
        let farey = helpers::farey_fractions(limit);
        let limit = UBig::from(limit);
        let up = farey.iter().find(|f| **f > x).unwrap();
        let down = farey.iter().rev().find(|f| **f < x).unwrap();
        prop_assert_eq!(x.next_up(&limit), up.clone());
        prop_assert_eq!(x.next_down(&limit), down.clone());

        let nearest = x.nearest(&limit);
        if x.denominator() <= &limit {
            prop_assert_eq!(nearest.clone(), Exact(x.clone()));
        } else if &x - down <= up - &x {
            // a tie goes to the lesser candidate
            prop_assert_eq!(nearest.clone(), Inexact(down.clone(), Negative));
        } else {
            prop_assert_eq!(nearest.clone(), Inexact(up.clone(), Positive));
        }

        // the documented error bounds (inclusive)
        let bound = RBig::from_parts(IBig::ONE, limit.clone());
        prop_assert!(up - &x <= bound && &x - down <= bound);
        let diff = nearest.value() - &x;
        let abs_diff = if diff < RBig::ZERO { -diff } else { diff };
        prop_assert!(abs_diff <= bound / RBig::from(2));
    }

    /// `simplest_from_f64` rounds back to the input and is never less simple than
    /// the exact rational value of the float.
    #[test]
    fn simplest_from_f64_roundtrip(f in finite_f64()) {
        let r = RBig::simplest_from_f64(f).unwrap();
        prop_assert_eq!(r.to_f64().value(), f, "f={:e} -> {}", f, r);
        prop_assert!(
            !RBig::try_from(f).unwrap().is_simpler_than(&r),
            "f={:e} -> {}",
            f,
            r
        );
        prop_assert_eq!(RBig::simplest_from_f64(-f), Some(-r));
    }

    /// `simplest_from_f32` rounds back to the input and is never less simple than
    /// the exact rational value of the float.
    #[test]
    fn simplest_from_f32_roundtrip(f in finite_f32()) {
        let r = RBig::simplest_from_f32(f).unwrap();
        prop_assert_eq!(r.to_f32().value(), f, "f={:e} -> {}", f, r);
        prop_assert!(
            !RBig::try_from(f).unwrap().is_simpler_than(&r),
            "f={:e} -> {}",
            f,
            r
        );
        prop_assert_eq!(RBig::simplest_from_f32(-f), Some(-r));
    }
}
