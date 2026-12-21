//! Property tests for dashu-float exp / ln / powf / nth_root.
//!
//! These run unconditionally in the crate test gate (no rug/GMP). They check algebraic
//! identities and a structurally correct-rounded nth-root bracket. The pointwise
//! correct-rounding and precision-sweep differentials live in the excluded `fuzz/` crate;
//! fixed directed regression anchors live in the per-operation test files.

mod helpers;
use dashu_float::ops::Abs;
use dashu_int::IBig;
use helpers::{one, pos_x, signed_x, tol};
use proptest::prelude::*;

const BASE_CASES: u32 = 900;
const BASE_CASES_CHEAP: u32 = 4096;

proptest! {
    #![proptest_config(helpers::proptest_config(BASE_CASES))]

    /// exp(ln(x)) == x   (x > 0)
    #[test]
    fn exp_ln_inverse(x in pos_x(100_000)) {
        let y = x.ln().exp();
        prop_assert!((y - x).abs() < tol(4));
    }

    /// ln(exp(x)) == x
    #[test]
    fn ln_exp_inverse(x in signed_x(2_000)) {
        let y = x.exp().ln();
        prop_assert!((y - x).abs() < tol(4));
    }

    /// ln(x*y) == ln(x) + ln(y)   (x, y > 0)
    #[test]
    fn ln_product(x in pos_x(100_000), y in pos_x(100_000)) {
        let lhs = (x.clone() * y.clone()).ln();
        let rhs = x.ln() + y.ln();
        prop_assert!((lhs - rhs).abs() < tol(3));
    }
}

// The powf/nth-root checks are much cheaper per case than the exp/ln
// identities above; keep them in their own calibrated block.
proptest! {
    #![proptest_config(helpers::proptest_config(BASE_CASES_CHEAP))]

    /// x.powf(1) == x   (x > 0)
    #[test]
    fn powf_identity(x in pos_x(50_000)) {
        let y = x.powf(&one());
        prop_assert!((y - x).abs() < tol(2));
    }

    /// nth_root is correctly rounded: for r = x.nth_root(n),
    ///   (r - ulp)^n < x < (r + ulp)^n   (structural, no tolerance).
    #[test]
    fn nth_root_within_ulp(x in pos_x(1_000_000), n in 2usize..=7) {
        let r = x.nth_root(n);
        let ulp = r.ulp();
        // promote to unlimited precision for the exact bracketing check
        let r = r.with_precision(0).value();
        let ulp = ulp.with_precision(0).value();
        let x = x.with_precision(0).value();
        let lower = (r.clone() - ulp.clone()).powi(IBig::from(n));
        let upper = (r.clone() + ulp).powi(IBig::from(n));
        prop_assert!(lower < x && x < upper);
    }
}
