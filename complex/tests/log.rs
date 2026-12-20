//! Fixed and directed tests for complex natural logarithm.

mod helpers;
use dashu_base::Sign;
use dashu_cmplx::{CBig, FBig};
use dashu_float::round::mode;
use dashu_float::Repr;
use helpers::within_ulps;

type C = CBig<mode::HalfAway, 10>;
type F = FBig<mode::HalfAway, 10>;

#[test]
fn ln_one_is_zero() {
    // Use a *limited*-precision input — `log` rejects unlimited precision (it would otherwise
    // silently compute at the fixed `LOG_GUARD`).
    assert!(cbig!(1, 0).ln() == C::ZERO);
}

#[test]
fn ln_exp_roundtrip() {
    // ln(exp z) ≈ z (the imaginary 1 sits inside ]-π, π], so no 2πi wrap)
    let z = cbig!(1, 1);
    let l = z.exp().ln();
    let (zr, zi) = z.into_parts();
    let (lr, li) = l.into_parts();
    assert!(within_ulps(&zr, &lr, 16));
    assert!(within_ulps(&zi, &li, 16));
}

#[test]
fn ln_zero_is_neg_infinity() {
    let l = C::ZERO.ln();
    assert!(l.re().is_infinite());
    assert_eq!(l.re().sign(), Sign::Negative);
}

// log on an unlimited-precision CBig must panic, not silently compute at LOG_GUARD digits
// (the `log(0)` / `log(∞)` shortcuts above are exact, so they don't hit this).
#[test]
#[should_panic(expected = "precision cannot be 0")]
fn complex_log_unlimited_precision_panics() {
    let _ = C::ONE.ln();
}

#[test]
fn log_signed_zero() {
    // Annex-G signed-zero cases: `clog(-0 ± i·0) = -∞ + i·±π`, and the exact `+0` imaginary
    // part carries the imaginary part's sign for a positive-real zero.
    let fctx = dashu_float::Context::<mode::HalfAway>::new(53);
    let (neg0, pos0) = (F::from_repr(Repr::neg_zero(), fctx), F::from_repr(Repr::zero(), fctx));
    let pi53 = F::pi(53);
    // clog(-0 + i·0) = -∞ + i·π
    let l = C::from_parts(neg0.clone(), pos0.clone()).ln();
    assert!(l.re().is_infinite() && l.re().sign() == Sign::Negative);
    assert_eq!(l.im(), pi53.repr());
    // clog(-0 − i·0) = -∞ − i·π
    let l = C::from_parts(neg0.clone(), neg0.clone()).ln();
    assert!(l.re().is_infinite() && l.re().sign() == Sign::Negative);
    assert_eq!(l.im(), (-pi53).repr());
    // clog(+0 − i·0) = -∞ − i·0
    let l = C::from_parts(pos0.clone(), neg0.clone()).ln();
    assert!(l.re().is_infinite() && l.re().sign() == Sign::Negative);
    assert!(l.im().is_neg_zero());
    // clog(+0 + i·0) = -∞ + i·0
    let l = C::from_parts(pos0.clone(), pos0).ln();
    assert!(l.re().is_infinite() && l.re().sign() == Sign::Negative);
    assert!(l.im().is_pos_zero());
}
