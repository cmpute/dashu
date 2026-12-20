//! Fixed and identity tests for complex hyperbolic functions.
//!
//! Correctness/rounding against MPC is owned by `fuzz/tests/cmplx_transcendental.rs`
//! (hyperbolic functions use the documented `CLOSE_K` tolerance).

mod helpers;
use dashu_base::AbsOrd;
use dashu_cmplx::{CBig, FBig};
use dashu_float::round::mode;
use dashu_float::Repr;
use helpers::within_ulps;

type C = CBig<mode::HalfAway, 10>;
type F = FBig<mode::HalfAway, 10>;

fn within_parts(a: &C, b: &C, k: u32) -> bool {
    let (ar, ai) = a.clone().into_parts();
    let (br, bi) = b.clone().into_parts();
    within_ulps(&ar, &br, k) && within_ulps(&ai, &bi, k)
}

#[test]
fn sinh_zero_is_zero() {
    // `C::ZERO` is unlimited-precision — the exact zero shortcut must not trip the
    // limited-precision check.
    assert!(C::ZERO.sinh() == C::ZERO);
}

#[test]
fn cosh_zero_is_one() {
    assert!(C::ZERO.cosh() == C::ONE);
}

#[test]
fn sinh_cosh_zero_is_zero_one() {
    let (s, c) = C::ZERO.sinh_cosh();
    assert!(s == C::ZERO);
    assert!(c == C::ONE);
}

#[test]
fn tanh_zero_is_zero() {
    assert!(C::ZERO.tanh() == C::ZERO);
}

#[test]
fn sinh_cosh_identity() {
    // cosh²z - sinh²z = 1 (small z, so no cancellation against 1)
    let z = cbig!(1, 1);
    let (s, co) = z.sinh_cosh();
    let diff = &co.sqr() - &s.sqr();
    let (re, im) = diff.into_parts();
    assert!((re.clone() - F::ONE)
        .abs_cmp(&F::from_parts(1.into(), -12))
        .is_le());
    assert!(im.abs_cmp(&F::from_parts(1.into(), -12)).is_le());
}

#[test]
fn sinh_i_is_i_sin() {
    // sinh(i·z) = i·sin(z) for a limited-precision z — cross-checks the hyperbolic against
    // the independently-certified circular sin.
    let z = cbig!(1, 1);
    let lhs = z.mul_i(false).sinh();
    let rhs = z.sin().mul_i(false);
    assert!(within_parts(&lhs, &rhs, 16));
}

#[test]
fn cosh_i_is_cos() {
    // cosh(i·z) = cos(z)
    let z = cbig!(1, 1);
    let lhs = z.mul_i(false).cosh();
    let rhs = z.cos();
    assert!(within_parts(&lhs, &rhs, 16));
}

#[test]
fn tanh_i_is_i_tan() {
    // tanh(i·z) = i·tan(z)
    let z = cbig!(1, 1);
    let lhs = z.mul_i(false).tanh();
    let rhs = z.tan().mul_i(false);
    assert!(within_parts(&lhs, &rhs, 16));
}

#[test]
fn asinh_zero_is_zero() {
    // limited-precision zero (asinh rejects unlimited precision)
    assert!(cbig!(0, 0).asinh() == C::ZERO);
}

#[test]
fn asinh_sinh_roundtrip() {
    let z = cbig!(1, 1);
    let r = z.sinh().asinh();
    assert!(within_parts(&r, &z, 32));
}

#[test]
fn acosh_one_is_zero() {
    // limited-precision one (acosh rejects unlimited precision)
    assert!(cbig!(1, 0).acosh() == C::ZERO);
}

#[test]
fn acosh_cosh_roundtrip() {
    let z = cbig!(1, 1);
    let r = z.cosh().acosh();
    assert!(within_parts(&r, &z, 32));
}

#[test]
fn atanh_zero_is_zero() {
    // limited-precision zero (atanh rejects unlimited precision)
    assert!(cbig!(0, 0).atanh() == C::ZERO);
}

#[test]
fn atanh_tanh_roundtrip() {
    let z = cbig!(1, 1);
    let r = z.tanh().atanh();
    assert!(within_parts(&r, &z, 32));
}

// The forward hyperbolics' exact zero shortcuts work at unlimited precision (like `sin_cos`);
// the inverse hyperbolics reject it (like the inverse trig).
#[test]
#[should_panic(expected = "precision cannot be 0")]
fn complex_sinh_unlimited_panics() {
    let _ = C::I.sinh();
}

#[test]
#[should_panic(expected = "precision cannot be 0")]
fn complex_cosh_unlimited_panics() {
    let _ = C::I.cosh();
}

#[test]
#[should_panic(expected = "precision cannot be 0")]
fn complex_tanh_unlimited_panics() {
    let _ = C::I.tanh();
}

#[test]
#[should_panic(expected = "precision cannot be 0")]
fn complex_asinh_unlimited_panics() {
    let _ = C::ONE.asinh();
}

#[test]
#[should_panic(expected = "precision cannot be 0")]
fn complex_acosh_unlimited_panics() {
    let _ = C::ONE.acosh();
}

#[test]
#[should_panic(expected = "precision cannot be 0")]
fn complex_atanh_unlimited_panics() {
    let _ = C::ONE.atanh();
}

#[test]
fn sinh_cosh_signed_zero() {
    // Annex-G signed-zero cases: `csinh(±0 ± i·0)` carries the input zeros' signs per part;
    // `ccosh`'s imaginary part is the signed product (`−0` iff the two parts are
    // opposite-signed zeros).
    let fctx = dashu_float::Context::<mode::HalfAway>::new(53);
    let (neg0, pos0) = (F::from_repr(Repr::neg_zero(), fctx), F::from_repr(Repr::zero(), fctx));
    for (z, s_re_neg, s_im_neg, c_im_neg) in [
        (C::from_parts(pos0.clone(), pos0.clone()), false, false, false), // +0 + i·0
        (C::from_parts(pos0.clone(), neg0.clone()), false, true, true),   // +0 − i·0
        (C::from_parts(neg0.clone(), pos0.clone()), true, false, true),   // −0 + i·0
        (C::from_parts(neg0.clone(), neg0.clone()), true, true, false),   // −0 − i·0
    ] {
        let (s, c) = z.sinh_cosh();
        assert_eq!(s.re().is_neg_zero(), s_re_neg, "sinh re sign for {z}");
        assert_eq!(s.im().is_neg_zero(), s_im_neg, "sinh im sign for {z}");
        assert!(c.re() == &Repr::one(), "cosh re is 1 for {z}");
        assert_eq!(c.im().is_neg_zero(), c_im_neg, "cosh im sign for {z}");
    }
}

#[test]
fn tanh_signed_zero() {
    let fctx = dashu_float::Context::<mode::HalfAway>::new(53);
    let (neg0, pos0) = (F::from_repr(Repr::neg_zero(), fctx), F::from_repr(Repr::zero(), fctx));
    for (z, re_neg, im_neg) in [
        (C::from_parts(pos0.clone(), pos0.clone()), false, false), // +0 + i·0
        (C::from_parts(pos0.clone(), neg0.clone()), false, true),  // +0 − i·0
        (C::from_parts(neg0.clone(), pos0.clone()), true, false),  // −0 + i·0
        (C::from_parts(neg0.clone(), neg0.clone()), true, true),   // −0 − i·0
    ] {
        let t = z.tanh();
        assert_eq!(t.re().is_neg_zero(), re_neg, "tanh re sign for {z}");
        assert_eq!(t.im().is_neg_zero(), im_neg, "tanh im sign for {z}");
    }
}

// The rotation identities must hold at every precision the AGENTS.md convention requires
// (20/50/100/500 bits), cross-checked against the independently-certified circular functions.
#[test]
fn hyper_matches_trig_via_rotation() {
    type C2 = CBig<mode::HalfEven, 2>;
    type F2 = FBig<mode::HalfEven, 2>;

    for p in [20usize, 50, 100, 500] {
        let mk = |re: f64, im: f64| -> C2 {
            CBig::from_parts(
                F2::try_from(re).unwrap().with_precision(p).value(),
                F2::try_from(im).unwrap().with_precision(p).value(),
            )
        };
        for (re, im) in [(0.3, 1.7), (-2.5, 0.5), (1.0, -0.25)] {
            let z = mk(re, im);
            let iz = z.mul_i(false);
            // sinh(i·z) = i·sin(z)
            let lhs = iz.sinh();
            let rhs = z.sin().mul_i(false);
            let (lr, li) = lhs.into_parts();
            let (rr, ri) = rhs.into_parts();
            assert!(
                within_ulps(&lr, &rr, 32) && within_ulps(&li, &ri, 32),
                "sinh(i·z) p={p} z={z:?}"
            );
            // cosh(i·z) = cos(z)
            let lhs = iz.cosh();
            let rhs = z.cos();
            let (lr, li) = lhs.into_parts();
            let (rr, ri) = rhs.into_parts();
            assert!(
                within_ulps(&lr, &rr, 32) && within_ulps(&li, &ri, 32),
                "cosh(i·z) p={p} z={z:?}"
            );
            // tanh(i·z) = i·tan(z)
            let lhs = iz.tanh();
            let rhs = z.tan().mul_i(false);
            let (lr, li) = lhs.into_parts();
            let (rr, ri) = rhs.into_parts();
            assert!(
                within_ulps(&lr, &rr, 32) && within_ulps(&li, &ri, 32),
                "tanh(i·z) p={p} z={z:?}"
            );
        }
    }
}
