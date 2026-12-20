//! Fixed tests for complex squaring, multiplication and FMA.

mod helpers;
use dashu_base::Sign::{Negative, Positive};
use dashu_cmplx::{CBig, FBig};
use dashu_float::round::mode;
use dashu_float::Repr;

type C = CBig<mode::HalfAway, 10>;
type F = FBig<mode::HalfAway, 10>;

#[test]
fn sqr_basic() {
    // (3+4i)² = -7+24i
    let z = cbig!(3, 4);
    let s = z.sqr();
    assert_eq!(s.re().significand(), &(-7i32).into());
    assert_eq!(s.im().significand(), &24.into());
}

#[test]
fn mul_basic() {
    // (1+2i)(3+4i) = -5+10i  (compare full values: 10 normalizes to 1·10¹ in base 10)
    let z = cbig!(1, 2);
    let w = cbig!(3, 4);
    let p = &z * &w;
    assert!(p == cbig!(-5, 10));
}

#[test]
fn mul_assign_val_and_ref() {
    let z = cbig!(1, 2);
    let w = cbig!(3, 4);
    // (1+2i)(3+4i) = -5+10i
    let mut acc = z.clone();
    acc *= w.clone();
    assert!(acc == cbig!(-5, 10));
    let mut acc = z.clone();
    acc *= &w;
    assert!(acc == cbig!(-5, 10));
}

#[test]
fn mul_by_one_is_identity() {
    let z = cbig!(3, 4);
    let p = &z * &CBig::ONE;
    assert!(p == z);
}

#[test]
fn mul_by_conj_is_norm() {
    // z·conj(z) = norm(z), purely real
    let z = cbig!(3, 4);
    let p = &z * &z.conj();
    assert!(p.im().is_pos_zero() || p.im().is_neg_zero());
    assert_eq!(p.re().significand(), &25.into());
}

#[test]
fn scalar_mul_by_real() {
    let z = cbig!(3, 4);
    let s = FBig::<mode::HalfAway, 10>::from(2);
    let p = &z * &s;
    assert_eq!(p.re().significand(), &6.into());
    assert_eq!(p.im().significand(), &8.into());
    // commutes: s * z
    let p2 = &s * &z;
    assert_eq!(p2.re().significand(), &6.into());
}

// At unlimited precision `mul`/`sqr` are exact (`work_context` uses `self.float()`), so this
// must NOT panic (unlike the transcendentals). i·i = −1 exactly.
#[test]
fn mul_at_unlimited_is_exact() {
    let i = C::I;
    assert_eq!(&i * &i, C::NEG_ONE);
}

#[test]
fn fma_basic() {
    // (1+2i)(3+4i) = -5+10i
    let z1 = cbig!(1, 2);
    let z2 = cbig!(3, 4);
    let z3 = cbig!(5, 6);
    // + z3: (-5+10i) + (5+6i) = 0 + 16i
    let r = z1.fma(&z2, &z3, Positive);
    assert!(r == cbig!(0, 16));
    // − z3: (-5+10i) − (5+6i) = -10 + 4i
    let r = z1.fma(&z2, &z3, Negative);
    assert!(r == cbig!(-10, 4));
}

#[test]
fn sqr_signed_zero() {
    // (x+iy)² = (x²−y²) + i·2xy: the real part is always `+0`, and the imaginary part is
    // `2·x·y` — `−0` iff the two zero parts are opposite-signed.
    let fctx = dashu_float::Context::<mode::HalfAway>::new(53);
    let neg_zero = F::from_repr(Repr::neg_zero(), fctx);
    let pos_zero = F::from_repr(Repr::zero(), fctx);
    let s = C::from_parts(neg_zero.clone(), pos_zero.clone()).sqr(); // -0 + i·0
    assert!(s.re().is_pos_zero());
    assert!(s.im().is_neg_zero());
    let s = C::from_parts(pos_zero.clone(), neg_zero.clone()).sqr(); // +0 - i·0
    assert!(s.re().is_pos_zero());
    assert!(s.im().is_neg_zero());
    let s = C::from_parts(neg_zero.clone(), neg_zero).sqr(); // -0 - i·0
    assert!(s.re().is_pos_zero());
    assert!(s.im().is_pos_zero());
}
