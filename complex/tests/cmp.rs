//! Fixed tests for the comparison surface: `PartialEq`/`Eq`, lexicographic
//! `Ord`/`PartialOrd`, and `AbsOrd`.

mod helpers;
use dashu_base::AbsOrd;
use dashu_cmplx::{CBig, Context, Repr};
use dashu_float::round::mode;

type C = CBig<mode::HalfAway, 10>;

#[test]
fn eq_componentwise() {
    let a = C::from_parts(3.into(), 4.into());
    let b = C::from_parts(3.into(), 4.into());
    assert!(a == b);
    let c = C::from_parts(3.into(), 5.into());
    assert!(a != c);
}

#[test]
fn eq_ignores_context_and_zero_sign() {
    type CEven = CBig<mode::HalfEven, 10>;

    let a = C::from_parts(3.into(), 4.into());
    let b = CEven::from_parts(3.into(), 4.into());
    assert!(a == b);

    let pos = C::new(Repr::zero(), Repr::zero(), Context::new(0));
    let neg = C::new(Repr::neg_zero(), Repr::neg_zero(), Context::new(0));
    assert!(pos == neg);
}

#[test]
fn signed_zero_eq() {
    let p = C::from_parts(3.into(), 0.into());
    let n = C::new(Repr::new(3.into(), 0), Repr::neg_zero(), Context::new(0));
    // +0 == -0 on the imaginary part
    assert!(p == n);
}

#[test]
fn ord_lexicographic() {
    let a = C::from_parts(1.into(), 9.into());
    let b = C::from_parts(2.into(), 0.into());
    assert!(a < b); // real part dominates
    let c = C::from_parts(1.into(), 10.into());
    assert!(a < c); // equal real, larger imag
}

#[test]
fn ord_special_values() {
    let neg_inf = C::new(Repr::neg_infinity(), Repr::zero(), Context::new(0));
    let inf = C::new(Repr::infinity(), Repr::zero(), Context::new(0));
    let finite = C::from_parts(3.into(), 4.into());
    assert!(neg_inf < finite);
    assert!(finite < inf);
    assert!(neg_inf < inf);

    // With equal real parts, imaginary specials are ordered consistently with FBig.
    let z_nim = C::new(Repr::one(), Repr::neg_infinity(), Context::new(0));
    let z_zero = C::new(Repr::one(), Repr::zero(), Context::new(0));
    let z_pim = C::new(Repr::one(), Repr::infinity(), Context::new(0));
    assert!(z_nim < z_zero);
    assert!(z_zero < z_pim);
}

#[test]
fn absord_by_magnitude() {
    let a = C::from_parts(3.into(), 4.into()); // |z| = 5
    let b = C::from_parts(5.into(), 0.into()); // |z| = 5
    assert!(a.abs_cmp(&b).is_eq());
    let c = C::from_parts(1.into(), 1.into()); // |z|² = 2
    assert!(c.abs_cmp(&a).is_lt());
}

#[test]
fn absord_special_values_and_signed_zero() {
    let pos0 = C::new(Repr::zero(), Repr::zero(), Context::new(0));
    let neg0 = C::new(Repr::neg_zero(), Repr::neg_zero(), Context::new(0));
    assert!(pos0.abs_cmp(&neg0).is_eq());

    let inf = C::new(Repr::infinity(), Repr::zero(), Context::new(0));
    let finite = C::from_parts(3.into(), 4.into());
    assert!(finite.abs_cmp(&inf).is_lt());
    assert!(inf.abs_cmp(&finite).is_gt());
}
