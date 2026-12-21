//! Tests for the public `Repr` arithmetic operators and value equality.

use dashu_float::{Repr, Word};
use dashu_int::IBig;

fn r<const B: Word>(sig: i128, exp: isize) -> Repr<B> {
    Repr::new(IBig::from(sig), exp)
}

#[test]
fn add_same_exponent() {
    assert_eq!(&r::<10>(3, 0) + &r::<10>(4, 0), r::<10>(7, 0));
}

#[test]
fn add_aligns_exponents() {
    // 3 + 0.4 = 3.4
    assert_eq!(&r::<10>(3, 0) + &r::<10>(4, -1), r::<10>(34, -1));
    // 1 + 0.00001 = 1.00001 (exact; the small operand's digits are all retained)
    assert_eq!(&r::<10>(1, 0) + &r::<10>(1, -5), r::<10>(100001, -5));
}

#[test]
fn add_neg_zero_is_identity() {
    let nz = Repr::<10>::neg_zero();
    let x = r::<10>(5, -2);
    assert_eq!(&nz + &x, x);
    assert_eq!(&x + &nz, x);
    // -0 + -0 = -0: the zero short-circuit returns the other operand unchanged.
    assert_eq!(&nz + &nz, Repr::<10>::neg_zero());
}

#[test]
fn add_cancellation_is_positive_zero() {
    let z = &r::<10>(1, 0) + &r::<10>(-1, 0);
    assert_eq!(z, Repr::<10>::zero());
    assert!(z.is_pos_zero());
}

#[test]
fn sub_basic() {
    assert_eq!(&r::<10>(5, 0) - &r::<10>(3, 0), r::<10>(2, 0));
    assert_eq!(&r::<10>(3, 0) - &r::<10>(5, 0), r::<10>(-2, 0));
    // x - 0 = x (subtraction is a + (-0); the zero short-circuit keeps x's representation)
    assert_eq!(&r::<10>(5, 0) - &Repr::<10>::zero(), r::<10>(5, 0));
}

#[test]
fn mul_basic() {
    assert_eq!(&r::<10>(3, 0) * &r::<10>(4, 0), r::<10>(12, 0));
    // significands multiply, exponents add: 3e2 * 2e-1 = 6e1
    assert_eq!(&r::<10>(3, 2) * &r::<10>(2, -1), r::<10>(6, 1));
    assert_eq!(&r::<2>(3, 0) * &r::<2>(3, 0), r::<2>(9, 0));
}

#[test]
fn mul_zero_product_sign() {
    // (+0) * (+5) = +0
    assert_eq!(&Repr::<10>::zero() * &r::<10>(5, 0), Repr::<10>::zero());
    // (+0) * (-5) = -0 (the XOR sign of the operands is attached to the zero product)
    let prod = &Repr::<10>::zero() * &r::<10>(-5, 0);
    assert!(prod.is_neg_zero());
}

#[test]
fn ref_val_combos() {
    let a = r::<10>(2, 0);
    let b = r::<10>(3, 0);
    assert_eq!(&a + &b, r::<10>(5, 0));
    assert_eq!(a.clone() + &b, r::<10>(5, 0));
    assert_eq!(&a + b.clone(), r::<10>(5, 0));
    assert_eq!(a.clone() + b.clone(), r::<10>(5, 0));

    let c = r::<10>(7, 0);
    let d = r::<10>(4, 0);
    assert_eq!(&c - &d, r::<10>(3, 0));
    assert_eq!(c.clone() - &d, r::<10>(3, 0));
    assert_eq!(&c - d.clone(), r::<10>(3, 0));
    assert_eq!(c.clone() - d.clone(), r::<10>(3, 0));

    let e = r::<10>(6, 0);
    let f = r::<10>(7, 0);
    assert_eq!(&e * &f, r::<10>(42, 0));
    assert_eq!(e.clone() * &f, r::<10>(42, 0));
    assert_eq!(&e * f.clone(), r::<10>(42, 0));
    assert_eq!(e.clone() * f.clone(), r::<10>(42, 0));
}
