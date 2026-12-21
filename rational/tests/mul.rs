use core::{
    fmt::Debug,
    ops::{Mul, MulAssign},
};
use dashu_ratio::RBig;

mod helpers;

fn test_mul<'a, T>(a: &'a T, b: &'a T, c: &'a T)
where
    T: Mul<T, Output = T>,
    T: Mul<&'a T, Output = T>,
    &'a T: Mul<T, Output = T>,
    &'a T: Mul<&'a T, Output = T>,
    T: MulAssign<T>,
    T: MulAssign<&'a T>,
    T: Clone,
    T: Debug,
    T: Eq,
{
    assert_eq!(a * b, *c);
    assert_eq!(a.clone() * b, *c);
    assert_eq!(a * b.clone(), *c);
    assert_eq!(a.clone() * b.clone(), *c);

    let mut x = a.clone();
    x *= b;
    assert_eq!(x, *c);

    let mut x = a.clone();
    x *= b.clone();
    assert_eq!(x, *c);
}

#[test]
fn test_mul_rbig() {
    let test_cases = [
        (rbig!(0), rbig!(0), rbig!(0)),
        (rbig!(1), rbig!(1), rbig!(1)),
        (rbig!(1), rbig!(-1), rbig!(-1)),
        (rbig!(-1), rbig!(-1), rbig!(1)),
        (rbig!(1 / 2), rbig!(-2 / 3), rbig!(-1 / 3)),
        (rbig!(10 / 9), rbig!(15 / 4), rbig!(25 / 6)),
    ];

    for (a, b, c) in &test_cases {
        test_mul(a, b, c);
    }
}

#[test]
fn test_mul_relaxed() {
    let test_cases = [
        (rbig!(~0), rbig!(~0), rbig!(~0)),
        (rbig!(~1), rbig!(~1), rbig!(~1)),
        (rbig!(~1), rbig!(~-1), rbig!(~-1)),
        (rbig!(~-1), rbig!(~-1), rbig!(~1)),
        (rbig!(~1/2), rbig!(~-2/3), rbig!(~-1/3)),
        (rbig!(~10/9), rbig!(~15/4), rbig!(~75/18)),
    ];

    for (a, b, c) in &test_cases {
        test_mul(a, b, c);
    }
}

#[test]
fn test_add_with_ibig() {
    let test_cases = [
        (rbig!(0), ibig!(0), rbig!(0)),
        (rbig!(1), ibig!(1), rbig!(1)),
        (rbig!(1), ibig!(-1), rbig!(-1)),
        (rbig!(-1), ibig!(-1), rbig!(1)),
        (rbig!(1 / 2), ibig!(-2), rbig!(-1)),
        (rbig!(1 / 2), ibig!(-4), rbig!(-2)),
        (rbig!(10 / 7), ibig!(7), rbig!(10)),
        (rbig!(-7 / 6), ibig!(9), rbig!(-21 / 2)),
    ];

    for (a, b, c) in &test_cases {
        assert_eq!(a * b, *c);
        assert_eq!(b * a, *c);

        let r = &a.clone().relax();
        assert_eq!(r * b, c.clone().relax());
        assert_eq!(b * r, c.clone().relax());
    }
}

#[test]
fn test_mul_with_int() {
    assert_eq!(rbig!(0) * ubig!(1), rbig!(0));
    assert_eq!(rbig!(~0) * ubig!(1), rbig!(~0));
    assert_eq!(rbig!(1) * ubig!(1), rbig!(1));
    assert_eq!(rbig!(~1) * ubig!(1), rbig!(~1));
    assert_eq!(rbig!(-1 / 2) * ibig!(-2), rbig!(1));
    assert_eq!(rbig!(~-1/2) * ibig!(-2), rbig!(~1));
    assert_eq!(rbig!(5 / 12) * ibig!(-3), rbig!(-5 / 4));
    assert_eq!(rbig!(~5/12) * ibig!(-3), rbig!(~-5/4));

    assert_eq!(ubig!(0) * rbig!(1), rbig!(0));
    assert_eq!(ubig!(0) * rbig!(~1), rbig!(~0));
    assert_eq!(ubig!(1) * rbig!(1), rbig!(1));
    assert_eq!(ubig!(1) * rbig!(~1), rbig!(~1));
    assert_eq!(ibig!(-2) * rbig!(-1 / 2), rbig!(1));
    assert_eq!(ibig!(-2) * rbig!(~-1/2), rbig!(~1));
    assert_eq!(ibig!(-3) * rbig!(5 / 12), rbig!(-5 / 4));
    assert_eq!(ibig!(-3) * rbig!(~5/12), rbig!(~-5/4));
}

#[test]
fn pow_non_negative() {
    let a = rbig!(2 / 3);
    assert_eq!(a.pow(0), RBig::ONE);
    assert_eq!(a.pow(1), a);
    assert_eq!(a.pow(5), rbig!(32 / 243));
    // zero base with a non-negative exponent is well defined.
    assert_eq!(RBig::ZERO.pow(0), RBig::ONE);
    assert_eq!(RBig::ZERO.pow(5), RBig::ZERO);
}

#[test]
fn pow_negative_positive_base() {
    // (2/3)^-1 = 3/2,  (2/3)^-3 = 27/8
    let a = rbig!(2 / 3);
    assert_eq!(a.pow(-1), rbig!(3 / 2));
    assert_eq!(a.pow(-3), rbig!(27 / 8));
    // integer-valued base: 5^-1 = 1/5, 5^-2 = 1/25
    let five = rbig!(5);
    assert_eq!(five.pow(-1), rbig!(1 / 5));
    assert_eq!(five.pow(-2), rbig!(1 / 25));
}

#[test]
fn pow_negative_base() {
    let a = rbig!(-2 / 3);
    // odd exponents keep the sign: (-2/3)^-1 = -3/2,  (-2/3)^-3 = -27/8
    assert_eq!(a.pow(-1), rbig!(-3 / 2));
    assert_eq!(a.pow(-3), rbig!(-27 / 8));
    // even exponents collapse to positive: (-2/3)^-2 = 9/4
    assert_eq!(a.pow(-2), rbig!(9 / 4));
    // reciprocal of an even unsigned power: (-6/35)^-2 = 1225/36, ^-4 = 1500625/1296
    let b = rbig!(-6 / 35);
    assert_eq!(b.pow(-2), rbig!(1225 / 36));
    assert_eq!(b.pow(-4), rbig!(1500625 / 1296));
}

#[test]
fn pow_relaxed_matches_rbig() {
    let a = rbig!(-2 / 3);
    for n in [-3isize, -2, -1, 0, 1, 2, 3] {
        assert_eq!(a.clone().relax().pow(n).canonicalize(), a.pow(n));
    }
    // a non-canonical Relaxed (common factor 3) still yields the same value
    // after canonicalization.
    let relaxed = rbig!(~6/9);
    assert_eq!(relaxed.pow(-1).canonicalize(), rbig!(3 / 2));
}

#[test]
#[should_panic(expected = "Divisor or denominator must not be zero")]
fn pow_zero_base_negative_panics() {
    let _ = RBig::ZERO.pow(-1);
}

#[test]
#[should_panic(expected = "Divisor or denominator must not be zero")]
fn pow_zero_base_negative_even_panics() {
    let _ = RBig::ZERO.pow(-2);
}
