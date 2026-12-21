use core::{
    fmt::Debug,
    ops::{Mul, MulAssign},
};
use dashu_base::Approximation::*;
use dashu_base::Sign::{Negative, Positive};
use dashu_float::round::mode;
use dashu_float::round::Rounding::*;
use dashu_float::{Context, FBig, FpError, Repr, Word};
use dashu_int::IBig;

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
#[rustfmt::skip::macros(fbig)]
fn test_mul_binary() {
    let exact_cases = [
        (fbig!(0), fbig!(0), fbig!(0)),
        (fbig!(0), fbig!(1), fbig!(0)),
        (fbig!(0), fbig!(-1), fbig!(0)),
        (fbig!(0x1000), fbig!(0), fbig!(0)),
        (fbig!(1), fbig!(-1), fbig!(-1)),
        (fbig!(0x12p1), fbig!(0x34p-1), fbig!(0x75p3)),
        (fbig!(0x056p2), fbig!(0x078p4), fbig!(0x285p10)),
    ];

    for (a, b, c) in &exact_cases {
        test_mul(a, b, c);
        test_mul(b, a, c);

        if let Ok(Exact(v)) = Context::max(a.context(), b.context()).mul(a.repr(), b.repr()) {
            assert_eq!(v, *c);
        } else {
            panic!("the result should be exact!")
        }
    }

    // for inexact division with rounding to zero, the rounding error is always NoOp
    let inexact_cases = [
        (fbig!(0xa), fbig!(0xb), fbig!(0xdp3)),
        (fbig!(0x13), fbig!(-0x17), fbig!(-0xdap1)),
        (fbig!(-0x56p2), fbig!(-0x78p4), fbig!(0xa1p12)),
    ];

    for (a, b, c) in &inexact_cases {
        test_mul(a, b, c);
        test_mul(b, a, c);

        if let Ok(Inexact(v, e)) = Context::max(a.context(), b.context()).mul(a.repr(), b.repr()) {
            assert_eq!(v, *c);
            assert_eq!(e, NoOp);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
fn test_mul_decimal() {
    let exact_cases = [
        (dbig!(0), dbig!(0), dbig!(0)),
        (dbig!(0), dbig!(1), dbig!(0)),
        (dbig!(0), dbig!(-1), dbig!(0)),
        (dbig!(1000), dbig!(0), dbig!(0)),
        (dbig!(1), dbig!(-1), dbig!(-1)),
        (dbig!(012e1), dbig!(034e-1), dbig!(408)),
        (dbig!(0056e2), dbig!(0078e4), dbig!(4368e6)),
        (dbig!(25), dbig!(16), dbig!(4e2)),
        (dbig!(25), dbig!(40), dbig!(1e3)),
        (dbig!(25), dbig!(64), dbig!(16e2)),
    ];

    for (a, b, c) in &exact_cases {
        test_mul(a, b, c);
        test_mul(b, a, c);

        if let Ok(Exact(v)) = Context::max(a.context(), b.context()).mul(a.repr(), b.repr()) {
            assert_eq!(v, *c);
        } else {
            panic!("the result should be exact!")
        }
    }

    // for inexact division with rounding to zero, the rounding error is always NoOp
    let inexact_cases = [
        (dbig!(7), dbig!(8), dbig!(6e1), AddOne),
        (dbig!(13), dbig!(-17), dbig!(-22e1), NoOp),
        (dbig!(-12e1), dbig!(34e-1), dbig!(-41e1), SubOne),
        (dbig!(-56e2), dbig!(-78e4), dbig!(44e8), AddOne),
    ];

    for (a, b, c, rnd) in &inexact_cases {
        test_mul(a, b, c);
        test_mul(b, a, c);

        if let Ok(Inexact(v, e)) = Context::max(a.context(), b.context()).mul(a.repr(), b.repr()) {
            assert_eq!(v, *c);
            assert_eq!(e, *rnd);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
#[should_panic]
fn test_mul_by_inf() {
    let _ = dashu_float::DBig::ONE * dashu_float::DBig::INFINITY;
}

#[test]
fn test_mul_zero_precision() {
    let a = fbig!(0xff).with_precision(0).unwrap();
    let b = fbig!(-0xff);
    test_mul(&a, &a, &fbig!(0xfe01));
    test_mul(&a, &b, &fbig!(-0xfep8));

    let a = dbig!(99).with_precision(0).unwrap();
    let b = dbig!(-99);
    test_mul(&a, &a, &dbig!(9801));
    test_mul(&a, &b, &dbig!(-98e2));
}

// ---- regression tests moved from float/src/mul.rs ----

fn r<const B: Word>(sig: i128, exp: isize) -> Repr<B> {
    Repr::new(IBig::from(sig), exp)
}

/// A zero product ⇒ result is `c`; a zero `c` ⇒ result is `a·b`.
#[test]
fn test_fma_zero_operands() {
    let ctx = Context::<mode::HalfAway>::new(5);
    let (z, a, c) = (r::<10>(0, 0), r::<10>(3, 0), r::<10>(7, 0));
    // a·b == 0 (z·a): result is c.
    assert_eq!(ctx.fma(&z, &a, &c, Positive).unwrap().value().repr(), &c);
    // c == 0: result is a·b (3·3 = 9).
    assert_eq!(ctx.fma(&a, &a, &z, Positive).unwrap().value().repr(), &r::<10>(9, 0));
}

/// Any infinite operand ⇒ `InfiniteInput`.
#[test]
fn test_fma_infinity_is_error() {
    let ctx = Context::<mode::HalfAway>::new(5);
    let (inf, a) = (Repr::<10>::infinity(), r::<10>(3, 0));
    assert_eq!(ctx.fma(&inf, &a, &a, Positive), Err(FpError::InfiniteInput));
    assert_eq!(ctx.fma(&a, &a, &inf, Positive), Err(FpError::InfiniteInput));
}

/// An exact-zero result is `-0` under roundTowardNegative (Down), exercising
/// the `cancel_zero` path (IEEE 754 §6.3).
#[test]
fn test_fma_exact_zero_is_neg_zero_under_down() {
    let ctx = Context::<mode::Down>::new(5);
    // 2·3 + (-6) = 0 exactly.
    let (a, b, c) = (r::<10>(2, 0), r::<10>(3, 0), r::<10>(-6, 0));
    let got = ctx.fma(&a, &b, &c, Positive).unwrap().value();
    assert!(got.repr().is_neg_zero(), "expected -0, got {:?}", got.repr());
}

// The `FBig * FBig` operator routes through `Context::mul` + `unwrap_fp`, so an exponent
// underflow saturates to the directed endpoint (not a mode-blind signed zero): 2^isize::MIN · 0.5
// = 2^(isize::MIN − 1) underflows; Up → smallest positive, Down → +0.
#[test]
fn test_mul_directed_underflow() {
    let p = 53;
    let floor_up = FBig::<mode::Up, 2>::from_parts(IBig::ONE, isize::MIN)
        .with_precision(p)
        .value();
    let floor_down = FBig::<mode::Down, 2>::from_parts(IBig::ONE, isize::MIN)
        .with_precision(p)
        .value();
    let half_up = FBig::<mode::Up, 2>::from_parts(IBig::ONE, -1)
        .with_precision(p)
        .value();
    let half_down = FBig::<mode::Down, 2>::from_parts(IBig::ONE, -1)
        .with_precision(p)
        .value();
    let up = floor_up * &half_up;
    let down = floor_down * &half_down;
    assert_eq!(up.repr().significand(), &IBig::ONE);
    assert_eq!(up.repr().exponent(), isize::MIN);
    assert!(down.repr().is_pos_zero());
    assert!(up > down);
}

// Fixed directed exact anchors replacing the former p+60 FMA oracle sweeps.
#[test]
fn test_fma_fixed_exact_anchors() {
    // decimal: 1.5 * 2 + 0.25 = 3.25 at precision 3 (exact); c - a*b = -2.75.
    let ctx = Context::<mode::HalfEven>::new(3);
    let (a, b, c) = (r::<10>(15, -1), r::<10>(2, 0), r::<10>(25, -2));
    assert!(matches!(ctx.fma(&a, &b, &c, Positive), Ok(Exact(_))));
    assert_eq!(ctx.fma(&a, &b, &c, Positive).unwrap().value().repr(), &r::<10>(325, -2));
    assert_eq!(ctx.fma(&a, &b, &c, Negative).unwrap().value().repr(), &r::<10>(-275, -2));

    // binary: 1.25 * 1.5 + 0.875 = 2.75 exact at precision 4; 0.875 - 1.25*1.5 = -1.
    let ctx = Context::<mode::HalfEven>::new(4);
    let (a, b, c) = (r::<2>(5, -2), r::<2>(3, -1), r::<2>(7, -3));
    assert_eq!(ctx.fma(&a, &b, &c, Positive).unwrap().value().repr(), &r::<2>(11, -2));
    assert_eq!(ctx.fma(&a, &b, &c, Negative).unwrap().value().repr(), &r::<2>(-1, 0));

    // tiny exact product: 10^-200 * 10^-200 + 0 = 10^-400 at precision 1.
    let ctx = Context::<mode::HalfEven>::new(1);
    let (a, b, z) = (r::<10>(1, -200), r::<10>(1, -200), r::<10>(0, 0));
    assert_eq!(ctx.fma(&a, &b, &z, Positive).unwrap().value().repr(), &r::<10>(1, -400));
}

// ±1.5 at precision 1 is an exact midpoint; each rounding mode selects its neighbor.
#[test]
fn test_fma_near_midpoint_directed_modes() {
    let one = r::<10>(1, 0);
    let half = r::<10>(5, -1);
    let neg_half = r::<10>(-5, -1);
    macro_rules! check {
        ($mode:ty, $pos:expr, $neg:expr) => {{
            let ctx = Context::<$mode>::new(1);
            let pos = ctx.fma(&one, &one, &half, Positive).unwrap().value();
            assert_eq!(pos.repr(), &$pos, "{} +1.5", stringify!($mode));
            let neg = ctx.fma(&one, &one, &neg_half, Negative).unwrap().value();
            assert_eq!(neg.repr(), &$neg, "{} -1.5", stringify!($mode));
        }};
    }
    check!(mode::Zero, r::<10>(1, 0), r::<10>(-1, 0));
    check!(mode::Away, r::<10>(2, 0), r::<10>(-2, 0));
    check!(mode::Up, r::<10>(2, 0), r::<10>(-1, 0));
    check!(mode::Down, r::<10>(1, 0), r::<10>(-2, 0));
    check!(mode::HalfEven, r::<10>(2, 0), r::<10>(-2, 0));
    check!(mode::HalfAway, r::<10>(2, 0), r::<10>(-2, 0));
}
