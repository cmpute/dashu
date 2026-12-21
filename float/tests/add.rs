use core::{
    fmt::Debug,
    ops::{Add, AddAssign, Sub, SubAssign},
};
use dashu_base::Approximation::*;
use dashu_base::Sign::{Negative, Positive};
use dashu_float::round::mode::{self, HalfAway, HalfEven};
use dashu_float::round::{Round, Rounding::*};
use dashu_float::{Context, FBig, FpError, Repr, Word};
use dashu_int::IBig;

mod helpers;

/// Test a + b = c in various ways.
fn test_add<'a, T>(a: &'a T, b: &'a T, c: &'a T)
where
    T: Add<T, Output = T>,
    T: Add<&'a T, Output = T>,
    &'a T: Add<T, Output = T>,
    &'a T: Add<&'a T, Output = T>,
    T: AddAssign<T>,
    T: AddAssign<&'a T>,
    T: Clone,
    T: Debug,
    T: Eq,
{
    assert_eq!(a + b, *c);
    assert_eq!(a.clone() + b, *c);
    assert_eq!(a + b.clone(), *c);
    assert_eq!(a.clone() + b.clone(), *c);

    let mut x = a.clone();
    x += b;
    assert_eq!(x, *c);

    let mut x = a.clone();
    x += b.clone();
    assert_eq!(x, *c);
}

/// Test a - b = c in various ways.
fn test_sub<'a, T>(a: &'a T, b: &'a T, c: &'a T)
where
    T: Sub<T, Output = T>,
    T: Sub<&'a T, Output = T>,
    &'a T: Sub<T, Output = T>,
    &'a T: Sub<&'a T, Output = T>,
    T: SubAssign<T>,
    T: SubAssign<&'a T>,
    T: Clone,
    T: Debug,
    T: Eq,
{
    assert_eq!(a - b, *c);
    assert_eq!(a.clone() - b, *c);
    assert_eq!(a - b.clone(), *c);
    assert_eq!(a.clone() - b.clone(), *c);

    let mut x = a.clone();
    x -= b;
    assert_eq!(x, *c);

    let mut x = a.clone();
    x -= b.clone();
    assert_eq!(x, *c);
}

#[test]
#[rustfmt::skip::macros(fbig)]
fn test_add_binary() {
    // cases without rounding
    let exact_cases = [
        (fbig!(0), fbig!(0), fbig!(0)),
        (fbig!(0), fbig!(1), fbig!(1)),
        (fbig!(0), fbig!(-1), fbig!(-1)),
        (fbig!(1), fbig!(-1), fbig!(0)),
        (fbig!(0x001), fbig!(0x100), fbig!(0x101)),
        (fbig!(0x00001p8), fbig!(0x00001p-8), fbig!(0x10001p-8)),
        (fbig!(0x123p2), fbig!(-0x123p2), fbig!(0)),
        (fbig!(0x123p2), fbig!(-0x023p2), fbig!(0x1p10)),
        (fbig!(0x123p2), fbig!(-0x234p-2), fbig!(0xffcp-2)),
        (fbig!(0x100), fbig!(-0x001p-1), fbig!(0x1ffp-1)),
        (fbig!(0x100), fbig!(0x001p-1), fbig!(0x201p-1)),
        (fbig!(0xff), fbig!(0x01), fbig!(0x1p8)),
    ];
    for (a, b, c) in &exact_cases {
        test_add(a, b, c);
        test_add(b, a, c);
        test_sub(c, a, b);
        test_sub(c, b, a);

        let context = Context::max(a.context(), b.context());
        match (
            context.add(a.repr(), b.repr()),
            context.sub(c.repr(), a.repr()),
            context.sub(c.repr(), b.repr()),
        ) {
            (Ok(Exact(vc)), Ok(Exact(vb)), Ok(Exact(va))) => {
                assert_eq!(va, *a);
                assert_eq!(vb, *b);
                assert_eq!(vc, *c);
            }
            _ => panic!("the result should be exact!"),
        }
    }

    // cases with rounding
    let inexact_cases = [
        (fbig!(0x100), fbig!(0x1p-10), fbig!(0x100), NoOp),
        (fbig!(0x100), fbig!(0x1p-100), fbig!(0x100), NoOp),
        // (rounding toward zero never adjusts the truncated significand, also when the
        // truncation comes from an effective subtraction)
        (fbig!(0x100), fbig!(-0x1p-10), fbig!(0xfffp-4), NoOp),
        (fbig!(0x100), fbig!(-0x1p-100), fbig!(0xfffp-4), NoOp),
        (fbig!(0xff), fbig!(0x1p-1), fbig!(0xff), NoOp),
    ];

    for (a, b, c, rnd) in &inexact_cases {
        test_add(a, b, c);
        test_add(b, a, c);

        if let Ok(Inexact(v, e)) = Context::max(a.context(), b.context()).add(a.repr(), b.repr()) {
            assert_eq!(v, *c);
            assert_eq!(e, *rnd);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
fn test_add_decimal() {
    // cases without rounding
    let exact_cases = [
        (dbig!(0), dbig!(0), dbig!(0)),
        (dbig!(0), dbig!(1), dbig!(1)),
        (dbig!(0), dbig!(-1), dbig!(-1)),
        (dbig!(1), dbig!(-1), dbig!(0)),
        (dbig!(1), dbig!(100), dbig!(101)),
        (dbig!(00001e2), dbig!(00001e-2), dbig!(10001e-2)),
        (dbig!(123e2), dbig!(-123e2), dbig!(0)),
        (dbig!(995), dbig!(005), dbig!(100e1)),
    ];

    for (a, b, c) in &exact_cases {
        test_add(a, b, c);
        test_add(b, a, c);
        test_sub(c, a, b);
        test_sub(c, b, a);

        let context = Context::max(a.context(), b.context());
        match (
            context.add(a.repr(), b.repr()),
            context.sub(c.repr(), a.repr()),
            context.sub(c.repr(), b.repr()),
        ) {
            (Ok(Exact(vc)), Ok(Exact(vb)), Ok(Exact(va))) => {
                assert_eq!(va, *a);
                assert_eq!(vb, *b);
                assert_eq!(vc, *c);
            }
            _ => panic!("the result should be exact!"),
        }
    }

    // cases with rounding
    let inexact_cases = [
        (dbig!(100), dbig!(2e-1), dbig!(100), NoOp),
        (dbig!(100), dbig!(5e-1), dbig!(101), AddOne),
        (dbig!(100), dbig!(8e-1), dbig!(101), AddOne),
        (dbig!(100), dbig!(12e-1), dbig!(101), NoOp),
        (dbig!(100), dbig!(15e-1), dbig!(102), AddOne),
        (dbig!(100), dbig!(18e-1), dbig!(102), AddOne),
        (dbig!(100), dbig!(1e-10), dbig!(100), NoOp),
        (dbig!(100), dbig!(1e-100), dbig!(100), NoOp),
        // effective subtractions: the flag is relative to the truncated exact value
        // (99.98 -> 99.9|8 rounds up to 100.0), as for every other operation
        (dbig!(100), dbig!(-2e-2), dbig!(100), AddOne),
        (dbig!(100), dbig!(-5e-2), dbig!(100), AddOne),
        (dbig!(100), dbig!(-8e-2), dbig!(999e-1), NoOp),
        (dbig!(100), dbig!(-12e-2), dbig!(999e-1), AddOne),
        (dbig!(100), dbig!(-15e-2), dbig!(999e-1), AddOne),
        (dbig!(100), dbig!(-18e-2), dbig!(998e-1), NoOp),
        (dbig!(100), dbig!(-1e-10), dbig!(100), AddOne),
        (dbig!(100), dbig!(-1e-100), dbig!(100), AddOne),
        (dbig!(995), dbig!(8), dbig!(100e1), NoOp),
        (dbig!(995), dbig!(10), dbig!(101e1), AddOne),
        (dbig!(995), dbig!(13), dbig!(101e1), AddOne),
        (dbig!(999), dbig!(2e-1), dbig!(999), NoOp),
        (dbig!(999), dbig!(5e-1), dbig!(1e3), AddOne),
        (dbig!(999), dbig!(8e-1), dbig!(1e3), AddOne),
    ];

    for (a, b, c, rnd) in &inexact_cases {
        test_add(a, b, c);
        test_add(b, a, c);

        if let Ok(Inexact(v, e)) = Context::max(a.context(), b.context()).add(a.repr(), b.repr()) {
            assert_eq!(v, *c, "case {a:?} + {b:?}");
            assert_eq!(e, *rnd, "case {a:?} + {b:?}");
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
#[rustfmt::skip::macros(fbig)]
fn test_sub_binary() {
    let inexact_cases = [
        (fbig!(0x100), fbig!(0x1p-10), fbig!(0xfffp-4), NoOp),
        (fbig!(0x100), fbig!(0x1p-100), fbig!(0xfffp-4), NoOp),
        (fbig!(0x100), fbig!(-0x1p-10), fbig!(0x100), NoOp),
        (fbig!(0x100), fbig!(-0x1p-100), fbig!(0x100), NoOp),
        (fbig!(0xff), fbig!(-0x1p-1), fbig!(0xff), NoOp),
    ];

    for (a, b, c, rnd) in &inexact_cases {
        test_sub(a, b, c);

        if let Ok(Inexact(v, e)) = Context::max(a.context(), b.context()).sub(a.repr(), b.repr()) {
            assert_eq!(v, *c);
            assert_eq!(e, *rnd);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
fn test_sub_decimal() {
    let exact_cases = [
        (dbig!(100), dbig!(2e-1), dbig!(998e-1)),
        (dbig!(101), dbig!(12e-1), dbig!(998e-1)),
        (dbig!(100e1), dbig!(8), dbig!(992)),
        (dbig!(101e1), dbig!(13), dbig!(997)),
    ];

    for (a, b, c) in &exact_cases {
        test_sub(a, b, c);

        if let Ok(Exact(v)) = Context::max(a.context(), b.context()).sub(a.repr(), b.repr()) {
            assert_eq!(v, *c);
        } else {
            panic!("the result should be exact!")
        }
    }

    let inexact_cases = [
        (dbig!(101), dbig!(2e-1), dbig!(101), AddOne),
        (dbig!(101), dbig!(5e-1), dbig!(101), AddOne),
        (dbig!(101), dbig!(8e-1), dbig!(100), NoOp),
        (dbig!(102), dbig!(2e-1), dbig!(102), AddOne),
        (dbig!(999), dbig!(2e-1), dbig!(999), AddOne),
        (dbig!(100), dbig!(1e-10), dbig!(100), AddOne),
        (dbig!(100), dbig!(1e-100), dbig!(100), AddOne),
        (dbig!(100), dbig!(-2e-2), dbig!(100), NoOp),
        (dbig!(100), dbig!(-5e-2), dbig!(100), NoOp),
        (dbig!(999e-1), dbig!(-8e-2), dbig!(100), AddOne),
        (dbig!(999e-1), dbig!(-12e-2), dbig!(100), NoOp),
        (dbig!(999e-1), dbig!(-15e-2), dbig!(100), NoOp),
        (dbig!(998e-1), dbig!(-18e-2), dbig!(100), AddOne),
        (dbig!(100), dbig!(-1e-10), dbig!(100), NoOp),
        (dbig!(100), dbig!(-1e-100), dbig!(100), NoOp),
    ];

    for (a, b, c, rnd) in &inexact_cases {
        test_sub(a, b, c);

        if let Ok(Inexact(v, e)) = Context::max(a.context(), b.context()).sub(a.repr(), b.repr()) {
            assert_eq!(v, *c);
            assert_eq!(e, *rnd);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
#[should_panic]
fn test_add_by_inf() {
    let _ = dashu_float::DBig::ONE + dashu_float::DBig::INFINITY;
}

#[test]
#[should_panic]
fn test_sub_by_inf() {
    let _ = dashu_float::DBig::ONE - dashu_float::DBig::INFINITY;
}

#[test]
#[rustfmt::skip::macros(fbig)]
fn test_add_sub_unlimited_precision() {
    let a = fbig!(0xffff).with_precision(0).unwrap();
    let b = fbig!(-0xffff).with_precision(0).unwrap();
    test_add(&a, &a, &fbig!(0x1fffe));
    test_add(&a, &b, &fbig!(0x0));
    test_add(&b, &b, &fbig!(-0x1fffe));

    let a = dbig!(9999).with_precision(0).unwrap();
    let b = dbig!(-9999).with_precision(0).unwrap();
    test_add(&a, &a, &dbig!(19998));
    test_add(&a, &b, &dbig!(0));
    test_add(&b, &b, &dbig!(-19998));

    let a = fbig!(0x1p16).with_precision(0).unwrap();
    let b = fbig!(0x1p-16).with_precision(0).unwrap();
    test_add(&a, &fbig!(0x1p-16), &a);
    test_add(&a, &b, &fbig!(0x100000001p-16));

    let a = dbig!(1e4).with_precision(0).unwrap();
    let b = dbig!(1e-4).with_precision(0).unwrap();
    test_add(&a, &dbig!(1e-4), &a);
    test_add(&a, &b, &dbig!(100000001e-4));
}

#[test]
fn test_add_sub_with_rounding() {
    use dashu_float::round::mode::*;

    // rhs is about the magnitude of lhs.ulp()
    let a = fbig!(0x01).with_rounding::<Zero>();
    let b = fbig!(0x1p - 8).with_rounding::<Zero>();
    let c = fbig!(0xffp - 8).with_rounding::<Zero>();
    test_add(&a, &b, &a);
    test_sub(&a, &b, &c);

    let a = fbig!(0x01).with_rounding::<Up>();
    let b = fbig!(0x1p - 8).with_rounding::<Up>();
    let c = fbig!(0x81p - 7).with_rounding::<Up>();
    let d = fbig!(0xffp - 8).with_rounding::<Up>();
    test_add(&a, &b, &c);
    test_sub(&a, &b, &d);

    let a = fbig!(0x01).with_rounding::<Down>();
    let b = fbig!(0x1p - 8).with_rounding::<Down>();
    let c = fbig!(0xffp - 8).with_rounding::<Down>();
    test_add(&a, &b, &a);
    test_sub(&a, &b, &c);

    let a = fbig!(0x01).with_rounding::<HalfAway>();
    let b = fbig!(0x1p - 8).with_rounding::<HalfAway>();
    let c = fbig!(0x81p - 7).with_rounding::<HalfAway>();
    let d = fbig!(0xffp - 8).with_rounding::<HalfAway>();
    test_add(&a, &b, &c);
    test_sub(&a, &b, &d);

    let a = fbig!(0x01).with_rounding::<HalfEven>();
    let b = fbig!(0x1p - 8).with_rounding::<HalfEven>();
    let c = fbig!(0xffp - 8).with_rounding::<HalfEven>();
    test_add(&a, &b, &a);
    test_sub(&a, &b, &c);

    // rhs much less than lhs
    let a = fbig!(0x01).with_rounding::<Zero>();
    let b = fbig!(0x1p - 100).with_rounding::<Zero>();
    let c = fbig!(0xffp - 8).with_rounding::<Zero>();
    test_add(&a, &b, &a);
    test_sub(&a, &b, &c);

    let a = fbig!(0x01).with_rounding::<Up>();
    let b = fbig!(0x1p - 100).with_rounding::<Up>();
    let c = fbig!(0x81p - 7).with_rounding::<Up>();
    test_add(&a, &b, &c);
    test_sub(&a, &b, &a);

    let a = fbig!(0x01).with_rounding::<Down>();
    let b = fbig!(0x1p - 100).with_rounding::<Down>();
    let c = fbig!(0xffp - 8).with_rounding::<Down>();
    test_add(&a, &b, &a);
    test_sub(&a, &b, &c);
}

/// `Context::sub(0, b) = -b` must be rounded with the context's mode applied to `-b` directly.
///
/// An earlier implementation rounded `b` first and then negated. That is only valid for the
/// sign-symmetric modes (Zero, Away, HalfEven, HalfAway); for the asymmetric directed modes
/// `Up` (toward +∞) and `Down` (toward −∞), `round(-x) != -round(x)`, so `0 - b` landed one
/// ULP off. These cases pin the correct rounding for both directions and both signs.
#[test]
fn test_sub_zero_operand_directed_rounding() {
    use dashu_float::round::mode::*;
    use dashu_float::{Context, Repr};
    use dashu_int::IBig;

    let zero = Repr::<10>::new(ibig!(0), 0);
    let repr = |sig: i64, exp: isize| Repr::<10>::new(IBig::from(sig), exp);

    // b = -1234 → 0 - b = +1234, rounded to precision 2:
    //   Up   (toward +∞): 1300     Down (toward −∞): 1200
    let b = repr(-1234, 0);
    assert_eq!(Context::<Up>::new(2).sub(&zero, &b).unwrap().value().repr(), &repr(13, 2));
    assert_eq!(
        Context::<Down>::new(2)
            .sub(&zero, &b)
            .unwrap()
            .value()
            .repr(),
        &repr(12, 2)
    );

    // b = +1234 → 0 - b = -1234, rounded to precision 2:
    //   Up   (toward +∞): -1200    Down (toward −∞): -1300
    let b = repr(1234, 0);
    assert_eq!(Context::<Up>::new(2).sub(&zero, &b).unwrap().value().repr(), &repr(-12, 2));
    assert_eq!(
        Context::<Down>::new(2)
            .sub(&zero, &b)
            .unwrap()
            .value()
            .repr(),
        &repr(-13, 2)
    );

    // The symmetric `Away` mode is unaffected by the negation order: ±1234 → ±1300.
    let b = repr(-1234, 0);
    assert_eq!(
        Context::<Away>::new(2)
            .sub(&zero, &b)
            .unwrap()
            .value()
            .repr(),
        &repr(13, 2)
    );
    let b = repr(1234, 0);
    assert_eq!(
        Context::<Away>::new(2)
            .sub(&zero, &b)
            .unwrap()
            .value()
            .repr(),
        &repr(-13, 2)
    );
}

/// Regression for [#127](https://github.com/cmpute/dashu/issues/127): an exponent gap wider than
/// `isize::MAX`.
///
/// The alignment subtracted the two exponents in `isize`. Two individually valid exponents can be
/// up to `usize::MAX` apart, so the subtraction overflowed: debug builds panicked on it, and in
/// release builds the wrapped position arithmetic (`ediff + ldigits`) could send the alignment
/// down a path that materializes the gap.
///
/// Whatever the gap, the small operand lies entirely below the rounding window, so the exact sum
/// sits strictly between two values that differ from the large operand by one unit in its last
/// working digit, and the rounding mode picks one of them. For `a·B^e1` with `d` digits, the unit
/// is `B^(e1−256+d)` for the sum and for both differences alike.
///
/// The large operand has one or two digits: the position `ediff + ldigits` overflows `usize`
/// only from two digits on, at the widest gaps.
#[test]
fn test_add_sub_exponent_gap_beyond_isize() {
    use dashu_base::Sign::{Negative, Positive};
    use dashu_float::round::{mode, Round, Rounding, Rounding::*};
    use dashu_float::{FBig, FpError, Repr, Word};
    use dashu_int::{IBig, UBig};
    use Neighbor::{Above, Below, Mid};

    // The large operand, or the value one unit in its last working digit above or below it.
    #[derive(Clone, Copy)]
    enum Neighbor {
        Mid,
        Above,
        Below,
    }

    // Adjacent `precision`-digit representable values around `±a·B^e1`. When `a == 1`
    // (an exact power of B), the neighbor strictly below lies in the finer binade where
    // the ULP is `B` times smaller.
    fn neighbor<const B: Word>(
        neighbor: Neighbor,
        neg: bool,
        a: &IBig,
        e1: isize,
        precision: usize,
    ) -> Repr<B> {
        let base = UBig::from_word(B);
        let d = a.ilog(&base) + 1; // digits of `a`
        let step = if matches!(neighbor, Neighbor::Below) && *a == IBig::ONE {
            precision + 1 - d
        } else {
            precision - d
        };
        let unit = IBig::from(base.pow(step));
        let offset = step as isize;
        let (significand, exponent) = match neighbor {
            Neighbor::Mid => (a.clone(), e1),
            Neighbor::Above => (a * &unit + IBig::ONE, e1 - offset),
            Neighbor::Below => (a * &unit - IBig::ONE, e1 - offset),
        };
        Repr::new(if neg { -significand } else { significand }, exponent)
    }

    // Expected values: the chosen neighbor, its sign, and the reported `Rounding` — the
    // adjustment relative to the exact value truncated toward zero.

    // Expected values of `large + small`, `large − small` and `small − large`.
    fn check<R: Round, const B: Word>(
        name: &str,
        exponents: (isize, isize),
        a: &IBig,
        b: &IBig,
        expected: [(Neighbor, bool, Rounding); 3],
    ) {
        let (e1, e2) = exponents;
        let (large, small) = (Repr::<B>::new(a.clone(), e1), Repr::<B>::new(b.clone(), e2));
        let expected = expected.map(|(n, neg, rnd)| (neighbor::<B>(n, neg, a, e1, 256), rnd));
        let context = Context::<R>::new(256);

        let cases = [
            (context.add(&large, &small), &expected[0], "large + small"),
            (context.add(&small, &large), &expected[0], "small + large"),
            (context.sub(&large, &small), &expected[1], "large − small"),
            (context.sub(&small, &large), &expected[2], "small − large"),
        ];
        for (result, (want, rnd), op) in cases {
            assert_eq!(
                result.map(|v| v.map(FBig::into_repr)),
                Ok(Inexact(want.clone(), *rnd)),
                "{name}: {op}"
            );
        }

        // the operators take the precision from the operands
        let x = FBig::<R, B>::from_parts(a.clone(), e1)
            .with_precision(256)
            .value();
        let y = FBig::<R, B>::from_parts(b.clone(), e2);
        let z = |i: usize| {
            let (significand, exponent) = expected[i].0.clone().into_parts();
            FBig::<R, B>::from_parts(significand, exponent)
        };
        test_add(&x, &y, &z(0));
        test_sub(&x, &y, &z(1));
        test_sub(&y, &x, &z(2));
    }

    // Expected values of (large + small, large − small, small − large) under each rounding mode.
    // The exact results are `mid + δ`, `mid − δ` and `−mid + δ` for a `δ` far below the unit in
    // the last working digit, so each of them lies between two adjacent values on that grid and
    // the mode picks one by its own direction: `Up`/`Down` take the upper/lower value, `Zero` and
    // `Away` the one of smaller/larger magnitude, and the nearest modes round back to `±mid`.
    macro_rules! check_modes {
        ($base:literal, $name:expr, $exponents:expr, $a:expr, $b:expr) => {{
            check::<mode::Zero, $base>(
                $name,
                $exponents,
                $a,
                $b,
                [
                    (Mid, false, NoOp),
                    (Below, false, NoOp),
                    (Below, true, NoOp),
                ],
            );
            check::<mode::Away, $base>(
                $name,
                $exponents,
                $a,
                $b,
                [
                    (Above, false, AddOne),
                    (Mid, false, AddOne),
                    (Mid, true, SubOne),
                ],
            );
            check::<mode::Up, $base>(
                $name,
                $exponents,
                $a,
                $b,
                [
                    (Above, false, AddOne),
                    (Mid, false, AddOne),
                    (Below, true, NoOp),
                ],
            );
            check::<mode::Down, $base>(
                $name,
                $exponents,
                $a,
                $b,
                [
                    (Mid, false, NoOp),
                    (Below, false, NoOp),
                    (Mid, true, SubOne),
                ],
            );
            check::<mode::HalfEven, $base>(
                $name,
                $exponents,
                $a,
                $b,
                [
                    (Mid, false, NoOp),
                    (Mid, false, AddOne),
                    (Mid, true, SubOne),
                ],
            );
            check::<mode::HalfAway, $base>(
                $name,
                $exponents,
                $a,
                $b,
                [
                    (Mid, false, NoOp),
                    (Mid, false, AddOne),
                    (Mid, true, SubOne),
                ],
            );
        }};
    }

    let one = ibig!(1);
    // a small operand far wider than one digit is still below the window
    let wide = (IBig::ONE << 100) - IBig::ONE;
    for (name, exponents) in [
        ("issue reproducer", (isize::MAX / 2 + 1, isize::MIN / 2)),
        ("widest gap with a finite result", (isize::MAX - 1, isize::MIN)),
    ] {
        for a in [ibig!(1), ibig!(3)] {
            for b in [&one, &wide] {
                check_modes!(2, name, exponents, &a, b);
            }
        }
    }
    // Decimal floats materialize powers of the base on the alignment paths that the gap must
    // never reach.
    for (name, exponents) in [
        ("issue reproducer", (isize::MAX / 2 + 1, isize::MIN / 2)),
        ("widest gap with a finite result", (isize::MAX - 1, isize::MIN)),
    ] {
        check_modes!(10, name, exponents, &ibig!(3), &one);
    }

    // At the widest gap possible (`isize::MAX` over `isize::MIN`) the large operand itself sits
    // on the `+inf` sentinel exponent, so a result that rounds back to it is reported as an
    // overflow by the result layer, like any other value landing on the sentinel.
    let (large, small) =
        (Repr::<2>::new(ibig!(3), isize::MAX), Repr::<2>::new(ibig!(1), isize::MIN));
    let context = Context::<mode::HalfEven>::new(256);
    assert_eq!(context.add(&large, &small), Err(FpError::Overflow(Positive)));
    assert_eq!(context.add(&small, &large), Err(FpError::Overflow(Positive)));
    assert_eq!(context.sub(&large, &small), Err(FpError::Overflow(Positive)));
    assert_eq!(context.sub(&small, &large), Err(FpError::Overflow(Negative)));
}

// ---- regression tests moved from float/src/add.rs ----

// Build a normalized Repr from a small integer significand and an exponent.
fn r<const B: Word>(sig: i128, exp: isize) -> Repr<B> {
    Repr::new(IBig::from(sig), exp)
}

// Severe cancellation must not collapse a genuinely small difference to 0.
// Pristine returned `0` for the first two rows: the trimmed alignment path
// keeps only a bounded low tail and its single re-expand can't recover the
// lost leading digits.
#[test]
fn sub_severe_cancellation_decimal() {
    let ctx = Context::<HalfAway>::new(3);
    // 1.00 - 0.99999999 = 1e-8 (exactly representable at precision 3)
    assert_eq!(
        ctx.sub(&r::<10>(100, -2), &r::<10>(99999999, -8))
            .unwrap()
            .value()
            .repr(),
        &r::<10>(1, -8)
    );
    // 1.00 - 0.99950001 = 4.9999e-4, rounds to 5.00e-4 (HalfAway)
    assert_eq!(
        ctx.sub(&r::<10>(100, -2), &r::<10>(99950001, -8))
            .unwrap()
            .value()
            .repr(),
        &r::<10>(500, -6)
    );
}

#[test]
fn sub_severe_cancellation_binary() {
    let ctx = Context::<HalfEven>::new(10);
    // 2^20 - (2^20 - 1) = 1, with the operands 20 exponent positions apart
    assert_eq!(
        ctx.sub(&r::<2>(1, 20), &r::<2>((1i128 << 20) - 1, 0))
            .unwrap()
            .value()
            .repr(),
        &r::<2>(1, 0)
    );
    // same magnitude gap but the smaller-exponent operand is on the left
    assert_eq!(
        ctx.sub(&r::<2>((1i128 << 20) - 1, 0), &r::<2>(1, 20))
            .unwrap()
            .value()
            .repr(),
        &r::<2>(-1, 0)
    );
    // 2^30 - (2^30 - 1) = 1
    assert_eq!(
        ctx.sub(&r::<2>(1, 30), &r::<2>((1i128 << 30) - 1, 0))
            .unwrap()
            .value()
            .repr(),
        &r::<2>(1, 0)
    );
}

// Effective subtraction reached through `Context::add` (opposite signs) must
// be fixed as well.
#[test]
fn add_effective_severe_cancellation() {
    let ctx = Context::<HalfEven>::new(10);
    // 2^20 + (-(2^20 - 1)) = 1
    assert_eq!(
        ctx.add(&r::<2>(1, 20), &r::<2>(-((1i128 << 20) - 1), 0))
            .unwrap()
            .value()
            .repr(),
        &r::<2>(1, 0)
    );
}

// The public operator path (`a - b`) routes through the same kernel.
#[test]
fn sub_operator_severe_cancellation() {
    let a = FBig::<HalfEven, 2>::from_parts(ibig!(1), 20);
    let b = FBig::<HalfEven, 2>::from_parts(IBig::from((1i128 << 20) - 1), 0);
    assert_eq!((a - b).repr(), &r::<2>(1, 0));
}

// Mild subtractions — the smaller operand stays below the larger's precision
// window — must keep their existing behavior and not be diverted to the
// full-width path. The result is rounded to the context precision (no guard
// digit): 101 - 0.2 = 100.8 rounds (HalfAway) to 101.
#[test]
fn sub_mild_rounds_to_precision() {
    use dashu_float::round::{Rounded, Rounding};

    let ctx = Context::<HalfAway>::new(3);
    let sum = ctx.sub(&r::<10>(101, 0), &r::<10>(2, -1)).unwrap();
    assert!(matches!(sum, Rounded::Inexact(_, Rounding::AddOne)));
    assert_eq!(sum.value().repr(), &r::<10>(101, 0));
    // exact differences still report Exact: 101 - 1.2 = 99.8 is representable
    let sum = ctx.sub(&r::<10>(101, 0), &r::<10>(12, -1)).unwrap();
    assert!(matches!(sum, Rounded::Exact(_)));
    assert_eq!(sum.value().repr(), &r::<10>(998, -1));
}

// The base-power step: the truncated significand sits exactly on B^(precision-1)
// and the low part pulls below it, where the precision-digit grid is one digit
// finer. A plain coarse-grid rounding would keep 100 for `100 - 0.06` (its
// frac 0.06 < 1/2) although 99.94 is past the true midpoint 99.95. Every
// rounding mode must decide on the finer grid.
#[test]
fn sub_base_power_step_all_modes() {
    // 99.94 lies between 99.9 and 100 with midpoint 99.95 → rounds DOWN to 99.9
    // under the nearest modes (past the midpoint) and stays below 100 under the
    // directed ones that round down here.
    assert_eq!(
        Context::<HalfEven>::new(3)
            .sub(&r::<10>(100, 0), &r::<10>(6, -2))
            .unwrap()
            .value()
            .repr(),
        &r::<10>(999, -1)
    );
    assert_eq!(
        Context::<HalfAway>::new(3)
            .sub(&r::<10>(100, 0), &r::<10>(6, -2))
            .unwrap()
            .value()
            .repr(),
        &r::<10>(999, -1)
    );
    // the exact tie 100 - 0.05 = 99.95: nearest modes round to 100 (the finer-grid
    // significand 1000 is even; HalfAway rounds away from zero), toward-zero modes
    // keep 99.9
    assert_eq!(
        Context::<HalfEven>::new(3)
            .sub(&r::<10>(100, 0), &r::<10>(5, -2))
            .unwrap()
            .value()
            .repr(),
        &r::<10>(100, 0)
    );
    assert_eq!(
        Context::<HalfAway>::new(3)
            .sub(&r::<10>(100, 0), &r::<10>(5, -2))
            .unwrap()
            .value()
            .repr(),
        &r::<10>(100, 0)
    );
    assert_eq!(
        Context::<mode::Zero>::new(3)
            .sub(&r::<10>(100, 0), &r::<10>(5, -2))
            .unwrap()
            .value()
            .repr(),
        &r::<10>(999, -1)
    );
    // 100 - 0.04 = 99.96: past the midpoint under nearest modes, still below 100
    assert_eq!(
        Context::<HalfEven>::new(3)
            .sub(&r::<10>(100, 0), &r::<10>(4, -2))
            .unwrap()
            .value()
            .repr(),
        &r::<10>(100, 0)
    );
    assert_eq!(
        Context::<mode::Away>::new(3)
            .sub(&r::<10>(100, 0), &r::<10>(6, -2))
            .unwrap()
            .value()
            .repr(),
        &r::<10>(100, 0)
    );
    // the low part arrives through the sticky path (astronomical gap): the sign
    // still must pull below the step — 1e10 - 6e-31 at precision 2 rounds to
    // 1.0e10 under nearest modes (the true value is above the midpoint)…
    assert_eq!(
        Context::<HalfEven>::new(2)
            .sub(&r::<10>(1, 10), &r::<10>(6, -31))
            .unwrap()
            .value()
            .repr(),
        &r::<10>(1, 10)
    );
    // …and to the below-step neighbor 9.9e9 under Zero (toward zero), where the
    // sticky alone decides the direction.
    assert_eq!(
        Context::<mode::Zero>::new(2)
            .sub(&r::<10>(1, 10), &r::<10>(6, -31))
            .unwrap()
            .value()
            .repr(),
        &r::<10>(99, 8)
    );
}

// At precision 1 every neighbor of a base power is again a base power, so the
// step recurs one level down after each fold; the handler must resolve the
// staircase correctly (and exactly-representable results stay Exact).
#[test]
fn sub_precision_one_staircase() {
    use dashu_float::round::Rounded;

    // 1 - 0.75 = 0.25, exactly representable at precision 1
    let ctx = Context::<HalfEven>::new(1);
    let sum = ctx.sub(&r::<2>(1, 0), &r::<2>(3, -2)).unwrap();
    assert!(matches!(sum, Rounded::Exact(_)));
    assert_eq!(sum.value().repr(), &r::<2>(1, -2));
    // 1 - 0.25 = 0.75, the exact tie between 0.5 and 1.0: ties-to-even keeps 1.0
    // (the finer-grid unit is 2^-1 and the kept significand 2 is even), toward-zero
    // rounds down to 0.5
    assert_eq!(
        Context::<HalfEven>::new(1)
            .sub(&r::<2>(1, 0), &r::<2>(1, -2))
            .unwrap()
            .value()
            .repr(),
        &r::<2>(1, 0)
    );
    assert_eq!(
        Context::<mode::Zero>::new(1)
            .sub(&r::<2>(1, 0), &r::<2>(1, -2))
            .unwrap()
            .value()
            .repr(),
        &r::<2>(1, -1)
    );
    // 1 - 0.5 = 0.5 exactly
    let ctx = Context::<HalfEven>::new(1);
    let sum = ctx.sub(&r::<2>(1, 0), &r::<2>(1, -1)).unwrap();
    assert!(matches!(sum, Rounded::Exact(_)));
    assert_eq!(sum.value().repr(), &r::<2>(1, -1));
    // decimal: 1 - 0.95 = 0.05 is representable at precision 1 (1 * 10^-2)
    let sum = Context::<HalfEven>::new(1)
        .sub(&r::<10>(1, 0), &r::<10>(95, -2))
        .unwrap();
    assert!(matches!(sum, Rounded::Exact(_)));
    assert_eq!(sum.value().repr(), &r::<10>(5, -2));
    // 1 - 0.05 = 0.95, the tie between 0.9 and 1.0: ties-to-even → 1.0, Zero → 0.9
    assert_eq!(
        Context::<HalfEven>::new(1)
            .sub(&r::<10>(1, 0), &r::<10>(5, -2))
            .unwrap()
            .value()
            .repr(),
        &r::<10>(1, 0)
    );
    assert_eq!(
        Context::<mode::Zero>::new(1)
            .sub(&r::<10>(1, 0), &r::<10>(5, -2))
            .unwrap()
            .value()
            .repr(),
        &r::<10>(9, -1)
    );
}

// Exact differences across the step keep reporting Exact: the fold consumes the
// whole low part and returns without a rounding adjustment.
#[test]
fn sub_base_power_step_exact() {
    use dashu_float::round::Rounded;

    // 100 - 0.2 = 99.8 exactly representable at precision 3
    let ctx = Context::<HalfAway>::new(3);
    let sum = ctx.sub(&r::<10>(100, 0), &r::<10>(2, -1)).unwrap();
    assert!(matches!(sum, Rounded::Exact(_)));
    assert_eq!(sum.value().repr(), &r::<10>(998, -1));
    // binary: 256 - 0.5 = 255.5 exactly representable at precision 9
    let ctx = Context::<HalfEven>::new(9);
    let sum = ctx.sub(&r::<2>(1, 8), &r::<2>(1, -1)).unwrap();
    assert!(matches!(sum, Rounded::Exact(_)));
    assert_eq!(sum.value().repr(), &r::<2>(511, -1));
}

// Regression for the branch-1 signum-proxy bug (SUM-BUG.md §2c): when the larger
// operand has fewer digits than the precision and a negligible operand is added,
// the sticky proxy must be positioned at the operand's *real* magnitude (`ediff`),
// not at `precision - ldigits`. The old positioning let the re-expand drag the
// sticky up to the LSB, where for base 2 + round-to-nearest it equals exactly half
// and injected a spurious ULP: `1 + 2^-100` at precision 10 gave `513*2^-9` (=
// 1.00195…) instead of `1`.
#[test]
fn add_negligible_short_operand_no_spurious_ulp() {
    // base 2 + HalfAway: the exact tie case
    let ctx = Context::<HalfAway>::new(10);
    assert_eq!(
        ctx.add(&r::<2>(1, 0), &r::<2>(1, -100))
            .unwrap()
            .value()
            .repr(),
        &r::<2>(1, 0)
    );
    assert_eq!(
        ctx.sub(&r::<2>(1, 0), &r::<2>(1, -100))
            .unwrap()
            .value()
            .repr(),
        &r::<2>(1, 0)
    );
    // larger short operand (digits < precision), negligible addend
    let ctx = Context::<HalfAway>::new(50);
    assert_eq!(
        ctx.add(&r::<2>(0x12345, 0), &r::<2>(1, -200))
            .unwrap()
            .value()
            .repr(),
        &r::<2>(0x12345, 0)
    );
    // base 10 was never affected (1 < ½·10), but check it stays correct
    let ctx = Context::<HalfAway>::new(10);
    assert_eq!(
        ctx.add(&r::<10>(1, 0), &r::<10>(1, -100))
            .unwrap()
            .value()
            .repr(),
        &r::<10>(1, 0)
    );
}

// The four ownership-aware `addsub_*` variants must produce the same value as
// each other (and therefore as `Context::add`/`sub`, which delegate to
// `addsub_rr`) across every input shape. The absolute correctness of
// `addsub_rr` is covered by the `ctx.add`/`ctx.sub` tests above; this guards
// that consuming vs borrowing an operand never changes the result.
fn assert_addsub_variants_agree<R: Round, const B: Word>(
    ctx: &Context<R>,
    a: &Repr<B>,
    b: &Repr<B>,
) {
    let add = ctx.addsub_rr(a, b, Positive).value();
    let sub = ctx.addsub_rr(a, b, Negative).value();
    assert_eq!(&ctx.addsub_vv(a.clone(), b.clone(), Positive).value(), &add);
    assert_eq!(&ctx.addsub_vr(a.clone(), b, Positive).value(), &add);
    assert_eq!(&ctx.addsub_rv(a, b.clone(), Positive).value(), &add);
    assert_eq!(&ctx.addsub_vv(a.clone(), b.clone(), Negative).value(), &sub);
    assert_eq!(&ctx.addsub_vr(a.clone(), b, Negative).value(), &sub);
    assert_eq!(&ctx.addsub_rv(a, b.clone(), Negative).value(), &sub);
}

#[test]
fn addsub_variants_agree() {
    let ctx = Context::<HalfAway>::new(3);
    // lhs has the larger exponent
    assert_addsub_variants_agree(&ctx, &r::<10>(1234, -2), &r::<10>(567, -5));
    // rhs has the larger exponent
    assert_addsub_variants_agree(&ctx, &r::<10>(567, -5), &r::<10>(1234, -2));
    // equal exponents
    assert_addsub_variants_agree(&ctx, &r::<10>(123, -2), &r::<10>(456, -2));
    // lhs is +0 (exercises the lhs-zero short-circuit in every variant)
    assert_addsub_variants_agree(&ctx, &r::<10>(0, 0), &r::<10>(123, -2));
    // rhs is +0
    assert_addsub_variants_agree(&ctx, &r::<10>(123, -2), &r::<10>(0, 0));
    // a negative operand (effective subtraction reached through `add`)
    assert_addsub_variants_agree(&ctx, &r::<10>(-123, -2), &r::<10>(456, -2));
}

// Severe cancellation must recover through every ownership path — especially
// `addsub_rv`, which bakes the sign into the owned rhs and routes it as the
// kernel's by-value (first) operand, a structurally different path from
// vv/vr/rr.
#[test]
fn addsub_severe_cancellation_all_variants() {
    let ctx = Context::<HalfEven>::new(10);
    let big = r::<2>(1, 20); // 2^20
    let near = r::<2>((1i128 << 20) - 1, 0); // 2^20 - 1
                                             // 2^20 - (2^20 - 1) = 1
    assert_eq!(&ctx.addsub_vv(big.clone(), near.clone(), Negative).value(), &r::<2>(1, 0));
    assert_eq!(&ctx.addsub_vr(big.clone(), &near, Negative).value(), &r::<2>(1, 0));
    assert_eq!(&ctx.addsub_rr(&big, &near, Negative).value(), &r::<2>(1, 0));
    // reversed: (2^20 - 1) - 2^20 = -1, through both rhs-owned and lhs-owned paths
    assert_eq!(&ctx.addsub_rv(&near, big.clone(), Negative).value(), &r::<2>(-1, 0));
    assert_eq!(&ctx.addsub_vv(near, big, Negative).value(), &r::<2>(-1, 0));
}

/// `x + (-0) == x` (and the same through `sub`), for a magnitude small enough that the
/// exponent gap to `-0`'s sentinel exponent reaches past the end of `x`'s significand.
///
/// Regression: the kernels tested only `is_pos_zero()` for their zero short-circuit, so
/// `-0` fell into the alignment path — where its sentinel exponent `-1` makes it look like
/// the *larger* operand, shifting `x`'s significand out entirely. `1e-16 + (-0)` returned
/// `0`, and the same for every `|x|` whose significand is shorter than the gap.
#[test]
fn addsub_neg_zero_is_identity_for_tiny_operands() {
    fn check<R: Round>(name: &str) {
        let ctx = Context::<R>::new(12);
        for (sig, exp) in [(1i128, -16), (1, -30), (12345, -40), (7, -3), (5, -2)] {
            let x = r::<10>(sig, exp);
            let neg_zero = Repr::<10>::neg_zero();
            let expected = r::<10>(sig, exp);
            assert_eq!(
                ctx.addsub_rr(&x, &neg_zero, Positive).value(),
                expected,
                "{name}: {sig}e{exp} + (-0)"
            );
            assert_eq!(
                ctx.addsub_rr(&neg_zero, &x, Positive).value(),
                expected,
                "{name}: (-0) + {sig}e{exp}"
            );
            // `x - (+0)` and `x - (-0)` are the same identity
            assert_eq!(
                ctx.addsub_rr(&x, &Repr::<10>::zero(), Negative).value(),
                expected,
                "{name}: {sig}e{exp} - (+0)"
            );
            assert_eq!(
                ctx.addsub_rr(&x, &neg_zero, Negative).value(),
                expected,
                "{name}: {sig}e{exp} - (-0)"
            );
            assert_addsub_variants_agree(&ctx, &x, &neg_zero);
        }
    }
    check::<HalfAway>("HalfAway");
    check::<HalfEven>("HalfEven");
    check::<mode::Down>("Down");
    check::<mode::Up>("Up");
    check::<mode::Zero>("Zero");
}

/// IEEE 754 §6.3 conformance for a sum/difference whose *both* operands are zero: the sign
/// of the exact zero. `x + x` (and `x − (−x)`) retains `x`'s sign even when `x` is zero;
/// an exact zero of mixed signs is `+0`, except under roundTowardNegative where it is `-0`.
///
/// Written as the explicit table rather than re-deriving the rule, so the test is an
/// independent restatement of the standard.
#[test]
fn addsub_signed_zero_results_match_ieee754() {
    // (lhs is -0, rhs is -0, sign of `lhs + rhs`, sign of `lhs - rhs`) under the ordinary
    // rounding modes, and the same under roundTowardNegative.
    let cases: [(bool, bool, bool, bool, bool, bool); 4] = [
        //  lhs-0  rhs-0 | add/normal  sub/normal | add/rtn  sub/rtn
        (true, true, true, false, true, true),
        (true, false, false, true, true, true),
        // `(+0) − (−0)` is `(+0) + (+0)`: the like-sign clause keeps it `+0` under *every*
        // mode, roundTowardNegative included.
        (false, true, false, false, true, false),
        (false, false, false, false, false, true),
    ];

    fn check<R: Round, const B: Word>(name: &str, cases: &[(bool, bool, bool, bool, bool, bool)]) {
        let ctx = Context::<R>::new(5);
        for &(lhs_neg, rhs_neg, add_neg, sub_neg, add_rtn, sub_rtn) in cases {
            let z = |neg: bool| {
                if neg {
                    Repr::<B>::neg_zero()
                } else {
                    Repr::<B>::zero()
                }
            };
            let (lhs, rhs) = (z(lhs_neg), z(rhs_neg));

            let add = ctx.addsub_rr(&lhs, &rhs, Positive).value();
            let neg = R::IS_ROUND_TOWARD_NEGATIVE;
            let want_add_neg = if neg { add_rtn } else { add_neg };
            assert_eq!(add.is_neg_zero(), want_add_neg, "{name}: (-0={lhs_neg}) + (-0={rhs_neg})");
            assert!(add.significand().is_zero());

            let sub = ctx.addsub_rr(&lhs, &rhs, Negative).value();
            let want_sub_neg = if neg { sub_rtn } else { sub_neg };
            assert_eq!(sub.is_neg_zero(), want_sub_neg, "{name}: (-0={lhs_neg}) - (-0={rhs_neg})");
            assert!(sub.significand().is_zero());

            // every ownership path agrees on the signed zero
            assert_addsub_variants_agree(&ctx, &lhs, &rhs);
        }
    }

    check::<HalfAway, 10>("HalfAway", &cases);
    check::<HalfEven, 10>("HalfEven", &cases);
    check::<mode::Up, 10>("Up", &cases);
    check::<mode::Zero, 10>("Zero", &cases);
    check::<mode::Down, 10>("Down", &cases); // roundTowardNegative
    check::<HalfEven, 2>("HalfEven base 2", &cases);
}

// An astronomically large exponent gap (here ~10⁹ digits) must not try to materialize the
// digit alignment: the smaller operand is a pure sticky below the rounding window, and the
// result is just the larger operand (rounded to nearest). Before the sticky collapse in
// `repr_round_sum`, base-10 inputs here died on an out-of-memory allocation (e.g. via
// `sinh(1e14)`, whose two exponentials sit ~10¹⁵ digits apart).
#[test]
fn addsub_astronomical_exponent_gap() {
    let ctx = Context::<HalfEven>::new(20);
    let big = r::<10>(12345, 1_000_000_000);
    let tiny = r::<10>(54321, -1_000_000_000);
    // big + tiny ≈ big (the tiny term is far below the window, but keeps the sum inexact:
    // both round-to-nearest and the directed modes round back to big itself)
    let sum = ctx.add(&big, &tiny).unwrap().value();
    assert_eq!(sum.repr().exponent(), big.exponent());
    // big - tiny likewise
    let diff = ctx.sub(&big, &tiny).unwrap().value();
    assert_eq!(diff.repr().exponent(), big.exponent());
    // tiny - big ≈ -big
    let neg = ctx.sub(&tiny, &big).unwrap().value();
    assert_eq!(neg.repr().sign(), dashu_base::Sign::Negative);
    assert_eq!(neg.repr().exponent(), big.exponent());
}

// Padding a short significand up to the context precision shifts the
// aligned exponent down; when the sum lands exactly on the underflow
// sentinel exponent with a nonzero significand, the operation must
// report `Underflow` instead of returning a repr that collides with the
// `-inf` sentinel encoding.
#[test]
fn addsub_exponent_underflow_saturation() {
    let ctx = Context::<HalfEven>::new(500);
    let tiny = r::<2>(0x1234_5678_9abc_def0u64 as i128, isize::MIN + 1);
    let tinier = r::<2>(3, isize::MIN);
    assert_eq!(ctx.add(&tiny, &tinier), Err(FpError::Underflow(Positive)));
    assert_eq!(ctx.sub(&tiny, &tinier), Err(FpError::Underflow(Positive)));
}

// Severe cancellation at the four required base-2 precision settings:
// 2^p - (2^p - 1) = 1 through the exact full-difference branch.
#[test]
fn test_severe_cancellation_precision_settings() {
    for p in [20usize, 50, 100, 500] {
        let ctx = Context::<HalfEven>::new(p);
        let big = Repr::<2>::new(IBig::ONE << p, 0);
        let near = Repr::<2>::new((IBig::ONE << p) - IBig::ONE, 0);
        let got = ctx.sub(&big, &near).unwrap().value();
        assert_eq!(got.repr(), &Repr::<2>::new(IBig::ONE, 0), "p={p}");
        assert_eq!(got.precision(), p);
    }
}

/// Regression for [#152](https://github.com/cmpute/dashu/issues/152): `Context::add`/`sub`
/// (and `FBig` `+`/`-`) must return a correctly-rounded `p`-digit result, never a
/// `(p + 1)`-digit guard-digit value that causes double rounding when rounded to `p`.
#[test]
fn test_issue_152_correctly_rounded_no_guard_digit() {
    use dashu_float::{round::mode::HalfEven, FBig, Repr};
    use dashu_int::IBig;

    type F = FBig<HalfEven, 2>;

    // Issue #152 minimal reproducer: (-24) + 3 = -21, rounded to 2 bits (HalfEven) is -24.
    let ctx = Context::<HalfEven>::new(2);
    let a = Repr::<2>::new(IBig::from(-3), 3); // -24
    let b = Repr::<2>::new(IBig::from(3), 0); // 3
    let sum = ctx.add(&a, &b).unwrap().value();
    assert_eq!(sum.repr(), &Repr::<2>::new(IBig::from(-3), 3));
    assert!(sum.digits() <= 2);

    let z = F::from_repr(a, ctx) + F::from_repr(b, ctx);
    assert_eq!(z.repr(), &Repr::<2>::new(IBig::from(-3), 3));
    assert!(z.digits() <= 2);

    // Issue #152 larger reproducer: p = 11, 3*2^6 + (-4500323)*2^4 → -1099*2^16.
    let ctx11 = Context::<HalfEven>::new(11);
    let a = Repr::<2>::new(IBig::from(3), 6);
    let b = Repr::<2>::new(IBig::from(-4_500_323), 4);
    let sum = ctx11.add(&a, &b).unwrap().value();
    assert_eq!(sum.repr(), &Repr::<2>::new(IBig::from(-1099), 16));
    assert!(sum.digits() <= 11);
}

/// Exact-oracle verification of `Context::add`/`sub` at power-of-base boundaries,
/// near-boundaries, and Branch-3 cancellation onto a power of base, across all six
/// rounding modes, five bases (binary, hex, decimal, odd bases 3 and 7), and the full
/// required precision ladder (`1, 2, 3, 20, 50, 100, 500`).
#[test]
fn test_add_sub_strict_rounding_boundary_oracle() {
    use dashu_float::round::{mode, Round};
    use dashu_float::{FBig, Repr, Word};
    use dashu_int::{IBig, UBig};

    fn check_exact_oracle<R: Round, const B: Word>(a: &Repr<B>, b: &Repr<B>, p: usize, tag: &str) {
        let ctx = Context::<R>::new(p);
        let exact = Context::<R>::new(0);

        let got_add = ctx.add(a, b).unwrap().value();
        let want_add = exact.add(a, b).unwrap().value().with_precision(p).value();
        assert!(
            got_add.digits() <= p,
            "add exceeded p={p} ({tag}): digits={} got={got_add:?}",
            got_add.digits()
        );
        assert_eq!(got_add.repr(), want_add.repr(), "add mismatch p={p} ({tag}) a={a:?} b={b:?}");

        let got_sub = ctx.sub(a, b).unwrap().value();
        let want_sub = exact.sub(a, b).unwrap().value().with_precision(p).value();
        assert!(
            got_sub.digits() <= p,
            "sub exceeded p={p} ({tag}): digits={} got={got_sub:?}",
            got_sub.digits()
        );
        assert_eq!(got_sub.repr(), want_sub.repr(), "sub mismatch p={p} ({tag}) a={a:?} b={b:?}");

        // Commutativity / antisymmetry with swapped operand order (exercises `small_large`).
        let got_add_sw = ctx.add(b, a).unwrap().value();
        assert_eq!(got_add_sw.repr(), want_add.repr(), "add swap mismatch p={p} ({tag})");

        let got_sub_sw = ctx.sub(b, a).unwrap().value();
        let want_sub_sw = exact.sub(b, a).unwrap().value().with_precision(p).value();
        assert!(got_sub_sw.digits() <= p);
        assert_eq!(got_sub_sw.repr(), want_sub_sw.repr(), "sub swap mismatch p={p} ({tag})");

        // Operator path on `FBig` agrees when operands fit in `p`.
        let fa = FBig::<R, B>::from_repr(a.clone(), Context::new(0))
            .with_precision(p)
            .value();
        let fb = FBig::<R, B>::from_repr(b.clone(), Context::new(0))
            .with_precision(p)
            .value();
        if fa.repr() == a && fb.repr() == b {
            assert_eq!((&fa + &fb).repr(), want_add.repr());
            assert_eq!((&fa - &fb).repr(), want_sub.repr());
        }
    }

    fn check_all_modes<const B: Word>(a: &Repr<B>, b: &Repr<B>, p: usize, tag: &str) {
        check_exact_oracle::<mode::Zero, B>(a, b, p, tag);
        check_exact_oracle::<mode::Away, B>(a, b, p, tag);
        check_exact_oracle::<mode::Up, B>(a, b, p, tag);
        check_exact_oracle::<mode::Down, B>(a, b, p, tag);
        check_exact_oracle::<mode::HalfEven, B>(a, b, p, tag);
        check_exact_oracle::<mode::HalfAway, B>(a, b, p, tag);
    }

    fn sweep_base<const B: Word>(precisions: &[usize]) {
        let base = UBig::from_word(B);
        let half = (B / 2).max(1) as i64;
        for &p in precisions {
            let bp1 = IBig::from(base.pow(p - 1)); // B^(p-1)
            let b_val = IBig::from(B);

            // 1. Exact power of B minus perturbations around the finer-grid half-ULP,
            //    full-ULP, and far below the window (sticky path), both signs.
            let large_pow = Repr::<B>::new(IBig::ONE, p as isize + 5);
            let neg_large_pow = Repr::<B>::new(IBig::NEG_ONE, p as isize + 5);
            let deltas: &[(i64, isize)] = &[
                (1, 4),                   // 1/B of coarse ULP
                (half, 3),                // exact half of finer ULP (for even B)
                (half * B as i64 + 1, 2), // just above half of finer ULP
                (half * B as i64 - 1, 2), // just below half of finer ULP
                (1, 0),                   // small inside window
                (1, -20),                 // far below window (sticky path)
                ((B - 1) as i64, 3),      // nearly 1 finer ULP
            ];
            for &(d, de) in deltas {
                if d == 0 {
                    continue;
                }
                let small = Repr::<B>::new(IBig::from(d), de);
                check_all_modes(&large_pow, &small, p, "pow - small");
                check_all_modes(&neg_large_pow, &small, p, "-pow + small");
            }

            // 2. Just above B^(p-1) (no binade crossing) and just below B^p.
            let above_pow = Repr::<B>::new(&bp1 + IBig::ONE, 6);
            let near_top = Repr::<B>::new(&bp1 * &b_val - IBig::ONE, 6);
            for &(d, de) in &[(half, 5), (half * B as i64 + 1, 4), (1, -15)] {
                let small = Repr::<B>::new(IBig::from(d), de);
                check_all_modes(&above_pow, &small, p, "above_pow");
                check_all_modes(&near_top, &small, p, "near_top");
            }

            // 3. Branch-3 cancellation landing squarely on B^(p-1) with `signif_lo == 0`
            //    and opposite-sign `low` (e.g. `1000999*10 - 9999` for B=10, p=3):
            //    `lhs = (B^(p+3) + B^3 - 1) * B^1`, `rhs = (B^4 - 1) * B^0`.
            let b3 = IBig::from(base.pow(3));
            let b4 = IBig::from(base.pow(4));
            let lhs_b3 = Repr::<B>::new(&bp1 * &b4 + &b3 - IBig::ONE, 1);
            let rhs_b3 = Repr::<B>::new(&b4 - IBig::ONE, 0);
            check_all_modes(&lhs_b3, &rhs_b3, p, "branch3-cancel-to-pow");
            // Same with exact half-finer-ULP remainder in `r`:
            let rhs_b3_tie = Repr::<B>::new((&b3 - IBig::ONE) * &b_val + IBig::from(half), 0);
            check_all_modes(&lhs_b3, &rhs_b3_tie, p, "branch3-cancel-to-pow-tie");
        }
    }

    sweep_base::<2>(&[1, 2, 3, 20, 50, 100, 500]);
    sweep_base::<10>(&[1, 2, 3, 20, 50, 100, 500]);
    sweep_base::<16>(&[1, 2, 3, 20, 50, 100]);
    sweep_base::<3>(&[1, 2, 3, 20, 50]);
    sweep_base::<7>(&[1, 2, 3, 20, 50]);
}

// ---------------------------------------------------------------------------
// Regressions for the addition / subtraction reports of the Hegel triage
// (from the #129 triage).
// ---------------------------------------------------------------------------

mod triage {
    use core::cmp::Ordering;
    use dashu_base::{AbsOrd, Approximation::*, Sign};
    use dashu_float::{
        round::{mode, Round, Rounding},
        Context, FBig, FpError, Repr, Word,
    };
    use dashu_int::IBig;

    fn repr<const B: Word>(sig: i128, exp: isize) -> Repr<B> {
        Repr::new(sig.into(), exp)
    }

    /// The `Rounding` flag of an inexact sum is the adjustment applied to the exact value
    /// *truncated toward zero* — the convention of every other operation: `NoOp` when the
    /// result is smaller in magnitude than the exact sum, `AddOne` / `SubOne` when a positive /
    /// negative result is larger in magnitude. When the operands partly cancelled, the flag
    /// used to be relative to an intermediate significand instead, so that e.g. `Away` reported
    /// `NoOp` for a result it had rounded away from zero, and `Zero` reported `SubOne`.
    #[test]
    fn test_add_sub_rounding_flag_direction() {
        fn check<R: Round, const B: Word>() {
            let exact_ctx = Context::<R>::new(0);
            let sigs = [1i128, 3, 7, 11, 999, (1 << 60) - 1, 123456789012345678];
            let gaps = [
                0isize, 1, 2, 3, 5, 19, 21, 49, 52, 60, 99, 130, 499, 503, 2000,
            ];
            for precision in [1usize, 2, 20, 50, 53, 100, 500] {
                let ctx = Context::<R>::new(precision);
                for a_sig in sigs {
                    for b_sig in sigs {
                        for gap in gaps {
                            for (a_sign, b_sign) in [(1, 1), (1, -1), (-1, 1), (-1, -1)] {
                                let a = repr::<B>(a_sign * a_sig, gap);
                                let b = repr::<B>(b_sign * b_sig, 0);
                                for (x, y) in [(&a, &b), (&b, &a)] {
                                    let cases = [
                                        (ctx.add(x, y), exact_ctx.add(x, y)),
                                        (ctx.sub(x, y), exact_ctx.sub(x, y)),
                                    ];
                                    for (got, exact) in cases {
                                        let exact = exact.unwrap().value();
                                        check_flag(got.unwrap(), &exact, precision);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        fn check_flag<R: Round, const B: Word>(
            got: dashu_float::round::Rounded<FBig<R, B>>,
            exact: &FBig<R, B>,
            precision: usize,
        ) {
            match got {
                Exact(v) => assert_eq!(v.repr(), exact.repr()),
                Inexact(v, flag) => {
                    assert!(v.repr().digits() <= precision);
                    let expected = match (v.abs_cmp(exact), v.sign()) {
                        (Ordering::Less, _) => Rounding::NoOp,
                        (Ordering::Greater, Sign::Positive) => Rounding::AddOne,
                        (Ordering::Greater, Sign::Negative) => Rounding::SubOne,
                        (Ordering::Equal, _) => panic!("inexact flag on an exact result"),
                    };
                    assert_eq!(
                        flag,
                        expected,
                        "exact {:?}, got {:?} at precision {precision}",
                        exact.repr(),
                        v.repr()
                    );
                }
            }
        }

        check::<mode::Zero, 2>();
        check::<mode::Away, 2>();
        check::<mode::Up, 2>();
        check::<mode::Down, 10>();
        check::<mode::HalfEven, 2>();
        check::<mode::HalfAway, 10>();
        check::<mode::Away, 10>();

        // the reported cases
        let ctx = Context::<mode::Away>::new(1);
        let (one, four) = (repr::<2>(1, 0), repr::<2>(1, 2));
        let got = ctx.sub(&one, &four).unwrap(); // -3 rounds away from zero to -4
        assert_eq!(got, Inexact(FBig::from_repr(repr(-1, 2), ctx), Rounding::SubOne));
        let got = ctx.sub(&four, &one).unwrap(); // 3 rounds away from zero to 4
        assert_eq!(got, Inexact(FBig::from_repr(repr(1, 2), ctx), Rounding::AddOne));
        let ctx = Context::<mode::Away>::new(53);
        let got = ctx.sub(&repr::<2>(1, 60), &one).unwrap(); // 2^60 - 1 rounds to 2^60
        assert_eq!(got, Inexact(FBig::from_repr(repr(1, 60), ctx), Rounding::AddOne));
    }

    /// The operands' exponents can be further apart than `isize::MAX`: the distance is
    /// unsigned. `1·2^1 + 1·2^(isize::MIN+1)` used to panic with "attempt to subtract with
    /// overflow" in debug builds.
    #[test]
    fn test_add_sub_exponent_gap_beyond_isize() {
        fn check<R: Round, const B: Word>() {
            for precision in [20usize, 50, 100, 500] {
                let ctx = Context::<R>::new(precision);
                let tiny_exps = [isize::MIN + 1, isize::MIN + 2, isize::MIN / 2];
                for (big_exp, tiny_exp) in [
                    (0isize, tiny_exps[0]),
                    (1, tiny_exps[0]),
                    (2, tiny_exps[1]),
                    (isize::MAX - 1, -1),
                    (isize::MAX - 1, tiny_exps[0]),
                    (isize::MAX / 2 + 5, tiny_exps[2]),
                ] {
                    for (big_sig, tiny_sig) in [(1, 1), (1, -1), (-3, 1), (-3, -1)] {
                        let (big, tiny) =
                            (repr::<B>(big_sig, big_exp), repr::<B>(tiny_sig, tiny_exp));
                        // the tiny operand only acts as a sticky digit: the result is the big
                        // operand, or its neighbour toward the tiny one
                        for sum in [ctx.add(&big, &tiny), ctx.add(&tiny, &big)] {
                            let sum = match sum.unwrap() {
                                Inexact(v, _) => v,
                                Exact(v) => panic!("exact: {v:?}"),
                            };
                            let delta = Context::<R>::new(0).sub(sum.repr(), &big).unwrap().value();
                            assert!(
                                delta.repr().significand().is_zero()
                                    || delta.sign() == Sign::from(tiny_sig < 0)
                            );
                            assert!(sum.repr().digits() <= precision);
                            let x = FBig::<R, B>::from_repr(big.clone(), ctx);
                            let y = FBig::<R, B>::from_repr(tiny.clone(), ctx);
                            assert_eq!(&x + &y, sum);
                            assert_eq!(y.clone() + x.clone(), sum);
                            assert_eq!(&x - &(-y), sum);
                        }
                    }
                }
            }
        }
        check::<mode::HalfEven, 2>();
        check::<mode::Zero, 2>();
        check::<mode::Up, 10>();
        check::<mode::Down, 10>();
        check::<mode::HalfAway, 10>();

        // the reported case
        let ctx = Context::<mode::HalfEven>::new(20);
        let (big, tiny) = (repr::<2>(1, 1), repr::<2>(1, isize::MIN + 1));
        assert_eq!(ctx.add(&big, &tiny).unwrap().value().repr(), &big);
    }

    /// A sum that leaves the exponent range overflows like every other operation: `+` and
    /// `-` saturate through `Context::unwrap_fp`, exactly as `Context::add` followed by
    /// `unwrap_fp` (and as `*` does). They used to return the out-of-range significand at
    /// the sentinel exponent, a value that is neither infinite nor a valid finite number.
    #[test]
    fn test_add_sub_exponent_overflow_saturates() {
        fn check<R: Round, const B: Word>() {
            let e = isize::MAX - 1;
            for precision in [1usize, 20, 50, 100, 500] {
                let ctx = Context::<R>::new(precision);
                let b_minus_1 = B as i128 - 1;
                for sign in [1i128, -1] {
                    let a = FBig::<R, B>::from_repr(repr(sign, e), ctx);
                    let b = FBig::<R, B>::from_repr(repr(sign * b_minus_1, e), ctx);
                    // 1·B^e + (B−1)·B^e = B^(e+1): the exponent reaches isize::MAX
                    let result = ctx.add(a.repr(), b.repr());
                    assert_eq!(result, Err(FpError::Overflow(Sign::from(sign < 0))));
                    let expected = ctx.unwrap_fp(result);
                    assert_eq!(&a + &b, expected);
                    assert_eq!(a.clone() + b.clone(), expected);
                    assert_eq!(&a - &(-b.clone()), expected);
                    assert_eq!(a.clone() - (-b.clone()), expected);
                    // the same magnitude through a product
                    let base = FBig::<R, B>::from_repr(repr(B as i128, 0), ctx);
                    assert_eq!(&a * &base, expected);
                    // a sum that does not carry stays finite and exact
                    if B > 2 {
                        let c = FBig::<R, B>::from_repr(repr(sign * (b_minus_1 - 1), e), ctx);
                        assert_eq!((&a + &c).repr(), &repr(sign * b_minus_1, e));
                    }
                }
            }
        }
        check::<mode::HalfEven, 10>();
        check::<mode::HalfAway, 10>();
        check::<mode::Zero, 2>();
        check::<mode::Up, 10>();
        check::<mode::Down, 2>();
        check::<mode::Away, 2>();

        // nearest and outward modes reach the infinity, like the reported case expects
        type F = FBig<mode::HalfEven, 10>;
        let e = isize::MAX - 1;
        let sum = &F::from_parts(IBig::from(1), e) + &F::from_parts(IBig::from(9), e);
        assert!(sum.repr().is_infinite() && sum.sign() == Sign::Positive);
        let diff = &F::from_parts(IBig::from(-1), e) - &F::from_parts(IBig::from(9), e);
        assert!(diff.repr().is_infinite() && diff.sign() == Sign::Negative);
    }

    /// An integer operand (a primitive, `UBig` or `IBig`) is exact: next to an
    /// unlimited-precision float the result stays exact and unlimited. The integer used to
    /// bring the number of its digits as a precision, which — "unlimited" yielding to any
    /// limited precision — became the precision of the result: `12.34 + 1u8` was `10` (F41).
    /// The operators of `*` and `/` share the conversion and are covered here too.
    #[test]
    fn test_integer_operand_keeps_unlimited_precision() {
        use dashu_float::CachedFBig;
        use dashu_int::UBig;
        use std::panic::{catch_unwind, AssertUnwindSafe};

        #[track_caller]
        fn same<R: Round, const B: Word>(got: FBig<R, B>, want: &FBig<R, B>) {
            assert_eq!(got.repr(), want.repr());
            assert_eq!(got.precision(), want.precision());
        }

        fn check<R: Round, const B: Word>() {
            let exact = Context::<R>::new(0);
            let x = FBig::<R, B>::from_repr(repr(1234, -2), exact);
            let cx = CachedFBig::with_cache(x.repr().clone(), exact);

            macro_rules! check_integer {
                ($n:expr) => {{
                    let n = $n;
                    // the same integer as an exact float
                    let f = FBig::<R, B>::from_repr(Repr::from(IBig::from(n.clone())), exact);
                    let (sum, diff, rdiff, prod) = (&x + &f, &x - &f, &f - &x, &x * &f);
                    assert_eq!(sum.precision(), 0);

                    same(&x + n.clone(), &sum);
                    same(x.clone() + &n, &sum);
                    same(n.clone() + &x, &sum);
                    same(&n + x.clone(), &sum);
                    same(&x - n.clone(), &diff);
                    same(x.clone() - &n, &diff);
                    same(n.clone() - &x, &rdiff);
                    same(&n - x.clone(), &rdiff);
                    same(&x * n.clone(), &prod);
                    same(n.clone() * &x, &prod);
                    let mut y = x.clone();
                    y += n.clone();
                    same(y, &sum);
                    let mut y = x.clone();
                    y -= &n;
                    same(y, &diff);
                    let mut y = x.clone();
                    y *= n.clone();
                    same(y, &prod);

                    // the cached wrapper mirrors the operators
                    same((&cx + n.clone()).into_fbig(), &sum);
                    same((n.clone() - &cx).into_fbig(), &rdiff);
                    same((cx.clone() * &n).into_fbig(), &prod);
                    let mut cy = cx.clone();
                    cy -= n.clone();
                    same(cy.into_fbig(), &diff);

                    // a limited precision is combined with the digits of the integer, as
                    // it is for the integer converted with `From`
                    for precision in [20usize, 50, 100, 500] {
                        let xp = x.clone().with_precision(precision).value();
                        let fp = FBig::<R, B>::from(n.clone());
                        same(&xp + n.clone(), &(&xp + &fp));
                        same(n.clone() - &xp, &(&fp - &xp));
                        same(&xp * n.clone(), &(&xp * &fp));
                        same(&xp / 7u8, &(&xp / FBig::<R, B>::from(7u8)));
                        assert_eq!((&xp + n.clone()).precision(), precision.max(fp.precision()));
                    }
                }};
            }
            check_integer!(0u8);
            check_integer!(1u8);
            check_integer!(5i32);
            check_integer!(-77i64);
            check_integer!(usize::MAX);
            check_integer!(u128::MAX);
            check_integer!(i128::MIN);
            check_integer!(UBig::from(123456789u32).pow(9));
            check_integer!(-IBig::from(987654321u32).pow(7));
            same(&x + 0u8, &x);

            // A quotient has no unlimited-precision form in general: dividing an
            // unlimited-precision float by an integer panics like dividing it by an
            // unlimited-precision float does (it used to round to the digits of the integer).
            let four = FBig::<R, B>::from_repr(repr(4, 0), exact);
            assert!(catch_unwind(AssertUnwindSafe(|| &x / &four)).is_err());
            assert!(catch_unwind(AssertUnwindSafe(|| &x / 4u8)).is_err());
            assert!(catch_unwind(AssertUnwindSafe(|| 4u8 / &x)).is_err());
        }
        check::<mode::HalfAway, 10>();
        check::<mode::HalfEven, 2>();
        check::<mode::Zero, 10>();
        check::<mode::Up, 3>();

        // the reported case
        use core::str::FromStr;
        let x = dashu_float::DBig::from_str("12.34").unwrap();
        let x = x.with_precision(0).value();
        let sum = &x + 1u8;
        assert_eq!(sum, dashu_float::DBig::from_str("13.34").unwrap());
        assert_eq!(sum.precision(), 0);
        assert_eq!(1u8 - &x, dashu_float::DBig::from_str("-11.34").unwrap());
        let mut y = x.clone();
        y += 5i32;
        assert_eq!(y, dashu_float::DBig::from_str("17.34").unwrap());
    }
}
