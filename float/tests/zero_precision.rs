//! Tests for the precision of zero and one results.
//!
//! The precision of a result is inherited from its operands, whatever the value of the result:
//! an exact zero or one keeps the precision it was produced at, and rounding all the digits
//! away leaves one digit. Neither turns a finite precision into an unlimited one.

mod helpers;

use core::str::FromStr;

use dashu_base::{ParseError, Sign};
use dashu_float::{round::mode, CachedFBig, Context, DBig, FBig, Repr};
use dashu_int::IBig;

type FBin = FBig<mode::Zero, 2>;

/// The special cases of the transcendental functions return their exact zero or one with the
/// precision of the operand, so that a following function has a precision to work with.
#[test]
fn test_special_results_keep_precision() {
    fn check<R: dashu_float::round::ErrorBounds>() {
        for precision in [20usize, 50, 100, 500] {
            let context = Context::<R>::new(precision);
            let exact = |n: i32| FBig::<R>::from_repr(Repr::new(n.into(), 0), context);
            let one = exact(1);
            let two = exact(2);
            let seven = exact(7);
            let zero = FBig::<R>::from_repr(Repr::zero(), context);
            let neg_zero = FBig::<R>::from_repr(Repr::neg_zero(), context);

            let zeros = [
                one.ln(),
                one.log2(),
                one.log10(),
                zero.ln_1p(),
                neg_zero.ln_1p(),
                zero.exp_m1(),
                neg_zero.exp_m1(),
                neg_zero.powf(&seven),
                neg_zero.powi(3.into()),
                zero.sqrt(),
                zero.nth_root(3),
                zero.hypot(&neg_zero),
                zero.sin(),
                zero.tan(),
                zero.asin(),
                zero.atan(),
                zero.sinh(),
                zero.tanh(),
                zero.asinh(),
                zero.atanh(),
            ];
            let ones = [
                neg_zero.exp(),
                two.powi(0.into()),
                two.powf(&neg_zero),
                one.powf(&exact(-3)),
                zero.cos(),
                zero.cosh(),
            ];
            for result in zeros {
                assert!(result.repr().significand().is_zero(), "{result:?}");
                assert_eq!(result.precision(), precision);
                // the next function has a precision to work with
                assert_eq!(result.sin().precision(), precision);
            }
            for result in ones {
                assert!(result.repr().is_one(), "{result:?}");
                assert_eq!(result.precision(), precision);
                assert_eq!(result.exp().precision(), precision);
            }

            // the sign of a signed zero is kept where the function preserves it
            assert!(neg_zero.ln_1p().repr().is_neg_zero());
            assert!(neg_zero.exp_m1().repr().is_neg_zero());
            assert!(neg_zero.powi(3.into()).repr().is_neg_zero());
            // powf on a zero base keeps the sign for an odd integer exponent (F22)
            assert!(neg_zero.powf(&seven).repr().is_neg_zero());

            // the limits at negative infinity
            let neg_inf = FBig::<R>::NEG_INFINITY
                .clone()
                .with_precision(precision)
                .value();
            assert_eq!(neg_inf.exp().precision(), precision);
            let limit = neg_inf.exp_m1();
            assert_eq!(limit, -one.clone());
            assert_eq!(limit.precision(), precision);
        }
    }
    check::<mode::Zero>();
    check::<mode::Away>();
    check::<mode::Up>();
    check::<mode::Down>();
    check::<mode::HalfEven>();
    check::<mode::HalfAway>();

    // an operand with unlimited precision gets an exact result with unlimited precision
    assert_eq!(FBig::<mode::Zero>::ONE.ln().precision(), 0);
    assert_eq!(FBig::<mode::Zero>::ZERO.exp().precision(), 0);
    assert_eq!(FBig::<mode::Zero>::ZERO.exp_m1().precision(), 0);
    assert_eq!(FBig::<mode::Zero>::ONE.powi(0.into()).precision(), 0);
    assert_eq!(FBig::<mode::Zero>::NEG_INFINITY.exp_m1().precision(), 0);
}

/// Rounding all the digits away leaves one digit; only a number with unlimited precision
/// rounds to a result with unlimited precision.
#[test]
fn test_rounded_away_keeps_one_digit() {
    fn check<R: dashu_float::round::ErrorBounds>() {
        for precision in [20usize, 50, 100, 500] {
            let context = Context::<R>::new(precision);
            let one = FBig::<R>::from_repr(Repr::one(), context);
            let five = FBig::<R>::from_repr(Repr::new(ibig!(5), 0), context);
            // 2^-(p+3) has one digit at precision p and is below one half
            let tiny =
                FBig::<R>::from_repr(Repr::new(IBig::ONE, -(precision as isize + 3)), context);
            let neg_tiny = -tiny.clone();
            // 0.0111…1 with p ones: every digit is fractional and the number is below one half
            let all_fractional = FBig::<R>::from_repr(
                Repr::new((IBig::ONE << precision) - IBig::ONE, -(precision as isize + 1)),
                context,
            );

            // the zeros that stand for all the digits rounded away
            let zeros = [
                tiny.round(),
                tiny.trunc(),
                tiny.floor(),
                neg_tiny.round(),
                neg_tiny.trunc(),
                neg_tiny.ceil(),
                all_fractional.trunc(),
                all_fractional.floor(),
                all_fractional.round(),
                five.fract(),
                five.clone().split_at_point().1,
                tiny.clone().split_at_point().0,
                neg_tiny.clone().split_at_point().0,
                all_fractional.clone().split_at_point().0,
            ];
            for result in zeros {
                assert!(result.repr().significand().is_zero(), "{result:?}");
                assert_eq!(result.precision(), 1);
            }
            // the ones rounded up from below
            for result in [tiny.ceil(), neg_tiny.floor(), all_fractional.ceil()] {
                assert!(result == one || result == -one.clone(), "{result:?}");
                assert_eq!(result.precision(), 1);
            }
            // `quantize` rounds with the mode of the type, so its result is 0, 1 or -1
            for result in [tiny.quantize(0).value(), neg_tiny.quantize(0).value()] {
                assert!(result == FBig::<R>::ZERO || result == one || result == -one.clone());
                assert_eq!(result.precision(), 1);
            }

            // round, trunc, floor, ceil and the split keep the sign of zero
            assert!(neg_tiny.round().repr().is_neg_zero());
            assert!(neg_tiny.trunc().repr().is_neg_zero());
            assert!(neg_tiny.ceil().repr().is_neg_zero());
            assert!(neg_tiny.split_at_point().0.repr().is_neg_zero());

            // the next operation has a precision to work with
            assert_eq!(tiny.round().sin().precision(), 1);
            assert_eq!(five.fract().exp().precision(), 1);
        }
    }
    check::<mode::Zero>();
    check::<mode::Away>();
    check::<mode::Up>();
    check::<mode::Down>();
    check::<mode::HalfEven>();
    check::<mode::HalfAway>();

    // a number with unlimited precision rounds to a result with unlimited precision
    let unlimited = DBig::from_str("1.234e-10")
        .unwrap()
        .with_precision(0)
        .value();
    let integer = dbig!(12).with_precision(0).value();
    assert_eq!(unlimited.round().precision(), 0);
    assert_eq!(unlimited.trunc().precision(), 0);
    assert_eq!(integer.fract().precision(), 0);
    assert_eq!(unlimited.quantize(0).value().precision(), 0);
}

/// A zero built from a number counts as the single digit `0`, a written zero has the digits
/// written, and only the constant `ZERO` and `from_repr_const` have unlimited precision.
#[test]
fn test_zero_constructors() {
    let zeros = [
        FBin::from_parts_const(Sign::Positive, 0, -3, None),
        FBin::from_parts_const(Sign::Positive, 0, -3, Some(0)),
        FBin::from_parts(IBig::ZERO, -3),
        FBin::from(0u8),
        FBin::try_from(0.0f64).unwrap(),
        FBin::try_from(-0.0f32).unwrap(),
    ];
    for zero in zeros {
        assert!(zero.repr().significand().is_zero());
        assert_eq!(zero.precision(), 1);
        // so a transcendental function has a precision to work with
        assert_eq!(zero.sin().precision(), 1);
    }
    assert!(FBin::try_from(-0.0f32).unwrap().repr().is_neg_zero());

    for precision in [20usize, 50, 100, 500] {
        let zero = FBin::from_parts_const(Sign::Positive, 0, -3, Some(precision));
        assert_eq!(zero.precision(), precision);
    }

    assert_eq!(FBin::ZERO.precision(), 0);
    assert_eq!(FBin::from_repr_const(Repr::neg_zero(), 0).precision(), 0);
    assert_eq!(FBin::from_str("0").unwrap().precision(), 1);
    assert_eq!(FBin::from_str("0.00").unwrap().precision(), 3);
    assert_eq!(dbig!(0.000).precision(), 4);
}

/// The reported cases, in decimal.
#[test]
fn test_decimal_cases() -> Result<(), ParseError> {
    let tiny = DBig::from_str("1.234e-10")?; // precision 4
    assert_eq!(tiny.round().precision(), 1);
    assert_eq!(tiny.trunc().precision(), 1);
    assert_eq!(tiny.ceil().precision(), 1);
    assert_eq!(DBig::from_str("-0.234")?.round().precision(), 1);
    assert_eq!(DBig::from_str("1200")?.fract().precision(), 1);
    assert_eq!(DBig::from_str("0.234")?.quantize(0).value().precision(), 1);

    // a chain of exact results keeps the precision to its end
    let x = DBig::from_str("1.000")?; // precision 4
    assert_eq!(x.ln().precision(), 4);
    assert_eq!(x.ln().sin().precision(), 4);
    assert_eq!(x.exp().exp().precision(), 4);
    assert_eq!(x.powi(0.into()).exp().precision(), 4);
    assert_eq!(x.powf(&DBig::ZERO).sqrt().precision(), 4);
    assert_eq!(DBig::from_str("0.000")?.exp_m1().exp_m1().precision(), 4);
    Ok(())
}

/// The cached wrapper goes through the same functions, so it follows the same rule.
#[test]
fn test_cached_results_keep_precision() {
    type C = CachedFBig<mode::HalfAway, 10>;
    let x = C::with_cache(Repr::one(), Context::new(4));
    assert_eq!((x.ln().precision(), x.ln().sin().precision()), (4, 4));
    assert_eq!(x.powi(0.into()).precision(), 4);
    assert_eq!(x.clone() - x.clone(), x.ln());
    let integer = C::with_cache(dbig!(12).into_repr(), Context::new(2));
    assert_eq!(integer.fract().precision(), 1);
    assert_eq!(C::with_cache(Repr::one(), Context::new(0)).ln().precision(), 0);
}
