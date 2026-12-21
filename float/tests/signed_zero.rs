//! Tests for IEEE-754 signed zero (`-0`) propagation across operations.

use core::str::FromStr;

use dashu_base::{Abs, ParseError, Sign};
use dashu_float::{round::mode, Context, DBig, FBig, Repr};

mod helpers;

/// The default binary FBig (Zero rounding mode).
type F = FBig;

#[test]
fn test_sign_shortcuts_across_precisions() {
    fn check<R: dashu_float::round::ErrorBounds>() {
        for precision in [20, 50, 100, 500] {
            let context = Context::<R>::new(precision);
            let exact = |n: i32| FBig::<R>::from_repr(Repr::new(n.into(), 0), context);
            let negative = exact(-2);
            for (exponent, expected) in [(2, 4), (3, -8)] {
                assert_eq!(negative.powi(exponent.into()), exact(expected));
                assert_eq!(negative.powf(&exact(exponent)), exact(expected));
            }
            assert_eq!(exact(-8).nth_root(3), exact(-2));
            assert_eq!(exact(-1).nth_root(5), exact(-1));
            assert_eq!(
                negative.powi((-3).into()),
                FBig::<R>::from_repr(Repr::new(ibig!(-1), -3), context)
            );
            for sign in [Sign::Positive, Sign::Negative] {
                let zero = FBig::<R>::from_repr(Repr::zero_with_sign(sign), context);
                for result in [zero.powi(3.into()), zero.nth_root(3)] {
                    assert!(result.repr().significand().is_zero());
                    assert_eq!(result.sign(), sign, "p={precision}, result={result:?}");
                    assert_eq!(result.precision(), precision);
                }
            }
        }
    }
    check::<mode::Zero>();
    check::<mode::Away>();
    check::<mode::Up>();
    check::<mode::Down>();
    check::<mode::HalfEven>();
    check::<mode::HalfAway>();
}

fn r2(significand: i32, exponent: isize) -> Repr<2> {
    Repr::new(significand.into(), exponent)
}

/// Helper: assert the value is a negative zero.
fn assert_neg_zero(v: &FBig) {
    assert!(v.repr().is_neg_zero(), "expected -0, got {:?}", v.repr());
}
/// Helper: assert the value is a positive zero.
fn assert_pos_zero(v: &FBig) {
    assert!(v.repr().is_pos_zero(), "expected +0, got {:?}", v.repr());
}

#[test]
fn test_f64_round_trip() {
    // -0.0 round-trips through FBig
    let negz: F = FBig::try_from(-0.0f64).unwrap();
    assert_neg_zero(&negz);
    let posz: F = FBig::try_from(0.0f64).unwrap();
    assert_pos_zero(&posz);

    // back to f64 preserves the sign
    assert!(negz.to_f64().value().is_sign_negative());
    assert!(!posz.to_f64().value().is_sign_negative());
}

#[test]
fn test_equality_and_order() {
    let negz: F = FBig::try_from(-0.0f64).unwrap();
    let posz: F = FBig::try_from(0.0f64).unwrap();
    assert_eq!(negz, posz); // -0 == +0
    assert!(negz >= posz); // total order: -0 is not less than +0
    assert!(negz <= posz);
    // Repr equality too
    assert_eq!(Repr::<2>::neg_zero(), Repr::<2>::zero());
}

#[test]
fn test_neg_and_abs() {
    let negz: F = FBig::try_from(-0.0f64).unwrap();
    let posz: F = FBig::try_from(0.0f64).unwrap();
    assert_pos_zero(&-negz.clone()); // -(-0) = +0
    assert_neg_zero(&-posz.clone()); // -(+0) = -0
    assert_pos_zero(&negz.abs()); // abs(-0) = +0
    assert_pos_zero(&posz.abs());
}

#[test]
fn test_signum() {
    let negz: F = FBig::try_from(-0.0f64).unwrap();
    let posz: F = FBig::try_from(0.0f64).unwrap();
    // signum(±0) = +0
    assert_pos_zero(&negz.signum());
    assert_pos_zero(&posz.signum());
    assert_eq!(negz.sign(), Sign::Negative);
    assert_eq!(posz.sign(), Sign::Positive);
}

#[test]
fn test_mul_signed_zero() {
    let f = |x: f64| -> F { FBig::try_from(x).unwrap() };
    // -0 * 5 = -0 ; -0 * -5 = +0 ; +0 * 5 = +0 ; +0 * -5 = -0
    let r = f(-0.0) * f(5.0);
    assert_neg_zero(&r);
    let r = f(-0.0) * f(-5.0);
    assert_pos_zero(&r);
    let r = f(0.0) * f(5.0);
    assert_pos_zero(&r);
    let r = f(0.0) * f(-5.0);
    assert_neg_zero(&r);
}

#[test]
fn test_div_signed_zero() {
    let ctx = Context::<mode::HalfEven>::new(53);
    let negz = ctx
        .div::<2>(&Repr::<2>::neg_zero(), &r2(5, 0))
        .unwrap()
        .value();
    assert!(negz.repr().is_neg_zero()); // -0 / 5 = -0
    let posz = ctx.div::<2>(&Repr::<2>::zero(), &r2(5, 0)).unwrap().value();
    assert!(posz.repr().is_pos_zero()); // +0 / 5 = +0
}

#[test]
fn test_sqrt_signed_zero() {
    let ctx = Context::<mode::HalfEven>::new(53);
    let negz = ctx.sqrt::<2>(&Repr::<2>::neg_zero()).unwrap().value();
    assert!(negz.repr().is_neg_zero()); // sqrt(-0) = -0
    let posz = ctx.sqrt::<2>(&Repr::<2>::zero()).unwrap().value();
    assert!(posz.repr().is_pos_zero()); // sqrt(+0) = +0
}

#[test]
fn test_trig_signed_zero() {
    let ctx = Context::<mode::HalfEven>::new(53);
    let sin_neg0 = ctx.sin::<2>(&Repr::<2>::neg_zero(), None).unwrap().value();
    assert!(sin_neg0.repr().is_neg_zero()); // sin(-0) = -0
    let sin_pos0 = ctx.sin::<2>(&Repr::<2>::zero(), None).unwrap().value();
    assert!(sin_pos0.repr().is_pos_zero()); // sin(+0) = +0
    let tan_neg0 = ctx.tan::<2>(&Repr::<2>::neg_zero(), None).unwrap().value();
    assert!(tan_neg0.repr().is_neg_zero()); // tan(-0) = -0
    let cos_neg0 = ctx.cos::<2>(&Repr::<2>::neg_zero(), None).unwrap().value();
    assert_eq!(cos_neg0, FBig::<mode::HalfEven>::ONE); // cos(±0) = 1
}

#[test]
fn test_rounding_ops_signed_zero() -> Result<(), ParseError> {
    // trunc / round sign of zero
    let half_neg = DBig::from_str("-0.5")?;
    assert!(half_neg.trunc().repr().is_neg_zero(), "trunc(-0.5) = -0");
    let third_neg = DBig::from_str("-0.3")?;
    assert!(third_neg.round().repr().is_neg_zero(), "round(-0.3) = -0");

    // -0 passes through ceil/floor/trunc unchanged
    let neg_zero_d = -DBig::ZERO;
    assert!(neg_zero_d.repr().is_neg_zero());
    assert!(neg_zero_d.ceil().repr().is_neg_zero(), "ceil(-0) = -0");
    assert!(neg_zero_d.floor().repr().is_neg_zero(), "floor(-0) = -0");
    assert!(neg_zero_d.trunc().repr().is_neg_zero(), "trunc(-0) = -0");

    // fract of a negative integer is -0
    let neg_five = DBig::from_str("-5")?;
    assert!(neg_five.fract().repr().is_neg_zero(), "fract(-5) = -0");
    Ok(())
}

#[test]
fn test_cancellation_under_down() -> Result<(), ParseError> {
    // x + (-x) yields -0 only under roundTowardNegative (Down); +0 otherwise.
    let three = DBig::from_str("3")?;
    let neg_three = DBig::from_str("-3")?;

    let down = Context::<mode::Down>::new(10);
    let sum_down = down
        .add::<10>(three.repr(), neg_three.repr())
        .unwrap()
        .value();
    assert!(sum_down.repr().is_neg_zero(), "(-3)+3 under Down = -0");

    let up = Context::<mode::Up>::new(10);
    let sum_up = up
        .add::<10>(three.repr(), neg_three.repr())
        .unwrap()
        .value();
    assert!(sum_up.repr().is_pos_zero(), "(-3)+3 under Up = +0");

    // subtraction a - a likewise
    let sub_down = down.sub::<10>(three.repr(), three.repr()).unwrap().value();
    assert!(sub_down.repr().is_neg_zero(), "3-3 under Down = -0");

    // The FBig operator path (Add/Sub traits) must agree: a - a under Down = -0.
    let a = FBig::<mode::Down, 10>::from_str("3")?;
    let a2 = FBig::<mode::Down, 10>::from_str("3")?;
    let diff = a - a2;
    assert!(diff.repr().is_neg_zero(), "FBig 3-3 under Down = -0");
    Ok(())
}

#[test]
fn test_powi_signed_zero() {
    let ctx = Context::<mode::HalfEven>::new(53);
    let negz = ctx
        .powi::<2>(&Repr::<2>::neg_zero(), 3.into())
        .unwrap()
        .value();
    assert!(negz.repr().is_neg_zero()); // (-0)^3 = -0
    let posz = ctx
        .powi::<2>(&Repr::<2>::neg_zero(), 2.into())
        .unwrap()
        .value();
    assert!(posz.repr().is_pos_zero()); // (-0)^2 = +0
}

#[test]
fn test_num_traits_sign() {
    use dashu_base::Signed;
    let negz: F = FBig::try_from(-0.0f64).unwrap();
    let posz: F = FBig::try_from(0.0f64).unwrap();
    // is_positive/is_negative follow the sign bit (matching Rust's f64::is_sign_*):
    // -0 is negative-signed, +0 is positive-signed.
    assert!(!negz.is_positive());
    assert!(negz.is_negative());
    assert!(posz.is_positive());
    assert!(!posz.is_negative());
}

#[test]
fn test_ln_1p_signed_zero() {
    let ctx = Context::<mode::HalfEven>::new(53);
    let r = ctx
        .ln_1p::<2>(&Repr::<2>::neg_zero(), None)
        .unwrap()
        .value();
    assert!(r.repr().is_neg_zero()); // ln_1p(-0) = -0
}

#[test]
fn test_exp_m1_signed_zero() {
    let ctx = Context::<mode::HalfEven>::new(53);
    // IEEE 754 §9.2.1: exp_m1(-0) = -0, exp_m1(+0) = +0.
    let neg = ctx
        .exp_m1::<2>(&Repr::<2>::neg_zero(), None)
        .unwrap()
        .value();
    assert!(neg.repr().is_neg_zero());
    let pos = ctx.exp_m1::<2>(&Repr::<2>::zero(), None).unwrap().value();
    assert!(pos.repr().is_pos_zero() && !pos.repr().is_neg_zero());
}

#[test]
fn test_powf_neg_zero_exponent() {
    // pow(x, ±0) = 1 for any base, including a negative one (IEEE 754 §9.2.1). The float-exponent
    // path must treat `-0` like `+0`; otherwise a negative base falls through to OutOfDomain.
    let ctx = Context::<mode::HalfEven>::new(53);
    let one = FBig::<mode::HalfEven>::ONE.with_precision(53).unwrap();
    for base in [r2(5, 0), r2(-5, 0), Repr::<2>::neg_zero()] {
        let r_neg = ctx
            .powf::<2>(&base, &Repr::<2>::neg_zero(), None)
            .unwrap()
            .value();
        let r_pos = ctx
            .powf::<2>(&base, &Repr::<2>::zero(), None)
            .unwrap()
            .value();
        assert_eq!(r_neg, one, "powf({:?}, -0) should be 1", base);
        assert_eq!(r_pos, one, "powf({:?}, +0) should be 1", base);
    }
}

#[test]
fn test_quantize_preserves_neg_zero() {
    // quantize is sign-preserving: quantize(-0, q) stays -0 for any quantum.
    let negz = FBig::<mode::HalfEven, 2>::from_repr(Repr::<2>::neg_zero(), Context::new(53));
    for q in [0isize, 3, -1] {
        let r = negz.clone().quantize(q).value();
        assert!(r.repr().is_neg_zero(), "quantize(-0, {}) should keep -0, got {:?}", q, r.repr());
    }
}

#[test]
fn test_error_bounds_unlimited_precision_is_exact() {
    // ErrorBounds contract: unlimited precision (precision 0) ⇒ (ZERO, ZERO, true, true) for
    // every value, including `-0` and nonzero values. Verifies the Away/Zero asymmetry fix.
    use dashu_float::round::ErrorBounds;
    let mk = |repr: Repr<2>| FBig::<mode::Away, 2>::from_repr(repr, Context::new(0));
    for v in [
        mk(Repr::neg_zero()),
        mk(Repr::zero()),
        mk(r2(7, 0)),
        mk(r2(-7, 0)),
    ] {
        let (l, r, il, ir) = mode::Away::error_bounds(&v);
        assert_eq!(l, FBig::<mode::Away, 2>::ZERO, "lower bound nonzero for {:?}", v.repr());
        assert_eq!(r, FBig::<mode::Away, 2>::ZERO, "upper bound nonzero for {:?}", v.repr());
        assert!(il && ir, "bounds not inclusive for {:?}", v.repr());
    }
}

#[test]
fn test_error_bounds_signed_zero_is_one_sided() {
    // Interpretation (A): `+0` is the canonical zero (symmetric interval), while `-0` carries a
    // sign and gets the one-sided (Negative) interval. All three sign-aware modes now agree:
    // Zero, HalfAway and HalfEven return (false, false) for `+0` and (false, true) for `-0`.
    use dashu_float::round::ErrorBounds;
    let mk_z = |repr: Repr<2>| FBig::<mode::Zero, 2>::from_repr(repr, Context::new(8));
    let half = |repr: Repr<2>| FBig::<mode::HalfEven, 2>::from_repr(repr, Context::new(8));

    let (_, _, il, ir) = mode::Zero::error_bounds(&mk_z(Repr::zero()));
    assert_eq!((il, ir), (false, false), "Zero +0 symmetric");
    let (_, _, il, ir) = mode::Zero::error_bounds(&mk_z(Repr::neg_zero()));
    assert_eq!((il, ir), (false, true), "Zero -0 one-sided");

    let mk_a = |repr: Repr<2>| FBig::<mode::HalfAway, 2>::from_repr(repr, Context::new(8));
    let (_, _, il, ir) = mode::HalfAway::error_bounds(&mk_a(Repr::zero()));
    assert_eq!((il, ir), (false, false), "HalfAway +0 symmetric");
    let (_, _, il, ir) = mode::HalfAway::error_bounds(&mk_a(Repr::neg_zero()));
    assert_eq!((il, ir), (false, true), "HalfAway -0 one-sided");

    let (_, _, il, ir) = mode::HalfEven::error_bounds(&half(Repr::zero()));
    assert_eq!((il, ir), (false, false), "HalfEven +0 symmetric");
    let (_, _, il, ir) = mode::HalfEven::error_bounds(&half(Repr::neg_zero()));
    assert_eq!((il, ir), (false, true), "HalfEven -0 one-sided (aligned with HalfAway)");
}

#[cfg(feature = "num-order")]
#[test]
fn test_numord_neg_zero_equals_primitive_zero() {
    // `-0` is numerically equal to primitive `0.0`, so NumOrd must report Equal — not Less.
    use num_order::NumOrd;
    let negz = FBig::<mode::HalfEven, 2>::from_repr(Repr::<2>::neg_zero(), Context::new(53));
    assert_eq!(negz.num_partial_cmp(&0.0f64), Some(core::cmp::Ordering::Equal));
    assert_eq!(negz.num_partial_cmp(&-0.0f64), Some(core::cmp::Ordering::Equal));
    // sanity: a negative nonzero value still orders below zero
    let neg = FBig::<mode::HalfEven, 2>::from_repr(r2(-5, 0), Context::new(53));
    assert_eq!(neg.num_partial_cmp(&0.0f64), Some(core::cmp::Ordering::Less));
}

#[test]
fn test_asin_acos_unit_under_down() {
    // Under roundTowardNegative (Down), `1 - 1` cancels to `-0`, so `d = sqrt(1 - x²) = -0` at
    // |x| = 1. The `d`-is-zero branch must catch `-0` too, or the general path divides by `-0`
    // → `-∞` and panics (regression: asin/acos(±1) used to panic under Down). The exact value
    // (±π/2, 0/π) is mode-independent; only its last digit may round differently, so we check the
    // sign and that it is within 1 ULP of the round-to-nearest result rather than bit-equality.
    let down = Context::<mode::Down>::new(53);

    let asin1 = down.asin::<2>(&Repr::<2>::one(), None).unwrap().value();
    let asinm1 = down.asin::<2>(&Repr::<2>::neg_one(), None).unwrap().value();
    assert_eq!(asin1.sign(), Sign::Positive);
    assert_eq!(asinm1.sign(), Sign::Negative);
    assert!((asin1.to_f64().value() - core::f64::consts::FRAC_PI_2).abs() < 1e-15);
    assert!((asinm1.to_f64().value() + core::f64::consts::FRAC_PI_2).abs() < 1e-15);

    let acos1 = down.acos::<2>(&Repr::<2>::one(), None).unwrap().value();
    let acosm1 = down.acos::<2>(&Repr::<2>::neg_one(), None).unwrap().value();
    assert!(
        acos1.repr().is_pos_zero() || acos1.repr().is_neg_zero(),
        "acos(+1) = 0, got {:?}",
        acos1.repr()
    );
    assert!((acosm1.to_f64().value() - core::f64::consts::PI).abs() < 1e-14, "acos(-1) ≈ π");
}

#[test]
fn signed_zero_formatting() {
    // A signed zero renders with its sign, as `f64`'s does (`format!("{}", -0.0f64)` is "-0"), so
    // the value survives its own `Display`/`FromStr` round-trip. The sign lives in the exponent
    // sentinel, not the significand (see `Repr::sign`), so the formatter reads `self.sign()` and
    // must not leak the sentinel exponent into the rendered digits/exponent.
    let nz = -DBig::ZERO;
    assert!(nz.repr().is_neg_zero());

    // the sign is rendered, for both `Display` and the scientific forms
    assert_eq!(format!("{}", nz), "-0");
    assert_eq!(format!("{:e}", nz), "-0e0");
    assert_eq!(format!("{}", DBig::ZERO), "0");
    assert_eq!(format!("{:e}", DBig::ZERO), "0e0");

    // `+` flag: `+0` gains an explicit sign, `-0` is unchanged
    assert_eq!(format!("{:+}", nz), "-0");
    assert_eq!(format!("{:+e}", nz), "-0e0");
    assert_eq!(format!("{:+}", DBig::ZERO), "+0");
    assert_eq!(format!("{:+e}", DBig::ZERO), "+0e0");

    // base-2 uses the '@' exponent marker; same sign rule
    let nz2: FBig = FBig::from_repr(Repr::<2>::neg_zero(), Context::new(0));
    assert_eq!(format!("{}", nz2), "-0");
    assert_eq!(format!("{:e}", nz2), "-0@0");
    assert_eq!(format!("{:+e}", nz2), "-0@0");

    // a negative value that rounds to zero keeps its sign too
    let tiny = dbig!(-0.001);
    assert_eq!(format!("{:.0}", tiny), "-0");
    assert_eq!(format!("{:+.0}", tiny), "-0");

    // and the round-trip closes in both directions
    for s in ["-0", "-0e0", "-0.0", "-0.000"] {
        let v = DBig::from_str(s).unwrap();
        assert!(v.repr().is_neg_zero(), "parse({s}) keeps the sign");
        assert_eq!(format!("{v:e}"), "-0e0");
    }
    assert!(DBig::from_str("+0").unwrap().repr().is_pos_zero());
}

// ---- Repr encoding tests moved from float/src/repr.rs ----

#[test]
fn infinity_encoding() {
    use dashu_base::Sign;
    assert_eq!(Repr::<2>::infinity().exponent(), isize::MAX);
    assert_eq!(Repr::<10>::neg_infinity().exponent(), isize::MIN);
    assert!(Repr::<2>::infinity().is_infinite());
    assert!(Repr::<10>::neg_infinity().is_infinite());
    assert!(!Repr::<2>::infinity().is_finite());
    assert_eq!(Repr::<2>::infinity().sign(), Sign::Positive);
    assert_eq!(Repr::<10>::neg_infinity().sign(), Sign::Negative);
}

#[test]
fn neg_zero_encoding() {
    use dashu_base::Sign;
    assert_eq!(Repr::<2>::neg_zero().exponent(), -1);
    assert!(Repr::<2>::neg_zero().is_neg_zero());
    assert!(!Repr::<2>::neg_zero().is_pos_zero());
    assert!(!Repr::<2>::neg_zero().is_infinite());
    assert_eq!(Repr::<2>::neg_zero().sign(), Sign::Negative);
    assert_eq!(Repr::<2>::zero().sign(), Sign::Positive);
}


/// `x - x` and `x + (-x)` are `+0` (or `-0` under roundTowardNegative) whatever the operands'
/// shared exponent is. The exponent used to leak into the zero result, so an operand at
/// exponent `-1` (0.5, 0.3, 1.5…) cancelled to the `-0` encoding, and one at a sentinel
/// exponent (`isize::MAX`) to an infinity that the rounding step then rejected with a panic.
#[test]
fn test_exact_cancellation_ignores_operand_exponent() {
    fn check<R: dashu_float::round::Round, const B: dashu_float::Word>() {
        let expect_neg = R::IS_ROUND_TOWARD_NEGATIVE;
        for precision in [0, 1, 20, 50, 100, 500] {
            let context = Context::<R>::new(precision);
            for exponent in [-3, -2, -1, 0, 1, isize::MAX, isize::MIN] {
                for significand in [1, -1, 3, -3] {
                    let repr = Repr::<B>::new(significand.into(), exponent);
                    if precision > 0 && repr.is_finite() && repr.digits() > precision {
                        continue; // the operand must fit the context precision
                    }
                    let x = FBig::<R, B>::from_repr(repr.clone(), context);
                    let neg_x = -x.clone();
                    let results = [
                        &x - &x,
                        x.clone() - &x,
                        &x - x.clone(),
                        x.clone() - x.clone(),
                        &x + &neg_x,
                        x.clone() + &neg_x,
                        &x + neg_x.clone(),
                        x.clone() + neg_x.clone(),
                        context.sub(&repr, &repr).unwrap().value(),
                        context.add(&repr, neg_x.repr()).unwrap().value(),
                    ];
                    for result in results {
                        assert!(result.repr().significand().is_zero());
                        assert_eq!(
                            result.repr().is_neg_zero(),
                            expect_neg,
                            "{significand} * {B}^{exponent} at precision {precision}: {:?}",
                            result.repr()
                        );
                        assert_eq!(result.repr().is_pos_zero(), !expect_neg);
                    }
                }
            }
        }
    }
    check::<mode::Zero, 2>();
    check::<mode::Away, 2>();
    check::<mode::Up, 10>();
    check::<mode::Down, 2>();
    check::<mode::Down, 10>();
    check::<mode::HalfEven, 2>();
    check::<mode::HalfAway, 10>();

    // the originally reported decimal inputs, and the sign leaking into a quotient
    for s in ["3", "0.25", "0.3", "1.5", "-0.7", "0.5", "0.1"] {
        let x = DBig::from_str(s).unwrap();
        assert!((&x - &x).repr().is_pos_zero(), "{s} - {s}");
        assert!((&x + &(-x.clone())).repr().is_pos_zero(), "{s} + (-{s})");
        assert_eq!(DBig::ONE / (&x - &x), DBig::INFINITY);
    }
}

/// The exact `Repr` operators have no rounding mode, so their zero results follow the
/// round-to-nearest rule of IEEE 754 §6.3: only a sum of two `-0` is `-0`, independent of the
/// operand order and of the exponent at which nonzero operands cancel.
#[test]
fn test_repr_add_sub_zero_signs() {
    fn check<const B: dashu_float::Word>() {
        let (pz, nz) = (Repr::<B>::zero(), Repr::<B>::neg_zero());
        assert!((&pz + &pz).is_pos_zero());
        assert!((&pz + &nz).is_pos_zero());
        assert!((&nz + &pz).is_pos_zero());
        assert!((&nz + &nz).is_neg_zero());
        assert!((&pz - &pz).is_pos_zero());
        assert!((&pz - &nz).is_pos_zero());
        assert!((&nz - &pz).is_neg_zero());
        assert!((&nz - &nz).is_pos_zero());

        let context = Context::<mode::HalfEven>::new(0);
        for (a, b) in [(&pz, &pz), (&pz, &nz), (&nz, &pz), (&nz, &nz)] {
            let sum = context.add(a, b).unwrap().value();
            let diff = context.sub(a, b).unwrap().value();
            assert_eq!((a + b).is_neg_zero(), sum.repr().is_neg_zero());
            assert_eq!((a - b).is_neg_zero(), diff.repr().is_neg_zero());
        }

        for exponent in [-2, -1, 0, 5, isize::MAX, isize::MIN] {
            let x = Repr::<B>::new(3.into(), exponent);
            let neg_x = Repr::<B>::new((-3).into(), exponent);
            assert!((&x + &neg_x).is_pos_zero(), "exponent {exponent}");
            assert!((&neg_x + &x).is_pos_zero(), "exponent {exponent}");
            assert!((&x - &x).is_pos_zero(), "exponent {exponent}");
            assert!((&neg_x - &neg_x).is_pos_zero(), "exponent {exponent}");
        }
    }
    check::<2>();
    check::<10>();
}
