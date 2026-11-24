use dashu_base::Approximation::*;
use dashu_base::Sign;
use dashu_float::round::mode;
use dashu_float::round::Rounding::*;
use dashu_float::{Context, DBig, FBig, FpError, FpResult, Repr};
use dashu_int::{IBig, Word};

mod helpers;

#[test]
#[rustfmt::skip::macros(fbig)]
fn test_powi_binary() {
    // simple cases
    assert_eq!(fbig!(0x0).powi(ibig!(0)), fbig!(0x1));
    assert_eq!(fbig!(0x0).powi(ibig!(10)), fbig!(0x0));

    let exact_cases = [
        (fbig!(0x1), ibig!(0), fbig!(0x1)),
        (fbig!(0x1), ibig!(1), fbig!(0x1)),
        (fbig!(-0x2), ibig!(1), fbig!(-0x2)),
        (fbig!(-0x2), ibig!(-1), fbig!(-0x1p-1)),
        (fbig!(-0x2), ibig!(2), fbig!(0x1p2)),
        (fbig!(-0x2), ibig!(-2), fbig!(0x1p-2)),
        (fbig!(-0x03p-2), ibig!(3), fbig!(-0x1bp-6)),
        (fbig!(-0x005p2), ibig!(5), fbig!(-0xc35p10)),
    ];
    for (base, exp, pow) in &exact_cases {
        assert_eq!(base.powi(exp.clone()), *pow);
        if let Ok(Exact(v)) = base.context().powi(base.repr(), exp.clone()) {
            assert_eq!(v, *pow);
        } else {
            panic!("the result should be exact!")
        }
    }

    let inexact_cases = [
        (fbig!(-0x123), ibig!(2), fbig!(0xa56p5)),
        (fbig!(0x123), ibig!(-2), fbig!(0xc61p-28)),
        (fbig!(0x10001p-16), ibig!(100), fbig!(0x80320p-19)),
        (fbig!(0x10001p-16), ibig!(-100), fbig!(0xff9c1p-20)),
        (fbig!(0x10001p-16), ibig!(100000), fbig!(0x932c1p-17)),
        (fbig!(0x10001p-16), ibig!(-100000), fbig!(0xdea69p-22)),
        (fbig!(0x10000001p-28), ibig!(100000), fbig!(0x800c3595p-31)),
        (fbig!(0x10000001p-28), ibig!(-100000), fbig!(0xffe79729p-32)),
        (fbig!(0x10000001p-28), ibig!(1000000000), fbig!(0xa5eedf2ep-26)),
        (fbig!(0x10000001p-28), ibig!(-1000000000), fbig!(0xc57a28c2p-37)),
    ];

    for (base, exp, pow) in &inexact_cases {
        assert_eq!(base.powi(exp.clone()), *pow);
        if let Ok(Inexact(v, e)) = base.context().powi(base.repr(), exp.clone()) {
            assert_eq!(v, *pow);
            assert_eq!(e, NoOp);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
fn test_powi_decimal() {
    // simple cases
    assert_eq!(dbig!(0).powi(ibig!(0)), dbig!(1));
    assert_eq!(dbig!(0).powi(ibig!(10)), dbig!(0));

    let exact_cases = [
        (dbig!(1), ibig!(0), dbig!(1)),
        (dbig!(1), ibig!(1), dbig!(1)),
        (dbig!(-10), ibig!(1), dbig!(-10)),
        (dbig!(-10), ibig!(-1), dbig!(-1e-1)),
        (dbig!(-10), ibig!(2), dbig!(1e2)),
        (dbig!(-10), ibig!(-2), dbig!(1e-2)),
        (dbig!(-03e-2), ibig!(3), dbig!(-27e-6)),
        (dbig!(-0005e2), ibig!(5), dbig!(-3125e10)),
    ];
    for (base, exp, pow) in &exact_cases {
        assert_eq!(base.powi(exp.clone()), *pow);
        if let Ok(Exact(v)) = base.context().powi(base.repr(), exp.clone()) {
            assert_eq!(v, *pow);
        } else {
            panic!("the result should be exact!")
        }
    }

    let inexact_cases = [
        (dbig!(-123), ibig!(2), dbig!(151e2), NoOp),
        (dbig!(123), ibig!(-2), dbig!(661e-7), AddOne),
        (dbig!(10001e-4), ibig!(100), dbig!(10100e-4), NoOp),
        (dbig!(10001e-4), ibig!(-100), dbig!(99005e-5), NoOp),
        (dbig!(10001e-4), ibig!(10000), dbig!(27181e-4), NoOp),
        (dbig!(10001e-4), ibig!(-10000), dbig!(36790e-5), AddOne),
        (dbig!(10000001e-7), ibig!(10000), dbig!(10010005e-7), NoOp),
        (dbig!(10000001e-7), ibig!(-10000), dbig!(99900050e-8), AddOne),
        (dbig!(10000001e-7), ibig!(10000000), dbig!(27182817e-7), AddOne),
        (dbig!(10000001e-7), ibig!(-10000000), dbig!(36787946e-8), AddOne),
    ];

    for (base, exp, pow, rnd) in &inexact_cases {
        assert_eq!(base.powi(exp.clone()), *pow);
        if let Ok(Inexact(v, e)) = base.context().powi(base.repr(), exp.clone()) {
            assert_eq!(v, *pow);
            assert_eq!(e, *rnd);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
#[rustfmt::skip::macros(fbig)]
fn test_powi_unlimited_precision() {
    assert_eq!(fbig!(0x1p-3).with_precision(0).unwrap().powi(ibig!(100)), fbig!(0x1p-300));
    assert_eq!(
        fbig!(0x11p-3).with_precision(0).unwrap().powi(ibig!(100)),
        fbig!(0x1ad6e751d93a86b6ee122b6be4254d4ee2283adf63955e927dd2ccf8c9ed1fceec29ee2d0e93474283c3edae5b313516ad69c41p-300)
    );
}

#[test]
#[should_panic]
#[rustfmt::skip::macros(fbig)]
fn test_powi_unlimited_precision_neg_exp() {
    let _ = fbig!(0x3p-3).with_precision(0).unwrap().powi(ibig!(-100));
}

#[test]
#[rustfmt::skip::macros(fbig)]
fn test_exp_binary() {
    assert_eq!(fbig!(0).exp(), fbig!(1));

    let inexact_cases = [
        (fbig!(0x1), fbig!(0xap-2)),
        (fbig!(0x0001), fbig!(0xadf8p-14)),
        (fbig!(0x0000000000000001), fbig!(0xadf85458a2bb4a9ap-62)),
        (
            fbig!(1).with_precision(200).unwrap(),
            fbig!(0xadf85458a2bb4a9aafdc5620273d3cf1d8b9c583ce2d3695a9p-198),
        ),
        (fbig!(-0x1), fbig!(0xbp-5)),
        (fbig!(-0x0001), fbig!(0xbc5ap-17)),
        (fbig!(-0x0000000000000001), fbig!(0xbc5ab1b16779be35p-65)),
        (
            fbig!(-1).with_precision(200).unwrap(),
            fbig!(0xbc5ab1b16779be3575bd8f0520a9f21bb5300b556ad8ee6660p-201),
        ),
        (fbig!(0x12p-4), fbig!(0xc5p-6)),
        (fbig!(0x1234p-12), fbig!(0xc7a7p-14)),
        (fbig!(0x123456789p-32), fbig!(0xc7ab41d2cp-34)),
        (
            fbig!(0x123456789012345678901234567890123456789p-152),
            fbig!(0xc7ab41d2cef9900a0e4de4219dd6d2aaaee02fap-154),
        ),
        (fbig!(-0x12p-4), fbig!(0xa6p-9)),
        (fbig!(-0x1234p-12), fbig!(0xa420p-17)),
        (fbig!(-0x123456789p-32), fbig!(0xa41c9392bp-37)),
        (
            fbig!(-0x123456789012345678901234567890123456789p-152),
            fbig!(0xa41c9392b0c8363d84145dd27bee3ffc01346adp-157),
        ),
    ];
    for (exp, pow) in &inexact_cases {
        assert_eq!(exp.exp(), *pow);
        if let Ok(Inexact(v, e)) = exp.context().exp(exp.repr(), None) {
            assert_eq!(v, *pow);
            assert_eq!(e, NoOp);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
fn test_exp_decimal() {
    assert_eq!(dbig!(0).exp(), dbig!(1));

    let inexact_cases = [
        (dbig!(1), dbig!(3), AddOne),
        (dbig!(0001), dbig!(2718e-3), NoOp),
        (dbig!(0000000000000001), dbig!(2718281828459045e-15), NoOp),
        (
            dbig!(1).with_precision(60).unwrap(),
            dbig!(271828182845904523536028747135266249775724709369995957496697e-59),
            AddOne,
        ),
        (dbig!(-1), dbig!(4e-1), AddOne),
        (dbig!(-0001), dbig!(3679e-4), AddOne),
        (dbig!(-0000000000000001), dbig!(3678794411714423e-16), NoOp),
        (
            dbig!(-1).with_precision(60).unwrap(),
            dbig!(367879441171442321595523770161460867445811131031767834507837e-60),
            AddOne,
        ),
        (dbig!(12e-1), dbig!(33e-1), NoOp),
        (dbig!(1234e-3), dbig!(3435e-3), AddOne),
        (dbig!(123456789e-8), dbig!(343689308e-8), NoOp),
        (
            dbig!(123456789012345678901234567890123456789e-38),
            dbig!(343689308434600800459142431476227568847e-38),
            NoOp,
        ),
        (dbig!(-12e-1), dbig!(30e-2), NoOp),
        (dbig!(-1234e-3), dbig!(2911e-4), NoOp),
        (dbig!(-123456789e-8), dbig!(290960462e-9), NoOp),
        (
            dbig!(-123456789012345678901234567890123456789e-38),
            dbig!(290960462097204229206318720257638673836e-39),
            AddOne,
        ),
    ];
    for (exp, pow, rnd) in &inexact_cases {
        assert_eq!(exp.exp(), *pow);
        if let Ok(Inexact(v, e)) = exp.context().exp(exp.repr(), None) {
            assert_eq!(v, *pow);
            assert_eq!(e, *rnd);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
#[should_panic]
fn test_exp_unlimited_precision() {
    let _ = dbig!(2).with_precision(0).unwrap().exp();
}

#[test]
fn test_exp_inf() {
    // exp(+inf) = +inf, exp(-inf) = +0
    assert_eq!(DBig::INFINITY.exp(), DBig::INFINITY);
    assert_eq!(DBig::NEG_INFINITY.exp(), DBig::ZERO);
}

#[test]
#[rustfmt::skip::macros(fbig)]
fn test_exp_m1_binary() {
    assert_eq!(fbig!(0).exp_m1(), fbig!(0));

    let inexact_cases = [
        (fbig!(0x1), fbig!(0xdp-3)),
        (fbig!(0x0001), fbig!(0xdbf0p-15)),
        (fbig!(0x0000000000000001), fbig!(0xdbf0a8b145769535p-63)),
        (
            fbig!(1).with_precision(200).unwrap(),
            fbig!(0xdbf0a8b1457695355fb8ac404e7a79e3b1738b079c5a6d2b53p-199),
        ),
        (fbig!(-0x1), fbig!(-0xap-4)),
        (fbig!(-0x0001), fbig!(-0xa1d2p-16)),
        (fbig!(-0x0000000000000001), fbig!(-0xa1d2a7274c4320e5p-64)),
        (
            fbig!(-1).with_precision(200).unwrap(),
            fbig!(-0xa1d2a7274c4320e54521387d6fab06f22567fa554a9388cccfp-200),
        ),
        (fbig!(0x12p-8), fbig!(0x95p-11)),
        (fbig!(0x1234p-16), fbig!(0x96edp-19)),
        (fbig!(0x123456789p-36), fbig!(0x96f04c405p-39)),
        (
            fbig!(0x123456789012345678901234567890123456789p-156),
            fbig!(0x96f04c405335d8e869e647249066a2580d2819ap-159),
        ),
        (fbig!(-0x12p-8), fbig!(-0x8bp-11)),
        (fbig!(-0x1234p-16), fbig!(-0x8c91p-19)),
        (fbig!(-0x123456789p-36), fbig!(-0x8c93f7504p-39)),
        (
            fbig!(-0x123456789012345678901234567890123456789p-156),
            fbig!(-0x8c93f7504e1183b008f2ee19d5e1b53169f2458p-159),
        ),
    ];

    for (exp, pow) in &inexact_cases {
        assert_eq!(exp.exp_m1(), *pow);
        if let Ok(Inexact(v, e)) = exp.context().exp_m1(exp.repr(), None) {
            assert_eq!(v, *pow);
            assert_eq!(e, NoOp);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
fn test_exp_m1_decimal() {
    assert_eq!(dbig!(0).exp_m1(), dbig!(0));

    let inexact_cases = [
        (dbig!(1), dbig!(2), AddOne),
        (dbig!(0001), dbig!(1718e-3), NoOp),
        (dbig!(0000000000000001), dbig!(1718281828459045e-15), NoOp),
        (
            dbig!(1).with_precision(60).unwrap(),
            dbig!(171828182845904523536028747135266249775724709369995957496697e-59),
            AddOne,
        ),
        (dbig!(-1), dbig!(-6e-1), NoOp),
        (dbig!(-0001), dbig!(-6321e-4), NoOp),
        (dbig!(-0000000000000001), dbig!(-6321205588285577e-16), SubOne),
        (
            dbig!(-1).with_precision(60).unwrap(),
            dbig!(-632120558828557678404476229838539132554188868968232165492163e-60),
            NoOp,
        ),
        (dbig!(98e-3), dbig!(10e-2), NoOp),
        (dbig!(9876e-5), dbig!(1038e-4), NoOp),
        (dbig!(987654321e-10), dbig!(103807351e-9), NoOp),
        (
            dbig!(987654321098765432109876543210987654321e-40),
            dbig!(103807351428083631009452051637976395305e-39),
            AddOne,
        ),
        (dbig!(-98e-3), dbig!(-93e-3), NoOp),
        (dbig!(-9876e-5), dbig!(-9404e-5), SubOne),
        (dbig!(-987654321e-10), dbig!(-940448089e-10), SubOne),
        (
            dbig!(-987654321098765432109876543210987654321e-40),
            dbig!(-940448089005565861082145972642612421058e-40),
            NoOp,
        ),
    ];

    for (exp, pow, rnd) in &inexact_cases {
        assert_eq!(exp.exp_m1(), *pow);
        if let Ok(Inexact(v, e)) = exp.context().exp_m1(exp.repr(), None) {
            assert_eq!(v, *pow);
            assert_eq!(e, *rnd);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
#[should_panic]
fn test_exp_m1_unlimited_precision() {
    let _ = dbig!(2).with_precision(0).unwrap().exp_m1();
}

#[test]
fn test_exp_m1_inf() {
    // exp_m1(+inf) = +inf, exp_m1(-inf) = -1
    assert_eq!(DBig::INFINITY.exp_m1(), DBig::INFINITY);
    assert_eq!(DBig::NEG_INFINITY.exp_m1(), -DBig::ONE);
}

#[test]
#[rustfmt::skip::macros(fbig)]
fn test_powf_binary() {
    assert_eq!(fbig!(0).powf(&fbig!(0)), fbig!(1));
    assert_eq!(fbig!(1).powf(&fbig!(0)), fbig!(1));
    assert_eq!(fbig!(0).powf(&fbig!(1)), fbig!(0));
    assert_eq!(fbig!(1).powf(&fbig!(1)), fbig!(1));
    assert_eq!(fbig!(1).powf(&fbig!(-1)), fbig!(1));
    assert_eq!(fbig!(0).powf(&fbig!(0x2)), fbig!(0));
    assert_eq!(fbig!(1).powf(&fbig!(0x2)), fbig!(1));

    // cases for x^x and x^-x
    let xx_inexact_cases = [
        (fbig!(0x12p-8), fbig!(0xd4p-8), fbig!(0x9ap-7)),
        (fbig!(0x12p-4), fbig!(0x92p-7), fbig!(0xe0p-8)),
        (fbig!(0x1234p-16), fbig!(0xd421p-16), fbig!(0x9a78p-15)),
        (fbig!(0x1234p-8), fbig!(0x9311p61), fbig!(0xdecep-92)),
        (fbig!(0x123456789p-36), fbig!(0xd42103860p-36), fbig!(0x9a78d9b71p-35)),
        (fbig!(0x123456789p-24), fbig!(0xa9f5a6d63p2349), fbig!(0xc0cc7d326p-2420)),
        (
            fbig!(0x123456789012345678901234567890123456789p-156),
            fbig!(0xd42103860f3571cd2a460fb6b4ea8d9b7c731f2p-156),
            fbig!(0x9a78d9b718a5e6b0df4da5a7ae7442e43f3d092p-155),
        ),
        (
            fbig!(0x123456789012345678901234567890123456789p-142),
            fbig!(0xdfa5a59d0656d300e096909463f09b52c76104ap11712),
            fbig!(0x92843df7e9a9b00a08c246f466f9783f1f6f463p-12023),
        ),
    ];

    for (x, pow, npow) in &xx_inexact_cases {
        assert_eq!(x.powf(x), *pow);
        assert_eq!(x.powf(&-x), *npow);
        if let Ok(Inexact(v, e)) = x.context().powf(x.repr(), x.repr(), None) {
            assert_eq!(v, *pow);
            assert_eq!(e, NoOp);
        } else {
            panic!("the result should be inexact!")
        }
        if let Ok(Inexact(v, e)) = x.context().powf(x.repr(), (-x).repr(), None) {
            assert_eq!(v, *npow);
            assert_eq!(e, NoOp);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
fn test_powf_decimal() {
    assert_eq!(dbig!(0).powf(&dbig!(0)), dbig!(1));
    assert_eq!(dbig!(1).powf(&dbig!(0)), dbig!(1));
    assert_eq!(dbig!(0).powf(&dbig!(1)), dbig!(0));
    assert_eq!(dbig!(1).powf(&dbig!(1)), dbig!(1));
    assert_eq!(dbig!(1).powf(&dbig!(-1)), dbig!(1));
    assert_eq!(dbig!(0).powf(&dbig!(2)), dbig!(0));
    assert_eq!(dbig!(1).powf(&dbig!(2)), dbig!(1));

    // cases for x^x and x^-x
    let xx_inexact_cases = [
        (dbig!(98e-3), dbig!(80e-2), AddOne, dbig!(13e-1), AddOne),
        (dbig!(9876e-5), dbig!(7956e-4), NoOp, dbig!(1257e-3), AddOne),
        (dbig!(987654321e-10), dbig!(795612734e-9), AddOne, dbig!(125689291e-8), AddOne),
        (
            dbig!(987654321098765432109876543210987654321e-40),
            dbig!(795612733503722716297318660203562998522e-39),
            AddOne,
            dbig!(125689290516530042979504040185410636781e-38),
            NoOp,
        ),
    ];

    for (x, pow, rnd, npow, nrnd) in &xx_inexact_cases {
        assert_eq!(x.powf(x), *pow);
        assert_eq!(x.powf(&-x), *npow);
        if let Ok(Inexact(v, e)) = x.context().powf(x.repr(), x.repr(), None) {
            assert_eq!(v, *pow);
            assert_eq!(e, *rnd);
        } else {
            panic!("the result should be inexact!")
        }
        if let Ok(Inexact(v, e)) = x.context().powf(x.repr(), (-x).repr(), None) {
            assert_eq!(v, *npow);
            assert_eq!(e, *nrnd);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
#[should_panic]
fn test_pow_unlimited_precision() {
    let _ = dbig!(2)
        .with_precision(0)
        .unwrap()
        .powf(&dbig!(2.1).with_precision(0).unwrap());
}

/// The trivially exact powers need no precision: a zero or unit exponent, a zero or unit base.
/// Regression: `powf` asserted a limited precision before its exact shortcuts, so
/// `0^0` on the zeros made by `FBig::try_from(0.0)` (precision 0) panicked with "precision
/// cannot be 0", while the same call on `FBig::from(0u8)` returned 1.
#[test]
fn test_powf_exact_shortcuts_unlimited_precision() {
    type F = FBig<dashu_float::round::mode::HalfEven, 2>;
    let one = F::from(1u8);
    // the unlimited-precision zeros (`try_from(0.0)` counts as one digit since #144)
    let p0 = F::ZERO;
    let n0 = -F::ZERO;
    let p0f = F::try_from(0.0f32).unwrap();
    assert_eq!(p0.precision(), 0);
    assert_eq!(n0.precision(), 0);
    // the reported calls
    assert_eq!(F::from(0u8).powf(&F::from(0u8)), one);
    assert_eq!(F::from(5u8).powf(&p0), one);
    assert_eq!(p0.powf(&p0), one);
    assert_eq!(p0.powf(&n0), one);
    assert_eq!(n0.powf(&p0), one);
    assert_eq!(p0f.powf(&p0f), one);
    assert_eq!(DBig::ZERO.powf(&DBig::ZERO), DBig::ONE);
    // the other exact shortcuts: x^1, 0^y, 1^y
    assert_eq!(F::ONE.powf(&F::ONE), one);
    assert_eq!(F::NEG_ONE.powf(&F::ONE), F::NEG_ONE);
    assert_eq!(p0.powf(&F::ONE), F::ZERO);
    assert_eq!(p0.powf(&F::NEG_ONE), F::INFINITY);
    assert_eq!(F::ONE.powf(&F::NEG_ONE), one);
    assert_eq!(DBig::ONE.powf(&DBig::NEG_ONE), DBig::ONE);
}

#[test]
#[should_panic]
fn test_pow_inf() {
    let _ = DBig::INFINITY.powf(&dbig!(2));
}

#[test]
fn test_pow_with_rounding() {
    use dashu_base::Abs;
    use dashu_float::round::{mode::*, ErrorBounds, Round};

    fn test_powf_with_error<R: Round, OpR: ErrorBounds, const B: Word>(
        base: &FBig<R, B>,
        exp: &FBig<R, B>,
        target: &FBig<R, B>,
        atol: &FBig<R, B>,
    ) {
        let result = base
            .clone()
            .with_rounding::<OpR>()
            .powf(&exp.clone().with_rounding::<OpR>());
        let result_err = (result.with_rounding::<R>() - target).abs();
        assert!(result_err <= *atol, "{}^{}, err: {} (>{})", base, exp, result_err, atol);
    }

    let binary_cases = [
        // base, exp, target result
        (fbig!(0x0010), fbig!(0x0001p4), fbig!(0x0001p64)),
        (fbig!(0x0010), fbig!(-0x0001p4), fbig!(0x0001p - 64)),
        (fbig!(0x1234), fbig!(0x1234p - 16), fbig!(0xe960p - 15)),
        (fbig!(0x1234), fbig!(-0x1234p - 16), fbig!(0x8c69p - 16)),
    ];

    for (base, exp, target) in binary_cases {
        test_powf_with_error::<_, Zero, 2>(&base, &exp, &target, &target.ulp());
        test_powf_with_error::<_, Up, 2>(&base, &exp, &target, &target.ulp());
        test_powf_with_error::<_, Down, 2>(&base, &exp, &target, &target.ulp());
        test_powf_with_error::<_, HalfAway, 2>(&base, &exp, &target, &target.ulp());
        test_powf_with_error::<_, HalfEven, 2>(&base, &exp, &target, &target.ulp());
    }
}

// ---- regression tests moved from float/src/exp.rs ----

#[test]
fn test_exp_overflow_is_infinity() {
    let ctx = Context::<mode::HalfEven>::new(53);
    // exp(huge) overflows the isize exponent range -> Overflow at Context level.
    // Need x large enough that floor(x/ln2) > isize::MAX, i.e. x > ~2^62.5.
    let huge = Repr::new(ibig!(1) << 63, 0);
    assert_eq!(ctx.exp::<2>(&huge, None), Err(FpError::Overflow(Sign::Positive)));

    // exp(huge −) is a positive value below the smallest representable -> Underflow at the
    // Context layer; the directed endpoint is +0 under HalfEven (nearest), smallest-positive
    // under Up.
    let neg = Repr::new(-(ibig!(1) << 63), 0);
    assert_eq!(ctx.exp::<2>(&neg, None), Err(FpError::Underflow(Sign::Positive)));
    assert!(ctx.unwrap_fp(ctx.exp::<2>(&neg, None)).repr().is_pos_zero(), "HalfEven -> +0");
    let up = Context::<mode::Up>::new(53);
    let up_val = up.unwrap_fp(up.exp::<2>(&neg, None));
    assert_eq!(up_val.repr().significand(), &ibig!(1), "Up -> smallest positive");
    assert_eq!(up_val.repr().exponent(), isize::MIN);

    // exp_m1(huge negative) -> -1 (a finite value, not an error)
    let m1 = ctx.exp_m1::<2>(&neg, None).unwrap().value();
    assert_eq!(m1, -FBig::<mode::HalfEven>::ONE);
}

// Directed rounding at the extreme-negative underflow: exp(x) for huge negative x is
// a positive value below the smallest representable FBig; exp_m1(x) = exp(x) − 1 is just above
// −1. The blanket +0 / Exact(−1) saturation was mode-blind — it returned +0 under Up and
// Exact(−1) under Up for exp_m1, violating Up ≥ Down.
#[test]
fn test_exp_extreme_negative_directed() {
    // x = -2^63, precision 1 (exactly representable).
    let up = FBig::<mode::Up>::from_parts(-IBig::ONE, 63);
    let down = FBig::<mode::Down>::from_parts(-IBig::ONE, 63);
    assert_eq!(up.precision(), 1);

    // exp(-2^63): Up → smallest positive (1 × 2^{isize::MIN}); Down → +0.
    let up_exp = up.exp();
    let down_exp = down.exp();
    assert_eq!(up_exp.repr().significand(), &ibig!(1));
    assert_eq!(up_exp.repr().exponent(), isize::MIN);
    assert!(down_exp.repr().is_pos_zero(), "Down exp(huge −) is +0");
    assert!(up_exp > down_exp, "Up(exp) > Down(exp)");

    // exp_m1(-2^63) ∈ (-1, -1/2): at precision 1, Up → -1/2 (next above -1); Down → -1.
    let up_m1 = up
        .context()
        .exp_m1(up.repr(), None)
        .expect("finite exp_m1 input");
    let down_m1 = down
        .context()
        .exp_m1(down.repr(), None)
        .expect("finite exp_m1 input");
    let expected_up = FBig::<mode::Up>::from_parts(-IBig::ONE, -1); // -1/2
    assert!(!matches!(up_m1, Exact(_)), "exp_m1(huge −) is inexact under Up");
    assert!(!matches!(down_m1, Exact(_)), "exp_m1(huge −) is inexact under Down too");
    assert_eq!(up_m1.value().repr(), expected_up.repr());
    assert_eq!(down_m1.value(), -FBig::<mode::Down>::ONE);
}

// exp_m1 of a large negative x where the reduction quotient still fits isize (so the overflow
// short-circuit doesn't fire) but exp(x) is below the result precision. The true value is
// -1 + (sub-ulp residual), so directed/nearest rounding is fully determined; the directed
// preimage being one-sided means Ziv cannot certify it, so it is short-circuited to the
// mode-aware endpoint. Verifies the result matches the directed saturation at several
// magnitudes/precisions (and that it does not regress to a many-retry Ziv loop).
#[test]
fn test_exp_m1_large_negative_directed_saturation() {
    for &(e, p) in &[(50i32, 2usize), (50, 53), (100, 53), (1000, 53), (100, 128)] {
        let up = FBig::<mode::Up, 2>::from_parts(ibig!(-1), e as isize)
            .with_precision(p)
            .value()
            .exp_m1();
        let down = FBig::<mode::Down, 2>::from_parts(ibig!(-1), e as isize)
            .with_precision(p)
            .value()
            .exp_m1();
        // Up -> next representable above -1 = -(2^p - 1) * 2^-p; Down -> -1.
        let next_up_mag = (ibig!(1) << p) - ibig!(1);
        let expected_up = FBig::<mode::Up, 2>::from_parts(-next_up_mag, -(p as isize));
        assert_eq!(up.repr(), expected_up.repr(), "Up exp_m1(-2^{e}) p={p}");
        assert_eq!(down.repr(), FBig::<mode::Down, 2>::NEG_ONE.repr(), "Down exp_m1(-2^{e}) p={p}");
        // The endpoint must carry the input precision: a precision-0 result would make a
        // downstream op panic via `assert_limited_precision(0)`.
        assert_eq!(up.precision(), p, "Up exp_m1(-2^{e}) p={p} lost precision");
        assert_eq!(down.precision(), p, "Down exp_m1(-2^{e}) p={p} lost precision");
        assert!(up > down, "Up > Down for exp_m1(-2^{e}) p={p}");
    }
}

// exp(huge −) saturates to +0 (or the smallest positive under Up/Away). The endpoint must
// carry the input precision too — the precision-0 `FBig::ZERO` previously returned here
// tripped `assert_limited_precision(0)` on a downstream op.
#[test]
fn test_exp_extreme_negative_endpoint_precision() {
    for &(e, p) in &[(50i32, 53usize), (100, 53), (1000, 53), (100, 128)] {
        let up = FBig::<mode::Up, 2>::from_parts(-IBig::ONE, e as isize)
            .with_precision(p)
            .value()
            .exp();
        let down = FBig::<mode::Down, 2>::from_parts(-IBig::ONE, e as isize)
            .with_precision(p)
            .value()
            .exp();
        assert_eq!(up.precision(), p, "Up exp(-2^{e}) p={p} lost precision");
        assert_eq!(down.precision(), p, "Down exp(-2^{e}) p={p} lost precision");
        // A downstream op must not panic on the saturated endpoint.
        let _ = down.sqrt();
        assert!(up > down, "Up > Down for exp(-2^{e}) p={p}");
    }
}

// The exact results of the special cases carry the context's precision like every other
// result. They used to be the precision-0 constants `FBig::ONE`/`FBig::ZERO`, so a
// transcendental function on them panicked for want of a precision.
#[test]
fn test_exact_shortcuts_keep_precision() {
    let ctx = Context::<mode::HalfEven>::new(53);
    let one = Repr::<2>::new(ibig!(1), 0);
    let two = Repr::<2>::new(ibig!(2), 0);
    let neg_one = Repr::<2>::new(ibig!(-1), 0);
    let neg_zero = Repr::<2>::neg_zero();
    let check =
        |name: &str, result: FpResult<FBig<mode::HalfEven, 2>>, is: fn(&Repr<2>) -> bool| {
            let result = result.unwrap();
            assert!(matches!(result, Exact(_)), "{name} should be exact");
            let result = result.value();
            assert!(is(result.repr()), "{name}: got {:?}", result.repr());
            assert_eq!(result.precision(), 53, "{name} lost the context precision");
        };
    check("(-1)^0", ctx.powi::<2>(&neg_one, 0.into()), |r| r.is_one());
    check("(-1)^(-0)", ctx.powf::<2>(&neg_one, &neg_zero, None), |r| r.is_one());
    check("1^(-1)", ctx.powf::<2>(&one, &neg_one, None), |r| r.is_one());
    check("(-0)^2", ctx.powf::<2>(&neg_zero, &two, None), |r| r.is_pos_zero());
    check("exp(-0)", ctx.exp::<2>(&neg_zero, None), |r| r.is_one());
    check("exp_m1(+0)", ctx.exp_m1::<2>(&Repr::<2>::zero(), None), |r| r.is_pos_zero());
    check("exp_m1(-0)", ctx.exp_m1::<2>(&neg_zero, None), |r| r.is_neg_zero());
    check("exp_m1(-inf)", ctx.exp_m1::<2>(&Repr::<2>::neg_infinity(), None), |r| {
        r == &Repr::<2>::neg_one()
    });

    // with an unlimited precision, the exact results keep it
    let unlimited = Context::<mode::HalfEven>::new(0);
    assert_eq!(
        unlimited
            .powi::<2>(&neg_one, 0.into())
            .unwrap()
            .value()
            .precision(),
        0
    );
    assert_eq!(
        unlimited
            .exp::<2>(&neg_zero, None)
            .unwrap()
            .value()
            .precision(),
        0
    );
    assert_eq!(
        unlimited
            .exp_m1::<2>(&Repr::<2>::neg_infinity(), None)
            .unwrap()
            .value()
            .precision(),
        0
    );
}

// Directed underflow through `powi`/`powf` must match `exp` (pow(x,y) = exp(y·ln x)) so the
// `Up ≥ Down` invariant holds across them. Previously `pow` saturated to signed zero under
// every mode, so `Up(pow(10, huge−))` was `+0` while `Up(exp(huge−·ln 10))` was the smallest
// positive — the two disagreed on the same mathematical value.
#[test]
fn test_pow_directed_underflow() {
    let p = 53;
    // |exp| · log2(10) > isize::MAX ⇒ the result exponent falls below isize::MIN (underflow).
    let huge_neg = ibig!(-9_000_000_000_000_000_000_);

    // powi(10, huge−): positive tiny result. Up → smallest positive, Down/Zero → +0.
    let up = FBig::<mode::Up, 2>::from_parts(ibig!(10), 0)
        .with_precision(p)
        .value()
        .powi(huge_neg.clone());
    let down = FBig::<mode::Down, 2>::from_parts(ibig!(10), 0)
        .with_precision(p)
        .value()
        .powi(huge_neg.clone());
    let zero = FBig::<mode::Zero, 2>::from_parts(ibig!(10), 0)
        .with_precision(p)
        .value()
        .powi(huge_neg.clone());
    assert_eq!(up.repr().significand(), &ibig!(1));
    assert_eq!(up.repr().exponent(), isize::MIN);
    assert!(down.repr().is_pos_zero());
    assert!(zero.repr().is_pos_zero());
    assert!(up > down);

    // powi(-10, huge odd −): negative tiny result. Up → -0, Down → smallest negative.
    let odd = ibig!(-9_000_000_000_000_000_001_);
    let nup = FBig::<mode::Up, 2>::from_parts(ibig!(-10), 0)
        .with_precision(p)
        .value()
        .powi(odd.clone());
    let ndown = FBig::<mode::Down, 2>::from_parts(ibig!(-10), 0)
        .with_precision(p)
        .value()
        .powi(odd.clone());
    assert!(nup.repr().is_neg_zero());
    assert!(ndown.repr().sign() == Sign::Negative && ndown.repr().exponent() == isize::MIN);
    assert!(nup > ndown);

    // powf(2, y) with |y| > isize::MAX underflows and agrees with exp(y·ln 2).
    let ymag = ibig!(-10_000_000_000_000_000_000_);
    let y_up = FBig::<mode::Up, 2>::from_parts(ymag.clone(), 0)
        .with_precision(p)
        .value();
    let y_down = FBig::<mode::Down, 2>::from_parts(ymag.clone(), 0)
        .with_precision(p)
        .value();
    let pf_up = FBig::<mode::Up, 2>::from_parts(ibig!(2), 0)
        .with_precision(p)
        .value()
        .powf(&y_up);
    let pf_down = FBig::<mode::Down, 2>::from_parts(ibig!(2), 0)
        .with_precision(p)
        .value()
        .powf(&y_down);
    assert_eq!(pf_up.repr().significand(), &ibig!(1));
    assert_eq!(pf_up.repr().exponent(), isize::MIN);
    assert!(pf_down.repr().is_pos_zero());
    // Same value as exp(y·ln 2) under the same mode.
    let ln2 = FBig::<mode::Up, 2>::from_parts(ibig!(2), 0)
        .with_precision(p)
        .value()
        .ln();
    let exp_up = (&y_up * &ln2)
        .with_precision(p)
        .value()
        .with_rounding::<mode::Up>()
        .exp();
    assert_eq!(exp_up.repr(), pf_up.repr(), "powf and exp disagree on directed underflow");
}

// Directed overflow through `exp`/`powi`: outward modes reach ±∞, inward modes (toward-zero,
// opposite-infinity) saturate to the largest finite `(Bᵖ−1) × B^{isize::MAX}` — the all-ones
// significand at the output precision, mirroring MPFR's `mpfr_setmax`. (Hyperbolic `sinh`/`cosh`
// overflow under nearest is unchanged — still ±∞.)
#[test]
fn test_directed_overflow() {
    let p = 53usize;
    let max_sig = (IBig::ONE << p) - IBig::ONE;

    // exp(2^63): overflows. Up -> +∞, Zero/Down -> largest finite.
    let huge = FBig::<mode::HalfEven, 2>::from_parts(IBig::ONE << 63, 0)
        .with_precision(p)
        .value();
    let up = huge.clone().with_rounding::<mode::Up>().exp();
    let zero = huge.clone().with_rounding::<mode::Zero>().exp();
    let down = huge.clone().with_rounding::<mode::Down>().exp();
    assert!(up.repr().is_infinite() && up.repr().sign() == Sign::Positive, "Up -> +∞");
    assert_eq!(zero.repr().significand(), &max_sig, "Zero -> largest finite significand");
    assert_eq!(zero.repr().exponent(), isize::MAX, "Zero -> largest finite exponent");
    assert_eq!(down.repr().significand(), &max_sig, "Down -> largest finite");
    assert_eq!(down.repr().exponent(), isize::MAX);
    assert!(up > zero, "Up(+∞) > largest finite");

    // powi(-2, huge odd): negative overflow. Down -> -∞, Up -> largest finite negative.
    let odd = ibig!(10_000_000_000_000_000_001_);
    let n_up = FBig::<mode::Up, 2>::from_parts(ibig!(-2), 0)
        .with_precision(p)
        .value()
        .powi(odd.clone());
    let n_down = FBig::<mode::Down, 2>::from_parts(ibig!(-2), 0)
        .with_precision(p)
        .value()
        .powi(odd.clone());
    assert!(
        n_down.repr().is_infinite() && n_down.repr().sign() == Sign::Negative,
        "Down -> -∞"
    );
    assert_eq!(
        n_up.repr().significand(),
        &(-max_sig.clone()),
        "Up -> largest finite negative significand"
    );
    assert_eq!(n_up.repr().exponent(), isize::MAX);
    assert_eq!(n_up.repr().sign(), Sign::Negative);
}

// Overflow at unlimited precision panics: the largest finite is undefined (no precision cap),
// so the directed endpoint can't be formed. Reached via `powi` with a positive exponent, which
// skips the limited-precision assertion and lets the overflow reach `unwrap_fp`.
#[test]
#[should_panic(expected = "precision cannot be 0")]
fn test_overflow_at_unlimited_precision_panics() {
    let base = FBig::<mode::Zero, 2>::from_repr(Repr::<2>::new(ibig!(2), 0), Context::new(0));
    let _ = base.powi(ibig!(10_000_000_000_000_000_000_));
}

// Exponents past `i64` (bit length > `MAX_POWI_CHAIN_BITS`) can't use the squaring chain: for a
// base near 1 the magnitude overflows the finite range mid-computation, and the chain's growing
// working precision exhausts memory. The `exp(y·ln x)` fallback computes these without scaling
// the working precision with the exponent's bit length, returning the correct directed endpoint.
#[test]
fn test_powi_huge_exponent_fallback() {
    let p = 53usize;
    let max_sig = (IBig::ONE << p) - IBig::ONE;
    // base = 1 + 2^-52 (just above 1); exponent 2^200 has bit length 201.
    let near1 = 0x3ff0_0000_0000_0001u64;
    let huge_pos = IBig::ONE << 200usize;
    let huge_neg = -(IBig::ONE << 200usize);

    // positive base, positive huge exp -> positive overflow. Up -> +∞, Down -> largest finite.
    let up = FBig::<mode::Up, 2>::try_from(f64::from_bits(near1))
        .unwrap()
        .with_precision(p)
        .value()
        .powi(huge_pos.clone());
    let down = FBig::<mode::Down, 2>::try_from(f64::from_bits(near1))
        .unwrap()
        .with_precision(p)
        .value()
        .powi(huge_pos.clone());
    let he = FBig::<mode::HalfEven, 2>::try_from(f64::from_bits(near1))
        .unwrap()
        .with_precision(p)
        .value()
        .powi(huge_pos.clone());
    assert!(up.repr().is_infinite() && up.repr().sign() == Sign::Positive, "Up -> +∞");
    assert_eq!(down.repr().significand(), &max_sig, "Down -> largest finite");
    assert_eq!(down.repr().exponent(), isize::MAX);
    assert!(he.repr().is_infinite() && he.repr().sign() == Sign::Positive, "nearest -> +∞");
    assert!(up > down);

    // positive base, negative huge exp -> underflow. Up -> smallest positive, Down -> +0.
    let u_up = FBig::<mode::Up, 2>::try_from(f64::from_bits(near1))
        .unwrap()
        .with_precision(p)
        .value()
        .powi(huge_neg.clone());
    let u_down = FBig::<mode::Down, 2>::try_from(f64::from_bits(near1))
        .unwrap()
        .with_precision(p)
        .value()
        .powi(huge_neg.clone());
    assert_eq!(u_up.repr().significand(), &ibig!(1));
    assert_eq!(u_up.repr().exponent(), isize::MIN);
    assert!(u_down.repr().is_pos_zero());
    assert!(u_up > u_down);

    // negative base near -1, huge exponent: sign follows the exponent's parity. The magnitude
    // overflows, so nearest reaches ±∞ with the parity sign.
    let neg_near1 = 0xbff0_0000_0000_0001u64;
    let even = huge_pos.clone();
    let odd = (IBig::ONE << 200usize) + IBig::ONE;
    let he_even = FBig::<mode::HalfEven, 2>::try_from(f64::from_bits(neg_near1))
        .unwrap()
        .with_precision(p)
        .value()
        .powi(even);
    let he_odd = FBig::<mode::HalfEven, 2>::try_from(f64::from_bits(neg_near1))
        .unwrap()
        .with_precision(p)
        .value()
        .powi(odd.clone());
    assert!(
        he_even.repr().is_infinite() && he_even.repr().sign() == Sign::Positive,
        "even exponent -> +∞"
    );
    assert!(
        he_odd.repr().is_infinite() && he_odd.repr().sign() == Sign::Negative,
        "odd exponent -> -∞"
    );
    // Down of a negative overflow rounds toward -∞.
    let down_odd = FBig::<mode::Down, 2>::try_from(f64::from_bits(neg_near1))
        .unwrap()
        .with_precision(p)
        .value()
        .powi(odd);
    assert!(
        down_odd.repr().is_infinite() && down_odd.repr().sign() == Sign::Negative,
        "Down(negative overflow) -> -∞"
    );
}

// Directed `powi` on a tiny base with a large negative exponent: base ≈ -3.6e-5, exponent
// -2^31. The result (≈2^3.17e10) is representable on 64-bit `isize` (MAX ≈ 9.2e18), so this
// exercises the squaring chain (bit length 32 ≤ MAX_POWI_CHAIN_BITS) and must return a finite
// value promptly — a regression guard for the chain path. On 32-bit `isize` (MAX ≈ 2.1e9) the
// same result overflows and is short-circuited by the range guard, so the guard is 64-bit-only.
#[cfg(target_pointer_width = "64")]
#[test]
fn test_powi_reproducer_small_base_representable() {
    let base_bits = 0xbf02e3ff24ffff1fu64;
    let exp = IBig::from(-(1i64 << 31));
    for p in [20usize, 50, 100, 500] {
        let v = FBig::<mode::HalfEven, 2>::try_from(f64::from_bits(base_bits))
            .unwrap()
            .with_precision(p)
            .value()
            .powi(exp.clone());
        assert!(!v.repr().is_infinite(), "finite at p={p}");
        assert_eq!(v.repr().sign(), Sign::Positive, "even exponent -> positive at p={p}");
        // magnitude ≈ 2^3.17e10, far from 1 — the chain computed the huge representable value.
        assert!(v.repr().exponent() > 1_000_000_000, "huge magnitude at p={p}");
    }
}

// `powi(2, exp)` for `exp` just below `isize::MAX`: the result `2^exp` is representable (its
// exponent is `exp ≤ isize::MAX`), so the range guard correctly does not short-circuit it and
// the squaring chain computes it. The Ziv containment test then compares Reprs at that extreme
// magnitude — `repr_cmp_same_base` used to do `exponent + digits` in plain `isize`, which
// overflows near the ceiling and aborted (the raw-backend `backend_float_extremes` crash).
#[test]
fn test_powi_power_of_two_near_ceiling() {
    for offset in [1isize, 2, 60, 100, 1000] {
        let exp = IBig::from(isize::MAX - offset);
        let up = FBig::<mode::Up, 2>::from_parts(IBig::ONE, 1)
            .with_precision(53)
            .value()
            .powi(exp.clone());
        let down = FBig::<mode::Down, 2>::from_parts(IBig::ONE, 1)
            .with_precision(53)
            .value()
            .powi(exp.clone());
        // 2^exp is an exact power of two: significand 1 at exponent exp, identical under Up/Down.
        assert!(!up.repr().is_infinite(), "finite for offset {offset}");
        assert_eq!(up.repr().significand(), &ibig!(1), "sig 1 for offset {offset}");
        assert_eq!(up.repr().exponent(), isize::MAX - offset, "exponent for offset {offset}");
        assert_eq!(down.repr().exponent(), isize::MAX - offset);
        assert!(!up.repr().is_infinite() && !down.repr().is_infinite());
    }

    // Symmetric floor: `powi(2, -exp)` for `exp` just below `isize::MAX` gives `2^-exp`, whose
    // exponent sits just above `isize::MIN`. The containment test compares Reprs there too — the
    // saturating `cmp` shortcuts cover the floor as well as the ceiling (this is the negative-
    // exponent half of the range-handling TODO).
    for offset in [1isize, 2, 60, 100, 1000] {
        let exp = IBig::from(-(isize::MAX - offset));
        let up = FBig::<mode::Up, 2>::from_parts(IBig::ONE, 1)
            .with_precision(53)
            .value()
            .powi(exp.clone());
        let down = FBig::<mode::Down, 2>::from_parts(IBig::ONE, 1)
            .with_precision(53)
            .value()
            .powi(exp);
        assert!(!up.repr().is_infinite(), "finite for floor offset {offset}");
        assert_eq!(up.repr().significand(), &ibig!(1), "sig 1 for floor offset {offset}");
        assert_eq!(up.repr().exponent(), -(isize::MAX - offset));
        assert!(!down.repr().is_infinite());
    }
}

// `powi(2, isize::MAX)`: the result `2^isize::MAX` normalizes to significand 1 at the `+inf`
// sentinel exponent, so it is genuine overflow. This used to panic — the squaring chain absorbed
// the overflow into an infinity and the Ziv closure then choked on `res.ulp()` of an infinity.
// Now the chain propagates the range error and `powi` returns the directed endpoint for every
// mode. `isize::MAX` is the sentinel on both pointer widths, so this test is arch-independent.
#[test]
fn test_powi_exact_ceiling_overflow_directed() {
    let max_sig = |p: usize| (IBig::ONE << p) - IBig::ONE;
    let exp = IBig::from(isize::MAX);
    for p in [20usize, 50, 100, 500] {
        // Context layer: genuine overflow, positive sign.
        let ctx = Context::<mode::HalfEven>::new(p);
        let base = Repr::<2>::new(ibig!(2), 0);
        assert_eq!(
            ctx.powi::<2>(&base, exp.clone()),
            Err(FpError::Overflow(Sign::Positive)),
            "Overflow at p={p}"
        );

        // Convenience layer: directed endpoints (outward → +∞, inward → largest finite).
        let he = FBig::<mode::HalfEven, 2>::from_parts(IBig::ONE, 1)
            .with_precision(p)
            .value()
            .powi(exp.clone());
        let up = FBig::<mode::Up, 2>::from_parts(IBig::ONE, 1)
            .with_precision(p)
            .value()
            .powi(exp.clone());
        let down = FBig::<mode::Down, 2>::from_parts(IBig::ONE, 1)
            .with_precision(p)
            .value()
            .powi(exp.clone());
        let zero = FBig::<mode::Zero, 2>::from_parts(IBig::ONE, 1)
            .with_precision(p)
            .value()
            .powi(exp.clone());
        assert!(
            he.repr().is_infinite() && he.repr().sign() == Sign::Positive,
            "HalfEven -> +∞ at p={p}"
        );
        assert!(
            up.repr().is_infinite() && up.repr().sign() == Sign::Positive,
            "Up -> +∞ at p={p}"
        );
        assert_eq!(down.repr().significand(), &max_sig(p), "Down -> largest finite at p={p}");
        assert_eq!(down.repr().exponent(), isize::MAX, "Down exponent at p={p}");
        assert_eq!(zero.repr().significand(), &max_sig(p), "Zero -> largest finite at p={p}");
        assert!(up > down, "Up >= Down at p={p}");
    }
}

// Underflow propagation through the chain: a tiny base `2^(isize::MIN/2)` squared reaches the
// `-inf` sentinel exponent (`isize::MIN`) on the first squaring, so the chain underflows and
// `powi` routes it to the directed endpoint instead of panicking. (Note `powi(2, -isize::MAX)` is
// *not* underflow — `2^-isize::MAX` sits at exponent `isize::MIN+1`, still representable — so this
// case uses a base whose square genuinely crosses the floor.) `isize::MIN/2` scales with the
// pointer width, keeping the test arch-independent.
#[test]
fn test_powi_chain_underflow_propagates() {
    let half_floor = isize::MIN / 2;
    let ctx = Context::<mode::HalfEven>::new(53);
    let tiny = Repr::<2>::new(IBig::ONE, half_floor);
    assert_eq!(
        ctx.powi::<2>(&tiny, ibig!(2)),
        Err(FpError::Underflow(Sign::Positive)),
        "base^2 underflows to the floor sentinel"
    );

    // Convenience layer: directed endpoints (outward → smallest positive, inward/nearest → +0).
    let he = FBig::<mode::HalfEven, 2>::from_parts(IBig::ONE, half_floor)
        .with_precision(53)
        .value()
        .powi(ibig!(2));
    let up = FBig::<mode::Up, 2>::from_parts(IBig::ONE, half_floor)
        .with_precision(53)
        .value()
        .powi(ibig!(2));
    let down = FBig::<mode::Down, 2>::from_parts(IBig::ONE, half_floor)
        .with_precision(53)
        .value()
        .powi(ibig!(2));
    assert!(he.repr().is_pos_zero(), "HalfEven -> +0");
    assert_eq!(up.repr().significand(), &ibig!(1), "Up -> smallest positive");
    assert_eq!(up.repr().exponent(), isize::MIN, "Up exponent");
    assert!(down.repr().is_pos_zero(), "Down -> +0");
    assert!(up > down, "Up >= Down");
}

// Significand != 1 and negative-base sign handling at the ceiling: the magnitude overflows just
// the same and must propagate (not panic), with the overflow sign following base sign × parity.
#[test]
fn test_powi_significand_nonunit_ceiling() {
    let ctx = Context::<mode::HalfEven>::new(53);
    // base 3: 3^isize::MAX overflows with a positive sign.
    let base3 = Repr::<2>::new(ibig!(3), 0);
    assert_eq!(
        ctx.powi::<2>(&base3, IBig::from(isize::MAX)),
        Err(FpError::Overflow(Sign::Positive)),
        "3^MAX overflows positive"
    );
    // base -2, odd exponent isize::MAX: (-2)^odd is negative -> Overflow(Negative).
    let neg2 = Repr::<2>::new(ibig!(-2), 0);
    assert_eq!(
        ctx.powi::<2>(&neg2, IBig::from(isize::MAX)),
        Err(FpError::Overflow(Sign::Negative)),
        "(-2)^MAX overflows negative"
    );
}

// Regression guard: a negative base with an *even* exponent just below the ceiling is
// representable (positive, magnitude 2^(isize::MAX-1)) and must still compute to a finite value
// — the overflow propagation must not over-broaden and treat near-ceiling representable results
// as overflow. `isize::MAX - 1` is even on both 32- and 64-bit.
#[test]
fn test_powi_negative_base_even_exp_near_ceiling() {
    let exp = IBig::from(isize::MAX - 1);
    for p in [20usize, 50, 100, 500] {
        let v = FBig::<mode::HalfEven, 2>::try_from(-2.0f64)
            .unwrap()
            .with_precision(p)
            .value()
            .powi(exp.clone());
        assert!(!v.repr().is_infinite(), "finite at p={p}");
        assert_eq!(v.repr().sign(), Sign::Positive, "even exponent -> positive at p={p}");
        assert_eq!(v.repr().significand(), &ibig!(1), "sig 1 at p={p}");
        assert_eq!(v.repr().exponent(), isize::MAX - 1, "exponent at p={p}");
    }
}

// A sharp OOM regression needs an exponent gap large enough that 2^gap exceeds any
// memory (gap ≳ 1e11), yet with floor(x/ln2) still fitting isize so the overflow
// branch is not taken. That window only exists where isize is 64-bit: on 32-bit,
// isize tops out at ~2.1e9 — below any OOM-inducing gap — so the overflow branch
// always intervenes first. The fix itself (log2_bounds in round_fract) is
// arch-independent; only this dedicated sharp test is 64-bit-only.
#[test]
fn test_exact_results_on_unlimited_precision() {
    // Regression test: values carrying precision 0 (unlimited) — produced by
    // `try_from(0.0)` and the `FBig::ONE`/`ZERO` constants — must still compute
    // their exact-result special cases instead of panicking in
    // assert_limited_precision before reaching the shortcut.
    type F = FBig<mode::HalfEven, 2>;

    let zero = F::try_from(0.0_f64).unwrap();
    assert_eq!(zero.exp(), F::ONE);
    assert_eq!(zero.exp_m1(), F::ZERO);
    assert_eq!(zero.sqrt(), F::ZERO);
    assert_eq!(zero.ln_1p(), F::ZERO);

    // -0.0 preserves its sign through exp_m1 and sqrt.
    let neg_zero = F::try_from(-0.0_f64).unwrap();
    assert!(neg_zero.exp_m1().repr().is_neg_zero());
    assert!(neg_zero.sqrt().repr().is_neg_zero());

    // FBig::ONE carries unlimited precision; ln(1) = 0 is exact.
    assert_eq!(F::ONE.ln(), F::ZERO);
}

#[test]
fn test_zero_base_negative_exponent_is_exact_infinity() {
    // powi(±0, n) and powf(±0, y) with a negative exponent are divisions by zero. Like every
    // result that is infinite by mathematics, their infinity is `Exact`: `Inexact` is for a
    // finite result that overflows.
    let ctx = Context::<mode::HalfEven>::new(9);
    let flag = |r: FpResult<FBig<mode::HalfEven, 2>>| r.map(|r| r.map(FBig::into_repr));
    let (pos, neg) = (Repr::<2>::zero(), Repr::<2>::neg_zero());
    let (inf, ninf) = (Repr::<2>::infinity(), Repr::<2>::neg_infinity());
    // (-0)^(-odd) = -inf; an even exponent makes the sign positive
    assert_eq!(flag(ctx.powi(&pos, ibig!(-1))), Ok(Exact(inf.clone())));
    assert_eq!(flag(ctx.powi(&pos, ibig!(-3))), Ok(Exact(inf.clone())));
    assert_eq!(flag(ctx.powi(&neg, ibig!(-1))), Ok(Exact(ninf.clone())));
    assert_eq!(flag(ctx.powi(&neg, ibig!(-3))), Ok(Exact(ninf.clone())));
    assert_eq!(flag(ctx.powi(&neg, ibig!(-2))), Ok(Exact(inf.clone())));
    // powf returns the positive result on a zero base
    let (third, half) = (Repr::new(ibig!(-3), -1), Repr::new(ibig!(-1), 1));
    assert_eq!(flag(ctx.powf(&pos, &third, None)), Ok(Exact(inf.clone())));
    assert_eq!(flag(ctx.powf(&pos, &half, None)), Ok(Exact(inf.clone())));
    assert_eq!(flag(ctx.powf(&neg, &third, None)), Ok(Exact(inf.clone())));
    assert_eq!(flag(ctx.powf(&neg, &half, None)), Ok(Exact(inf)));
}

#[test]
fn test_powf_zero_base() {
    use dashu_float::DBig;
    // powf on a zero base keeps the base's sign only for an odd integer exponent (as powi
    // does); every other exponent gives the positive result.
    let ctx = Context::<mode::HalfEven>::new(53);
    // powf(-0, 2.0) = +0 (NOT -0)
    let r = ctx
        .powf::<2>(&Repr::<2>::neg_zero(), &Repr::new(ibig!(2), 0), None)
        .unwrap()
        .value();
    assert!(r.repr().is_pos_zero(), "expected +0");
    assert!(!r.repr().is_neg_zero(), "powf(-0, x) should be +0, not -0");
    // powf(0, -1) = +inf
    let r = ctx
        .powf::<2>(&Repr::<2>::zero(), &Repr::new((-1i32).into(), 0), None)
        .unwrap()
        .value();
    assert!(r.repr().is_infinite());
    assert_eq!(r.repr().sign(), Sign::Positive);
    // powi(-0, 3) = -0 (the sign-correct, integer-exponent variant)
    let r = ctx
        .powi::<2>(&Repr::<2>::neg_zero(), 3.into())
        .unwrap()
        .value();
    assert!(r.repr().is_neg_zero());
    let _ = DBig::ZERO;
}

#[test]
fn test_powf_integer_exponent() {
    use dashu_float::DBig;
    let ctx = Context::<mode::HalfEven>::new(53);
    // integer-valued float exponent delegates to powi and supports a negative base (its sign
    // is fixed by the exponent's parity): (-5)^3 = -125.
    let neg_base = &Repr::<2>::new(ibig!(-5), 0);
    let exp3 = &Repr::<2>::new(ibig!(3), 0);
    let via_powf = ctx.powf::<2>(neg_base, exp3, None).unwrap().value();
    let via_powi = ctx.powi::<2>(neg_base, 3.into()).unwrap().value();
    assert_eq!(via_powf.repr(), via_powi.repr());
    assert_eq!(via_powf.repr().sign(), Sign::Negative);

    // a non-integer exponent on a negative base is out of domain (no real value)
    let exp_half = &Repr::<2>::new(ibig!(5), -1); // 2.5
    assert_eq!(ctx.powf::<2>(neg_base, exp_half, None), Err(FpError::OutOfDomain));

    // positive base, integer exponent: also routes through powi
    let pos_base = &Repr::<2>::new(ibig!(3), 0);
    let exp4 = &Repr::<2>::new(ibig!(4), 0);
    let r = ctx.powf::<2>(pos_base, exp4, None).unwrap().value();
    assert_eq!(r.repr(), ctx.powi::<2>(pos_base, 4.into()).unwrap().value().repr());
    let _ = DBig::ZERO;
}

// Fixed generic-base (base 3) exp anchor: exp_3(1) = e rounded to 30 ternary digits
// under HalfEven (the ternary digits `220110112122110201101222210201` * 3^-29).
#[test]
fn test_exp_generic_base_fixed_anchor() {
    use dashu_float::round::mode::HalfEven;
    let ctx = Context::<HalfEven>::new(30);
    let x = Repr::<3>::new(ibig!(1), 0);
    let got = ctx.exp::<3>(&x, None).unwrap().value();
    let sig = IBig::from_str_radix("220110112122110201101222210201", 3).unwrap();
    assert_eq!(got.repr(), &Repr::<3>::new(sig, -29));
}

// ---------------------------------------------------------------------------------------------
// Regressions from the correct-rounding certification (the Ziv containment test).
// ---------------------------------------------------------------------------------------------

/// A result just below a power of the base was certified against a preimage one binade too
/// wide: `exp`/`powi` of a value a hair below `0.9995` returned `1` at 3 digits, where the
/// correctly rounded value is `0.999`.
#[test]
fn test_exp_powi_round_just_below_power_of_base() {
    use core::str::FromStr;
    use dashu_float::{round::mode::HalfEven, Context};
    type D = FBig<HalfEven, 10>;

    let hi = Context::<HalfEven>::new(100);
    let ctx = Context::<HalfEven>::new(3);
    for (t, expected) in [
        ("0.99949999999999999999999999999999999999999", "0.999"),
        ("0.99950000000000000000000000000000000000001", "1"),
    ] {
        let t = D::from_str(t).unwrap();
        let expected = D::from_str(expected).unwrap();

        // x with x² ≈ t: the exact square (unlimited precision) is the oracle
        let x = hi.sqrt(t.repr()).unwrap().value();
        let x_exact = D::from_repr(x.repr().clone(), Context::new(0));
        assert_eq!((&x_exact * &x_exact).with_precision(3).value(), expected);
        assert_eq!(ctx.powi(x.repr(), 2.into()).unwrap().value(), expected);

        let l = hi.ln(t.repr(), None).unwrap().value();
        assert_eq!(ctx.exp(l.repr(), None).unwrap().value(), expected);
    }
}

/// An exact power that is a rounding tie (`5² = 25` at one digit) was rejected by the
/// certification and surfaced as `ZivRetryLimitExceeded` (a panic through `FBig::powi`).
#[test]
fn test_powi_exact_tie() {
    use core::str::FromStr;
    use dashu_float::{
        round::mode::{HalfAway, HalfEven},
        Context,
    };
    type D = FBig<HalfEven, 10>;

    for (x, p, even, away) in [
        ("5", 1usize, "20", "30"),
        ("1.5", 2, "2.2", "2.3"),
        ("3.5", 3, "12.2", "12.3"),
        ("5", 2, "25", "25"),
        ("1.4", 2, "2", "2"),
    ] {
        let a = D::from_str(x).unwrap();
        let got = Context::<HalfEven>::new(p).powi(a.repr(), 2.into());
        assert_eq!(got.unwrap().value(), D::from_str(even).unwrap(), "{x}^2 at {p} digits");
        let got = Context::<HalfAway>::new(p).powi(a.repr(), 2.into());
        assert_eq!(got.unwrap().value(), DBig::from_str(away).unwrap(), "{x}^2 at {p} digits");
    }
    // through the convenience API (this panicked)
    let five = D::from_str("5").unwrap().with_precision(1).value();
    assert_eq!(five.powi(2.into()), D::from_str("20").unwrap());
}

/// `powi` with a negative exponent agrees with the correctly rounded division `1 / baseⁿ`, flag
/// included. It used to report `Exact` whenever the working-precision value happened to round to
/// itself (`183⁻⁸` at 53 bits), and misround next to a power of two (`15⁻¹⁶` at 1 bit gave
/// `2⁻⁶²` for `0.70·2⁻⁶²`).
#[test]
fn test_powi_negative_exponent_matches_division() {
    use dashu_float::{
        round::{mode, ErrorBounds},
        Context, Repr,
    };
    use dashu_int::IBig;

    fn check<R: ErrorBounds, const B: Word>(p: usize, base: i64, n: usize) {
        let ctx = Context::<R>::new(p);
        let power = Repr::<B>::new(IBig::from(base).pow(n), 0);
        let want = ctx.div(&Repr::one(), &power);
        let got = ctx.powi(&Repr::<B>::new(base.into(), 0), -IBig::from(n));
        assert_eq!(got, want, "{base}^-{n} at {p} digits in base {B}");
    }
    fn check_all_modes<const B: Word>(p: usize, base: i64, n: usize) {
        check::<mode::Zero, B>(p, base, n);
        check::<mode::Away, B>(p, base, n);
        check::<mode::Down, B>(p, base, n);
        check::<mode::Up, B>(p, base, n);
        check::<mode::HalfEven, B>(p, base, n);
        check::<mode::HalfAway, B>(p, base, n);
    }

    // the reported inputs
    check::<mode::HalfEven, 2>(1, 15, 16);
    check::<mode::Away, 2>(3, 1187, 15);
    check::<mode::HalfEven, 2>(1, 13, 7);
    check::<mode::HalfEven, 2>(52, 30879, 6);
    check::<mode::HalfEven, 2>(53, 183, 8);

    for base in [-7i64, 2, 3, 5, 10, 15, 183, 1187, 30879] {
        for n in [2usize, 3, 7, 8, 15, 16] {
            for p in [1usize, 2, 3, 20, 50, 100, 500] {
                check_all_modes::<2>(p, base, n);
            }
            for p in [1usize, 2, 3, 6, 15, 30, 150] {
                check_all_modes::<10>(p, base, n);
            }
        }
    }
}

/// `powf(x, 0.5)` agrees with the correctly rounded `sqrt(x)` for a non-square `x`. At one bit of
/// precision every result is a power of two, and a value just below one (`√15.994 ≈ 3.9993`)
/// was certified as the next power up (`8` under `Away`/`Up`).
#[test]
fn test_powf_half_matches_sqrt() {
    use dashu_float::{
        round::{mode, ErrorBounds},
        Context, Repr,
    };
    use dashu_int::IBig;

    fn check<R: ErrorBounds>(p: usize, sig: i64, exp: isize) {
        let half = Repr::<2>::new(IBig::ONE, -1);
        let x = Repr::<2>::new(sig.into(), exp);
        let ctx = Context::<R>::new(p);
        let want = ctx.sqrt(&x);
        assert_eq!(ctx.powf(&x, &half, None), want, "({sig}·2^{exp})^0.5 at {p} bits");
    }
    for (sig, exp) in [
        (8189i64, -9isize),
        (8191, -9),
        (8187, -9),
        (16263, 80),
        (5, 0),
        (3, 1),
    ] {
        for p in [1usize, 2, 20, 50, 100, 500] {
            check::<mode::Zero>(p, sig, exp);
            check::<mode::Away>(p, sig, exp);
            check::<mode::Down>(p, sig, exp);
            check::<mode::Up>(p, sig, exp);
            check::<mode::HalfEven>(p, sig, exp);
            check::<mode::HalfAway>(p, sig, exp);
        }
    }
}

// ---------------------------------------------------------------------------------------------
// exp over the whole argument range
// ---------------------------------------------------------------------------------------------

mod exp_range {
    use core::str::FromStr;
    use dashu_base::{Approximation::*, Sign};
    use dashu_float::{
        round::{mode, ErrorBounds, Rounding::*},
        Context, FBig, FpError, FpResult, Repr,
    };
    use dashu_int::{IBig, Word};

    /// `exp(x)` from `exp(x/2)²`: the half argument is exact in an even base and its exponential
    /// sits in the middle of the exponent range, where it is computed with 40 extra digits; the
    /// square is rounded once, on the significands, and the exponents are added with a range
    /// check — the library's convention being that a finite value has its (normalized) exponent
    /// strictly between `isize::MIN` and `isize::MAX`.
    fn exp_by_squaring<R: ErrorBounds, const B: Word>(
        p: usize,
        x: &Repr<B>,
    ) -> FpResult<FBig<R, B>> {
        assert!(B % 2 == 0);
        let half_x = Repr::<B>::new(x.significand() * IBig::from(B / 2), x.exponent() - 1);
        let half = Context::<mode::HalfEven>::new(p + 40)
            .exp(&half_x, None)
            .unwrap()
            .value();
        let unit = Repr::<B>::new(half.repr().significand().clone(), 0);
        let square = Context::<R>::new(p).mul(&unit, &unit).unwrap();
        let exponent =
            square.value_ref().repr().exponent() as i128 + 2 * half.repr().exponent() as i128;
        if exponent >= isize::MAX as i128 {
            Err(FpError::Overflow(Sign::Positive))
        } else if exponent <= isize::MIN as i128 {
            Err(FpError::Underflow(Sign::Positive))
        } else {
            Ok(square.map(|v| FBig::from_parts(v.repr().significand().clone(), exponent as isize)))
        }
    }

    fn check<R: ErrorBounds, const B: Word>(p: usize, x: &Repr<B>) {
        let got = Context::<R>::new(p).exp(x, None);
        assert_eq!(got, exp_by_squaring::<R, B>(p, x), "exp({x:?}) at {p} digits");
    }

    fn check_modes<const B: Word>(p: usize, x: &Repr<B>) {
        check::<mode::HalfEven, B>(p, x);
        check::<mode::Zero, B>(p, x);
        check::<mode::Up, B>(p, x);
    }

    /// Regressions, all for arguments around `±6e18` whose result is far inside or next to the
    /// end of the exponent range:
    /// - at a low precision the argument was rounded to the working precision before the
    ///   reduction and the result came back as `Err(Underflow)`;
    /// - a result within the guard digits of the smallest exponent did not terminate (from
    ///   222 bits on for `x = -6243314768165359·2^10`);
    /// - a result within the guard digits of the largest exponent was reported as an overflow,
    ///   or did not terminate just above `ln(10)·isize::MAX`.
    #[test]
    #[cfg(target_pointer_width = "64")]
    fn test_exp_huge_arguments() {
        let binary = [
            Repr::<2>::new(IBig::from(-5764607523034234881i64), 0),
            Repr::<2>::new(IBig::from(-6243314768165359i64), 10),
            Repr::<2>::new(IBig::from(6243314768165359i64), 10),
            Repr::<2>::new(IBig::from(-5), 60),
            Repr::<2>::new(IBig::from(5), 60),
            Repr::<2>::new(IBig::from(-12345), 3),
        ];
        for x in &binary {
            for p in [1usize, 2, 4, 20, 50, 53, 100, 221, 222, 230, 500] {
                check_modes::<2>(p, x);
            }
        }
        let decimal = [
            "21237598959199934314",
            "21237597959199934514",
            "21237598949199934514",
            "21237598959199934507",
            "21237598959199934508",
            "21237598959199934509",
            "21237598959199934510",
            "21237598959199934514",
            "21237598959199934600",
        ];
        for x in decimal {
            let x = Repr::<10>::new(IBig::from_str(x).unwrap(), 0);
            for p in [1usize, 3, 5, 6, 7, 30] {
                check_modes::<10>(p, &x);
                check_modes::<10>(p, &-x.clone());
            }
        }

        // spelled out: a 1-bit result nowhere near the limits, and the largest decimal results
        let x = Repr::<2>::new(IBig::from(-5764607523034234881i64), 0);
        let got = Context::<mode::HalfEven>::new(1).exp(&x, None);
        assert_eq!(got, Ok(Inexact(FBig::from_parts(1.into(), -8316570686152701559), NoOp)));
        let ctx = Context::<mode::HalfEven>::new(3);
        let x = Repr::<10>::new(IBig::from_str("21237598959199934314").unwrap(), 0);
        let got = ctx.exp(&x, None);
        assert_eq!(got, Ok(Inexact(FBig::from_parts(895.into(), isize::MAX - 87), AddOne)));
        // 6.47·10^(isize::MAX + 2): the exponent of the 3-digit significand is the sentinel
        let x = Repr::<10>::new(IBig::from_str("21237598959199934514").unwrap(), 0);
        assert_eq!(ctx.exp(&x, None), Err(FpError::Overflow(Sign::Positive)));
    }

    /// An argument beyond every finite result is a range error at once, whatever its exponent.
    /// Regression: the time to report it grew with the exponent (`exp(2^100000000)` took
    /// minutes), also through `sinh`/`cosh`.
    #[test]
    fn test_exp_astronomical_arguments() {
        let ctx = Context::<mode::Up>::new(2);
        for e in [100isize, 10_000, 100_000_000, isize::MAX - 1] {
            let x = Repr::<2>::new(IBig::ONE, e);
            let neg = -x.clone();
            assert_eq!(ctx.exp(&x, None), Err(FpError::Overflow(Sign::Positive)));
            assert_eq!(ctx.exp(&neg, None), Err(FpError::Underflow(Sign::Positive)));
            assert_eq!(ctx.exp_m1(&x, None), Err(FpError::Overflow(Sign::Positive)));
            // exp_m1(-huge) is just above -1: -0.75 is the next 2-bit value up, which is also
            // the truncated significand, so no adjustment is applied to it
            let got = ctx.exp_m1(&neg, None);
            assert_eq!(got, Ok(Inexact(FBig::from_parts((-3).into(), -2), NoOp)));
            assert_eq!(ctx.sinh(&x, None), Err(FpError::Overflow(Sign::Positive)));
            assert_eq!(ctx.sinh(&neg, None), Err(FpError::Overflow(Sign::Negative)));
            assert_eq!(ctx.cosh(&neg, None), Err(FpError::Overflow(Sign::Positive)));

            let x = Repr::<10>::new(IBig::ONE, e);
            let ctx = Context::<mode::HalfEven>::new(7);
            assert_eq!(ctx.exp(&x, None), Err(FpError::Overflow(Sign::Positive)));
            assert_eq!(ctx.exp(&-x, None), Err(FpError::Underflow(Sign::Positive)));
        }
        // through the convenience API: the directed endpoints
        let x = FBig::<mode::Up, 10>::from_str("1e100000000").unwrap();
        assert!(x.exp().repr().is_infinite());
        assert_eq!((-x).exp().repr(), &Repr::new(IBig::ONE, isize::MIN));
    }

    /// A tiny argument: `exp(x) = 1 + x + …` and `exp_m1(x) = x + x²/2 + …` round like the
    /// leading term plus a sticky part, at a cost that does not depend on how tiny `x` is. (The
    /// oracle rounds the leading term with one unit added a few digits below the precision.)
    #[test]
    fn test_exp_tiny_arguments() {
        fn check<R: ErrorBounds, const B: Word>(p: usize, k: isize) {
            let ctx = Context::<R>::new(p);
            let pad = p + 3;
            // `v ± B^(v.exponent − pad)`, exactly, rounded to the precision
            let nudged = |v: &Repr<B>, unit: i32| {
                let sig = v.significand() * IBig::from(B).pow(pad) + IBig::from(unit);
                let exact = Repr::<B>::new(sig, v.exponent() - pad as isize);
                FBig::<R, B>::from_repr(exact, Context::new(0)).with_precision(p)
            };
            for sig in [1i32, -1, 7, -7] {
                let x = Repr::<B>::new(sig.into(), -k);
                // exp(x) rounds like 1 + x
                let want = nudged(&Repr::one(), sig.signum());
                assert_eq!(ctx.exp(&x, None), Ok(want), "exp({x:?}) at {p} digits");
                // exp_m1(x) rounds like x + x²/2
                let want = nudged(&x, 1);
                assert_eq!(ctx.exp_m1(&x, None), Ok(want), "exp_m1({x:?}) at {p} digits");
            }
        }
        for p in [1usize, 20, 50, 100, 500] {
            for k in [2 * p as isize + 8, 5_000, 1_000_000_000, isize::MAX / 4] {
                check::<mode::Zero, 2>(p, k);
                check::<mode::Away, 2>(p, k);
                check::<mode::Down, 2>(p, k);
                check::<mode::Up, 2>(p, k);
                check::<mode::HalfEven, 2>(p, k);
                check::<mode::HalfAway, 10>(p, k);
                check::<mode::Up, 10>(p, k);
                check::<mode::Down, 10>(p, k);
            }
        }

    }
}

// ---------------------------------------------------------------------------------------------
// powf / powi: exact results, huge exponents, and the ends of the exponent range
// ---------------------------------------------------------------------------------------------

mod pow_range {
    use core::str::FromStr;
    use dashu_base::{Approximation::*, Sign};
    use dashu_float::{
        round::{mode, ErrorBounds, Rounding::*},
        Context, DBig, FBig, FpError, Repr,
    };
    use dashu_int::{IBig, UBig, Word};

    /// `powf(z^d, n/d)` against `z^n` computed exactly (`n ≥ 0`) or as the correctly rounded
    /// quotient `1/z^|n|` (`n < 0`). `inv_d` is `1/d` as an exact value of the base.
    fn check_root_power<R: ErrorBounds, const B: Word>(
        p: usize,
        z: &Repr<B>,
        d: usize,
        inv_d: &Repr<B>,
        n: i32,
    ) {
        let ctx = Context::<R>::new(p);
        let exact = Context::<R>::new(0);
        let x = exact.powi(z, d.into()).unwrap().value();
        let y = Repr::<B>::new(inv_d.significand() * IBig::from(n), inv_d.exponent());
        let power = exact.powi(z, n.unsigned_abs().into()).unwrap().value();
        let want = if n >= 0 {
            Ok(power.with_precision(p))
        } else {
            ctx.div(&Repr::one(), power.repr())
        };
        let got = ctx.powf(x.repr(), &y, None);
        assert_eq!(got, want, "({z:?}^{d})^({n}/{d}) at {p} digits");
    }

    fn check_root_power_modes<const B: Word>(
        p: usize,
        z: &Repr<B>,
        d: usize,
        inv_d: &Repr<B>,
        n: i32,
    ) {
        check_root_power::<mode::Zero, B>(p, z, d, inv_d, n);
        check_root_power::<mode::Away, B>(p, z, d, inv_d, n);
        check_root_power::<mode::Down, B>(p, z, d, inv_d, n);
        check_root_power::<mode::Up, B>(p, z, d, inv_d, n);
        check_root_power::<mode::HalfEven, B>(p, z, d, inv_d, n);
        check_root_power::<mode::HalfAway, B>(p, z, d, inv_d, n);
    }

    /// A power with a non-integer exponent that is exactly representable (or an exact tie) is
    /// returned correctly rounded and flagged, in every mode. Regression: `powf(4, 0.5)` and
    /// `powf(0.25, 1.5)` did not terminate under `Down`/`Up`/`Zero` (the default mode of
    /// `FBig`), and under the nearest modes `2` came back flagged `Inexact`.
    #[test]
    fn test_powf_exact_results() {
        // base 2: d ∈ {2, 4, 8}
        for (d, inv_d) in [(2usize, (1, -1)), (4, (1, -2)), (8, (1, -3))] {
            let inv_d = Repr::<2>::new(inv_d.0.into(), inv_d.1);
            for sig in [1i32, 2, 3, 5, 7, 12] {
                for exp in [-3isize, 0, 2] {
                    let z = Repr::<2>::new(sig.into(), exp);
                    if z.is_one() {
                        continue;
                    }
                    for n in [-3i32, -1, 1, 3, 5] {
                        for p in [1usize, 2, 3, 20, 50, 100, 500] {
                            check_root_power_modes::<2>(p, &z, d, &inv_d, n);
                        }
                    }
                }
            }
        }
        // base 10: 1/2 = 0.5, 1/4 = 0.25, 1/5 = 0.2
        for (d, inv_d) in [(2usize, (5, -1)), (4, (25, -2)), (5, (2, -1))] {
            let inv_d = Repr::<10>::new(inv_d.0.into(), inv_d.1);
            for sig in [2i32, 5, 15, 25, 3] {
                for exp in [-2isize, 0, 1] {
                    let z = Repr::<10>::new(sig.into(), exp);
                    for n in [-3i32, -1, 1, 3, 7] {
                        if n.unsigned_abs() as usize % d == 0 {
                            continue;
                        }
                        for p in [1usize, 2, 3, 6, 15, 30, 150] {
                            check_root_power_modes::<10>(p, &z, d, &inv_d, n);
                        }
                    }
                }
            }
        }
        // bases with a square factor: 4^0.5 = 2 in base 4, 3 = 9^0.5 in base 9
        let half4 = Repr::<4>::new(2.into(), -1);
        check_root_power_modes::<4>(3, &Repr::new(2.into(), 0), 2, &half4, 1);
        check_root_power_modes::<4>(3, &Repr::new(6.into(), -1), 2, &half4, 3);
        let third9 = Repr::<9>::new(3.into(), -1);
        check_root_power_modes::<9>(3, &Repr::new(3.into(), 0), 3, &third9, 1);
        check_root_power_modes::<9>(3, &Repr::new(2.into(), 1), 3, &third9, 2);

        // the reported calls
        let x = FBig::<mode::Zero, 2>::from(4u32).with_precision(53).value();
        let half = FBig::<mode::Zero, 2>::from_parts(1.into(), -1);
        assert_eq!(x.powf(&half), FBig::<mode::Zero, 2>::from(2u32));
        let (four, half) = (Repr::<2>::new(4.into(), 0), Repr::<2>::new(1.into(), -1));
        let got = Context::<mode::Down>::new(2).powf(&four, &half, None);
        assert_eq!(got, Ok(Exact(FBig::from(2u8))));
        let got = Context::<mode::Up>::new(20).powf(&four, &half, None);
        assert_eq!(got, Ok(Exact(FBig::from(2u8))));
        let got = Context::<mode::HalfEven>::new(2).powf(&four, &half, None);
        assert_eq!(got, Ok(Exact(FBig::from(2u8))));
        let (quarter, y) = (Repr::<2>::new(1.into(), -2), Repr::<2>::new(3.into(), -1));
        let got = Context::<mode::Zero>::new(20).powf(&quarter, &y, None);
        assert_eq!(got, Ok(Exact(FBig::from_parts(1.into(), -3))));
        // an exact result beyond the exponent range is a range error, not a hang
        let x = Repr::<2>::new(1.into(), isize::MAX - 1);
        let y = Repr::<2>::new(3.into(), -1);
        let got = Context::<mode::Zero>::new(20).powf(&x, &y, None);
        assert_eq!(got, Err(FpError::Overflow(Sign::Positive)));
    }

    /// `(±1)^n` is `±1` for any exponent. Regression: with a base of `-1` and an exponent past
    /// `2^64` the call did not return under `Down`/`Up`.
    #[test]
    fn test_powi_unit_base_huge_exponent() {
        fn check<R: ErrorBounds, const B: Word>() {
            let ctx = Context::<R>::new(10);
            let (one, neg_one) = (Repr::<B>::one(), Repr::<B>::neg_one());
            let big = IBig::ONE << 64;
            for (n, odd) in [
                (big.clone(), false),
                (big.clone() + IBig::ONE, true),
                (IBig::from(1_000_000_001), true),
            ] {
                for n in [n.clone(), -n] {
                    assert_eq!(ctx.powi(&one, n.clone()), Ok(Exact(FBig::ONE)));
                    let want = if odd { FBig::NEG_ONE } else { FBig::ONE };
                    assert_eq!(ctx.powi(&neg_one, n.clone()), Ok(Exact(want)), "(-1)^{n}");
                }
            }
        }
        check::<mode::Down, 10>();
        check::<mode::Up, 10>();
        check::<mode::Zero, 2>();
        check::<mode::HalfEven, 2>();
    }

    /// An exponent past `i64` is not by itself a range error. Regression: `0.999^(2^63)` — about
    /// `10^(-4.0e15)`, one factor of `0.999` below the correctly computed `0.999^(2^63 - 1)` —
    /// was reported as an underflow (0 through `FBig::powi`), also through `powf`.
    #[test]
    #[cfg(target_pointer_width = "64")]
    fn test_powi_exponent_past_i64() {
        let x = DBig::from_str("0.999").unwrap();
        let hi = Context::<mode::HalfAway>::new(40);
        let two63 = IBig::ONE << 63;
        // x^(2^63) = x^(2^63 - 1) · x, and x^(2^64) = (x^(2^63))²
        let below = hi
            .powi(x.repr(), two63.clone() - IBig::ONE)
            .unwrap()
            .value();
        let want = (below * &x).with_precision(6).value();
        let at = x.clone().with_precision(6).value().powi(two63.clone());
        assert_eq!(at, want);
        assert_eq!(at.repr().exponent(), -4007663746158940);
        let y = Repr::<10>::new(two63.clone(), 0);
        let got = Context::<mode::HalfAway>::new(6).powf(x.repr(), &y, None);
        assert_eq!(got.unwrap().value(), want);

        let at_hi = hi.powi(x.repr(), two63.clone()).unwrap().value();
        let want = hi
            .sqr(at_hi.repr())
            .unwrap()
            .value()
            .with_precision(6)
            .value();
        let got = Context::<mode::HalfAway>::new(6).powi(x.repr(), two63 << 1);
        assert_eq!(got.unwrap().value(), want);

        // still a range error where it is one
        let got = Context::<mode::HalfAway>::new(6).powi(x.repr(), IBig::ONE << 80);
        assert_eq!(got, Err(FpError::Underflow(Sign::Positive)));
        let got = Context::<mode::HalfAway>::new(6).powi(x.repr(), -(IBig::ONE << 80));
        assert_eq!(got, Err(FpError::Overflow(Sign::Positive)));
    }

    /// `(1 + 10^-k)^(10^k + 1) ≈ e` for an exponent beyond the squaring chain. Regression: from
    /// `k = 20` (an exponent above `2^64`) the call took seconds to minutes and then panicked
    /// with "out of memory" at `k = 22` — an attempt whose working precision cannot resolve the
    /// base yet carries an astronomically wide error radius, and the certification test
    /// materialized it.
    #[test]
    fn test_powi_base_near_one_huge_exponent() {
        let e15 = DBig::from_str("2.71828182845905").unwrap();
        for k in [19usize, 20, 22, 40, 300] {
            let pow10 = UBig::from(10u8).pow(k);
            let x = Repr::<10>::new(IBig::from(pow10.clone() + UBig::ONE), -(k as isize));
            let n = IBig::from(pow10 + UBig::ONE);
            let got = Context::<mode::Up>::new(1).powi(&x, n.clone());
            assert_eq!(got, Ok(Inexact(FBig::from(3), AddOne)), "k = {k}");
            let got = Context::<mode::Zero>::new(1).powi(&x, n.clone());
            assert_eq!(got, Ok(Inexact(FBig::from(2), NoOp)), "k = {k}");
            let got = Context::<mode::HalfAway>::new(15).powi(&x, n.clone());
            assert_eq!(got.unwrap().value(), e15, "k = {k}");
            let got = Context::<mode::HalfAway>::new(15).powi(&x, -n);
            let want = Context::<mode::HalfAway>::new(15).div(&Repr::one(), e15.repr());
            assert_eq!(got.unwrap().value(), want.unwrap().value(), "k = {k}");
        }
    }

    /// `powi` does not depend on where the base sits in the exponent range: `(m·B^j)^n` is
    /// `m^n` with the exponent moved by `j·n`, or a range error exactly when that exponent is out
    /// of range. Regression: `(3·2^j)^-2` was reported as an underflow (0 through `FBig::powi`)
    /// when the result was within the working precision's guard digits of `isize::MIN`.
    #[test]
    fn test_powi_is_exponent_invariant() {
        fn check<R: ErrorBounds, const B: Word>(p: usize, m: i32, j: isize, n: i32) {
            let ctx = Context::<R>::new(p);
            let unit = ctx.powi(&Repr::<B>::new(m.into(), 0), n.into()).unwrap();
            let exponent = unit.value_ref().repr().exponent() as i128 + j as i128 * n as i128;
            let sign = unit.value_ref().repr().sign();
            let want = if exponent >= isize::MAX as i128 {
                Err(FpError::Overflow(sign))
            } else if exponent <= isize::MIN as i128 {
                Err(FpError::Underflow(sign))
            } else {
                Ok(unit
                    .map(|v| FBig::from_parts(v.repr().significand().clone(), exponent as isize)))
            };
            let got = ctx.powi(&Repr::<B>::new(m.into(), j), n.into());
            assert_eq!(got, want, "({m}·{B}^{j})^{n} at {p} digits");
        }
        for (m, n) in [
            (3i32, -2i32),
            (3, 2),
            (-3, 3),
            (-7, -3),
            (15, -16),
            (5, 4),
            (2, -2),
        ] {
            let half = isize::MAX / n.unsigned_abs() as isize;
            for offset in [-600isize, -74, -72, -40, -6, -2, 0, 2, 40, 600] {
                for j in [half + offset, -half + offset] {
                    for p in [1usize, 10, 20, 50, 100, 200, 500] {
                        check::<mode::Down, 2>(p, m, j, n);
                        check::<mode::HalfEven, 2>(p, m, j, n);
                        check::<mode::Up, 10>(p, m, j, n);
                        check::<mode::HalfAway, 10>(p, m, j, n);
                    }
                }
            }
        }

        // the reported shape: 1/(9·2^(2j)) just above the smallest exponent
        let ctx = Context::<mode::Down>::new(10);
        for k in [4isize, 72, 74, 1000] {
            let j = -((isize::MIN + k + 12) / 2);
            let base = Repr::<2>::new(3.into(), j);
            let expected = ctx
                .div::<2>(&Repr::one(), &Repr::new(9.into(), 2 * j))
                .unwrap();
            assert_eq!(expected.value_ref().repr().exponent(), isize::MIN + k);
            assert_eq!(ctx.powi::<2>(&base, (-2).into()), Ok(expected), "isize::MIN + {k}");
        }
    }

    /// `powf` next to the smallest exponent: `2^(isize::MIN + k + 1/2)` has the binary order of
    /// magnitude `isize::MIN + k` (or underflows when its 66-bit significand does not fit above
    /// the smallest exponent). Regression: for `k ≤ 260` the result was the same value near
    /// `2^(isize::MIN + 260)` — up to `2^260` times too large.
    #[test]
    fn test_powf_near_smallest_exponent() {
        let two = Repr::<2>::new(2.into(), 0);
        let sqrt2 = Context::<mode::Up>::new(66).sqrt(&two).unwrap().value();
        for k in [0i128, 60, 64, 65, 66, 100, 200, 260, 261, 1000] {
            let target = isize::MIN as i128 + k;
            let y = Repr::<2>::new(IBig::from(2 * target + 1), -1);
            let got = Context::<mode::Up>::new(66).powf(&two, &y, None);
            // √2·2^target: the (normalized) significand of √2 at 66 bits, moved by target
            if sqrt2.repr().exponent() as i128 + target <= isize::MIN as i128 {
                assert_eq!(got, Err(FpError::Underflow(Sign::Positive)), "k = {k}");
            } else {
                let want = FBig::<mode::Up, 2>::from_parts(
                    sqrt2.repr().significand().clone(),
                    sqrt2.repr().exponent() + target as isize,
                );
                assert_eq!(got, Ok(Inexact(want, AddOne)), "k = {k}");
            }
        }
        // through the convenience API the underflow is the directed endpoint
        let y = FBig::<mode::Up, 2>::from_parts(IBig::from(2 * (isize::MIN as i128) + 1), -1)
            .with_precision(66)
            .value();
        let r = FBig::<mode::Up, 2>::from(2u8)
            .with_precision(66)
            .value()
            .powf(&y);
        assert_eq!(r.repr(), &Repr::new(IBig::ONE, isize::MIN));
    }

    /// A negative base with an odd exponent beyond the squaring chain (above `2^64`) is
    /// rounded as the negative number it is. Regression: the magnitude was rounded first and
    /// then negated, so `Down` and `Up` came back swapped (with each other's flag):
    /// `(-(1 + 2^-70))^(2^64 + 1) ≈ -e^(1/64)` under `Down` was above the `Up` result.
    #[test]
    fn test_powi_huge_odd_exponent_negative_base_directed() {
        // the reported call: -e^(1/64) = -1.01574770858… lies between -532545·2^-19 and
        // -8321·2^-13
        let a = Repr::<2>::new(IBig::from((1u128 << 70) + 1), -70);
        let neg_a = -a.clone();
        let n = (IBig::ONE << 64) + IBig::ONE;
        let lo: FBig<mode::Down> = FBig::from_parts(IBig::from(-532545), -19);
        let hi: FBig<mode::Down> = FBig::from_parts(IBig::from(-8321), -13);
        let got = Context::<mode::Down>::new(20).powi(&neg_a, n.clone());
        assert_eq!(got, Ok(Inexact(lo.clone(), SubOne)));
        let got = Context::<mode::Up>::new(20).powi(&neg_a, n.clone());
        assert_eq!(got, Ok(Inexact(hi.clone().with_rounding(), NoOp)));
        let got = Context::<mode::Zero>::new(20).powi(&neg_a, n.clone());
        assert_eq!(got, Ok(Inexact(hi.clone().with_rounding(), NoOp)));
        let got = Context::<mode::Away>::new(20).powi(&neg_a, n.clone());
        assert_eq!(got, Ok(Inexact(lo.with_rounding(), SubOne)));
        let got = Context::<mode::HalfEven>::new(20).powi(&neg_a, n.clone());
        assert_eq!(got, Ok(Inexact(hi.with_rounding(), NoOp)));

        // (-a)^n = -(a^n) rounded in the mirrored direction for an odd n, and a^n for an even
        // one — on both sides of the squaring chain's limit
        fn check<R: ErrorBounds, M: ErrorBounds>(p: usize, k: usize, n: &IBig) {
            // a = 1 + 2^-k
            let a = Repr::<2>::new((IBig::ONE << k) + IBig::ONE, -(k as isize));
            let neg_a = -a.clone();
            let got = Context::<R>::new(p).powi(&neg_a, n.clone()).unwrap();
            let odd = dashu_base::BitTest::bit(n, 0);
            let want = if odd {
                let mirrored = Context::<M>::new(p).powi(&a, n.clone()).unwrap();
                match mirrored {
                    Exact(v) => Exact((-v).with_rounding()),
                    Inexact(v, AddOne) => Inexact((-v).with_rounding(), SubOne),
                    Inexact(v, SubOne) => Inexact((-v).with_rounding(), AddOne),
                    Inexact(v, NoOp) => Inexact((-v).with_rounding(), NoOp),
                }
            } else {
                Context::<R>::new(p).powi(&a, n.clone()).unwrap()
            };
            assert_eq!(got, want, "(-(1 + 2^-{k}))^{n} at {p} bits");
        }
        for p in [20, 50, 100, 500] {
            for (k, bits) in [(70usize, 64usize), (70, 66), (100, 96), (600, 601)] {
                for n in [
                    (IBig::ONE << bits) - IBig::ONE,
                    IBig::ONE << bits,
                    (IBig::ONE << bits) + IBig::ONE,
                    -(IBig::ONE << bits) - IBig::ONE,
                ] {
                    check::<mode::Down, mode::Up>(p, k, &n);
                    check::<mode::Up, mode::Down>(p, k, &n);
                    check::<mode::Zero, mode::Zero>(p, k, &n);
                    check::<mode::Away, mode::Away>(p, k, &n);
                    check::<mode::HalfEven, mode::HalfEven>(p, k, &n);
                    check::<mode::HalfAway, mode::HalfAway>(p, k, &n);
                }
            }
        }
    }

    /// On a zero base `powf` follows IEEE 754 `pow`, and so agrees with `powi` for every
    /// integer exponent: `pow(-0, y)` is `-0` (`-inf` for `y < 0`) when `y` is an odd integer
    /// and `+0` (`+inf`) for any other `y`. Regression: `powf(-0, 3)` was `+0` and
    /// `powf(-0, -3)` was `+inf` — the sign of the base was dropped whatever the exponent.
    #[test]
    fn test_powf_zero_base_sign() {
        fn check<const B: Word>(p: usize) {
            let ctx = Context::<mode::Zero>::new(p);
            let zeros = [Repr::<B>::zero(), Repr::<B>::neg_zero()];
            // integer exponents; the multiples of the base have a positive exponent of their own
            let ints = (-7i32..=7).chain([9, -9, 10, -10, 27, -27, 30, -30, 1000001, -1000001]);
            for k in ints.filter(|&k| k != 0) {
                let y = Repr::<B>::new(k.into(), 0);
                for base in &zeros {
                    let negative = base.is_neg_zero() && k % 2 != 0;
                    let got = ctx.powf(base, &y, None).unwrap();
                    assert!(matches!(got, Exact(_)), "powf({base:?}, {k}) in base {B}");
                    let got = got.value();
                    if k > 0 {
                        let want = Repr::<B>::zero_with_sign(Sign::from(negative));
                        assert_eq!(got.repr(), &want, "powf({base:?}, {k}) in base {B}");
                    } else {
                        assert!(got.repr().is_infinite(), "powf({base:?}, {k}) in base {B}");
                        assert_eq!(got.repr().sign(), Sign::from(negative), "powf({base:?}, {k})");
                    }
                    let by_powi = ctx.powi(base, k.into()).unwrap().value();
                    assert_eq!(got.repr(), by_powi.repr(), "powf vs powi ({base:?}, {k})");
                    assert_eq!(got.precision(), p);
                }
            }
            // a non-integer exponent never carries the sign over (k/B is not an integer here)
            for k in [1i32, 5, 7, -1, -5, -7] {
                let y = Repr::<B>::new(k.into(), -1);
                for base in &zeros {
                    let got = ctx.powf(base, &y, None).unwrap().value();
                    if k > 0 {
                        assert!(got.repr().is_pos_zero(), "powf({base:?}, {k}/{B})");
                    } else {
                        assert!(got.repr().is_infinite(), "powf({base:?}, {k}/{B})");
                        assert_eq!(got.repr().sign(), Sign::Positive, "powf({base:?}, {k}/{B})");
                    }
                }
            }
        }
        for p in [20, 50, 100, 500] {
            check::<2>(p);
            check::<3>(p);
            check::<10>(p);
        }

        // through the convenience API
        let neg_zero = -FBig::<mode::HalfEven>::ZERO.with_precision(53).value();
        let three = FBig::<mode::HalfEven>::from(3u8);
        assert!(neg_zero.powf(&three).repr().is_neg_zero());
        assert_eq!(neg_zero.powf(&-three), FBig::<mode::HalfEven>::NEG_INFINITY);
        assert!(neg_zero.powf(&FBig::from(2u8)).repr().is_pos_zero());
    }

    /// Powers are monotone in the base, also at the top of the exponent range. `2^isize::MAX`
    /// normalizes to the significand 1 at the reserved exponent `isize::MAX`, so it is reported
    /// as an overflow (`inf` under the nearest modes, the saturation endpoint
    /// `(2^p − 1)·2^isize::MAX` — above the exact value — under `Down`), while the larger
    /// `(2 + 2^-61)^isize::MAX ≈ 7.39·2^isize::MAX` has a full-width significand, hence an
    /// exponent below the reserved one, and is returned.
    #[test]
    #[ignore = "the reserved exponent isize::MAX makes the representable set depend on the \
                significand's trailing zeros; needs a crate-wide exponent-range model (see E145)"]
    fn test_powi_monotone_at_exponent_ceiling() {
        let n = IBig::from(isize::MAX);
        let a = FBig::<mode::HalfEven, 2>::from_parts(IBig::from(2), 0)
            .with_precision(64)
            .value();
        let b = FBig::<mode::HalfEven, 2>::from_parts(IBig::from((1u64 << 62) + 1), -61)
            .with_precision(64)
            .value();
        assert!(a < b);
        let (pa, pb) = (a.powi(n.clone()), b.powi(n.clone()));
        assert!(pa <= pb, "HalfEven: {pa:?} > {pb:?}");

        let (ad, bd) = (a.with_rounding::<mode::Down>(), b.with_rounding::<mode::Down>());
        let (pad, pbd) = (ad.powi(n.clone()), bd.powi(n));
        assert!(pad <= pbd, "Down: {pad:?} > {pbd:?}");
    }
}
