use dashu_base::{Approximation::*, Sign};
use dashu_float::{round::Rounding::*, DBig, FBig};
use dashu_int::UBig;
use dashu_int::Word;

mod helper_macros;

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

/// `2^e` at precision `p` in base 2.
fn pow2(e: isize, p: usize) -> FBig<dashu_float::round::mode::HalfEven, 2> {
    FBig::<dashu_float::round::mode::HalfEven, 2>::from_repr(
        dashu_float::Repr::new(ibig!(1), e),
        dashu_float::Context::new(p),
    )
}

#[test]
fn test_exp_tiny_argument() {
    // An argument exponentially close to zero changes nothing at working precision. The
    // reduction quotient used to be taken from a division that aligned `x` with ln 2 digit for
    // digit: 2^(-2^26) already took tens of milliseconds and 2^(-2^40) ran out of memory.
    let p = 53;
    let one = pow2(0, p);
    let signed = |e: isize, sign: isize| {
        FBig::<dashu_float::round::mode::HalfEven, 2>::from_repr(
            dashu_float::Repr::new(
                dashu_int::IBig::from_parts(Sign::from(sign < 0), UBig::from(1u8)),
                e,
            ),
            dashu_float::Context::new(p),
        )
    };
    // The exponents are formed in `i64`; the ones beyond a 32-bit `isize` are skipped there.
    let tiny = [20u32, 26, 40, 61]
        .into_iter()
        .filter_map(|k| isize::try_from(-(1i64 << k)).ok())
        .collect::<Vec<_>>();
    for e in &tiny {
        for sign in [1isize, -1] {
            let x = signed(*e, sign);
            assert_eq!(x.clone().exp(), one);
            // exp_m1 keeps the argument itself
            assert_eq!(x.clone().exp_m1(), x);
        }
    }
    // and down to the end of the exponent range for both `exp` and `exp_m1`: 2^(isize::MIN + p − 1)
    // is the smallest number that keeps all its digits, and its square is not representable at all
    for e in [isize::MIN + 60, isize::MIN + 52, isize::MIN + 1] {
        for sign in [1isize, -1] {
            let x = signed(e, sign);
            assert_eq!(x.clone().exp(), one, "exp of 2^{e}");
            assert_eq!(x.clone().exp_m1(), x, "exp_m1 of 2^{e}");
        }
    }
}

#[test]
fn test_exp_m1_tiny_argument_rounding_modes() {
    use dashu_float::round::mode;
    use dashu_float::{Context, FpError, Repr};
    use dashu_int::IBig;

    // For tiny `x`, `exp_m1(x) = x + x²/2 + …` sits strictly above `x` for *both* signs of `x`,
    // with the residual below half of every gap next to `x`. Test all four precision tiers, all
    // six modes, both sides of the cutoff, astronomical exponents, and the bottom of the `isize`
    // exponent range.
    for p in [20usize, 50, 100, 500] {
        let exponents = [
            -(p as isize) - 1, // above the short-circuit cutoff (goes through Ziv)
            -(p as isize) - 3,
            -(p as isize) - 6,
        ]
        .into_iter()
        .chain(
            [20u32, 40, 62]
                .into_iter()
                .filter_map(|k| isize::try_from(-(1i64 << k)).ok()),
        )
        .chain([isize::MIN + p as isize + 7])
        .collect::<Vec<_>>();

        macro_rules! check {
            ($mode:ty, $pos_steps:expr, $neg_steps:expr) => {{
                let context = Context::<$mode>::new(p);
                for &e in &exponents {
                    let pos_x = Repr::<2>::new(IBig::ONE, e);
                    let pos_above =
                        Repr::<2>::new(IBig::from((UBig::ONE << (p - 1)) + UBig::ONE), e + 1 - p as isize);
                    let pos_want = if $pos_steps { &pos_above } else { &pos_x };
                    match context.exp_m1(&pos_x, None).unwrap() {
                        Inexact(ref v, _) => assert_eq!(
                            v.repr(),
                            pos_want,
                            "exp_m1(+2^{e}) at p={p} in {}",
                            stringify!($mode)
                        ),
                        other => panic!("exp_m1(+2^{e}) is exact: {other:?}"),
                    }

                    // For `-2^e`, stepping toward +∞ crosses the power-of-2 boundary (gap 2^(e-p)).
                    let neg_x = Repr::<2>::new(-IBig::ONE, e);
                    let neg_above = Repr::<2>::new(
                        -IBig::from((UBig::ONE << p) - UBig::ONE),
                        e - p as isize,
                    );
                    let neg_want = if $neg_steps { &neg_above } else { &neg_x };
                    match context.exp_m1(&neg_x, None).unwrap() {
                        Inexact(ref v, _) => assert_eq!(
                            v.repr(),
                            neg_want,
                            "exp_m1(-2^{e}) at p={p} in {}",
                            stringify!($mode)
                        ),
                        other => panic!("exp_m1(-2^{e}) is exact: {other:?}"),
                    }
                }
            }};
        }
        // `exp_m1(x) = x + δ` with `δ > 0`:
        //   Zero: x>0 stays, x<0 steps up (toward 0)
        //   Away: x>0 steps up (away from 0), x<0 stays
        //   Down: both stay
        //   Up:   both step up
        //   HalfEven / HalfAway: both stay
        check!(mode::Zero, false, true);
        check!(mode::Away, true, false);
        check!(mode::Down, false, false);
        check!(mode::Up, true, true);
        check!(mode::HalfEven, false, false);
        check!(mode::HalfAway, false, false);
    }

    // Bottom-of-range underflow: at `p = 53` and `x = ±2^(isize::MIN + 52)`, `x` itself fits,
    // while its 53-bit neighbor above needs exponent `isize::MIN` (for `+x`) or `isize::MIN - 1`
    // (for `-x`), both outside the representable exponent range.
    let p = 53usize;
    let pos_edge = Repr::<2>::new(IBig::ONE, isize::MIN + 52);
    let neg_edge = Repr::<2>::new(-IBig::ONE, isize::MIN + 52);
    assert_eq!(
        Context::<mode::Up>::new(p).exp_m1(&pos_edge, None),
        Err(FpError::Underflow(Sign::Positive))
    );
    assert_eq!(
        Context::<mode::Away>::new(p).exp_m1(&pos_edge, None),
        Err(FpError::Underflow(Sign::Positive))
    );
    assert_eq!(
        Context::<mode::Down>::new(p)
            .exp_m1(&pos_edge, None)
            .unwrap()
            .value()
            .repr(),
        &pos_edge
    );
    assert_eq!(
        Context::<mode::Zero>::new(p).exp_m1(&neg_edge, None),
        Err(FpError::Underflow(Sign::Negative))
    );
    assert_eq!(
        Context::<mode::Up>::new(p).exp_m1(&neg_edge, None),
        Err(FpError::Underflow(Sign::Negative))
    );
    assert_eq!(
        Context::<mode::Down>::new(p)
            .exp_m1(&neg_edge, None)
            .unwrap()
            .value()
            .repr(),
        &neg_edge
    );

    // Wide inputs (`d > p`): exact midpoint tie-breaking under nearest modes.
    // `x = +(2^53 + 1) * 2^-200` is the exact midpoint between `2^52 * 2^-147` (even) and
    // `(2^52 + 1) * 2^-147` (odd), while `exp_m1(x) > x` sits strictly above the midpoint.
    let pos_mid = Repr::<2>::new((IBig::ONE << 53) + IBig::ONE, -200);
    let pos_hi = Repr::<2>::new((IBig::ONE << 52) + IBig::ONE, -199);
    assert_eq!(
        Context::<mode::HalfEven>::new(53)
            .exp_m1(&pos_mid, None)
            .unwrap()
            .value()
            .repr(),
        &pos_hi
    );
    // For `-x`, `exp_m1(-x) > -x` sits strictly closer to zero than the midpoint, so both
    // `HalfEven` and `HalfAway` round toward zero (`-2^52 * 2^-199 = -2^-147`).
    let neg_mid = Repr::<2>::new(-((IBig::ONE << 53) + IBig::ONE), -200);
    let neg_toward_zero = Repr::<2>::new(-IBig::ONE, -147);
    assert_eq!(
        Context::<mode::HalfEven>::new(53)
            .exp_m1(&neg_mid, None)
            .unwrap()
            .value()
            .repr(),
        &neg_toward_zero
    );
    assert_eq!(
        Context::<mode::HalfAway>::new(53)
            .exp_m1(&neg_mid, None)
            .unwrap()
            .value()
            .repr(),
        &neg_toward_zero
    );

    // Wide input just *below* a midpoint where `x²/2` genuinely crosses the midpoint:
    // `x = (2^10 + 1)·2^-30 − 2^-120` has `|x| ≈ 2^-20 < 2^(-p-1)/4` at `p = 10`, yet `d = 101`
    // puts the distance to the midpoint (`2^-120`) far below `x²/2 ≈ 2^-41`. The cutoff uses
    // `max(p, d)` so this falls through to Ziv and rounds up rather than down.
    let cross_mid = Repr::<2>::new((((IBig::ONE << 10) + IBig::ONE) << 90) - IBig::ONE, -120);
    let cross_want = Repr::<2>::new((IBig::ONE << 9) + IBig::ONE, -29);
    assert_eq!(
        Context::<mode::HalfEven>::new(10)
            .exp_m1(&cross_mid, None)
            .unwrap()
            .value()
            .repr(),
        &cross_want
    );

    // Base 10 check at `p = 10` (`x = ±10^-100`):
    let pos10 = Repr::<10>::new(IBig::ONE, -100);
    let pos10_up = Repr::<10>::new(IBig::from(10u32).pow(9) + 1u8, -109);
    let neg10 = Repr::<10>::new(-IBig::ONE, -100);
    let neg10_up = Repr::<10>::new(-(IBig::from(10u32).pow(10) - 1u8), -110);
    assert_eq!(
        Context::<mode::Up>::new(10)
            .exp_m1(&pos10, None)
            .unwrap()
            .value()
            .repr(),
        &pos10_up
    );
    assert_eq!(
        Context::<mode::Zero>::new(10)
            .exp_m1(&neg10, None)
            .unwrap()
            .value()
            .repr(),
        &neg10_up
    );
}

#[test]
fn test_exp_tiny_argument_rounding_modes() {
    use dashu_float::round::mode;
    use dashu_float::{Context, Repr};
    use dashu_int::IBig;

    let p = 53usize;
    // the neighbors of 1 at 53 bits: 1 − 2^(-53) across the narrow gap, 1 + 2^(-52) above
    let repr = |mag: UBig, e: isize| Repr::<2>::new(IBig::from(mag), e);
    let one = Repr::<2>::one();
    let pred = repr((UBig::ONE << p) - UBig::ONE, -(p as isize));
    let succ = repr((UBig::ONE << (p - 1)) + UBig::ONE, -(p as isize) + 1);

    // exp(x) for an `x` with |x| ≤ 2^(-p-3) is 1 plus a residual that has the sign of `x` and is
    // far below half an ulp of 1, so each mode rounds it to 1 or to the neighbor of 1 the residual
    // points to. The exponents cover both sides of the short-circuit's cutoff at 2^(-p-5) and run
    // down toward the end of the range, where the Ziv loop alone could never resolve the residual:
    // its ball around 1 is symmetric, and no directed preimage of 1 or of a neighbor holds it.
    let exponents = [
        -(p as isize) - 3,
        -(p as isize) - 4,
        -(p as isize) - 5,
        -(p as isize) - 8,
        -(p as isize) - 20,
    ]
    .into_iter()
    // the larger ones are formed in `i64`; beyond a 32-bit `isize` they are skipped there
    .chain(
        [20u32, 40, 62]
            .into_iter()
            .filter_map(|k| isize::try_from(-(1i64 << k)).ok()),
    )
    .collect::<Vec<_>>();
    macro_rules! check {
        ($mode:ty, $pos:expr, $neg:expr) => {{
            let context = Context::<$mode>::new(p);
            for e in &exponents {
                for (sign, want) in [(Sign::Positive, &$pos), (Sign::Negative, &$neg)] {
                    let x = Repr::<2>::new(IBig::from_parts(sign, UBig::ONE), *e);
                    match context.exp(&x, None).unwrap() {
                        Inexact(ref v, _) => {
                            assert_eq!(v.repr(), want, "exp(2^{e}) in {}", stringify!($mode));
                        }
                        other => panic!("exp(2^{e}) in {} is exact: {other:?}", stringify!($mode)),
                    }
                }
            }
        }};
    }
    check!(mode::Zero, one, pred);
    check!(mode::Away, succ, one);
    check!(mode::Down, one, pred);
    check!(mode::Up, succ, one);
    check!(mode::HalfEven, one, one);
    check!(mode::HalfAway, one, one);

    // the same in base 10 at ten digits: 1 − 10^(-10), 1 + 10^(-9), and the arguments ±10^(-100)
    let one = Repr::<10>::one();
    let pred = Repr::<10>::new(IBig::from(10u32).pow(10) - 1u8, -10);
    let succ = Repr::<10>::new(IBig::from(10u32).pow(9) + 1u8, -9);
    for (sign, want) in [(Sign::Positive, &succ), (Sign::Negative, &one)] {
        let x = Repr::<10>::new(IBig::from_parts(sign, UBig::from(1u8)), -100);
        assert_eq!(
            Context::<mode::Up>::new(10)
                .exp(&x, None)
                .unwrap()
                .value()
                .repr(),
            want
        );
    }
    for (sign, want) in [(Sign::Positive, &one), (Sign::Negative, &pred)] {
        let x = Repr::<10>::new(IBig::from_parts(sign, UBig::from(1u8)), -100);
        assert_eq!(
            Context::<mode::Zero>::new(10)
                .exp(&x, None)
                .unwrap()
                .value()
                .repr(),
            want
        );
    }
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
