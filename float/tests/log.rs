use dashu_base::{Approximation::*, EstimatedLog2, Sign};
use dashu_float::round::mode;
use dashu_float::round::Rounding::*;
use dashu_float::{Context, DBig, FBig, FpError, Repr};
use dashu_int::{IBig, Word};

mod helpers;

#[test]
#[rustfmt::skip::macros(fbig)]
fn test_ln_binary() {
    assert_eq!(fbig!(1).ln(), fbig!(0));

    let inexact_cases = [
        (fbig!(0x3), fbig!(0x8p-3)),
        (fbig!(0x0003), fbig!(0x8c9fp-15)),
        (fbig!(0x0000000000000003), fbig!(0x8c9f53d5681854bbp-63)),
        (
            fbig!(0x3).with_precision(200).unwrap(),
            fbig!(0x8c9f53d5681854bb520cc6aa829dbe5adf0a216cdbf046f81ep-199),
        ),
        (fbig!(0x3000), fbig!(0x96a9p-12)),
        (fbig!(0x3000000000000000), fbig!(0xaabff116fff344b6p-58)),
        (fbig!(0xf), fbig!(0xap-2)),
        (fbig!(0xffff), fbig!(0xb172p-12)),
        (fbig!(0xffffp-16), fbig!(-0x1p-16)),
        (fbig!(0xffffp-32), fbig!(-0xb172p-12)),
        (fbig!(0xffffffffffffffff), fbig!(0xb17217f7d1cf79abp-58)),
        (fbig!(0xffff000000000000p-64), fbig!(-0x800040002aaacaaap-79)),
        (fbig!(0xffff000000000000p-128), fbig!(-0xb1721bf7d3cf7b01p-58)),
        (fbig!(0xffffffffffffffffp-64), fbig!(-0x1p-64)),
        (fbig!(0xf0f0f0f0f0f0f0f0), fbig!(0xb134039651acb45fp-58)),
        (fbig!(0xf0f0f0f0f0f0f0f0p-64), fbig!(-0xf85186008b15331bp-68)),
        (fbig!(0xf0f0f0f0f0f0f0f0p-128), fbig!(-0xb1b02c5951f23ef8p-58)),
        (
            fbig!(0xf0f0f0f0f0f0f0f0f0f0f0f0f0f0f0f0p-128),
            fbig!(-0xf85186008b15330be64b8b775997899dp-132),
        ),
    ];
    for (x, ln) in &inexact_cases {
        assert_eq!(x.ln(), *ln);
        if let Ok(Inexact(v, e)) = x.context().ln(x.repr(), None) {
            assert_eq!(v, *ln);
            assert_eq!(e, NoOp);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
fn test_ln_decimal() {
    assert_eq!(dbig!(1).ln(), dbig!(0));

    let inexact_cases = [
        (dbig!(3), dbig!(1), NoOp),
        (dbig!(0003), dbig!(1099e-3), AddOne),
        (dbig!(0000000000000003), dbig!(1098612288668110e-15), AddOne),
        (
            dbig!(3).with_precision(60).unwrap(),
            dbig!(109861228866810969139524523692252570464749055782274945173469e-59),
            NoOp,
        ),
        (dbig!(3000), dbig!(8006e-3), NoOp),
        (dbig!(3000000000000000), dbig!(3563738868357879e-14), NoOp),
        (dbig!(9), dbig!(2), NoOp),
        (dbig!(9999), dbig!(9210e-3), NoOp),
        (dbig!(9999e-4), dbig!(-1e-4), NoOp),
        (dbig!(9999e-8), dbig!(-9210e-3), NoOp),
        (dbig!(9999999999999999), dbig!(3684136148790473e-14), NoOp),
        (dbig!(9999000000000000e-16), dbig!(-1000050003333583e-19), NoOp),
        (dbig!(9999000000000000e-32), dbig!(-3684146149290506e-14), NoOp),
        (dbig!(9999999999999999e-16), dbig!(-1e-16), NoOp),
        (dbig!(9090909090909090), dbig!(3674605130810041e-14), AddOne),
        (dbig!(9090909090909090e-16), dbig!(-9531017980432496e-17), NoOp),
        (dbig!(9090909090909090e-32), dbig!(-3693667166770906e-14), SubOne),
        (
            dbig!(90909090909090909090909090909090e-32),
            dbig!(-95310179804324860043952123280775e-33),
            NoOp,
        ),
    ];
    for (x, ln, rnd) in &inexact_cases {
        assert_eq!(x.ln(), *ln);
        if let Ok(Inexact(v, e)) = x.context().ln(x.repr(), None) {
            assert_eq!(v, *ln);
            assert_eq!(e, *rnd);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
#[should_panic]
fn test_ln_unlimited_precision() {
    let _ = dbig!(2).with_precision(0).unwrap().ln();
}

#[test]
#[should_panic]
fn test_ln_inf() {
    let _ = DBig::INFINITY.ln();
}

#[test]
#[rustfmt::skip::macros(fbig)]
fn test_ln_1p_binary() {
    assert_eq!(fbig!(0).ln_1p(), fbig!(0));

    let inexact_cases = [
        (fbig!(0x1), fbig!(0xbp-4)),
        (fbig!(0x0001), fbig!(0xb172p-16)),
        (fbig!(0x0000000000000001), fbig!(0xb17217f7d1cf79abp-64)),
        (
            fbig!(1).with_precision(200).unwrap(),
            fbig!(0xb17217f7d1cf79abc9e3b39803f2f6af40f343267298b62d8ap-200),
        ),
        (fbig!(-0xfp-4), fbig!(-0xbp-2)),
        (fbig!(-0xffffp-16), fbig!(-0xb172p-12)),
        (fbig!(-0xffffffffffffffffp-64), fbig!(-0xb17217f7d1cf79abp-58)),
        (fbig!(0x12p-8), fbig!(0x8bp-11)),
        (fbig!(0x1234p-16), fbig!(0x8caep-19)),
        (fbig!(0x123456789p-36), fbig!(0x8cb0c4597p-39)),
        (
            fbig!(0x123456789012345678901234567890123456789p-156),
            fbig!(0x8cb0c45979137478e2c15022d0ec8a3bc2bd96fp-159),
        ),
        (fbig!(-0x12p-8), fbig!(-0x95p-11)),
        (fbig!(-0x1234p-16), fbig!(-0x970fp-19)),
        (fbig!(-0x123456789p-36), fbig!(-0x9712b5164p-39)),
        (
            fbig!(-0x123456789012345678901234567890123456789p-156),
            fbig!(-0x9712b51649e8249cb09abdb00a6a0fa1977d537p-159),
        ),
    ];
    for (x, ln) in &inexact_cases {
        assert_eq!(x.ln_1p(), *ln);
        if let Ok(Inexact(v, e)) = x.context().ln_1p(x.repr(), None) {
            assert_eq!(v, *ln);
            assert_eq!(e, NoOp);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
fn test_ln_1p_decimal() {
    assert_eq!(dbig!(0).ln_1p(), dbig!(0));

    let inexact_cases = [
        (dbig!(1), dbig!(7e-1), AddOne),
        (dbig!(0001), dbig!(6931e-4), NoOp),
        (dbig!(0000000000000001), dbig!(6931471805599453e-16), NoOp),
        (
            dbig!(1).with_precision(60).unwrap(),
            dbig!(693147180559945309417232121458176568075500134360255254120680e-60),
            NoOp,
        ),
        (dbig!(-9e-1), dbig!(-2), NoOp),
        (dbig!(-9999e-4), dbig!(-9210e-3), NoOp),
        (dbig!(-9999999999999999e-16), dbig!(-3684136148790473e-14), NoOp),
        (dbig!(98e-3), dbig!(93e-3), NoOp),
        (dbig!(9876e-5), dbig!(9418e-5), NoOp),
        (dbig!(987654321e-10), dbig!(941872151e-10), AddOne),
        (
            dbig!(987654321098765432109876543210987654321e-40),
            dbig!(941872150698134322883564967798628924618e-40),
            NoOp,
        ),
        (dbig!(-98e-3), dbig!(-10e-2), NoOp),
        (dbig!(-9876e-5), dbig!(-1040e-4), SubOne),
        (dbig!(-987654321e-10), dbig!(-103989714e-9), SubOne),
        (
            dbig!(-987654321098765432109876543210987654321e-40),
            dbig!(-103989713536376403613468637446294968790e-39),
            SubOne,
        ),
    ];
    for (x, ln, rnd) in &inexact_cases {
        assert_eq!(x.ln_1p(), *ln);
        if let Ok(Inexact(v, e)) = x.context().ln_1p(x.repr(), None) {
            assert_eq!(v, *ln);
            assert_eq!(e, *rnd);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
#[should_panic]
fn test_ln_1p_unlimited_precision() {
    let _ = dbig!(2).with_precision(0).unwrap().ln_1p();
}

#[test]
#[should_panic]
fn test_ln_1p_inf() {
    let _ = DBig::INFINITY.ln_1p();
}

#[test]
fn test_ln_with_rounding() {
    use dashu_base::Abs;
    use dashu_float::round::{mode::*, ErrorBounds, Round};

    fn test_ln_with_error<R: Round, OpR: ErrorBounds, const B: Word>(
        base: &FBig<R, B>,
        target: &FBig<R, B>,
        atol: &FBig<R, B>,
    ) {
        let result = base.clone().with_rounding::<OpR>().ln();
        let result_err = (result.with_rounding::<R>() - target).abs();
        assert!(result_err <= *atol, "ln({}), err: {} (>{})", base, result_err, atol);
    }

    let binary_cases = [
        // base, target result
        (fbig!(0x0010), fbig!(0xb172p - 14)),
        (fbig!(0x001f), fbig!(0xdbc6p - 14)),
        (fbig!(0x1234), fbig!(0x8726p - 12)),
        (fbig!(0x1abc), fbig!(0x8d4cp - 12)),
    ];

    for (base, target) in binary_cases {
        test_ln_with_error::<_, Zero, 2>(&base, &target, &target.ulp());
        test_ln_with_error::<_, Up, 2>(&base, &target, &target.ulp());
        test_ln_with_error::<_, Down, 2>(&base, &target, &target.ulp());
        test_ln_with_error::<_, HalfAway, 2>(&base, &target, &target.ulp());
        test_ln_with_error::<_, HalfEven, 2>(&base, &target, &target.ulp());
    }
}

#[test]
#[rustfmt::skip::macros(fbig)]
fn test_log2_fbig() {
    let test_cases = [
        (fbig!(0x3), 1.584962500721156),
        (fbig!(0x55p-4), 2.4093909361377017),
        (fbig!(-0x1234567890123456789p-123), -50.81378119141385),
        (fbig!(0x1) << 16, 16.0),
        (fbig!(0x1) << 32, 32.0),
        (fbig!(0x1) << 64, 64.0),
        (fbig!(0x1) << 128, 128.0),
        (fbig!(0xffffffff), 31.999999999664098),
        (fbig!(0xffffffffffffffffffffffffffffffff), 128.0),
        (fbig!(0xffffffff) << 96, 127.999999999664),
    ];

    const ERR_BOUND: f64 = 1. / 256.;
    for (n, log2) in test_cases {
        let (lb, ub) = n.log2_bounds();
        let (lb, ub) = (lb as f64, ub as f64);
        assert!(lb <= log2 && (log2 - lb) / log2 < ERR_BOUND);
        assert!(ub >= log2 && (ub - log2) / log2 < ERR_BOUND);
    }
}

// The exponent used to be converted to f32 before it was multiplied by log2(base). Above 2^24
// that conversion is itself off by whole units, so the "upper bound" could land below the
// true logarithm (971397245e16777285 got 55732964 for a log2 of 55732964.25).
#[test]
fn test_log2_bounds_large_exponent() {
    use dashu_base::BitTest;
    use dashu_int::IBig;

    // the reported case: floor(log2(971397245 * 10^16777285)) = 55732964 (the fraction is
    // about 0.2529), and its neighbor, whose floor is 55732960 (fraction about 0.9310)
    for (exp, floor_log2) in [(16_777_285isize, 55732964f64), (16_777_284, 55732960f64)] {
        for sig in [971397245, -971397245] {
            let (lb, ub) = DBig::from_parts(IBig::from(sig), exp).log2_bounds();
            assert!((lb as f64) < floor_log2 + 1.0, "exponent {exp}: lower {lb}");
            assert!((ub as f64) > floor_log2, "exponent {exp}: upper {ub}");
            // the width of the bounds relies on the ulp-tight log2(10) of the std routines
            #[cfg(feature = "std")]
            assert!(ub - lb <= 64.0);
        }
    }
    // a moderately large exponent, against the exact bit length of the integer
    for exp in [99_999usize, 100_000, 1_000_000] {
        let floor_log2 = (ubig!(971397245) * ubig!(10).pow(exp)).bit_len() - 1;
        let (lb, ub) = DBig::from_parts(ibig!(971397245), exp as isize).log2_bounds();
        assert!((lb as f64) < (floor_log2 + 1) as f64, "exponent {exp}: lower {lb}");
        assert!((ub as f64) > floor_log2 as f64, "exponent {exp}: upper {ub}");
    }

    // any exponent: check against log2(sig) + exp * log2(base) evaluated in f64, whose error
    // (about 1e-15 relative) is far below the resolution of the f32 bounds
    fn check<const B: dashu_int::Word>(sig: i64, exp: isize) {
        let x = dashu_float::FBig::<dashu_float::round::mode::Zero, B>::from_parts(sig.into(), exp);
        let (lb, ub) = x.log2_bounds();
        let log2 = (sig.unsigned_abs() as f64).log2() + exp as f64 * (B as f64).log2();
        let slack = log2.abs() * 1e-14;
        assert!(lb as f64 <= log2 + slack, "{sig} * {B}^{exp}: lower {lb} > {log2}");
        assert!(ub as f64 >= log2 - slack, "{sig} * {B}^{exp}: upper {ub} < {log2}");
        // tight: within a few f32 ulps of the true value (the ulp-tight bounds of the base's
        // logarithm only exist with the std float routines; the no-std fixed-point bounds are
        // 1/256 wide and the exponent multiplies that width)
        #[cfg(feature = "std")]
        assert!((ub as f64 - lb as f64) <= 1e-2 + log2.abs() * 1e-6, "{sig} * {B}^{exp}");
    }
    // exponents stay within the intersection of the target `isize` ranges (see the
    // pointer-width portability note in AGENTS.md)
    for exp in [
        0isize,
        1,
        1000,
        16_777_217,
        16_777_285,
        (1 << 25) + 1,
        isize::MAX - 1,
    ] {
        for sign in [1, -1] {
            for sig in [1, 3, 971397245, i64::MAX] {
                check::<10>(sig, sign * exp);
                check::<2>(sig, sign * exp);
                check::<3>(sig, sign * exp);
                check::<16>(sig, sign * exp);
                check::<36>(sig, sign * exp);
            }
        }
    }
    assert_eq!(DBig::ZERO.log2_bounds(), (f32::NEG_INFINITY, f32::NEG_INFINITY));
}

// The logarithm of an infinity (taken on the magnitude) is +inf. It shares the zero
// significand of a zero, whose logarithm is -inf, and used to get that answer.
#[test]
fn test_log2_of_infinity() {
    type FBin = FBig;
    for inf in [FBin::INFINITY, FBin::NEG_INFINITY] {
        assert_eq!(inf.log2_bounds(), (f32::INFINITY, f32::INFINITY));
        assert_eq!(inf.log2_est(), f32::INFINITY);
        assert_eq!(inf.repr().log2_bounds(), (f32::INFINITY, f32::INFINITY));
        assert_eq!(inf.repr().log2_est(), f32::INFINITY);
    }
    for inf in [DBig::INFINITY, DBig::NEG_INFINITY] {
        assert_eq!(inf.log2_bounds(), (f32::INFINITY, f32::INFINITY));
        assert_eq!(inf.log2_est(), f32::INFINITY);
    }
    // every finite value stays below it, and the zeros keep -inf
    let big = FBin::from_parts(1.into(), isize::MAX - 1);
    assert!(big.log2_bounds().1 < f32::INFINITY);
    for zero in [FBin::ZERO, -FBin::ZERO] {
        assert_eq!(zero.log2_bounds(), (f32::NEG_INFINITY, f32::NEG_INFINITY));
        assert_eq!(zero.log2_est(), f32::NEG_INFINITY);
    }
}

// ---- regression tests moved from float/src/log.rs ----

#[test]
fn test_log10_domain() {
    let ctx = Context::<mode::HalfEven>::new(53);
    // log10(±0) = -inf (a value, not an error)
    let r = ctx.log10::<2>(&Repr::<2>::zero(), None).unwrap().value();
    assert!(r.repr().is_infinite());
    assert_eq!(r.repr().sign(), Sign::Negative);
    // log10(negative) is out of domain
    assert!(matches!(
        ctx.log10::<2>(&fbig!(-1).into_repr(), None),
        Err(FpError::OutOfDomain)
    ));
    // an infinite input is rejected
    assert!(matches!(ctx.log10::<2>(&Repr::infinity(), None), Err(FpError::InfiniteInput)));
}

#[test]
fn test_log10_exact_power_of_ten() {
    // log10(10^k) = k exactly under every rounding mode. Regression for the directed-rounding
    // defect the power-of-ten shortcut exists for: rounding ln(x) and ln(10) each toward the
    // mode and dividing once does not bound the quotient, so previously log10(10^-159) under
    // `Up` returned -159 + 1 ulp.
    let p = 53;
    for k in [0isize, 1, -1, 5, -159, 1000, -1000] {
        let x = Repr::<10>::new(ibig!(1), k); // 10^k (base 10: significand 1)
        let r_down = Context::<mode::Down>::new(p)
            .log10::<10>(&x, None)
            .unwrap()
            .value();
        let r_up = Context::<mode::Up>::new(p)
            .log10::<10>(&x, None)
            .unwrap()
            .value();
        let r_zero = Context::<mode::Zero>::new(p)
            .log10::<10>(&x, None)
            .unwrap()
            .value();
        let r_he = Context::<mode::HalfEven>::new(p)
            .log10::<10>(&x, None)
            .unwrap()
            .value();
        assert_eq!(r_down.repr(), r_he.repr(), "Down != HalfEven for log10(10^{k})");
        assert_eq!(r_up.repr(), r_he.repr(), "Up != HalfEven for log10(10^{k})");
        assert_eq!(r_zero.repr(), r_he.repr(), "Zero != HalfEven for log10(10^{k})");
        assert_eq!(r_he.to_int().value(), IBig::from(k), "value for log10(10^{k})");
    }
}

#[test]
fn test_log10_exact_power_of_ten_binary_base() {
    // In base 2, 10^k is a float only via a 5^k-significand (e.g. 100 = 25·2^2); the
    // valuation-based shortcut must still detect the exact log10.
    let p = 53;
    for (sig, e, want) in [(25i32, 2isize, 2i64), (5, 1, 1), (125, 3, 3), (50, 1, 2)] {
        // 50·2^1 = 100 = 10^2 too (a non-normalized significand)
        let x = Repr::<2>::new(IBig::from(sig), e);
        let r_down = Context::<mode::Down>::new(p)
            .log10::<2>(&x, None)
            .unwrap()
            .value();
        let r_up = Context::<mode::Up>::new(p)
            .log10::<2>(&x, None)
            .unwrap()
            .value();
        let r_zero = Context::<mode::Zero>::new(p)
            .log10::<2>(&x, None)
            .unwrap()
            .value();
        let r_he = Context::<mode::HalfEven>::new(p)
            .log10::<2>(&x, None)
            .unwrap()
            .value();
        assert_eq!(r_down.to_int().value(), IBig::from(want), "log10({sig}·2^{e}) Down");
        assert_eq!(r_up.to_int().value(), IBig::from(want), "log10({sig}·2^{e}) Up");
        assert_eq!(r_zero.to_int().value(), IBig::from(want), "log10({sig}·2^{e}) Zero");
        assert_eq!(r_he.to_int().value(), IBig::from(want), "log10({sig}·2^{e}) HalfEven");
    }
}

#[test]
fn test_log10_fbig_convenience() {
    // FBig::log10 convenience layer: exact powers of ten in both bases.
    let x = FBig::<mode::HalfEven, 10>::from_repr(dbig!(1000).into_repr(), Context::new(50));
    assert_eq!(x.log10(), FBig::<mode::HalfEven, 10>::from(3u8));
    // base-2 float 100 = 25·2^2
    let x = FBig::<mode::HalfEven, 2>::from_repr(Repr::new(ibig!(25), 2), Context::new(50));
    assert_eq!(x.log10(), FBig::<mode::HalfEven, 2>::from(2u8));
}

#[test]
fn test_ln_zero_is_neg_infinity() {
    let ctx = Context::<mode::HalfEven>::new(53);
    let r = ctx.ln::<2>(&Repr::<2>::zero(), None).unwrap().value();
    assert!(r.repr().is_infinite());
    assert_eq!(r.repr().sign(), Sign::Negative);
}

#[test]
fn test_log2_domain() {
    let ctx = Context::<mode::HalfEven>::new(53);
    // log2(±0) = -inf (a value, not an error)
    let r = ctx.log2::<2>(&Repr::<2>::zero(), None).unwrap().value();
    assert!(r.repr().is_infinite());
    assert_eq!(r.repr().sign(), Sign::Negative);
    // log2(negative) is out of domain
    assert!(matches!(ctx.log2::<2>(&fbig!(-1).into_repr(), None), Err(FpError::OutOfDomain)));
    // an infinite input is rejected
    assert!(matches!(ctx.log2::<2>(&Repr::infinity(), None), Err(FpError::InfiniteInput)));
}

#[test]
fn test_log2_exact_power_of_two() {
    // log2(2^k) = k exactly under every rounding mode. Regression for the directed-rounding
    // defect: rounding ln(x) and ln(2) each toward the mode and dividing once does not bound
    // the quotient, so previously log2(2^-159) under `Up` returned -159 + 1 ulp.
    let p = 53;
    for k in [0isize, 1, -1, 5, 159, -159, 1000, -1000] {
        let x = Repr::<2>::new(ibig!(1), k); // 2^k
        let r_down = Context::<mode::Down>::new(p)
            .log2::<2>(&x, None)
            .unwrap()
            .value();
        let r_up = Context::<mode::Up>::new(p)
            .log2::<2>(&x, None)
            .unwrap()
            .value();
        let r_zero = Context::<mode::Zero>::new(p)
            .log2::<2>(&x, None)
            .unwrap()
            .value();
        let r_he = Context::<mode::HalfEven>::new(p)
            .log2::<2>(&x, None)
            .unwrap()
            .value();
        // Every directed mode produces the identical value — no mode-dependent ulp.
        assert_eq!(r_down.repr(), r_he.repr(), "Down != HalfEven for log2(2^{k})");
        assert_eq!(r_up.repr(), r_he.repr(), "Up != HalfEven for log2(2^{k})");
        assert_eq!(r_zero.repr(), r_he.repr(), "Zero != HalfEven for log2(2^{k})");
        // And that value is exactly k.
        assert_eq!(r_he.to_int().value(), IBig::from(k), "value for log2(2^{k})");
    }
}

#[test]
fn test_log2_exact_power_of_two_decimal_base() {
    // In a non-power-of-two base the shortcut still fires when the exponent is zero: a
    // significand that is itself a power of two makes x = 2^m exactly.
    let p = 53;
    for (sig, want) in [(8i32, 3isize), (1024, 10), (2, 1), (32, 5)] {
        let x = Repr::<10>::new(IBig::from(sig), 0);
        let r_down = Context::<mode::Down>::new(p)
            .log2::<10>(&x, None)
            .unwrap()
            .value();
        let r_up = Context::<mode::Up>::new(p)
            .log2::<10>(&x, None)
            .unwrap()
            .value();
        let r_he = Context::<mode::HalfEven>::new(p)
            .log2::<10>(&x, None)
            .unwrap()
            .value();
        assert_eq!(r_down.repr(), r_he.repr(), "Down != HalfEven for log2({sig}) base 10");
        assert_eq!(r_up.repr(), r_he.repr(), "Up != HalfEven for log2({sig}) base 10");
        assert_eq!(r_he.to_int().value(), IBig::from(want), "value for log2({sig}) base 10");
    }
}

/// Regression (issue #103): `ln` of a huge-exponent argument must reduce as
/// `ln(m) + k·ln(B)` — the reduction may never materialize a power of the exponent *gap*
/// (`ln(1e1000000000)` previously ballooned to gigabytes of integer and never returned).
#[test]
fn ln_huge_exponent_arguments() {
    let ctx = Context::<mode::HalfEven>::new(34);
    // ln(10^1000000000) = 10^9·ln(10), correctly rounded to 34 digits
    let x = Repr::<10>::new(IBig::ONE, 1_000_000_000);
    let r = ctx.ln::<10>(&x, None).unwrap().value();
    assert_eq!(r.to_string(), "2302585092.994045684017991454684364");
    // ln(10^-1000000000) = −ln(10^1000000000) — the s<0 path (double work precision)
    let x = Repr::<10>::new(IBig::ONE, -1_000_000_000);
    let r = ctx.ln::<10>(&x, None).unwrap().value();
    assert_eq!(r.to_string(), "-2302585092.994045684017991454684364");
    // a mid-size exponent on the same path (the previously-working regime)
    let x = Repr::<10>::new(IBig::ONE, 1_000_000);
    let r = ctx.ln::<10>(&x, None).unwrap().value();
    assert_eq!(r.to_string(), "2302585.092994045684017991454684364");
}

// ln(1), log2(1), log10(1) and ln_1p(±0) are exact; like every result they carry the
// context's precision (they used to be the precision-0 `FBig::ZERO`, so `ln(1).sin()`
// panicked for want of a precision).
#[test]
fn test_exact_zero_keeps_precision() {
    let ctx = Context::<mode::HalfEven>::new(53);
    let one = Repr::<2>::new(ibig!(1), 0);
    let results = [
        ctx.ln::<2>(&one, None).unwrap(),                      // ln(1) = +0
        ctx.log2::<2>(&one, None).unwrap(),                    // log2(1) = +0
        ctx.log10::<2>(&one, None).unwrap(),                   // log10(1) = +0
        ctx.ln_1p::<2>(&Repr::<2>::zero(), None).unwrap(),     // ln_1p(+0) = +0
        ctx.ln_1p::<2>(&Repr::<2>::neg_zero(), None).unwrap(), // ln_1p(-0) = -0
    ];
    let names = ["ln(1)", "log2(1)", "log10(1)", "ln_1p(+0)", "ln_1p(-0)"];
    for (name, result) in names.iter().zip(results) {
        assert!(matches!(result, Exact(_)), "{name} should be exact");
        let result = result.value();
        assert!(result.repr().significand().is_zero(), "{name}");
        assert_eq!(result.precision(), 53, "{name} lost the context precision");
    }
    let pos = ctx.ln_1p::<2>(&Repr::<2>::zero(), None).unwrap().value();
    let neg = ctx
        .ln_1p::<2>(&Repr::<2>::neg_zero(), None)
        .unwrap()
        .value();
    assert!(pos.repr().is_pos_zero() && neg.repr().is_neg_zero());

    // an unlimited precision is kept
    let unlimited = Context::<mode::HalfEven>::new(0);
    assert_eq!(unlimited.ln::<2>(&one, None).unwrap().value().precision(), 0);
}

// Fixed directed anchors (formerly an oracle sweep) for `log2` just below a power of two:
// `log2(f64::MAX)` at precision p under Down and Up, as `(p, down_sig, down_exp, up_sig, up_exp)`.
#[test]
fn test_log2_just_below_power_of_two_directed() {
    let x = FBig::<mode::HalfEven, 2>::try_from(f64::MAX).unwrap();
    let cases: [(usize, &str, isize, &str, isize); 4] = [
        (24, "16777215", -14, "8388608", -13),
        (40, "1099511627775", -30, "549755813888", -29),
        (53, "9007199254740991", -43, "4503599627370496", -42),
        (64, "18446744073709551613", -54, "18446744073709551614", -54),
    ];
    for (p, down_sig, down_exp, up_sig, up_exp) in cases {
        let want_down = Repr::<2>::new(IBig::from_str_radix(down_sig, 10).unwrap(), down_exp);
        let want_up = Repr::<2>::new(IBig::from_str_radix(up_sig, 10).unwrap(), up_exp);
        let got_down = Context::<mode::Down>::new(p)
            .log2::<2>(x.repr(), None)
            .unwrap()
            .value();
        let got_up = Context::<mode::Up>::new(p)
            .log2::<2>(x.repr(), None)
            .unwrap()
            .value();
        assert_eq!(got_down.repr(), &want_down, "p={p} Down");
        assert_eq!(got_up.repr(), &want_up, "p={p} Up");
        assert!(got_up.repr() >= got_down.repr(), "p={p} Up < Down");
    }
}

// Fixed directed anchors for `log2` in the unit binade: x = 1 ± 2^-(p-2) at each required
// precision, under Down and Up. These exercise the `s = -1` cancellation near 1 that the
// former `log2_ball_matches_oracle` sweep covered.
#[test]
fn test_log2_directed_near_one_fixed_anchor() {
    // (p, plus (1 + 2^-(p-2)) vs minus, Down (sig, exp), Up (sig, exp)), base 2.
    let cases: [(usize, bool, &str, isize, &str, isize); 8] = [
        (20, true, "378193", -36, "756387", -37),
        (20, false, "-378195", -36, "-756389", -37),
        (
            50,
            true,
            "406082553034799",
            -96,
            "812165106069599",
            -97,
        ),
        (
            50,
            false,
            "-406082553034801",
            -96,
            "-812165106069601",
            -97,
        ),
        (
            100,
            true,
            "914416617264592211221101407493",
            -197,
            "457208308632296105610550703747",
            -196,
        ),
        (
            100,
            false,
            "-914416617264592211221101407497",
            -197,
            "-114302077158074026402637675937",
            -194,
        ),
        (
            500,
            true,
            "1180626099226068294854920739864041482104196632025133124524308286039519453336907085519424726867312121494861743422360772914351816163060286413921551294201",
            -996,
            "2361252198452136589709841479728082964208393264050266249048616572079038906673814171038849453734624242989723486844721545828703632326120572827843102588403",
            -997,
        ),
        (
            500,
            false,
            "-1180626099226068294854920739864041482104196632025133124524308286039519453336907085519424726867312121494861743422360772914351816163060286413921551294203",
            -996,
            "-2361252198452136589709841479728082964208393264050266249048616572079038906673814171038849453734624242989723486844721545828703632326120572827843102588405",
            -997,
        ),
    ];
    for (p, plus, down_sig, down_exp, up_sig, up_exp) in cases {
        let k = p - 2;
        let sig = IBig::ONE << k;
        let x = if plus {
            Repr::<2>::new(sig + IBig::ONE, -(k as isize))
        } else {
            Repr::<2>::new(sig - IBig::ONE, -(k as isize))
        };
        let down = Context::<mode::Down>::new(p)
            .log2::<2>(&x, None)
            .unwrap()
            .value();
        let up = Context::<mode::Up>::new(p)
            .log2::<2>(&x, None)
            .unwrap()
            .value();
        let want_down = Repr::<2>::new(IBig::from_str_radix(down_sig, 10).unwrap(), down_exp);
        let want_up = Repr::<2>::new(IBig::from_str_radix(up_sig, 10).unwrap(), up_exp);
        assert_eq!(down.repr(), &want_down, "log2 near 1 Down p={p} plus={plus}");
        assert_eq!(up.repr(), &want_up, "log2 near 1 Up p={p} plus={plus}");
        assert!(up.repr() >= down.repr(), "Up < Down p={p}");
    }
}

// Fixed directed anchors for `ln` in the unit binade (formerly `ln_directed_near_one`):
// x = 3/2 and x = 1 + 2^-23 at p = 24, under Down and Up.
#[test]
fn test_ln_directed_near_one_fixed_anchor() {
    let cases: [(Repr<2>, &str, isize, &str, isize); 2] = [
        (Repr::<2>::new(ibig!(3), -1), "13605151", -25, "13605152", -25),
        (
            Repr::<2>::new(IBig::from((1u64 << 23) + 1), -23),
            "16777215",
            -47,
            "8388608",
            -46,
        ),
    ];
    for (x, down_sig, down_exp, up_sig, up_exp) in cases {
        let want_down = Repr::<2>::new(IBig::from_str_radix(down_sig, 10).unwrap(), down_exp);
        let want_up = Repr::<2>::new(IBig::from_str_radix(up_sig, 10).unwrap(), up_exp);
        let got_down = Context::<mode::Down>::new(24)
            .ln::<2>(&x, None)
            .unwrap()
            .value();
        let got_up = Context::<mode::Up>::new(24)
            .ln::<2>(&x, None)
            .unwrap()
            .value();
        assert_eq!(got_down.repr(), &want_down, "ln({x:?}) Down");
        assert_eq!(got_up.repr(), &want_up, "ln({x:?}) Up");
        assert!(got_up.repr() >= got_down.repr(), "Up < Down");
    }
}

// Fixed directed rows for huge-exponent `ln` (formerly an oracle sweep): ln(10^-10^9) at
// precision 34 in base 10.
#[test]
fn test_ln_huge_exponent_directed_fixed_anchor() {
    let x = Repr::<10>::new(IBig::ONE, -1_000_000_000);
    let want_even = Repr::<10>::new(
        IBig::from_str_radix("-2302585092994045684017991454684364", 10).unwrap(),
        -24,
    );
    let want_down = Repr::<10>::new(
        IBig::from_str_radix("-2302585092994045684017991454684365", 10).unwrap(),
        -24,
    );
    let want_up = Repr::<10>::new(
        IBig::from_str_radix("-2302585092994045684017991454684364", 10).unwrap(),
        -24,
    );
    let ctx = Context::<mode::HalfEven>::new(34);
    assert_eq!(ctx.ln::<10>(&x, None).unwrap().value().repr(), &want_even);
    let down = Context::<mode::Down>::new(34)
        .ln::<10>(&x, None)
        .unwrap()
        .value();
    let up = Context::<mode::Up>::new(34)
        .ln::<10>(&x, None)
        .unwrap()
        .value();
    assert_eq!(down.repr(), &want_down);
    assert_eq!(up.repr(), &want_up);
    assert!(up.repr() >= down.repr());
}

// Base-2 huge-exponent `ln` at the four required precision settings, under every rounding
// mode: `ln(2^k) = k·ln 2`, and for a power-of-two `k` scaling by `k` is an exact binary
// exponent shift, so the rounded result must equal the scaled `ln(2)` exactly. Negation
// swaps the directed modes for the negative exponent (`-2^20 ln 2`), hence the second mode
// argument.
#[test]
fn test_ln_huge_exponent_base2_scaling_identity() {
    let two = Repr::<2>::new(ibig!(2), 0);
    for p in [20usize, 50, 100, 500] {
        macro_rules! check {
            ($mode:ty, $neg_mode:ty) => {{
                let ctx = Context::<$mode>::new(p);
                let ln2 = ctx.ln::<2>(&two, None).unwrap().value();
                let (sig, exp) = (ln2.repr().significand().clone(), ln2.repr().exponent());
                // ln(2^(2^30)) = 2^30 · ln 2
                let x = Repr::<2>::new(IBig::ONE, 1isize << 30);
                let got = ctx.ln::<2>(&x, None).unwrap().value();
                let want = Repr::<2>::new(sig, exp + 30);
                assert_eq!(got.repr(), &want, "{} ln(2^(2^30)) p={p}", stringify!($mode));
                // ln(2^(-2^20)) = -2^20 · ln 2
                let neg_ctx = Context::<$neg_mode>::new(p);
                let ln2_neg = neg_ctx.ln::<2>(&two, None).unwrap().value();
                let x = Repr::<2>::new(IBig::ONE, -(1isize << 20));
                let got = ctx.ln::<2>(&x, None).unwrap().value();
                let want = Repr::<2>::new(
                    -ln2_neg.repr().significand().clone(),
                    ln2_neg.repr().exponent() + 20,
                );
                assert_eq!(got.repr(), &want, "{} ln(2^(-2^20)) p={p}", stringify!($mode));
            }};
        }
        check!(mode::HalfEven, mode::HalfEven);
        check!(mode::Down, mode::Up);
        check!(mode::Up, mode::Down);
        check!(mode::Zero, mode::Zero);
    }
}

// Fixed log10 anchors at the four required precision settings: log10(2) in base 10,
// rounded to nearest-even from the independent high-precision value.
#[test]
fn test_log10_fixed_anchor() {
    let cases: [(usize, &str, isize); 4] = [
        (20, "30102999566398119521", -20),
        (
            50,
            "30102999566398119521373889472449302676818988146211",
            -50,
        ),
        (
            100,
            "3010299956639811952137388947244930267681898814621085413104274611271081892744245094869272521181861720",
            -100,
        ),
        (
            500,
            "30102999566398119521373889472449302676818988146210854131042746112710818927442450948692725211818617204068447719143099537909476788113352350599969233370469557506450296425419340266181973431160294350118390289817858261715443953186192904635388469952023931084961246254040026331259462147884584731828267268398232619654279350763131754835092713896494691778576891805079000759954808781545971458503196487762612249229082911819095149899717161986047767650006782051791255732862866834200040292050983708457222489549429756",
            -500,
        ),
    ];
    for (p, sig, exp) in cases {
        let got = Context::<mode::HalfEven>::new(p)
            .log10::<10>(&Repr::<10>::new(ibig!(2), 0), None)
            .unwrap()
            .value();
        let want = Repr::<10>::new(IBig::from_str_radix(sig, 10).unwrap(), exp);
        assert_eq!(got.repr(), &want, "log10(2) at p={p}");
    }
}

/// `ln_1p` compares its `−1` boundary *exactly*: `−1 + 10⁻ⁿ` is the finite `ln(10⁻ⁿ) = −n·ln(10)`,
/// not `−∞`. Fixed expected values replace the former p+60 oracle; the exact pole is still `−∞`.
#[test]
fn test_ln_1p_endpoint_compare_exactly() {
    let cases: [(usize, usize, &str, isize); 4] = [
        (20, 35, "-80590478254791598941", -18),
        (
            50,
            80,
            "-18420680743952365472143931637474913660808811909030",
            -47,
        ),
        (
            100,
            155,
            "-3569006894140770810227886754760764521781707307374598112851658246499737544999896344365795667888877362",
            -97,
        ),
        (
            500,
            755,
            "-17384517452105044914335835482866949767388316239147235969051625652305173203064011225781778898426467152481856769519261177182241917261375191012830469636695801755595949422857937840370689205938060648889370965082688601881347788533414978272121560144936404689431752036721456920619454077792405671126503221676893517942019742784503429548545917603646128252408191186677521105322636636955314631995501015030678036863866028339240209514527112143645693076986433432606288758004064538576347988921777222192595245207653000",
            -496,
        ),
    ];
    for (p, n, sig, exp) in cases {
        // −1 + 10^-n = −(10^n − 1)·10^-n
        let x = Repr::<10>::new(-(ibig!(10).pow(n) - ibig!(1)), -(n as isize));
        let ctx = Context::<mode::HalfEven>::new(p);
        let v = ctx.ln_1p::<10>(&x, None).unwrap().value();
        assert!(v.repr().is_finite(), "ln_1p(-1 + 10^-{n}) at p={p} is finite, not -inf");
        let want = Repr::<10>::new(IBig::from_str_radix(sig, 10).unwrap(), exp);
        assert_eq!(v.repr(), &want, "ln_1p(-1 + 10^-{n}) at p={p}");
        // exactly −1 is still the pole
        let at_pole = ctx
            .ln_1p::<10>(&Repr::<10>::neg_one(), None)
            .unwrap()
            .value();
        assert!(at_pole.repr().is_infinite() && at_pole.repr().sign() == Sign::Negative);
    }
}

// Correct rounding in an odd base under the round-to-nearest modes. The certification of a
// rounded result relied on a "half ulp" that was rounded up to 2/3 of an ulp in base 3, so a
// result up to 1/6 of an ulp on the wrong side of a midpoint was accepted: ln(1296) =
// 7.16703787... lies above the midpoint 43/6 of 7 and 22/3, yet came out as 7.
#[test]
fn test_ln_odd_base_nearest() {
    use dashu_float::round::mode::{HalfAway, HalfEven};
    use dashu_int::IBig;

    let x = FBig::<HalfAway, 3>::from_parts(IBig::from(1296), 0)
        .with_precision(3)
        .value();
    assert_eq!(x.ln(), FBig::<HalfAway, 3>::from_parts(IBig::from(22), -1));
    let x = FBig::<HalfEven, 3>::from_parts(IBig::from(1296), 0)
        .with_precision(3)
        .value();
    assert_eq!(x.ln(), FBig::<HalfEven, 3>::from_parts(IBig::from(22), -1));
}

/// The `Exact`/`Inexact` flag of a logarithm describes the *true* value, not the working
/// approximation: an irrational logarithm is never `Exact`, and the rounding direction matches
/// the side of the result the true value is on (checked against a much higher precision).
///
/// Regression: `ln(55)` and `log10(31)` at 2 bits came back `Exact`, and `ln(2764)` at 24 bits
/// was rounded up but flagged `NoOp`.
#[test]
fn test_log_rounding_flag() {
    use dashu_float::{
        round::{mode::HalfEven, Rounded},
        Context, Repr,
    };
    type F = FBig<HalfEven, 2>;

    fn check(name: &str, n: u32, p: usize, got: Rounded<F>, truth: F) {
        let value = got.value_ref().clone().with_precision(0).value();
        let truth = truth.with_precision(0).value();
        match got {
            Exact(_) => panic!("{name}({n}) at {p} bits is flagged Exact"),
            Inexact(_, NoOp) => assert!(value < truth, "{name}({n}) at {p} bits: NoOp"),
            Inexact(_, AddOne) => assert!(value > truth, "{name}({n}) at {p} bits: AddOne"),
            Inexact(_, SubOne) => panic!("{name}({n}) at {p} bits: SubOne for a positive value"),
        }
    }

    // the reported cases
    let ctx = Context::<HalfEven>::new(2);
    let r = ctx.ln(&Repr::<2>::new(55.into(), 0), None).unwrap();
    assert_eq!(r, Inexact(F::from(4u8), NoOp));
    let r = ctx.log10(&Repr::<2>::new(31.into(), 0), None).unwrap();
    assert_eq!(r, Inexact(F::from_parts(3.into(), -1), AddOne));
    let r = Context::<HalfEven>::new(24).ln(&Repr::<2>::new(2764.into(), 0), None);
    assert!(matches!(r, Ok(Inexact(_, AddOne))));

    for p in [2usize, 20, 24, 50, 100, 500] {
        let ctx = Context::<HalfEven>::new(p);
        let hi = Context::<HalfEven>::new(p + 200);
        let ns: &[u32] = if p == 500 {
            &[3, 55, 2764]
        } else {
            &[3, 5, 6, 7, 30, 31, 54, 55, 99, 1000, 2764, 65535, 65537]
        };
        for &n in ns {
            let x = Repr::<2>::new(n.into(), 0);
            let (got, truth) = (ctx.ln(&x, None).unwrap(), hi.ln(&x, None).unwrap());
            check("ln", n, p, got, truth.value());
            let (got, truth) = (ctx.log2(&x, None).unwrap(), hi.log2(&x, None).unwrap());
            check("log2", n, p, got, truth.value());
            if n != 1000 {
                let (got, truth) = (ctx.log10(&x, None).unwrap(), hi.log10(&x, None).unwrap());
                check("log10", n, p, got, truth.value());
            }
        }
    }
}

/// `log2` of an exact power of two and `log10` of an exact power of ten are the exact integer in
/// every base and every rounding mode. Regression: in base 10 a negative power of two
/// (`0.5 = 5·10⁻¹`, `0.25`, `0.125`) was not recognized, and the certification loop cannot
/// terminate on an exactly representable result under `Down`/`Up`/`Zero`.
#[test]
fn test_log_exact_integer_results() {
    use dashu_float::{
        round::{mode, ErrorBounds},
        Context, Repr,
    };
    use dashu_int::IBig;

    fn check<R: ErrorBounds, const B: Word>(p: usize) {
        let ctx = Context::<R>::new(p);
        let exact = Context::<R>::new(0);
        let int = |k: i32| Exact(FBig::<R, B>::from(k).with_precision(p).value());
        let (two, ten) = (Repr::<B>::new(2.into(), 0), Repr::<B>::new(10.into(), 0));
        for k in 1..=12 {
            // 2^k and 10^k are integers in every base
            let pow2 = exact.powi(&two, k.into()).unwrap().value();
            assert_eq!(ctx.log2(pow2.repr(), None), Ok(int(k)), "log2(2^{k}) in base {B}");
            let pow10 = exact.powi(&ten, k.into()).unwrap().value();
            assert_eq!(ctx.log10(pow10.repr(), None), Ok(int(k)), "log10(10^{k}) in base {B}");
            // negative powers are representable when the base has the prime factors
            if B % 2 == 0 {
                let x = Context::<R>::new(200).powi(&two, (-k).into()).unwrap();
                assert!(matches!(x, Exact(_)));
                let got = ctx.log2(x.value().repr(), None);
                assert_eq!(got, Ok(int(-k)), "log2(2^-{k}) in base {B}");
            }
            if B == 10 {
                let x = Repr::<B>::new(IBig::ONE, -(k as isize));
                assert_eq!(ctx.log10(&x, None), Ok(int(-k)), "log10(10^-{k}) in base {B}");
            }
        }
    }
    fn check_all_modes<const B: Word>(p: usize) {
        check::<mode::Zero, B>(p);
        check::<mode::Away, B>(p);
        check::<mode::Down, B>(p);
        check::<mode::Up, B>(p);
        check::<mode::HalfEven, B>(p);
        check::<mode::HalfAway, B>(p);
    }
    for p in [5, 20, 50, 100, 500] {
        check_all_modes::<2>(p);
        check_all_modes::<10>(p);
    }
    check_all_modes::<3>(8);
    check_all_modes::<16>(8);
    check_all_modes::<30>(8);

    // the reported calls
    let half = Repr::<10>::new(5.into(), -1);
    let got = Context::<mode::Down>::new(5).log2(&half, None);
    assert_eq!(got, Ok(Exact(FBig::from(-1))));
    let quarter = Repr::<10>::new(25.into(), -2);
    let got = Context::<mode::Up>::new(5).log2(&quarter, None);
    assert_eq!(got, Ok(Exact(FBig::from(-2))));
    let eighth = Repr::<10>::new(125.into(), -3);
    let got = Context::<mode::Zero>::new(5).log2(&eighth, None);
    assert_eq!(got, Ok(Exact(FBig::from(-3))));
    // near misses stay inexact
    let x = Repr::<10>::new(126.into(), -3);
    assert!(matches!(Context::<mode::Zero>::new(5).log2(&x, None), Ok(Inexact(..))));
    let x = Repr::<10>::new(5.into(), -2);
    assert!(matches!(Context::<mode::Down>::new(5).log2(&x, None), Ok(Inexact(..))));
    // base 30: 0.1 = 3·30⁻¹
    let tenth = Repr::<30>::new(3.into(), -1);
    let got = Context::<mode::Down>::new(5).log10(&tenth, None);
    assert_eq!(got, Ok(Exact(FBig::from(-1))));
}

/// The logarithms accept the whole exponent range. Regression: `ln(1·2^isize::MIN)` — the value
/// a directed-mode underflow of `exp` saturates to — panicked ("attempt to negate with overflow"
/// in debug builds, "out of memory" in release builds).
#[test]
fn test_ln_extreme_exponents() {
    use dashu_float::{round::mode, Context, Repr};
    use dashu_int::IBig;

    fn check<const B: Word>(p: usize, e: isize) {
        let ctx = Context::<mode::HalfEven>::new(p);
        // ln(B^e) = e·ln(B): compare with the product computed at a higher precision
        let x = Repr::<B>::new(IBig::ONE, e);
        let got = ctx.ln(&x, None).unwrap().value();
        let hi = Context::<mode::HalfEven>::new(p + 40);
        let ln_base = hi.ln(&Repr::<B>::new(B.into(), 0), None).unwrap().value();
        let want = hi
            .mul(ln_base.repr(), &Repr::new(e.into(), 0))
            .unwrap()
            .value();
        assert_eq!(got, want.with_precision(p).value(), "ln({B}^{e}) at {p} digits");
    }
    for e in [
        isize::MIN,
        isize::MIN + 1,
        isize::MIN / 2,
        isize::MAX - 1,
        isize::MAX,
    ] {
        for p in [20, 50, 100, 500] {
            check::<2>(p, e);
        }
        check::<10>(2, e);
        check::<10>(30, e);
        check::<3>(30, e);
    }

    // exp(-2^63) under Up saturates to the smallest positive value; its logarithm is finite
    let x = FBig::<mode::Up, 2>::from_parts(IBig::from(-1), 63)
        .with_precision(53)
        .value()
        .exp();
    assert_eq!(x.repr().exponent(), isize::MIN);
    let f = x.ln().to_f64().value();
    let expected = isize::MIN as f64 * core::f64::consts::LN_2;
    assert!(((f - expected) / expected).abs() < 1e-12);
    // log2 of the same value is the exact integer
    assert_eq!(x.log2().to_f64().value(), isize::MIN as f64);
}

/// A tiny `ln_1p` argument: `ln(1 + x) = x − x²/2 + …` rounds like `x` with a negative sticky
/// part, at a cost that does not depend on how tiny `x` is (the certification loop would need a
/// working precision proportional to `log(1/|x|)` to tell the result from `x`).
#[test]
fn test_ln_1p_tiny_arguments() {
    use dashu_float::{
        round::{mode, ErrorBounds},
        Context, Repr,
    };
    use dashu_int::IBig;

    fn check<R: ErrorBounds, const B: Word>(p: usize, k: isize) {
        let ctx = Context::<R>::new(p);
        let pad = p + 3;
        for sig in [1i32, -1, 7, -7] {
            let x = Repr::<B>::new(sig.into(), -k);
            // x − B^(x.exponent − pad), exactly, rounded to the precision
            let nudged = x.significand() * IBig::from(B).pow(pad) - IBig::ONE;
            let nudged = Repr::<B>::new(nudged, x.exponent() - pad as isize);
            let want = FBig::<R, B>::from_repr(nudged, Context::new(0)).with_precision(p);
            assert_eq!(ctx.ln_1p(&x, None), Ok(want), "ln_1p({x:?}) at {p} digits");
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

/// `ConstCache::ln_base` for a base without a cached series (not 2, 10 or a power of two) is
/// `ln(B)` rounded to the requested precision. Regression: it returned the raw working value —
/// `precision + 2` digits, more than an `FBig` of that precision may hold, and up to 2.3 ulps
/// from `ln(7)` at 166/167 digits.
#[test]
fn test_const_cache_ln_base_generic() {
    use dashu_float::{
        round::{mode, ErrorBounds},
        ConstCache, Context, Repr,
    };

    fn check<R: ErrorBounds, const B: Word>(p: usize) {
        let cached: FBig<R, B> = ConstCache::new().ln_base::<B, R>(p);
        assert!(cached.repr().digits() <= p, "ln({B}) at {p} digits: {} digits", cached.digits());
        assert_eq!(cached.precision(), p);
        let want = Context::<R>::new(p)
            .ln(&Repr::<B>::new(B.into(), 0), None)
            .unwrap()
            .value();
        assert_eq!(cached, want, "ln({B}) at {p} digits");
    }
    for p in [1usize, 20, 50, 100, 165, 166, 167, 500] {
        check::<mode::Zero, 7>(p);
        check::<mode::HalfEven, 7>(p);
        check::<mode::Up, 7>(p);
        check::<mode::Zero, 3>(p);
        check::<mode::HalfAway, 12>(p);
        check::<mode::Down, 255>(p);
    }
}

/// An exact integer logarithm is recognized whatever its size: `log10(100^e) = 2e` does not fit
/// `isize` for `|e| > isize::MAX / 2`. Regression: `log10(100^(isize::MAX/2 + 1))` under a
/// directed mode did not return — the exact shortcut gave up on a logarithm past `isize`, and
/// the certification loop cannot terminate on an exactly representable result (the nearest
/// modes returned it).
#[test]
fn test_log_exact_integer_past_isize() {
    use dashu_float::{
        round::{mode, ErrorBounds},
        Context, Repr,
    };
    use dashu_int::IBig;

    fn check<R: ErrorBounds>(p: usize) {
        let ctx = Context::<R>::new(p);
        let int = |m: i128| Ok(Exact(FBig::<R, 100>::from_parts(IBig::from(m), 0)));
        for e in [
            isize::MAX / 2,
            isize::MAX / 2 + 1, // the reported call: 10^(2^63) on a 64-bit target
            isize::MAX - 1,
            isize::MIN / 2 - 1,
            isize::MIN + 1,
        ] {
            let x = Repr::<100>::new(IBig::ONE, e);
            assert_eq!(ctx.log10(&x, None), int(2 * e as i128), "log10(100^{e})");
            let x = Repr::<100>::new(10.into(), e);
            assert_eq!(ctx.log10(&x, None), int(2 * e as i128 + 1), "log10(10·100^{e})");
        }
        // likewise log2 in a base that is a higher power of two
        for e in [isize::MAX - 1, isize::MIN + 1] {
            let x = Repr::<16>::new(IBig::ONE, e);
            let want = FBig::<R, 16>::from_parts(IBig::from(4 * e as i128), 0);
            assert_eq!(ctx.log2(&x, None), Ok(Exact(want)), "log2(16^{e})");
        }
    }
    // (every one of these precisions holds the integer exactly: at most 21 decimal digits)
    for p in [20, 50, 100, 500] {
        check::<mode::Zero>(p);
        check::<mode::Away>(p);
        check::<mode::Down>(p);
        check::<mode::Up>(p);
        check::<mode::HalfEven>(p);
        check::<mode::HalfAway>(p);
    }
    // a precision too small for the integer rounds it, in the mode's direction
    let x = Repr::<100>::new(IBig::ONE, isize::MAX - 1);
    let down = Context::<mode::Down>::new(3).log10(&x, None).unwrap();
    let up = Context::<mode::Up>::new(3).log10(&x, None).unwrap();
    assert!(matches!(down, Inexact(_, NoOp)) && matches!(up, Inexact(_, AddOne)));
    assert!(down.value() < up.value());
}
