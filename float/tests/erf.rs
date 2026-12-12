//! Tests for the error functions: fixture values, IEEE-754 special values, saturation and range
//! errors, identities, the cached wrapper, and a precision sweep against a high-precision oracle.

use std::{cell::RefCell, rc::Rc};

use dashu_base::{EstimatedLog2, Sign};
use dashu_float::{round::mode, CachedFBig, ConstCache, Context, DBig, FBig, Repr, Word};
use dashu_int::IBig;

mod helper_macros;
// only the numeric equality is used here; the oracles serve `high.rs` and `div_prop.rs`
#[allow(dead_code)]
mod helpers;
use helpers::same;

#[test]
fn test_values() {
    // 40-digit fixtures (x, erf, erfc, erfcx, erfi), generated with mpmath
    let cases = [
        (
            dbig!(0.1),
            dbig!(0.1124629160182848922032750717439683832217),
            dbig!(0.8875370839817151077967249282560316167783),
            dbig!(0.8964569799691266419318837486440422701887),
            dbig!(0.1132151741695997929626877647200452727805),
        ),
        (
            dbig!(0.5),
            dbig!(0.5204998778130465376827466538919645287365),
            dbig!(0.4795001221869534623172533461080354712635),
            dbig!(0.6156903441929258748707934226837419367823),
            dbig!(0.6149520946965109808396811856236413930513),
        ),
        (
            dbig!(1),
            dbig!(0.8427007929497148693412206350826092592961),
            dbig!(0.1572992070502851306587793649173907407039),
            dbig!(0.4275835761558070044107503444905151808202),
            dbig!(1.650425758797542876025337729561362443896),
        ),
        (
            dbig!(1.234),
            dbig!(0.9190394169576684157198123662625681813853),
            dbig!(0.08096058304233158428018763373743181861471),
            dbig!(0.3711916132802694188666090647574801306276),
            dbig!(2.584695902591370496873110460643042436215),
        ),
        (
            dbig!(1.5),
            dbig!(0.9661051464753107270669762616459478586814),
            dbig!(0.03389485352468927293302373835405214131859),
            dbig!(0.3215854164543175023543225877232655690292),
            dbig!(4.584733257284426942221381032382701256662),
        ),
        (
            dbig!(2),
            dbig!(0.9953222650189527341620692563672529286109),
            dbig!(0.004677734981047265837930743632747071389108),
            dbig!(0.2553956763105057438650885809085427633026),
            dbig!(18.56480241457555259870429191324101719886),
        ),
        (
            dbig!(2.5),
            dbig!(0.9995930479825550410604357842600250872797),
            dbig!(0.0004069520174449589395642157399749127203487),
            dbig!(0.2108063640611435806471120484067023193383),
            dbig!(130.3957550132469268137315308322899098275),
        ),
        (
            dbig!(3),
            dbig!(0.9999779095030014145586272238704176796202),
            dbig!(0.00002209049699858544137277612958232037984771),
            dbig!(0.1790011511813899504192948153136209872280),
            dbig!(1629.994622601565651061647952076274162779),
        ),
        (
            dbig!(5),
            dbig!(0.9999999999984625402055719651498116565146),
            dbig!(0.000000000001537459794428034850188343485383378890118),
            dbig!(0.1107046377330686263702120864917530505889),
            dbig!(8298273880.676803516146223190746919951873),
        ),
        (
            dbig!(8),
            dbig!(0.9999999999999999999999999999887757028270),
            dbig!(1.122429717298292707996788844317027909343e-29),
            dbig!(0.06998516620088092772275224944204516970748),
            dbig!(443244974600233463199411342.4773495106566),
        ),
        (
            dbig!(-0.75),
            dbig!(-0.7111556336535151315989378345914107773742),
            dbig!(1.711155633653515131598937834591410777374),
            dbig!(3.003171663627452308696662251659107601539),
            dbig!(-1.035757284411962967860153121657800186386),
        ),
        (
            dbig!(-1.5),
            dbig!(-0.9661051464753107270669762616459478586814),
            dbig!(1.966105146475310727066976261645947858681),
            dbig!(18.65388625626273393874641550130021127851),
            dbig!(-4.584733257284426942221381032382701256662),
        ),
        (
            dbig!(-3),
            dbig!(-0.9999779095030014145586272238704176796202),
            dbig!(1.999977909503001414558627223870417679620),
            dbig!(16205.98885399958662546957408405020630904),
            dbig!(-1629.994622601565651061647952076274162779),
        ),
    ];
    for (x, erf, erfc, erfcx, erfi) in cases {
        let x = x.with_precision(40).value();
        assert!(same(&x.erf(), &erf), "erf({x}) = {}", x.erf());
        assert!(same(&x.erfc(), &erfc), "erfc({x}) = {}", x.erfc());
        assert!(same(&x.erfcx(), &erfcx), "erfcx({x}) = {}", x.erfcx());
        assert!(same(&x.erfi(), &erfi), "erfi({x}) = {}", x.erfi());
    }
}

#[test]
fn test_signed_zeros() {
    let ctx = Context::<mode::HalfAway>::new(30);
    let zero = Repr::<10>::zero();
    let neg_zero = Repr::<10>::neg_zero();
    let repr = |r: dashu_float::FpResult<DBig>| r.unwrap().value().into_repr();

    // odd functions: erf(−0) = erfi(−0) = −0
    assert!(repr(ctx.erf::<10>(&zero, None)).is_pos_zero());
    assert!(repr(ctx.erf::<10>(&neg_zero, None)).is_neg_zero());
    assert!(repr(ctx.erfi::<10>(&zero, None)).is_pos_zero());
    assert!(repr(ctx.erfi::<10>(&neg_zero, None)).is_neg_zero());

    // erfc(±0) = erfcx(±0) = 1
    let one = dbig!(1);
    assert!(same(&ctx.erfc::<10>(&neg_zero, None).unwrap().value(), &one));
    assert!(same(&ctx.erfcx::<10>(&zero, None).unwrap().value(), &one));
}

#[test]
fn test_infinities() {
    let ctx = Context::<mode::HalfAway>::new(30);
    let inf = Repr::<10>::infinity();
    let neg_inf = Repr::<10>::neg_infinity();
    let value = |r: dashu_float::FpResult<DBig>| {
        let r = r.unwrap();
        assert!(matches!(r, dashu_base::Approximation::Exact(_)));
        r.value()
    };
    let one = dbig!(1);
    let two = dbig!(2);
    let repr = |v: &DBig| v.repr().clone();

    // erf(±inf) = ±1
    assert!(same(&value(ctx.erf::<10>(&inf, None)), &one));
    assert!(same(&value(ctx.erf::<10>(&neg_inf, None)), &-one.clone()));

    // erfc(−inf) = 2, erfc(+inf) = +0
    assert!(same(&value(ctx.erfc::<10>(&neg_inf, None)), &two));
    assert!(repr(&value(ctx.erfc::<10>(&inf, None))).is_pos_zero());

    // erfcx(−inf) = +inf, erfcx(+inf) = +0
    assert!(repr(&value(ctx.erfcx::<10>(&neg_inf, None))).is_infinite());
    assert!(repr(&value(ctx.erfcx::<10>(&neg_inf, None))).sign() == Sign::Positive);
    assert!(repr(&value(ctx.erfcx::<10>(&inf, None))).is_pos_zero());

    // erfi(±inf) = ±inf
    assert!(repr(&value(ctx.erfi::<10>(&inf, None))).is_infinite());
    assert!(repr(&value(ctx.erfi::<10>(&inf, None))).sign() == Sign::Positive);
    assert!(repr(&value(ctx.erfi::<10>(&neg_inf, None))).is_infinite());
    assert!(repr(&value(ctx.erfi::<10>(&neg_inf, None))).sign() == Sign::Negative);
}

/// `|a − b|` at precision `60` for 50-digit operands `a`, `b` (subtraction may be inexact).
fn distance(a: &DBig, b: &DBig) -> DBig {
    let wide = Context::<mode::HalfAway>::new(60);
    let diff = wide.sub::<10>(a.repr(), b.repr()).unwrap().value();
    let zero = DBig::ZERO.with_precision(60).value();
    if diff.repr().sign() == Sign::Negative {
        wide.sub::<10>(zero.repr(), diff.repr()).unwrap().value()
    } else {
        diff
    }
}

#[test]
fn test_complement_identity() {
    // erf(x) + erfc(x) = 1: both sides are correctly rounded, so the residual is below one ulp
    // of 1 at the common precision.
    for x in [
        dbig!(0.1),
        dbig!(0.5),
        dbig!(1.5),
        dbig!(3),
        dbig!(-2.5),
        dbig!(-7),
    ] {
        let x = x.with_precision(50).value();
        let wide = Context::<mode::HalfAway>::new(60);
        let sum = wide
            .add::<10>(x.erf().repr(), x.erfc().repr())
            .unwrap()
            .value();
        let one = DBig::ONE.with_precision(60).value();
        let resid = distance(&sum, &one);
        assert!(resid < DBig::from_parts(IBig::ONE, -49), "erf({x}) + erfc({x}) − 1 = {resid}");
    }
}

#[test]
fn test_scaled_identity() {
    // erfcx(x)·e^{−x²} = erfc(x) to a few ulps, on both sides of zero and into the range where
    // erfc itself is tiny.
    for x in [
        dbig!(-3),
        dbig!(-1.5),
        dbig!(0.5),
        dbig!(2),
        dbig!(5),
        dbig!(10),
    ] {
        let x = x.with_precision(50).value();
        let wide = Context::<mode::HalfAway>::new(60);
        let neg_x2 = wide
            .mul::<10>((-x.clone()).repr(), x.repr())
            .unwrap()
            .value();
        let e = wide.exp::<10>(neg_x2.repr(), None).unwrap().value();
        let prod = wide.mul::<10>(x.erfcx().repr(), e.repr()).unwrap().value();
        let erfc = x.erfc();
        let resid = distance(&prod, &erfc);
        // well within ten ulps of erfc(x) at 50 digits
        let tol = wide
            .mul::<10>(erfc.repr(), &Repr::<10>::new(IBig::ONE, -48))
            .unwrap()
            .value();
        assert!(resid < tol, "erfcx({x})·e^{{−x²}} − erfc({x}) = {resid}");
    }
}

#[test]
fn test_reflection_identity() {
    // erfc(−x) + erfc(x) = 2, and erfcx(−x) + erfcx(x) = 2e^{x²}
    let wide = Context::<mode::HalfAway>::new(60);
    for x in [dbig!(0.5), dbig!(1.5), dbig!(3), dbig!(7)] {
        let x = x.with_precision(50).value();
        let neg_x = -x.clone();

        let sum = wide
            .add::<10>(x.erfc().repr(), neg_x.erfc().repr())
            .unwrap()
            .value();
        let two = dbig!(2).with_precision(60).value();
        let resid = distance(&sum, &two);
        assert!(resid < DBig::from_parts(IBig::ONE, -49), "erfc(±{x}) sums to off by {resid}");

        let x2 = wide.mul::<10>(x.repr(), x.repr()).unwrap().value();
        let e = wide.exp::<10>(x2.repr(), None).unwrap().value();
        let two_e = wide.add::<10>(e.repr(), e.repr()).unwrap().value();
        let sum = wide
            .add::<10>(x.erfcx().repr(), neg_x.erfcx().repr())
            .unwrap()
            .value();
        let resid = distance(&sum, &two_e);
        // well within ten ulps of 2e^{x²} at 50 digits
        let tol = wide
            .mul::<10>(two_e.repr(), &Repr::<10>::new(IBig::ONE, -48))
            .unwrap()
            .value();
        assert!(resid < tol, "erfcx(±{x}) sums to off by {resid}");
    }
}

#[test]
fn test_oddness_is_exact() {
    // The kernels run on |x| and the sign is applied to the finished ball, so the two sides are
    // exact mirrors: `f(−x)` under a mode is the negation of `f(x)` under the mode that rounds
    // the magnitude the same way (`Up` and `Down` swap, the others are their own partner).
    // Saturated arguments are exempt: `1 − δ` and `−1 + δ` round to different distances from ±1.
    for literal in [dbig!(0.5), dbig!(2.5), dbig!(8), dbig!(-3)] {
        let x = literal.with_precision(40).value();
        macro_rules! check {
            ($pos:ty, $neg:ty) => {{
                let pos = x.clone().with_rounding::<$pos>();
                let neg = (-x.clone()).with_rounding::<$neg>();
                assert!(same(&pos.erf(), &(-neg.clone().erf())), "{} erf", stringify!($pos));
                assert!(same(&pos.erfi(), &(-neg.erfi())), "{} erfi", stringify!($pos));
            }};
        }
        check!(mode::Zero, mode::Zero);
        check!(mode::Away, mode::Away);
        check!(mode::Up, mode::Down);
        check!(mode::Down, mode::Up);
        check!(mode::HalfEven, mode::HalfEven);
        check!(mode::HalfAway, mode::HalfAway);
    }
}

#[test]
fn test_saturation_endpoints() {
    // 8 decimal digits: the cutoff is x² ≈ 1.05·(8·ln 10 + ln 2) + 0.1 ≈ 20, so ±10 saturates.
    let p = 8;
    let x = dbig!(10).with_precision(p).value();
    let below_one = dbig!(0.99999999);
    let one = dbig!(1.0000000).with_precision(p).value();
    let below_two = dbig!(1.9999999);
    let two = dbig!(2.0000000).with_precision(p).value();
    let neg_one = -one.clone();
    let neg_below_one = -below_one.clone();
    macro_rules! check {
        ($mode:ty, $erf_pos:expr, $erf_neg:expr, $erfc_neg:expr) => {{
            let x = x.clone().with_rounding::<$mode>();
            let neg_x = -x.clone();
            assert!(same(&x.erf(), $erf_pos), "{} erf(10)", stringify!($mode));
            assert!(same(&neg_x.erf(), $erf_neg), "{} erf(−10)", stringify!($mode));
            assert!(same(&neg_x.erfc(), $erfc_neg), "{} erfc(−10)", stringify!($mode));
        }};
    }
    // erf(±10) = ±(1 − δ) and erfc(−10) = 2 − δ with δ below half an ulp: the result is the
    // integer, or its neighbor on the side δ pulls toward (`+1 − δ` and `2 − δ` pull toward
    // zero, `−1 + δ` away from it) when the mode rounds that way.
    check!(mode::HalfEven, &one, &neg_one, &two);
    check!(mode::HalfAway, &one, &neg_one, &two);
    check!(mode::Away, &one, &neg_one, &two);
    check!(mode::Up, &one, &neg_below_one, &two);
    check!(mode::Down, &below_one, &neg_one, &below_two);
    check!(mode::Zero, &below_one, &neg_below_one, &below_two);

    // erfc(10) itself is a tiny positive value; the exponent range does not underflow
    let erfc = x.erfc();
    assert!(erfc.repr().sign() == Sign::Positive && erfc.log2_est() < -100.0);
}

#[test]
fn test_range_errors_directed() {
    // |x| ≥ 2^(isize::MAX/8) leaves no room for x² in the exponent range. The `FBig` methods go
    // through `unwrap_fp`, so the range error saturates to the directed endpoint: outward modes
    // reach ±∞ / the smallest value, inward modes stop at the largest finite value.
    let p = 53;
    let max_sig = (IBig::ONE << p) - IBig::ONE;
    let huge = FBig::<mode::HalfEven, 2>::from_parts(IBig::ONE, isize::MAX / 8)
        .with_precision(p)
        .value();

    let erfi_up = huge.clone().with_rounding::<mode::Up>().erfi();
    assert!(erfi_up.repr().is_infinite() && erfi_up.repr().sign() == Sign::Positive);
    let erfi_zero = huge.clone().with_rounding::<mode::Zero>().erfi();
    assert_eq!(erfi_zero.repr().significand(), &max_sig);
    assert_eq!(erfi_zero.repr().exponent(), isize::MAX);
    let neg_erfi_up = (-huge.clone()).with_rounding::<mode::Up>().erfi();
    assert_eq!(neg_erfi_up.repr().significand(), &(-max_sig.clone()));
    assert_eq!(neg_erfi_up.repr().exponent(), isize::MAX);

    let erfc = huge.clone().erfc();
    assert!(erfc.repr().is_pos_zero(), "erfc(+huge) → +0 under HalfEven");
    let erfc_up = huge.clone().with_rounding::<mode::Up>().erfc();
    assert!(erfc_up.repr().sign() == Sign::Positive && !erfc_up.repr().significand().is_zero());

    let erfcx_up = (-huge.clone()).with_rounding::<mode::Up>().erfcx();
    assert!(erfcx_up.repr().is_infinite() && erfcx_up.repr().sign() == Sign::Positive);
    let erfcx_zero = (-huge.clone()).with_rounding::<mode::Zero>().erfcx();
    assert_eq!(erfcx_zero.repr().significand(), &max_sig);
    assert_eq!(erfcx_zero.repr().exponent(), isize::MAX);

    // The decaying side needs no gate: erfcx(x) ≈ 1/(x√π) to full precision
    let ctx = Context::<mode::HalfEven>::new(p);
    let erfcx = ctx.erfcx::<2>(huge.repr(), None).unwrap().value();
    let prod = ctx.mul::<2>(huge.repr(), erfcx.repr()).unwrap().value();
    let wide = Context::<mode::HalfEven>::new(p + 20);
    let sqrt_pi = wide
        .sqrt::<2>(&wide.pi::<2>(None).value().into_repr())
        .unwrap()
        .value();
    let want = wide
        .div::<2>(&Repr::<2>::one(), sqrt_pi.repr())
        .unwrap()
        .value()
        .with_precision(p)
        .value();
    let resid = wide.sub::<2>(prod.repr(), want.repr()).unwrap().value();
    // x·erfcx(x) = (1 + 1/(2x²) + …)/√π: the correction is far below the precision
    let tol = FBig::<mode::HalfEven, 2>::from_parts(IBig::ONE, -(p as isize) + 2);
    assert!(resid < tol, "x·erfcx(x) off by {resid}");
}

#[test]
fn test_tiny_arguments() {
    // An argument whose square sits far below every ulp — or falls under the exponent range
    // altogether — leaves the four values at their leading behavior: erf(x) = erfi(x) =
    // x·2/√π and erfc(x) = erfcx(x) = 1 to working precision. `erfcx` used to report the
    // underflow of `x²` as an error, and to run out of memory on an `x²` that is merely
    // astronomically small (it went into the exponential as a midpoint).
    let p = 40;
    type F = FBig<mode::HalfEven, 2>;
    let wide = Context::<mode::HalfEven>::new(p + 20);
    let sqrt_pi = wide
        .sqrt::<2>(&wide.pi::<2>(None).value().into_repr())
        .unwrap()
        .value();
    let two_over_sqrt_pi = wide
        .div::<2>(&Repr::<2>::new(IBig::from(2u8), 0), sqrt_pi.repr())
        .unwrap()
        .value();
    let one = F::ONE.with_precision(p).value();
    // 2^(−2^k) for k = 20, 40, and the two extreme exponents: 2^(−2^62) squares to the smallest
    // representable power, 2^(−2^62 − 1) to one below it. The exponents are formed in `i64`; the
    // ones beyond a 32-bit `isize` are skipped there.
    let exponents = [
        -(1i64 << 20),
        -(1i64 << 40),
        -(1i64 << 62),
        -(1i64 << 62) - 1,
    ]
    .into_iter()
    .filter_map(|e| isize::try_from(e).ok())
    .collect::<Vec<_>>();
    for e in &exponents {
        for sign in [1isize, -1] {
            let sig = if sign < 0 { -IBig::ONE } else { IBig::ONE };
            let x = F::from_repr(Repr::<2>::new(sig, *e), Context::new(p));
            let want = wide
                .mul::<2>(x.repr(), two_over_sqrt_pi.repr())
                .unwrap()
                .value()
                .with_precision(p)
                .value();
            assert!(same(&x.clone().erf(), &want), "erf(2^{}) = {:?}", e * sign, x.erf());
            assert!(same(&x.clone().erfi(), &want), "erfi(2^{})", e * sign);
            assert!(same(&x.clone().erfc(), &one), "erfc(2^{})", e * sign);
            assert!(same(&x.clone().erfcx(), &one), "erfcx(2^{}) = {:?}", e * sign, x.erfcx());
        }
    }
}

#[test]
fn test_cached_forwarding() {
    // `CachedFBig` mirrors all four methods and keeps the cache handle on the results.
    let cache = Rc::new(RefCell::new(ConstCache::new()));
    let plain = dbig!(0.75).with_precision(50).value();
    let cached = CachedFBig::new(plain.clone(), Rc::clone(&cache));

    macro_rules! check {
        ($($f:ident),*) => {$(
            let got = FBig::from(cached.clone().$f());
            assert!(same(&got, &plain.$f()), stringify!($f));
        )*};
    }
    check!(erf, erfc, erfcx, erfi);

    // the chain stays cached, and a cached π is reused by the error constants
    let chained = cached.clone().erfc().erfcx().erfi().erf();
    assert!(same(&FBig::from(chained), &plain.erfc().erfcx().erfi().erf()));
}

/// Every mode against a `HalfEven` oracle at more than twice the precision, re-rounded under the
/// mode: the double rounding can differ from the direct one only if the value sits within
/// `2^-(2p+31)` of a rounding boundary.
///
/// `erf` (and `erfc` on the negative side) is skipped where it saturates at `p`: the directed
/// endpoint of `1 − δ` cannot be read off an oracle that is itself too coarse to resolve `δ`
/// (those cases are covered by `test_saturation_endpoints` and the unit tests).
fn sweep<const B: Word>(precisions: &[usize], inputs: &[DBig]) {
    let log_b = (B as f32).ln();
    // one cache for the whole sweep: π is computed once per precision instead of once per call
    let mut cache = ConstCache::new();
    for &p in precisions {
        for lit in inputs {
            // the decimal literal, rounded once far beyond the oracle's precision
            let x = lit
                .clone()
                .with_base_and_precision::<B>(2 * p + 96)
                .value()
                .into_repr();
            let oracle_digits = 2 * p + 32;
            let x2 = (2.0 * x.log2_est()).exp2();
            let cutoff =
                1.05 * (p as f32 * log_b * core::f32::consts::LN_2 + core::f32::consts::LN_2) + 0.1;
            let erf_saturated = x2 > cutoff;
            // erfc(−x) = 2 − erfc(x) saturates the same way
            let erfc_saturated = erf_saturated && x.sign() == Sign::Negative;

            // one oracle per function; the six modes only re-round it
            let oracle = Context::<mode::HalfEven>::new(oracle_digits);
            let expected_erf = oracle.erf::<B>(&x, Some(&mut cache)).unwrap().value();
            let expected_erfc = oracle.erfc::<B>(&x, Some(&mut cache)).unwrap().value();
            let expected_erfcx = oracle.erfcx::<B>(&x, Some(&mut cache)).unwrap().value();
            let expected_erfi = oracle.erfi::<B>(&x, Some(&mut cache)).unwrap().value();
            macro_rules! check {
                ($mode:ty, $f:ident, $expected:ident) => {{
                    let expected = $expected
                        .clone()
                        .with_rounding::<$mode>()
                        .with_precision(p)
                        .value();
                    let got = Context::<$mode>::new(p)
                        .$f::<B>(&x, Some(&mut cache))
                        .unwrap()
                        .value();
                    assert!(
                        same(&got, &expected),
                        "{}::{}({lit}) at p={p}: got {:?}, want {:?}",
                        stringify!($mode),
                        stringify!($f),
                        got,
                        expected
                    );
                }};
            }
            macro_rules! check_all {
                ($mode:ty) => {{
                    if !erf_saturated {
                        check!($mode, erf, expected_erf);
                    }
                    if !erfc_saturated {
                        check!($mode, erfc, expected_erfc);
                    }
                    check!($mode, erfcx, expected_erfcx);
                    check!($mode, erfi, expected_erfi);
                }};
            }
            check_all!(mode::HalfEven);
            check_all!(mode::HalfAway);
            check_all!(mode::Zero);
            check_all!(mode::Down);
            check_all!(mode::Up);
            check_all!(mode::Away);
        }
    }
}

// Inputs on every kernel path: the series (`|x| ≤ 2`), the elevated series just above, both
// asymptotic forms, the reflected branches, and saturated results. The top precisions keep one
// input per path (they dominate the runtime of a debug build).
#[test]
fn test_precision_sweep_binary() {
    let inputs = [
        dbig!(0.1),
        dbig!(0.5),
        dbig!(1),
        dbig!(1.5),
        dbig!(2),
        dbig!(2.5),
        dbig!(3),
        dbig!(5),
        dbig!(6),
        dbig!(10),
        dbig!(30),
        dbig!(100),
        dbig!(-0.1),
        dbig!(-0.75),
        dbig!(-1.5),
        dbig!(-2.5),
        dbig!(-3),
        dbig!(-10),
    ];
    let top = [
        dbig!(0.5),
        dbig!(2),
        dbig!(2.5),
        dbig!(5),
        dbig!(10),
        dbig!(30),
        dbig!(100),
        dbig!(-1.5),
        dbig!(-10),
    ];
    sweep::<2>(&[20, 50, 100], &inputs);
    sweep::<2>(&[500], &top);
}

#[test]
fn test_precision_sweep_decimal() {
    let inputs = [
        dbig!(0.1),
        dbig!(0.5),
        dbig!(1.5),
        dbig!(2),
        dbig!(2.5),
        dbig!(3),
        dbig!(10),
        dbig!(100),
        dbig!(-1.5),
        dbig!(-10),
    ];
    sweep::<10>(&[7, 17, 34], &inputs);
    sweep::<10>(&[160], &[dbig!(0.5), dbig!(2), dbig!(2.5), dbig!(3), dbig!(-1.5)]);
}
