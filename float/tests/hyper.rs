//! Tests for the hyperbolic functions: fixture values, IEEE-754 special values,
//! identities, and domain handling.

use core::str::FromStr;

use dashu_base::{AbsOrd, Sign};
use dashu_float::ops::Abs;
use dashu_float::round::Round;
use dashu_float::{round::mode, Context, DBig, FBig, Repr, Word};
use dashu_int::IBig;

#[test]
fn test_values() {
    // Low-precision fixtures, verified against mpmath
    // (sinh(0.5)=0.5210953054937474, cosh(0.5)=1.1276259652063807, …).
    let x = DBig::from_str("0.5000000").unwrap();
    assert_eq!(x.sinh().to_string(), "0.52109531");
    assert_eq!(x.cosh().to_string(), "1.127626");
    assert_eq!(x.tanh().to_string(), "0.46211716");
    assert_eq!(x.asinh().to_string(), "0.48121183");
    assert_eq!(x.atanh().to_string(), "0.54930614");
    let two = DBig::from_str("2.000000").unwrap();
    assert_eq!(two.acosh().to_string(), "1.316958");
}

#[test]
fn test_signed_zeros() {
    let ctx = Context::<mode::HalfEven>::new(30);
    // odd functions preserve the sign of zero: sinh/tanh/asinh/atanh(−0) = −0
    assert!(ctx
        .sinh::<10>(&Repr::<10>::zero(), None)
        .unwrap()
        .value()
        .repr()
        .is_pos_zero());
    assert!(ctx
        .sinh::<10>(&Repr::<10>::neg_zero(), None)
        .unwrap()
        .value()
        .repr()
        .is_neg_zero());
    assert!(ctx
        .tanh::<10>(&Repr::<10>::neg_zero(), None)
        .unwrap()
        .value()
        .repr()
        .is_neg_zero());
    assert!(ctx
        .asinh::<10>(&Repr::<10>::neg_zero(), None)
        .unwrap()
        .value()
        .repr()
        .is_neg_zero());
    assert!(ctx
        .atanh::<10>(&Repr::<10>::neg_zero(), None)
        .unwrap()
        .value()
        .repr()
        .is_neg_zero());
    // even function: cosh(±0) = 1
    assert_eq!(
        ctx.cosh::<10>(&Repr::<10>::neg_zero(), None)
            .unwrap()
            .value(),
        DBig::from_str("1").unwrap()
    );
}

#[test]
fn test_infinities() {
    let ctx = Context::<mode::HalfEven>::new(30);
    let one = DBig::from_str("1").unwrap();

    // sinh(±inf) = ±inf
    let r = ctx
        .sinh::<10>(&Repr::<10>::infinity(), None)
        .unwrap()
        .value();
    assert!(r.repr().is_infinite() && r.repr().sign() == Sign::Positive);
    let r = ctx
        .sinh::<10>(&Repr::<10>::neg_infinity(), None)
        .unwrap()
        .value();
    assert!(r.repr().is_infinite() && r.repr().sign() == Sign::Negative);

    // cosh(±inf) = +inf
    let r = ctx
        .cosh::<10>(&Repr::<10>::neg_infinity(), None)
        .unwrap()
        .value();
    assert!(r.repr().is_infinite() && r.repr().sign() == Sign::Positive);

    // tanh(±inf) = ±1 (finite values, not infinities)
    assert!(!ctx
        .tanh::<10>(&Repr::<10>::infinity(), None)
        .unwrap()
        .value()
        .repr()
        .is_infinite());
    assert_eq!(
        ctx.tanh::<10>(&Repr::<10>::infinity(), None)
            .unwrap()
            .value(),
        one.clone()
    );
    assert_eq!(
        ctx.tanh::<10>(&Repr::<10>::neg_infinity(), None)
            .unwrap()
            .value(),
        -one
    );

    // asinh(±inf) = ±inf
    let r = ctx
        .asinh::<10>(&Repr::<10>::neg_infinity(), None)
        .unwrap()
        .value();
    assert!(r.repr().is_infinite() && r.repr().sign() == Sign::Negative);

    // acosh(+inf) = +inf
    let r = ctx
        .acosh::<10>(&Repr::<10>::infinity(), None)
        .unwrap()
        .value();
    assert!(r.repr().is_infinite() && r.repr().sign() == Sign::Positive);
}

#[test]
fn test_pythagorean_identity() {
    let x = DBig::from_str("1.234").unwrap().with_precision(30).value();
    let s = x.sinh();
    let c = x.cosh();
    let resid = (&c * &c - &s * &s - DBig::ONE).abs();
    assert!(resid < DBig::from_parts(IBig::from(1), -27), "cosh²-sinh²-1 = {resid}");
}

#[test]
fn test_round_trips() {
    let x = DBig::from_str("1.5").unwrap().with_precision(30).value();
    let tol = DBig::from_parts(IBig::from(1), -27);
    assert!((x.sinh().asinh() - &x).abs() < tol);
    assert!((x.cosh().acosh() - &x).abs() < tol);
    assert!((x.tanh().atanh() - &x).abs() < tol);
}

#[test]
fn test_acosh_one_is_zero() {
    let ctx = Context::<mode::HalfEven>::new(30);
    let r = ctx.acosh::<10>(&Repr::<10>::one(), None).unwrap().value();
    assert!(r.repr().is_pos_zero());
}

#[test]
fn test_atanh_one_is_infinity() {
    let ctx = Context::<mode::HalfEven>::new(30);
    let r = ctx.atanh::<10>(&Repr::<10>::one(), None).unwrap().value();
    assert!(r.repr().is_infinite() && r.repr().sign() == Sign::Positive);
    let r = ctx
        .atanh::<10>(&Repr::new(IBig::from(-1), 0), None)
        .unwrap()
        .value();
    assert!(r.repr().is_infinite() && r.repr().sign() == Sign::Negative);
}

#[test]
#[should_panic]
fn test_acosh_out_of_domain_panics() {
    let _ = DBig::from_str("0.5").unwrap().acosh();
}

#[test]
#[should_panic]
fn test_atanh_out_of_domain_panics() {
    let _ = DBig::from_str("2").unwrap().atanh();
}

// ---- regressions moved from float/src/math/hyper.rs ----

fn acosh_near_tie_arg() -> FBig<mode::HalfEven, 10> {
    use core::str::FromStr;
    FBig::<mode::HalfEven, 10>::from_str(
        "1.000008608520579272799119633794615751764072075741189452445358800365413956109281413683821004335915587724859246904",
    )
    .unwrap()
}

/// The expected tanh saturation endpoint: `±1` when the mode stays, otherwise the largest
/// p-bit significand just inside it (`±(2^p − 1) × 2^{−p}`).
fn tanh_endpoint_repr(sign: Sign, p: usize, stays: bool) -> Repr<2> {
    if stays {
        if sign == Sign::Positive {
            Repr::<2>::one()
        } else {
            Repr::<2>::neg_one()
        }
    } else {
        let next_mag = (dashu_int::UBig::from(1u8) << p) - dashu_int::UBig::from(1u8);
        Repr::new(IBig::from_parts(sign, next_mag), -(p as isize))
    }
}

// `sinh`/`cosh` go through `unwrap_fp`, so a huge-|x| overflow saturates to the directed
// endpoint: outward (Up) → ±∞ (cosh) / sign·∞ (sinh), inward (Zero) → the largest finite.
#[test]
fn test_sinh_cosh_directed_overflow() {
    let p = 53;
    let max_sig = (IBig::ONE << p) - IBig::ONE;
    let huge = FBig::<mode::HalfEven, 2>::from_parts(IBig::ONE << 63, 0)
        .with_precision(p)
        .value();

    let sinh_up = huge.clone().with_rounding::<mode::Up>().sinh();
    let sinh_zero = huge.clone().with_rounding::<mode::Zero>().sinh();
    assert!(
        sinh_up.repr().is_infinite() && sinh_up.repr().sign() == Sign::Positive,
        "sinh Up -> +∞"
    );
    assert_eq!(sinh_zero.repr().significand(), &max_sig, "sinh Zero -> largest finite");
    assert_eq!(sinh_zero.repr().exponent(), isize::MAX);

    let cosh_up = huge.clone().with_rounding::<mode::Up>().cosh();
    let cosh_zero = huge.clone().with_rounding::<mode::Zero>().cosh();
    assert!(
        cosh_up.repr().is_infinite() && cosh_up.repr().sign() == Sign::Positive,
        "cosh Up -> +∞"
    );
    assert_eq!(cosh_zero.repr().significand(), &max_sig, "cosh Zero -> largest finite");
    assert_eq!(cosh_zero.repr().exponent(), isize::MAX);

    // Negative huge: this is the case the closure's sign remap exists for — `exp_m1(−x)`
    // overflows carrying a positive sign that sinh must flip to negative (and cosh must leave
    // positive). Under `Up`, a negative overflow rounds inward (largest finite negative) while a
    // positive overflow reaches +∞.
    let neg_max_sig = -max_sig.clone();
    let sinh_neg_up = (-huge.clone()).with_rounding::<mode::Up>().sinh();
    assert_eq!(sinh_neg_up.repr().sign(), Sign::Negative, "sinh(−huge) sign");
    assert_eq!(
        sinh_neg_up.repr().significand(),
        &neg_max_sig,
        "sinh(−huge) Up -> largest finite"
    );
    assert_eq!(sinh_neg_up.repr().exponent(), isize::MAX);
    let cosh_neg_up = (-huge.clone()).with_rounding::<mode::Up>().cosh();
    assert!(
        cosh_neg_up.repr().is_infinite() && cosh_neg_up.repr().sign() == Sign::Positive,
        "cosh(−huge) Up -> +∞"
    );

    // sinh_cosh(−huge) = (largest finite negative, +∞) under Up — per-slot sign remap.
    let (sh, ch) = (-huge.clone()).with_rounding::<mode::Up>().sinh_cosh();
    assert_eq!(sh.repr().sign(), Sign::Negative, "sinh_cosh[0](−huge) sign");
    assert_eq!(
        sh.repr().significand(),
        &neg_max_sig,
        "sinh_cosh[0](−huge) Up -> largest finite"
    );
    assert!(
        ch.repr().is_infinite() && ch.repr().sign() == Sign::Positive,
        "sinh_cosh[1](−huge) -> +∞"
    );
}

#[test]
fn acosh_rounds_up_above_decimal_tie() {
    use core::str::FromStr;
    let x = acosh_near_tie_arg();
    let y = Context::<mode::HalfEven>::new(50)
        .acosh(x.repr(), None)
        .unwrap()
        .value();
    assert_eq!(
        y,
        FBig::<mode::HalfEven, 10>::from_str(
            "0.0041493392794990204344718343065778753953054547309876"
        )
        .unwrap()
    );
}

/// The two exponentials of `sinh(1e14)` sit ~10¹⁵ digits apart: the ball compositions must
/// drop the negligible one instead of trying to align that gap (an out-of-memory panic
/// before the guarded add existed), and the plain `sinh`/`cosh` must survive the same
/// argument through the core sticky-collapse in the aligned sum.
// The ~10¹⁴-scale argument needs the 64-bit `isize` exponent range; on 32-bit targets the
// overflow guard fires first (its range is ~4000× smaller), so the test is 64-bit-only.
#[cfg(target_pointer_width = "64")]
#[test]
fn test_sinh_huge_argument_no_oom() {
    let x = DBig::from_str("189870321059487.19").unwrap();
    let ctx = Context::<mode::HalfEven>::new(20);
    let v = ctx.sinh::<10>(x.repr(), None).unwrap().value();
    assert_eq!(v.repr().sign(), Sign::Positive);
    let v = ctx.sinh_pi::<10>(x.repr(), None).unwrap().value();
    assert_eq!(v.repr().sign(), Sign::Positive);
    let v = ctx.cosh::<10>(x.repr(), None).unwrap().value();
    assert_eq!(v.repr().sign(), Sign::Positive);
    let v = ctx.cosh_pi::<10>(x.repr(), None).unwrap().value();
    assert_eq!(v.repr().sign(), Sign::Positive);
    let (s, c) = ctx.sinh_cosh_pi::<10>(x.repr(), None);
    assert_eq!(s.unwrap().value().repr().sign(), Sign::Positive);
    assert_eq!(c.unwrap().value().repr().sign(), Sign::Positive);
    // odd: the negative side flips sinh's sign only
    let neg = -x;
    assert_eq!(
        ctx.sinh_pi::<10>(neg.repr(), None)
            .unwrap()
            .value()
            .repr()
            .sign(),
        Sign::Negative
    );
    assert_eq!(
        ctx.cosh_pi::<10>(neg.repr(), None)
            .unwrap()
            .value()
            .repr()
            .sign(),
        Sign::Positive
    );
}

/// Fixed near-tie anchors for `acosh`/`asinh` under directed and nearest rounding at p = 50
/// (replacing the former p+60 oracle re-rounding). The inputs have more digits than the working
/// precision, so the input's own rounding must be part of the certified radius.
#[test]
fn acosh_asinh_directed_fixed_anchor_near_tie() {
    let x = acosh_near_tie_arg();
    let asinh_arg = FBig::<mode::HalfEven, 10>::from_str(
        "0.0041493392794990204344718343065778753953054547309875500000000000000000000000000000000000000000000000000000001179",
    )
    .unwrap();
    let acosh_even = Repr::<10>::new(
        IBig::from_str_radix("41493392794990204344718343065778753953054547309876", 10).unwrap(),
        -52,
    );
    let acosh_down = Repr::<10>::new(
        IBig::from_str_radix("41493392794990204344718343065778753953054547309875", 10).unwrap(),
        -52,
    );
    let asinh_even = Repr::<10>::new(
        IBig::from_str_radix("41493273730508242362801878820637517268344153694599", 10).unwrap(),
        -52,
    );
    let asinh_down = Repr::<10>::new(
        IBig::from_str_radix("41493273730508242362801878820637517268344153694598", 10).unwrap(),
        -52,
    );
    macro_rules! check {
        ($mode:ty, $want_acosh:expr, $want_asinh:expr) => {{
            let got_acosh = Context::<$mode>::new(50)
                .acosh::<10>(x.repr(), None)
                .unwrap()
                .value();
            assert_eq!(got_acosh.repr(), &$want_acosh, "{} acosh p=50", stringify!($mode));
            let got_asinh = Context::<$mode>::new(50)
                .asinh::<10>(asinh_arg.repr(), None)
                .unwrap()
                .value();
            assert_eq!(got_asinh.repr(), &$want_asinh, "{} asinh p=50", stringify!($mode));
        }};
    }
    check!(mode::Down, acosh_down, asinh_down);
    check!(mode::Zero, acosh_down, asinh_down);
    check!(mode::Up, acosh_even, asinh_even);
    check!(mode::HalfEven, acosh_even, asinh_even);
}

/// Fixed `sinh_pi`/`cosh_pi` anchors at the `|pi x| = 1` series/exp boundary (x = 0.5): an early
/// version carried the exp_m1 form's `+1` into the true-exp composition, returning cosh_pi(0.5)
/// = 3.509... instead of 2.509...
#[test]
fn test_sinh_cosh_pi_fixed_anchor() {
    let x = DBig::from_str("0.5").unwrap();
    let cases: [(usize, &str, &str, isize); 2] = [
        (20, "23012989023072948735", "25091784786580567820", -19),
        (
            50,
            "23012989023072948734630400234344271781781465165164",
            "25091784786580567820099956432694059482120243581482",
            -49,
        ),
    ];
    for (p, s_sig, c_sig, exp) in cases {
        let want_s = Repr::<10>::new(IBig::from_str_radix(s_sig, 10).unwrap(), exp);
        let want_c = Repr::<10>::new(IBig::from_str_radix(c_sig, 10).unwrap(), exp);
        let ctx = Context::<mode::HalfEven>::new(p);
        let s = ctx.sinh_pi::<10>(x.repr(), None).unwrap().value();
        let c = ctx.cosh_pi::<10>(x.repr(), None).unwrap().value();
        assert_eq!(s.repr(), &want_s, "sinh_pi(0.5) at p={p}");
        assert_eq!(c.repr(), &want_c, "cosh_pi(0.5) at p={p}");
        let (ps, pc) = ctx.sinh_cosh_pi::<10>(x.repr(), None);
        assert_eq!(ps.unwrap().value().repr(), &want_s);
        assert_eq!(pc.unwrap().value().repr(), &want_c);
    }
    // Down at p = 50 steps one ulp below the exact nearest result for cosh_pi(0.5)
    let want_c_down = Repr::<10>::new(
        IBig::from_str_radix("25091784786580567820099956432694059482120243581481", 10).unwrap(),
        -49,
    );
    let got = Context::<mode::Down>::new(50)
        .cosh_pi::<10>(x.repr(), None)
        .unwrap()
        .value();
    assert_eq!(got.repr(), &want_c_down);
}

/// Fixed expected endpoints for `atanh(1 - 10^-n)` / `acosh(1 + 10^-n)` at the four required
/// precisions: an argument that merely rounds onto ±1 is not the endpoint.
#[test]
fn test_hyperbolic_endpoints_compare_exactly() {
    // (p, n, atanh_sig, atanh_exp, acosh_sig, acosh_exp)
    let cases: [(usize, usize, &str, isize, &str, isize); 4] = [
        (
            20,
            35,
            "40641812717675772125",
            -18,
            "44721359549995793928",
            -37,
        ),
        (
            50,
            80,
            "92449977310041800015428274248103656588081809612331",
            -48,
            "14142135623730950488016887242096980785696718753769",
            -89,
        ),
        (
            100,
            155,
            "1787969182973185131661029537987673143731231154359100332696432523297335740609796645760927150579420775",
            -97,
            "4472135954999579392818347337462552470881236719223051448541794490821041851275609798828828816757564550",
            -177,
        ),
        (
            500,
            755,
            "86957244619553221837150039020407657665345356202454192607964162262000535696418540864689187658482156696786383921647334420197893862318663861592003981721060762576076283492831107773612961381621497828120410992919211234304500898690833525439354403982458260154135054331129934957863588721094733567590406855986654611229373754019725679826305520253872639670630183281238919108166410492289433530101586963822872111854093175113257911266321707166053142736220299767974428450118575620619975109948568832590357863285827520",
            -497,
            "44721359549995793928183473374625524708812367192230514485417944908210418512756097988288288167575645499390163523015475670085065354488941477271727202430669054177335563463837583316225532906452797131610715227008350675700068467848281288841728650781945051852544577525990348048813632235518178189969847427814594577969641772830853797881982633871540394973577688501795082659123663538429999548496030608682300719153366650249976303562788160011248417104870844711122126126856404681866639658679194927045424026834992284",
            -877,
        ),
    ];
    for (p, n, at_sig, at_exp, ac_sig, ac_exp) in cases {
        let below = DBig::from_str(&format!("0.{}", "9".repeat(n))).unwrap(); // 1 - 10^-n
        let above = DBig::from_str(&format!("1.{}1", "0".repeat(n - 1))).unwrap(); // 1 + 10^-n
        let ctx = Context::<mode::HalfEven>::new(p);
        let want_at = Repr::<10>::new(IBig::from_str_radix(at_sig, 10).unwrap(), at_exp);
        let a = ctx.atanh::<10>(below.repr(), None).unwrap().value();
        assert!(a.repr().is_finite(), "atanh(1 - 10^-{n}) at p={p} is finite, not -inf");
        assert_eq!(a.repr(), &want_at, "atanh(1 - 10^-{n}) at p={p}");

        let want_ac = Repr::<10>::new(IBig::from_str_radix(ac_sig, 10).unwrap(), ac_exp);
        let c = ctx.acosh::<10>(above.repr(), None).unwrap().value();
        assert!(
            !c.repr().significand().is_zero(),
            "acosh(1 + 10^-{n}) at p={p} is not an exact 0"
        );
        assert_eq!(c.repr(), &want_ac, "acosh(1 + 10^-{n}) at p={p}");

        // the exact endpoints keep their exact results
        let one = Repr::<10>::one();
        assert!(ctx
            .atanh::<10>(&one, None)
            .unwrap()
            .value()
            .repr()
            .is_infinite());
        assert!(ctx
            .atanh::<10>(&(-Repr::<10>::one()), None)
            .unwrap()
            .value()
            .repr()
            .is_infinite());
        assert!(ctx
            .acosh::<10>(&one, None)
            .unwrap()
            .value()
            .repr()
            .significand()
            .is_zero());
    }
}

// tanh saturates at ±1 for large |x|; this pins the mode-aware endpoint at the reported
// reproducer magnitude for all four required precisions, both signs, and every rounding mode.
#[test]
fn test_tanh_large_argument_saturation() {
    let mags = [dashu_int::UBig::from(1755648u64)];
    for &p in &[20usize, 50, 100, 500] {
        for mag in &mags {
            for &sign in &[Sign::Positive, Sign::Negative] {
                let x = Repr::<2>::new(IBig::from_parts(sign, mag.clone()), 0);
                macro_rules! check {
                    ($mode:ty, $stays:expr) => {{
                        use dashu_float::round::Rounding;
                        let r = Context::<$mode>::new(p)
                            .tanh::<2>(&x, None)
                            .unwrap_or_else(|e| panic!("tanh failed: {e:?}"));
                        let name = stringify!($mode);
                        let want = tanh_endpoint_repr(sign, p, $stays);
                        let got_adj = match &r {
                            dashu_base::Approximation::Inexact(_, adj) => *adj,
                            _ => panic!("{name} tanh(±{mag}) p={p} must be inexact"),
                        };
                        let got = r.value();
                        assert_eq!(got.repr(), &want, "{name} tanh(±{mag}) p={p}");
                        let expected_adj = if $stays {
                            Rounding::NoOp
                        } else if sign == Sign::Positive {
                            Rounding::SubOne
                        } else {
                            Rounding::AddOne
                        };
                        assert_eq!(got_adj, expected_adj, "{name} flag tanh(±{mag}) p={p}");
                        assert_eq!(got.precision(), p, "{name} endpoint lost the input precision");
                    }};
                }
                check!(mode::HalfEven, true);
                check!(mode::HalfAway, true);
                check!(mode::Away, true);
                check!(mode::Up, sign == Sign::Positive);
                check!(mode::Down, sign == Sign::Negative);
                check!(mode::Zero, false);
            }
        }
    }
}

// Below the saturation threshold the value goes through the normal Ziv path — fixed anchors
// for inputs just below the threshold at p=20 (mag 7) and p=50 (mag 17), including the exact
// Down/Up neighbors rather than only a bracket.
#[test]
fn test_tanh_below_threshold_fixed_anchor() {
    struct Case {
        mag: i64,
        p: usize,
        sig: &'static str,
        exp: isize,
        down_sig: &'static str,
        down_exp: isize,
        up_sig: &'static str,
        up_exp: isize,
    }
    let cases = [
        Case {
            mag: 7,
            p: 20,
            sig: "1048574",
            exp: -20,
            down_sig: "524287",
            down_exp: -19,
            up_sig: "1048575",
            up_exp: -20,
        },
        Case {
            mag: 17,
            p: 50,
            sig: "1125899906842620",
            exp: -50,
            down_sig: "281474976710655",
            down_exp: -48,
            up_sig: "1125899906842621",
            up_exp: -50,
        },
    ];
    for Case {
        mag,
        p,
        sig,
        exp,
        down_sig,
        down_exp,
        up_sig,
        up_exp,
    } in cases
    {
        let x = Repr::<2>::new(IBig::from(mag), 0);
        let neg_x = Repr::<2>::new(IBig::from(-mag), 0);
        let want = Repr::<2>::new(IBig::from_str_radix(sig, 10).unwrap(), exp);
        let want_neg = Repr::<2>::new(-IBig::from_str_radix(sig, 10).unwrap(), exp);
        let want_down = Repr::<2>::new(IBig::from_str_radix(down_sig, 10).unwrap(), down_exp);
        let want_up = Repr::<2>::new(IBig::from_str_radix(up_sig, 10).unwrap(), up_exp);
        let want_neg_down = Repr::<2>::new(-IBig::from_str_radix(up_sig, 10).unwrap(), up_exp);
        let want_neg_up = Repr::<2>::new(-IBig::from_str_radix(down_sig, 10).unwrap(), down_exp);
        let got = Context::<mode::HalfEven>::new(p)
            .tanh::<2>(&x, None)
            .unwrap()
            .value();
        let got_neg = Context::<mode::HalfEven>::new(p)
            .tanh::<2>(&neg_x, None)
            .unwrap()
            .value();
        assert_eq!(got.repr(), &want, "tanh({mag}) p={p}");
        assert_eq!(got_neg.repr(), &want_neg, "tanh(-{mag}) p={p}");
        let down = Context::<mode::Down>::new(p)
            .tanh::<2>(&x, None)
            .unwrap()
            .value();
        let up = Context::<mode::Up>::new(p)
            .tanh::<2>(&x, None)
            .unwrap()
            .value();
        assert_eq!(down.repr(), &want_down, "Down tanh({mag}) p={p}");
        assert_eq!(up.repr(), &want_up, "Up tanh({mag}) p={p}");
        let neg_down = Context::<mode::Down>::new(p)
            .tanh::<2>(&neg_x, None)
            .unwrap()
            .value();
        let neg_up = Context::<mode::Up>::new(p)
            .tanh::<2>(&neg_x, None)
            .unwrap()
            .value();
        assert_eq!(neg_down.repr(), &want_neg_down, "Down tanh(-{mag}) p={p}");
        assert_eq!(neg_up.repr(), &want_neg_up, "Up tanh(-{mag}) p={p}");
    }
}

/// Re-round a high-precision `HalfEven` oracle to precision `p` under mode `R`.
fn reround<R: Round, const B: Word>(hi: &FBig<mode::HalfEven, B>, p: usize) -> FBig<R, B> {
    let ctx = Context::<R>::new(p);
    ctx.add(&Repr::<B>::zero(), hi.repr()).unwrap().value()
}

/// Long-digit inputs through every hyperbolic and inverse-hyperbolic function, under
/// directed rounding: the result must match a `p + 60` HalfEven oracle re-rounded to `p`.
/// This is the directed gate for the general hyperbolic paths (the fuzz differentials are
/// nearest-mode and tolerance-based).
#[test]
fn hyper_directed_long_input_matches_oracle() {
    let args = [
        "1.000008608520579272799119633794615751764072075741189452445358800365413956109281413683821004335915587724859246904",
        "12.345678901234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890123456",
        "-0.8608520579272799119633794615751764072075741189452445358800365413956109281413683821004335915587724859246904",
    ];
    for a in args {
        let x = FBig::<mode::HalfEven, 10>::from_str(a).unwrap();
        let p = 34;
        let ctx_h = Context::<mode::HalfEven>::new(p + 60);
        let oracle_asinh = ctx_h.asinh::<10>(x.repr(), None).unwrap().value();
        let oracle_tanh = ctx_h.tanh::<10>(x.repr(), None).unwrap().value();
        let oracle_sinh = ctx_h.sinh::<10>(x.repr(), None).unwrap().value();
        let oracle_cosh = ctx_h.cosh::<10>(x.repr(), None).unwrap().value();
        let oracle_atanh = x
            .abs_cmp(&FBig::<mode::HalfEven, 10>::ONE)
            .is_lt()
            .then(|| ctx_h.atanh::<10>(x.repr(), None).unwrap().value());
        let oracle_acosh = (!x.repr().significand().is_zero() && x.repr().sign() == Sign::Positive)
            .then(|| ctx_h.acosh::<10>(x.repr(), None).unwrap().value());
        macro_rules! check {
            ($mode:ty, $f:ident, $oracle:expr) => {{
                let want = reround::<$mode, 10>(&$oracle, p);
                let got = Context::<$mode>::new(p)
                    .$f::<10>(x.repr(), None)
                    .unwrap()
                    .value();
                assert_eq!(got, want, "{} {} p={p} x={a}", stringify!($f), stringify!($mode));
            }};
        }
        check!(mode::Down, asinh, oracle_asinh);
        check!(mode::Up, asinh, oracle_asinh);
        check!(mode::Down, tanh, oracle_tanh);
        check!(mode::Up, tanh, oracle_tanh);
        check!(mode::Down, sinh, oracle_sinh);
        check!(mode::Up, sinh, oracle_sinh);
        check!(mode::Down, cosh, oracle_cosh);
        check!(mode::Up, cosh, oracle_cosh);
        if let Some(oracle) = &oracle_atanh {
            check!(mode::Down, atanh, *oracle);
            check!(mode::Up, atanh, *oracle);
        }
        if let Some(oracle) = &oracle_acosh {
            check!(mode::Down, acosh, *oracle);
            check!(mode::Up, acosh, *oracle);
        }
    }
}
