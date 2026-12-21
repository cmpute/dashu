//! Fixed and directed regression tests for complex trig, inverse trig and the ×π family.
//!
//! Correctness/rounding against MPC is owned by `fuzz/tests/cmplx_transcendental.rs`;
//! the former multi-precision self-oracle sweeps were removed per the anti-over-testing policy.

mod helpers;
use core::str::FromStr;
use dashu_base::{AbsOrd, Approximation, Sign};
use dashu_cmplx::{CBig, Context, FBig, FpError};
use dashu_float::round::{mode, ErrorBounds, Rounding};
use dashu_float::Context as FloatCtxt;
use dashu_float::Repr;
use dashu_int::{IBig, UBig};

type C = CBig<mode::HalfAway, 10>;
type F = FBig<mode::HalfAway, 10>;

#[test]
fn sin_zero_is_zero() {
    assert!(C::ZERO.sin() == C::ZERO);
}

#[test]
fn tan_zero_is_zero() {
    // tan has an exact-zero shortcut, so it works even at unlimited precision
    // (the constants are precision 0, which the Ziv loop rejects).
    assert!(C::ZERO.tan() == C::ZERO);
}

#[test]
fn pi_family_zero_inputs() {
    // The ×π family shares the exact-zero shortcuts, so it also works at unlimited precision
    assert!(C::ZERO.sin_pi() == C::ZERO);
    assert!(C::ZERO.cos_pi() == C::ONE);
    assert!(C::ZERO.tan_pi() == C::ZERO);
    let (s, c) = C::ZERO.sin_cos_pi();
    assert!(s == C::ZERO);
    assert!(c == C::ONE);
}

#[test]
fn pi_family_infinite_is_indeterminate() {
    let ctx = Context::new(53);
    let inf = C::from(F::INFINITY);
    assert_eq!(ctx.sin_pi(&inf, None), Err(FpError::Indeterminate));
    assert_eq!(ctx.cos_pi(&inf, None), Err(FpError::Indeterminate));
    assert_eq!(ctx.tan_pi(&inf, None), Err(FpError::Indeterminate));
    let (s, c) = ctx.sin_cos_pi(&inf, None);
    assert_eq!(s, Err(FpError::Indeterminate));
    assert_eq!(c, Err(FpError::Indeterminate));
}

/// The real axis: `*_pi` of a pure-real z must agree with the real ×π kernels exactly,
/// including the quarter-integer exact cases (sin_pi(1/2 + 0i) = 1 exactly, etc.).
#[test]
fn pi_family_real_axis_matches_real_kernels() {
    type HC = CBig<mode::HalfEven, 10>;
    type HF = FBig<mode::HalfEven, 10>;
    let ctx = Context::<mode::HalfEven>::new(53);
    let fctx = FloatCtxt::<mode::HalfEven>::new(53);
    for re in ["0.5", "0.25", "1.5", "2.5", "0.3", "-1.2", "3", "0.125"] {
        let x = HF::from_str(re).unwrap().with_precision(53).value();
        let z = HC::from_parts(x.clone(), HF::ZERO);

        let s = ctx.sin_pi(&z, None).unwrap().value();
        let expect = fctx.sin_pi::<10>(x.repr(), None).unwrap().value();
        assert!(s == HC::from_parts(expect, HF::ZERO), "sin_pi re={re}");
        let c = ctx.cos_pi(&z, None).unwrap().value();
        let expect = fctx.cos_pi::<10>(x.repr(), None).unwrap().value();
        assert!(c == HC::from_parts(expect, HF::ZERO), "cos_pi re={re}");
    }

    // exact quarter-integer cases land exactly
    let f53 = |v: i32| HF::from(v).with_precision(53).value();
    let half = HC::from_parts(f53(1) / 2u8, HF::ZERO);
    let s = ctx.sin_pi(&half, None).unwrap().value();
    assert!(s == HC::ONE);
    let c = ctx.cos_pi(&half, None).unwrap().value();
    assert!(c == HC::ZERO);
    let quarter = HC::from_parts(f53(1) / 4u8, HF::ZERO);
    let t = ctx.tan_pi(&quarter, None).unwrap().value();
    assert!(t == HC::ONE);

    // the real-axis pole: tan_pi(1/2 + 0i) is indeterminate (0/0 in the double-angle form)
    assert_eq!(ctx.tan_pi(&half, None), Err(FpError::Indeterminate));
}

/// Near-pole `tan`/`tan_pi`: when both double-angle denominator terms round onto `∓1`, the
/// sum collapses to an exact zero — a rounding artifact that must retry at higher guard,
/// not error (`0/0 → Indeterminate`), not panic (`x/0 →` an infinity in the part
/// arithmetic). All three shapes are pinned: tiny imaginary part (huge finite value),
/// pure-real near-pole (delegated to the real kernel), and the radian `tan` near `π/2`.
#[test]
fn tan_near_real_poles_retries_instead_of_erroring() {
    type HC = CBig<mode::HalfEven, 10>;
    type HF = FBig<mode::HalfEven, 10>;
    let ctx = Context::<mode::HalfEven>::new(53);
    let fctx = FloatCtxt::<mode::HalfEven>::new(53);

    // (1) tan_pi(0.5 + 1e-40·i): cos_pi(1) = −1 exact and cosh rounds onto 1, so the
    // denominator collapses at the first guard — the retry must recover
    // i·coth(π·1e-40) ≈ 3.183…e39·i.
    let half = HF::from_str("0.5").unwrap().with_precision(53).value();
    let tiny = HF::from_str("1e-40").unwrap().with_precision(53).value();
    let z = HC::from_parts(half, tiny.clone());
    let t53 = ctx.tan_pi(&z, None).unwrap().value();
    let (t53_re, t53_im) = t53.clone().into_parts();
    assert!(t53_re == HF::ZERO, "re = sin_pi(1)/D = 0/D");
    let lo = HF::from_str("3.18e39").unwrap();
    let hi = HF::from_str("3.19e39").unwrap();
    assert!(t53_im.abs_cmp(&lo).is_gt() && t53_im.abs_cmp(&hi).is_lt());

    // (2) pure-real near-pole: delegated to the real kernel — the exact same value
    // (previously the collapsed denominator surfaced as Err(Indeterminate)).
    let x = HF::from_str("0.50000000000000000000000000000000000000001")
        .unwrap()
        .with_precision(53)
        .value();
    let z = HC::from_parts(x.clone(), HF::ZERO);
    let t = ctx.tan_pi(&z, None).unwrap().value();
    let expect = fctx.tan_pi::<10>(x.repr(), None).unwrap().value();
    assert!(t == HC::from_parts(expect, HF::ZERO));

    // (3) both parts nonzero near the pole: tan_pi((0.5 + 1e-60) + 1e-40·i) — the shape
    // that previously panicked through the infinity quotient.
    let x = HF::from_str("0.500000000000000000000000000000000000000000000000001")
        .unwrap()
        .with_precision(53)
        .value();
    let z = HC::from_parts(x, tiny);
    let (_, t_im) = ctx.tan_pi(&z, None).unwrap().value().into_parts();
    assert!(t_im.abs_cmp(&lo).is_gt() && t_im.abs_cmp(&hi).is_lt());

    // (4) the radian twin: tan(x + 0i) with x = π/2 rounded to 53 digits — cos(2x)
    // rounds onto −1 against cosh(0) = 1.
    let x = HF::from_str("1.5707963267948966192313216916397514420985846996875529")
        .unwrap()
        .with_precision(53)
        .value();
    let z = HC::from_parts(x, HF::ZERO);
    let (t_re, t_im) = ctx.tan(&z, None).unwrap().value().into_parts();
    let huge = HF::from_str("1e50").unwrap();
    assert!(t_re.abs_cmp(&huge).is_gt(), "tan near π/2 must be huge");
    assert!(t_im == HF::ZERO);
}

/// The imaginary axis: `sin_pi(iy) = i·sinh(πy)` and `cos_pi(iy) = cosh(πy)`, exercising
/// the π-scaled hyperbolic kernel.
#[test]
fn pi_family_imaginary_axis_matches_hyperbolic() {
    type HC = CBig<mode::HalfEven, 10>;
    type HF = FBig<mode::HalfEven, 10>;
    let ctx = Context::<mode::HalfEven>::new(53);
    let fctx = FloatCtxt::<mode::HalfEven>::new(53);
    for im in ["0.5", "0.25", "-1.5", "0.3", "2", "-0.125"] {
        let y = HF::from_str(im).unwrap().with_precision(53).value();
        let z = HC::from_parts(HF::ZERO, y.clone());

        let s = ctx.sin_pi(&z, None).unwrap().value();
        let (sre, sim) = s.into_parts();
        assert!(sre == HF::ZERO, "sin_pi re({im})");
        let expect = fctx.sinh_pi::<10>(y.repr(), None).unwrap().value();
        assert!(sim == expect, "sin_pi im({im})");

        let c = ctx.cos_pi(&z, None).unwrap().value();
        let (cre, cim) = c.into_parts();
        assert!(cim == HF::ZERO, "cos_pi im({im})");
        let expect = fctx.cosh_pi::<10>(y.repr(), None).unwrap().value();
        assert!(cre == expect, "cos_pi re({im})");
    }
}

/// `tan_pi(z) = sin_pi(z)/cos_pi(z)` on generic points, and the sin²+cos² = 1 identity.
#[test]
fn pi_family_generic_identities() {
    type HC = CBig<mode::HalfEven, 10>;
    type HF = FBig<mode::HalfEven, 10>;
    let ctx = Context::<mode::HalfEven>::new(53);
    // The identity check cancels from |sin|² ≈ cosh²(π·5) ≈ 10¹³ down to 1, so its own
    // evaluation error is ~1 ulp of 10¹³ at 53 digits ≈ 10⁻³⁹ — the tolerance is set
    // comfortably above that (the parts themselves stay correctly rounded).
    let tol = HF::from_parts(IBig::from(1), -30); // 10^-30
    let tol_ratio = HF::from_parts(IBig::from(1), -40); // 10^-40
    for (re, im) in [(1, 1), (2, -3), (-1, 2), (3, 5), (-2, -1)] {
        let z = HC::from_parts(
            HF::from(re).with_precision(53).value(),
            HF::from(im).with_precision(53).value(),
        );
        let (s, c) = ctx.sin_cos_pi(&z, None);
        let s = s.unwrap().value();
        let c = c.unwrap().value();
        // sin²(zπ) + cos²(zπ) = 1
        let sum = &s.sqr() + &c.sqr();
        let (sre, sim) = sum.into_parts();
        assert!(
            (sre.clone() - HF::ONE).abs_cmp(&tol).is_le(),
            "sin²+cos² re at ({re},{im}): {sre:?}"
        );
        assert!(sim.abs_cmp(&tol).is_le(), "sin²+cos² im at ({re},{im})");
        // tan_pi = sin_pi/cos_pi (re-rooted through the ziv loop, so compare loosely)
        let t = ctx.tan_pi(&z, None).unwrap().value();
        let ratio = &s / &c;
        let diff = &t - &ratio;
        let (dre, dim) = diff.into_parts();
        let tol_scaled = s.abs() * &tol_ratio;
        assert!(dre.abs_cmp(&tol_scaled).is_le(), "tan_pi re at ({re},{im})");
        assert!(dim.abs_cmp(&tol_scaled).is_le(), "tan_pi im at ({re},{im})");
    }
}

#[test]
fn tan_infinite_is_indeterminate() {
    let inf = C::from(F::INFINITY);
    let ctx = Context::new(53);
    assert_eq!(ctx.tan(&inf, None), Err(FpError::Indeterminate));
}

#[test]
fn cos_zero_is_one() {
    assert!(C::ZERO.cos() == C::ONE);
}

#[test]
fn pythagorean_identity() {
    // sin²z + cos²z = 1
    let z = cbig!(1, 1);
    let s = z.sin();
    let co = z.cos();
    let sum = &s.sqr() + &co.sqr();
    // purely real ≈ 1, imaginary ≈ 0
    let (re, im) = sum.into_parts();
    assert!((re.clone() - F::ONE)
        .abs_cmp(&F::from_parts(1.into(), -12))
        .is_le());
    assert!(im.abs_cmp(&F::from_parts(1.into(), -12)).is_le());
}

#[test]
fn tan_large_imaginary_is_near_i() {
    // tan(x + i·100) ≈ i: real part → 0, imaginary → tanh(100) ≈ 1. The cancellation-free
    // double-angle form computes this accurately; the naive `sin/cos` division would cancel the
    // real part to noise for such a large `|Im z|` (the motivating case for the new formula).
    let (re, im) = cbig!(1, 100).tan().into_parts();
    let tol = F::from_parts(1.into(), -40);
    assert!(re.abs_cmp(&tol).is_le());
    assert!((im - F::from(1)).abs_cmp(&tol).is_le());
}

#[test]
fn sin_i_is_i_sinh_one() {
    // sin(i) = i·sinh(1) = i·1.1752… ; purely imaginary. Use a *limited*-precision input —
    // `sin` rejects unlimited precision (it would otherwise silently compute at `TRIG_GUARD`).
    let s = cbig!(0, 1).sin();
    assert!(s.re().significand().is_zero());
    assert!(!s.im().significand().is_zero());
}

#[test]
fn asin_zero_is_zero() {
    // limited-precision input (asin rejects unlimited precision)
    assert!(cbig!(0, 0).asin() == C::ZERO);
}

#[test]
fn asin_one_is_half_pi() {
    // asin(1) = π/2 (limited-precision input — asin rejects unlimited precision)
    let (re, im) = cbig!(1, 0).asin().into_parts();
    let half_pi = F::from_parts(15707963267948966i64.into(), -16)
        .with_precision(60)
        .value();
    assert!((re.clone() - half_pi)
        .abs_cmp(&F::from_parts(1.into(), -12))
        .is_le());
    assert!(im.abs_cmp(&F::from_parts(1.into(), -12)).is_le());
}

#[test]
fn acos_zero_is_half_pi() {
    // limited-precision input (acos rejects unlimited precision)
    let (re, _im) = cbig!(0, 0).acos().into_parts();
    let half_pi = F::from_parts(15707963267948966i64.into(), -16)
        .with_precision(60)
        .value();
    assert!((re - half_pi)
        .abs_cmp(&F::from_parts(1.into(), -12))
        .is_le());
}

#[test]
fn atan_one_is_quarter_pi() {
    // atan(1) = π/4 (limited-precision input — atan rejects unlimited precision)
    let (re, _im) = cbig!(1, 0).atan().into_parts();
    let quarter_pi = F::from_parts(7853981633974483i64.into(), -16)
        .with_precision(60)
        .value();
    assert!((re - quarter_pi)
        .abs_cmp(&F::from_parts(1.into(), -12))
        .is_le());
}

#[test]
fn sin_asin_roundtrip() {
    // asin(sin z) ≈ z for a small z (within the principal range)
    let z = cbig!(1, 1);
    let r = z.sin().asin();
    assert!(r == z);
}

// The trig functions reject unlimited precision. `sin`/`cos`/`tan` do so via `guard`; the
// inverse trig (`asin`/`acos`/`atan`) build their work context directly and assert explicitly
// (like `powf`). The zero shortcuts (`C::ZERO.sin()` etc.) bypass the check, as they're exact.
#[test]
#[should_panic(expected = "precision cannot be 0")]
fn complex_sin_unlimited_panics() {
    let _ = C::I.sin();
}

#[test]
#[should_panic(expected = "precision cannot be 0")]
fn complex_asin_unlimited_panics() {
    let _ = C::ONE.asin();
}

#[test]
fn sin_cos_signed_zero() {
    // Annex-G signed-zero cases for exactly-zero input: `csin(±0 ± i·0)` carries the input
    // zeros' signs per part; `ccos`'s imaginary part is the signed product `x·y` (`−0` iff the
    // two parts are opposite-signed — e.g. `ccos(-0 + i·0) = 1 - i·0`).
    let fctx = FloatCtxt::<mode::HalfAway>::new(53);
    let (neg0, pos0) = (F::from_repr(Repr::neg_zero(), fctx), F::from_repr(Repr::zero(), fctx));
    for (z, s_re_neg, s_im_neg, c_im_neg) in [
        (C::from_parts(pos0.clone(), pos0.clone()), false, false, false), // +0 + i·0
        (C::from_parts(pos0.clone(), neg0.clone()), false, true, true),   // +0 − i·0
        (C::from_parts(neg0.clone(), pos0.clone()), true, false, true),   // −0 + i·0
        (C::from_parts(neg0.clone(), neg0.clone()), true, true, false),   // −0 − i·0
    ] {
        let (s, c) = z.sin_cos();
        assert_eq!(s.re().is_neg_zero(), s_re_neg, "sin re sign for {z}");
        assert_eq!(s.im().is_neg_zero(), s_im_neg, "sin im sign for {z}");
        assert!(c.re() == &Repr::one(), "cos re is 1 for {z}");
        assert_eq!(c.im().is_neg_zero(), c_im_neg, "cos im sign for {z}");
    }
}

// The axis dispatch certifies under the outward modes: `atan(1 ± i·0) = π/4 ± i·0` — the
// real kernel is correctly rounded and the imaginary zero is exact (a zero radius, which
// the two-log difference of the general path could never produce).
#[test]
fn atan_axis_certifies_directed() {
    macro_rules! check {
        ($mode:ty) => {{
            type C = CBig<$mode, 10>;
            type F = FBig<$mode, 10>;
            let mk = |v: i32| F::from(v).with_precision(30).value();
            let got = C::from_parts(mk(1), mk(0)).atan();
            let expect = FloatCtxt::<$mode>::new(30)
                .atan(mk(1).repr(), None)
                .unwrap()
                .value();
            assert_eq!(got.re(), expect.repr());
            assert!(got.im().significand().is_zero());
        }};
    }
    check!(mode::Up);
    check!(mode::Down);
    check!(mode::Zero);
    check!(mode::HalfEven);
}

// The imaginary axis is the dispatch's other exact-zero branch: `atan(±0 + i·y) = ±0 +
// i·atanh(y)` for `|y| < 1` keeps a zero real part under every mode — and `y = ±1` are the
// branch points, where `atan` diverges in every direction, so the axis path must hand back
// to the general form (which errors, as it did before the dispatch existed). `atanh` reports
// the pole as `±∞` rather than as an error (only `|y| > 1` errors), so the `Err` arm alone
// is not a sufficient pole check.
#[test]
fn atan_imaginary_axis_and_branch_points() {
    macro_rules! check {
        ($mode:ty) => {{
            type C = CBig<$mode, 10>;
            type F = FBig<$mode, 10>;
            let ctx = Context::<$mode>::new(30);
            let fctx = FloatCtxt::<$mode>::new(30);
            let mk = |v: i32| F::from(v).with_precision(30).value();
            let half = F::from_parts(IBig::from(5), -1).with_precision(30).value();
            for sign in [1i32, -1] {
                let im = if sign < 0 {
                    -half.clone()
                } else {
                    half.clone()
                };
                // the reference is the *signed* real kernel under this mode — negating a
                // round-up result is not the round-up of the negated argument
                let want = fctx.atanh(im.repr(), None).unwrap().value();
                let got = ctx
                    .atan(&C::from_parts(mk(0), im), None)
                    .unwrap()
                    .value()
                    .clone();
                assert!(
                    got.re().significand().is_zero(),
                    "atan({sign}i/2): real part must be exactly zero"
                );
                assert_eq!(got.im(), want.repr(), "atan({sign}i/2) im");
                // The branch points carry no value: the general form's `log(0)` operand is
                // `−∞`, which the terminal-infinity model rejects — `OutOfDomain`, the same
                // error the pre-dispatch composition produced.
                let bp = C::from_parts(mk(0), mk(sign));
                assert!(
                    matches!(ctx.atan(&bp, None), Err(FpError::OutOfDomain)),
                    "atan({sign}i) must not carry a value"
                );
            }
        }};
    }
    check!(mode::Up);
    check!(mode::Down);
    check!(mode::Zero);
    check!(mode::HalfEven);
}

// `asin(±i) = ±i·asinh(1)` — the real part is *exactly* zero (the imaginary axis maps to
// the imaginary axis), which the argument fold now certifies with a zero radius: the
// componentwise gradient bound `(|y|·rad_x + |x|·rad_y)/‖z‖²` vanishes on the axis, where
// the old joint 1-Lipschitz bound `(rad_x + rad_y)/‖z‖` kept a kernel-error radius on the
// angle and dead-locked under the strict zero-candidate certification.
#[test]
fn asin_pure_imaginary_real_part_is_exact() {
    // Rungs: bit precisions at base 2, digit precisions at base 10, picked to span the
    // same significand widths (7 ≈ 20 bits, …) so both bases cover the same paths.
    macro_rules! sweep {
        ($base:literal, $name:literal, $precs:expr) => {{
            type C2 = CBig<mode::HalfEven, $base>;
            type F2 = FBig<mode::HalfEven, $base>;
            for p in $precs {
                let ctx = Context::<mode::HalfEven>::new(p);
                for sign in [1i64, -1] {
                    let z = C2::from_parts(
                        F2::from_parts(IBig::ZERO, 0),
                        F2::from_parts(IBig::from(sign), 0),
                    );
                    let r = ctx.asin(&z, None).unwrap().value();
                    assert!(
                        r.re().significand().is_zero(),
                        "[$name] asin({sign}i) @p={p}: real part must be exactly zero"
                    );
                    let want = if sign == 1 {
                        Sign::Positive
                    } else {
                        Sign::Negative
                    };
                    assert_eq!(r.im().sign(), want, "[$name] asin({sign}i) @p={p}: imaginary sign");
                }
            }
        }};
    }
    sweep!(2, "base 2", [20, 50, 500]);
    sweep!(10, "base 10", [7, 17, 160]);
}

/// The expected saturation endpoint: `±1` when the mode stays, else the largest p-bit
/// significand just inside it (`±(2^p − 1) × 2^{−p}`).
fn near_one_repr(sign: Sign, p: usize, stays: bool) -> Repr<2> {
    if stays {
        if sign == Sign::Positive {
            Repr::one()
        } else {
            Repr::neg_one()
        }
    } else {
        let next_mag = (UBig::from(1u8) << p) - UBig::from(1u8);
        Repr::new(IBig::from_parts(sign, next_mag), -(p as isize))
    }
}

// tan's imaginary part saturates at sign(Im z)·(1 − δ), δ < 4·e^{−2|y|} below half an ulp,
// for a large |Im z| — and `tanh = −i·tan(i·z)` of a large real part lands on the same path.
// The componentwise division's working-precision mid collapses onto exactly ±1 (the boundary
// of a one-sided directed preimage), so the Ziv loop used to climb toward ~2|y|/ln 2 working
// digits — an effective hang under directed modes at |y| = 10⁵ (and minutes at ±1755648).
// Such inputs now pin the mode-aware endpoint, while the tiny other component stays exact.
#[test]
fn tan_tanh_large_imaginary_saturation() {
    let mags = [1755648i64, 100000i64]; // the reported repro magnitude + a decade probe
    for &p in &[20usize, 50, 100, 500] {
        for &mag in &mags {
            for &sign in &[Sign::Positive, Sign::Negative] {
                let y = Repr::<2>::new(
                    if sign == Sign::Positive {
                        IBig::from(mag)
                    } else {
                        -IBig::from(mag)
                    },
                    0,
                );
                // `stays` per mode for a value sign·(1 − δ): nearest and the outward-directed
                // mode keep ±1; toward-zero modes step one ulp in.
                macro_rules! check {
                    ($mode:ty, $stays:expr) => {{
                        let ctx = Context::<$mode>::new(p);
                        let name = stringify!($mode);
                        // the flag is the adjustment to the truncated all-nines significand
                        let expected_adj = if !$stays {
                            Rounding::NoOp
                        } else if sign == Sign::Positive {
                            Rounding::AddOne
                        } else {
                            Rounding::SubOne
                        };
                        // `combine_parts` collapses an all-NoOp pair to `Exact` (the flag
                        // channel carries the per-component ulp *adjustment*, not exactness),
                        // so the endpoint's Inexact-NoOp case surfaces as `Exact` here.
                        let expected_flag = if expected_adj == Rounding::NoOp {
                            None
                        } else {
                            Some((Rounding::NoOp, expected_adj))
                        };
                        let want = near_one_repr(sign, p, $stays);

                        // tan(0 + iy): im saturates to the endpoint, re = +0 exactly.
                        let z = CBig::new(Repr::<2>::zero(), y.clone(), ctx);
                        let t = ctx
                            .tan::<2>(&z, None)
                            .unwrap_or_else(|e| panic!("tan failed: {e:?}"));
                        let t_flag = match &t {
                            Approximation::Inexact(_, f) => Some(*f),
                            Approximation::Exact(_) => None,
                        };
                        let t = t.value();
                        assert!(
                            t.re().is_pos_zero(),
                            "{name} tan(i·±{mag}) p={p}: real part must be an exact +0"
                        );
                        assert_eq!(
                            t.im(),
                            &want,
                            "{name} tan(i·±{mag}) p={p}: imaginary endpoint"
                        );
                        // the endpoint part carries the input context through `combine_parts`
                        assert_eq!(
                            t.precision(),
                            p,
                            "{name} tan(i·±{mag}) p={p}: endpoint lost the input precision"
                        );
                        assert_eq!(
                            t_flag, expected_flag,
                            "{name} tan(i·±{mag}) p={p}: flags"
                        );

                        // tanh(x + 0i) = −i·tan(ix): re saturates to the endpoint (same
                        // table — the rotation preserves the component values), im = +0.
                        let z = CBig::new(y.clone(), Repr::<2>::zero(), ctx);
                        let h = ctx
                            .tanh::<2>(&z, None)
                            .unwrap_or_else(|e| panic!("tanh failed: {e:?}"));
                        let h_flag = match &h {
                            Approximation::Inexact(_, f) => Some(*f),
                            Approximation::Exact(_) => None,
                        };
                        let h = h.value();
                        assert_eq!(
                            h.re(),
                            &want,
                            "{name} tanh(±{mag}) p={p}: real endpoint"
                        );
                        // the endpoint part carries the input context through the rotation
                        assert_eq!(
                            h.precision(),
                            p,
                            "{name} tanh(±{mag}) p={p}: endpoint lost the input precision"
                        );
                        assert!(
                            h.im().is_pos_zero(),
                            "{name} tanh(±{mag}) p={p}: imaginary part must be an exact +0"
                        );
                        assert_eq!(
                            h_flag,
                            expected_flag.map(|(_, adj)| (adj, Rounding::NoOp)),
                            "{name} tanh(±{mag}) p={p}: flags"
                        );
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

/// The saturated `tan` path still computes the tiny other component through its own single-part
/// Ziv loop: for tan(3 + i·10⁵) the real part is nonzero (≈ −7.09e−86860), not a saturated zero.
/// Fixed directed anchors at the four required precisions pin the exact rounded real part.
#[test]
fn tan_large_imaginary_real_part_fixed_anchor() {
    let x = Repr::<2>::new(IBig::from(3), 0);
    let y = Repr::<2>::new(IBig::from(100000), 0);
    // (p, Down (sig, exp), Up (sig, exp)), base 2; sig is a decimal integer.
    let cases: [(usize, &str, isize, &str, isize); 4] = [
        (20, "-582665", -288559, "-72833", -288556),
        (
            50,
            "-312815679597245",
            -288588,
            "-625631359194489",
            -288589,
        ),
        (
            100,
            "-352199144517450002384027229405",
            -288638,
            "-704398289034900004768054458809",
            -288639,
        ),
        (
            500,
            "-1818932395984997536910573718232181176088847613936856997531272065983633528296733989833422895368187374998419990483317043321918622287455955476588565194055",
            -289039,
            "-909466197992498768455286859116090588044423806968428498765636032991816764148366994916711447684093687499209995241658521660959311143727977738294282597027",
            -289038,
        ),
    ];
    for (p, down_sig, down_exp, up_sig, up_exp) in cases {
        let want_down = Repr::<2>::new(IBig::from_str_radix(down_sig, 10).unwrap(), down_exp);
        let want_up = Repr::<2>::new(IBig::from_str_radix(up_sig, 10).unwrap(), up_exp);
        assert!(!want_down.significand().is_zero() && !want_up.significand().is_zero());
        let ctx_down = Context::<mode::Down>::new(p);
        let t_down = ctx_down
            .tan::<2>(&CBig::new(x.clone(), y.clone(), ctx_down), None)
            .unwrap()
            .value();
        assert_eq!(t_down.re(), &want_down, "Down tan(3 + i·10⁵) real part p={p}");
        let ctx_up = Context::<mode::Up>::new(p);
        let t_up = ctx_up
            .tan::<2>(&CBig::new(x.clone(), y.clone(), ctx_up), None)
            .unwrap()
            .value();
        assert_eq!(t_up.re(), &want_up, "Up tan(3 + i·10⁵) real part p={p}");
        assert!(t_down.re() < t_up.re(), "Down must be below Up at p={p}");
    }
}

// `tan` rejects an unlimited context up front, like every other transcendental — the contract
// must not depend on the saturation gate path still reaching the Ziv driver's own rejection.
#[test]
#[should_panic(expected = "precision cannot be 0")]
fn tan_unlimited_precision_panics_even_on_the_saturated_path() {
    let ctx = Context::<mode::HalfEven>::new(0);
    let z = CBig::new(Repr::<2>::zero(), Repr::<2>::new(IBig::from(100000), 0), ctx);
    let _result = ctx.tan::<2>(&z, None);
}

/// The ×π family under directed modes at fixed anchors: generic, quarter-integer and near-pole
/// points, with recorded expected complex representations at the tested precisions. The complex
/// ×π family has no directed fuzz differential (only nearest-mode fuzz with tolerance), so these
/// fixed anchors are its directed crate-level check.
#[test]
fn pi_family_directed_fixed_anchor() {
    struct Case {
        p: usize,
        re_s: &'static str,
        im_s: &'static str,
        mode: &'static str,
        op: &'static str,
        re_sig: &'static str,
        re_exp: isize,
        im_sig: &'static str,
        im_exp: isize,
    }
    type F10 = FBig<mode::HalfEven, 10>;
    let cases = [
        Case {
            p: 16,
            re_s: "0.3",
            im_s: "0.2",
            mode: "Down",
            op: "sin",
            re_sig: "974033881027733",
            re_exp: -15,
            im_sig: "3941006060677481",
            im_exp: -16,
        },
        Case {
            p: 16,
            re_s: "0.3",
            im_s: "0.2",
            mode: "Down",
            op: "cos",
            re_sig: "7076770382847621",
            re_exp: -16,
            im_sig: "-5424329490383806",
            im_exp: -16,
        },
        Case {
            p: 16,
            re_s: "0.3",
            im_s: "0.2",
            mode: "Down",
            op: "tan",
            re_sig: "5981184366463663",
            re_exp: -16,
            im_sig: "101534982012929",
            im_exp: -14,
        },
        Case {
            p: 16,
            re_s: "0.3",
            im_s: "0.2",
            mode: "Up",
            op: "sin",
            re_sig: "9740338810277331",
            re_exp: -16,
            im_sig: "3941006060677482",
            im_exp: -16,
        },
        Case {
            p: 16,
            re_s: "0.3",
            im_s: "0.2",
            mode: "Up",
            op: "cos",
            re_sig: "7076770382847622",
            re_exp: -16,
            im_sig: "-5424329490383805",
            im_exp: -16,
        },
        Case {
            p: 16,
            re_s: "0.3",
            im_s: "0.2",
            mode: "Up",
            op: "tan",
            re_sig: "5981184366463664",
            re_exp: -16,
            im_sig: "1015349820129291",
            im_exp: -15,
        },
        Case {
            p: 34,
            re_s: "0.5",
            im_s: "1e-8",
            mode: "Down",
            op: "sin",
            re_sig: "1000000000000000493480220054467971",
            re_exp: -33,
            im_sig: "0",
            im_exp: 0,
        },
        Case {
            p: 34,
            re_s: "0.5",
            im_s: "1e-8",
            mode: "Down",
            op: "cos",
            re_sig: "0",
            re_exp: 0,
            im_sig: "-3141592653589793755233921388276532",
            im_exp: -41,
        },
        Case {
            p: 34,
            re_s: "0.5",
            im_s: "1e-8",
            mode: "Down",
            op: "tan",
            re_sig: "0",
            re_exp: 0,
            im_sig: "3183098861837907762575226464047964",
            im_exp: -26,
        },
        Case {
            p: 34,
            re_s: "0.5",
            im_s: "1e-8",
            mode: "Up",
            op: "sin",
            re_sig: "1000000000000000493480220054467972",
            re_exp: -33,
            im_sig: "0",
            im_exp: 0,
        },
        Case {
            p: 34,
            re_s: "0.5",
            im_s: "1e-8",
            mode: "Up",
            op: "cos",
            re_sig: "0",
            re_exp: 0,
            im_sig: "-3141592653589793755233921388276531",
            im_exp: -41,
        },
        Case {
            p: 34,
            re_s: "0.5",
            im_s: "1e-8",
            mode: "Up",
            op: "tan",
            re_sig: "0",
            re_exp: 0,
            im_sig: "3183098861837907762575226464047965",
            im_exp: -26,
        },
        Case {
            p: 50,
            re_s: "0.3",
            im_s: "0.2",
            mode: "Down",
            op: "sin",
            re_sig: "97403388102773307521897900384917283963625973677034",
            re_exp: -50,
            im_sig: "39410060606774810024731834951233056521182359590358",
            im_exp: -50,
        },
        Case {
            p: 50,
            re_s: "0.3",
            im_s: "0.2",
            mode: "Down",
            op: "cos",
            re_sig: "7076770382847621110733194789826119717865516854933",
            re_exp: -49,
            im_sig: "-54243294903838055726530306665344579679957479708592",
            im_exp: -50,
        },
        Case {
            p: 50,
            re_s: "0.3",
            im_s: "0.2",
            mode: "Down",
            op: "tan",
            re_sig: "59811843664636634887959083831795158458246722667688",
            re_exp: -50,
            im_sig: "10153498201292907141854234152976895091247131711134",
            im_exp: -49,
        },
        Case {
            p: 50,
            re_s: "0.3",
            im_s: "0.2",
            mode: "Up",
            op: "sin",
            re_sig: "97403388102773307521897900384917283963625973677035",
            re_exp: -50,
            im_sig: "39410060606774810024731834951233056521182359590359",
            im_exp: -50,
        },
        Case {
            p: 50,
            re_s: "0.3",
            im_s: "0.2",
            mode: "Up",
            op: "cos",
            re_sig: "70767703828476211107331947898261197178655168549331",
            re_exp: -50,
            im_sig: "-54243294903838055726530306665344579679957479708591",
            im_exp: -50,
        },
        Case {
            p: 50,
            re_s: "0.3",
            im_s: "0.2",
            mode: "Up",
            op: "tan",
            re_sig: "59811843664636634887959083831795158458246722667689",
            re_exp: -50,
            im_sig: "10153498201292907141854234152976895091247131711135",
            im_exp: -49,
        },
        Case {
            p: 16,
            re_s: "0.25",
            im_s: "-1.5",
            mode: "Down",
            op: "sin",
            re_sig: "3935995409139887",
            re_exp: -14,
            im_sig: "-3935360194540047",
            im_exp: -14,
        },
        Case {
            p: 16,
            re_s: "0.25",
            im_s: "-1.5",
            mode: "Up",
            op: "sin",
            re_sig: "3935995409139888",
            re_exp: -14,
            im_sig: "-3935360194540046",
            im_exp: -14,
        },
        Case {
            p: 16,
            re_s: "0.25",
            im_s: "-1.5",
            mode: "Down",
            op: "cos",
            re_sig: "3935995409139887",
            re_exp: -14,
            im_sig: "3935360194540046",
            im_exp: -14,
        },
        Case {
            p: 16,
            re_s: "0.25",
            im_s: "-1.5",
            mode: "Up",
            op: "cos",
            re_sig: "3935995409139888",
            re_exp: -14,
            im_sig: "3935360194540047",
            im_exp: -14,
        },
        Case {
            p: 16,
            re_s: "0.25",
            im_s: "-1.5",
            mode: "Down",
            op: "tan",
            re_sig: "1613990340895121",
            re_exp: -19,
            im_sig: "-9999999869751759",
            im_exp: -16,
        },
        Case {
            p: 16,
            re_s: "0.25",
            im_s: "-1.5",
            mode: "Up",
            op: "tan",
            re_sig: "1613990340895122",
            re_exp: -19,
            im_sig: "-9999999869751758",
            im_exp: -16,
        },
        Case {
            p: 34,
            re_s: "0.25",
            im_s: "-1.5",
            mode: "Down",
            op: "sin",
            re_sig: "3935995409139887299058630167230275",
            re_exp: -32,
            im_sig: "-3935360194540046014714590503697531",
            im_exp: -32,
        },
        Case {
            p: 34,
            re_s: "0.25",
            im_s: "-1.5",
            mode: "Up",
            op: "sin",
            re_sig: "3935995409139887299058630167230276",
            re_exp: -32,
            im_sig: "-393536019454004601471459050369753",
            im_exp: -31,
        },
        Case {
            p: 34,
            re_s: "0.25",
            im_s: "-1.5",
            mode: "Down",
            op: "cos",
            re_sig: "3935995409139887299058630167230275",
            re_exp: -32,
            im_sig: "393536019454004601471459050369753",
            im_exp: -31,
        },
        Case {
            p: 34,
            re_s: "0.25",
            im_s: "-1.5",
            mode: "Up",
            op: "cos",
            re_sig: "3935995409139887299058630167230276",
            re_exp: -32,
            im_sig: "3935360194540046014714590503697531",
            im_exp: -32,
        },
        Case {
            p: 34,
            re_s: "0.25",
            im_s: "-1.5",
            mode: "Down",
            op: "tan",
            re_sig: "1613990340895121701222974004680552",
            re_exp: -37,
            im_sig: "-9999999869751758126632216514947392",
            im_exp: -34,
        },
        Case {
            p: 34,
            re_s: "0.25",
            im_s: "-1.5",
            mode: "Up",
            op: "tan",
            re_sig: "1613990340895121701222974004680553",
            re_exp: -37,
            im_sig: "-9999999869751758126632216514947391",
            im_exp: -34,
        },
        Case {
            p: 50,
            re_s: "0.25",
            im_s: "-1.5",
            mode: "Down",
            op: "sin",
            re_sig: "3935995409139887299058630167230275495936425953177",
            re_exp: -47,
            im_sig: "-39353601945400460147145905036975301739373714313465",
            im_exp: -48,
        },
        Case {
            p: 50,
            re_s: "0.25",
            im_s: "-1.5",
            mode: "Up",
            op: "sin",
            re_sig: "39359954091398872990586301672302754959364259531771",
            re_exp: -48,
            im_sig: "-39353601945400460147145905036975301739373714313464",
            im_exp: -48,
        },
        Case {
            p: 50,
            re_s: "0.25",
            im_s: "-1.5",
            mode: "Down",
            op: "cos",
            re_sig: "3935995409139887299058630167230275495936425953177",
            re_exp: -47,
            im_sig: "39353601945400460147145905036975301739373714313464",
            im_exp: -48,
        },
        Case {
            p: 50,
            re_s: "0.25",
            im_s: "-1.5",
            mode: "Up",
            op: "cos",
            re_sig: "39359954091398872990586301672302754959364259531771",
            re_exp: -48,
            im_sig: "39353601945400460147145905036975301739373714313465",
            im_exp: -48,
        },
        Case {
            p: 50,
            re_s: "0.25",
            im_s: "-1.5",
            mode: "Down",
            op: "tan",
            re_sig: "16139903408951217012229740046805525895155943327227",
            re_exp: -53,
            im_sig: "-99999998697517581266322165149473913991723086270405",
            im_exp: -50,
        },
        Case {
            p: 50,
            re_s: "0.25",
            im_s: "-1.5",
            mode: "Up",
            op: "tan",
            re_sig: "16139903408951217012229740046805525895155943327228",
            re_exp: -53,
            im_sig: "-99999998697517581266322165149473913991723086270404",
            im_exp: -50,
        },
    ];
    fn check<M: ErrorBounds>(
        p: usize,
        re_r: &Repr<10>,
        im_r: &Repr<10>,
        op: &str,
        want_re: &Repr<10>,
        want_im: &Repr<10>,
        tag: &str,
    ) {
        let ctx = Context::<M>::new(p);
        let zd = CBig::<M, 10>::from_parts(
            FBig::<M, 10>::from_repr(re_r.clone(), FloatCtxt::<M>::new(0)),
            FBig::<M, 10>::from_repr(im_r.clone(), FloatCtxt::<M>::new(0)),
        );
        let got = match op {
            "sin" => ctx.sin_pi(&zd, None).unwrap().value(),
            "cos" => ctx.cos_pi(&zd, None).unwrap().value(),
            "tan" => ctx.tan_pi(&zd, None).unwrap().value(),
            _ => panic!("unknown op {op}"),
        };
        assert_eq!(got.re(), want_re, "{op}_pi re {tag}");
        assert_eq!(got.im(), want_im, "{op}_pi im {tag}");
    }
    for Case {
        p,
        re_s,
        im_s,
        mode,
        op,
        re_sig,
        re_exp,
        im_sig,
        im_exp,
    } in cases
    {
        let re_r = F10::from_str(re_s)
            .unwrap()
            .with_precision(p)
            .value()
            .repr()
            .clone();
        let im_r = F10::from_str(im_s)
            .unwrap()
            .with_precision(p)
            .value()
            .repr()
            .clone();
        let want_re = Repr::<10>::new(IBig::from_str_radix(re_sig, 10).unwrap(), re_exp);
        let want_im = Repr::<10>::new(IBig::from_str_radix(im_sig, 10).unwrap(), im_exp);
        let tag = format!("p={p} z=({re_s},{im_s}) {mode}");
        match mode {
            "Down" => check::<mode::Down>(p, &re_r, &im_r, op, &want_re, &want_im, &tag),
            "Up" => check::<mode::Up>(p, &re_r, &im_r, op, &want_re, &want_im, &tag),
            _ => panic!("unknown mode {mode}"),
        }
    }
}

/// Base-2 precision anchors for the ×π family at z = 1/4 + i, covering the four required
/// significand widths (20/50/100/500 bits) with exact fixed expected values.
#[test]
fn pi_family_base2_fixed_anchors() {
    struct Case {
        p: usize,
        op: &'static str,
        re_sig: &'static str,
        re_exp: isize,
        im_sig: &'static str,
        im_exp: isize,
    }
    let cases = [
        Case {
            p: 20,
            op: "sin",
            re_sig: "268591",
            re_exp: -15,
            im_sig: "133795",
            im_exp: -14,
        },
        Case {
            p: 20,
            op: "cos",
            re_sig: "268591",
            re_exp: -15,
            im_sig: "-133795",
            im_exp: -14,
        },
        Case {
            p: 20,
            op: "tan",
            re_sig: "250643",
            re_exp: -26,
            im_sig: "1048569",
            im_exp: -20,
        },
        Case {
            p: 50,
            op: "sin",
            re_sig: "288397458583207",
            re_exp: -45,
            im_sig: "287322334839479",
            im_exp: -45,
        },
        Case {
            p: 50,
            op: "cos",
            re_sig: "288397458583207",
            re_exp: -45,
            im_sig: "-287322334839479",
            im_exp: -45,
        },
        Case {
            p: 50,
            op: "tan",
            re_sig: "33640740245845",
            re_exp: -53,
            im_sig: "1125892054073141",
            im_exp: -50,
        },
        Case {
            p: 100,
            op: "sin",
            re_sig: "649413343504964167742716027135",
            re_exp: -96,
            im_sig: "646992380059149727086115128543",
            im_exp: -96,
        },
        Case {
            p: 100,
            op: "cos",
            re_sig: "649413343504964167742716027135",
            re_exp: -96,
            im_sig: "-646992380059149727086115128543",
            im_exp: -96,
        },
        Case {
            p: 100,
            op: "tan",
            re_sig: "1212035401885241688589602623759",
            re_exp: -108,
            im_sig: "1267641758795800403974067412415",
            im_exp: -100,
        },
        Case {
            p: 500,
            op: "sin",
            re_sig: "1676947527093705412335751409330554386738821075601523499839919467282760520589721520952859097866157805793471308047785635249084182161609201284663992193329",
            re_exp: -496,
            im_sig: "417673998632724552705230307929078307467128407790210378101394817637300999497267909769519673107743534248676127518687917024752107504063216083628135595693",
            im_exp: -494,
        },
        Case {
            p: 500,
            op: "cos",
            re_sig: "1676947527093705412335751409330554386738821075601523499839919467282760520589721520952859097866157805793471308047785635249084182161609201284663992193329",
            re_exp: -496,
            im_sig: "-417673998632724552705230307929078307467128407790210378101394817637300999497267909769519673107743534248676127518687917024752107504063216083628135595693",
            im_exp: -494,
        },
        Case {
            p: 500,
            op: "tan",
            re_sig: "782444567188795651937976729898075105317756196368182185478702881370589689037004627808622690539393887043784636885498631134295470895240813372830320036597",
            re_exp: -506,
            im_sig: "102292743034635311797508692997918924193771793330645474864964442150119837641394290510584527861403658563936071517102064489128859570265052100959139900061",
            im_exp: -495,
        },
    ];
    for Case {
        p,
        op,
        re_sig,
        re_exp,
        im_sig,
        im_exp,
    } in cases
    {
        let re = FBig::<mode::HalfEven, 2>::from_parts(1.into(), -2)
            .with_precision(p)
            .value();
        let im = FBig::<mode::HalfEven, 2>::from_parts(1.into(), 0)
            .with_precision(p)
            .value();
        let z = CBig::from_parts(re, im);
        let got = match op {
            "sin" => z.sin_pi(),
            "cos" => z.cos_pi(),
            "tan" => z.tan_pi(),
            _ => panic!("unknown op {op}"),
        };
        let want_re = Repr::<2>::new(IBig::from_str_radix(re_sig, 10).unwrap(), re_exp);
        let want_im = Repr::<2>::new(IBig::from_str_radix(im_sig, 10).unwrap(), im_exp);
        assert_eq!(got.re(), &want_re, "{op}_pi base 2 re p={p}");
        assert_eq!(got.im(), &want_im, "{op}_pi base 2 im p={p}");
    }
}

/// Additional base-2 ×π anchors at the integer points (3, 4) and (-2, 1) for p = 20, 50, 100.
#[test]
fn pi_family_base2_extra_fixed_anchors() {
    struct Case {
        p: usize,
        re: i64,
        im: i64,
        op: &'static str,
        re_sig: &'static str,
        re_exp: isize,
        im_sig: &'static str,
        im_exp: isize,
    }
    let cases = [
        Case {
            p: 20,
            re: 3,
            im: 4,
            op: "sin",
            re_sig: "0",
            re_exp: 0,
            im_sig: "-573503",
            im_exp: -2,
        },
        Case {
            p: 20,
            re: 3,
            im: 4,
            op: "cos",
            re_sig: "-573503",
            re_exp: -2,
            im_sig: "0",
            im_exp: -1,
        },
        Case {
            p: 20,
            re: 3,
            im: 4,
            op: "tan",
            re_sig: "0",
            re_exp: 0,
            im_sig: "1",
            im_exp: 0,
        },
        Case {
            p: 20,
            re: -2,
            im: 1,
            op: "sin",
            re_sig: "0",
            re_exp: -1,
            im_sig: "378429",
            im_exp: -15,
        },
        Case {
            p: 20,
            re: -2,
            im: 1,
            op: "cos",
            re_sig: "379845",
            re_exp: -15,
            im_sig: "0",
            im_exp: 0,
        },
        Case {
            p: 20,
            re: -2,
            im: 1,
            op: "tan",
            re_sig: "0",
            re_exp: -1,
            im_sig: "1044667",
            im_exp: -20,
        },
        Case {
            p: 50,
            re: 3,
            im: 4,
            op: "sin",
            re_sig: "0",
            re_exp: 0,
            im_sig: "-307896877998001",
            im_exp: -31,
        },
        Case {
            p: 50,
            re: 3,
            im: 4,
            op: "cos",
            re_sig: "-153948439002745",
            re_exp: -30,
            im_sig: "0",
            im_exp: -1,
        },
        Case {
            p: 50,
            re: 3,
            im: 4,
            op: "tan",
            re_sig: "0",
            re_exp: 0,
            im_sig: "1125899906815239",
            im_exp: -50,
        },
        Case {
            p: 50,
            re: -2,
            im: 1,
            op: "sin",
            re_sig: "0",
            re_exp: -1,
            im_sig: "406335142702695",
            im_exp: -45,
        },
        Case {
            p: 50,
            re: -2,
            im: 1,
            op: "cos",
            re_sig: "398296481721",
            re_exp: -35,
            im_sig: "0",
            im_exp: 0,
        },
        Case {
            p: 50,
            re: -2,
            im: 1,
            op: "tan",
            re_sig: "0",
            re_exp: -1,
            im_sig: "560851318903425",
            im_exp: -49,
        },
        Case {
            p: 100,
            re: 3,
            im: 4,
            op: "sin",
            re_sig: "0",
            re_exp: 0,
            im_sig: "-346661066255083834038158355109",
            im_exp: -81,
        },
        Case {
            p: 100,
            re: 3,
            im: 4,
            op: "cos",
            re_sig: "-693322132527031420941343798075",
            re_exp: -82,
            im_sig: "0",
            im_exp: -1,
        },
        Case {
            p: 100,
            re: 3,
            im: 4,
            op: "tan",
            re_sig: "0",
            re_exp: 0,
            im_sig: "1267650600197396192172293464711",
            im_exp: -100,
        },
        Case {
            p: 100,
            re: -2,
            im: 1,
            op: "sin",
            re_sig: "0",
            re_exp: -1,
            im_sig: "914985398631697559846271962689",
            im_exp: -96,
        },
        Case {
            p: 100,
            re: -2,
            im: 1,
            op: "cos",
            re_sig: "459204578985388921716622190765",
            re_exp: -95,
            im_sig: "0",
            im_exp: 0,
        },
        Case {
            p: 100,
            re: -2,
            im: 1,
            op: "tan",
            re_sig: "0",
            re_exp: -1,
            im_sig: "1262924895411857978980841209803",
            im_exp: -100,
        },
    ];
    for Case {
        p,
        re,
        im,
        op,
        re_sig,
        re_exp,
        im_sig,
        im_exp,
    } in cases
    {
        let re = FBig::<mode::HalfEven, 2>::from_parts(IBig::from(re), 0)
            .with_precision(p)
            .value();
        let im = FBig::<mode::HalfEven, 2>::from_parts(IBig::from(im), 0)
            .with_precision(p)
            .value();
        let z = CBig::from_parts(re, im);
        let got = match op {
            "sin" => z.sin_pi(),
            "cos" => z.cos_pi(),
            "tan" => z.tan_pi(),
            _ => panic!("unknown op {op}"),
        };
        let want_re = Repr::<2>::new(IBig::from_str_radix(re_sig, 10).unwrap(), re_exp);
        let want_im = Repr::<2>::new(IBig::from_str_radix(im_sig, 10).unwrap(), im_exp);
        assert_eq!(got.re(), &want_re, "{op}_pi base 2 re p={p}");
        assert_eq!(got.im(), &want_im, "{op}_pi base 2 im p={p}");
    }
}
