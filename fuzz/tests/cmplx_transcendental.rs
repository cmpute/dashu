//! Differential / fuzz tests for `dashu-cmplx::CBig` transcendentals against `rug::Complex` (GNU MPC)
//! across the [`fuzz::fuzz_precisions_bits`] sweep (default 50/100/500/1000 bits).
//!
//! Companion to `cmplx_random.rs` (which covers field arithmetic mul/div/sqr). Here: exp, log, sqrt,
//! sin, cos, tan, asin, acos, atan, the hyperbolic sinh/cosh/sinh_cosh/tanh/asinh/acosh/atanh,
//! powf, and the error function family erf/erfc/erfcx/erfi (against a series reference — rug has
//! direct MPC methods for all the others, no gaps).
//! Reuses the shared `fuzz::cmplx` build/compare helpers (`pair`, `complex_finite`, `close_at`).
//! `close_at` compares per-component to `CLOSE_K × 2^-prec × scale` ulps (not via f64, which would
//! be meaningless above 53 bits). All `#[ignore]`d (manual, release-time). Inputs are modest-magnitude
//! finite `f64` pairs, so results stay finite and `complex_finite` rarely skips.
//!
//! Run with: `cargo test --manifest-path fuzz/Cargo.toml --test cmplx_transcendental -- --ignored --nocapture`
//! (override the precision sweep with `FUZZ_PRECISIONS=53`, case count with `PROPTEST_CASES=N`.)

use dashu::base::Sign;
use dashu::float::FBig;
use dashu::integer::IBig;
use fuzz::cmplx::*;
use proptest::prelude::*;
use rug::ops::Pow;

/// Unwrap a `CfpResult<CBig>` to its `CBig` value, or skip this precision on error (e.g. tan at a
/// zero of cos, powf singularities).
macro_rules! cmplx_ok {
    ($e:expr) => {
        match $e {
            Ok(v) => v.value(),
            Err(_) => continue,
        }
    };
}

/// CBig with both parts ±0 (all four sign combinations) — reaches the Annex-G signed-zero
/// shortcuts that the nonzero `f64_part` strategy never hits.
fn zero_pair() -> impl Strategy<Value = (f64, f64)> {
    (prop::bool::ANY, prop::bool::ANY).prop_map(|(neg_re, neg_im)| {
        (
            if neg_re { -0.0f64 } else { 0.0f64 },
            if neg_im { -0.0f64 } else { 0.0f64 },
        )
    })
}

proptest! {
    #![proptest_config(fuzz::fuzz_config())]

    /// exp(z): **directed, bit-exact vs MPC** (the `directed_eq` straddle contract; see
    /// `cbig_sqrt_fuzz` for the exact-input / mode-rounds-result setup). Only genuinely
    /// non-finite results skip (overflow saturates to the Riemann point on both sides).
    #[test]
    #[ignore]
    fn cbig_exp_fuzz(zre in f64_part(), zim in f64_part()) {
        use dashu::complex::CBig;
        use dashu::float::round::{mode::{Down, HalfEven, Up, Zero}};
        for prec in fuzz::sampled_precisions_bits(fuzz::case_key(&[&zre, &zim])) {
            let zh = rug::Complex::with_val(ref_bits(prec), (zre, zim));
            let hi = zh.exp();
            macro_rules! check {
                ($mode:ty, $name:literal) => {{
                    let z = CBig::<$mode, 2>::from_parts(
                        FBig::<$mode, 2>::try_from(zre).unwrap(),
                        FBig::<$mode, 2>::try_from(zim).unwrap(),
                    );
                    let d = dashu::complex::Context::<$mode>::new(prec as usize)
                        .exp(&z, None)
                        .unwrap()
                        .value()
                        .clone();
                    if !d.is_finite() && !hi.real().is_finite() { continue; }
                    assert!(
                        directed_eq(&d, &hi, prec),
                        "exp[{name}] zre={zre} zim={zim} prec={prec} d={d:?}",
                        name = $name
                    );
                }};
            }
            check!(Up, "up");
            check!(Down, "down");
            check!(Zero, "zero");
            check!(HalfEven, "half");
        }
    }

    /// log(z): **directed, bit-exact vs MPC** (the `directed_eq` straddle contract; see
    /// `cbig_sqrt_fuzz` for the exact-input / mode-rounds-result setup).
    #[test]
    #[ignore]
    fn cbig_log_fuzz(zre in f64_part(), zim in f64_part()) {
        use dashu::complex::CBig;
        use dashu::float::round::{mode::{Down, HalfEven, Up, Zero}};
        for prec in fuzz::sampled_precisions_bits(fuzz::case_key(&[&zre, &zim])) {
            let zh = rug::Complex::with_val(ref_bits(prec), (zre, zim));
            let hi = zh.ln();
            macro_rules! check {
                ($mode:ty, $name:literal) => {{
                    let z = CBig::<$mode, 2>::from_parts(
                        FBig::<$mode, 2>::try_from(zre).unwrap(),
                        FBig::<$mode, 2>::try_from(zim).unwrap(),
                    );
                    let d = dashu::complex::Context::<$mode>::new(prec as usize)
                        .log(&z, None)
                        .unwrap()
                        .value()
                        .clone();
                    assert!(
                        directed_eq(&d, &hi, prec),
                        "log[{name}] zre={zre} zim={zim} prec={prec} d={d:?}",
                        name = $name
                    );
                }};
            }
            check!(Up, "up");
            check!(Down, "down");
            check!(Zero, "zero");
            check!(HalfEven, "half");
        }
    }

    /// sqrt(z): **directed, bit-exact vs MPC** — dashu's mode-`R` result must equal the Up- or
    /// Down-rounding of the high-precision nearest MPC reference, per component (the straddle
    /// contract of `directed_eq`). An `FpError` fails (a correctly-rounded sqrt that errors
    /// where MPC returns a value is a bug, not a domain mismatch); finite `f64_part` inputs
    /// keep both sides finite.
    #[test]
    #[ignore]
    fn cbig_sqrt_fuzz(zre in f64_part(), zim in f64_part()) {
        use dashu::complex::CBig;
        use dashu::float::round::{mode::{Down, HalfEven, Up, Zero}};
        for prec in fuzz::sampled_precisions_bits(fuzz::case_key(&[&zre, &zim])) {
            let zh = rug::Complex::with_val(ref_bits(prec), (zre, zim));
            let hi = zh.sqrt();
            macro_rules! check {
                ($mode:ty, $name:literal) => {{
                    // the input is the *exact* f64 pair (its 53-bit value is exact in both
                    // systems); the mode only rounds the result, at the context precision
                    let z = CBig::<$mode, 2>::from_parts(
                        FBig::<$mode, 2>::try_from(zre).unwrap(),
                        FBig::<$mode, 2>::try_from(zim).unwrap(),
                    );
                    let d = dashu::complex::Context::<$mode>::new(prec as usize)
                        .sqrt(&z)
                        .unwrap()
                        .value()
                        .clone();
                    assert!(
                        directed_eq(&d, &hi, prec),
                        "sqrt[{name}] zre={zre} zim={zim} prec={prec} d={d:?}",
                        name = $name
                    );
                }};
            }
            check!(Up, "up");
            check!(Down, "down");
            check!(Zero, "zero");
            check!(HalfEven, "half");
        }
    }

    /// sin(z): **directed, bit-exact vs MPC** (the `directed_eq` straddle contract; see
    /// `cbig_sqrt_fuzz` for the exact-input / mode-rounds-result setup).
    #[test]
    #[ignore]
    fn cbig_sin_fuzz(zre in f64_part(), zim in f64_part()) {
        use dashu::complex::CBig;
        use dashu::float::round::{mode::{Down, HalfEven, Up, Zero}};
        for prec in fuzz::sampled_precisions_bits(fuzz::case_key(&[&zre, &zim])) {
            let zh = rug::Complex::with_val(ref_bits(prec), (zre, zim));
            let hi = zh.sin();
            macro_rules! check {
                ($mode:ty, $name:literal) => {{
                    let z = CBig::<$mode, 2>::from_parts(
                        FBig::<$mode, 2>::try_from(zre).unwrap(),
                        FBig::<$mode, 2>::try_from(zim).unwrap(),
                    );
                    let d = dashu::complex::Context::<$mode>::new(prec as usize)
                        .sin(&z, None)
                        .unwrap()
                        .value()
                        .clone();
                    assert!(
                        directed_eq(&d, &hi, prec),
                        "sin[{name}] zre={zre} zim={zim} prec={prec} d={d:?}",
                        name = $name
                    );
                }};
            }
            check!(Up, "up");
            check!(Down, "down");
            check!(Zero, "zero");
            check!(HalfEven, "half");
        }
    }

    /// cos(z): **directed, bit-exact vs MPC** (shares the sin_cos closure; see `cbig_sin_fuzz`).
    #[test]
    #[ignore]
    fn cbig_cos_fuzz(zre in f64_part(), zim in f64_part()) {
        use dashu::complex::CBig;
        use dashu::float::round::{mode::{Down, HalfEven, Up, Zero}};
        for prec in fuzz::sampled_precisions_bits(fuzz::case_key(&[&zre, &zim])) {
            let zh = rug::Complex::with_val(ref_bits(prec), (zre, zim));
            let hi = zh.cos();
            macro_rules! check {
                ($mode:ty, $name:literal) => {{
                    let z = CBig::<$mode, 2>::from_parts(
                        FBig::<$mode, 2>::try_from(zre).unwrap(),
                        FBig::<$mode, 2>::try_from(zim).unwrap(),
                    );
                    let d = dashu::complex::Context::<$mode>::new(prec as usize)
                        .cos(&z, None)
                        .unwrap()
                        .value()
                        .clone();
                    assert!(
                        directed_eq(&d, &hi, prec),
                        "cos[{name}] zre={zre} zim={zim} prec={prec} d={d:?}",
                        name = $name
                    );
                }};
            }
            check!(Up, "up");
            check!(Down, "down");
            check!(Zero, "zero");
            check!(HalfEven, "half");
        }
    }

    /// tan(z): **directed, bit-exact vs MPC** (the `directed_eq` straddle contract; see
    /// `cbig_sqrt_fuzz` for the exact-input / mode-rounds-result setup).
    #[test]
    #[ignore]
    fn cbig_tan_fuzz(zre in f64_part(), zim in f64_part()) {
        use dashu::complex::CBig;
        use dashu::float::round::{mode::{Down, HalfEven, Up, Zero}};
        for prec in fuzz::sampled_precisions_bits(fuzz::case_key(&[&zre, &zim])) {
            let zh = rug::Complex::with_val(ref_bits(prec), (zre, zim));
            let hi = zh.tan();
            macro_rules! check {
                ($mode:ty, $name:literal) => {{
                    let z = CBig::<$mode, 2>::from_parts(
                        FBig::<$mode, 2>::try_from(zre).unwrap(),
                        FBig::<$mode, 2>::try_from(zim).unwrap(),
                    );
                    let d = dashu::complex::Context::<$mode>::new(prec as usize)
                        .tan(&z, None)
                        .unwrap()
                        .value()
                        .clone();
                    assert!(
                        directed_eq(&d, &hi, prec),
                        "tan[{name}] zre={zre} zim={zim} prec={prec} d={d:?}",
                        name = $name
                    );
                }};
            }
            check!(Up, "up");
            check!(Down, "down");
            check!(Zero, "zero");
            check!(HalfEven, "half");
        }
    }

    /// sin_pi(z) stays on the `close_at` tolerance (NOT directed): MPC has no ×π entry points,
    /// so the reference pre-multiplies a full-precision π — which changes the *function* under
    /// test (the premultiplication's rounding error is amplified by the hyperbolic derivative),
    /// so a straddle oracle of that modified function does not license bit-exact assertions on
    /// `z·π`.
    #[test]
    #[ignore]
    fn cbig_sin_pi_fuzz(zre in f64_part(), zim in f64_part()) {
        for prec in fuzz::fuzz_precisions_bits() {
            let (z, rz) = pair(zre, zim, prec as usize);
            let d = cmplx_ok!(z.context().sin_pi(&z, None));
            // π at 2·prec + 512 bits: the pre-scaling's rounding error is amplified by
            // cosh(π·|y|) ≲ 2^290 for this suite's |y| ≤ 64, so the extra 512 bits keep the
            // reference's own error far below the per-component ulp tolerance.
            let pi_bits = 2 * prec + 512;
            // both operands at pi_bits: a mixed-precision product would round to the *lower*
            // precision, and the pre-scaling error is amplified by cosh(π·|y|)
            let zr = rug::Complex::with_val(pi_bits, &rz);
            let pi = rug::Complex::with_val(
                pi_bits,
                rug::Float::with_val(pi_bits, rug::float::Constant::Pi),
            );
            let r = (zr.clone() * pi.clone()).sin();
            if !complex_finite(&d, &r) { continue; }
            prop_assert!(close_at(&d, &r, prec as usize), "sin_pi zre={zre} zim={zim} prec={prec}");
        }
    }

    /// cos_pi(z) ≈ MPC cos(z·π) (see `cbig_sin_pi_fuzz` for the reference construction).
    #[test]
    #[ignore]
    fn cbig_cos_pi_fuzz(zre in f64_part(), zim in f64_part()) {
        for prec in fuzz::fuzz_precisions_bits() {
            let (z, rz) = pair(zre, zim, prec as usize);
            let d = cmplx_ok!(z.context().cos_pi(&z, None));
            // π at 2·prec + 512 bits: the pre-scaling's rounding error is amplified by
            // cosh(π·|y|) ≲ 2^290 for this suite's |y| ≤ 64, so the extra 512 bits keep the
            // reference's own error far below the per-component ulp tolerance.
            let pi_bits = 2 * prec + 512;
            // both operands at pi_bits: a mixed-precision product would round to the *lower*
            // precision, and the pre-scaling error is amplified by cosh(π·|y|)
            let zr = rug::Complex::with_val(pi_bits, &rz);
            let pi = rug::Complex::with_val(
                pi_bits,
                rug::Float::with_val(pi_bits, rug::float::Constant::Pi),
            );
            let r = (zr.clone() * pi.clone()).cos();
            if !complex_finite(&d, &r) { continue; }
            prop_assert!(close_at(&d, &r, prec as usize), "cos_pi zre={zre} zim={zim} prec={prec}");
        }
    }

    /// tan_pi(z) ≈ MPC tan(z·π) — skips the real-axis poles (odd half-integer real part with a
    /// zero imaginary part), which are `Err(Indeterminate)` on our side.
    #[test]
    #[ignore]
    fn cbig_tan_pi_fuzz(zre in f64_part(), zim in f64_part()) {
        for prec in fuzz::fuzz_precisions_bits() {
            let (z, rz) = pair(zre, zim, prec as usize);
            let d = cmplx_ok!(z.context().tan_pi(&z, None));
            // π at 2·prec + 512 bits: the pre-scaling's rounding error is amplified by
            // cosh(π·|y|) ≲ 2^290 for this suite's |y| ≤ 64, so the extra 512 bits keep the
            // reference's own error far below the per-component ulp tolerance.
            let pi_bits = 2 * prec + 512;
            // both operands at pi_bits: a mixed-precision product would round to the *lower*
            // precision, and the pre-scaling error is amplified by cosh(π·|y|)
            let zr = rug::Complex::with_val(pi_bits, &rz);
            let pi = rug::Complex::with_val(
                pi_bits,
                rug::Float::with_val(pi_bits, rug::float::Constant::Pi),
            );
            let r = (zr * pi).tan();
            if !complex_finite(&d, &r) { continue; }
            prop_assert!(close_at(&d, &r, prec as usize), "tan_pi zre={zre} zim={zim} prec={prec}");
        }
    }

    /// asin(z): **directed, bit-exact vs MPC** (the `directed_eq` straddle contract; see
    /// `cbig_sqrt_fuzz` for the exact-input / mode-rounds-result setup).
    #[test]
    #[ignore]
    fn cbig_asin_fuzz(zre in f64_part(), zim in f64_part()) {
        use dashu::complex::CBig;
        use dashu::float::round::{mode::{Down, HalfEven, Up, Zero}};
        for prec in fuzz::sampled_precisions_bits(fuzz::case_key(&[&zre, &zim])) {
            let zh = rug::Complex::with_val(ref_bits(prec), (zre, zim));
            let hi = zh.asin();
            macro_rules! check {
                ($mode:ty, $name:literal) => {{
                    let z = CBig::<$mode, 2>::from_parts(
                        FBig::<$mode, 2>::try_from(zre).unwrap(),
                        FBig::<$mode, 2>::try_from(zim).unwrap(),
                    );
                    let d = dashu::complex::Context::<$mode>::new(prec as usize)
                        .asin(&z, None)
                        .unwrap()
                        .value()
                        .clone();
                    assert!(
                        directed_eq(&d, &hi, prec),
                        "asin[{name}] zre={zre} zim={zim} prec={prec} d={d:?}",
                        name = $name
                    );
                }};
            }
            check!(Up, "up");
            check!(Down, "down");
            check!(Zero, "zero");
            check!(HalfEven, "half");
        }
    }

    /// acos(z): **directed, bit-exact vs MPC** (the `directed_eq` straddle contract; see
    /// `cbig_sqrt_fuzz` for the exact-input / mode-rounds-result setup).
    #[test]
    #[ignore]
    fn cbig_acos_fuzz(zre in f64_part(), zim in f64_part()) {
        use dashu::complex::CBig;
        use dashu::float::round::{mode::{Down, HalfEven, Up, Zero}};
        for prec in fuzz::sampled_precisions_bits(fuzz::case_key(&[&zre, &zim])) {
            let zh = rug::Complex::with_val(ref_bits(prec), (zre, zim));
            let hi = zh.acos();
            macro_rules! check {
                ($mode:ty, $name:literal) => {{
                    let z = CBig::<$mode, 2>::from_parts(
                        FBig::<$mode, 2>::try_from(zre).unwrap(),
                        FBig::<$mode, 2>::try_from(zim).unwrap(),
                    );
                    let d = dashu::complex::Context::<$mode>::new(prec as usize)
                        .acos(&z, None)
                        .unwrap()
                        .value()
                        .clone();
                    assert!(
                        directed_eq(&d, &hi, prec),
                        "acos[{name}] zre={zre} zim={zim} prec={prec} d={d:?}",
                        name = $name
                    );
                }};
            }
            check!(Up, "up");
            check!(Down, "down");
            check!(Zero, "zero");
            check!(HalfEven, "half");
        }
    }

    /// atan(z): **directed, bit-exact vs MPC** (the `directed_eq` straddle contract; see
    /// `cbig_sqrt_fuzz` for the exact-input / mode-rounds-result setup).
    #[test]
    #[ignore]
    fn cbig_atan_fuzz(zre in f64_part(), zim in f64_part()) {
        use dashu::complex::CBig;
        use dashu::float::round::{mode::{Down, HalfEven, Up, Zero}};
        for prec in fuzz::sampled_precisions_bits(fuzz::case_key(&[&zre, &zim])) {
            let zh = rug::Complex::with_val(ref_bits(prec), (zre, zim));
            let hi = zh.atan();
            macro_rules! check {
                ($mode:ty, $name:literal) => {{
                    let z = CBig::<$mode, 2>::from_parts(
                        FBig::<$mode, 2>::try_from(zre).unwrap(),
                        FBig::<$mode, 2>::try_from(zim).unwrap(),
                    );
                    let d = dashu::complex::Context::<$mode>::new(prec as usize)
                        .atan(&z, None)
                        .unwrap()
                        .value()
                        .clone();
                    assert!(
                        directed_eq(&d, &hi, prec),
                        "atan[{name}] zre={zre} zim={zim} prec={prec} d={d:?}",
                        name = $name
                    );
                }};
            }
            check!(Up, "up");
            check!(Down, "down");
            check!(Zero, "zero");
            check!(HalfEven, "half");
        }
    }

    /// sinh(z) ≈ MPC sinh(z). (dashu evaluates `sinh z = -i·sin(i·z)`, and MPC uses the same
    /// rotation identity, so the differential shares the trig fuzz's agreement.)
    #[test]
    #[ignore]
    fn cbig_sinh_fuzz(zre in f64_part(), zim in f64_part()) {
        for prec in fuzz::sampled_precisions_bits(fuzz::case_key(&[&zre, &zim])) {
            let (z, rz) = pair(zre, zim, prec as usize);
            let d = cmplx_ok!(z.context().sinh(&z, None));
            let r = rz.sinh();
            if !complex_finite(&d, &r) { continue; }
            prop_assert!(close_at(&d, &r, prec as usize), "sinh zre={zre} zim={zim} prec={prec}");
        }
    }

    /// cosh(z) ≈ MPC cosh(z).
    #[test]
    #[ignore]
    fn cbig_cosh_fuzz(zre in f64_part(), zim in f64_part()) {
        for prec in fuzz::sampled_precisions_bits(fuzz::case_key(&[&zre, &zim])) {
            let (z, rz) = pair(zre, zim, prec as usize);
            let d = cmplx_ok!(z.context().cosh(&z, None));
            let r = rz.cosh();
            if !complex_finite(&d, &r) { continue; }
            prop_assert!(close_at(&d, &r, prec as usize), "cosh zre={zre} zim={zim} prec={prec}");
        }
    }

    /// sinh_cosh(z) ≈ (MPC sinh(z), MPC cosh(z)) — the shared-eval pair must agree with the singles.
    #[test]
    #[ignore]
    fn cbig_sinh_cosh_fuzz(zre in f64_part(), zim in f64_part()) {
        for prec in fuzz::sampled_precisions_bits(fuzz::case_key(&[&zre, &zim])) {
            let (z, rz) = pair(zre, zim, prec as usize);
            let (ds, dc) = z.context().sinh_cosh(&z, None);
            let ds = cmplx_ok!(ds);
            let dc = cmplx_ok!(dc);
            let rs = rz.clone().sinh();
            let rc = rz.cosh();
            if !complex_finite(&ds, &rs) || !complex_finite(&dc, &rc) { continue; }
            prop_assert!(close_at(&ds, &rs, prec as usize), "sinh_cosh[0] zre={zre} zim={zim} prec={prec}");
            prop_assert!(close_at(&dc, &rc, prec as usize), "sinh_cosh[1] zre={zre} zim={zim} prec={prec}");
        }
    }

    /// tanh(z) ≈ MPC tanh(z).
    #[test]
    #[ignore]
    fn cbig_tanh_fuzz(zre in f64_part(), zim in f64_part()) {
        for prec in fuzz::sampled_precisions_bits(fuzz::case_key(&[&zre, &zim])) {
            let (z, rz) = pair(zre, zim, prec as usize);
            let d = cmplx_ok!(z.context().tanh(&z, None));
            let r = rz.tanh();
            if !complex_finite(&d, &r) { continue; }
            prop_assert!(close_at(&d, &r, prec as usize), "tanh zre={zre} zim={zim} prec={prec}");
        }
    }

    /// asinh(z) ≈ MPC asinh(z).
    #[test]
    #[ignore]
    fn cbig_asinh_fuzz(zre in f64_part(), zim in f64_part()) {
        for prec in fuzz::sampled_precisions_bits(fuzz::case_key(&[&zre, &zim])) {
            let (z, rz) = pair(zre, zim, prec as usize);
            let d = cmplx_ok!(z.context().asinh(&z, None));
            let r = rz.asinh();
            if !complex_finite(&d, &r) { continue; }
            prop_assert!(close_at(&d, &r, prec as usize), "asinh zre={zre} zim={zim} prec={prec}");
        }
    }

    /// acosh(z) ≈ MPC acosh(z).
    #[test]
    #[ignore]
    fn cbig_acosh_fuzz(zre in f64_part(), zim in f64_part()) {
        for prec in fuzz::sampled_precisions_bits(fuzz::case_key(&[&zre, &zim])) {
            let (z, rz) = pair(zre, zim, prec as usize);
            let d = cmplx_ok!(z.context().acosh(&z, None));
            let r = rz.acosh();
            if !complex_finite(&d, &r) { continue; }
            prop_assert!(close_at(&d, &r, prec as usize), "acosh zre={zre} zim={zim} prec={prec}");
        }
    }

    /// atanh(z) ≈ MPC atanh(z).
    #[test]
    #[ignore]
    fn cbig_atanh_fuzz(zre in f64_part(), zim in f64_part()) {
        for prec in fuzz::sampled_precisions_bits(fuzz::case_key(&[&zre, &zim])) {
            let (z, rz) = pair(zre, zim, prec as usize);
            let d = cmplx_ok!(z.context().atanh(&z, None));
            let r = rz.atanh();
            if !complex_finite(&d, &r) { continue; }
            prop_assert!(close_at(&d, &r, prec as usize), "atanh zre={zre} zim={zim} prec={prec}");
        }
    }

    /// base^w stays on the `close_at` tolerance (NOT directed): MPC documents `mpc_pow` as not
    /// guaranteed correctly rounded, so even a high-precision reference is a tolerance oracle,
    /// not a straddle oracle — a bit-exact assertion here would test MPC's internals, not us.
    #[test]
    #[ignore]
    fn cbig_powf_fuzz(
        zre in f64_part(), zim in f64_part(),
        wre in f64_part(), wim in f64_part(),
    ) {
        for prec in fuzz::sampled_precisions_bits(fuzz::case_key(&[&zre, &zim, &wre, &wim])) {
            let (z, rz) = pair(zre, zim, prec as usize);
            let (w, rw) = pair(wre, wim, prec as usize);
            let d = cmplx_ok!(z.context().powf(&z, &w, None));
            let r = rz.pow(&rw);
            if !complex_finite(&d, &r) { continue; }
            prop_assert!(close_at(&d, &r, prec as usize), "powf zre={zre} zim={zim} wre={wre} wim={wim} prec={prec}");
        }
    }

    /// z^n: **directed, bit-exact vs MPC** for integer exponents (incl. negative, via dashu's
    /// reciprocal path and the tracked squaring chain) — `mpc_pow` is single-valued for integer
    /// exponents, so it agrees with `z^n` even across the branch cut (the `directed_eq`
    /// straddle contract; see `cbig_sqrt_fuzz` for the exact-input / mode-rounds-result setup).
    /// The reference exponent is set exactly (`with_val(…, n)` — an integer, no rounding), so
    /// both sides exponentiate by the same exact n.
    #[test]
    #[ignore]
    fn cbig_powi_fuzz(zre in f64_part(), zim in f64_part(), n in -12i32..=12) {
        use dashu::complex::CBig;
        use dashu::float::round::{mode::{Down, HalfEven, Up, Zero}};
        for prec in fuzz::sampled_precisions_bits(fuzz::case_key(&[&zre, &zim, &n])) {
            let zh = rug::Complex::with_val(ref_bits(prec), (zre, zim));
            let hi = zh.pow(&rug::Complex::with_val(ref_bits(prec), n));
            macro_rules! check {
                ($mode:ty, $name:literal) => {{
                    let z = CBig::<$mode, 2>::from_parts(
                        FBig::<$mode, 2>::try_from(zre).unwrap(),
                        FBig::<$mode, 2>::try_from(zim).unwrap(),
                    );
                    let d = dashu::complex::Context::<$mode>::new(prec as usize)
                        .powi(&z, IBig::from(n))
                        .unwrap()
                        .value()
                        .clone();
                    assert!(
                        directed_eq(&d, &hi, prec),
                        "powi[{name}] zre={zre} zim={zim} n={n} prec={prec} d={d:?}",
                        name = $name
                    );
                }};
            }
            check!(Up, "up");
            check!(Down, "down");
            check!(Zero, "zero");
            check!(HalfEven, "half");
        }
    }

    /// The error function family: **directed, bit-exact against a series reference** — the
    /// reference library has no complex error function, so the oracle is the power series of `erf`
    /// evaluated there at a precision that covers its cancellation ([`erf_ref_bits`]), from which
    /// `erfc = 1 − erf`, `erfcx = e^{z²}·erfc` and `erfi = −i·erf(iz)` are formed by their defining
    /// identities at that same precision. Unlike the ×π family nothing is rounded on the way in,
    /// so the straddle contract of `directed_eq` does apply. All six modes: this family is where
    /// a symmetry applied to a rounded part instead of the ball would show.
    #[test]
    #[ignore]
    fn cbig_erf_fuzz(zre in f64_part_erf(), zim in f64_part_erf()) {
        use dashu::complex::CBig;
        use dashu::float::round::mode::{Away, Down, HalfAway, HalfEven, Up, Zero};
        for prec in fuzz::sampled_precisions_bits(fuzz::case_key(&[&zre, &zim])) {
            let bits = erf_ref_bits(zre, zim, prec);
            let erf = erf_ref(&rug::Complex::with_val(bits, (zre, zim)), zre, zim);
            let erfc = rug::Complex::with_val(bits, 1) - &erf;
            let z2 = {
                let z = rug::Complex::with_val(bits, (zre, zim));
                z.clone() * &z
            };
            let erfcx = z2.exp() * &erfc;
            let erfi = {
                // −i·erf(iz), and erf(iz) = a + bi reads b − ai once turned
                let rot = erf_ref(&rug::Complex::with_val(bits, (-zim, zre)), -zim, zre);
                rug::Complex::with_val(bits, (rot.imag().clone(), -rot.real()))
            };
            macro_rules! check {
                ($mode:ty, $name:literal) => {{
                    // the input is the exact f64 pair; the mode only rounds the result
                    let z = CBig::<$mode, 2>::from_parts(
                        FBig::<$mode, 2>::try_from(zre).unwrap(),
                        FBig::<$mode, 2>::try_from(zim).unwrap(),
                    );
                    let ctx = dashu::complex::Context::<$mode>::new(prec as usize);
                    macro_rules! value {
                        ($op:ident, $hi:expr) => {{
                            let d = ctx.$op(&z, None).unwrap().value().clone();
                            assert!(
                                directed_eq(&d, $hi, prec),
                                concat!(
                                    stringify!($op),
                                    "[", $name, "] zre={} zim={} prec={} d={:?}"
                                ),
                                zre,
                                zim,
                                prec,
                                d
                            );
                        }};
                    }
                    value!(erf, &erf);
                    value!(erfc, &erfc);
                    value!(erfcx, &erfcx);
                    value!(erfi, &erfi);
                }};
            }
            check!(Up, "up");
            check!(Down, "down");
            check!(Zero, "zero");
            check!(HalfEven, "half");
            check!(HalfAway, "halfaway");
            check!(Away, "away");
        }
    }

    /// Annex-G signed-zero checks at `±0 + i·±0`. `close_at` is sign-blind, so these assert the
    /// per-part component signs explicitly.
    #[test]
    #[ignore]
    fn cbig_signed_zero_fuzz((re, im) in zero_pair()) {
        let (c, _rz) = pair(re, im, 50);
        let ctx = c.context();

        let re_sign = if re.is_sign_negative() { Sign::Negative } else { Sign::Positive };
        let im_sign = if im.is_sign_negative() { Sign::Negative } else { Sign::Positive };
        // cos / sqr imaginary zero is the signed product x·y: -0 iff the parts have opposite signs.
        let product_sign = if re_sign != im_sign { Sign::Negative } else { Sign::Positive };

        // sin(±0 + i·0) = ±0 + i·0, cos(±0 + i·0) = 1 + i·(signed x·y).
        let (s, co) = ctx.sin_cos(&c, None);
        let s = s.unwrap().value();
        let co = co.unwrap().value();
        prop_assert_eq!(s.re().sign(), re_sign, "sin re sign z=({}, {})", re, im);
        prop_assert_eq!(s.im().sign(), im_sign, "sin im sign z=({}, {})", re, im);
        prop_assert!(co.re().significand().is_one(), "cos re = 1 z=({}, {})", re, im);
        prop_assert_eq!(co.im().sign(), product_sign, "cos im sign z=({}, {})", re, im);

        // sqr(±0 + i·0) = +0 + i·(signed 2·x·y).
        let sq = ctx.sqr(&c).unwrap().value();
        prop_assert_eq!(sq.re().sign(), Sign::Positive, "sqr re sign z=({}, {})", re, im);
        prop_assert_eq!(sq.im().sign(), product_sign, "sqr im sign z=({}, {})", re, im);

        // log(±0 + i·0) = -∞ + i·(±π if re negative, ±0 if re positive) — the im sign follows the input.
        let lg = ctx.log(&c, None).unwrap().value();
        prop_assert!(lg.re().is_infinite(), "log re -inf z=({}, {})", re, im);
        if re.is_sign_negative() {
            prop_assert!(!lg.im().significand().is_zero(), "log im = ±π z=({}, {})", re, im);
        } else {
            prop_assert!(lg.im().significand().is_zero(), "log im = ±0 z=({}, {})", re, im);
        }
        prop_assert_eq!(lg.im().sign(), im_sign, "log im sign z=({}, {})", re, im);

        // tan / tanh(±0 + i·0) = ±0 + i·0 — parts carry the input zeros' signs.
        let t = ctx.tan(&c, None).unwrap().value();
        prop_assert_eq!(t.re().sign(), re_sign, "tan re sign z=({}, {})", re, im);
        prop_assert_eq!(t.im().sign(), im_sign, "tan im sign z=({}, {})", re, im);
        let th = ctx.tanh(&c, None).unwrap().value();
        prop_assert_eq!(th.re().sign(), re_sign, "tanh re sign z=({}, {})", re, im);
        prop_assert_eq!(th.im().sign(), im_sign, "tanh im sign z=({}, {})", re, im);
    }
}
