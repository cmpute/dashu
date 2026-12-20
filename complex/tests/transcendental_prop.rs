//! Transcendental identity property tests for sqrt / log / trig / hyperbolic.
//!
//! Correctness and rounding of the transcendental families are owned by
//! `fuzz/tests/cmplx_transcendental.rs` (directed bit-exact vs MPC, and
//! documented `CLOSE_K` tolerances for hyperbolic, ×π and `powf`). The former
//! p-vs-2p self-oracle templates were removed per the anti-over-testing policy;
//! only algebraic identities remain here.

mod helpers;
use dashu_base::AbsOrd;
use dashu_cmplx::{CBig, FBig};
use dashu_float::round::mode::HalfEven;
use helpers::{cbig_strategy, small_strategy, within_ulps, P};
use proptest::prelude::*;

type F = FBig<HalfEven, 2>;

const BASE_CASES: u32 = 2200;
const BASE_CASES_SQRT: u32 = 4096;

proptest! {
    #![proptest_config(helpers::proptest_config(BASE_CASES_SQRT))]
    #[test]
    fn sqrt_conj_identity(z in cbig_strategy()) {
        // sqrt(conj z) == conj(sqrt z): the magnitude path is identical, only the im sign differs
        prop_assert!(z.conj().sqrt() == z.sqrt().conj());
    }
}

// The sqrt identity is much cheaper per case than the log/trig identities;
// keep it in its own calibrated block.
proptest! {
    #![proptest_config(helpers::proptest_config(BASE_CASES))]
    #[test]
    fn log_imag_is_arg(z in cbig_strategy()) {
        // the imaginary part of log z equals arg z ∈ ]-π, π]; the real part equals ln|z|
        let (lr, li) = z.ln().into_parts();
        let arg = z.arg();
        prop_assert!(within_ulps(&li, &arg, 16));
        let abs = z.abs();
        let ln_abs = abs.ln();
        prop_assert!(within_ulps(&lr, &ln_abs, 16));
    }

    #[test]
    fn pythagorean_identity(z in small_strategy()) {
        // sin²z + cos²z = 1: the real part is ~1, the imaginary part is a small residual of O(1)
        // terms, so compare it to ulp(1) (not its own tiny ulp). F::ONE has unlimited precision, so
        // take the ulp from a precision-P one.
        let s = z.sin();
        let c = z.cos();
        let sum = &s.sqr() + &c.sqr();
        let (re, im) = sum.into_parts();
        let one = F::ONE.with_precision(P).value();
        let tol = one.ulp() * F::from(16u32);
        prop_assert!(im.abs_cmp(&tol).is_le());
        prop_assert!((re.clone() - F::ONE).abs_cmp(&tol).is_le());
    }
}

/// A complex value in a modest base-2 magnitude range at one of the required
/// precision settings (20/50/100/500 bits), for the rotation identities.
fn rotation_strategy() -> impl Strategy<Value = CBig<HalfEven, 2>> {
    const PRECISIONS: [usize; 4] = [20, 50, 100, 500];
    prop::sample::select(&PRECISIONS[..]).prop_flat_map(|p| {
        (
            (-(1i64 << 20)..=(1i64 << 20), -22isize..=-18),
            (-(1i64 << 20)..=(1i64 << 20), -22isize..=-18),
        )
            .prop_map(move |((re_sig, re_exp), (im_sig, im_exp))| {
                let re = FBig::<HalfEven, 2>::from_parts(re_sig.into(), re_exp)
                    .with_precision(p)
                    .value();
                let im = FBig::<HalfEven, 2>::from_parts(im_sig.into(), im_exp)
                    .with_precision(p)
                    .value();
                CBig::from_parts(re, im)
            })
    })
}

const BASE_CASES_HYPER: u32 = 256;

proptest! {
    #![proptest_config(helpers::proptest_config(BASE_CASES_HYPER))]
    #[test]
    fn hyper_matches_trig_via_rotation(z in rotation_strategy()) {
        let iz = z.mul_i(false);
        // sinh(i·z) = i·sin(z)
        let (lr, li) = iz.sinh().into_parts();
        let (rr, ri) = z.sin().mul_i(false).into_parts();
        prop_assert!(
            within_ulps(&lr, &rr, 32) && within_ulps(&li, &ri, 32),
            "sinh(i·z) z={z:?}"
        );
        // cosh(i·z) = cos(z)
        let (lr, li) = iz.cosh().into_parts();
        let (rr, ri) = z.cos().into_parts();
        prop_assert!(
            within_ulps(&lr, &rr, 32) && within_ulps(&li, &ri, 32),
            "cosh(i·z) z={z:?}"
        );
        // tanh(i·z) = i·tan(z)
        let (lr, li) = iz.tanh().into_parts();
        let (rr, ri) = z.tan().mul_i(false).into_parts();
        prop_assert!(
            within_ulps(&lr, &rr, 32) && within_ulps(&li, &ri, 32),
            "tanh(i·z) z={z:?}"
        );
    }
}
