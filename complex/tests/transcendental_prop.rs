//! Transcendental identity property tests for sqrt / log / sin / cos.
//!
//! Correctness and rounding of the transcendental families are owned by
//! `fuzz/tests/cmplx_transcendental.rs` (directed bit-exact vs MPC, and
//! documented `CLOSE_K` tolerances for hyperbolic, ×π and `powf`). The former
//! p-vs-2p self-oracle templates were removed per the anti-over-testing policy;
//! only algebraic identities remain here.

mod helpers;
use dashu_base::AbsOrd;
use dashu_cmplx::FBig;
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
