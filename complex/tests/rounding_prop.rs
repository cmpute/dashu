//! Approximate algebraic identities for the complex field operations.
//!
//! Rounding correctness is owned by `fuzz/tests/cmplx_random.rs` (MPC
//! differential, `CLOSE_K` per component); the former p-vs-2p self-oracle
//! templates were removed per the anti-over-testing policy.

mod helpers;
use dashu_cmplx::FBig;
use dashu_float::round::mode::HalfEven;
use helpers::{cbig_strategy, within_ulps};
use proptest::prelude::*;

type F = FBig<HalfEven, 2>;

const BASE_CASES: u32 = 4096;

proptest! {
    #![proptest_config(helpers::proptest_config(BASE_CASES))]
    #[test]
    fn mul_conj_is_norm(z in cbig_strategy()) {
        // z·conj(z) is purely real and equals norm(z) = |z|²
        let p = &z * &z.conj();
        let (re, im) = p.into_parts();
        let norm = z.norm();
        prop_assert!(within_ulps(&im, &F::ZERO, 4));
        prop_assert!(within_ulps(&re, &norm, 4));
    }
}
