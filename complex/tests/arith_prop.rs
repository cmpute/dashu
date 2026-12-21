//! Arithmetic identity property tests (exact identities for finite operands).
//!
//! Corner-case correctness and rounding of the field operations are owned by the
//! `fuzz/tests/cmplx_random.rs` MPC differential; this file keeps only the
//! exact algebraic identities.

mod helpers;
use dashu_cmplx::{CBig, FBig};
use dashu_float::round::mode::HalfEven;
use helpers::cbig_strategy;
use proptest::prelude::*;

type F = FBig<HalfEven, 2>;

const BASE_CASES: u32 = 4096;

proptest! {
    #![proptest_config(helpers::proptest_config(BASE_CASES))]
    #[test]
    fn add_commutes((z, w) in (cbig_strategy(), cbig_strategy())) {
        prop_assert!(&z + &w == &w + &z);
    }

    #[test]
    fn add_zero_identity(z in cbig_strategy()) {
        let zero = CBig::from(F::ZERO);
        prop_assert!(&z + &zero == z);
    }

    #[test]
    fn sub_self_is_zero(z in cbig_strategy()) {
        prop_assert!((&z - &z).is_zero());
    }

    #[test]
    fn mul_commutes((z, w) in (cbig_strategy(), cbig_strategy())) {
        // the 4-mul formula is symmetric, so z·w and w·z round identically
        prop_assert!(&z * &w == &w * &z);
    }

    #[test]
    fn mul_one_identity(z in cbig_strategy()) {
        prop_assert!(&z * &CBig::ONE == z);
    }

    #[test]
    fn mul_zero_is_zero(z in cbig_strategy()) {
        let zero = CBig::from(F::ZERO);
        prop_assert!((&z * &zero).is_zero());
    }

    #[test]
    fn mul_i_fourth_is_identity(z in cbig_strategy()) {
        let id = z.mul_i(false).mul_i(false).mul_i(false).mul_i(false);
        prop_assert!(id == z);
    }

    #[test]
    fn conj_involution(z in cbig_strategy()) {
        prop_assert!(z.conj().conj() == z);
    }

    #[test]
    fn proj_idempotent_finite(z in cbig_strategy()) {
        prop_assert!(z.proj().proj() == z.proj());
    }

    #[test]
    fn neg_is_additive_inverse(z in cbig_strategy()) {
        prop_assert!((&z + &(-&z)).is_zero());
    }
}
