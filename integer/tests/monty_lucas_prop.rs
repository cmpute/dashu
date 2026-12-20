//! Bounded property test for `MontgomeryRepr::lucas_uv` against the value API.

use dashu_int::{monty::MontgomeryRepr, UBig};
use proptest::prelude::*;

mod helpers;
use helpers::{lucas_by_value_api, monty_residues as residues};

/// Generate a random odd modulus spanning Single, Double, and Large representations.
fn arb_odd_modulus() -> impl Strategy<Value = UBig> {
    prop::collection::vec(any::<u32>(), 1..=10).prop_map(|limbs| {
        let mut n = UBig::ZERO;
        for limb in limbs {
            n = (n << 32) | UBig::from(limb);
        }
        n |= UBig::ONE;
        if n <= UBig::ONE {
            UBig::from(3u8)
        } else {
            n
        }
    })
}

fn arb_index() -> impl Strategy<Value = UBig> {
    prop::collection::vec(any::<u32>(), 0..=6).prop_map(|limbs| {
        let mut k = UBig::ZERO;
        for limb in limbs {
            k = (k << 32) | UBig::from(limb);
        }
        k
    })
}

const BASE_CASES: u32 = 4096;

proptest! {
    #![proptest_config(helpers::proptest_config(BASE_CASES))]

    #[test]
    fn lucas_matches_value_api_random(
        m in arb_odd_modulus(),
        p in prop_oneof![
            Just(0i32),
            Just(1i32),
            Just(-1i32),
            Just(2i32),
            Just(-2i32),
            -20i32..=20i32,
            any::<i32>(),
        ],
        q in prop_oneof![
            Just(0i32),
            Just(1i32),
            Just(-1i32),
            Just(2i32),
            Just(-2i32),
            -20i32..=20i32,
            any::<i32>(),
        ],
        k in arb_index(),
    ) {
        let ring = MontgomeryRepr::new(m);
        let got = residues(ring.lucas_uv(p, q, &k));
        let exp = residues(lucas_by_value_api(&ring, p, q, &k));
        prop_assert_eq!(got, exp);
    }
}
