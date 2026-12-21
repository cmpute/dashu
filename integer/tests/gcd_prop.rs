//! Bounded property tests for `Gcd`/`ExtendedGcd` and `PartialEuclid`.

use dashu_base::BitTest;
use dashu_int::ops::{ExtendedGcd, Gcd};
use dashu_int::{IBig, UBig};
use proptest::prelude::*;

mod helpers;

use helpers::check_partial_euclid;

/// Bound the operand sizes to representative widths; bytes keep inputs
/// identical across Word widths.
fn arb_positive_ubig() -> impl Strategy<Value = UBig> {
    prop::sample::select(&[16usize, 32, 64, 128, 512, 2_048][..]).prop_flat_map(|bits| {
        prop::collection::vec(any::<u8>(), bits / 8).prop_map(|mut bytes| {
            *bytes.last_mut().unwrap() |= 0x80;
            UBig::from_le_bytes(&bytes)
        })
    })
}

const BASE_CASES: u32 = 4096;

proptest! {
    #![proptest_config(helpers::proptest_config(BASE_CASES))]

    /// Seeded gcd regression: `gcd_ext` agrees with `gcd`, both operands are
    /// divisible by the result, and the Bezout coefficients reconstruct it.
    #[test]
    fn gcd_ext_matches_gcd_and_bezout(a in arb_positive_ubig(), b in arb_positive_ubig()) {
        let (g, ca, cb) = (&a).gcd_ext(&b);
        prop_assert_eq!(&g, &(&a).gcd(&b));
        prop_assert_eq!(&a % &g, UBig::ZERO);
        prop_assert_eq!(&b % &g, UBig::ZERO);
        prop_assert_eq!(IBig::from(a) * ca + IBig::from(b) * cb, IBig::from(g));
    }

    /// Seeded partial-Euclid regression: fixed-width operands and bounds
    /// derived from the sequence match the naive reference and postcondition.
    #[test]
    fn partial_euclid_matches_reference(a in arb_positive_ubig(), b in arb_positive_ubig()) {
        let b = &b % &a;
        prop_assume!(b > UBig::ZERO);
        let bits = a.bit_len();
        let shifts = [1usize, 2, (bits / 8).max(1), (bits / 2).max(1), bits.saturating_sub(1).max(1)];
        for shift in shifts {
            let bound = &a >> shift;
            check_partial_euclid(&a, &b, &bound);
        }
        check_partial_euclid(&a, &b, &(&b - UBig::ONE));
        check_partial_euclid(&a, &b, &b);
    }
}
