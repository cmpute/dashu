//! Bounded property tests for `UBig::nth_root` tightness.

use dashu_base::{CubicRoot, CubicRootRem, NthRootRem};
use dashu_int::{UBig, Word};
use proptest::prelude::*;

mod helpers;
use helpers::check_nth_root;

const BASE_CASES: u32 = 4096;

proptest! {
    #![proptest_config(helpers::proptest_config(BASE_CASES))]

    #[test]
    fn test_cbrt_rem_prop(words in prop::collection::vec(any::<Word>(), 0..=48)) {
        let x = UBig::from_words(&words);
        let (root, rem) = x.cbrt_rem();
        prop_assert_eq!(x.cbrt(), root.clone());
        prop_assert!(rem <= 3u8 * &root * (&root + UBig::ONE));
        prop_assert_eq!(root.cubic() + rem, x);
    }

    /// The root is tight for random numbers and orders: r^n <= x < (r + 1)^n.
    #[test]
    fn test_nth_root_prop(
        (n, words) in (2usize..400).prop_flat_map(|n| (
            Just(n),
            prop::collection::vec(any::<Word>(), 0..=48),
        )),
    ) {
        let x = UBig::from_words(&words);
        check_nth_root(&x, n);
    }

    /// At and around an exact power, the root is the base or one below it.
    #[test]
    fn test_nth_root_power_prop(
        (n, words) in (2usize..80).prop_flat_map(|n| (
            Just(n),
            prop::collection::vec(any::<Word>(), 1..=4),
        )),
    ) {
        let mut words = words;
        *words.last_mut().unwrap() |= 1; // keep the base nonzero
        let root = UBig::from_words(&words);
        let power = root.pow(n);
        for delta in -1i32..=1 {
            let offset = UBig::from(delta.unsigned_abs());
            let x = if delta < 0 { &power - &offset } else { &power + &offset };
            let expected = if delta < 0 { &root - UBig::ONE } else { root.clone() };
            prop_assert_eq!(check_nth_root(&x, n), expected);
        }
    }
}

proptest! {
    #![proptest_config(helpers::proptest_config(BASE_CASES))]

    /// The remainder contract `r^n + rem == x` and its tight upper bound.
    #[test]
    fn test_nth_root_rem_prop(
        (n, words) in (2usize..64).prop_flat_map(|n| (
            Just(n),
            prop::collection::vec(any::<Word>(), 0..=12),
        )),
    ) {
        let x = UBig::from_words(&words);
        let (r, rem) = NthRootRem::nth_root_rem(&x, n);
        let rn = r.pow(n);
        let root = helpers::check_nth_root(&x, n);
        let (r_exact, exact) = x.nth_root(n);
        prop_assert_eq!(&rn + &rem, x.clone());
        prop_assert!(rem < (&r + UBig::ONE).pow(n) - rn.clone());
        prop_assert_eq!(r.clone(), root);
        prop_assert_eq!(r_exact, r);
        prop_assert_eq!(exact, rem.is_zero());
        if rem.is_zero() {
            prop_assert_eq!(rn, x);
        }
    }
}
