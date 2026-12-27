//! Property tests for the primitive root-and-remainder traits.
//!
//! These replace the inline random loops that used `rand::random`, preserving
//! the same identity checks over the same unsigned primitive types.

mod helpers;

use dashu_base::{CubicRoot, CubicRootRem, NthRoot, NthRootRem, SquareRoot, SquareRootRem};
use proptest::prelude::*;

// Calibrated per-block case count (the 4096 cap for cheap blocks).
const BASE_CASES: u32 = 4096;

macro_rules! check_sqrt {
    ($T:ty, $n:expr) => {{
        let n: $T = $n;
        let (root, rem) = n.sqrt_rem();
        prop_assert_eq!(root, n.sqrt());

        prop_assert!(rem <= (root as $T) * 2, "sqrt({}) remainder too large", n);
        prop_assert_eq!(n, (root as $T).pow(2) + rem, "sqrt({}) != {}, {}", n, root, rem);
    }};
}

macro_rules! check_cbrt {
    ($T:ty, $n:expr) => {{
        let n: $T = $n;
        let (root, rem) = n.cbrt_rem();
        prop_assert_eq!(root, n.cbrt());

        let root = root as $T;
        prop_assert!(rem <= 3 * (root * root + root), "cbrt({}) remainder too large", n);
        prop_assert_eq!(n, root.pow(3) + rem, "cbrt({}) != {}, {}", n, root, rem);
    }};
}

proptest! {
    #![proptest_config(helpers::proptest_config(BASE_CASES))]

    #[test]
    fn sqrt_rem_identities(
        n8 in any::<u8>(),
        n16 in any::<u16>(),
        n32 in any::<u32>(),
        n64 in any::<u64>(),
        n128 in any::<u128>(),
    ) {
        check_sqrt!(u8, n8);
        check_sqrt!(u16, n16);
        check_sqrt!(u32, n32);
        check_sqrt!(u64, n64);
        check_sqrt!(u128, n128);
    }

    #[test]
    fn cbrt_rem_identities(
        n16 in any::<u16>(),
        n32 in any::<u32>(),
        n64 in any::<u64>(),
        n128 in any::<u128>(),
    ) {
        check_cbrt!(u16, n16);
        check_cbrt!(u32, n32);
        check_cbrt!(u64, n64);
        check_cbrt!(u128, n128);
    }
}

proptest! {
    #![proptest_config(helpers::proptest_config(BASE_CASES))]

    #[test]
    fn nth_root_rem_identities(
        n8 in any::<u8>(),
        n16 in any::<u16>(),
        n32 in any::<u32>(),
        n64 in any::<u64>(),
        n128 in any::<u128>(),
        order in 1usize..=17,
    ) {
        macro_rules! check {
            ($T:ty, $v:expr) => {{
                let v: $T = $v;
                let (root, rem) = v.nth_root_rem(order);
                prop_assert_eq!(root, v.nth_root(order));
                let power = root.checked_pow(order as u32).expect("root power fits");
                prop_assert_eq!(power.checked_add(rem), Some(v));
                if let Some(next_root) = root.checked_add(1) {
                    if let Some(next_power) = next_root.checked_pow(order as u32) {
                        prop_assert!(rem < next_power - power, "remainder too large");
                    }
                }
            }};
        }
        check!(u8, n8);
        check!(u16, n16);
        check!(u32, n32);
        check!(u64, n64);
        check!(u128, n128);
    }
}
