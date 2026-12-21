//! Property tests for rational parsing and formatting round trips.
//!
//! These replace the exhaustive nested loops in `tests/io.rs`: small rationals and
//! radices are generated with bounded strategies so failures shrink to a minimal
//! counterexample.

use dashu_int::UBig;
use dashu_ratio::{RBig, Relaxed};
use proptest::prelude::*;

mod helpers;

// Calibrated for the default per-PR run; adjust all blocks together with DASHU_PROPTEST_SCALE.
const BASE_CASES: u32 = 4096;

proptest! {
    #![proptest_config(helpers::proptest_config(BASE_CASES))]

    /// `{:#}` prints the exact expansion whenever the repetend is found, and the
    /// output parses back to the same value (for both `RBig` and `Relaxed`).
    #[test]
    fn expanded_alternate_roundtrip((x, radix) in helpers::parse_format_strategy()) {
        let printed = format!("{:#}", x.in_expanded(radix));
        let back = RBig::from_str_expanded(&printed, radix).unwrap();
        prop_assert_eq!(back, x.clone(), "radix {}, printed {}", radix, printed);
        let relaxed = Relaxed::from_str_expanded(&printed, radix).unwrap();
        prop_assert_eq!(relaxed.canonicalize(), x, "radix {}, printed {}", radix, printed);
    }

    /// A terminating value `num / radix^k` prints exactly with `{:.k}` and reads back.
    #[test]
    fn expanded_fixed_terminating_roundtrip(
        num in -100i64..=100,
        radix in 2u8..=36,
        k in 1usize..=3,
    ) {
        let x = RBig::from_parts(num.into(), UBig::from(radix).pow(k));
        let printed = format!("{:.*}", k, x.in_expanded(radix));
        let back = RBig::from_str_expanded(&printed, radix).unwrap();
        prop_assert_eq!(back, x, "radix {}, printed {}", radix, printed);
    }

    /// Rounded fixed and scientific output is within half a unit in the last place,
    /// and ties round away from zero.
    #[test]
    fn expanded_rounding_error(
        num in 0u32..=60,
        den in 1u32..=30,
        radix in 2u8..=36,
        prec in 0usize..=4,
    ) {
        let x = RBig::from_parts(num.into(), den.into());
        let half_ulp = RBig::from_parts(1.into(), UBig::from(radix).pow(prec) * 2u8);

        let fixed = format!("{:.*}", prec, x.in_expanded(radix));
        let back = RBig::from_str_expanded(&fixed, radix).unwrap();
        let err = if back > x { &back - &x } else { &x - &back };
        prop_assert!(err <= half_ulp, "{} in radix {} printed as {}", x, radix, fixed);
        // a tie is rounded away from zero
        prop_assert!(err < half_ulp || back > x, "{} in radix {} printed as {}", x, radix, fixed);

        if num > 0 {
            // the last place of the scientific form is `prec` digits below
            // the leading digit of the printed value
            let sci = format!("{:.*e}", prec, x.in_expanded(radix));
            let back = RBig::from_str_expanded(&sci, radix).unwrap();
            let exp: isize = sci.rsplit(['e', '@']).next().unwrap().parse().unwrap();
            let half_ulp = half_ulp * RBig::from(radix).pow(exp);
            let err = if back > x { &back - &x } else { &x - &back };
            prop_assert!(err <= half_ulp, "{} in radix {} printed as {}", x, radix, sci);
        }
    }

    /// `in_radix` output, in both the lower-case and alternate forms, parses back.
    #[test]
    fn radix_roundtrip((x, radix) in helpers::parse_format_strategy()) {
        let printed = format!("{}", x.in_radix(radix));
        let back = RBig::from_str_radix(&printed, radix as u32).unwrap();
        prop_assert_eq!(back, x.clone(), "radix {}, printed {}", radix, printed);

        let printed = format!("{:#}", x.in_radix(radix));
        let back = RBig::from_str_radix(&printed, radix as u32).unwrap();
        prop_assert_eq!(back, x, "radix {}, printed {}", radix, printed);
    }
}
