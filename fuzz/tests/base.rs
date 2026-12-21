//! Differential test for the primitive `gcd`/`gcd_ext` impls against `rug::Integer` (GMP).
//!
//! The other primitive `dashu-base` trait checks are cheap and self-contained, so they live
//! in `base/tests/primitives_prop.rs`; this target keeps only the external-reference check.
//!
//! Run with: `cargo test --manifest-path fuzz/Cargo.toml --test base -- --ignored --nocapture`

use dashu::base::{ExtendedGcd, Gcd};
use proptest::prelude::*;

/// Complete a `rug` reference expression into an owned `Integer` via `Assign`.
fn rugc<S>(src: S) -> rug::Integer
where
    rug::Integer: rug::Assign<S>,
{
    let mut r = rug::Integer::new();
    rug::Assign::assign(&mut r, src);
    r
}

macro_rules! gen_uint {
    ($mod:ident, $T:ty) => {
        mod $mod {
            use super::*;

            proptest! {
                #![proptest_config(fuzz::fuzz_config())]

                #[test]
                #[ignore]
                fn gcd(a in any::<$T>(), b in any::<$T>()) {
                    prop_assume!(a != 0 || b != 0); // gcd(0, 0) panics
                    let g = a.gcd(b);
                    // g is a common divisor…
                    prop_assert_eq!(a % g, 0);
                    prop_assert_eq!(b % g, 0);
                    // …and is commutative…
                    prop_assert_eq!(b.gcd(a), g);
                    // …and (with the Bézout identity below) that makes it the *greatest*:
                    // any common divisor divides a·x + b·y = g.
                    let (g2, x, y) = a.gcd_ext(b);
                    prop_assert_eq!(g2, g);
                    let bezout = {
                        let ra = rug::Integer::from(a);
                        let rb = rug::Integer::from(b);
                        let ax = rugc(&ra * &rug::Integer::from(x));
                        let by = rugc(&rb * &rug::Integer::from(y));
                        rugc(&ax + &by)
                    };
                    prop_assert_eq!(rug::Integer::from(g), bezout);
                }
            }
        }
    };
}

gen_uint!(u8_tests, u8);
gen_uint!(u16_tests, u16);
gen_uint!(u32_tests, u32);
gen_uint!(u64_tests, u64);
gen_uint!(u128_tests, u128);
