//! Large integer campaigns moved out of the routine random integration tests.
//!
//! Each proptest case runs both the 100,000- and 1,000,000-bit sizes. GCD has a
//! separate budget so its quadratic cost cannot dominate the arithmetic campaign.
//! All properties are exact algebraic checks; no approximate oracle is used.
//!
//! Reproduce a smoke run with:
//! `FUZZ_CASES=1 FUZZ_SEED=3 cargo test --release --manifest-path fuzz/Cargo.toml \
//! --test integer_stress -- --ignored --test-threads=1`
//! Set `RUSTFLAGS='--cfg force_bits="16"'` (or 32/64) to exercise each Word width.

use dashu::base::{DivRem, ExtendedGcd, Gcd};
use dashu::integer::{UBig, fast_div::ConstDivisor};
use proptest::prelude::*;
use rand::{RngExt, SeedableRng, rngs::StdRng};

proptest! {
    #![proptest_config(fuzz::fuzz_config())]

    #[test]
    #[ignore]
    fn large_arithmetic(seed in any::<u64>()) {
        let mut rng = StdRng::seed_from_u64(seed);
        let p = UBig::from(1_000_000_007u32);
        for bits in [100_000, 1_000_000] {
            let a_bits = bits;
            let b_bits = rng.random_range(10..=bits);
            let a = fuzz::random_ubig_bits(&mut rng, a_bits);
            let b = fuzz::random_ubig_bits(&mut rng, b_bits);
            let c = fuzz::random_ubig_bits(&mut rng, a_bits) % &a;
            let radix = rng.random_range(2u8..=36);
            assert_eq!(
                UBig::from_str_radix(&a.in_radix(radix).to_string(), radix as u32).unwrap(),
                a
            );
            assert_eq!((&a + &b) % &p, ((&a % &p) + (&b % &p)) % &p);
            assert_eq!(&a + &b - &a, b);
            let product = &a * &b;
            assert_eq!(&product % &p, ((&a % &p) * (&b % &p)) % &p);
            assert_eq!((product + &c).div_rem(&a), (b.clone(), c));
            assert_eq!((&a + 1u8) * (&a - 1u8), a.sqr() - 1u8);
        }
        // The old loop repeated this same identity for every eighth sample.
        let exponent = 100_000;
        assert_eq!((UBig::from(5u8).pow(exponent) + 1u8).ilog(&UBig::from(25u8)), exponent / 2);
    }

    #[test]
    #[ignore]
    fn large_gcd(seed in any::<u64>()) {
        let mut rng = StdRng::seed_from_u64(seed);
        for bits in [100_000, 1_000_000] {
            let a = fuzz::random_ubig_bits(&mut rng, bits);
            let b = fuzz::random_ubig_bits(&mut rng, bits);
            let (g, ca, cb) = (&a).gcd_ext(&b);
            assert_eq!(g, (&a).gcd(&b));
            assert_eq!(&a % &g, UBig::ZERO);
            assert_eq!(&b % &g, UBig::ZERO);
            assert_eq!(a * ca + b * cb, g.into());
        }
    }

    #[test]
    #[ignore]
    fn large_modular_arithmetic(seed in any::<u64>()) {
        let mut rng = StdRng::seed_from_u64(seed);
        let p = ConstDivisor::new(UBig::from(1_000_000_007u32));
        let one = p.reduce(UBig::ONE);
        let zero = p.reduce(UBig::ZERO);
        for bits in [100_000, 1_000_000] {
            let a = p.reduce(fuzz::random_ubig_bits(&mut rng, bits));
            let b = p.reduce(fuzz::random_ubig_bits(&mut rng, bits));
            assert_eq!(&a + &b - &a, b);
            // Reduction can map a nonzero input to zero, which has no inverse.
            if a != zero {
                assert_eq!(&a * &b / &a, b);
            }
            assert_eq!((&a + &one) * (&a - &one), a.sqr() - &one);
        }
    }
}


/// Operands beyond the largest transform of the word size: with 32-bit words a single
/// convolution takes operands of at most 2^26 + 1 words in total, so two operands of
/// 2^25 + 1 words each (1 Gibit) have to be multiplied piecewise.
///
/// The splitting itself is covered by a unit test with short pieces; this runs the real
/// sizes. It needs about 4 GiB of memory on a 64-bit host and a minute in a release build:
///
/// ```text
/// RUSTFLAGS='--cfg force_bits="32"' cargo test --release --manifest-path fuzz/Cargo.toml \
///     --test integer_stress -- test_mul_beyond_largest_transform --ignored --nocapture
/// ```
#[test]
#[ignore = "takes several GiB of memory; run in release with 32-bit words on a 64-bit host"]
fn test_mul_beyond_largest_transform() {
    use dashu::integer::{UBig, Word};

    if Word::BITS != 32 || usize::BITS != 64 {
        eprintln!("skipping test_mul_beyond_largest_transform: requires 32-bit words and a 64-bit host");
        return;
    }
    let bits = 32usize << 25;

    // the smallest operands that do not fit: sparse ...
    let x = UBig::ONE << bits;
    assert!(x.sqr() == UBig::ONE << (2 * bits));
    let y = (UBig::ONE << bits) + UBig::ONE;
    assert!(&x * &y == (UBig::ONE << (2 * bits)) + (UBig::ONE << bits));

    // ... and dense: (2^p - 1)^2 = 2^(2p) - 2^(p+1) + 1
    let p = bits + 37;
    let x = (UBig::ONE << p) - UBig::ONE;
    assert!(x.sqr() == (UBig::ONE << (2 * p)) - (UBig::ONE << (p + 1)) + UBig::ONE);
    // (2^p - 1)(2^q - 3) = 2^(p+q) - 3*2^p - 2^q + 3
    let q = bits + 32 * 1000 + 5;
    let y = (UBig::ONE << q) - UBig::from(3u8);
    assert!(
        &x * &y == (UBig::ONE << (p + q)) - (UBig::from(3u8) << p) - (UBig::ONE << q)
            + UBig::from(3u8)
    );
}
