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

fn u_to_rug(x: &UBig) -> rug::Integer {
    x.to_string().parse::<rug::Integer>().unwrap()
}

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


// The bound-stopping partial Euclid algorithm on large operands against an exact
// reference: the sequence is walked with `rug` down to the bound, which costs
// quadratic time and keeps the sizes at 16k and 64k bits. The bounds sit at the
// square root of the larger operand (the shape Cornacchia's method inspects) and
// at a half, a quarter and an eighth of it.
proptest! {
    #![proptest_config(fuzz::fuzz_config())]

    #[test]
    #[ignore]
    fn large_partial_euclid(seed in any::<u64>()) {
        use dashu::base::{PartialEuclid, SquareRoot};

        let mut rng = StdRng::seed_from_u64(seed);
        for bits in [16_000usize, 64_000] {
            let mut pairs = Vec::new();
            let a = fuzz::random_ubig_bits(&mut rng, bits);
            let b = fuzz::random_ubig_bits(&mut rng, bits) % &a;
            pairs.push((a, b));
            let g = fuzz::random_ubig_bits(&mut rng, bits / 16) | UBig::ONE;
            let (u, v) = (
                fuzz::random_ubig_bits(&mut rng, bits - bits / 16),
                fuzz::random_ubig_bits(&mut rng, bits - bits / 16),
            );
            let (a, b) = (&g * &u, &g * &v);
            pairs.push(if a > b { (a, b) } else { (b, a) });
            let (mut fa, mut fb) = (UBig::from(2u8), UBig::ONE);
            while fa.bit_len() < bits {
                let next = &fa + &fb;
                fb = fa.clone();
                fa = next;
            }
            pairs.push((fa, fb));

            for (a, b) in pairs {
                let a = a.clone();
                let b = b.clone();
                let half = &a >> (bits / 2);
                let bounds = [
                    half.clone(),
                    &half + UBig::ONE,
                    &half - UBig::ONE,
                    &a >> (bits / 4),
                    &a >> (bits / 8),
                    a.sqrt(),
                ];
                for bound in bounds {
                    // the reference walk
                    let (mut prev, mut curr, mut next) =
                        (u_to_rug(&a), u_to_rug(&b), rug::Integer::new());
                    let bound_rug = u_to_rug(&bound);
                    while curr > bound_rug {
                        rug::Assign::assign(&mut next, &prev % &curr);
                        std::mem::swap(&mut prev, &mut curr);
                        std::mem::swap(&mut curr, &mut next);
                    }
                    let (d_prev, d_curr) = (&a).partial_euclid(&b, &bound);
                    assert_eq!(d_prev.to_string(), prev.to_string(), "{bits} bits, bound {bound:?}");
                    assert_eq!(d_curr.to_string(), curr.to_string(), "{bits} bits, bound {bound:?}");
                }
            }
        }
    }
}

/// The half reduction of the GCD family against the Lehmer rounds alone (the
/// recursion switched off through the runtime threshold override): the gcd, the
/// Bezout coefficients and the first crossing pairs must agree bit for bit up
/// to a million bits. The threshold variable is process-wide, so run with
/// `--test-threads=1`:
///
/// ```text
/// cargo test --release --manifest-path fuzz/Cargo.toml --features half-gcd-baseline \
///     --test integer_stress -- half_gcd_matches_lehmer_rounds --ignored --test-threads=1
/// ```
///
/// The kernel runs use the default threshold unless `DASHU_THRESHOLD_HALF_GCD`
/// is set in the environment, which selects the threshold of the campaign (the
/// double-word Lehmer rounds of the levels only run above about 150 words).
#[cfg(feature = "half-gcd-baseline")]
mod half_gcd_baseline {
    use super::*;
    use dashu::base::PartialEuclid;
    use dashu::integer::IBig;

    fn results(a: &UBig, b: &UBig, bits: usize) -> Vec<String> {
        let mut out = vec![a.gcd(b).to_string()];
        for (x, y) in [(a, b), (b, a)] {
            let (g, p, q) = x.gcd_ext(y);
            out.push(format!("{g}|{p}|{q}"));
        }
        for shift in [bits / 2, bits / 3, bits - 1] {
            let (prev, curr) = a.partial_euclid(b, &(a >> shift));
            out.push(format!("{prev}|{curr}"));
        }
        out
    }

    fn with_lehmer_only<T>(f: impl FnOnce() -> T) -> T {
        // the campaign runs with `--test-threads=1` (see the module documentation),
        // so no other thread reads or writes the environment concurrently
        let previous = unsafe { std::env::var_os("DASHU_THRESHOLD_HALF_GCD") };
        unsafe {
            std::env::set_var("DASHU_THRESHOLD_HALF_GCD", "18446744073709551615");
        }
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(f));
        // restore what the kernel runs of the campaign use (see the module
        // documentation)
        unsafe {
            match previous {
                Some(value) => std::env::set_var("DASHU_THRESHOLD_HALF_GCD", value),
                None => std::env::remove_var("DASHU_THRESHOLD_HALF_GCD"),
            }
        }
        match result {
            Ok(v) => v,
            Err(e) => std::panic::resume_unwind(e),
        }
    }

    proptest! {
        #![proptest_config(fuzz::fuzz_config())]

        #[test]
        #[ignore]
        fn half_gcd_matches_lehmer_rounds(seed in any::<u64>()) {
            let mut rng = StdRng::seed_from_u64(seed);
            for bits in [16_000usize, 100_000, 1_000_000] {
                let mut pairs = Vec::new();
                let a = fuzz::random_ubig_bits(&mut rng, bits);
                let b = fuzz::random_ubig_bits(&mut rng, bits) % &a;
                pairs.push((a, b));
                let (a, b) = (
                    fuzz::random_ubig_bits(&mut rng, bits),
                    fuzz::random_ubig_bits(&mut rng, bits / 8),
                );
                pairs.push((a, b));
                let g = fuzz::random_ubig_bits(&mut rng, bits / 16) | UBig::ONE;
                let (u, v) = (
                    fuzz::random_ubig_bits(&mut rng, bits - bits / 16),
                    fuzz::random_ubig_bits(&mut rng, bits - bits / 16),
                );
                let (a, b) = (&g * &u, &g * &v);
                pairs.push(if a > b { (a, b) } else { (b, a) });
                let (mut fa, mut fb) = (UBig::from(2u8), UBig::ONE);
                while fa.bit_len() < bits {
                    let next = &fa + &fb;
                    fb = fa.clone();
                    fa = next;
                }
                pairs.push((fa, fb));

                for (a, b) in pairs {
                    let kernel = results(&a, &b, bits);
                    let lehmer = with_lehmer_only(|| results(&a, &b, bits));
                    assert_eq!(kernel, lehmer, "{bits} bits, operands {a:?} {b:?}");
                    let (g, x, y) = (&a).gcd_ext(&b);
                    assert_eq!(x * IBig::from(a.clone()) + y * IBig::from(b.clone()), IBig::from(g));
                }
            }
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
