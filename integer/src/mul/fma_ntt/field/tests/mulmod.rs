use super::super::*;

fn fixed_word(index: u64, salt: u64) -> u64 {
    index
        .wrapping_mul(0x9E37_79B9_7F4A_7C15)
        .rotate_left(17)
        .wrapping_add(salt.wrapping_mul(0xC2B2_AE3D_27D4_EB4F))
}

/// The exact remainder of a*b modulo p, as f64.
fn oracle(field: Field, a: u64, b: u64) -> f64 {
    let p = field.modulus_u64();
    ((a as u128 * b as u128) % p as u128) as f64
}

/// The mulmod body forced through the `libm` calls that `no_std` builds
/// use instead of std's `f64::mul_add`; validated against the same
/// integer oracle so the libm path is covered on every test build.
fn mulmod_libm(field: Field, a: f64, b: f64) -> f64 {
    let h = a * b;
    let e = libm::fma(a, b, -h);
    let q = libm::fma(h, field.pinv, INTEGER_ROUNDING_BIAS) - INTEGER_ROUNDING_BIAS;
    let d = libm::fma(-q, field.p, h);
    let r = d + e;
    if r < 0.0 {
        r + field.p
    } else {
        r
    }
}
#[test]
fn test_mulmod_edge_values() {
    for field in FIELDS {
        let p = field.modulus_u64();
        // Values chosen to straddle the hard spots: quotients near
        // half-integers, operands near p/2 and near 2^49.
        let hard = [
            0u64,
            1,
            2,
            3,
            p >> 1,
            (p >> 1) - 1,
            (p >> 1) + 1,
            p - 2,
            p - 1,
            1 << 32,
            (1 << 32) - 1,
            1 << 45,
            (1 << 45) - 1,
            1 << 49,
            (1 << 49) - 1,
        ];
        for &a in &hard {
            for &b in &hard {
                let expected = oracle(field, a, b);
                let got = field.mulmod(a as f64, b as f64);
                assert_eq!(got, expected, "mulmod({a}, {b})");
                assert!((0.0..field.modulus()).contains(&got));
            }
        }
    }
}

#[test]
fn test_mulmod_fixed_against_oracle() {
    for field in FIELDS {
        let p = field.modulus_u64();
        let hard = [
            0u64,
            1,
            2,
            p / 2,
            (p / 2) + 1,
            p - 3,
            p - 2,
            p - 1,
            1 << 32,
            (1 << 45) - 1,
            1 << 49,
        ];
        let check = |a: u64, b: u64| {
            let af = a as f64;
            let bf = b as f64;
            assert_eq!(field.mulmod(af, bf), oracle(field, a, b), "mulmod({a}, {b})");
            assert_eq!(mulmod_libm(field, af, bf), oracle(field, a, b), "mulmod_libm({a}, {b})");
        };
        for &a in &hard {
            for &b in &hard {
                check(a, b);
            }
        }
        for i in 0..1024u64 {
            check(fixed_word(i, 0x601) % p, fixed_word(i + 1024, 0x602) % p);
        }
    }
}
#[test]
fn test_mulmod_first_operand_two_p() {
    // The butterflies pass the biased difference `u - v + p`, so the
    // first operand may reach `2p - 1`. Check the budget closure (the
    // biased sum must stay below `2^53`) against the integer oracle,
    // including the `a = p` tie and the extremes.
    for field in FIELDS {
        let p = field.modulus_u64();
        let inputs = [0, 1, p - 1, p, p + 1, 2 * p - 3, 2 * p - 2, 2 * p - 1];
        let got = dispatch!(crate::mul::fma_ntt::level(), simd => {
            let va = inputs.map(|a| a as f64).simd_into(simd);
            let vb = f64x8::splat(simd, (p - 1) as f64);
            <[f64; 8]>::from(field.mulmod_lanes(va, vb))
        });
        assert_eq!(got, inputs.map(|a| oracle(field, a, p - 1)));
        for &a in &inputs {
            for &b in &[0u64, 1, p / 2, p - 1] {
                assert_eq!(
                    field.mulmod(a as f64, b as f64),
                    oracle(field, a, b),
                    "mulmod({a}, {b}) boundary"
                );
                assert_eq!(
                    mulmod_libm(field, a as f64, b as f64),
                    oracle(field, a, b),
                    "mulmod_libm({a}, {b}) boundary"
                );
            }
        }
    }
}
