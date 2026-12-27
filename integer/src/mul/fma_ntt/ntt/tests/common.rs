use super::super::*;
use crate::mul::fma_ntt::field::{OMEGA0, OMEGA1, OMEGA_INV0, OMEGA_INV1, P0};
#[cfg(not(feature = "std"))]
use alloc::vec::Vec;

/// Run a kernel body at every level the tests can reach — the detected
/// level (through the same `dispatch!` the entry points use) and, on
/// x86-64, the baseline SSE2 level, which has no fused multiply-add and
/// takes the software path of `mul_add_precise` — and require the two to
/// agree. Evaluates to the detected level's result, for the caller's own
/// checks against an oracle.
///
/// The body must build its operands from scratch: it runs once per level.
macro_rules! at_test_levels {
    ($simd:ident => $body:expr) => {{
        let detected = fearless_simd::dispatch!(crate::mul::fma_ntt::level(), $simd => $body);
        #[cfg(target_arch = "x86_64")]
        {
            // The compile-time baseline of x86-64 already proves SSE2.
            let $simd = fearless_simd::Level::baseline()
                .as_sse2()
                .expect("the x86-64 baseline includes SSE2");
            assert_eq!($body, detected, "the SSE2 level disagrees with the detected level");
        }
        detected
    }};
}
pub(super) use at_test_levels;

pub(super) fn omega_of(field: Field) -> (f64, f64) {
    if field.modulus_u64() == P0 {
        (OMEGA0 as f64, OMEGA_INV0 as f64)
    } else {
        (OMEGA1 as f64, OMEGA_INV1 as f64)
    }
}

pub(super) fn pow_mod(x: u64, mut e: u64, p: u64) -> u64 {
    let mut acc: u128 = 1;
    let mut base: u128 = x as u128 % p as u128;
    while e > 0 {
        if e & 1 == 1 {
            acc = acc * base % p as u128;
        }
        base = base * base % p as u128;
        e >>= 1;
    }
    acc as u64
}

/// Naive integer DFT with the same length-L root the transform uses.
pub(super) fn naive_dft(input: &[u64], field: Field) -> Vec<u64> {
    let p = field.modulus_u64();
    let (omega, _) = omega_of(field);
    let l = input.len() as u64;
    let lroot = if l % 3 == 0 {
        let k = (l / 3).trailing_zeros();
        let lr2 = pow_mod(omega as u64, 1u64 << (32 - k), p) as u128;
        let omega3 = field.omega3().expect("test field") as u128;
        (lr2 * omega3 % p as u128) as u64
    } else {
        pow_mod(omega as u64, (1u64 << 32) / l, p)
    };
    (0..l as usize)
        .map(|k| {
            let mut acc: u128 = 0;
            for (j, &x) in input.iter().enumerate() {
                let w = pow_mod(lroot, (j as u64 * k as u64) % l, p);
                acc += (x as u128 * w as u128) % p as u128;
            }
            (acc % p as u128) as u64
        })
        .collect()
}

pub(super) fn naive_cyclic_conv(a: &[u64], b: &[u64], field: Field) -> Vec<u64> {
    let p = field.modulus_u64();
    let l = a.len();
    (0..l)
        .map(|k| {
            let mut acc: u128 = 0;
            for j in 0..l {
                acc += (a[j] as u128 * b[(k + l - j) % l] as u128) % p as u128;
            }
            (acc % p as u128) as u64
        })
        .collect()
}

pub(super) fn pattern_input(field: Field, len: usize, salt: u64) -> Vec<u64> {
    let p = field.modulus_u64();
    (0..len)
        .map(|i| {
            (i as u64 + 1)
                .wrapping_mul(0x9E37_79B9_7F4A_7C15)
                .wrapping_add(salt.wrapping_mul(0xC2B2_AE3D_27D4_EB4F))
                % p
        })
        .collect()
}

pub(super) fn as_f64(input: &[u64]) -> Vec<f64> {
    input.iter().map(|&x| x as f64).collect()
}

pub(super) fn rev_index(i: usize, len: usize) -> usize {
    (i.reverse_bits()) >> (usize::BITS - len.trailing_zeros())
}
