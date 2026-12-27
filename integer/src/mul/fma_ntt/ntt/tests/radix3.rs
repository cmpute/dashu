use super::super::*;
use super::common::*;
use crate::mul::fma_ntt::field::{OMEGA0, OMEGA1, P0};
use alloc::vec;
use alloc::vec::Vec;

/// The direct (textbook) radix-3 DIF butterfly: four internal
/// multiplies per triad. Kept only for the A/B probe below.
#[cfg_attr(not(debug_assertions), inline(always))]
fn r3_dif_stage_direct<S: Simd>(
    simd: S,
    a: &mut [f64],
    s: usize,
    field: Field,
    omega3: f64,
    omega3sq: f64,
    frac: &[f64],
) {
    if s < 8 {
        for n1 in 0..s {
            let x0 = a[n1];
            let x1 = a[n1 + s];
            let x2 = a[n1 + 2 * s];
            let v0 = field.addmod(field.addmod(x0, x1), x2);
            let v1 = field
                .addmod(field.addmod(x0, field.mulmod(omega3, x1)), field.mulmod(omega3sq, x2));
            let v2 = field
                .addmod(field.addmod(x0, field.mulmod(omega3sq, x1)), field.mulmod(omega3, x2));
            a[n1] = v0;
            a[n1 + s] = field.mulmod(v1, frac[n1]);
            a[n1 + 2 * s] = field.mulmod(v2, frac[s + n1]);
        }
    } else {
        let w3 = f64x8::splat(simd, omega3);
        let w3sq = f64x8::splat(simd, omega3sq);
        for n1 in (0..s).step_by(8) {
            let x0 = load8(simd, a, n1);
            let x1 = load8(simd, a, n1 + s);
            let x2 = load8(simd, a, n1 + 2 * s);
            let v0 = field.addmod_lanes(field.addmod_lanes(x0, x1), x2);
            let v1 = field.addmod_lanes(
                field.addmod_lanes(x0, field.mulmod_lanes(w3, x1)),
                field.mulmod_lanes(w3sq, x2),
            );
            let v2 = field.addmod_lanes(
                field.addmod_lanes(x0, field.mulmod_lanes(w3sq, x1)),
                field.mulmod_lanes(w3, x2),
            );
            let o1 = field.mulmod_lanes(v1, load8(simd, frac, n1));
            let o2 = field.mulmod_lanes(v2, load8(simd, frac, s + n1));
            store8(a, n1, v0);
            store8(a, n1 + s, o1);
            store8(a, n1 + 2 * s, o2);
        }
    }
}

/// The direct (textbook) radix-3 DIT combine: four internal
/// multiplies per triad. Kept only for the A/B probe below.
#[cfg_attr(not(debug_assertions), inline(always))]
fn r3_dit_combine_direct<S: Simd>(
    simd: S,
    a: &mut [f64],
    s: usize,
    field: Field,
    omega3inv: f64,
    omega3inv2: f64,
    frac: &[f64],
) {
    if s < 8 {
        for n1 in 0..s {
            let u0 = field.mulmod(a[n1], frac[0]);
            let u1 = field.mulmod(a[n1 + s], frac[n1]);
            let u2 = field.mulmod(a[n1 + 2 * s], frac[s + n1]);
            a[n1] = field.addmod(field.addmod(u0, u1), u2);
            a[n1 + s] = field.addmod(
                field.addmod(u0, field.mulmod(omega3inv, u1)),
                field.mulmod(omega3inv2, u2),
            );
            a[n1 + 2 * s] = field.addmod(
                field.addmod(u0, field.mulmod(omega3inv2, u1)),
                field.mulmod(omega3inv, u2),
            );
        }
    } else {
        let w1 = f64x8::splat(simd, omega3inv);
        let w2 = f64x8::splat(simd, omega3inv2);
        let t0 = f64x8::splat(simd, frac[0]);
        for n1 in (0..s).step_by(8) {
            let u0 = field.mulmod_lanes(load8(simd, a, n1), t0);
            let u1 = field.mulmod_lanes(load8(simd, a, n1 + s), load8(simd, frac, n1));
            let u2 = field.mulmod_lanes(load8(simd, a, n1 + 2 * s), load8(simd, frac, s + n1));
            let m11 = field.mulmod_lanes(w1, u1);
            let m12 = field.mulmod_lanes(w2, u2);
            let m21 = field.mulmod_lanes(w2, u1);
            let m22 = field.mulmod_lanes(w1, u2);
            store8(a, n1, field.addmod_lanes(field.addmod_lanes(u0, u1), u2));
            store8(a, n1 + s, field.addmod_lanes(field.addmod_lanes(u0, m11), m12));
            store8(a, n1 + 2 * s, field.addmod_lanes(field.addmod_lanes(u0, m21), m22));
        }
    }
}
/// The folded radix-3 butterfly must produce the same field elements as the
/// direct textbook form on fixed operands.
#[test]
fn test_radix3_folded_matches_direct() {
    for field in [Field::P2, Field::P3] {
        for &len in &[1536usize, 49152] {
            let (_, s) = mixed_parts(len);
            let mut scratch = vec![0.0; table_scratch_len(len)];
            build_stage_table(&mut scratch, len, field, omega_of2(field), false);
            let frac = &scratch[..2 * s];
            let omega3 = frac[s + s / 2];
            let omega3sq = field.mulmod(omega3, omega3);
            let k = s.trailing_zeros();
            let omega3inv = if k % 2 == 0 { omega3sq } else { omega3 };
            let omega3inv2 = field.mulmod(omega3inv, omega3inv);

            let base: Vec<f64> = pattern_input(field, len, 0xF00D_BEEF)
                .into_iter()
                .map(|x| x as f64)
                .collect();

            // Each level starts from its own copies of the operands.
            let (new_a, old_a) = at_test_levels!(simd => {
                let mut new_a = base.clone();
                let mut old_a = base.clone();
                r3_dif_stage(simd, &mut new_a, s, field, omega3, frac);
                r3_dif_stage_direct(simd, &mut old_a, s, field, omega3, omega3sq, frac);
                (new_a, old_a)
            });
            assert_eq!(new_a, old_a, "DIF butterfly mismatch {field:?} len={len}");
            let (new_b, old_b) = at_test_levels!(simd => {
                let mut new_b = old_a.clone();
                let mut old_b = old_a.clone();
                r3_dit_combine(simd, &mut new_b, s, field, omega3inv, frac);
                r3_dit_combine_direct(
                    simd,
                    &mut old_b,
                    s,
                    field,
                    omega3inv,
                    omega3inv2,
                    frac,
                );
                (new_b, old_b)
            });
            assert_eq!(new_b, old_b, "DIT combine mismatch {field:?} len={len}");
        }
    }
}
/// The order-2^32 root for the multi-prime fields (the two-prime helper
/// above only knows P0/P1).
fn omega_of2(field: Field) -> f64 {
    match field.modulus_u64() {
        P0 => OMEGA0 as f64,
        crate::mul::fma_ntt::field::P1 => OMEGA1 as f64,
        crate::mul::fma_ntt::field::P2 => crate::mul::fma_ntt::field::OMEGA2 as f64,
        _ => crate::mul::fma_ntt::field::OMEGA3 as f64,
    }
}
