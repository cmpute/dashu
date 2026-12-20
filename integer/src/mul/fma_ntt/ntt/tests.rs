use super::*;
use crate::mul::fma_ntt::field::{OMEGA0, OMEGA1, OMEGA_INV0, OMEGA_INV1, P0};
#[cfg(not(feature = "std"))]
use alloc::vec;
#[cfg(not(feature = "std"))]
use alloc::vec::Vec;

fn omega_of(field: Field) -> (f64, f64) {
    if field.modulus_u64() == P0 {
        (OMEGA0 as f64, OMEGA_INV0 as f64)
    } else {
        (OMEGA1 as f64, OMEGA_INV1 as f64)
    }
}

/// x^e mod p with u128 intermediates, for reference computations.
fn pow_mod(x: u64, mut e: u64, p: u64) -> u64 {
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

/// The fused small stages must be bit-identical to the three scalar
/// stages they replace, on real stage tables of both directions, for
/// every length from the first the fused form covers up.
#[test]
fn test_fused_tail_matches_scalar_stages() {
    for field in [Field::P0, Field::P1] {
        let (omega, omega_inv) = omega_of(field);
        let p = field.modulus_u64();
        for log_len in [4usize, 5, 6, 8, 10] {
            let len = 1usize << log_len;
            let input: Vec<f64> = pattern_input(field, len, 0x0ddb_a115)
                .into_iter()
                .map(|x| (x % p) as f64)
                .collect();
            for inverse in [false, true] {
                let mut table = vec![0.0; len - 1];
                build_stage_table(
                    &mut table,
                    len,
                    field,
                    if inverse { omega_inv } else { omega },
                    inverse,
                );
                let mut fused = input.clone();
                let mut scalar = input.clone();
                if inverse {
                    tail_dit(&mut fused, len, &table, field);
                    for (m, h) in [(2usize, 1usize), (4, 2), (8, 4)] {
                        scalar_stage_dit(&mut scalar, len, m, h, field, &table[h - 1..2 * h - 1]);
                    }
                } else {
                    tail_dif(&mut fused, len, &table, field);
                    for (m, h) in [(8usize, 4usize), (4, 2), (2, 1)] {
                        scalar_stage_dif(
                            &mut scalar,
                            None,
                            len,
                            m,
                            h,
                            field,
                            &table[h - 1..2 * h - 1],
                        );
                    }
                }
                assert_eq!(fused, scalar, "len {len} inverse {inverse}");
                assert!(fused.iter().all(|&v| (0.0..field.modulus()).contains(&v)));
            }
        }
    }
}

/// Naive integer DFT with the same length-L root the transform uses.
fn naive_dft(input: &[u64], field: Field) -> Vec<u64> {
    let p = field.modulus_u64();
    let (omega, _) = omega_of(field);
    let l = input.len() as u64;
    // The transform's root is omega^(2^32/l) for pure powers of two;
    // for mixed 3*2^k lengths, omega^(2^(32-k)) * omega3 (the order-3
    // part of the group lives outside <omega>).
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

/// Naive cyclic convolution modulo p.
fn naive_cyclic_conv(a: &[u64], b: &[u64], field: Field) -> Vec<u64> {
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

/// Fixed deterministic residue values modulo `p` for tests (no RNG state).
fn pattern_input(field: Field, len: usize, salt: u64) -> Vec<u64> {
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

fn as_f64(input: &[u64]) -> Vec<f64> {
    input.iter().map(|&x| x as f64).collect()
}

/// Index bit-reversed within `len` bits: position i of the
/// Gentleman-Sande output holds X[rev(i)].
fn rev_index(i: usize, len: usize) -> usize {
    (i.reverse_bits()) >> (usize::BITS - len.trailing_zeros())
}

/// The direct (textbook) radix-3 DIF butterfly: four internal
/// multiplies per triad. Kept only for the A/B probe below.
fn r3_dif_stage_direct(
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
        let w3 = f64x8::splat(omega3);
        let w3sq = f64x8::splat(omega3sq);
        for n1 in (0..s).step_by(8) {
            let x0 = load8(a, n1);
            let x1 = load8(a, n1 + s);
            let x2 = load8(a, n1 + 2 * s);
            let v0 = field.addmod_lanes(field.addmod_lanes(x0, x1), x2);
            let v1 = field.addmod_lanes(
                field.addmod_lanes(x0, field.mulmod_lanes(w3, x1)),
                field.mulmod_lanes(w3sq, x2),
            );
            let v2 = field.addmod_lanes(
                field.addmod_lanes(x0, field.mulmod_lanes(w3sq, x1)),
                field.mulmod_lanes(w3, x2),
            );
            let o1 = field.mulmod_lanes(v1, load8(frac, n1));
            let o2 = field.mulmod_lanes(v2, load8(frac, s + n1));
            store8(a, n1, v0);
            store8(a, n1 + s, o1);
            store8(a, n1 + 2 * s, o2);
        }
    }
}

/// The direct (textbook) radix-3 DIT combine: four internal
/// multiplies per triad. Kept only for the A/B probe below.
fn r3_dit_combine_direct(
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
        let w1 = f64x8::splat(omega3inv);
        let w2 = f64x8::splat(omega3inv2);
        let t0 = f64x8::splat(frac[0]);
        for n1 in (0..s).step_by(8) {
            let u0 = field.mulmod_lanes(load8(a, n1), t0);
            let u1 = field.mulmod_lanes(load8(a, n1 + s), load8(frac, n1));
            let u2 = field.mulmod_lanes(load8(a, n1 + 2 * s), load8(frac, s + n1));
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

            let mut new_a = base.clone();
            let mut old_a = base.clone();
            r3_dif_stage(&mut new_a, s, field, omega3, frac);
            r3_dif_stage_direct(&mut old_a, s, field, omega3, omega3sq, frac);
            assert_eq!(new_a, old_a, "DIF butterfly mismatch {field:?} len={len}");
            let mut new_b = old_a.clone();
            let mut old_b = old_a;
            r3_dit_combine(&mut new_b, s, field, omega3inv, frac);
            r3_dit_combine_direct(&mut old_b, s, field, omega3inv, omega3inv2, frac);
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

#[test]
fn test_forward_matches_naive_dft() {
    for field in [Field::P0, Field::P1] {
        for (i, &len) in [2usize, 4, 6, 8, 12, 16, 24, 32].iter().enumerate() {
            let input = pattern_input(field, len, 0xdead_beef_cafe_0001u64.wrapping_add(i as u64));
            let expected = naive_dft(&input, field);

            let mut buf = as_f64(&input);
            forward(
                &mut buf,
                len,
                field,
                omega_of(field).0,
                &mut vec![0.0; table_scratch_len(len)],
            );
            // Pure lengths: position i holds X[rev(i)]. Mixed
            // lengths: position s*S + j' holds X[3*rev_S(j') + s]
            // (the radix-3 stage makes every third frequency a
            // slice; the sub-sweep bit-reverses within it).
            let freq_at = |i: usize| -> usize {
                if len % 3 == 0 {
                    let s = len / 3;
                    3 * rev_index(i % s, s) + i / s
                } else {
                    rev_index(i, len)
                }
            };
            for i in 0..len {
                assert_eq!(
                    buf[i],
                    expected[freq_at(i)] as f64,
                    "field {field:?} len {len} pos {i}"
                );
            }
        }
    }
}

#[test]
fn test_inverse_roundtrip() {
    for field in [Field::P0, Field::P1] {
        let (omega, omega_inv) = omega_of(field);
        for (i, &len) in [2usize, 4, 6, 8, 16, 24, 32, 64].iter().enumerate() {
            let input = pattern_input(field, len, 0xdead_beef_cafe_0002u64.wrapping_add(i as u64));
            let mut buf = as_f64(&input);
            let mut scratch = vec![0.0; table_scratch_len(len)];
            forward(&mut buf, len, field, omega, &mut scratch);
            inverse(&mut buf, len, field, omega_inv, &mut scratch);
            for (i, &x) in input.iter().enumerate() {
                assert_eq!(buf[i], x as f64, "roundtrip len {len} i={i}");
            }
        }
    }
}

#[test]
fn test_table_transforms_match_oneshot() {
    // The prebuilt-table variants must produce bit-identical results to
    // the generate-per-call ones (same tables, same sweep order).
    for field in [Field::P0, Field::P1] {
        let (omega, omega_inv) = omega_of(field);
        for (i, &len) in [2usize, 4, 8, 32, 64].iter().enumerate() {
            let input = pattern_input(field, len, 0xdead_beef_cafe_0005u64.wrapping_add(i as u64));
            let mut scratch = vec![0.0; table_scratch_len(len)];

            let mut buf1 = as_f64(&input);
            forward(&mut buf1, len, field, omega, &mut scratch);
            inverse(&mut buf1, len, field, omega_inv, &mut scratch);

            let mut fwd_table = vec![0.0; len - 1];
            let mut inv_table = vec![0.0; len - 1];
            build_stage_table(&mut fwd_table, len, field, omega, false);
            build_stage_table(&mut inv_table, len, field, omega_inv, true);
            let mut buf2 = as_f64(&input);
            forward_with_table(&mut buf2, len, field, &fwd_table);
            inverse_with_table(&mut buf2, len, field, &inv_table);

            assert_eq!(buf1, buf2, "table roundtrip len {len}");
        }
    }
}

#[test]
fn test_impulse_and_constant() {
    for field in [Field::P0, Field::P1] {
        let (omega, omega_inv) = omega_of(field);
        let p = field.modulus_u64();
        let mut scratch = vec![0.0; 16];

        // Unit impulse transforms to the all-ones spectrum.
        let mut buf = vec![0.0f64; 16];
        buf[0] = 1.0;
        forward(&mut buf, 16, field, omega, &mut scratch);
        assert!(buf.iter().all(|&x| x == 1.0));

        // Constant input transforms to c*L at k = 0 and zero elsewhere.
        let c = 123_456_789u64;
        let mut buf = vec![c as f64; 16];
        forward(&mut buf, 16, field, omega, &mut scratch);
        assert_eq!(buf[0], ((c as u128 * 16) % p as u128) as f64);
        assert!(buf[1..].iter().all(|&x| x == 0.0));
        // And the inverse restores it.
        inverse(&mut buf, 16, field, omega_inv, &mut scratch);
        assert!(buf.iter().all(|&x| x == c as f64));
    }
}

#[test]
fn test_convolution_via_pointwise() {
    for field in [Field::P0, Field::P1] {
        let (omega, omega_inv) = omega_of(field);
        for (i, &len) in [4usize, 6, 8, 16, 24, 32].iter().enumerate() {
            let a = pattern_input(field, len, 0xdead_beef_cafe_0003u64.wrapping_add(i as u64));
            let b = pattern_input(field, len, 0xdead_beef_cafe_0004u64.wrapping_add(i as u64));
            let expected = naive_cyclic_conv(&a, &b, field);

            let mut fa = as_f64(&a);
            let mut fb = as_f64(&b);
            let mut scratch = vec![0.0; table_scratch_len(len)];
            forward_pair(&mut fa, &mut fb, len, field, omega, &mut scratch);
            pointwise_mul(&mut fa, &fb, len, field);
            inverse(&mut fa, len, field, omega_inv, &mut scratch);
            for (i, &e) in expected.iter().enumerate() {
                assert_eq!(fa[i], e as f64, "conv len {len} k={k}", k = i);
            }
        }
    }
}

#[test]
fn test_inverse_power_of_two_mod_p() {
    for field in [Field::P0, Field::P1] {
        let p = field.modulus_u64();
        for k in 1u32..=32 {
            let inv = inverse_power_of_two_mod_p(k, p);
            assert_eq!((inv as u128 * (1u128 << k)) % p as u128, 1, "inv(2^{k}) mod p");
            assert!(inv < p);
        }
    }
}

#[test]
fn test_transform_short_stages_below_simd_width() {
    // Lengths whose every stage runs the scalar kernel (m < 16).
    for field in [Field::P0] {
        let (omega, omega_inv) = omega_of(field);
        for (i, &len) in [2usize, 4, 8].iter().enumerate() {
            let input = pattern_input(field, len, 0xdead_beef_cafe_0006u64.wrapping_add(i as u64));
            let expected = naive_dft(&input, field);
            let mut buf = as_f64(&input);
            let mut scratch = vec![0.0; table_scratch_len(len)];
            forward(&mut buf, len, field, omega, &mut scratch);
            for (i, &e) in expected.iter().enumerate() {
                assert_eq!(buf[rev_index(i, len)], e as f64, "short-stage len {len} k={k}", k = i);
            }
            inverse(&mut buf, len, field, omega_inv, &mut scratch);
            assert_eq!(&buf[..len], &as_f64(&input)[..]);
        }
    }
}
