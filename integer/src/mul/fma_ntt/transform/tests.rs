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
    let mut state = 0x0dd_ba11_5eed_f00du64;
    let mut residue = |p: u64| {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((state >> 16) % p) as f64
    };
    for field in [Field::P0, Field::P1] {
        let (omega, omega_inv) = omega_of(field);
        let p = field.modulus_u64();
        for log_len in 4..=10 {
            let len = 1usize << log_len;
            let input: Vec<f64> = (0..len).map(|_| residue(p)).collect();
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

/// Throughput of the stage kernels on L1-resident blocks (diagnostic):
/// four independent blocks in round-robin, so nothing chains across
/// calls; the median nanoseconds per butterfly over 15 batches of
/// 2000 calls after a 0.7 s warm-up.
///
/// `RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release --features fma-ntt --lib mul::fma_ntt::transform::tests::bench_stage_kernels -- --ignored --nocapture --exact`
#[test]
#[ignore]
#[cfg(feature = "std")]
fn bench_stage_kernels() {
    use std::hint::black_box;
    use std::time::{Duration, Instant};

    fn time(label: String, butterflies: f64, mut call: impl FnMut()) {
        let mut times = Vec::new();
        let warm_until = Instant::now() + Duration::from_millis(700);
        while times.len() < 15 {
            let start = Instant::now();
            for _ in 0..2000 {
                call();
            }
            let dt = start.elapsed().as_nanos() as f64 / 2000.0;
            if Instant::now() >= warm_until {
                times.push(dt);
            }
        }
        times.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let ns = times[7];
        println!("{label}: {ns:.2} ns per call, {:.3} ns per butterfly", ns / butterflies);
    }

    let field = Field::P0;
    let p = field.modulus_u64();
    let mut state = 0x1234_5678_9abc_def0u64;
    let mut residue = || {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((state >> 16) % p) as f64
    };
    // Eight iterations of eight butterflies fit one 64-element slice;
    // four slices keep the calls independent.
    const N: usize = 64;
    let mut lo: Vec<f64> = (0..4 * N).map(|_| residue()).collect();
    let mut hi: Vec<f64> = (0..4 * N).map(|_| residue()).collect();
    let w: Vec<f64> = (0..N).map(|_| residue()).collect();
    let pv = f64x8::splat(field.modulus());
    for h in [8usize, 64] {
        let (l, r, ww) = (&mut lo, &mut hi, &w);
        time(format!("simd_block_dif h={h}"), (4 * h) as f64, move || {
            for b in 0..4 {
                simd_block_dif(
                    &mut l[b * N..b * N + h],
                    &mut r[b * N..b * N + h],
                    &ww[..h],
                    h,
                    field,
                    pv,
                );
            }
            black_box((&l[..8], &r[..8]));
        });
    }
    for h in [8usize, 64] {
        let (l, r, ww) = (&mut lo, &mut hi, &w);
        time(format!("simd_block_dit h={h}"), (4 * h) as f64, move || {
            for b in 0..4 {
                simd_block_dit(
                    &mut l[b * N..b * N + h],
                    &mut r[b * N..b * N + h],
                    &ww[..h],
                    h,
                    field,
                );
            }
            black_box((&l[..8], &r[..8]));
        });
    }
    // The scalar stages of a 64-point transform (m = 8, 4, 2), the
    // DIF ones over two operands as the sweep interleaves them.
    for (m, h) in [(8usize, 4usize), (4, 2), (2, 1)] {
        let (l, r, ww) = (&mut lo, &mut hi, &w);
        time(format!("scalar_stage_dif m={m} (pair)"), 4.0 * 64.0, move || {
            for b in 0..4 {
                scalar_stage_dif(
                    &mut l[b * N..b * N + N],
                    Some(&mut r[b * N..b * N + N]),
                    N,
                    m,
                    h,
                    field,
                    &ww[..h],
                );
            }
            black_box((&l[..8], &r[..8]));
        });
    }
    for (m, h) in [(8usize, 4usize), (4, 2), (2, 1)] {
        let l = &mut lo;
        let ww = &w;
        time(format!("scalar_stage_dit m={m}"), 2.0 * 64.0, move || {
            for b in 0..4 {
                scalar_stage_dit(&mut l[b * N..b * N + N], N, m, h, field, &ww[..h]);
            }
            black_box(&l[..8]);
        });
    }
    // The fused small stages against the three scalar stages they
    // replace, on a real stage table.
    for h in [16usize, 64] {
        let (l, ww) = (&mut lo, &w);
        time(format!("tail_dif len={} (vs scalar)", 4 * h), 4.0 * 1.5 * h as f64, move || {
            for b in 0..4 {
                tail_dif(&mut l[b * N..b * N + h], h, &ww[..7], field);
            }
            black_box(&l[..8]);
        });
    }
    for h in [16usize, 64] {
        let (r, ww) = (&mut hi, &w);
        time(format!("tail_dit len={} (vs scalar)", 4 * h), 4.0 * 1.5 * h as f64, move || {
            for b in 0..4 {
                tail_dit(&mut r[b * N..b * N + h], h, &ww[..7], field);
            }
            black_box(&r[..8]);
        });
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

fn lcg(state: &mut u64) -> u64 {
    *state = state
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    state.rotate_right(16)
}

fn random_input(field: Field, len: usize, state: &mut u64) -> Vec<u64> {
    (0..len).map(|_| lcg(state) % field.modulus_u64()).collect()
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
#[cfg(feature = "std")]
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
#[cfg(feature = "std")]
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

/// Same-binary A/B of the folded radix-3 butterfly (one internal
/// multiply, `omega3^2 = -1 - omega3`) against the direct textbook
/// form (four multiplies), on the radix-3 stage/combine kernels over
/// mixed lengths. Run with:
/// `RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release --features fma-ntt --lib radix3_butterfly_ab -- --ignored --nocapture --exact`
#[test]
#[ignore]
#[cfg(feature = "std")]
fn radix3_butterfly_ab() {
    use std::time::Instant;
    for field in [Field::P2, Field::P3] {
        for &len in &[1536usize, 49152] {
            let (_, s) = mixed_parts(len);
            let mut scratch = vec![0.0; table_scratch_len(len)];
            build_stage_table(&mut scratch, len, field, omega_of2(field), false);
            let frac = &scratch[..2 * s];
            let omega3 = frac[s + s / 2];
            let omega3sq = field.mulmod(omega3, omega3);
            // inverse-side constants, same parity rule as
            // `inverse_with_table` (s = 2^k, k = s.trailing_zeros()).
            let k = s.trailing_zeros();
            let omega3inv = if k % 2 == 0 { omega3sq } else { omega3 };
            let omega3inv2 = field.mulmod(omega3inv, omega3inv);

            let mut state = 0xfeed_beef_1234_5678u64;
            let base: Vec<f64> = (0..len)
                .map(|_| (lcg(&mut state) % field.modulus_u64()) as f64)
                .collect();

            // Bit-exactness: the folded form must produce the very
            // same field elements as the direct form.
            let mut new_a = base.clone();
            let mut old_a = base.clone();
            r3_dif_stage(&mut new_a, s, field, omega3, frac);
            r3_dif_stage_direct(&mut old_a, s, field, omega3, omega3sq, frac);
            assert_eq!(new_a, old_a, "DIF butterfly mismatch");
            let mut new_b = old_a.clone();
            let mut old_b = old_a.clone();
            r3_dit_combine(&mut new_b, s, field, omega3inv, frac);
            r3_dit_combine_direct(&mut old_b, s, field, omega3inv, omega3inv2, frac);
            assert_eq!(new_b, old_b, "DIT combine mismatch");

            // Interleaved timing, best of the rounds after warmup.
            let mut t_new = f64::MAX;
            let mut t_old = f64::MAX;
            for round in 0..9 {
                let mut wa = base.clone();
                let mut wb = base.clone();
                let t = Instant::now();
                r3_dif_stage(&mut wa, s, field, omega3, frac);
                r3_dit_combine(&mut wa, s, field, omega3inv, frac);
                let tn = t.elapsed().as_secs_f64() * 1e6;
                let t = Instant::now();
                r3_dif_stage_direct(&mut wb, s, field, omega3, omega3sq, frac);
                r3_dit_combine_direct(&mut wb, s, field, omega3inv, omega3inv2, frac);
                let to = t.elapsed().as_secs_f64() * 1e6;
                if round >= 2 {
                    t_new = t_new.min(tn);
                    t_old = t_old.min(to);
                }
            }
            println!(
                "{field:?} len={len}: folded {t_new:.1} us vs direct {t_old:.1} us ({:.3}x)",
                t_new / t_old
            );
        }
    }
}

/// The order-2^32 root for the multi-prime fields (the two-prime helper
/// above only knows P0/P1).
#[cfg(feature = "std")]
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
        let mut state = 0xdead_beef_cafe_0001u64;
        for &len in &[2usize, 4, 6, 8, 12, 16, 24, 32, 48, 96] {
            let input = random_input(field, len, &mut state);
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
        let mut state = 0xdead_beef_cafe_0002u64;
        for &len in &[2usize, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96] {
            let input = random_input(field, len, &mut state);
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
        let mut state = 0xdead_beef_cafe_0005u64;
        for &len in &[2usize, 4, 8, 32, 64] {
            let input = random_input(field, len, &mut state);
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
        let mut state = 0xdead_beef_cafe_0003u64;
        for &len in &[4usize, 6, 8, 12, 16, 24, 32, 48] {
            let a = random_input(field, len, &mut state);
            let b = random_input(field, len, &mut state);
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
        let mut state = 0xdead_beef_cafe_0004u64;
        for &len in &[2usize, 4, 8] {
            let input = random_input(field, len, &mut state);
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
