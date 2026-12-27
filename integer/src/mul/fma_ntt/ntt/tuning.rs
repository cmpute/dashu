//! Co-located tuning bodies for the FMA-NTT stage kernels. Run through
//! `cargo bench -p dashu-int --features tuning,fma-ntt --bench tuning -- <name>`
//! on a fused 64-bit target.

use super::*;
use crate::mul::fma_ntt::field::{OMEGA0, OMEGA1, P0};
use fearless_simd::{dispatch, f64x8};
use std::hint::black_box;
use std::time::{Duration, Instant};

/// The order-2^32 root for the multi-prime fields (the two-prime helper
/// in the tests only knows P0/P1).
fn omega_of2(field: Field) -> f64 {
    match field.modulus_u64() {
        P0 => OMEGA0 as f64,
        crate::mul::fma_ntt::field::P1 => OMEGA1 as f64,
        crate::mul::fma_ntt::field::P2 => crate::mul::fma_ntt::field::OMEGA2 as f64,
        _ => crate::mul::fma_ntt::field::OMEGA3 as f64,
    }
}

/// The direct (textbook) radix-3 DIF butterfly: four internal multiplies per
/// triad, the reference for the timing A/B probe.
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

/// The direct (textbook) radix-3 DIT combine: four internal multiplies per
/// triad, the reference for the timing A/B probe.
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

/// Time `call` in batches and report the median batch as nanoseconds per
/// call (after a warmup), on L1-resident data.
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

/// Throughput of the stage kernels on L1-resident blocks (diagnostic). Run with:
///   cargo bench -p dashu-int --features tuning,fma-ntt --bench tuning -- bench_stage_kernels
fn bench_stage_kernels() {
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
    dispatch!(crate::mul::fma_ntt::level(), simd => stage_kernels_at(simd, field, &mut lo, &mut hi, &w));
}

/// The body of [`bench_stage_kernels`] at one SIMD level. Each timed call
/// runs inside the level's own context, so the kernels are inlined into it
/// wherever the timing helper invokes the closure from.
#[cfg_attr(not(debug_assertions), inline(always))]
fn stage_kernels_at<S: Simd>(simd: S, field: Field, lo: &mut [f64], hi: &mut [f64], w: &[f64]) {
    const N: usize = 64;
    let pv = f64x8::splat(simd, field.modulus());
    for h in [8usize, 64] {
        let (l, r, ww) = (&mut *lo, &mut *hi, w);
        time(format!("simd_block_dif h={h}"), (4 * h) as f64, || {
            simd.vectorize(
                #[cfg_attr(not(debug_assertions), inline(always))]
                || {
                    for b in 0..4 {
                        simd_block_dif(
                            simd,
                            &mut l[b * N..b * N + h],
                            &mut r[b * N..b * N + h],
                            &ww[..h],
                            h,
                            field,
                            pv,
                        );
                    }
                    black_box((&l[..8], &r[..8]));
                },
            )
        });
    }
    for h in [8usize, 64] {
        let (l, r, ww) = (&mut *lo, &mut *hi, w);
        time(format!("simd_block_dit h={h}"), (4 * h) as f64, || {
            simd.vectorize(
                #[cfg_attr(not(debug_assertions), inline(always))]
                || {
                    for b in 0..4 {
                        simd_block_dit(
                            simd,
                            &mut l[b * N..b * N + h],
                            &mut r[b * N..b * N + h],
                            &ww[..h],
                            h,
                            field,
                        );
                    }
                    black_box((&l[..8], &r[..8]));
                },
            )
        });
    }
    // The scalar stages of a 64-point transform (m = 8, 4, 2), the
    // DIF ones over two operands as the sweep interleaves them.
    for (m, h) in [(8usize, 4usize), (4, 2), (2, 1)] {
        let (l, r, ww) = (&mut *lo, &mut *hi, w);
        time(format!("scalar_stage_dif m={m} (pair)"), 4.0 * 64.0, || {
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
        let (l, ww) = (&mut *lo, w);
        time(format!("scalar_stage_dit m={m}"), 2.0 * 64.0, || {
            for b in 0..4 {
                scalar_stage_dit(&mut l[b * N..b * N + N], N, m, h, field, &ww[..h]);
            }
            black_box(&l[..8]);
        });
    }
    // The fused small stages against the three scalar stages they
    // replace, on a real stage table.
    for h in [16usize, 64] {
        let (l, ww) = (&mut *lo, w);
        time(format!("tail_dif len={h} (vs scalar)"), 4.0 * 1.5 * h as f64, || {
            simd.vectorize(
                #[cfg_attr(not(debug_assertions), inline(always))]
                || {
                    for b in 0..4 {
                        tail_dif(simd, &mut l[b * N..b * N + h], h, &ww[..7], field);
                    }
                    black_box(&l[..8]);
                },
            )
        });
    }
    for h in [16usize, 64] {
        let (r, ww) = (&mut *hi, w);
        time(format!("tail_dit len={h} (vs scalar)"), 4.0 * 1.5 * h as f64, || {
            simd.vectorize(
                #[cfg_attr(not(debug_assertions), inline(always))]
                || {
                    for b in 0..4 {
                        tail_dit(simd, &mut r[b * N..b * N + h], h, &ww[..7], field);
                    }
                    black_box(&r[..8]);
                },
            )
        });
    }
}

/// Same-binary timing A/B of the folded radix-3 butterfly against the direct
/// textbook form over mixed lengths. The bit-exact folded-vs-direct check is
/// the active crate test `test_radix3_folded_matches_direct`. Run with:
///   cargo bench -p dashu-int --features tuning,fma-ntt --bench tuning -- radix3_butterfly_ab
fn radix3_butterfly_ab() {
    dispatch!(crate::mul::fma_ntt::level(), simd => radix3_butterfly_ab_at(simd));
}

/// The body of [`radix3_butterfly_ab`] at one SIMD level.
#[cfg_attr(not(debug_assertions), inline(always))]
fn radix3_butterfly_ab_at<S: Simd>(simd: S) {
    for field in [Field::P2, Field::P3] {
        for &len in &[1536usize, 49152] {
            let (_, s) = mixed_parts(len);
            let mut scratch = vec![0.0; table_scratch_len(len)];
            build_stage_table_impl(simd, &mut scratch, len, field, omega_of2(field), false);
            let frac = &scratch[..2 * s];
            let omega3 = frac[s + s / 2];
            let omega3sq = field.mulmod(omega3, omega3);
            let k = s.trailing_zeros();
            let omega3inv = if k % 2 == 0 { omega3sq } else { omega3 };
            let omega3inv2 = field.mulmod(omega3inv, omega3inv);

            let base: Vec<f64> = (0..len)
                .map(|i| {
                    ((i as u64 + 1)
                        .wrapping_mul(0x9E37_79B9_7F4A_7C15)
                        .wrapping_add(0x1234_5678_9abc_def1u64)
                        % field.modulus_u64()) as f64
                })
                .collect();

            // Interleaved timing, best of the rounds after warmup.
            let mut t_new = f64::MAX;
            let mut t_old = f64::MAX;
            for round in 0..9 {
                let mut wa = base.clone();
                let mut wb = base.clone();
                let t = Instant::now();
                r3_dif_stage(simd, &mut wa, s, field, omega3, frac);
                r3_dit_combine(simd, &mut wa, s, field, omega3inv, frac);
                let tn = t.elapsed().as_secs_f64() * 1e6;
                let t = Instant::now();
                r3_dif_stage_direct(simd, &mut wb, s, field, omega3, omega3sq, frac);
                r3_dit_combine_direct(simd, &mut wb, s, field, omega3inv, omega3inv2, frac);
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

pub(crate) fn run(name: &str) -> Result<(), String> {
    match name {
        "bench_stage_kernels" => bench_stage_kernels(),
        "radix3_butterfly_ab" => radix3_butterfly_ab(),
        _ => return Err(format!("{name} is unavailable on this target or feature set")),
    }
    Ok(())
}
