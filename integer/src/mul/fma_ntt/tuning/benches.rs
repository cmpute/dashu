use super::*;

/// Benchmark the forced FMA-NTT backend against the kernels it would
/// replace (Toom-4, the integer NTT) and against the default dispatch
/// (which has the backend disabled by default), for balanced shapes and
/// shapes just inside the 3:1 chunking boundary. The squaring table
/// lives in the `tuning_bench` entry `crossover_fma_ntt_sqr`.
///
/// Run on the target machine with native codegen:
/// ```sh
/// RUSTFLAGS="-C target-cpu=native" cargo bench -p dashu-int \
///   --features fma-ntt,tuning --bench tuning -- crossover_fma_ntt
/// ```
///
/// The output tables (best of 5 after 1 warmup, milliseconds per call)
/// decide the default thresholds: only ranges where the FMA-NTT column
/// beats the default-dispatch column end to end get written into
/// `THRESHOLD_FMA_NTT_MUL_DEFAULT`.
#[allow(clippy::let_underscore_must_use)]
pub(super) fn crossover_fma_ntt() {
    use crate::Sign::Positive;
    use std::time::Instant;

    // Geometric sweep (~sqrt(2) steps) with the dispatch-critical sizes
    // (1024/2800/4000 words) included, plus dense samples inside the
    // utilization windows the dispatch enables (near-full transforms
    // around every power-of-two coefficient boundary).
    let balanced: &[usize] = &[
        512, 724, 1024, 1340, 1370, 1400, 1448, 1500, 1700, 1800, 1900, 2000, 2048, 2500, 2600,
        2660, 2700, 2740, 2780, 2800, 2810, 2896, 4000, 5310, 5450, 5590, 5657, 8000, 10700, 11000,
        11250, 11314, 16000, 22627, 32000,
    ];
    // Across the 2.5:1 band edge and the 3:1 chunking boundary.
    let near_ratio: &[(usize, usize)] = &[
        (700, 2099),
        (850, 2549),
        (1000, 2999),
        (1200, 3599),
        (1400, 4197),
        (1600, 4799),
        (1750, 5249),
        (1800, 5399),
        (2000, 5997),
        (2200, 6599),
        (2400, 7199),
        (2500, 7499),
    ];

    fn best_time_ms(mut f: impl FnMut()) -> f64 {
        f(); // warmup
        let mut best = f64::MAX;
        for _ in 0..5 {
            let start = Instant::now();
            f();
            let ms = start.elapsed().as_secs_f64() * 1000.0;
            if ms < best {
                best = ms;
            }
        }
        best
    }

    // One scratch block covering every kernel measured at this shape
    // (allocation itself is not timed).
    fn combined_layout(la: usize, lb: usize) -> alloc::alloc::Layout {
        let smaller = la.min(lb);
        let candidates = [
            memory_requirement(la, lb, Op::Mul),
            Some(crate::mul::toom_4::memory_requirement_up_to(smaller)),
            Some(crate::mul::toom_3::memory_requirement_up_to(smaller)),
            Some(memory_requirement_envelope(la + lb)),
        ];
        candidates
            .into_iter()
            .flatten()
            .reduce(max_layout_of)
            .expect("non-empty")
    }

    fn max_layout_of(a: alloc::alloc::Layout, b: alloc::alloc::Layout) -> alloc::alloc::Layout {
        crate::memory::max_layout(a, b)
    }

    let mut state = 0xBEEF_CAFE_F00D_1234u64;
    let mut words = |n: usize, salt: u64| -> Vec<Word> {
        (0..n)
            .map(|i| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(salt);
                (state >> 11) ^ (i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
            })
            .collect()
    };

    println!("=== multiplication, balanced (n x n) ===");
    println!(
        "{:>7} {:>3} {:>7} {:>10} {:>10} {:>10}",
        "words", "b", "L", "toom4(ms)", "fma(ms)", "default(ms)"
    );
    println!("{}", "-".repeat(58));
    for &n in balanced {
        let a = words(n, 1);
        let b = words(n, 2);
        let layout = combined_layout(n, n);
        let plan = plan(n, n, Op::Mul).expect("feasible plan");

        let t_toom4 = best_time_ms(|| {
            let mut alloc = MemoryAllocation::new(layout);
            let mut mem = alloc.memory();
            let mut c = vec![0 as Word; 2 * n];
            let _ = crate::mul::toom_4::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
        });
        let t_fma = best_time_ms(|| {
            let mut alloc = MemoryAllocation::new(layout);
            let mut mem = alloc.memory();
            let mut c = vec![0 as Word; 2 * n];
            let _ = add_signed_product(&mut c, Positive, &a, &b, &plan, &mut mem);
        });
        let t_default = best_time_ms(|| {
            let mut alloc = MemoryAllocation::new(layout);
            let mut mem = alloc.memory();
            let mut c = vec![0 as Word; 2 * n];
            let _ = crate::mul::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
        });
        println!(
            "{:>7} {:>3} {:>7} {:>10.3} {:>10.3} {:>10.3}",
            n,
            plan.packing.bits(),
            plan.len,
            t_toom4,
            t_fma,
            t_default
        );
    }

    println!();
    println!("=== multiplication, chunked (short x long, ratio >= 3:1) ===");
    println!(
        "{:>10} {:>3} {:>7} {:>10} {:>10} {:>10}",
        "words", "b", "L", "toom4(ms)", "fma_ch(ms)", "default(ms)"
    );
    println!("{}", "-".repeat(62));
    // Across the chunking boundary and the asym dispatch window; the
    // direct fma_ch column runs the chunked pipeline against the same
    // operands.
    for &ratio in &[3usize, 4, 6, 10, 20] {
        for &s in &[1000usize, 2000, 4000, 8000] {
            let l = ratio * s;
            let a = words(l, 5 + ratio as u64);
            let b = words(s, 6 + ratio as u64);
            let layout = {
                let chunked = memory_requirement_chunked_envelope(s);
                let t4 = crate::mul::toom_4::memory_requirement_up_to(s);
                [chunked, t4]
                    .into_iter()
                    .reduce(crate::memory::max_layout)
                    .expect("non-empty")
            };
            let plan = plan_chunked(l, s).expect("chunked plan feasible");

            let t_toom4 = best_time_ms(|| {
                let mut alloc = MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; l + s];
                let _ = crate::mul::toom_4::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
            });
            let t_fma = best_time_ms(|| {
                let mut alloc = MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; l + s];
                let _ = add_signed_product_chunked(&mut c, Positive, &a, &b, &plan, &mut mem);
            });
            let t_default = best_time_ms(|| {
                let mut alloc = MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; l + s];
                let _ = crate::mul::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
            });
            println!(
                "{:>10} {:>3} {:>7} {:>10.3} {:>10.3} {:>10.3}",
                format!("{s}x{l}"),
                plan.packing.bits(),
                plan.len,
                t_toom4,
                t_fma,
                t_default
            );
        }
    }

    println!();
    println!("=== multiplication, ratio 2.99:1 (short x long) ===");
    println!(
        "{:>12} {:>3} {:>7} {:>10} {:>10} {:>10}",
        "words", "b", "L", "toom4(ms)", "fma(ms)", "default(ms)"
    );
    println!("{}", "-".repeat(63));
    for &(s, l) in near_ratio {
        let a = words(l, 3);
        let b = words(s, 4);
        let layout = combined_layout(l, s);
        let plan = plan(l, s, Op::Mul).expect("feasible plan");

        let t_toom4 = best_time_ms(|| {
            let mut alloc = MemoryAllocation::new(layout);
            let mut mem = alloc.memory();
            let mut c = vec![0 as Word; l + s];
            let _ = crate::mul::toom_4::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
        });
        let t_fma = best_time_ms(|| {
            let mut alloc = MemoryAllocation::new(layout);
            let mut mem = alloc.memory();
            let mut c = vec![0 as Word; l + s];
            let _ = add_signed_product(&mut c, Positive, &a, &b, &plan, &mut mem);
        });
        let t_default = best_time_ms(|| {
            let mut alloc = MemoryAllocation::new(layout);
            let mut mem = alloc.memory();
            let mut c = vec![0 as Word; l + s];
            let _ = crate::mul::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
        });
        println!(
            "{:>12} {:>3} {:>7} {:>10.3} {:>10.3} {:>10.3}",
            format!("{s}x{l}"),
            plan.packing.bits(),
            plan.len,
            t_toom4,
            t_fma,
            t_default
        );
    }
}

/// Calibration bench of the transform-tier cost model: forced
/// two-prime vs forced three-prime at the shapes where the two windows
/// co-admit (the model's flip candidates and its non-flip controls),
/// interleaved rounds in one binary. The `3p/2p` column must agree with
/// the sign of `pipeline_cost`'s decision: < 1 wherever the model
/// routes three-prime, > 1 wherever it keeps two-prime.
///
/// Run in release with native FMA enabled:
/// `RUSTFLAGS="-C target-cpu=native" cargo bench -p dashu-int --features tuning,fma-ntt --bench tuning -- crossover_fma_ntt`
#[allow(clippy::let_underscore_must_use)]
pub(super) fn crossover_fma_ntt_window() {
    use crate::memory::MemoryAllocation;
    use crate::Sign::Positive;
    use std::time::Instant;

    let mut state = 0xAB_CD_12_34u64;
    let mut words = |n: usize, salt: u64| -> Vec<Word> {
        (0..n)
            .map(|i| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(salt);
                (state >> 11) ^ (i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
            })
            .collect()
    };

    for &(na, nb) in &[
        (11_000usize, 11_000),
        (13_700, 13_700),
        (16_000, 16_000),
        (16_384, 16_384),
        (16_385, 16_385),
        (32_800, 32_800),
        (30_000, 30_000),
        (32_000, 32_000),
        (32_768, 32_768),
        (36_000, 36_000),
        (40_000, 40_000),
        (45_000, 45_000),
        (47_000, 47_000),
        (49_200, 49_200),
        (56_000, 56_000),
        (64_000, 64_000),
        (65_536, 65_536),
        (65_600, 65_600),
    ] {
        let (a, b) = (words(na, 11), words(nb, 17));
        let plan2 = plan(na, nb, Op::Mul).expect("2-prime plan");
        let plan3 = plan_three_prime(na, nb, Op::Mul).expect("3-prime plan");
        let plan4 = plan_four_prime(na, nb, Op::Mul).expect("4-prime plan");
        let layout = crate::memory::max_layout(
            crate::memory::max_layout(
                memory_requirement_plan(&plan2, na + nb),
                memory_requirement_plan(&plan3, na + nb),
            ),
            memory_requirement_plan(&plan4, na + nb),
        );
        let mut times = [f64::MAX; 3];
        for round in 0..6 {
            for (slot, p) in [&plan2, &plan3, &plan4].into_iter().enumerate() {
                let mut alloc = MemoryAllocation::new(layout);
                let mut memory = alloc.memory();
                let mut c = vec![0 as Word; na + nb];
                let t = Instant::now();
                let _ = add_signed_product(&mut c, Positive, &a, &b, p, &mut memory);
                if round >= 1 {
                    times[slot] = times[slot].min(t.elapsed().as_secs_f64() * 1e3);
                }
            }
        }
        println!(
            "{}x{}: 2p L={} {:.3} ms | 3p L={} {:.3} ms ({:.3}x) | 4p L={} {:.3} ms ({:.3}x)",
            na,
            nb,
            plan2.len,
            times[0],
            plan3.len,
            times[1],
            times[1] / times[0],
            plan4.len,
            times[2],
            times[2] / times[0]
        );
    }
}

/// Measurement of the three-prime whole-word-packing path against the
/// dispatch, at the shapes the window targets — short sides over the
/// two-prime limit of ~10.7K words, balanced and chunked. `default` is
/// what this target's tier runs for the shape through its windows; with
/// the three-prime window tuned off
/// (`DASHU_THRESHOLD_FMA_NTT_THREE_PRIME` at its maximum) that is the
/// two-prime engine where its window claims the shape and the Toom
/// ladder elsewhere.
///
/// Run on the target machine with native codegen:
/// ```sh
/// RUSTFLAGS="-C target-cpu=native" cargo bench -p dashu-int \
///   --features fma-ntt,tuning --bench tuning -- crossover_fma_ntt_three_prime
/// ```
///
/// # Verdict (AMD Ryzen 5 7535U, AVX2 with a fused multiply-add)
///
/// The default taken with the window tuned off:
///
/// | shape | three-prime | default | ratio |
/// |---|---:|---|---:|
/// | 11500² | 3.27 ms | 7.36 ms, ladder | 2.25x |
/// | 13000² | 3.33 ms | 8.43 ms, ladder | 2.53x |
/// | 22000² | 6.72 ms | 18.15 ms, ladder | 2.70x |
/// | 26000² | 6.82 ms | 21.88 ms, ladder | 3.21x |
/// | 49200² | 13.85 ms | 56.56 ms, ladder | 4.08x |
/// | 11000² | 3.27 ms | 2.41 ms, two-prime | 0.74x |
/// | 16384² | 3.44 ms | 4.68 ms, two-prime | 1.36x |
/// | 32800² | 13.51 ms | 9.48 ms, two-prime | 0.70x |
/// | 13000×52000 | 7.02 ms | 23.45 ms, chunked | 3.34x |
/// | 24576×73728 | 13.98 ms | 12.83 ms, chunked | 0.92x |
///
/// Where the two-prime window declines the shape the three-prime engine
/// is 2.2-4x faster than the ladder that runs otherwise: the window takes
/// every such product whose transform fills at least 5/8. Where the
/// two-prime window claims the shape the balance is the machine's — up to
/// 43% slower right after a length doubling, up to 27% faster at the
/// perfectly filled lengths — so the window does not override it. In the
/// chunked band the plain three-prime convolution loses 6-17% on seven of
/// nine shapes (two wins: 16384×49152 and the 4:1 hole 13000×52000).
#[allow(clippy::let_underscore_must_use)]
pub(super) fn crossover_fma_ntt_three_prime() {
    use crate::Sign::Positive;
    use std::time::Instant;

    fn best_time_ms(mut f: impl FnMut()) -> f64 {
        f(); // warmup
        let mut best = f64::MAX;
        for _ in 0..5 {
            let start = Instant::now();
            f();
            let ms = start.elapsed().as_secs_f64() * 1000.0;
            if ms < best {
                best = ms;
            }
        }
        best
    }

    let mut state = 0xBEEF_CAFE_F00D_1234u64;
    let mut words = |n: usize, salt: u64| -> Vec<Word> {
        (0..n)
            .map(|i| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(salt);
                (state >> 11) ^ (i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
            })
            .collect()
    };

    // Balanced: from the 2-prime limit (~10.7K) through several length
    // doublings; dense samples at the pure-length boundaries (t = 2n-1
    // crossing 2^j), where the missing radix-3 lengths cost utilization.
    let balanced: &[usize] = &[
        10_700, 11_000, 11_500, 12_000, 12_288, 12_300, 13_000, 13_700, 14_000, 15_000, 16_000,
        16_384, 16_400, 17_500, 20_000, 22_000, 24_576, 24_600, 26_000, 30_000, 32_000, 32_768,
        32_800, 36_000, 40_000, 45_000, 49_152, 49_200, 56_000, 64_000, 65_536, 65_600,
    ];
    // What the tier runs for the shape through its windows.
    let route = |a: usize, b: usize| {
        use crate::mul::transform::TransformPlan;
        match crate::mul::transform::candidate(a, b, crate::mul::transform::Op::Mul) {
            Some(TransformPlan::Fma(FmaPlan::Balanced(plan))) => {
                if plan.packing.primes() == 3 {
                    "fma3"
                } else {
                    "fma2"
                }
            }
            Some(TransformPlan::Fma(FmaPlan::Chunked(_))) => "chunk",
            _ => "ladder",
        }
    };

    println!("=== three-prime, balanced (n x n) ===");
    println!(
        "{:>7} {:>3} {:>7} {:>7} {:>10} {:>10} {:>7}",
        "words", "b", "L", "default", "fma3(ms)", "default(ms)", "ratio"
    );
    println!("{}", "-".repeat(60));
    for &n in balanced {
        let a = words(n, 1);
        let b = words(n, 2);
        let plan = plan_three_prime(n, n, Op::Mul).expect("feasible");
        // One scratch block covering both pipelines at this shape.
        let layout = crate::memory::max_layout(
            crate::mul::memory_chain_budget(n, n),
            memory_requirement_plan(&plan, 2 * n),
        );

        let t_fma3 = best_time_ms(|| {
            let mut alloc = MemoryAllocation::new(layout);
            let mut mem = alloc.memory();
            let mut c = vec![0 as Word; 2 * n];
            let _ = add_signed_product(&mut c, Positive, &a, &b, &plan, &mut mem);
        });
        let t_default = best_time_ms(|| {
            let mut alloc = MemoryAllocation::new(layout);
            let mut mem = alloc.memory();
            let mut c = vec![0 as Word; 2 * n];
            let _ = crate::mul::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
        });
        println!(
            "{:>7} {:>3} {:>7} {:>7} {:>10.3} {:>10.3} {:>6.2}x",
            n,
            plan.packing.bits(),
            plan.len,
            route(n, n),
            t_fma3,
            t_default,
            t_default / t_fma3
        );
    }

    // Chunked band: the default dispatch runs its chunked pipeline there
    // (the two-prime engine's, or chunked Toom-4); the plain three-prime
    // path runs the full convolution (its chunked variant would only
    // improve utilization).
    println!();
    println!("=== three-prime, chunked band (short x long) ===");
    println!(
        "{:>12} {:>3} {:>7} {:>7} {:>10} {:>10} {:>7}",
        "words", "b", "L", "default", "fma3(ms)", "default(ms)", "ratio"
    );
    println!("{}", "-".repeat(66));
    for &(s, l) in &[
        (11_000usize, 33_000usize),
        (11_000, 110_000),
        (12_500, 37_500),
        (13_000, 52_000),
        (16_384, 49_152),
        (16_384, 163_840),
        (20_000, 60_000),
        (24_576, 73_728),
        (32_768, 327_680),
    ] {
        let a = words(l, 7);
        let b = words(s, 8);
        let plan = plan_three_prime(l, s, Op::Mul).expect("feasible");
        let layout = crate::memory::max_layout(
            crate::mul::memory_chain_budget(l, s),
            memory_requirement_plan(&plan, l + s),
        );

        let t_fma3 = best_time_ms(|| {
            let mut alloc = MemoryAllocation::new(layout);
            let mut mem = alloc.memory();
            let mut c = vec![0 as Word; l + s];
            let _ = add_signed_product(&mut c, Positive, &a, &b, &plan, &mut mem);
        });
        let t_default = best_time_ms(|| {
            let mut alloc = MemoryAllocation::new(layout);
            let mut mem = alloc.memory();
            let mut c = vec![0 as Word; l + s];
            let _ = crate::mul::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
        });
        println!(
            "{:>12} {:>3} {:>7} {:>7} {:>10.3} {:>10.3} {:>6.2}x",
            format!("{s}x{l}"),
            plan.packing.bits(),
            plan.len,
            route(l, s),
            t_fma3,
            t_default,
            t_default / t_fma3
        );
    }
}

/// Time the square of an n-word operand through every pipeline the
/// backend's planners can describe, next to the dispatch's current route
/// and the cost model's pick — the calibration tool for the squaring
/// windows of the three-, four- and eight-prime pipelines (issue #199):
/// the two-prime squaring window (7/10 floor, `THRESHOLD_FMA_NTT_SQR`)
/// declines stretches of every transform-length doubling, and the multi-
/// prime windows can take the declined shapes where the ladder ran
/// before. The pack/export/reconstruction constants of [`pipeline_time`]
/// are calibrated on products; for squares the model's eight-prime
/// margin decision therefore errs conservative (the square packs one
/// operand, the model prices two).
///
/// # Verdict (AMD Ryzen 5 7535U, AVX2, native codegen)
///
/// The two-prime squaring window's declined shapes (the issue-#199
/// bands) run through the eight-prime square pipeline 20-25% faster
/// than the ladder; the shapes the window admits re-rank onto a
/// multi-prime pipeline wherever that wins (1536^2: 8-prime -35%
/// against the admitted two-prime square; 11300-16400^2: -28-38%). The
/// model's pick matched the measured fastest pipeline at every
/// calibrated size, within the 5% margin at the near-ties (1900-8000
/// and 12300-16384, where the three-prime and eight-prime columns sit
/// within 5% of each other). The calibrated floors: the three-prime and
/// eight-prime square windows take shapes from 500 words up (the
/// three-prime square -23-25% and the eight-prime -13-17% against the
/// Toom-3 ladder there; below 400 the win thins under 11% and the
/// ladder keeps the shape; the 600-1000-word stretch measures level).
///
/// Run on the target machine with native codegen:
/// ```sh
/// RUSTFLAGS="-C target-cpu=native" cargo bench -p dashu-int \
///   --features fma-ntt,tuning --bench tuning -- crossover_fma_ntt_sqr_pipelines
/// ```
#[allow(clippy::let_underscore_must_use)]
pub(super) fn crossover_fma_ntt_sqr_pipelines() {
    use std::time::Instant;

    fn best_time_ms(mut f: impl FnMut()) -> f64 {
        f(); // warmup
        let mut best = f64::MAX;
        for _ in 0..5 {
            let start = Instant::now();
            f();
            let ms = start.elapsed().as_secs_f64() * 1000.0;
            if ms < best {
                best = ms;
            }
        }
        best
    }

    let mut state = 0x5EED_F00D_D00D_5678u64;
    let mut words = |n: usize| -> Vec<Word> {
        (0..n)
            .map(|i| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(42);
                (state >> 11) ^ (i as u64).wrapping_mul(0xC6A4_A793_5BD1_E995)
            })
            .collect()
    };

    // The bands of issue #199 (1024, 2827, 5590, 11_100), the window
    // boundaries around them, the small sizes that calibrated the square
    // floors (600), and the larger sizes whose per-pipeline ranking the
    // verdict cites (1536, 1900-8000, 11314-16384, 22627).
    let sizes: &[usize] = &[
        300, 400, 500, 600, 640, 700, 768, 850, 908, 1000, 1024, 1400, 1536, 1900, 2827, 5590,
        6000, 8000, 11_100, 11_250, 11_314, 12_300, 16_000, 16_384, 22_627,
    ];

    println!("=== squaring pipelines, balanced (n x n) ===");
    println!(
        "{:>7} {:>9} {:>9} {:>9} {:>9} {:>9} {:>9}  {:>8} {:>6}",
        "words", "default", "2-prime", "3-prime", "4-prime", "8-prime", "best", "model", "agree"
    );
    println!("{}", "-".repeat(88));
    for &n in sizes {
        let a = words(n);
        let plans = [
            ("2", plan(n, n, Op::Sqr)),
            ("3", plan_three_prime(n, n, Op::Sqr)),
            ("4", plan_four_prime(n, n, Op::Sqr)),
            ("8", plan_eight_prime(n, n, Op::Sqr)),
        ];
        // One scratch block covering the default dispatch and every pipeline.
        let layout =
            plans
                .iter()
                .fold(crate::sqr::memory_requirement_envelope(n), |acc, (_, plan)| {
                    plan.map_or(acc, |p| {
                        crate::memory::max_layout(acc, memory_requirement_plan(&p, 2 * n))
                    })
                });

        let t_default = best_time_ms(|| {
            let mut alloc = MemoryAllocation::new(layout);
            let mut mem = alloc.memory();
            let mut b = vec![0 as Word; 2 * n];
            crate::sqr::sqr(&mut b, &a, &mut mem);
        });
        let mut times = [f64::MAX; 4];
        for (i, (_, plan)) in plans.iter().enumerate() {
            if let Some(plan) = plan {
                times[i] = best_time_ms(|| {
                    let mut alloc = MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    let mut b = vec![0 as Word; 2 * n];
                    let _ = square_into_zeroed(&mut b, &a, plan, &mut mem);
                });
            }
        }
        // The dispatcher's pick: `candidate` applies the same admission windows
        // (thresholds, utilization and fill floors) as the runtime dispatch.
        let model = crate::mul::fma_ntt::candidate(n, n, Op::Sqr);
        let (fastest, t_best) = (0..4)
            .filter(|&i| times[i].is_finite())
            .map(|i| (i, times[i]))
            .min_by(|(_, x), (_, y)| x.total_cmp(y))
            .map(|(i, t)| (plans[i].0, t))
            .unwrap_or(("none", f64::MAX));
        let model_k = model
            .as_ref()
            .map_or("ladder".to_string(), |plan| match plan {
                FmaPlan::Balanced(plan) => format!("{}p", plan.packing.primes()),
                FmaPlan::Chunked(_) => {
                    unreachable!("squares are never routed to the chunked pipeline")
                }
            });
        println!(
            "{:>7} {:>9.3} {:>9.3} {:>9.3} {:>9.3} {:>9.3} {:>6} {:>4.3} {:>8} {:>6}",
            n,
            t_default,
            times[0],
            times[1],
            times[2],
            times[3],
            format!("{fastest}p"),
            t_best / t_default,
            model_k,
            if model_k == format!("{fastest}p") {
                "y"
            } else {
                "n"
            },
        );
    }
}
