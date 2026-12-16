use super::*;

/// Micro-benchmarks of the eight-prime kernels on L2-resident inputs
/// (diagnostic): the direct CRT per coefficient and the lane pack per
/// digit, medians of `ROUNDS` (default 15) timed calls after a 0.7 s
/// warm-up. For `perf stat`: cycles and instructions per coefficient
/// tell memory stalls from arithmetic.
///
/// `RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release --features fma-ntt --lib mul::fma_ntt::tests::bench_kernels::bench_eight_prime_kernels -- --ignored --nocapture --exact`
#[test]
#[ignore]
fn bench_eight_prime_kernels() {
    use std::hint::black_box;
    use std::time::{Duration, Instant};

    let rounds: usize = std::env::var("ROUNDS")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(15);
    let mut state = 0x1234_5678_9abc_def0u64;
    let median = |times: &mut [u64]| {
        times.sort_unstable();
        times[rounds / 2] as f64 / 1e6
    };

    // Direct CRT: `t` coefficients, eight residue rows; the product
    // region's length in words decides whether its stores stream
    // through L3 (`prod_words`).
    for &(t, prod_words) in &[
        (1024usize, 3 * 1024 + 3),
        (16384, 3 * 16384 + 3),
        (24000, 72_000),
        (24000, 3 * 24000 + 3),
        (8000, 48_000),
        (16000, 96_000),
    ] {
        let residues: Vec<u64> = (0..8 * t).map(|_| lcg(&mut state)).collect();
        let mut prod = vec![0 as Word; prod_words];
        let mut times = Vec::new();
        let warm_until = Instant::now() + Duration::from_millis(700);
        while times.len() < rounds {
            let start = Instant::now();
            crt_write_back_8(black_box(&residues), t, black_box(&mut prod));
            let dt = start.elapsed().as_nanos() as u64;
            if Instant::now() >= warm_until {
                times.push(dt);
            }
        }
        let ms = median(&mut times);
        println!(
            "crt8 t={t} prod={prod_words}: {ms:.3} ms -> {:.2} ns per coefficient",
            ms * 1e6 / t as f64
        );
    }

    // Lane pack: whole 192-bit digits per operand, all eight primes.
    for &n in &[3072usize, 12288, 49152] {
        let src = random_words(n, &mut state);
        let mut out = vec![0f64; (n + 2) / 3 + 16];
        let mut times = Vec::new();
        let warm_until = Instant::now() + Duration::from_millis(700);
        while times.len() < rounds {
            let start = Instant::now();
            for field in FIELDS {
                pack192(black_box(&mut out), black_box(&src), field);
            }
            let dt = start.elapsed().as_nanos() as u64;
            if Instant::now() >= warm_until {
                times.push(dt);
            }
        }
        let ms = median(&mut times);
        let digits = 8 * ((n + 2) / 3);
        println!(
            "pack192 n={n}: {ms:.3} ms (8 primes) -> {:.3} ns per digit",
            ms * 1e6 / digits as f64
        );
    }
}

/// Micro-benchmark of the transform kernels on cache-resident lengths
/// (diagnostic): a forward pair and an inverse per round, medians of
/// `ROUNDS` (default 11) rounds after a 0.7 s warm-up, as nanoseconds
/// per point per prime. A depth-proportional kernel grows with the
/// length family's depth; a flat profile means the passes themselves
/// get cheaper as the length grows. For `perf stat` / IBS runs.
///
/// `RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release --features fma-ntt --lib mul::fma_ntt::tests::bench_kernels::bench_transform_kernels -- --ignored --nocapture --exact`
#[test]
#[ignore]
fn bench_transform_kernels() {
    use std::hint::black_box;
    use std::time::{Duration, Instant};

    let lens: Vec<usize> = std::env::var("SHAPES")
        .unwrap_or_else(|_| "1024,2048,3072,4096,8192,12288,16384,24576".into())
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    let rounds: usize = std::env::var("ROUNDS")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(11);
    let mut state = 0xfeed_face_1234_5678u64;
    let field = Field::P0;
    let (omega, omega_inv) = (OMEGA0 as f64, OMEGA_INV0 as f64);
    for &len in &lens {
        let p = field.modulus_u64();
        let mut a: Vec<f64> = (0..len).map(|_| (lcg(&mut state) % p) as f64).collect();
        let mut b: Vec<f64> = (0..len).map(|_| (lcg(&mut state) % p) as f64).collect();
        let mut w = vec![0f64; transform::table_scratch_len(len)];
        let mut pair = Vec::new();
        let mut inv = Vec::new();
        let warm_until = Instant::now() + Duration::from_millis(700);
        while pair.len() < rounds {
            let start = Instant::now();
            transform::forward_pair(
                black_box(&mut a),
                black_box(&mut b),
                len,
                field,
                omega,
                black_box(&mut w),
            );
            let dt = start.elapsed().as_nanos() as u64;
            let start2 = Instant::now();
            transform::inverse(black_box(&mut a), len, field, omega_inv, black_box(&mut w));
            let dt2 = start2.elapsed().as_nanos() as u64;
            if Instant::now() >= warm_until {
                pair.push(dt);
                inv.push(dt2);
            }
        }
        let med = |v: &mut Vec<u64>| {
            v.sort_unstable();
            v[rounds / 2] as f64 / 1e6
        };
        let (mp, mi) = (med(&mut pair), med(&mut inv));
        println!(
            "L={len} ({:.1} KiB/operand): forward pair {:.3} ms, inverse {:.3} ms -> {:.2} / {:.2} ns per point per prime",
            len * 8 / 1024,
            mp,
            mi,
            mp * 1e6 / (2 * len) as f64,
            mi * 1e6 / len as f64
        );
    }
}
