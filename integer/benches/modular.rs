//! Benchmarks comparing the two modular-arithmetic backends:
//! Barrett reduction (`ConstDivisor` / `Reduced`) vs Montgomery reduction
//! (`MontgomeryRepr` / `Montgomery`).
//!
//! Run (full):  `cargo bench -p dashu-int --bench modular --features rand`
//! Run (quick): `cargo bench -p dashu-int --bench modular --features rand -- --sample-size 10 --warm-up-time 1 --measurement-time 1`

use criterion::{
    criterion_group, criterion_main, AxisScale, BenchmarkId, Criterion, PlotConfiguration,
};
use dashu_base::Gcd;
use dashu_int::{fast_div::ConstDivisor, monty::MontgomeryRepr, UBig};
use rand_v010::prelude::*;

const SEED: u64 = 1;

/// Bit sizes of the moduli benchmarked. On a 64-bit target these span 4, 8, 16, 32, 64,
/// 128 and 256 words — covering the schoolbook, Karatsuba, Toom-3 and NTT regimes.
const BITS: &[usize] = &[256, 512, 1024, 2048, 4096, 8192, 16384];
/// A shorter list for the (expensive) pow benchmark.
const POW_BITS: &[usize] = &[256, 1024, 4096];
/// The sizes of the prime moduli in the square-root benchmark.
const SQRT_BITS: &[usize] = &[1024, 4096];

fn random_ubig<R: Rng + ?Sized>(bits: usize, rng: &mut R) -> UBig {
    rng.random_range(UBig::ONE << (bits - 1)..UBig::ONE << bits)
}

/// An odd modulus in the given bit range (Montgomery requires an odd modulus).
fn random_odd_ubig<R: Rng + ?Sized>(bits: usize, rng: &mut R) -> UBig {
    random_ubig(bits, rng) | UBig::ONE
}

/// Benchmark a binary modular operation (`*`, `+`, `-`) for both backends.
macro_rules! binop_bench {
    ($group:ident, $op:tt) => {
        fn $group(c: &mut Criterion) {
            let mut rng = StdRng::seed_from_u64(SEED);
            let mut group = c.benchmark_group(stringify!($group));
            group.plot_config(
                PlotConfiguration::default().summary_scale(AxisScale::Logarithmic),
            );

            for &bits in BITS {
                let m = random_odd_ubig(bits, &mut rng);
                let barrett = ConstDivisor::new(m.clone());
                let monty = MontgomeryRepr::new_with_spectra(m.clone());
                let a = random_ubig(bits, &mut rng);
                let b = random_ubig(bits, &mut rng);
                let (ba, bb) = (barrett.reduce(a.clone()), barrett.reduce(b.clone()));
                let (ma, mb) = (monty.reduce(a.clone()), monty.reduce(b.clone()));

                group.bench_with_input(
                    BenchmarkId::new("barrett", bits),
                    &(ba, bb),
                    |bencher, (a, b)| bencher.iter(|| a $op b),
                );
                group.bench_with_input(
                    BenchmarkId::new("monty", bits),
                    &(ma, mb),
                    |bencher, (a, b)| bencher.iter(|| a $op b),
                );
            }

            group.finish();
        }
    };
}

binop_bench!(modular_mul, *);
binop_bench!(modular_add, +);
binop_bench!(modular_sub, -);

fn modular_sqr(c: &mut Criterion) {
    let mut rng = StdRng::seed_from_u64(SEED);
    let mut group = c.benchmark_group("modular_sqr");
    group.plot_config(PlotConfiguration::default().summary_scale(AxisScale::Logarithmic));

    for &bits in BITS {
        let m = random_odd_ubig(bits, &mut rng);
        let barrett = ConstDivisor::new(m.clone());
        let monty = MontgomeryRepr::new_with_spectra(m.clone());
        let a = random_ubig(bits, &mut rng);
        let ba = barrett.reduce(a.clone());
        let ma = monty.reduce(a.clone());

        group.bench_with_input(BenchmarkId::new("barrett", bits), &ba, |b, a| b.iter(|| a.sqr()));
        group.bench_with_input(BenchmarkId::new("monty", bits), &ma, |b, a| b.iter(|| a.sqr()));
    }

    group.finish();
}

fn modular_pow(c: &mut Criterion) {
    let mut rng = StdRng::seed_from_u64(SEED);
    let mut group = c.benchmark_group("modular_pow");
    group.plot_config(PlotConfiguration::default().summary_scale(AxisScale::Logarithmic));

    for &bits in POW_BITS {
        if bits >= 4096 {
            group.sample_size(10);
        }
        let m = random_odd_ubig(bits, &mut rng);
        let barrett = ConstDivisor::new(m.clone());
        let monty = MontgomeryRepr::new_with_spectra(m.clone());
        let a = random_ubig(bits, &mut rng);
        let e = random_ubig(bits, &mut rng);
        let ba = barrett.reduce(a.clone());
        let ma = monty.reduce(a.clone());

        group.bench_with_input(BenchmarkId::new("barrett", bits), &(ba, &e), |b, (a, e)| {
            b.iter(|| a.pow(e))
        });
        group.bench_with_input(BenchmarkId::new("monty", bits), &(ma, &e), |b, (a, e)| {
            b.iter(|| a.pow(e))
        });
    }

    group.finish();
}

fn modular_inv(c: &mut Criterion) {
    let mut rng = StdRng::seed_from_u64(SEED);
    let mut group = c.benchmark_group("modular_inv");
    group.plot_config(PlotConfiguration::default().summary_scale(AxisScale::Logarithmic));

    for &bits in BITS {
        let m = random_odd_ubig(bits, &mut rng);
        let barrett = ConstDivisor::new(m.clone());
        let monty = MontgomeryRepr::new_with_spectra(m.clone());
        // A random unit: the Lehmer guesses on a small element such as 2 finish
        // immediately, which understates the cost of a typical inverse.
        let a = loop {
            let a = random_ubig(bits, &mut rng) % &m;
            if (&a).gcd(&m).is_one() {
                break a;
            }
        };
        let ba = barrett.reduce(a.clone());
        let ma = monty.reduce(a);

        group.bench_with_input(BenchmarkId::new("barrett", bits), &ba, |b, a| {
            b.iter(|| a.clone().inv().unwrap())
        });
        group.bench_with_input(BenchmarkId::new("monty", bits), &ma, |b, a| {
            b.iter(|| a.clone().inv().unwrap())
        });
    }

    group.finish();
}

/// Bit sizes and batch sizes of the batch-inversion benchmark.
const BATCH_BITS: &[usize] = &[128, 1024, 4096];
const BATCH_K: &[usize] = &[2, 8, 32, 256];

fn modular_invert_batch(c: &mut Criterion) {
    let mut rng = StdRng::seed_from_u64(SEED);
    let mut group = c.benchmark_group("modular_invert_batch");
    group.plot_config(PlotConfiguration::default().summary_scale(AxisScale::Logarithmic));

    for &bits in BATCH_BITS {
        let m = random_odd_ubig(bits, &mut rng);
        let barrett = ConstDivisor::new(m.clone());
        let monty = MontgomeryRepr::new_with_spectra(m.clone());
        // 256 random units for the largest batch; a random element of an odd modulus can
        // share an odd factor with it, so reject until coprime.
        let mut units = Vec::with_capacity(256);
        while units.len() < 256 {
            let a = random_ubig(bits, &mut rng) % &m;
            if (&a).gcd(&m).is_one() {
                units.push(a);
            }
        }

        for &k in BATCH_K {
            let bxs: Vec<_> = units[..k]
                .iter()
                .map(|x| barrett.reduce(x.clone()))
                .collect();
            let mxs: Vec<_> = units[..k].iter().map(|x| monty.reduce(x.clone())).collect();
            group.sample_size(if bits >= 4096 && k >= 32 { 10 } else { 100 });
            group.bench_with_input(
                BenchmarkId::new("barrett/each", format!("{bits}/{k}")),
                &bxs,
                |b, xs| {
                    b.iter(|| {
                        for x in xs {
                            std::hint::black_box(x.clone().inv().unwrap());
                        }
                    })
                },
            );
            group.bench_with_input(
                BenchmarkId::new("barrett/batch", format!("{bits}/{k}")),
                &(&barrett, &bxs),
                |b, (ring, xs)| b.iter(|| std::hint::black_box(ring.invert_batch(xs))),
            );
            group.bench_with_input(
                BenchmarkId::new("monty/each", format!("{bits}/{k}")),
                &mxs,
                |b, xs| {
                    b.iter(|| {
                        for x in xs {
                            std::hint::black_box(x.clone().inv().unwrap());
                        }
                    })
                },
            );
            group.bench_with_input(
                BenchmarkId::new("monty/batch", format!("{bits}/{k}")),
                &(&monty, &mxs),
                |b, (ring, xs)| b.iter(|| std::hint::black_box(ring.invert_batch(xs))),
            );
        }
    }

    group.finish();
}

/// A prime of `bits` bits with `p ≡ class (mod 8)`, found by a deterministic search: the
/// candidates are sieved by the primes below 100 and tested with Fermat's little theorem on
/// the bases below 40.
///
/// The class decides how a square root is taken: `p ≡ 1 (mod 8)` runs Tonelli–Shanks, and
/// `p ≡ 5 (mod 8)` tries two candidates.
fn prime_mod_8(bits: usize, class: u64) -> UBig {
    const SMALL_PRIMES: [u64; 24] = [
        3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
    ];
    const BASES: [u8; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];

    let mut candidate = (UBig::ONE << (bits - 1)) + class;
    loop {
        if SMALL_PRIMES
            .iter()
            .all(|&p| !candidate.is_multiple_of(&UBig::from(p)))
        {
            let ring = MontgomeryRepr::new(candidate.clone());
            let one = ring.reduce(1u8);
            let n_minus_one = &candidate - UBig::ONE;
            if BASES
                .iter()
                .all(|&a| ring.reduce(a).pow(&n_minus_one) == one)
            {
                return candidate;
            }
        }
        candidate += 8u8;
    }
}

/// `sqrt` on each element against `sqrt` through a plan built once per modulus, on a prime
/// modulus. For `p ≡ 1 (mod 8)` the element's `sqrt` takes three powers and the plan one. For
/// `p ≡ 5 (mod 8)` the element is the square of a quadratic non-residue, so `sqrt` needs its
/// second candidate (two powers) and the plan one power and a multiplication.
fn modular_sqrt(c: &mut Criterion) {
    let mut group = c.benchmark_group("modular_sqrt");

    for &bits in SQRT_BITS {
        if bits >= 4096 {
            group.sample_size(10);
        }
        for class in [1u64, 5] {
            let p = prime_mod_8(bits, class);
            let barrett = ConstDivisor::new(p.clone());
            let monty = MontgomeryRepr::new_with_spectra(p.clone());
            // a quadratic residue: the square of a fixed root
            let mut root = (UBig::ONE << (bits / 2)) + UBig::from(12345u32);
            if class == 5 {
                // Make the root a quadratic non-residue, so that its square is no fourth power
                // and the first candidate fails.
                let exp = &(&p - UBig::ONE) >> 1;
                while barrett.reduce(root.clone()).pow(&exp) == barrett.reduce(UBig::ONE) {
                    root += 1u8;
                }
            }
            let (ba, ma) = (barrett.reduce(root.clone()).sqr(), monty.reduce(root).sqr());
            let (barrett_plan, monty_plan) = (barrett.sqrt_plan(), monty.sqrt_plan());
            let class = format!("{bits} bits, p = {class} (mod 8)");

            group.bench_with_input(BenchmarkId::new("barrett/sqrt", &class), &ba, |b, a| {
                b.iter(|| a.sqrt())
            });
            group.bench_with_input(BenchmarkId::new("barrett/sqrt_plan", &class), &ba, |b, a| {
                b.iter(|| barrett_plan.sqrt(a.clone()))
            });
            group.bench_with_input(
                BenchmarkId::new("barrett/plan setup", &class),
                &barrett,
                |b, ring| b.iter(|| ring.sqrt_plan()),
            );
            group.bench_with_input(BenchmarkId::new("monty/sqrt", &class), &ma, |b, a| {
                b.iter(|| a.sqrt())
            });
            group.bench_with_input(BenchmarkId::new("monty/sqrt_plan", &class), &ma, |b, a| {
                b.iter(|| monty_plan.sqrt(a.clone()))
            });
            group.bench_with_input(
                BenchmarkId::new("monty/plan setup", &class),
                &monty,
                |b, ring| b.iter(|| ring.sqrt_plan()),
            );
        }
    }

    group.finish();
}

/// Larger moduli for the Montgomery reduction: on a 64-bit target these run the fused
/// per-limb REDC loop (up to ~512 words), the mul_low-based reduction above it, and the
/// transform band of the products from 4096 words. To compare the two reduction paths,
/// run with `--features tuning` and set `DASHU_THRESHOLD_REDC_MUL_LOW` to `0` (mul_low
/// everywhere) or `18446744073709551615` (fused everywhere).
const MUL_LOW_BITS: &[usize] = &[16384, 32768, 65536, 131072, 262144, 1048576, 4194304];

fn monty_large_mul(c: &mut Criterion) {
    let mut rng = StdRng::seed_from_u64(SEED);
    let mut group = c.benchmark_group("monty_large_mul");
    group.plot_config(PlotConfiguration::default().summary_scale(AxisScale::Logarithmic));

    for &bits in MUL_LOW_BITS {
        if bits >= 1048576 {
            group.sample_size(10);
        }
        let m = random_odd_ubig(bits, &mut rng);
        let monty = MontgomeryRepr::new_with_spectra(m.clone());
        let a = random_ubig(bits, &mut rng);
        let b = random_ubig(bits, &mut rng);
        let (ma, mb) = (monty.reduce(a.clone()), monty.reduce(b.clone()));

        group.bench_with_input(BenchmarkId::new("monty", bits), &(ma, mb), |bencher, (a, b)| {
            bencher.iter(|| a * b);
        });
    }

    group.finish();
}

fn monty_large_sqr(c: &mut Criterion) {
    let mut rng = StdRng::seed_from_u64(SEED);
    let mut group = c.benchmark_group("monty_large_sqr");
    group.plot_config(PlotConfiguration::default().summary_scale(AxisScale::Logarithmic));

    for &bits in MUL_LOW_BITS {
        if bits >= 1048576 {
            group.sample_size(10);
        }
        let m = random_odd_ubig(bits, &mut rng);
        let monty = MontgomeryRepr::new_with_spectra(m.clone());
        let a = random_ubig(bits, &mut rng);
        let ma = monty.reduce(a.clone());

        group.bench_with_input(BenchmarkId::new("monty", bits), &ma, |bencher, a| {
            bencher.iter(|| a.sqr());
        });
    }

    group.finish();
}

criterion_group!(
    benches,
    modular_mul,
    modular_sqr,
    modular_add,
    modular_sub,
    modular_pow,
    modular_inv,
    modular_invert_batch,
    modular_sqrt,
    monty_large_mul,
    monty_large_sqr,
);
criterion_main!(benches);
