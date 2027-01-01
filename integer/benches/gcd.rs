//! Benchmarks for the integer GCD family: `gcd`, `extended_gcd`, and the
//! bound-stopping `partial_euclid`.
//!
//! Three operand shapes are covered at every size:
//! * `random`: two independent random operands of the same bit length
//! * `fib`: a consecutive Fibonacci pair, the worst case of the Euclidean
//!   algorithm (every quotient is 1, the slowest possible descent)
//! * `unbalanced`: the smaller operand has half the bit length
//!
//! `partial_euclid` is benchmarked with a half-size bound and in the
//! Cornacchia shape, where the bound sits at the square root of twice the
//! larger operand (the remainder pair Cornacchia's method inspects).
//!
//! Above the recursion threshold of the half reduction the Lehmer rounds of the
//! drivers give way to the recursive kernel; for random operands the crossover
//! with the Lehmer rounds sits around 128k bits (below it the Lehmer rounds are
//! ahead by up to 20%; at 256k bits the kernel is 1.3 to 1.5 times faster, and
//! at one million bits 2 to 3 times), so the sizes run up to 256k bits.
//!
//! Run (full):  `cargo bench -p dashu-int --bench gcd --features rand`
//! Run (quick): `cargo bench -p dashu-int --bench gcd --features rand -- --quick`

use criterion::{
    criterion_group, criterion_main, AxisScale, BenchmarkId, Criterion, PlotConfiguration,
};
use dashu_base::{ExtendedGcd, Gcd, PartialEuclid, SquareRoot};
use dashu_int::UBig;
use rand_v010::prelude::*;

const SEED: u64 = 1;

/// Bit lengths of the larger operand. On a 64-bit target they span 4 to 4096
/// words, from the Lehmer base case to the crossover with the recursion and
/// beyond.
const BITS: &[usize] = &[
    256, 512, 1024, 2048, 4096, 8192, 16384, 32768, 65536, 131072, 262144,
];

/// The operand shapes benchmarked for `gcd`.
const GCD_SHAPES: &[&str] = &["random", "fib", "unbalanced"];
/// The operand shapes benchmarked for `extended_gcd` and the half-size bound.
const PAIR_SHAPES: &[&str] = &["random", "fib"];

fn random_ubig<R: Rng + ?Sized>(bits: usize, rng: &mut R) -> UBig {
    rng.random_range(UBig::ONE << (bits - 1)..UBig::ONE << bits)
}

/// The consecutive Fibonacci pair `(F(n+1), F(n))` by fast doubling.
fn fib_pair(n: usize) -> (UBig, UBig) {
    let (mut fa, mut fb) = (UBig::ZERO, UBig::ONE); // F(0), F(1)
    for bit in (0..usize::BITS - n.leading_zeros()).rev() {
        // (F(2k), F(2k+1)) = (F(k)*(2*F(k+1) - F(k)), F(k)^2 + F(k+1)^2)
        let t = &fb * 2u8 - &fa;
        let c = &fa * &t;
        let d = fa.sqr() + fb.sqr();
        if (n >> bit) & 1 == 0 {
            fa = c;
            fb = d;
        } else {
            fa = d.clone();
            fb = c + d;
        }
    }
    (fb, fa)
}

/// A pair `a > b` of the requested shape with `a` spanning about `bits` bits.
fn operands<R: Rng + ?Sized>(shape: &str, bits: usize, rng: &mut R) -> (UBig, UBig) {
    match shape {
        // F(n) has n * log2(phi) ~ 0.6942 * n bits
        "fib" => fib_pair(bits * 6942 / 10_000),
        "unbalanced" => (random_ubig(bits, rng), random_ubig(bits / 2, rng)),
        _ => {
            let (a, b) = (random_ubig(bits, rng), random_ubig(bits, rng));
            if a > b {
                (a, b)
            } else {
                (b, a)
            }
        }
    }
}

fn gcd_bench(c: &mut Criterion) {
    let mut rng = StdRng::seed_from_u64(SEED);
    let mut group = c.benchmark_group("ubig_gcd");
    group.plot_config(PlotConfiguration::default().summary_scale(AxisScale::Logarithmic));

    for shape in GCD_SHAPES {
        for &bits in BITS {
            let (a, b) = operands(shape, bits, &mut rng);
            group.bench_with_input(BenchmarkId::new(*shape, bits), &(a, b), |bencher, (a, b)| {
                bencher.iter(|| a.gcd(b))
            });
        }
    }

    group.finish();
}

fn gcd_ext_bench(c: &mut Criterion) {
    let mut rng = StdRng::seed_from_u64(SEED);
    let mut group = c.benchmark_group("ubig_gcd_ext");
    group.plot_config(PlotConfiguration::default().summary_scale(AxisScale::Logarithmic));

    for shape in PAIR_SHAPES {
        for &bits in BITS {
            let (a, b) = operands(shape, bits, &mut rng);
            group.bench_with_input(BenchmarkId::new(*shape, bits), &(a, b), |bencher, (a, b)| {
                bencher.iter(|| a.gcd_ext(b))
            });
        }
    }

    group.finish();
}

fn partial_euclid_bench(c: &mut Criterion) {
    let mut rng = StdRng::seed_from_u64(SEED);
    let mut group = c.benchmark_group("ubig_partial_euclid");
    group.plot_config(PlotConfiguration::default().summary_scale(AxisScale::Logarithmic));

    // the bound sits at half the size of the larger operand, so the walk
    // stops after reducing the operands to a half
    for shape in PAIR_SHAPES {
        for &bits in BITS {
            let (a, b) = operands(shape, bits, &mut rng);
            let bound = &a >> (bits / 2);
            group.bench_with_input(
                BenchmarkId::new(*shape, bits),
                &(a, b, bound),
                |bencher, (a, b, bound)| bencher.iter(|| a.partial_euclid(b, bound)),
            );
        }
    }
    group.finish();
}

/// Cornacchia's method reduces `(m, r)` with the bound `sqrt(m)`; here the
/// larger operand plays the role of `2m`, so the bound is `sqrt(2 * a)`.
fn partial_euclid_cornacchia_bench(c: &mut Criterion) {
    let mut rng = StdRng::seed_from_u64(SEED);
    let mut group = c.benchmark_group("ubig_partial_euclid_cornacchia");
    group.plot_config(PlotConfiguration::default().summary_scale(AxisScale::Logarithmic));

    for &bits in BITS {
        let a = random_ubig(bits, &mut rng);
        let b = random_ubig(bits, &mut rng) % &a;
        let bound = (&a * 2u8).sqrt();
        group.bench_with_input(
            BenchmarkId::from_parameter(bits),
            &(a, b, bound),
            |bencher, (a, b, bound)| bencher.iter(|| a.partial_euclid(b, bound)),
        );
    }
    group.finish();
}

criterion_group!(
    benches,
    gcd_bench,
    gcd_ext_bench,
    partial_euclid_bench,
    partial_euclid_cornacchia_bench
);
criterion_main!(benches);
