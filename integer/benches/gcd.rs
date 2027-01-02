//! Benchmarks for the integer GCD family: `gcd`, `extended_gcd`, and the
//! bound-stopping `partial_euclid`.
//!
//! Three operand shapes are covered at every size:
//! * `random`: two independent random operands of the same bit length
//! * `fib`: a consecutive Fibonacci pair, the worst case of the Euclidean
//!   algorithm (every quotient is 1, the slowest possible descent)
//! * `unbalanced`: the smaller operand has half the bit length
//!
//! `partial_euclid` is benchmarked in the Cornacchia shape, where the bound
//! sits at the square root of twice the larger operand (the remainder pair
//! Cornacchia's method inspects).
//!
//! The drivers give way to the recursive half reduction at 8,192 words
//! (512k bits on a 64-bit target). On a Zen 3 core the recursion already runs
//! 1.2 to 1.5 times faster than the Lehmer rounds at 256k bits, but on an
//! Apple Silicon machine it still lost there, so the entry sits one doubling
//! above; from 512k bits it is 1.4 to 3 times faster (1.4 times for
//! unbalanced operands at one million bits). The sizes run from the Lehmer
//! base case up to one million bits, twice the entry size.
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

/// Bit lengths of the larger operand. On a 64-bit target they span 4 to
/// 16,384 words, from the Lehmer base case to twice the entry size of the
/// recursion.
const BITS: &[usize] = &[
    256, 512, 1024, 2048, 4096, 8192, 16384, 32768, 65536, 131072, 262144, 524288, 1048576,
];

/// The operand shapes benchmarked for `gcd`.
const GCD_SHAPES: &[&str] = &["random", "fib", "unbalanced"];
/// The operand shapes benchmarked for `extended_gcd`.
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
        "fib" => fib_pair(bits * 10_000 / 6942),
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

/// Cornacchia's method reduces `(m, r)` with the bound `sqrt(m)`; here the
/// larger operand plays the role of `2m`, so the bound is `sqrt(2 * a)`.
fn partial_euclid_bench(c: &mut Criterion) {
    let mut rng = StdRng::seed_from_u64(SEED);
    let mut group = c.benchmark_group("ubig_partial_euclid");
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

criterion_group!(benches, gcd_bench, gcd_ext_bench, partial_euclid_bench);
criterion_main!(benches);
