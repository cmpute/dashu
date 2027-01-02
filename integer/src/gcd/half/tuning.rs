//! Crossover calibration of the half reduction (see [`super`]) for the three
//! drivers of the GCD family: the entry size against the Lehmer rounds of the
//! parent module at the default leaf cutoff, and the leaf cutoff at a fixed
//! size. The results of every setting must agree bit for bit.
//!
//! Run with:
//!   cargo bench -p dashu-int --features tuning --bench tuning -- crossover_half_gcd
//!
//! The timing build reads the threshold variables on every dispatch of the
//! multiplication and division kernels, which slows both sides of the tables:
//! read them as relative comparisons, and confirm the defaults against the
//! criterion bench of a plain release build.

use super::super::lehmer::{
    gcd_ext_in_place_with, gcd_in_place_with, memory_requirement_ext_up_to_with,
    memory_requirement_up_to_with, partial_gcd_in_place_with,
};
use super::{Thresholds, THRESHOLD_HALF_GCD_DEFAULT};
use crate::memory::MemoryAllocation;
use crate::ubig::UBig;
use crate::{arch::word::Word, primitive::WORD_BITS_USIZE, Sign};
use alloc::vec::Vec;
use std::time::{Duration, Instant};

/// Splitmix64, so that the operands do not depend on a random crate.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Random words of `len` words with a nonzero top word.
    fn words(&mut self, len: usize) -> Vec<Word> {
        let mut v: Vec<Word> = (0..len).map(|_| self.next() as Word).collect();
        if let Some(top) = v.last_mut() {
            *top |= 1 << (WORD_BITS_USIZE - 1);
        }
        v
    }
}

/// The consecutive Fibonacci pair `(F(k+1), F(k))` by fast doubling.
fn fib_pair(k: usize) -> (UBig, UBig) {
    let (mut fa, mut fb) = (UBig::ZERO, UBig::ONE);
    for bit in (0..usize::BITS - k.leading_zeros()).rev() {
        let t = &fb * 2u8 - &fa;
        let c = &fa * &t;
        let d = fa.sqr() + fb.sqr();
        if (k >> bit) & 1 == 0 {
            fa = c;
            fb = d;
        } else {
            fa = d.clone();
            fb = c + d;
        }
    }
    (fb, fa)
}

/// An ordered pair of `n` words: two random operands, or the top words of a
/// consecutive Fibonacci pair (every quotient of its sequence is small).
fn operands(shape: &str, n: usize, rng: &mut Rng) -> (Vec<Word>, Vec<Word>) {
    let (a, b) = if shape == "fib" {
        // F(k) has about k * log2(phi) ~ 0.6942 * k bits
        let mut k = n * WORD_BITS_USIZE * 10_000 / 6942;
        loop {
            let (a, b) = fib_pair(k);
            let (a, b) = (a.as_words(), b.as_words());
            if a.len() >= n && b.len() >= n {
                break (a[a.len() - n..].to_vec(), b[b.len() - n..].to_vec());
            }
            k += 1 + n / 4;
        }
    } else {
        (rng.words(n), rng.words(n))
    };
    // the drivers take the larger operand first
    if crate::cmp::cmp_same_len(&a, &b).is_lt() {
        (b, a)
    } else {
        (a, b)
    }
}

/// The results of the three drivers on one pair.
#[derive(Default, PartialEq, Eq, Debug)]
struct Results {
    gcd: Vec<Word>,
    /// The gcd and the coefficient of the smaller operand, with its sign.
    ext: Vec<Word>,
    /// The first crossing pair of the bound.
    partial: Vec<Word>,
}

/// Run the three drivers `reps` times each on fresh copies of the operands:
/// the best time of each driver, and the results of the last run.
fn measure(
    x: &[Word],
    y: &[Word],
    bound: &[Word],
    thresholds: Thresholds,
    reps: usize,
) -> ([Duration; 3], Results) {
    let n = x.len();
    let mut best = [Duration::MAX; 3];
    let mut results = Results::default();
    for _ in 0..reps {
        let (mut a, mut b) = (x.to_vec(), y.to_vec());
        let allocation =
            &mut MemoryAllocation::new(memory_requirement_up_to_with(n, n, thresholds));
        let start = Instant::now();
        let (len, swapped) =
            gcd_in_place_with(&mut a, &mut b, &mut allocation.memory(), thresholds);
        best[0] = best[0].min(start.elapsed());
        // the gcd is in the slice of the smaller operand when they exchanged
        results.gcd = if swapped { &b[..len] } else { &a[..len] }.to_vec();

        let (mut a, mut b) = (x.to_vec(), y.to_vec());
        let allocation =
            &mut MemoryAllocation::new(memory_requirement_ext_up_to_with(n, n, thresholds));
        let start = Instant::now();
        // the gcd is left in rhs and the coefficient of rhs in lhs
        let (len, coef, sign) =
            gcd_ext_in_place_with(&mut a, &mut b, &mut allocation.memory(), thresholds);
        best[1] = best[1].min(start.elapsed());
        results.ext = b[..len].to_vec();
        results.ext.extend_from_slice(&a[..coef]);
        results.ext.push(matches!(sign, Sign::Negative) as Word);

        let (mut a, mut b) = (x.to_vec(), y.to_vec());
        let allocation =
            &mut MemoryAllocation::new(memory_requirement_up_to_with(n, n, thresholds));
        let start = Instant::now();
        let (prev, curr, in_rhs) =
            partial_gcd_in_place_with(&mut a, &mut b, bound, &mut allocation.memory(), thresholds);
        best[2] = best[2].min(start.elapsed());
        results.partial = if in_rhs {
            [&a[..prev], &b[..curr]].concat()
        } else {
            [&b[..prev], &a[..curr]].concat()
        };
    }
    (best, results)
}

/// Print a row of the three ratios and the six times.
fn print_row(label: usize, lehmer: [Duration; 3], half: [Duration; 3]) {
    let us = |t: Duration| t.as_secs_f64() * 1e6;
    let ratio = |i: usize| lehmer[i].as_secs_f64() / half[i].as_secs_f64();
    println!(
        "{:>8} | {:>12.1} {:>12.1} {:>6.2}x | {:>12.1} {:>12.1} {:>6.2}x | {:>12.1} {:>12.1} {:>6.2}x",
        label,
        us(lehmer[0]), us(half[0]), ratio(0),
        us(lehmer[1]), us(half[1]), ratio(1),
        us(lehmer[2]), us(half[2]), ratio(2),
    );
}

fn print_header(title: &str, label: &str) {
    println!();
    println!("{title}");
    println!(
        "{:>8} | {:>12} {:>12} {:>7} | {:>12} {:>12} {:>7} | {:>12} {:>12} {:>7}",
        label,
        "gcd lehmer",
        "gcd half",
        "ratio",
        "ext lehmer",
        "ext half",
        "ratio",
        "part lehmer",
        "part half",
        "ratio"
    );
}

fn crossover_half_gcd() {
    let sizes: &[usize] = &[64, 128, 256, 512, 1024, 2048, 4096, 8192];
    let leaves: &[usize] = &[16, 32, 64, 128, 256, 512];
    let reps = 5;

    // warm the caches and the clock up, so that the first row is not
    // measured on a cold core
    let mut rng = Rng(0x0BF3_76C2_51E8_4A7D);
    let (x, y) = operands("random", 512, &mut rng);
    let warmup = Instant::now();
    while warmup.elapsed().as_millis() < 300 {
        measure(&x, &y, &x[..256], Thresholds::new(THRESHOLD_HALF_GCD_DEFAULT, 512), 1);
    }

    for shape in ["random", "fib"] {
        let mut rng = Rng(0x1234_5678_9ABC_DEF0);
        print_header(
            &format!("{shape} operands: the entry size, Lehmer rounds vs half reduction at the default leaf cutoff, best of {reps}"),
            "words",
        );
        for &n in sizes {
            let (x, y) = operands(shape, n, &mut rng);
            let bound = x[..n / 2].to_vec();
            let (lehmer, expected) = measure(&x, &y, &bound, Thresholds::DISABLED, reps);
            // the recursion entered at this size
            let (half, results) =
                measure(&x, &y, &bound, Thresholds::new(THRESHOLD_HALF_GCD_DEFAULT, n), reps);
            assert_eq!(
                results, expected,
                "{shape} {n} words: the results differ from the Lehmer rounds"
            );
            print_row(n, lehmer, half);
        }
    }

    // the leaf cutoff on its own: the recursion is entered at every setting
    let n = 2048;
    for shape in ["random", "fib"] {
        let mut rng = Rng(0x1234_5678_9ABC_DEF0);
        print_header(
            &format!("{shape} operands of {n} words: the leaf cutoff, Lehmer rounds vs half reduction, best of {reps}"),
            "leaf",
        );
        let (x, y) = operands(shape, n, &mut rng);
        let bound = x[..n / 2].to_vec();
        let (lehmer, expected) = measure(&x, &y, &bound, Thresholds::DISABLED, reps);
        for &leaf in leaves {
            let (half, results) = measure(&x, &y, &bound, Thresholds::new(leaf, n), reps);
            assert_eq!(
                results, expected,
                "{shape} {n} words, leaf {leaf}: the results differ from the Lehmer rounds"
            );
            print_row(leaf, lehmer, half);
        }
    }
}

pub(crate) fn run(name: &str) -> Result<(), String> {
    match name {
        "crossover_half_gcd" => crossover_half_gcd(),
        _ => return Err(format!("{name} is unavailable on this target or feature set")),
    }
    Ok(())
}
