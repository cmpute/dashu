//! Square.

use alloc::alloc::Layout;
use static_assertions::const_assert;

use crate::{
    arch::word::Word,
    div,
    memory::{self, Memory},
};
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
use crate::{helper_macros::debug_assert_zero, Sign};

mod karatsuba;
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
pub(crate) mod ntt;
mod simple;
pub(crate) mod toom_3;
mod toom_4;

/// If operand length <= this, simple squaring will be used.
const THRESHOLD_SIMPLE_SQR_DEFAULT: usize = 30;
const_assert!(THRESHOLD_SIMPLE_SQR_DEFAULT >= MIN_THRESHOLD_SIMPLE_SQR);

/// Smallest usable value of the simple squaring threshold: the Karatsuba kernel squares
/// both halves of its operand through [`sqr`], which takes at least two words, so it
/// must not be entered below four words. Used to clamp runtime tuning values.
const MIN_THRESHOLD_SIMPLE_SQR: usize = 3;
const_assert!(MIN_THRESHOLD_SIMPLE_SQR + 1 >= karatsuba::MIN_LEN);

/// If operand length <= this, Karatsuba squaring will be used.
const THRESHOLD_KARATSUBA_SQR_DEFAULT: usize = 96;
const_assert!(THRESHOLD_KARATSUBA_SQR_DEFAULT + 1 >= toom_3::MIN_LEN);

/// If operand length <= this, Toom-4 squaring will be used.
const THRESHOLD_TOOM4_SQR_DEFAULT: usize = 1000;
const_assert!(THRESHOLD_TOOM4_SQR_DEFAULT + 1 >= toom_4::MIN_LEN);
const_assert!(THRESHOLD_TOOM4_SQR_DEFAULT > THRESHOLD_KARATSUBA_SQR_DEFAULT);

/// If operand length > this, NTT squaring will be used (64-bit targets only).
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
const THRESHOLD_NTT_SQR_DEFAULT: usize = crate::mul::ntt::THRESHOLD_NTT;
#[cfg(any(force_bits = "16", target_pointer_width = "16"))]
const THRESHOLD_NTT_SQR_DEFAULT: usize = usize::MAX;
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
const_assert!(THRESHOLD_NTT_SQR_DEFAULT > THRESHOLD_TOOM4_SQR_DEFAULT);

/// Operand length at or above which squaring goes to the FMA-NTT backend
/// instead of the Toom-4/NTT tiers (within the utilization window of
/// [`crate::mul::fma_ntt::Plan::heavily_utilized`]). Compiled only with the
/// `fma-ntt` feature on 64-bit words. The value is the smallest confirmed
/// winning shape on Apple M1 (NEON, native codegen, 1340 words: 25% faster
/// than the Toom-4 tier it replaces); below it the FMA edge of squaring is
/// too small and the ladder wins stretches of every window (1340 words was
/// the smallest admitted shape, the 1800-1900-word stretch measured up to
/// 8% slower at the lower utilization floor the multiplication window uses).
#[cfg(all(
    feature = "fma-ntt",
    any(
        target_feature = "fma",
        all(target_arch = "aarch64", target_feature = "neon")
    ),
    not(any(
        force_bits = "16",
        force_bits = "32",
        target_pointer_width = "16",
        target_pointer_width = "32"
    ))
))]
const THRESHOLD_FMA_NTT_SQR_DEFAULT: usize = 1_340;

/// Environment-variable overrides for squaring thresholds.
///
/// When the `tuning` feature is active the user may set `DASHU_THRESHOLD_SIMPLE_SQR`,
/// `DASHU_THRESHOLD_KARATSUBA_SQR`, `DASHU_THRESHOLD_TOOM4_SQR` or
/// `DASHU_THRESHOLD_NTT_SQR` (plus `DASHU_THRESHOLD_FMA_NTT_SQR` with the
/// `fma-ntt` feature on a fused-`mul_add` target) to override the compile-time
/// defaults. As for the multiplication thresholds, each value is clamped so that
/// no kernel is entered below its minimum length, and the transform threshold is
/// not below the Toom-4 one. `DASHU_THRESHOLD_NTT_SQR` also gates the transform
/// tier's integer-NTT arm for squares (see `mul::transform::candidate`), so it
/// disengages the NTT squaring engine exactly like it did before the tier.
/// Unlike the multiplication's schoolbook kernel, the squaring one has no length
/// limit, so the base-case threshold carries no upper bound.
pub(crate) mod threshold {
    #[inline]
    pub fn simple() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_SIMPLE_SQR") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(super::MIN_THRESHOLD_SIMPLE_SQR);
                }
            }
        }
        super::THRESHOLD_SIMPLE_SQR_DEFAULT
    }
    #[inline]
    pub fn karatsuba() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_KARATSUBA_SQR") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(super::toom_3::MIN_LEN - 1);
                }
            }
        }
        super::THRESHOLD_KARATSUBA_SQR_DEFAULT
    }
    #[inline]
    pub fn toom4() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_TOOM4_SQR") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(super::toom_4::MIN_LEN - 1);
                }
            }
        }
        super::THRESHOLD_TOOM4_SQR_DEFAULT
    }
    #[inline]
    pub fn ntt() -> usize {
        // There is no transform kernel with 16-bit words, hence nothing to tune.
        #[cfg(all(
            feature = "tuning",
            not(any(force_bits = "16", target_pointer_width = "16"))
        ))]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_NTT_SQR") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(toom4());
                }
            }
        }
        super::THRESHOLD_NTT_SQR_DEFAULT
    }
    /// FMA-NTT backend dispatch threshold, only compiled with the `fma-ntt`
    /// feature on 64-bit words. Clamped like the multiplication thresholds
    /// (never below the Toom-3/Toom-4 recursion children, whose closed-form
    /// budgets do not model an FMA child).
    #[cfg(all(
        feature = "fma-ntt",
        any(
            target_feature = "fma",
            all(target_arch = "aarch64", target_feature = "neon")
        ),
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    #[inline]
    pub fn fma_ntt_sqr() -> usize {
        let floor = ntt() / 3 + 2;
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_FMA_NTT_SQR") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(floor);
                }
            }
        }
        super::THRESHOLD_FMA_NTT_SQR_DEFAULT.max(floor)
    }
}

pub fn memory_requirement_exact(len: usize) -> Layout {
    if len <= threshold::simple() {
        memory::zero_layout()
    } else if len <= threshold::karatsuba() {
        karatsuba::memory_requirement_up_to(len)
    } else {
        // The transform tier mirrors the dispatch in [`sqr`]: each
        // engine's budget exists exactly when its window claims the shape.
        #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
        if let Some(plan) =
            crate::mul::transform::candidate(len, len, crate::mul::transform::Op::Sqr)
        {
            return crate::mul::transform::memory_requirement(&plan, len, len);
        }
        if len <= threshold::toom4() {
            toom_3::memory_requirement_up_to(len)
        } else if len <= threshold::ntt() {
            toom_4::memory_requirement_up_to(len)
        } else {
            // Above the transform threshold the tier owns every shape that
            // fits one transform, so what remains is beyond the largest
            // transform: multiplied piecewise.
            #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
            {
                debug_assert!(!crate::mul::ntt::fits(len, len));
                crate::mul::memory_requirement_exact(2 * len, len)
            }
            #[cfg(any(force_bits = "16", target_pointer_width = "16"))]
            {
                let _ = len;
                unreachable!("NTT unavailable on 16/32-bit targets");
            }
        }
    }
}

/// Monotone range bound of [`memory_requirement_exact`] over every operand
/// length `<= max_len` words.
///
/// The exact budget is piecewise-monotone: each engine's own budget grows
/// with the operand length, but the claim windows interleave. Most visibly,
/// a `DASHU_THRESHOLD_NTT_SQR` value tuned below the FMA squaring threshold
/// hands the stretch in between to the integer NTT — an order-of-magnitude
/// bigger budget — while the FMA engine keeps the window above its own
/// threshold, so the exact budget *drops* at that seam. Callers that
/// reserve once for the largest square of a recursion (the root recursions
/// square at n/2, n/4, ... words under a single reservation) must dominate
/// every budget below their bound, and this sweep does: the peak of every
/// piecewise-monotone piece sits at its upper edge, and the edges are the
/// kernel thresholds, the digit-width switch points of the FMA planner and,
/// per transform length, the lower/upper edges of the FMA utilization
/// window. Evaluating the exact budget at each edge (plus one neighbor on
/// the far side, so the adjacent piece's own peak is caught) therefore
/// dominates every budget in `[1, max_len]`.
pub(crate) fn memory_requirement_up_to(max_len: usize) -> Layout {
    let mut best = memory::zero_layout();
    let mut eval = |len: u64| {
        if len >= 1 && len <= max_len as u64 {
            best = memory::max_layout(best, memory_requirement_exact(len as usize));
        }
    };

    // Kernel thresholds: the seams of the ladder below the tier (and one
    // length on each side, so both adjoining pieces' peaks are evaluated).
    #[cfg(all(
        feature = "fma-ntt",
        any(
            target_feature = "fma",
            all(target_arch = "aarch64", target_feature = "neon")
        ),
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    let fma_ntt_sqr_edge = Some(threshold::fma_ntt_sqr() as u64);
    #[cfg(not(all(
        feature = "fma-ntt",
        any(
            target_feature = "fma",
            all(target_arch = "aarch64", target_feature = "neon")
        ),
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    )))]
    let fma_ntt_sqr_edge: Option<u64> = None;
    let mut edges = alloc::vec![
        threshold::simple(),
        threshold::karatsuba(),
        threshold::toom4(),
        threshold::ntt(),
    ];
    if let Some(edge) = fma_ntt_sqr_edge {
        edges.push(edge as usize);
    }
    for &edge in &edges {
        eval(edge.saturating_sub(1) as u64);
        eval(edge as u64);
        eval(edge.saturating_add(1) as u64);
    }

    // The FMA planner's kinks: digit-width switch points (where the widest
    // feasible width steps down) and, per transform length, the utilization
    // window's edges. A transform length P claims the square lengths whose
    // significant coefficients `t = 2 * m - 1` (m = ceil(len * 64 / b)
    // packed digits) satisfy 10 * t >= 7 * P and `plan_len(t) = P`, i.e.
    // m in [m_min, m_max]; in length space each m bound becomes an edge at
    // `b * bound / 64`.
    #[cfg(all(
        feature = "fma-ntt",
        any(
            target_feature = "fma",
            all(target_arch = "aarch64", target_feature = "neon")
        ),
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    {
        use crate::mul::fma_ntt::field::{P0, P1};
        use crate::mul::fma_ntt::{MAX_DIGIT_BITS_TWO_PRIME, MIN_DIGIT_BITS};
        let bits = u64::from(Word::BITS);
        let capacity: u128 = (P0 as u128) * (P1 as u128);
        // Where each digit width stops being feasible: m exceeds the
        // two-prime capacity bound, so the planner steps down to the next
        // width and the per-length digit count (hence the budget) jumps.
        for b in MIN_DIGIT_BITS..=MAX_DIGIT_BITS_TWO_PRIME {
            let digit_max = (1u128 << b) - 1;
            let coeff_bound = ((capacity - 1) / (digit_max * digit_max)) as u64;
            let switch = b as u64 * coeff_bound / bits + 1;
            eval(switch.saturating_sub(1));
            eval(switch);
            eval(switch.saturating_add(1));
        }
        // Utilization windows per transform length, smallest first; past
        // the smallest lower edge beyond `max_len` every later window is
        // further out.
        let (mut p2, mut p3) = (2u64, 6u64);
        loop {
            let p = p2.min(p3);
            // 10 * (2 * m_min - 2) < 7 * P <= 10 * (2 * m_min - 1): the
            // smallest digit count passing the 7/10 floor at this length.
            let t_min = (7 * p + 9) / 10;
            let m_min = (t_min + 2) / 2;
            let m_max = (p + 1) / 2;
            let lo_first = MIN_DIGIT_BITS as u64 * m_min.saturating_sub(1) / bits + 1;
            if lo_first > max_len as u64 {
                break;
            }
            for b in MIN_DIGIT_BITS as u64..=MAX_DIGIT_BITS_TWO_PRIME as u64 {
                let l_lo = b * m_min.saturating_sub(1) / bits + 1;
                let l_hi = b * m_max / bits;
                if l_lo > max_len as u64 {
                    continue;
                }
                eval(l_lo.saturating_sub(1));
                eval(l_lo);
                eval(l_hi);
                eval(l_hi + 1);
            }
            if p2 == p {
                p2 = p2.saturating_mul(2);
            }
            if p3 == p {
                p3 = p3.saturating_mul(2);
            }
        }
    }

    eval(max_len as u64);
    best
}

/// Scratch memory required to square an `n`-word operand and reduce the `2n`-word
/// product back to `n` words (i.e. square then divide, as the modular arithmetic does).
///
/// This is the squaring analogue of `mul::memory_requirement_exact(2n, n)` augmented
/// for the reduction step: it covers the `2n`-word product buffer and the larger of the
/// squaring scratch and the reduction scratch. Squaring needs more scratch than
/// multiplication in the Karatsuba band, so the modular code must use this rather than
/// the multiplication budget (otherwise the bump allocator is exhausted mid-recursion).
pub(crate) fn sqr_memory_requirement(n: usize) -> Layout {
    memory::add_layout(
        memory::array_layout::<Word>(2 * n),
        memory::max_layout(memory_requirement_exact(n), div::memory_requirement_exact(2 * n, n)),
    )
}

/// b = a * a. b must be filled with zeros. a.len() >= 2.
pub fn sqr(b: &mut [Word], a: &[Word], memory: &mut Memory) {
    debug_assert!(a.len() >= 2, "use native multiplication when a is small");
    debug_assert!(b.len() == a.len() * 2);
    debug_assert!(b.iter().all(|&v| v == 0));

    if a.len() <= threshold::simple() {
        simple::square(b, a);
    } else if a.len() <= threshold::karatsuba() {
        karatsuba::square(b, a, memory);
    } else {
        // The transform tier: the integer NTT and the FMA-NTT compete for
        // the position (see `mul::transform`). Squares are always
        // balanced, so only the FMA utilization window and the transform
        // threshold decide; shapes below every window fall through to the
        // Toom ladder, shapes beyond the largest transform to the
        // piecewise path.
        #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
        if let Some(plan) =
            crate::mul::transform::candidate(a.len(), a.len(), crate::mul::transform::Op::Sqr)
        {
            debug_assert_zero!(crate::mul::transform::execute_sqr(b, a, &plan, memory));
            return;
        }
        if a.len() <= threshold::toom4() {
            toom_3::square(b, a, memory);
        } else if a.len() <= threshold::ntt() {
            toom_4::square(b, a, memory);
        } else {
            // Above the transform threshold the tier owns every shape that
            // fits one transform, so what remains is beyond the largest
            // transform: multiplied piecewise.
            #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
            {
                debug_assert!(!crate::mul::ntt::fits(a.len(), a.len()));
                debug_assert_zero!(crate::mul::add_signed_mul_same_len(
                    b,
                    Sign::Positive,
                    a,
                    a,
                    memory
                ));
            }
            #[cfg(any(force_bits = "16", target_pointer_width = "16"))]
            {
                let _ = (b, a, memory);
                unreachable!("NTT unavailable on 16/32-bit targets");
            }
        }
    }
}

#[cfg(all(test, feature = "std"))]
mod threshold_tests {
    use super::*;
    use crate::arch::word::Word;

    /// The range bound must dominate the exact budget everywhere below it and
    /// grow monotonically: the root and power recursions square at decreasing
    /// sizes under a single reservation computed from the top size.
    #[test]
    fn test_memory_requirement_up_to_is_monotone() {
        let mut prev = 0usize;
        for max_len in (4..=2000).step_by(7) {
            let bound = memory_requirement_up_to(max_len).size();
            assert!(bound >= prev, "range bound regressed at max_len={max_len}: {bound} < {prev}");
            assert!(bound >= memory_requirement_exact(max_len).size());
            prev = bound;
        }
        // domination over a dense sweep at the largest bound
        let bound = memory_requirement_up_to(2000).size();
        for len in 4..=2000 {
            assert!(
                bound >= memory_requirement_exact(len).size(),
                "exact budget at len={len} exceeds the range bound"
            );
        }
    }

    /// Compare toom-3 vs toom-4 squaring to find [`THRESHOLD_TOOM4_SQR`].
    /// Run with:
    ///   DASHU_THRESHOLD_TOOM4_SQR=99999999 cargo test -p dashu-int --features tuning --release \
    ///     -- sqr::threshold_tests::crossover_toom4_sqr --ignored --nocapture
    #[test]
    #[ignore]
    fn crossover_toom4_sqr() {
        use std::time::Instant;

        let sizes: &[usize] = &[400, 640, 800, 1000, 1300, 1600, 2000, 2600, 3200, 4000];

        println!("{:>8} {:>14} {:>14} {:>10}", "words", "toom-3(µs)", "toom-4(µs)", "ratio");
        println!("{}", "-".repeat(50));

        for &n in sizes {
            let a: Vec<Word> = (0..n)
                .map(|i| (i as Word + 1).wrapping_mul(0x9E3779B97F4A7C15u64 as Word))
                .collect();
            let mut b3 = vec![0 as Word; 2 * n];
            let mut b4 = vec![0 as Word; 2 * n];
            let l3 = toom_3::memory_requirement_up_to(n);
            let l4 = toom_4::memory_requirement_up_to(n);
            let layout = if l3.size() > l4.size() { l3 } else { l4 };
            let warmup = 5;
            let iters = 20;

            let time = |f: &mut dyn FnMut(&mut Memory)| {
                let mut best = f64::MAX;
                for _ in 0..warmup {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    f(&mut mem);
                }
                for _ in 0..iters {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    let start = Instant::now();
                    f(&mut mem);
                    let elapsed = start.elapsed().as_secs_f64() * 1_000_000.0;
                    if elapsed < best {
                        best = elapsed;
                    }
                }
                best
            };

            let t3 = time(&mut |mem| {
                b3.fill(0);
                toom_3::square(&mut b3, &a, mem);
            });
            let t4 = time(&mut |mem| {
                b4.fill(0);
                toom_4::square(&mut b4, &a, mem);
            });

            assert_eq!(&b3[..], &b4[..], "mismatch at n={n}");
            println!("{:>8} {:>14.1} {:>14.1} {:>9.2}x", n, t3, t4, t4 / t3);
        }
    }

    /// Benchmark the forced FMA-NTT squaring backend against the dedicated
    /// Toom-4 squaring, the integer-NTT squaring and the default dispatch
    /// (which has the backend disabled by default).
    ///
    /// Run on the target machine with native codegen:
    /// ```sh
    /// RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release \
    ///   --features fma-ntt,tuning --lib crossover_fma_ntt_sqr \
    ///   -- --ignored --nocapture
    /// ```
    ///
    /// Only ranges where the fma column beats the default column end to end
    /// get written into `THRESHOLD_FMA_NTT_SQR_DEFAULT`.
    #[test]
    #[ignore]
    #[allow(clippy::let_underscore_must_use)]
    #[cfg(all(
        feature = "std",
        feature = "fma-ntt",
        any(
            target_feature = "fma",
            all(target_arch = "aarch64", target_feature = "neon")
        ),
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    fn crossover_fma_ntt_sqr() {
        use std::time::Instant;

        let sizes: &[usize] = &[
            512, 724, 1024, 1340, 1370, 1400, 1448, 1500, 1700, 1800, 1900, 2000, 2048, 2500, 2600,
            2660, 2700, 2740, 2780, 2800, 2810, 2896, 4000, 5310, 5450, 5590, 5657, 8000, 10700,
            11000, 11250, 11314, 16000, 22627, 32000,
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

        let mut state = 0x5EED_F00D_D00D_5678u64;
        let mut words = |n: usize| -> Vec<Word> {
            (0..n)
                .map(|i| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(42);
                    (state >> 11) ^ (i as u64).wrapping_mul(0xC6A4_A793_5BD1_E995)
                })
                .collect()
        };

        println!("=== squaring, balanced (n x n) ===");
        println!(
            "{:>7} {:>3} {:>7} {:>10} {:>10} {:>10} {:>10}",
            "words", "b", "L", "toom4(ms)", "intntt(ms)", "fma(ms)", "default(ms)"
        );
        println!("{}", "-".repeat(66));
        for &n in sizes {
            let a = words(n);
            // one scratch block covering every measured kernel
            let layout = {
                let fma =
                    crate::mul::fma_ntt::memory_requirement(n, n, crate::mul::fma_ntt::Op::Sqr)
                        .expect("fma budget");
                let ntt = crate::mul::ntt::memory_requirement_up_to(2 * n, n);
                let t4 = toom_4::memory_requirement_up_to(n);
                let t3 = toom_3::memory_requirement_up_to(n);
                [fma, ntt, t4, t3]
                    .into_iter()
                    .reduce(memory::max_layout)
                    .expect("non-empty")
            };
            let plan = crate::mul::fma_ntt::plan(n, n, crate::mul::fma_ntt::Op::Sqr)
                .expect("feasible plan");

            let t_toom4 = best_time_ms(|| {
                let mut alloc = crate::memory::MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut b = vec![0 as Word; 2 * n];
                toom_4::square(&mut b, &a, &mut mem);
            });
            let t_ntt = best_time_ms(|| {
                let mut alloc = crate::memory::MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut b = vec![0 as Word; 2 * n];
                let _ = ntt::add_signed_sqr_same_len(&mut b, Sign::Positive, &a, &mut mem);
            });
            let t_fma = best_time_ms(|| {
                let mut alloc = crate::memory::MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut b = vec![0 as Word; 2 * n];
                let _ = crate::mul::fma_ntt::square_into_zeroed(&mut b, &a, &plan, &mut mem);
            });
            let t_default = best_time_ms(|| {
                let mut alloc = crate::memory::MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut b = vec![0 as Word; 2 * n];
                sqr(&mut b, &a, &mut mem);
            });
            println!(
                "{:>7} {:>3} {:>7} {:>10.3} {:>10.3} {:>10.3} {:>10.3}",
                n, plan.b, plan.len, t_toom4, t_ntt, t_fma, t_default
            );
        }
    }
}
