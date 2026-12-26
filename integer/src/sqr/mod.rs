//! Square.

use alloc::alloc::Layout;
use static_assertions::const_assert;

use crate::{
    arch::word::Word,
    div,
    memory::{self, Memory},
};

#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
use crate::helper_macros::debug_assert_zero;
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
use crate::mul::transform;

mod karatsuba;
mod simple;
/// The SS FFT's squaring entry, the counterpart of [`crate::mul::ss`]; like
/// it, compiled on every 32-bit-word target and up — on the FMA-NTT's
/// targets the transform tier never plans a square for it, but the block
/// engines of the division module keep it compiled.
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
pub(crate) mod ss;
/// Stub for 16-bit word targets, where the SS FFT is compiled out: the
/// transform tier's squaring arm (`mul::transform`) refers to the entry and
/// never plans a square for it (the tier itself is not compiled there
/// either).
#[cfg(any(force_bits = "16", target_pointer_width = "16"))]
pub(crate) mod ss {
    #![allow(dead_code)] // the stub exists only so the tier type-checks

    use crate::{
        arch::word::{SignedWord, Word},
        memory::Memory,
        Sign,
    };

    /// Never called where the SS FFT is compiled out.
    pub(crate) fn add_signed_sqr_same_len(
        _c: &mut [Word],
        _sign: Sign,
        _a: &[Word],
        _memory: &mut Memory<'_>,
    ) -> SignedWord {
        unreachable!("the SS FFT is compiled out on this target")
    }
}
pub(crate) mod toom_3;
mod toom_4;

/// If operand length <= this, simple squaring will be used.
const THRESHOLD_SIMPLE_SQR_DEFAULT: usize = 30;

/// The same threshold where the x86-64 assembly kernels run (see
/// [`crate::arch::adx`], which needs SSE2 for the basecase square): their
/// basecase is fast enough to beat one more Karatsuba level. Public
/// `UBig::sqr` on an AMD Ryzen 5 7535U (Zen 3, native codegen), threshold
/// 40 / 48 / 64 in words, microseconds: at 48
/// words 0.56 / 0.51 / 0.52, at 96 words 1.81 / 1.69 / 1.71, at 128 words
/// 3.20 / 3.06 / 3.11; at 64 words the larger value loses (0.86 / 0.86 /
/// 0.90) and below 48 words all three are level.
#[cfg(all(
    target_arch = "x86_64",
    target_pointer_width = "64",
    not(any(force_bits = "16", force_bits = "32"))
))]
const THRESHOLD_SIMPLE_SQR_ADX: usize = 48;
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

/// Operand length at or above which squaring goes to the FMA-NTT backend
/// instead of the Toom-4 ladder (within the utilization window of
/// `crate::mul::fma_ntt::Plan::heavily_utilized`). The value is the
/// smallest confirmed winning shape on Apple M1 (NEON, native codegen,
/// 1340 words: 25% faster than the Toom-4 tier it replaces); below it the
/// FMA edge of squaring is too small and the ladder wins stretches of
/// every window (1340 words was the smallest admitted shape, the
/// 1800-1900-word stretch measured up to 8% slower at the lower
/// utilization floor the multiplication window uses).
// Defined on every target: the threshold is a plain constant, and it is
// unused where the FMA-NTT backend is compiled out (no fused fma), which
// the threshold itself never minds.
#[allow(dead_code)]
const THRESHOLD_FMA_NTT_SQR_DEFAULT: usize = 1_340;

/// Smaller operand length at or above which a square may take the
/// three-prime whole-word pipeline. The multiplication window's floor
/// (11 000) marks where the third pipeline starts beating the *product*
/// two-prime tier; a square packs one operand and runs one forward
/// transform fewer, so the whole-word digits pay off much earlier: at
/// the 500-word floor the three-prime square measured 23-25% faster
/// than the Toom-3 ladder that runs otherwise, and from 1536 words up
/// the cost model ranks it (or the eight-prime pipeline) ahead of the
/// admitted two-prime square pipeline wherever it wins — 35% at 1536
/// words, 29-38% at 11300-16400 (`crossover_fma_ntt_sqr_pipelines`;
/// AMD Ryzen 5 7535U, AVX2, native codegen). At 400 words and below
/// the win over the ladder stays under 11% and the ladder keeps the
/// shape; the 600-1000-word stretch measures level and admits the
/// pipelines without loss.
// Defined on every target: the threshold is a plain constant, and it is
// unused where the FMA-NTT backend is compiled out (no fused fma), which
// the threshold itself never minds.
#[allow(dead_code)]
const THRESHOLD_FMA_NTT_THREE_PRIME_SQR_DEFAULT: usize = 500;

/// Smaller operand length at or above which a square may take the
/// eight-prime 192-bit pipeline. Measured below the multiplication
/// window's floor (800): at the 500-word floor the eight-prime square
/// is 13-17% faster than the Toom-3 ladder, and from 1100 words up it
/// clears the ladder (or the admitted two-prime square pipeline, which
/// it beats by 7-39%) at every calibrated size
/// (`crossover_fma_ntt_sqr_pipelines`, AMD Ryzen 5 7535U, AVX2, native
/// codegen). At 400 words and below the margin thins under 11% and the
/// ladder keeps the shape; the 600-1000-word stretch measures level.
/// Whether the pipeline takes a shape another window admits is the cost
/// model's decision; with the product-calibrated constants its
/// whole-pipeline margin picked the measured winner at every calibrated
/// square size (within its 5% margin at the rest).
// Defined on every target: the threshold is a plain constant, and it is
// unused where the FMA-NTT backend is compiled out (no fused fma), which
// the threshold itself never minds.
#[allow(dead_code)]
const THRESHOLD_FMA_NTT_EIGHT_PRIME_SQR_DEFAULT: usize = 500;

/// Environment-variable overrides for squaring thresholds.
///
/// When the `tuning` feature is active the user may set `DASHU_THRESHOLD_SIMPLE_SQR`,
/// `DASHU_THRESHOLD_KARATSUBA_SQR`, `DASHU_THRESHOLD_TOOM4_SQR` or
/// `DASHU_THRESHOLD_FMA_NTT_SQR` (the last with the `fma-ntt` feature on a
/// fused-`mul_add` target) to override the compile-time defaults. As for the
/// multiplication thresholds, each value is clamped so that no kernel is
/// entered below its minimum length. Where the SS FFT is the transform
/// tier's engine, squares have no threshold of their own: it takes them
/// from the multiplication's `DASHU_THRESHOLD_SS_NTT` up (see
/// `mul::threshold::ss`).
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
        #[cfg(all(
            target_arch = "x86_64",
            target_pointer_width = "64",
            not(any(force_bits = "16", force_bits = "32"))
        ))]
        if crate::arch::adx::has_xmm_kernels() {
            return super::THRESHOLD_SIMPLE_SQR_ADX;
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
    /// FMA-NTT backend dispatch threshold. Clamped like the multiplication
    /// thresholds
    /// (never below the Toom-3/Toom-4 recursion children, whose closed-form
    /// budgets do not model an FMA child).
    // unused where the FMA-NTT backend is compiled out (no fused fma)
    #[allow(dead_code)]
    #[inline]
    pub fn fma_ntt_sqr() -> usize {
        let floor = super::THRESHOLD_FMA_NTT_SQR_DEFAULT;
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
    /// Floor of the three-prime window for squares; the multiplication
    /// window keeps `crate::mul::threshold::fma_ntt_three_prime`.
    // unused where the FMA-NTT backend is compiled out (no fused fma)
    #[allow(dead_code)]
    #[inline]
    pub fn fma_ntt_three_prime_sqr() -> usize {
        let floor = super::THRESHOLD_FMA_NTT_THREE_PRIME_SQR_DEFAULT;
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_FMA_NTT_THREE_PRIME_SQR") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(floor);
                }
            }
        }
        super::THRESHOLD_FMA_NTT_THREE_PRIME_SQR_DEFAULT.max(floor)
    }
    /// Floor of the eight-prime window for squares; the multiplication
    /// window keeps `crate::mul::threshold::fma_ntt_eight_prime`.
    // unused where the FMA-NTT backend is compiled out (no fused fma)
    #[allow(dead_code)]
    #[inline]
    pub fn fma_ntt_eight_prime_sqr() -> usize {
        let floor = super::THRESHOLD_FMA_NTT_EIGHT_PRIME_SQR_DEFAULT;
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_FMA_NTT_EIGHT_PRIME_SQR") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(floor);
                }
            }
        }
        super::THRESHOLD_FMA_NTT_EIGHT_PRIME_SQR_DEFAULT.max(floor)
    }
}

pub fn memory_requirement_exact(len: usize) -> Layout {
    if len <= threshold::simple() {
        memory::zero_layout()
    } else if len <= threshold::karatsuba() {
        karatsuba::memory_requirement_up_to(len)
    } else {
        // The transform tier mirrors the dispatch in [`sqr`]: the target
        // engine's budget exists exactly when its window claims the shape.
        #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
        if let Some(plan) = transform::candidate(len, len, transform::Op::Sqr) {
            return transform::memory_requirement(&plan, len, len, transform::Op::Sqr);
        }
        if len <= threshold::toom4() {
            toom_3::memory_requirement_up_to(len)
        } else {
            // The Toom-4 square covers every length above its band: shapes
            // the engine leaves fall through to it (see [`sqr`]).
            toom_4::memory_requirement_up_to(len)
        }
    }
}

/// Monotone range bound of [`memory_requirement_exact`] over every operand
/// length `<= max_len` words.
///
/// The exact budget is piecewise-monotone: the ladder's and each engine's
/// own budgets grow with the operand length, but the routes interleave. On
/// the SS FFT's targets the engine takes every length from its threshold
/// up, and its planner is not monotone in the length (a shorter operand
/// can pick the wider transform); on the FMA-NTT's targets its windows
/// reject stretches of every length back to the Toom-4 ladder.
/// Callers that reserve once for the largest square of a loop whose
/// operands can be shorter (the root and power recursions square at
/// n/2, n/4, ... words; the modular loops trim leading zero words) must
/// dominate every budget below their bound. Monotone bounds cover all of
/// them: the exact budget at `max_len`; where the SS FFT is the engine,
/// the exact budget at the top ladder length (the Toom ladder below its
/// threshold is monotone) and the SS FFT's own budget (monotone in the
/// operand lengths, so it bounds every length the tier's SS arm can claim
/// below); where the FMA-NTT is, the Toom-4 budget of every length its
/// windows reject, and the FMA engine's envelope over every shape with the
/// operand's total (a square of at most `max_len` words), which bounds
/// every length its windows claim.
pub(crate) fn memory_requirement_envelope(max_len: usize) -> Layout {
    // the engine terms below are compiled out on 16-bit configurations,
    // where the exact budget (monotone there) is the whole story
    #[cfg_attr(any(force_bits = "16", target_pointer_width = "16"), allow(unused_mut))]
    let mut best = memory_requirement_exact(max_len);
    #[cfg(all(
        not(any(force_bits = "16", target_pointer_width = "16")),
        not(all(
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
        ))
    ))]
    {
        // the exact budget at the top ladder length
        best = memory::max_layout(
            best,
            memory_requirement_exact(max_len.min(crate::mul::threshold::ss().saturating_sub(1))),
        );
        // the SS engine claims every length from the threshold up; its own
        // (single-spectrum) envelope bounds the whole band
        best = memory::max_layout(
            best,
            crate::mul::ss::memory_requirement_up_to(max_len.saturating_mul(2), transform::Op::Sqr),
        );
    }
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
        // the FMA windows reject shapes of any size back to the Toom-4
        // ladder; its budget (monotone in the length) must be bounded too
        best = memory::max_layout(best, toom_4::memory_requirement_up_to(max_len));
        // the engine's envelope over every shape with the operand's total
        // (a square of at most `max_len` words) bounds every square the
        // windows claim, whichever pipeline runs it
        best = memory::max_layout(
            best,
            crate::mul::fma_ntt::memory_requirement_envelope(max_len.saturating_mul(2)),
        );
    }
    best
}

/// `sqr` with the transform tier barred: the ladder kernels' recursion
/// children stay on the ladder (their closed-form budgets model ladder
/// children only), and so do the SS engine's own pointwise squares (see
/// [`crate::mul::add_signed_mul_below_fft`]). The bar is a no-op on 16-bit
/// words, where the dispatch is ladder-only anyway.
pub(crate) fn sqr_below_fft(b: &mut [Word], a: &[Word], memory: &mut Memory) {
    square_dispatch(b, a, false, memory)
}

/// Scratch for squaring when the dispatcher is barred from the transform
/// tier (see [`sqr_below_fft`]): the Toom-4 square, at any length.
// Dead on the FMA-NTT's targets and on 16-bit words, where the SS engine
// (its only caller) is compiled out.
#[cfg_attr(
    any(
        force_bits = "16",
        target_pointer_width = "16",
        all(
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
        )
    ),
    allow(dead_code)
)]
pub(crate) fn memory_requirement_exact_below_fft(len: usize) -> Layout {
    toom_4::memory_requirement_up_to(len)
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
        // the modular loops square reduced values whose leading zero words
        // are trimmed, so the squaring budget must cover shorter shapes too
        memory::max_layout(memory_requirement_envelope(n), div::memory_requirement_exact(2 * n, n)),
    )
}

/// b = a * a. b must be filled with zeros. a.len() >= 2.
pub fn sqr(b: &mut [Word], a: &[Word], memory: &mut Memory) {
    square_dispatch(b, a, true, memory);
}

/// The kernel selected for a square of `len` words.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SquareRoute {
    Simple,
    Karatsuba,
    #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
    Transform,
    Toom3,
    Toom4,
}

/// Route selection for a square of `len` words with the transform tier
/// allowed or barred; shared by [`square_dispatch`] and its engagement tests.
#[inline]
fn square_route(len: usize, allow_fft: bool) -> SquareRoute {
    if len <= threshold::simple() {
        SquareRoute::Simple
    } else if len <= threshold::karatsuba() {
        SquareRoute::Karatsuba
    } else {
        #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
        if allow_fft && transform::candidate(len, len, transform::Op::Sqr).is_some() {
            return SquareRoute::Transform;
        }
        #[cfg(any(force_bits = "16", target_pointer_width = "16"))]
        let _ = allow_fft;
        if len <= threshold::toom4() {
            SquareRoute::Toom3
        } else {
            SquareRoute::Toom4
        }
    }
}

fn square_dispatch(b: &mut [Word], a: &[Word], allow_fft: bool, memory: &mut Memory) {
    debug_assert!(a.len() >= 2, "use native multiplication when a is small");
    debug_assert!(b.len() == a.len() * 2);
    debug_assert!(b.iter().all(|&v| v == 0));

    match square_route(a.len(), allow_fft) {
        SquareRoute::Simple => simple::square(b, a),
        SquareRoute::Karatsuba => karatsuba::square(b, a, memory),
        #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
        SquareRoute::Transform => {
            let plan = transform::candidate(a.len(), a.len(), transform::Op::Sqr)
                .expect("route selected the transform tier");
            debug_assert_zero!(transform::execute_sqr(b, a, &plan, memory));
        }
        SquareRoute::Toom3 => toom_3::square(b, a, memory),
        SquareRoute::Toom4 => toom_4::square(b, a, memory),
    }
}

#[cfg(all(test, feature = "std"))]
mod tests {
    use super::*;

    /// The range bound must dominate the exact budget everywhere below it and
    /// grow monotonically: the root and power recursions square at decreasing
    /// sizes under a single reservation computed from the top size. The fixed
    /// sizes past the dense sweep (they must exceed its 2000-word top to
    /// keep the loop's maxima increasing) are the tops of the bands where
    /// the FMA engine's squaring window declines a square its product
    /// windows claim (issue #199) — the route with the newest budgets.
    #[test]
    fn test_memory_requirement_envelope_is_monotone() {
        let mut prev = 0usize;
        let band_tops = [2_827, 5_590, 5_701, 11_008, 11_243, 12_000];
        for max_len in (4..=2000).step_by(7).chain(band_tops) {
            let bound = memory_requirement_envelope(max_len).size();
            assert!(bound >= prev, "range bound regressed at max_len={max_len}: {bound} < {prev}");
            assert!(bound >= memory_requirement_exact(max_len).size());
            prev = bound;
        }
        // domination over a dense sweep at the largest bound, with a coarse
        // stride above the inline sweep of old (the band shapes themselves
        // are covered by the fixed points in the loop above)
        let bound = memory_requirement_envelope(12_000).size();
        for len in (4..=2000).chain((2000..=12_000).step_by(11)) {
            assert!(
                bound >= memory_requirement_exact(len).size(),
                "exact budget at len={len} exceeds the range bound"
            );
        }
    }

    /// Dispatch engagement: both sides of every square threshold, the
    /// transform predicate agreement, and a fixed boundary product.
    #[test]
    fn square_routes_across_every_threshold() {
        use crate::arch::word::Word;
        use crate::memory::MemoryAllocation;
        use crate::test_utils::{pattern_words, schoolbook_mul};
        use alloc::vec;

        let simple = threshold::simple();
        let karatsuba = threshold::karatsuba();
        let toom4 = threshold::toom4();
        assert_eq!(square_route(simple, false), SquareRoute::Simple);
        if simple < karatsuba {
            assert_eq!(square_route(simple + 1, false), SquareRoute::Karatsuba);
        }
        assert_eq!(square_route(karatsuba, false), SquareRoute::Karatsuba);
        if karatsuba < toom4 {
            assert_eq!(square_route(karatsuba + 1, false), SquareRoute::Toom3);
        }
        assert_eq!(square_route(toom4, false), SquareRoute::Toom3);
        assert_eq!(square_route(toom4 + 1, false), SquareRoute::Toom4);

        #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
        {
            let ss = crate::mul::threshold::ss();
            if ss != usize::MAX {
                assert_ne!(square_route(ss - 1, true), SquareRoute::Transform);
                assert_eq!(square_route(ss, true), SquareRoute::Transform);
            }
            // The route must follow the tier's windows: the transform
            // tier exactly where its windows claim the square, the
            // ladder where none does. On the FMA-NTT's targets the list
            // spans both outcomes: 400 sits under every FMA window's
            // floor while 1024, 2827, 5590 and 11_100 sit in the bands
            // of issue #199 (the two-prime squaring window declines
            // each — under its threshold, or a plan under the 7/10
            // floor — and a multi-prime pipeline claims the shape), and
            // the rest take the transform tier as before.
            for len in [
                400usize, 600, 908, 1024, 1400, 1900, 2800, 2827, 5590, 6000, 9000, 11_100, 12_000,
                12_300,
            ] {
                let sqr_plan = transform::candidate(len, len, transform::Op::Sqr).is_some();
                let route = square_route(len, true);
                assert_eq!(route == SquareRoute::Transform, sqr_plan, "square route for len={len}");
            }
        }

        let check = |n: usize| {
            let a = pattern_words(n, 0x0123_4567_89ab_cdef);
            let mut b = vec![0 as Word; 2 * n];
            let mut alloc = MemoryAllocation::new(memory_requirement_exact(n));
            let mut memory = alloc.memory();
            sqr(&mut b, &a, &mut memory);
            assert_eq!(&b[..], &schoolbook_mul(&a, &a)[..]);
        };
        check(simple + 1);
        check(karatsuba + 1);
        // A band shape of issue #199: where the FMA-NTT backend is the
        // tier's engine this routes through a multi-prime square pipeline
        // (see the engagement loop above), under the exact budget
        // `memory_requirement_exact` reserves for that plan; elsewhere it
        // is just another ladder square.
        check(1024);
    }
}

#[cfg(feature = "tuning")]
pub(crate) mod tuning {
    use super::*;
    use crate::arch::word::Word;

    /// Compare toom-3 vs toom-4 squaring to find `THRESHOLD_TOOM4_SQR_DEFAULT`.
    /// Run with:
    ///   cargo bench -p dashu-int --features tuning --bench tuning -- crossover_toom4_sqr
    /// (Use `DASHU_THRESHOLD_TOOM4_SQR=99999999` to force the toom-3 baseline.)
    #[allow(clippy::let_underscore_must_use)]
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
    /// Toom-4 squaring, the integer-NTT squaring and the default dispatch.
    /// Requires `--features tuning,fma-ntt` on a fused 64-bit target.
    /// Run with:
    ///   cargo bench -p dashu-int --features tuning,fma-ntt --bench tuning -- crossover_fma_ntt_sqr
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
    #[allow(clippy::let_underscore_must_use)]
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
            "{:>7} {:>3} {:>7} {:>10} {:>10} {:>10}",
            "words", "b", "L", "toom4(ms)", "fma(ms)", "default(ms)"
        );
        println!("{}", "-".repeat(58));
        for &n in sizes {
            let a = words(n);
            // one scratch block covering every measured kernel
            let layout = {
                let fma = crate::mul::fma_ntt::memory_requirement(n, n, transform::Op::Sqr)
                    .expect("fma budget");
                let t4 = toom_4::memory_requirement_up_to(n);
                let t3 = toom_3::memory_requirement_up_to(n);
                [fma, t4, t3]
                    .into_iter()
                    .reduce(memory::max_layout)
                    .expect("non-empty")
            };
            let plan = crate::mul::fma_ntt::plan(n, n, transform::Op::Sqr).expect("feasible plan");

            let t_toom4 = best_time_ms(|| {
                let mut alloc = crate::memory::MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut b = vec![0 as Word; 2 * n];
                toom_4::square(&mut b, &a, &mut mem);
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
                "{:>7} {:>3} {:>7} {:>10.3} {:>10.3} {:>10.3}",
                n,
                plan.digit_bits(),
                plan.len,
                t_toom4,
                t_fma,
                t_default
            );
        }
    }

    /// Compare the Toom-4 ladder against the SS FFT on the squaring side,
    /// to tune `crate::mul::threshold::ss` on the squaring side. Run with:
    ///   cargo bench -p dashu-int --features tuning --bench tuning -- crossover_ss_sqr
    #[cfg(all(
        feature = "std",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        )),
        not(all(
            feature = "fma-ntt",
            any(
                target_feature = "fma",
                all(target_arch = "aarch64", target_feature = "neon")
            )
        ))
    ))]
    #[allow(clippy::let_underscore_must_use)]
    fn crossover_ss_sqr() {
        use std::time::Instant;

        let sizes: &[usize] = &[
            1_000, 1_500, 2_000, 2_500, 3_000, 4_000, 5_000, 6_000, 8_000, 12_000, 16_000, 24_000,
        ];

        println!(
            "{:>10} {:>4} {:>8} {:>14} {:>12} {:>10}",
            "words", "K", "s", "toom-4(µs)", "ss(µs)", "ratio"
        );
        println!("{}", "-".repeat(64));

        for &n in sizes {
            let a: Vec<Word> = (0..n)
                .map(|i| (i as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15))
                .collect();
            let mut c_toom = vec![0u64; 2 * n];
            let mut c_ss = vec![0u64; 2 * n];

            let layout_toom = toom_4::memory_requirement_up_to(n);
            let layout_ss = crate::mul::ss::memory_requirement_sqr(n);
            let layout = if layout_toom.size() > layout_ss.size() {
                layout_toom
            } else {
                layout_ss
            };
            let warmup = 2;
            let iters = 5;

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

            let t_toom = time(&mut |mem| {
                c_toom.fill(0);
                toom_4::square(&mut c_toom, &a, mem);
            });
            let t_ss = time(&mut |mem| {
                c_ss.fill(0);
                let _ = ss::add_signed_sqr_same_len(&mut c_ss, crate::Sign::Positive, &a, mem);
            });

            assert_eq!(&c_ss[..], &c_toom[..], "mismatch at n={n}");

            let (k, s) = crate::mul::ss::Params::selected_params(n, n);
            println!(
                "{:>10} {:>4} {:>8} {:>14.1} {:>12.1} {:>9.2}x",
                n,
                k,
                s,
                t_toom,
                t_ss,
                t_toom / t_ss
            );
        }
    }

    /// Time the portable basecase square against the x86-64 assembly one (BMI2 + ADX)
    /// at various word counts, to set `THRESHOLD_ADX_SQR_MIN_LEN` in `simple`. Run with:
    ///   cargo bench -p dashu-int --features tuning --bench tuning -- crossover_adx_sqr
    ///
    /// A core that was idle runs below its sustained clock for its first second, so
    /// the core is kept busy first and the best of nine batches is reported.
    #[cfg(all(
        target_arch = "x86_64",
        target_pointer_width = "64",
        not(any(force_bits = "16", force_bits = "32"))
    ))]
    fn crossover_adx_sqr() {
        use std::hint::black_box;
        use std::time::Instant;

        if !crate::arch::adx::has_xmm_kernels() {
            println!("BMI2, ADX and SSE2 are not available for the assembly square");
            return;
        }

        {
            let start = Instant::now();
            let mut acc = 0 as Word;
            while start.elapsed().as_secs_f64() < 2.0 {
                for k in 0..1000 as Word {
                    acc = acc
                        .wrapping_mul(6364136223846793005u64 as Word)
                        .wrapping_add(k);
                }
            }
            black_box(acc);
        }

        // Start at two words, the shortest operand the assembly square accepts, so
        // the table also shows the portable side of the 5-word threshold.
        let sizes: &[usize] = &[
            2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 16, 18, 20, 24, 28, 32, 40, 48, 64, 80, 96,
        ];
        println!("{:>6} {:>14} {:>14} {:>8}", "words", "portable ns", "assembly ns", "speedup");

        for &n in sizes {
            let a: Vec<Word> = (0..n)
                .map(|i| (i as Word + 1).wrapping_mul(0x9E3779B97F4A7C15u64 as Word))
                .collect();
            let mut b = vec![0 as Word; 2 * n];

            // The portable result is the reference the assembly path is checked against.
            crate::arch::generic::sqr::square(&mut b, &a);
            let portable_result = b.clone();

            // Times one square on each backend directly; the assembly kernel is
            // called through its `try_` entry, which reports that it ran.
            let mut time = |assembly: bool| -> f64 {
                b.fill(0);
                if assembly {
                    assert!(crate::arch::adx::try_square(&mut b, &a));
                } else {
                    crate::arch::generic::sqr::square(&mut b, &a);
                }
                let iters = (40_000 / (n * n)).max(200);
                let mut best = f64::MAX;
                for _ in 0..9 {
                    let start = Instant::now();
                    for _ in 0..iters {
                        b.fill(0);
                        if assembly {
                            assert!(crate::arch::adx::try_square(&mut b, &a));
                        } else {
                            crate::arch::generic::sqr::square(&mut b, &a);
                        }
                        black_box(b[0]);
                    }
                    best = best.min(start.elapsed().as_secs_f64() / iters as f64);
                }
                if assembly {
                    assert_eq!(
                        b[..],
                        portable_result[..],
                        "assembly differs from portable at n={n}"
                    );
                }
                best * 1e9
            };

            let portable = time(false);
            let assembly = time(true);
            let speedup = portable / assembly;
            println!("{n:>6} {portable:>14.1} {assembly:>14.1} {speedup:>7.2}x");
        }
    }

    pub(crate) fn run(name: &str) -> Result<(), String> {
        match name {
            "crossover_toom4_sqr" => crossover_toom4_sqr(),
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
            "crossover_fma_ntt_sqr" => crossover_fma_ntt_sqr(),
            #[cfg(all(
                feature = "std",
                not(any(
                    force_bits = "16",
                    force_bits = "32",
                    target_pointer_width = "16",
                    target_pointer_width = "32"
                )),
                not(all(
                    feature = "fma-ntt",
                    any(
                        target_feature = "fma",
                        all(target_arch = "aarch64", target_feature = "neon")
                    )
                ))
            ))]
            "crossover_ss_sqr" => crossover_ss_sqr(),
            #[cfg(all(
                target_arch = "x86_64",
                target_pointer_width = "64",
                not(any(force_bits = "16", force_bits = "32"))
            ))]
            "crossover_adx_sqr" => crossover_adx_sqr(),
            _ => return Err(format!("{name} is unavailable on this target or feature set")),
        }
        Ok(())
    }
}
