//! The transform tier of the multiplication ladder: one dispatch position,
//! interchangeable engines.
//!
//! Position in the ladder: `simple → karatsuba → toom3 → toom4 →
//! [this tier]`. The engines are substitutes, not complements: exactly one
//! owns the tier on a given target, chosen by availability — the FMA-NTT
//! (exact modular arithmetic on `f64` lanes over two to eight primes, feature
//! `fma-ntt`, 64-bit words with a fused multiply-add) where it is
//! available, the portable SS FFT (negacyclic convolution over
//! `Z/(2^N+1)`, word-width agnostic) everywhere else. The target's engine
//! decides every shape through its own windows, and what they reject falls
//! through to the Toom-4x2 band or the ladder: no engine ever fills
//! another's shapes. A future engine (an IFMA backend, a handwritten
//! AVX-512 kernel, SVE, ...) joins the same way: an availability cfg, a
//! plan variant, a window predicate and execution / budget / envelope arms
//! in this one module. Nothing outside changes.
//!
//! The dispatcher and the budget chain both route through `candidate`, so
//! the two can never disagree about which engine owns a shape. The scratch
//! envelope (for callers that don't know the exact operand lengths)
//! re-derives reachability from the same thresholds; its FMA gate takes the
//! minimum across the engine's window thresholds, so tuning one threshold
//! up cannot strand a routed shape without budget.

// On the FMA-NTT's targets (as on 16-bit words) `ss` is the stub of a
// compiled-out engine and `threshold::ss` reads `usize::MAX`: the SS arms
// below exist there, but no shape ever reaches them.
use super::{ss, threshold};
use crate::arch::word::{SignedWord, Word};
use crate::{
    memory::{self, Memory},
    Sign,
};
use alloc::alloc::Layout;

/// From this ratio of the operand lengths up, the long operand is multiplied
/// in chunks of twice the short one's length against the short operand's
/// prepared spectrum, instead of in one transform.
pub(crate) const CHUNKING_RATIO: usize = 3;

/// Whether the transform tier processes the long operand (`a_len` words) in
/// chunks, re-dispatching the tail, rather than in a single transform.
#[inline]
pub(crate) fn is_chunked(a_len: usize, b_len: usize) -> bool {
    a_len >= CHUNKING_RATIO * b_len
}

/// What the caller wants computed at the transform tier. Free of the FMA
/// engine's feature gates so both operations route through the tier with
/// or without the backend.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Op {
    /// `c += sign * a * b`
    Mul,
    /// `out = a * a`, `out` pre-zeroed
    Sqr,
}

/// Which engine takes a shape, and the parameters it will run with.
///
/// The FMA-NTT plans are computed by the window predicates and carried
/// here so the dispatcher, the budget chain and the executor read
/// identical numbers; the SS FFT selects its parameters at execution time
/// from the operand lengths (unit variants). Only the target's engine is
/// ever planned (the engines are substitutes).
#[derive(Clone, Copy, Debug)]
pub(crate) enum TransformPlan {
    /// The SS FFT in one transform.
    Ss,
    /// The SS chunked pipeline for heavily unbalanced products (the short
    /// operand's spectrum is prepared once and shared by the chunks).
    SsChunked,
    /// The FMA-NTT, in one convolution or chunked.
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
    Fma(super::fma_ntt::FmaPlan),
}

/// Dispatch condition of the transform tier for `a >= b` words under the
/// current thresholds: `Some(plan)` when the target's engine takes the
/// product, `None` when it falls through to the Toom-4x2 band or the
/// ladder.
///
/// The dispatcher and the budget chain ([`super::memory_chain_budget`])
/// must agree, so both call this one function. The engines are
/// substitutes: on a target with the FMA-NTT available, its measured
/// shape windows decide (Apple M1, NEON, native codegen — the benchmark
/// tables in the library tests, runnable via the `#[ignore]`d crossover
/// tests); without it, the SS FFT takes every shape above its own
/// threshold.
pub(crate) fn candidate(a: usize, b: usize, op: Op) -> Option<TransformPlan> {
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
    if let Some(plan) = super::fma_ntt::candidate(a, b, op) {
        return Some(TransformPlan::Fma(plan));
    }
    // The SS FFT, the portable engine: every shape above its threshold
    // (its planner admits any operand length), chunking the long operand of
    // a product past the chunking ratio. The shape windows are a plain
    // threshold — calibrated against the Toom-4 ladder by the
    // `crossover_ss`/`crossover_ss_sqr` benches. (A no-op branch on the
    // FMA-NTT's targets, where the threshold is `usize::MAX`.)
    if b >= threshold::ss() {
        let chunked = op == Op::Mul && is_chunked(a, b);
        return Some(if chunked {
            TransformPlan::SsChunked
        } else {
            TransformPlan::Ss
        });
    }
    None
}

/// Execute a planned product: `c += sign * a * b` with `a >= b`.
#[must_use]
pub(crate) fn execute(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    plan: &TransformPlan,
    memory: &mut Memory,
) -> SignedWord {
    match plan {
        TransformPlan::Ss => ss::add_signed_mul(c, sign, a, b, memory),
        TransformPlan::SsChunked => ss::add_signed_mul_chunked(c, sign, a, b, memory),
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
        TransformPlan::Fma(plan) => plan.execute(c, sign, a, b, memory),
    }
}

/// Execute a planned square: `out = a * a` with `out` filled with zeros.
///
/// [`execute`]'s twin for the squaring operation; the plan comes from
/// [`candidate`] with [`Op::Sqr`], which never yields the chunked pipeline.
#[must_use]
pub(crate) fn execute_sqr(
    out: &mut [Word],
    a: &[Word],
    plan: &TransformPlan,
    memory: &mut Memory,
) -> SignedWord {
    match plan {
        TransformPlan::Ss => {
            crate::sqr::ss::add_signed_sqr_same_len(out, Sign::Positive, a, memory)
        }
        TransformPlan::SsChunked => {
            unreachable!("squares are never routed to the chunked engine")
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
        TransformPlan::Fma(plan) => plan.execute_sqr(out, a, memory),
    }
}

/// Exact scratch budget of a planned shape under `op`; engine-for-engine
/// the twin of [`execute`] and [`execute_sqr`]. A square reserves one
/// spectrum where a product reserves two, so the two operations are not
/// priced alike.
pub(crate) fn memory_requirement(plan: &TransformPlan, a: usize, b: usize, op: Op) -> Layout {
    match plan {
        TransformPlan::Ss => match op {
            Op::Mul => ss::memory_requirement_exact(a, b),
            Op::Sqr => ss::memory_requirement_sqr(a),
        },
        TransformPlan::SsChunked => ss::memory_requirement_chunked(a, b),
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
        TransformPlan::Fma(plan) => plan.memory_requirement(a, b),
    }
}

/// Scratch envelope dominating the transform-tier budgets over every
/// product shape with total length `<= total_cap` and smaller side `<=
/// smaller_cap`.
///
/// Full chunks release their spectra before the tail. The caller bounds
/// all tail shapes under the original caps.
pub(crate) fn envelope(total_cap: usize, smaller_cap: usize) -> Layout {
    let cap = smaller_cap.min(total_cap / 2);
    let mut best = memory::zero_layout();

    if cap >= threshold::ss() {
        best = ss::memory_requirement_up_to(total_cap, Op::Mul);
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
        best = memory::max_layout(best, super::fma_ntt::envelope(total_cap, cap));
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Where the SS FFT is the tier's engine it takes every shape from its
    /// threshold up — balanced ones in one transform, the long operand of a
    /// heavily unbalanced product in chunks — and leaves the rest to the
    /// Toom-4x2 band and the ladder. (On the FMA-NTT's targets the engine
    /// is compiled out and the threshold reads `usize::MAX`;
    /// `fma_ntt::select::tests::test_tier_routing` covers those.)
    #[test]
    fn test_ss_tier_routing() {
        let t = threshold::ss();
        if t == usize::MAX {
            // tuned off altogether
            return;
        }
        assert!(matches!(candidate(t, t, Op::Mul), Some(TransformPlan::Ss)));
        assert!(matches!(candidate(t + 1, t, Op::Mul), Some(TransformPlan::Ss)));
        assert!(matches!(candidate(3 * t, t, Op::Mul), Some(TransformPlan::SsChunked)));
        assert!(matches!(candidate(7 * t + 1, t, Op::Mul), Some(TransformPlan::SsChunked)));
        assert!(candidate(t - 1, t - 1, Op::Mul).is_none());
        assert!(candidate(10 * t, t - 1, Op::Mul).is_none());
        assert!(matches!(candidate(t, t, Op::Sqr), Some(TransformPlan::Ss)));
        // a square is never chunked, whatever lengths it is asked about
        assert!(matches!(candidate(3 * t, t, Op::Sqr), Some(TransformPlan::Ss)));
        assert!(candidate(t - 1, t - 1, Op::Sqr).is_none());
    }

    /// Whatever engine a shape goes to, a square never takes a chunked
    /// pipeline, and nothing below the engine's window is claimed.
    #[test]
    fn test_squares_are_never_chunked() {
        // (On the FMA-NTT's targets the SS threshold reads `usize::MAX`.)
        let t = threshold::ss().clamp(16, 1 << 16);
        for &(a, b) in &[(t, t), (3 * t, t), (7 * t + 1, t), (10 * t, t - 1)] {
            assert!(
                !matches!(candidate(a, b, Op::Sqr), Some(TransformPlan::SsChunked)),
                "square of shape ({a}, {b})"
            );
        }
        assert!(candidate(2, 2, Op::Mul).is_none());
        assert!(candidate(600, 200, Op::Mul).is_none());
        assert!(candidate(2, 2, Op::Sqr).is_none());
    }

    /// A plan is budgeted by the engine that runs it, under the operation it
    /// was planned for: a square reserves one spectrum where a product
    /// reserves two.
    #[test]
    fn test_plan_budgets_follow_the_engines() {
        let t = threshold::ss();
        if t == usize::MAX {
            return;
        }
        let product = memory_requirement(&TransformPlan::Ss, t, t, Op::Mul);
        assert_eq!(product.size(), ss::memory_requirement_exact(t, t).size());
        let square = memory_requirement(&TransformPlan::Ss, t, t, Op::Sqr);
        assert_eq!(square.size(), ss::memory_requirement_sqr(t).size());
        assert!(square.size() < product.size(), "a square reserves one spectrum");
        let chunked = memory_requirement(&TransformPlan::SsChunked, 3 * t, t, Op::Mul);
        assert_eq!(chunked.size(), ss::memory_requirement_chunked(3 * t, t).size());
    }
}
