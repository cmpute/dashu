//! The transform tier of the multiplication ladder: one dispatch position,
//! interchangeable engines.
//!
//! Position in the ladder: `simple → karatsuba → toom3 → toom4 →
//! [this tier]`. The engines are substitutes, not complements: exactly one
//! owns the tier on a given target, chosen by availability — the FMA-NTT
//! (exact modular arithmetic on `f64` lanes over two primes, feature
//! `fma-ntt`, 64-bit words with a fused multiply-add) where it is
//! available, the portable SS FFT (negacyclic convolution over
//! `Z/(2^N+1)`, word-width agnostic) everywhere else. A future engine (an
//! IFMA backend, a handwritten AVX-512 kernel, SVE, ...) joins the same
//! way: an availability cfg, a plan variant, a window predicate and
//! execution / budget / envelope arms in this one module. Nothing outside
//! changes, and no engine ever fills another's shapes.
//!
//! The dispatcher and the budget chain both route through `candidate`, so
//! the two can never disagree about which engine owns a shape. The scratch
//! envelope (for callers that don't know the exact operand lengths)
//! re-derives reachability from the same thresholds; its FMA gate takes the
//! minimum across the engine's window thresholds, so tuning one threshold
//! up cannot strand a routed shape without budget.

#[cfg(not(all(
    feature = "fma-ntt",
    any(
        target_feature = "fma",
        all(target_arch = "aarch64", target_feature = "neon")
    )
)))]
use super::ss;
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
use super::threshold;
use crate::arch::word::{SignedWord, Word};
use crate::{
    memory::{self, Memory},
    Sign,
};
use alloc::alloc::Layout;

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
use super::fma_ntt;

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
/// from the operand lengths (unit variants). Only one engine's variants
/// exist per target (the engines are substitutes).
#[derive(Clone, Copy, Debug)]
pub(crate) enum TransformPlan {
    #[cfg(all(
        not(any(force_bits = "16", target_pointer_width = "16")),
        not(all(
            feature = "fma-ntt",
            any(
                target_feature = "fma",
                all(target_arch = "aarch64", target_feature = "neon")
            )
        ))
    ))]
    /// The SS FFT in one transform.
    Ss,
    #[cfg(all(
        not(any(force_bits = "16", target_pointer_width = "16")),
        not(all(
            feature = "fma-ntt",
            any(
                target_feature = "fma",
                all(target_arch = "aarch64", target_feature = "neon")
            )
        ))
    ))]
    /// The SS chunked pipeline for heavily unbalanced shapes (the short
    /// operand's spectrum is prepared once and shared by the chunks).
    SsChunked,
    /// The FMA-NTT as a single convolution.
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
    FmaBalanced(fma_ntt::Plan),
    /// The FMA-NTT chunked pipeline for heavily unbalanced shapes.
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
    FmaChunked(fma_ntt::ChunkedPlan),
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
/// threshold. Squares are always balanced (ratio 1), so the chunked arms
/// structurally reject them and only the balanced arms decide.
pub(crate) fn candidate(a: usize, b: usize, op: Op) -> Option<TransformPlan> {
    #[cfg(not(all(
        feature = "fma-ntt",
        any(
            target_feature = "fma",
            all(target_arch = "aarch64", target_feature = "neon")
        )
    )))]
    let _ = op;
    // the op only steers the FMA engine's windows; on a target whose tier
    // is the SS engine it is unused. On 16-bit words the whole body is
    // compiled out (both engines require at least 32-bit words).
    #[cfg(any(
        force_bits = "16",
        force_bits = "32",
        target_pointer_width = "16",
        target_pointer_width = "32"
    ))]
    let _ = (a, b, op);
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
        if let Some(plan) = fma_chunked_candidate(a, b) {
            return Some(TransformPlan::FmaChunked(plan));
        }
        if let Some(plan) = fma_balanced_candidate(a, b, op) {
            return Some(TransformPlan::FmaBalanced(plan));
        }
    }
    // The SS FFT, the portable engine: it takes every shape above its
    // threshold (its planner admits any operand length), chunking the long
    // operand past the chunking ratio. The shape windows are a plain
    // threshold — calibrated against the Toom-4 ladder by the
    // `crossover_ss`/`crossover_ss_sqr` benches.
    #[cfg(not(all(
        feature = "fma-ntt",
        any(
            target_feature = "fma",
            all(target_arch = "aarch64", target_feature = "neon")
        )
    )))]
    if b >= threshold::ss() {
        return Some(if is_chunked(a, b) {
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
        #[cfg(all(
            not(any(force_bits = "16", target_pointer_width = "16")),
            not(all(
                feature = "fma-ntt",
                any(
                    target_feature = "fma",
                    all(target_arch = "aarch64", target_feature = "neon")
                )
            ))
        ))]
        TransformPlan::Ss => ss::add_signed_mul(c, sign, a, b, memory),
        #[cfg(all(
            not(any(force_bits = "16", target_pointer_width = "16")),
            not(all(
                feature = "fma-ntt",
                any(
                    target_feature = "fma",
                    all(target_arch = "aarch64", target_feature = "neon")
                )
            ))
        ))]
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
        TransformPlan::FmaBalanced(plan) => {
            fma_ntt::add_signed_product(c, sign, a, b, plan, memory)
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
        TransformPlan::FmaChunked(plan) => {
            fma_ntt::add_signed_product_chunked(c, sign, a, b, plan, memory)
        }
    }
}

/// Execute a planned square: `out = a * a` with `out` filled with zeros.
///
/// [`execute`]'s twin for the squaring operation; the plan comes from
/// [`candidate`] with [`Op::Sqr`], which only the balanced arms can claim
/// (a square's ratio is 1).
#[must_use]
pub(crate) fn execute_sqr(
    out: &mut [Word],
    a: &[Word],
    plan: &TransformPlan,
    memory: &mut Memory,
) -> SignedWord {
    match plan {
        #[cfg(all(
            not(any(force_bits = "16", target_pointer_width = "16")),
            not(all(
                feature = "fma-ntt",
                any(
                    target_feature = "fma",
                    all(target_arch = "aarch64", target_feature = "neon")
                )
            ))
        ))]
        TransformPlan::Ss => {
            crate::sqr::ss::add_signed_sqr_same_len(out, Sign::Positive, a, memory)
        }
        // A square's ratio is 1: the chunked engine's window (ratio >= 3)
        // never claims one.
        #[cfg(all(
            not(any(force_bits = "16", target_pointer_width = "16")),
            not(all(
                feature = "fma-ntt",
                any(
                    target_feature = "fma",
                    all(target_arch = "aarch64", target_feature = "neon")
                )
            ))
        ))]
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
        TransformPlan::FmaBalanced(plan) => fma_ntt::square_into_zeroed(out, a, plan, memory),
        // A square's ratio is 1: the chunked engine's window (ratio >= 3)
        // never claims one.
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
        TransformPlan::FmaChunked(_) => {
            unreachable!("squares are never routed to the chunked engine")
        }
    }
}

/// Exact scratch budget of a planned product shape; engine-for-engine the
/// twin of [`execute`].
pub(crate) fn memory_requirement(plan: &TransformPlan, a: usize, b: usize) -> Layout {
    match plan {
        #[cfg(all(
            not(any(force_bits = "16", target_pointer_width = "16")),
            not(all(
                feature = "fma-ntt",
                any(
                    target_feature = "fma",
                    all(target_arch = "aarch64", target_feature = "neon")
                )
            ))
        ))]
        TransformPlan::Ss => ss::memory_requirement_exact(a, b),
        #[cfg(all(
            not(any(force_bits = "16", target_pointer_width = "16")),
            not(all(
                feature = "fma-ntt",
                any(
                    target_feature = "fma",
                    all(target_arch = "aarch64", target_feature = "neon")
                )
            ))
        ))]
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
        TransformPlan::FmaBalanced(plan) => fma_ntt::memory_requirement_plan(plan, a + b),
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
        TransformPlan::FmaChunked(plan) => fma_ntt::memory_requirement_chunked_plan(plan, a, b),
    }
}

/// Scratch envelope dominating the transform-tier budgets over every
/// shape with total length `<= total_cap` and smaller side `<=
/// smaller_cap`.
///
/// `include_chunked_fma = false` suppresses the chunked FMA arm: the
/// chunked FMA envelope's own tail bound needs a chunk-free level, and
/// every shape bounded by the integer NTT's nested chunk call sits below
/// the 2:1 ratio where no chunked backend is reachable, so suppressing
/// there is exact rather than approximate.
pub(crate) fn envelope(total_cap: usize, smaller_cap: usize, include_chunked_fma: bool) -> Layout {
    // The flag only gates the FMA chunked arm; without the engine there
    // is nothing to gate.
    let _ = include_chunked_fma;
    let cap = smaller_cap.min(total_cap / 2);
    let mut best = memory::zero_layout();
    #[cfg(not(all(
        feature = "fma-ntt",
        any(
            target_feature = "fma",
            all(target_arch = "aarch64", target_feature = "neon")
        )
    )))]
    {
        // The SS FFT: every shape above its threshold — balanced shapes in
        // one transform, chunked shapes with the short operand's spectrum
        // kept prepared while the chunk pipelines and the final tail
        // re-dispatch run, so the chunked bound adds the envelope of the
        // tail shapes (every shape inside that envelope has a total below
        // twice its smaller side, where no chunked backend is reachable).
        if cap >= threshold::ss() {
            let mut transform = ss::memory_requirement_up_to(total_cap);
            let chunked_cap = cap.min(total_cap / (CHUNKING_RATIO + 1));
            if chunked_cap > threshold::ss() {
                transform = memory::add_layout(
                    transform,
                    super::memory_chain_budget_envelope_without_chunked(
                        2 * chunked_cap,
                        chunked_cap,
                    ),
                );
            }
            best = memory::max_layout(best, transform);
        }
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
        // Any balanced shape within the caps whose smaller side reaches
        // the lowest (runtime-tunable) FMA-NTT threshold — the band,
        // balanced/low-utilization and squaring windows each carry one —
        // can be routed to the backend, including the chunk-loop tails
        // re-dispatched by the other wrappers. Its budget bound is
        // monotone in the total cap, so it dominates every such outcome;
        // below the lowest threshold no window can claim a shape, so the
        // gate takes the minimum across the three: tuning any one
        // threshold up must not strand a routed shape without budget.
        let fma_min = threshold::fma_ntt_mul()
            .min(threshold::fma_ntt_balanced())
            .min(crate::sqr::threshold::fma_ntt_sqr());
        if cap >= fma_min {
            best = memory::max_layout(best, fma_ntt::memory_requirement_envelope(total_cap));
        }
        // Chunked shapes are top-level-only and chain-budgeted, but
        // division and GCD recursions can reach them through envelopes
        // too.
        if include_chunked_fma && cap >= threshold::fma_ntt_chunked() {
            best = memory::max_layout(best, fma_ntt::memory_requirement_chunked_envelope(cap));
        }
    }
    best
}

/// Window predicate of the balanced FMA-NTT engine, `a >= b` words, under
/// the current thresholds: `Some(plan)` when the engine takes the product
/// in a single convolution.
///
/// The shape windows, measured on Apple M1 (NEON, native codegen), are:
/// * a moderately-filled transform (at least 5/8 significant coefficients)
///   wins from `THRESHOLD_FMA_NTT_MUL_DEFAULT` above the Toom-4x2 band
///   (2.5:1 to just under 3:1, facing the slow chunked Toom-4) and from
///   `THRESHOLD_FMA_NTT_BALANCED_DEFAULT` for balanced and slightly
///   unbalanced shapes facing the full ladder (15-40% wins);
/// * above the band even a low-utilization transform wins once the smaller
///   operand reaches `THRESHOLD_FMA_NTT_BALANCED_DEFAULT`: the chunked
///   Toom-4 fallback grows with the long operand while the FMA cost stays
///   flat between length cliffs (11-37% wins).
///
/// Shapes inside the Toom-4x2 band stay on that kernel, and everything the
/// windows reject measured slower than the default dispatch (down to 2.5x
/// right after a transform-length doubling).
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
fn fma_balanced_candidate(a: usize, b: usize, op: Op) -> Option<fma_ntt::Plan> {
    if !is_chunked(a, b) && !super::toom_4_2::in_band(a, b) {
        let plan = fma_ntt::plan(
            a,
            b,
            match op {
                Op::Mul => fma_ntt::Op::Mul,
                Op::Sqr => fma_ntt::Op::Sqr,
            },
        )?;
        let fits = match op {
            // Squares (ratio 1, never in the Toom-4x2 band): only the
            // utilization window decides, measured in `sqr`'s crossover
            // against the Toom-4/NTT tiers. The window is tighter than
            // multiplication's (5/8) and kept its 7/10 floor when mixed
            // radix raised the utilizations: every admitted shape
            // measured faster, while the just-below-cliff shapes it
            // keeps out measured up to 20% slower on the ladder.
            Op::Sqr => b >= crate::sqr::threshold::fma_ntt_sqr() && plan.heavily_utilized(),
            Op::Mul => {
                let above_band = a * 2 > b * 5;
                if plan.utilized() {
                    b >= if above_band {
                        threshold::fma_ntt_mul()
                    } else {
                        threshold::fma_ntt_balanced()
                    }
                } else {
                    above_band && b >= threshold::fma_ntt_balanced()
                }
            }
        };
        if fits {
            return Some(plan);
        }
    }
    None
}

/// Window predicate of the chunked FMA-NTT pipeline for `a >= b` words
/// under the current thresholds, mirroring [`fma_balanced_candidate`] for
/// the heavily unbalanced shapes (ratio >= 3).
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
fn fma_chunked_candidate(a: usize, b: usize) -> Option<fma_ntt::ChunkedPlan> {
    if is_chunked(a, b) && b >= threshold::fma_ntt_chunked() {
        fma_ntt::plan_chunked(a, b)
    } else {
        None
    }
}

#[cfg(all(
    test,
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
mod fma_window_tests {
    use super::*;

    /// The shape windows of the two FMA-NTT engine predicates, at the
    /// default thresholds. Each case mirrors a row of the M1 benchmark
    /// tables (see `crossover_fma_ntt`): routed shapes measured faster
    /// than the default dispatch, rejected shapes slower. Env-var forcing
    /// is exercised in `tests/tuning.rs` (env vars are process-global).
    #[test]
    fn test_fma_ntt_candidate_windows() {
        // Balanced shapes with a moderately-filled transform, from the
        // balanced threshold up.
        assert!(fma_balanced_candidate(2800, 2800, Op::Mul).is_some());
        assert!(fma_balanced_candidate(2048, 2048, Op::Mul).is_some());
        assert!(fma_balanced_candidate(1400, 1400, Op::Mul).is_some());
        // Balanced below the balanced threshold or below the utilization
        // floor: the ladder is faster there.
        assert!(fma_balanced_candidate(1024, 1024, Op::Mul).is_none());
        assert!(fma_balanced_candidate(512, 512, Op::Mul).is_none());
        assert!(fma_balanced_candidate(2, 2, Op::Mul).is_none());
        // The len-doubling cliffs persist for mixed lengths at lower
        // utilization (the radix-3 stage costs two multiplies per triad,
        // so mixed lens need 13/16): 1700 words (80% at len 6144) and
        // 2896 words (70% at len 12288) stay below it, on the ladder.
        assert!(fma_balanced_candidate(1700, 1700, Op::Mul).is_none());
        assert!(fma_balanced_candidate(2896, 2896, Op::Mul).is_none());
        // Above the Toom-4x2 band: moderately-filled transforms from the
        // band threshold up, and low-utilization transforms from the
        // balanced threshold up (the chunked Toom-4 fallback grows with the
        // long operand while the FMA cost stays flat between cliffs).
        assert!(fma_balanced_candidate(2099, 700, Op::Mul).is_some());
        assert!(fma_balanced_candidate(2999, 1000, Op::Mul).is_some());
        assert!(fma_balanced_candidate(4197, 1400, Op::Mul).is_some());
        assert!(fma_balanced_candidate(5399, 1800, Op::Mul).is_some());
        assert!(fma_balanced_candidate(4799, 1600, Op::Mul).is_some());
        assert!(fma_balanced_candidate(5249, 1750, Op::Mul).is_some());
        // 2549x850 (just under 3:1): 80% mixed utilization sits under
        // the 13/16 mixed floor — the chunked Toom-4 tier keeps it.
        assert!(fma_balanced_candidate(2549, 850, Op::Mul).is_none());
        // The chunked shapes and the Toom-4x2 band never route to the
        // balanced predicate.
        assert!(fma_balanced_candidate(6000, 1000, Op::Mul).is_none()); // 6:1, chunked
        assert!(fma_balanced_candidate(1500, 700, Op::Mul).is_none()); // 2.14:1, in band

        // The squaring window: from its dedicated threshold up, with the
        // tighter 7/10 utilization floor (see the Op::Sqr arm above).
        // 1400 words: 99%-full pure len-4096 transform; 1300 words sits
        // below the threshold; 1900 words fills 90% of the mixed len 6144
        // and 2048 words 97% of the same length (pre mixed radix they were
        // 67% and 73% of the pure 8192-point window, and 1900 stayed below
        // the floor).
        assert!(fma_balanced_candidate(1400, 1400, Op::Sqr).is_some());
        assert!(fma_balanced_candidate(1300, 1300, Op::Sqr).is_none());
        assert!(fma_balanced_candidate(1900, 1900, Op::Sqr).is_some());
        assert!(fma_balanced_candidate(2048, 2048, Op::Sqr).is_some());
        // Plans exist for all of these; only the windows gate the routing.
        assert!(fma_ntt::plan(2, 2, fma_ntt::Op::Mul).is_some());
        assert!(fma_ntt::plan(2896, 2896, fma_ntt::Op::Mul).is_some());

        // The chunked window: measured rows of the chunked benchmark
        // (adaptive plans, best of 5 vs the default dispatch) from the
        // short-side threshold up, except the measured 4:1-5:1 hole above
        // the Toom-4x2 band (the integer NTT's 48-bit packing wins there).
        assert!(fma_chunked_candidate(3000, 1000).is_some()); // -29%
        assert!(fma_chunked_candidate(6000, 2000).is_some()); // -51%
        assert!(fma_chunked_candidate(12000, 4000).is_some()); // -57%
        assert!(fma_chunked_candidate(24000, 8000).is_some()); // -31% (3:1 kept)
        assert!(fma_chunked_candidate(4000, 1000).is_some()); // 4:1, -30%
        assert!(fma_chunked_candidate(16000, 4000).is_some()); // 4:1, -50%
        assert!(fma_chunked_candidate(48000, 8000).is_some()); // 6:1, -9%
        assert!(fma_chunked_candidate(160000, 8000).is_some()); // 20:1, -25%
        assert!(fma_chunked_candidate(32000, 8000).is_some()); // 4:1
        assert!(fma_chunked_candidate(44000, 8000).is_some()); // 5.5:1
        assert!(fma_chunked_candidate(999, 300).is_none()); // below the threshold
        assert!(fma_ntt::plan_chunked(1000, 300).is_some());
        assert!(fma_ntt::plan_chunked(20_000, 2000).is_some());
    }

    /// The full tier routes each shape to the engine its windows claim:
    /// FMA inside its measured windows, and nothing below them (the
    /// ladder keeps the rejected shapes — the engines are substitutes,
    /// so there is no second transform engine to fall back to).
    #[test]
    fn test_tier_routing() {
        // Measured FMA chunked win.
        assert!(matches!(candidate(48000, 8000, Op::Mul), Some(TransformPlan::FmaChunked(_))));
        // Measured FMA balanced win.
        assert!(matches!(candidate(2800, 2800, Op::Mul), Some(TransformPlan::FmaBalanced(_))));
        // 6000 words: 69% mixed utilization, under the 13/16 mixed
        // floor — the ladder keeps it (the engines are substitutes, so a
        // shape the target's engine rejects falls through to the ladder,
        // never to another transform engine).
        assert!(candidate(6000, 6000, Op::Mul).is_none());
        // Squares route through the same two balanced arms: the FMA
        // engine inside its measured window (1400 words, 99%-full pure
        // len-4096 transform; 6000 words fills 73% of the mixed
        // len 24576 and the sqr crossover measured it ahead of its
        // ladder replacement).
        assert!(matches!(candidate(1400, 1400, Op::Sqr), Some(TransformPlan::FmaBalanced(_))));
        assert!(matches!(candidate(6000, 6000, Op::Sqr), Some(TransformPlan::FmaBalanced(_))));
        assert!(matches!(candidate(2048, 2048, Op::Sqr), Some(TransformPlan::FmaBalanced(_))));
        // 1900 words: 90% mixed utilization, above the sqr threshold —
        // routes to the FMA engine now (the Toom ladder kept it at 67%
        // before mixed radix raised the utilization over the 7/10 floor).
        assert!(matches!(candidate(1900, 1900, Op::Sqr), Some(TransformPlan::FmaBalanced(_))));
        // Below every engine's window: the ladder keeps the shape.
        assert!(candidate(2000, 500, Op::Mul).is_none());
        assert!(candidate(3000, 800, Op::Mul).is_none());
        assert!(candidate(2, 2, Op::Mul).is_none());
        assert!(candidate(2000, 500, Op::Sqr).is_none());
    }
}
