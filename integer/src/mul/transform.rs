//! The transform tier of the multiplication ladder: one dispatch position,
//! competing engines.
//!
//! Position in the ladder: `simple → karatsuba → toom3 → toom4 →
//! [this tier] → pieces`. Engines occupy the position per shape window,
//! measured end to end on the current machine and word width against what
//! the other engines do on the same shapes. Two engines compete today —
//! the integer NTT (`u64` lanes, Montgomery reduction, two or three Proth
//! primes) and the FMA-NTT (exact modular arithmetic on `f64` lanes over
//! two primes, feature `fma-ntt`, 64-bit words only); a future
//! instruction-based engine (a handwritten AVX-512 kernel, SVE, ...)
//! joins by adding a plan variant, a window predicate and execution /
//! budget / envelope arms in this one module. Nothing outside changes.
//!
//! The dispatcher and the budget chain both route through `candidate`, so
//! the two can never disagree about which engine owns a shape. The scratch
//! envelope (for callers that don't know the exact operand lengths)
//! re-derives reachability from the same thresholds; its FMA gate takes the
//! minimum across the engine's window thresholds, so tuning one threshold
//! up cannot strand a routed shape without budget.

#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
use super::ntt;
use super::{chunk_tail_budget, threshold};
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
/// The integer NTT selects its packing and prime count at execution time
/// from the operand lengths (a unit variant); the FMA-NTT plans are
/// computed by the window predicates and carried here so the dispatcher,
/// the budget chain and the executor read identical numbers.
#[derive(Clone, Copy, Debug)]
pub(crate) enum TransformPlan {
    /// The integer NTT — a full convolution below the chunking ratio, the
    /// chunked pipeline above it (the engine re-checks the ratio when it
    /// runs).
    IntegerNtt,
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
/// current thresholds: `Some(plan)` when a transform engine takes the
/// product, `None` when it falls through to the Toom-4x2 band, the ladder
/// or the piecewise path below.
///
/// The dispatcher and the budget chain ([`super::memory_chain_budget`])
/// must agree, so both call this one function. Selection order, each
/// window measured end to end against what the other engines do on the
/// same shapes (Apple M1, NEON, native codegen — the benchmark tables in
/// the library tests and `PERF.md` at the repository root):
///
/// 1. the chunked FMA-NTT for ratio >= 3 shapes from the short-side
///    threshold up, except the measured 4:1-5:1 hole above the Toom-4x2
///    band (see `fma_chunked_candidate`) — multiplication only;
/// 2. the chunked integer NTT for ratio >= 3 shapes from the asymmetry
///    floor (`THRESHOLD_NTT_ASYM_MIN_DEFAULT`) up — multiplication only;
/// 3. the balanced FMA-NTT (see `fma_balanced_candidate`; squares take
///    a dedicated utilization window measured in `sqr`'s tests);
/// 4. the balanced integer NTT for everything above its operation's
///    transform threshold that fits one transform — the ladder's
///    historical tail arm, hoisted into the tier so both engines live at
///    the position.
///
/// Squares are always balanced (ratio 1), so the two chunked arms
/// structurally reject them and only the two balanced arms decide.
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
    if let Some(plan) = fma_chunked_candidate(a, b) {
        return Some(TransformPlan::FmaChunked(plan));
    }
    if b >= threshold::ntt_asym_min()
        && a >= threshold::ntt_asym_ratio().saturating_mul(b)
        && ntt::fits(a, b)
    {
        return Some(TransformPlan::IntegerNtt);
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
    if let Some(plan) = fma_balanced_candidate(a, b, op) {
        return Some(TransformPlan::FmaBalanced(plan));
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
    if op == Op::Mul {
        if let Some(plan) = fma_three_prime_candidate(a, b) {
            return Some(TransformPlan::FmaBalanced(plan));
        }
    }
    // The integer NTT: each operation keeps its own transform threshold —
    // the squaring ladder's historical tail arm used `sqr`'s — so a tuned
    // threshold disengages the engine for its operation only.
    let ntt_threshold = match op {
        Op::Mul => threshold::ntt(),
        Op::Sqr => crate::sqr::threshold::ntt(),
    };
    if b > ntt_threshold && ntt::fits(a, b) {
        return Some(TransformPlan::IntegerNtt);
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
        TransformPlan::IntegerNtt => {
            if a.len() == b.len() {
                // the equal-length entry skips the chunked-shape check the
                // general entry would reject anyway (a square's ratio is 1)
                ntt::add_signed_mul_same_len(c, sign, a, b, memory)
            } else {
                ntt::add_signed_mul(c, sign, a, b, memory)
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
        TransformPlan::IntegerNtt => {
            crate::sqr::ntt::add_signed_sqr_same_len(out, Sign::Positive, a, memory)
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
        TransformPlan::IntegerNtt => {
            let layout = ntt::memory_requirement_up_to(a + b, b);
            if a >= threshold::ntt_asym_ratio().saturating_mul(b) && b >= threshold::ntt_asym_min()
            {
                // The chunked integer NTT's budget is expressed over the
                // full product and covers its internal chunk pipelines
                // and their tails.
                layout
            } else if b > threshold::ntt() {
                // The NTT keeps its pipeline alive while a chunk-loop tail
                // re-dispatches through the ladder (only reachable when
                // the asymmetry floor is tuned above the transform
                // threshold); the tail budget adds up.
                chunk_tail_budget(a, b, layout)
            } else {
                layout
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
    // The integer NTT: shapes above the transform threshold, plus chunked
    // shapes from the asymmetry floor up. The nested call bounds the
    // chunk-loop tails of the chunked pipeline; every shape inside it has
    // a total below twice its smaller side, so the chunked backends are
    // unreachable there.
    let asym_reachable = cap >= threshold::ntt_asym_min()
        && total_cap / (threshold::ntt_asym_ratio().saturating_add(1)) >= threshold::ntt_asym_min();
    if cap > threshold::ntt() || asym_reachable {
        let mut transform = ntt::memory_requirement_up_to(total_cap, cap);
        let chunked_cap = cap.min(total_cap / (ntt::CHUNKING_RATIO + 1));
        if chunked_cap > threshold::ntt() {
            transform = memory::add_layout(
                transform,
                super::memory_chain_budget_envelope_without_chunked(2 * chunked_cap, chunked_cap),
            );
        }
        best = memory::max_layout(best, transform);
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
        // gate takes the minimum across the four (the three-prime window's
        // plans are covered by the same envelope: its digit count at whole
        // words stays below the narrowest-digit bound the envelope sizes
        // for): tuning any one threshold up must not strand a routed shape
        // without budget.
        let fma_min = threshold::fma_ntt_mul()
            .min(threshold::fma_ntt_balanced())
            .min(crate::sqr::threshold::fma_ntt_sqr())
            .min(threshold::fma_ntt_three_prime());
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
    if !ntt::is_chunked(a, b) && !super::toom_4_2::in_band(a, b) {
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
    if ntt::is_chunked(a, b)
        && b >= threshold::fma_ntt_chunked()
        // Measured hole (Apple M1, NEON): 4:1-to-5:1 shapes with the short
        // side above the Toom-4x2 band lose ~16% to the integer NTT — its
        // per-shape 48-bit packing fits the same length in fewer
        // coefficients than the two-prime 43-bit digits, and the aligned
        // chunk split there leaves a tail large enough to pay the
        // Toom-4x2 band again. Every other measured combination (short
        // side 1000-8000 words, ratios 3, 4, 6, 10, 20) wins end to end.
        && !(b > threshold::ntt() && a >= 4 * b && a < 6 * b)
    {
        fma_ntt::plan_chunked(a, b)
    } else {
        None
    }
}

/// Window predicate of the three-prime whole-word pipeline, `a >= b`
/// words, for multiplications the two-prime planner has declined.
///
/// The three-prime engine runs the convolution over `P0*P1*P2 ~ 2^150`
/// with one whole 64-bit word per digit (`fma_ntt::plan_three_prime`), so
/// its coefficient count is far below the two-prime planner's — but the
/// third pipeline costs +50% transforms, which the measurements resolve
/// into a sharp rule (Apple M1, NEON, `crossover_fma_ntt_three_prime`):
///
/// * where the integer NTT's own parameter selection is forced onto three
///   pipelines at the *same* transform length (its `b_pack = 64`
///   candidate, chosen whenever the 48-bit packing would push the length
///   one doubling up), the `f64` engine runs the identical `(N, k)` shape
///   1.6-1.7x faster end to end — the window fires there (measured
///   -38% at 12300^2, -41% at 24600^2 and 26000^2, -42% at 49200^2
///   against the dispatch those shapes previously took);
/// * where the integer NTT keeps two pipelines, the same-length
///   comparison reverses (+10% at 12288^2), so the window must not fire.
///
/// The remaining guards keep the engine out of shapes that measured
/// worse: the plan's own 5/8 floor rejects sparse transforms, and the window
/// floor `THRESHOLD_FMA_NTT_THREE_PRIME_DEFAULT` sits just under the
/// two-prime capacity boundary where the measured wins begin.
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
fn fma_three_prime_candidate(a: usize, b: usize) -> Option<fma_ntt::Plan> {
    // Only where the two-prime planner declines; where it claims, its two
    // pipelines beat the third pipeline's cost (the 2/3-length step at
    // 32000^2 measured +3% for the three-prime engine, while the same
    // step above the two-prime capacity measured -7%: the planner's
    // decision is the boundary the measurements support).
    if fma_balanced_candidate(a, b, Op::Mul).is_some() {
        return None;
    }
    if ntt::is_chunked(a, b) || super::toom_4_2::in_band(a, b) {
        return None;
    }
    if b < threshold::fma_ntt_three_prime() || !ntt::fits(a, b) {
        return None;
    }
    let plan = fma_ntt::plan_three_prime(a, b, fma_ntt::Op::Mul)?;
    if !plan.utilized() {
        return None;
    }
    // Fire only where the integer NTT runs three-or-more pipelines on a
    // transform at least as long as ours: there the identical shape is
    // measurably ours to win, and the two-pipeline selections stay ahead.
    let (_, n_int, k_int) = ntt::select_params(a, b);
    if k_int < 3 || n_int < plan.len {
        return None;
    }
    Some(plan)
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
        assert!(fma_chunked_candidate(32000, 8000).is_none()); // 4:1 hole, +16%
        assert!(fma_chunked_candidate(44000, 8000).is_none()); // 5.5:1 hole
        assert!(fma_chunked_candidate(999, 300).is_none()); // below the threshold
        assert!(fma_ntt::plan_chunked(1000, 300).is_some());
        assert!(fma_ntt::plan_chunked(20_000, 2000).is_some());

        // The three-prime window: fires only where the two-prime planner
        // declines AND the integer NTT's own selection is forced onto
        // three pipelines at the same length — there the f64 engine runs
        // the identical (N, k) shape 1.6-1.7x faster (bench rows of
        // `crossover_fma_ntt_three_prime`).
        assert!(fma_three_prime_candidate(12300, 12300).is_some()); // -38%
        assert!(fma_three_prime_candidate(13000, 13000).is_some()); // -39%
        assert!(fma_three_prime_candidate(24600, 24600).is_some()); // -41%
        assert!(fma_three_prime_candidate(26000, 26000).is_some()); // -41%
        assert!(fma_three_prime_candidate(49200, 49200).is_some()); // -42%
                                                                    // The two-prime engine still claims these (they measured wins of
                                                                    // only -7..-18%, and overriding it measured up to +3% worse at
                                                                    // the 2/3-length step, 32000^2): the window stays shut.
        assert!(fma_three_prime_candidate(13700, 13700).is_none());
        assert!(fma_three_prime_candidate(16000, 16000).is_none());
        assert!(fma_three_prime_candidate(16384, 16384).is_none());
        assert!(fma_three_prime_candidate(30000, 30000).is_none());
        assert!(fma_three_prime_candidate(32000, 32000).is_none());
        assert!(fma_three_prime_candidate(32768, 32768).is_none());
        assert!(fma_three_prime_candidate(56000, 56000).is_none());
        assert!(fma_three_prime_candidate(64000, 64000).is_none());
        assert!(fma_three_prime_candidate(65536, 65536).is_none());
        // The integer NTT keeps two pipelines here (same length, fewer
        // pipelines wins): +10% at 12288^2, +6% at 24576^2, ties at
        // 11500^2/12000^2.
        assert!(fma_three_prime_candidate(11500, 11500).is_none());
        assert!(fma_three_prime_candidate(12000, 12000).is_none());
        assert!(fma_three_prime_candidate(12288, 12288).is_none());
        assert!(fma_three_prime_candidate(22000, 22000).is_none());
        assert!(fma_three_prime_candidate(24576, 24576).is_none());
        // Sparse three-prime transforms (utilization below the 5/8 floor):
        // 32800^2 and 65600^2 fill 50% of their lengths.
        assert!(fma_three_prime_candidate(32800, 32800).is_none());
        assert!(fma_three_prime_candidate(65600, 65600).is_none());
        // 45000^2 passes the 5/8 floor (69%) but the integer NTT selects
        // two pipelines there (48-bit packing, len 131072).
        assert!(fma_three_prime_candidate(45000, 45000).is_none());
        // Squares never take this window (its sqr table is not calibrated);
        // the 13000^2 square passes the two-prime squaring window instead
        // (its 7/10 floor is per-operation and admits what multiplication's
        // 13/16 mixed floor declines).
        assert!(fma_ntt::plan_three_prime(13000, 13000, fma_ntt::Op::Sqr).is_some());
        assert!(candidate(13000, 13000, Op::Sqr).is_some());
    }

    /// The full tier routes each shape to the engine its windows claim:
    /// FMA where measured faster, the integer NTT for its retained
    /// regimes (the measured 4:1-5:1 hole, and balanced shapes above the
    /// transform threshold whose transforms fill too little of a length
    /// to win), and nothing below all windows (the ladder keeps those).
    #[test]
    fn test_tier_routing() {
        // Measured FMA chunked win.
        assert!(matches!(candidate(48000, 8000, Op::Mul), Some(TransformPlan::FmaChunked(_))));
        // Measured FMA balanced win.
        assert!(matches!(candidate(2800, 2800, Op::Mul), Some(TransformPlan::FmaBalanced(_))));
        // The 4:1 hole returns to the integer chunked NTT.
        assert!(matches!(candidate(32000, 8000, Op::Mul), Some(TransformPlan::IntegerNtt)));
        // 6000 words: 69% mixed utilization, under the 13/16 mixed
        // floor — the integer NTT's ladder tail keeps it.
        assert!(matches!(candidate(6000, 6000, Op::Mul), Some(TransformPlan::IntegerNtt)));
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
