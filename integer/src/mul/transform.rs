//! The transform tier of the multiplication ladder: one dispatch position,
//! interchangeable engines.
//!
//! Position in the ladder: `simple → karatsuba → toom3 → toom4 →
//! [this tier]`. The engines are substitutes, not complements: exactly one
//! owns the tier on a given target, chosen by availability — the FMA-NTT
//! (exact modular arithmetic on `f64` lanes over two primes, feature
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
    if let Some(plan) = fma::candidate(a, b, op) {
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
/// `include_chunked_fma = false` suppresses the chunked FMA arm: the
/// chunked FMA envelope's own tail bound needs a chunk-free level, and
/// every shape bounded by the SS chunked pipeline's tail call sits below
/// the 2:1 ratio where no chunked backend is reachable, so suppressing
/// there is exact rather than approximate.
pub(crate) fn envelope(total_cap: usize, smaller_cap: usize, include_chunked_fma: bool) -> Layout {
    // The flag only gates the FMA chunked arm; without the engine there
    // is nothing to gate.
    let _ = include_chunked_fma;
    let cap = smaller_cap.min(total_cap / 2);
    let mut best = memory::zero_layout();

    // The SS FFT: every shape above its threshold — balanced shapes in one
    // transform, chunked shapes with the short operand's spectrum kept
    // prepared while the chunk pipelines and the final tail re-dispatch
    // run, so the chunked bound adds the envelope of the tail shapes (every
    // shape inside that envelope has a total below twice its smaller side,
    // where no chunked backend is reachable).
    if cap >= threshold::ss() {
        let mut transform = ss::memory_requirement_up_to(total_cap, Op::Mul);
        let chunked_cap = cap.min(total_cap / (CHUNKING_RATIO + 1));
        if chunked_cap > threshold::ss() {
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
        best = memory::max_layout(best, fma::envelope(total_cap, cap, include_chunked_fma));
    }
    best
}

/// The FMA-NTT's share of the tier: the shape windows it claims, its
/// scratch envelope, and the tests pinning both. Built only with the
/// engine.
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
mod fma {
    use super::{super::fma_ntt, is_chunked, memory, threshold, Op};
    use alloc::alloc::Layout;

    /// The engine's plan for `a >= b` words when one of its windows claims
    /// the shape: the chunked pipeline's, else the cheapest of the admitted
    /// balanced pipelines under the cost model.
    ///
    /// The candidate table holds the two-prime planner's widest feasible
    /// width, the three-prime whole-word width and the four-prime 92-bit
    /// width; each is admitted by its own window (the ladder-facing
    /// thresholds and utilization floors stay the admission policy), and
    /// the transform cost of [`pipeline_cost`] picks between the admitted
    /// ones. Where several windows co-admit a shape the model routes by
    /// the transform lengths (the extra primes pay wherever they halve the
    /// length); where none admits, the shape falls to the Toom-4x2 band or
    /// the ladder as before.
    pub(super) fn candidate(a: usize, b: usize, op: Op) -> Option<fma_ntt::FmaPlan> {
        if let Some(plan) = chunked_candidate(a, b) {
            return Some(fma_ntt::FmaPlan::Chunked(plan));
        }
        let mut best: Option<(f64, fma_ntt::Plan)> =
            two_prime_window(a, b, op).map(|plan| (pipeline_cost(&plan), plan));
        if op == Op::Mul {
            if let Some(plan) = three_prime_window(a, b) {
                let cost = pipeline_cost(&plan);
                if best.map_or(true, |(best_cost, _)| cost < best_cost) {
                    best = Some((cost, plan));
                }
            }
            if let Some(plan) = four_prime_window(a, b) {
                let cost = pipeline_cost(&plan);
                if best.map_or(true, |(best_cost, _)| cost < best_cost) {
                    best = Some((cost, plan));
                }
            }
        }
        best.map(|(_, plan)| fma_ntt::FmaPlan::Balanced(plan))
    }

    /// Transform cost of one balanced pipeline plan: butterflies across the
    /// `k` primes' three `L`-point transforms each (`k * (L/2) * log2 L`,
    /// the factor 3 shared by every candidate and dropped). The logarithm
    /// is continuous: a mixed-radix length `3 * 2^j` runs its radix-3
    /// stage at roughly one radix-2 level of cost, so its depth is
    /// `j + log2(3)`, not the integer `j + 1` — the distinction decides
    /// shapes right at the length boundaries (same-binary A/B probes at
    /// those shapes confirmed the continuous form). Mixed lengths carry a
    /// further 1.1x surcharge: the radix-3 stage and fractional-twiddle
    /// table cost more per point than the continuous depth credits, and
    /// the whole crossover matrix ranks identically for any value in the
    /// 1.03..1.2 range the probes bracket, so the midpoint stands. The
    /// pack, pointwise and CRT/Garner tails are left out on purpose: they
    /// rank the candidates the same way at the shapes where the model
    /// decides.
    fn pipeline_cost(plan: &fma_ntt::Plan) -> f64 {
        /// `log2(3)`: the radix-3 stage's depth contribution.
        const LOG2_3: f64 = 1.584_962_500_721_156_3;
        /// Calibrated cost surcharge of a mixed-radix length (its radix-3
        /// stage and fractional-twiddle table cost more per point than
        /// the continuous depth credits).
        const MIXED_SURCHARGE: f64 = 1.1;
        let len = plan.len;
        let mixed = len % 3 == 0 && len > 1;
        let depth = len.trailing_zeros() as f64 + if mixed { LOG2_3 } else { 0.0 };
        plan.k as f64 * (len as f64 / 2.0) * depth * if mixed { MIXED_SURCHARGE } else { 1.0 }
    }

    /// Scratch envelope of the engine over every product shape with total
    /// length `<= total_cap` and smaller side `<= cap`.
    pub(super) fn envelope(total_cap: usize, cap: usize, include_chunked: bool) -> Layout {
        // Any balanced shape within the caps whose smaller side reaches the
        // lowest (runtime-tunable) FMA-NTT threshold — the band,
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
            .min(threshold::fma_ntt_three_prime())
            .min(crate::sqr::threshold::fma_ntt_sqr());
        let mut best = memory::zero_layout();
        if cap >= fma_min {
            best = fma_ntt::memory_requirement_envelope(total_cap);
        }
        // Chunked shapes are top-level-only and chain-budgeted, but
        // division and GCD recursions can reach them through envelopes
        // too.
        if include_chunked && cap >= threshold::fma_ntt_chunked() {
            best = memory::max_layout(best, fma_ntt::memory_requirement_chunked_envelope(cap));
        }
        best
    }

    /// Admission window of the two-prime pipeline, `a >= b` words, under
    /// the current thresholds: `Some(plan)` when the pipeline's widest
    /// feasible width fills the transform enough to face the ladder.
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
    fn two_prime_window(a: usize, b: usize, op: Op) -> Option<fma_ntt::Plan> {
        if !is_chunked(a, b) && !super::super::toom_4_2::in_band(a, b) {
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
                // against the Toom-4 tier. The window is tighter than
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
    /// under the current thresholds, mirroring [`two_prime_window`] for
    /// the heavily unbalanced products (ratio >= 3).
    fn chunked_candidate(a: usize, b: usize) -> Option<fma_ntt::ChunkedPlan> {
        if is_chunked(a, b) && b >= threshold::fma_ntt_chunked() {
            fma_ntt::plan_chunked(a, b)
        } else {
            None
        }
    }

    /// Admission window of the three-prime whole-word pipeline, `a >= b`
    /// words.
    ///
    /// The three-prime engine runs the convolution over `P0*P1*P2 ~ 2^150`
    /// with one whole 64-bit word per digit (`fma_ntt::plan_three_prime`),
    /// so its coefficient count is far below the two-prime planner's — but
    /// the third pipeline costs 50% more transforms, and its lengths are
    /// pure powers of two. Admission stays a plain rule: products from the
    /// `THRESHOLD_FMA_NTT_THREE_PRIME_DEFAULT` floor up whose transform
    /// fills at least 5/8. Whether the pipeline actually takes the shape is
    /// the cost model's decision (see [`candidate`]) — where the two-prime
    /// window claims the shape the balance is the machine's (the
    /// three-prime engine measured up to 43% slower right after a length
    /// doubling and up to 27% faster at the perfectly filled lengths), and
    /// the model prices exactly that trade by transform length.
    ///
    /// Chunked shapes stay on the chunked pipeline: outside two shapes
    /// (-70% at 13000x52000, -15% at 16384x49152) the plain three-prime
    /// convolution measured 6-17% slower there, and two points are not an
    /// interval.
    fn three_prime_window(a: usize, b: usize) -> Option<fma_ntt::Plan> {
        if is_chunked(a, b) || super::super::toom_4_2::in_band(a, b) {
            return None;
        }
        if b < threshold::fma_ntt_three_prime() {
            return None;
        }
        let plan = fma_ntt::plan_three_prime(a, b, fma_ntt::Op::Mul)?;
        // Uniform 5/8 fill floor for both length families: the pipeline
        // fires only where the two-prime window declines (its capacity is
        // exhausted) and the alternative is the Toom-4 ladder — 2.2-4x
        // slower than a full three-prime transform at these sizes, so a
        // 5/8-filled mixed or pure transform still wins by a wide margin.
        // (`utilized()`'s stricter 13/16 mixed floor is the two-prime
        // window's calibration against its own ladder competition.)
        if plan.t * 8 < 5 * plan.len {
            return None;
        }
        Some(plan)
    }

    /// Admission window of the four-prime whole-slice pipeline, `a >= b`
    /// words: multiplication only (the squaring table is not calibrated),
    /// not chunked, not in the Toom-4x2 band, from
    /// `THRESHOLD_FMA_NTT_FOUR_PRIME_DEFAULT` up, with the same 5/8
    /// power-of-two fill floor as the three-prime window. Whether the
    /// pipeline takes the shape is the cost model's decision: its widths
    /// (92-bit digits, `t ~ 1.39 * b` coefficients) halve the transform
    /// length against both other pipelines exactly past their
    /// power-of-two length doublings.
    fn four_prime_window(a: usize, b: usize) -> Option<fma_ntt::Plan> {
        if is_chunked(a, b) || super::super::toom_4_2::in_band(a, b) {
            return None;
        }
        if b < threshold::fma_ntt_four_prime() {
            return None;
        }
        let plan = fma_ntt::plan_four_prime(a, b, fma_ntt::Op::Mul)?;
        // The 92-bit width keeps the uniform 5/8 fill floor (its
        // competitor includes the two-prime pipeline, which the cost
        // model prices separately anyway). The whole-word fallback width
        // (b = 64) skips the floor entirely: it only fires past the
        // three-prime capacity ceiling, where the alternative is the
        // Toom-4 ladder — no floor needed there.
        if plan.b == 92 && plan.t * 8 < 5 * plan.len {
            return None;
        }
        Some(plan)
    }

    #[cfg(test)]
    mod tests {
        use super::super::{candidate as tier_candidate, TransformPlan};
        use super::*;
        use fma_ntt::FmaPlan;

        /// The shape windows of the two FMA-NTT engine predicates, at the
        /// default thresholds. Each case mirrors a row of the M1 benchmark
        /// tables (see `crossover_fma_ntt`): routed shapes measured faster
        /// than the default dispatch, rejected shapes slower. Env-var forcing
        /// is exercised in `tests/tuning.rs` (env vars are process-global).
        #[test]
        fn test_fma_ntt_candidate_windows() {
            // Balanced shapes with a moderately-filled transform, from the
            // balanced threshold up.
            assert!(two_prime_window(2800, 2800, Op::Mul).is_some());
            assert!(two_prime_window(2048, 2048, Op::Mul).is_some());
            assert!(two_prime_window(1400, 1400, Op::Mul).is_some());
            // Balanced below the balanced threshold or below the utilization
            // floor: the ladder is faster there.
            assert!(two_prime_window(1024, 1024, Op::Mul).is_none());
            assert!(two_prime_window(512, 512, Op::Mul).is_none());
            assert!(two_prime_window(2, 2, Op::Mul).is_none());
            // The len-doubling cliffs persist for mixed lengths at lower
            // utilization (the radix-3 stage costs two multiplies per triad,
            // so mixed lens need 13/16): 1700 words (80% at len 6144) and
            // 2896 words (70% at len 12288) stay below it, on the ladder.
            assert!(two_prime_window(1700, 1700, Op::Mul).is_none());
            assert!(two_prime_window(2896, 2896, Op::Mul).is_none());
            // Above the Toom-4x2 band: moderately-filled transforms from the
            // band threshold up, and low-utilization transforms from the
            // balanced threshold up (the chunked Toom-4 fallback grows with the
            // long operand while the FMA cost stays flat between cliffs).
            assert!(two_prime_window(2099, 700, Op::Mul).is_some());
            assert!(two_prime_window(2999, 1000, Op::Mul).is_some());
            assert!(two_prime_window(4197, 1400, Op::Mul).is_some());
            assert!(two_prime_window(5399, 1800, Op::Mul).is_some());
            assert!(two_prime_window(4799, 1600, Op::Mul).is_some());
            assert!(two_prime_window(5249, 1750, Op::Mul).is_some());
            // 2549x850 (just under 3:1): 80% mixed utilization sits under
            // the 13/16 mixed floor — the chunked Toom-4 tier keeps it.
            assert!(two_prime_window(2549, 850, Op::Mul).is_none());
            // The chunked shapes and the Toom-4x2 band never route to the
            // balanced predicate.
            assert!(two_prime_window(6000, 1000, Op::Mul).is_none()); // 6:1, chunked
            assert!(two_prime_window(1500, 700, Op::Mul).is_none()); // 2.14:1, in band

            // The squaring window: from its dedicated threshold up, with the
            // tighter 7/10 utilization floor (see the Op::Sqr arm above).
            // 1400 words: 99%-full pure len-4096 transform; 1300 words sits
            // below the threshold; 1900 words fills 90% of the mixed len 6144
            // and 2048 words 97% of the same length (pre mixed radix they were
            // 67% and 73% of the pure 8192-point window, and 1900 stayed below
            // the floor).
            assert!(two_prime_window(1400, 1400, Op::Sqr).is_some());
            assert!(two_prime_window(1300, 1300, Op::Sqr).is_none());
            assert!(two_prime_window(1900, 1900, Op::Sqr).is_some());
            assert!(two_prime_window(2048, 2048, Op::Sqr).is_some());
            // Plans exist for all of these; only the windows gate the routing.
            assert!(fma_ntt::plan(2, 2, fma_ntt::Op::Mul).is_some());
            assert!(fma_ntt::plan(2896, 2896, fma_ntt::Op::Mul).is_some());

            // The chunked window: measured rows of the chunked benchmark
            // (adaptive plans, best of 5 vs the default dispatch) from the
            // short-side threshold up.
            assert!(chunked_candidate(3000, 1000).is_some()); // -29%
            assert!(chunked_candidate(6000, 2000).is_some()); // -51%
            assert!(chunked_candidate(12000, 4000).is_some()); // -57%
            assert!(chunked_candidate(24000, 8000).is_some()); // -31% (3:1 kept)
            assert!(chunked_candidate(4000, 1000).is_some()); // 4:1, -30%
            assert!(chunked_candidate(16000, 4000).is_some()); // 4:1, -50%
            assert!(chunked_candidate(48000, 8000).is_some()); // 6:1, -9%
            assert!(chunked_candidate(160000, 8000).is_some()); // 20:1, -25%
            assert!(chunked_candidate(32000, 8000).is_some()); // 4:1
            assert!(chunked_candidate(44000, 8000).is_some()); // 5.5:1
            assert!(chunked_candidate(999, 300).is_none()); // below the threshold
            assert!(fma_ntt::plan_chunked(1000, 300).is_some());
            assert!(fma_ntt::plan_chunked(20_000, 2000).is_some());

            // The three-prime window: every product from the window floor up
            // whose transform fills at least 5/8 (bench rows of
            // `crossover_fma_ntt_three_prime`: -56% .. -75% where the
            // two-prime pipeline loses).
            assert!(three_prime_window(11_500, 11_500).is_some()); // -56%
            assert!(three_prime_window(12_000, 12_000).is_some()); // -57%
            assert!(three_prime_window(12_288, 12_288).is_some()); // -58%
            assert!(three_prime_window(12_300, 12_300).is_some()); // -58%
            assert!(three_prime_window(13_000, 13_000).is_some()); // -60%
            assert!(three_prime_window(22_000, 22_000).is_some()); // -63%
            assert!(three_prime_window(24_600, 24_600).is_some()); // -67%
            assert!(three_prime_window(26_000, 26_000).is_some()); // -69%
            assert!(three_prime_window(45_000, 45_000).is_some()); // -73%
            assert!(three_prime_window(49_200, 49_200).is_some()); // -75%
                                                                   // Shapes the two-prime window admits as well — the window now
                                                                   // co-admits them and the cost model decides (see below).
            assert!(three_prime_window(11_000, 11_000).is_some());
            assert!(three_prime_window(13_700, 13_700).is_some());
            assert!(three_prime_window(16_000, 16_000).is_some());
            assert!(three_prime_window(16_384, 16_384).is_some());
            assert!(three_prime_window(30_000, 30_000).is_some());
            assert!(three_prime_window(32_000, 32_000).is_some());
            assert!(three_prime_window(32_768, 32_768).is_some());
            assert!(three_prime_window(56_000, 56_000).is_some());
            assert!(three_prime_window(64_000, 64_000).is_some());
            assert!(three_prime_window(65_536, 65_536).is_some());
            // Past a power-of-two length boundary the mixed length
            // 3 * 2^j takes over and keeps the fill at 2/3 — the window
            // stays in (the all-four-primes omega3 support is what makes
            // these mixed lengths available here).
            assert!(three_prime_window(32_800, 32_800).is_some());
            assert!(three_prime_window(65_600, 65_600).is_some());
            // Below the window floor, whatever the two-prime planner says.
            assert!(three_prime_window(10_700, 10_700).is_none());

            // The four-prime window: from its floor up, wherever the
            // 92-bit packing fills at least 5/8 of its length — the win
            // bands past the other pipelines' length doublings (validated
            // end to end in `crossover_fma_ntt_window`). The cost model
            // keeps it out of the co-admitted shapes where its length does
            // not halve.
            assert!(four_prime_window(16_000, 16_000).is_some()); // at the floor
            assert!(four_prime_window(32_000, 32_000).is_some());
            assert!(four_prime_window(36_000, 36_000).is_some());
            assert!(four_prime_window(40_000, 40_000).is_some());
            assert!(four_prime_window(45_000, 45_000).is_some());
            assert!(four_prime_window(47_000, 47_000).is_some());
            assert!(four_prime_window(49_200, 49_200).is_some()); // mixed L=98304, util 70%
                                                                  // Past the 92-bit capacity (94090 words) the width falls back
                                                                  // to whole 64-bit words and the window admits without the
                                                                  // fill floor: the alternative is the Toom-4 ladder, hopeless
                                                                  // at these sizes.
            assert!(four_prime_window(94_200, 94_200).is_some());
            assert!(four_prime_window(100_000, 100_000).is_some());
            assert!(four_prime_window(1_000_000, 1_000_000).is_some());
            assert!(four_prime_window(1_000, 1_000).is_none()); // below the floor
            assert!(four_prime_window(24_000, 11_000).is_none()); // in band
                                                                  // The chunked shapes and the Toom-4x2 band never route to the
                                                                  // balanced pipelines.
            assert!(three_prime_window(52_000, 13_000).is_none()); // 4:1, the chunked hole
            assert!(three_prime_window(24_000, 11_000).is_none()); // 2.18:1, in band
                                                                   // Squares never take this window (its sqr table is not calibrated);
                                                                   // the 13000^2 square passes the two-prime squaring window instead
                                                                   // (its 7/10 floor is per-operation and admits what multiplication's
                                                                   // 13/16 mixed floor declines).
            assert!(fma_ntt::plan_three_prime(13_000, 13_000, fma_ntt::Op::Sqr).is_some());
            assert!(candidate(13_000, 13_000, Op::Sqr).is_some());

            // Where several windows admit, the cost model
            // `k * (L/2) * log2(L) * (1.1 if L mixed)` picks the pipeline,
            // matching the same-binary crossover probes (Ryzen 5 7535U,
            // best of 6): the three-prime pipeline wins wherever a pure
            // length holds while the two-prime one doubles or goes mixed
            // (16384^2, 32768^2, 64000^2, 65536^2: -27%; 56000^2: -3%),
            // the four-prime pipeline wins wherever its 92-bit digits halve
            // the length the others cannot (16385^2, 32800^2, 65600^2:
            // -25%), and the second prime keeps the equally-filled
            // small shape 11000^2.
            assert!(
                matches!(candidate(11_000, 11_000, Op::Mul), Some(FmaPlan::Balanced(ref p)) if p.k == 2)
            );
            assert!(
                matches!(candidate(13_700, 13_700, Op::Mul), Some(FmaPlan::Balanced(ref p)) if p.k == 3)
            );
            assert!(
                matches!(candidate(16_000, 16_000, Op::Mul), Some(FmaPlan::Balanced(ref p)) if p.k == 3)
            );
            assert!(
                matches!(candidate(16_384, 16_384, Op::Mul), Some(FmaPlan::Balanced(ref p)) if p.k == 3)
            );
            assert!(
                matches!(candidate(30_000, 30_000, Op::Mul), Some(FmaPlan::Balanced(ref p)) if p.k == 3)
            );
            assert!(
                matches!(candidate(32_000, 32_000, Op::Mul), Some(FmaPlan::Balanced(ref p)) if p.k == 3)
            );
            assert!(
                matches!(candidate(32_768, 32_768, Op::Mul), Some(FmaPlan::Balanced(ref p)) if p.k == 3)
            );
            assert!(
                matches!(candidate(32_800, 32_800, Op::Mul), Some(FmaPlan::Balanced(ref p)) if p.k == 4)
            );
            assert!(
                matches!(candidate(56_000, 56_000, Op::Mul), Some(FmaPlan::Balanced(ref p)) if p.k == 3)
            );
            assert!(
                matches!(candidate(64_000, 64_000, Op::Mul), Some(FmaPlan::Balanced(ref p)) if p.k == 3)
            );
            assert!(
                matches!(candidate(65_536, 65_536, Op::Mul), Some(FmaPlan::Balanced(ref p)) if p.k == 3)
            );
            assert!(
                matches!(candidate(65_600, 65_600, Op::Mul), Some(FmaPlan::Balanced(ref p)) if p.k == 4)
            );
        }

        /// The full tier routes each shape to the engine its windows claim:
        /// the FMA-NTT inside its measured windows, and nothing outside
        /// them (the ladder keeps the rejected shapes — the engines are
        /// substitutes, so there is no second transform engine to fall
        /// back to).
        #[test]
        fn test_tier_routing() {
            // Measured FMA chunked win.
            assert!(
                matches!(
                    tier_candidate(48000, 8000, Op::Mul),
                    Some(TransformPlan::Fma(FmaPlan::Chunked(_)))
                ),
                "the chunked pipeline claims the shape"
            );
            // Measured FMA balanced win.
            assert!(
                matches!(
                    tier_candidate(2800, 2800, Op::Mul),
                    Some(TransformPlan::Fma(FmaPlan::Balanced(_)))
                ),
                "the balanced window claims the shape"
            );
            // 6000 words: 69% mixed utilization, under the 13/16 mixed
            // floor — the ladder keeps it (the engines are substitutes, so
            // a shape the target's engine rejects falls through to the
            // ladder, never to another transform engine).
            assert!(tier_candidate(6000, 6000, Op::Mul).is_none());
            // Squares route through the same two balanced arms: the FMA
            // engine inside its measured window (1400 words, 99%-full pure
            // len-4096 transform; 6000 words fills 73% of the mixed
            // len 24576 and the sqr crossover measured it ahead of its
            // ladder replacement).
            assert!(matches!(
                tier_candidate(1400, 1400, Op::Sqr),
                Some(TransformPlan::Fma(FmaPlan::Balanced(_)))
            ));
            assert!(matches!(
                tier_candidate(6000, 6000, Op::Sqr),
                Some(TransformPlan::Fma(FmaPlan::Balanced(_)))
            ));
            assert!(matches!(
                tier_candidate(2048, 2048, Op::Sqr),
                Some(TransformPlan::Fma(FmaPlan::Balanced(_)))
            ));
            // 1900 words: 90% mixed utilization, above the sqr threshold —
            // routes to the FMA engine now (the Toom ladder kept it at 67%
            // before mixed radix raised the utilization over the 7/10 floor).
            assert!(matches!(
                tier_candidate(1900, 1900, Op::Sqr),
                Some(TransformPlan::Fma(FmaPlan::Balanced(_)))
            ));
            // A product the two-prime window declines, from the three-prime
            // window's floor up: the engine's three-prime plan (the ladder
            // would take it without that window).
            assert!(matches!(
                tier_candidate(12_300, 12_300, Op::Mul),
                Some(TransformPlan::Fma(FmaPlan::Balanced(plan))) if plan.k == 3
            ));
            // Below every window: the ladder keeps the shape.
            assert!(tier_candidate(2000, 500, Op::Mul).is_none());
            assert!(tier_candidate(3000, 800, Op::Mul).is_none());
            assert!(tier_candidate(2, 2, Op::Mul).is_none());
            assert!(tier_candidate(2000, 500, Op::Sqr).is_none());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Where the SS FFT is the tier's engine it takes every shape from its
    /// threshold up — balanced ones in one transform, the long operand of a
    /// heavily unbalanced product in chunks — and leaves the rest to the
    /// Toom-4x2 band and the ladder. (On the FMA-NTT's targets the engine
    /// is compiled out and the threshold reads `usize::MAX`;
    /// `fma::tests::test_tier_routing` covers those.)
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
