//! The transform tier of the multiplication ladder: one dispatch position,
//! competing engines.
//!
//! Position in the ladder: `simple → karatsuba → toom3 → toom4 →
//! [this tier] → pieces`. Engines occupy the position per shape window,
//! measured end to end on the current machine and word width against what
//! the other engines do on the same shapes. Two engines compete today —
//! the integer NTT (`u64` lanes, Montgomery reduction, two or three Proth
//! primes) and the FMA-NTT (exact modular arithmetic on `f64` lanes over
//! two primes, feature `simd`, 64-bit words only); a future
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
    feature = "simd",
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

#[cfg(all(
    feature = "simd",
    target_arch = "x86_64",
    not(any(
        force_bits = "16",
        force_bits = "32",
        target_pointer_width = "16",
        target_pointer_width = "32"
    ))
))]
use super::ifma_ntt;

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
        feature = "simd",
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
        feature = "simd",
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
    /// The IFMA-NTT as a single convolution. The plan also implies the
    /// ISA support: the window predicate checks the runtime detection
    /// first, and the executor re-reads it (cheap, cached) — the same
    /// machine dependency the window predicates of the other engines
    /// have, only resolved at run time instead of compile time.
    #[cfg(all(
        feature = "simd",
        target_arch = "x86_64",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    IfmaNtt(ifma_ntt::Plan),
    /// The IFMA-NTT chunked pipeline for the heavily unbalanced shapes
    /// the single-shot arm's windows exclude: the transform-length cliffs
    /// (whose low utilization makes one big convolution lose to adaptive
    /// chunking) and the extreme ratios beyond the measured 20:1 bound
    /// (where the single-shot working set outgrows the cache). Same
    /// machine dependency as [`TransformPlan::IfmaNtt`].
    #[cfg(all(
        feature = "simd",
        target_arch = "x86_64",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    IfmaChunked(ifma_ntt::ChunkedPlan),
}

/// Dispatch condition of the transform tier for `a >= b` words under the
/// current thresholds: `Some(plan)` when a transform engine takes the
/// product, `None` when it falls through to the Toom-4x2 band, the ladder
/// or the piecewise path below.
///
/// The dispatcher and the budget chain ([`super::memory_chain_budget`])
/// must agree, so both call this one function. Selection order, each
/// window measured end to end against what the other engines do on the
/// same shapes (Apple M1 / Xeon 6462C, native codegen — the benchmark
/// tables in the library tests, runnable via the `#[ignore]`d crossover
/// tests):
///
/// 1. the IFMA-NTT single-shot across the chunked territory (ratio >= 3
///    up to the measured 20:1 bound, from the band threshold up — see
///    `ifma_asym_candidate`), where it measured ahead of both chunked
///    pipelines — multiplication only, `simd` feature (IFMA-NTT backend), x86-64;
/// 2. the IFMA-NTT chunked pipeline for the ratio >= 3 shapes the
///    single-shot windows exclude (the transform-length cliffs and the
///    beyond-20:1 ratios — see `ifma_chunked_candidate`) —
///    multiplication only, same feature/target;
/// 3. the chunked FMA-NTT for the remaining ratio >= 3 shapes, except
///    the measured 4:1-6:1 hole above the Toom-4x2 band (see
///    `fma_chunked_candidate`) — multiplication only;
/// 4. the chunked integer NTT for ratio >= 3 shapes from the asymmetry
///    floor (`THRESHOLD_NTT_ASYM_MIN_DEFAULT`) up — multiplication only.
///    This is the chunked territory's fallback arm: with an IFMA (or FMA)
///    pipeline compiled in and supported it only runs for the shapes whose
///    faster planner has no plan (beyond that engine's two-prime capacity,
///    or every chunking off a measured window), not as a routine tier;
/// 5. the balanced IFMA-NTT (see `ifma_balanced_candidate`; squares take
///    a dedicated utilization window measured in `sqr`'s tests);
/// 6. the balanced FMA-NTT (see `fma_balanced_candidate`);
/// 7. the balanced integer NTT for everything above its operation's
///    transform threshold that fits one transform — the ladder's
///    historical tail arm, hoisted into the tier so both engines live at
///    the position.
///
/// Squares are always balanced (ratio 1), so the chunked arms
/// structurally reject them and only the balanced arms decide.
pub(crate) fn candidate(a: usize, b: usize, op: Op) -> Option<TransformPlan> {
    #[cfg(all(
        feature = "simd",
        target_arch = "x86_64",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    if let Some(plan) = ifma_asym_candidate(a, b, op) {
        return Some(TransformPlan::IfmaNtt(plan));
    }
    #[cfg(all(
        feature = "simd",
        target_arch = "x86_64",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    if let Some(plan) = ifma_chunked_candidate(a, b) {
        return Some(TransformPlan::IfmaChunked(plan));
    }
    #[cfg(all(
        feature = "simd",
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
        feature = "simd",
        target_arch = "x86_64",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    if let Some(plan) = ifma_balanced_candidate(a, b, op) {
        return Some(TransformPlan::IfmaNtt(plan));
    }
    #[cfg(all(
        feature = "simd",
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
            feature = "simd",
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
            feature = "simd",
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
        #[cfg(all(
            feature = "simd",
            target_arch = "x86_64",
            not(any(
                force_bits = "16",
                force_bits = "32",
                target_pointer_width = "16",
                target_pointer_width = "32"
            ))
        ))]
        TransformPlan::IfmaNtt(plan) => ifma_ntt::add_signed_product(c, sign, a, b, plan, memory),
        #[cfg(all(
            feature = "simd",
            target_arch = "x86_64",
            not(any(
                force_bits = "16",
                force_bits = "32",
                target_pointer_width = "16",
                target_pointer_width = "32"
            ))
        ))]
        TransformPlan::IfmaChunked(plan) => {
            ifma_ntt::add_signed_product_chunked(c, sign, a, b, plan, memory)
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
            feature = "simd",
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
            feature = "simd",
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
        #[cfg(all(
            feature = "simd",
            target_arch = "x86_64",
            not(any(
                force_bits = "16",
                force_bits = "32",
                target_pointer_width = "16",
                target_pointer_width = "32"
            ))
        ))]
        TransformPlan::IfmaNtt(plan) => ifma_ntt::square_into_zeroed(out, a, plan, memory),
        // A square's ratio is 1: the chunked arm structurally rejects it.
        #[cfg(all(
            feature = "simd",
            target_arch = "x86_64",
            not(any(
                force_bits = "16",
                force_bits = "32",
                target_pointer_width = "16",
                target_pointer_width = "32"
            ))
        ))]
        TransformPlan::IfmaChunked(_) => {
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
            feature = "simd",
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
            feature = "simd",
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
        #[cfg(all(
            feature = "simd",
            target_arch = "x86_64",
            not(any(
                force_bits = "16",
                force_bits = "32",
                target_pointer_width = "16",
                target_pointer_width = "32"
            ))
        ))]
        TransformPlan::IfmaNtt(plan) => ifma_ntt::memory_requirement_plan(plan, a + b),
        #[cfg(all(
            feature = "simd",
            target_arch = "x86_64",
            not(any(
                force_bits = "16",
                force_bits = "32",
                target_pointer_width = "16",
                target_pointer_width = "32"
            ))
        ))]
        TransformPlan::IfmaChunked(plan) => ifma_ntt::memory_requirement_chunked_plan(plan, a, b),
    }
}

/// Scratch envelope dominating the transform-tier budgets over every
/// shape with total length `<= total_cap` and smaller side `<=
/// smaller_cap`.
///
/// `include_chunked = false` suppresses the chunked arms (FMA and IFMA):
/// the chunked engines' own tail bounds need a chunk-free level, and
/// every shape bounded by the integer NTT's nested chunk call sits below
/// the 2:1 ratio where no chunked backend is reachable, so suppressing
/// there is exact rather than approximate.
pub(crate) fn envelope(total_cap: usize, smaller_cap: usize, include_chunked: bool) -> Layout {
    // The flag only gates the chunked arms; without those engines there
    // is nothing to gate.
    let _ = include_chunked;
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
        feature = "simd",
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
        if include_chunked && cap >= threshold::fma_ntt_chunked() {
            best = memory::max_layout(best, fma_ntt::memory_requirement_chunked_envelope(cap));
        }
    }
    #[cfg(all(
        feature = "simd",
        target_arch = "x86_64",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    {
        // The IFMA-NTT's chunked pipeline: same gate shape as the FMA
        // chunked arm (runtime detection re-checked; the threshold is
        // the shared band threshold, which also gates the
        // chunked-territory arm).
        if include_chunked && ifma_ntt::supported().is_some() && cap >= threshold::ifma_ntt_mul() {
            best = memory::max_layout(best, ifma_ntt::memory_requirement_chunked_envelope(cap));
        }
    }
    #[cfg(all(
        feature = "simd",
        target_arch = "x86_64",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    {
        // The same gate shape as the FMA arm: any balanced shape within
        // the caps whose smaller side reaches the lowest runtime-tunable
        // IFMA-NTT threshold can be routed here (on machines with the
        // ISA, which the envelope re-checks — without it nothing routes
        // to the backend and the term is dropped). Monotone bound, so it
        // dominates every routed outcome; tuning any one threshold up
        // must not strand a routed shape without budget.
        if ifma_ntt::supported().is_some()
            && cap
                >= threshold::ifma_ntt_mul()
                    .min(threshold::ifma_ntt_balanced())
                    .min(crate::sqr::threshold::ifma_ntt_sqr())
        {
            best = memory::max_layout(best, ifma_ntt::memory_requirement_envelope(total_cap));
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
    feature = "simd",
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

/// Window predicate of the IFMA-NTT single-shot engine across the chunked
/// territory (`a >= 3 * b`, multiplication only), `a >= b` words.
///
/// Measured on the reference IFMA hardware (Xeon 6462C, EVEX.512,
/// interleaved `crossover_ifma_ntt_asymmetric`): from a 1000-word short
/// side the raw single-shot engine beat both chunked pipelines at
/// 3:1-4:1 (+4-40%), 10:1 (+31-39%) and 20:1 (+20-28%) — its transform
/// is cheap enough that even the `O(len log len)` cost of one big
/// convolution loses nothing to the chunked pipelines' per-chunk
/// overhead. Two measured losses shape the window:
/// * the transform-length cliffs — excluded by the same
///   `ifma_ntt::Plan::utilized` floor every balanced window carries
///   (1000x6000 measured -5% at the old pure-power-of-two 62% fill; the
///   mixed-length planner now fills that shape to 83% of len-12288 and
///   the floor admits it — unmeasured, re-bench on the reference
///   hardware before trusting the routing);
/// * the extreme ratios (2000x100000 at 50:1: -26%; 100:1 worse) —
///   excluded by the `a <= 20 * b` bound, measured as a win at 20:1 and
///   a loss at 50:1 (the crossover in between is unmeasured; like the
///   FMA-NTT's 4:1-6:1 hole this is a literal, machine-calibrated
///   condition). Beyond the bound the chunked engines keep serving
///   (the chunked IFMA pipeline exists since the chunked PR).
///
/// The threshold is the band threshold [`threshold::ifma_ntt_mul`]:
/// above-band and chunked shapes share one measured short-side floor.
///
/// SAFETY/correctness note: the plan it returns carries no ISA promise —
/// the ISA is re-checked by the executor; this predicate only refuses to
/// route when [`super::super::ifma_ntt::supported`] says the machine cannot
/// run the engine at all.
#[cfg(all(
    feature = "simd",
    target_arch = "x86_64",
    not(any(
        force_bits = "16",
        force_bits = "32",
        target_pointer_width = "16",
        target_pointer_width = "32"
    ))
))]
fn ifma_asym_candidate(a: usize, b: usize, op: Op) -> Option<ifma_ntt::Plan> {
    if op != Op::Mul || !ifma_ntt::supported().is_some() {
        return None;
    }
    // squares are never chunked (ratio 1); this arm is chunked-only
    if ntt::is_chunked(a, b)
        // the measured extreme-ratio bound: a win at 20:1, a loss at 50:1
        && a <= b.saturating_mul(20)
        && b >= threshold::ifma_ntt_mul()
    {
        let plan = ifma_ntt::plan_shape(a, b, ifma_ntt::Op::Mul)?;
        if plan.utilized() {
            return Some(plan);
        }
    }
    None
}

/// Window predicate of the IFMA-NTT chunked pipeline for `a >= b` words
/// (multiplication only), under the current thresholds.
///
/// It serves exactly the heavily unbalanced shapes the single-shot arm's
/// windows exclude: the transform-length cliffs (the utilization floor
/// rejects one big convolution there — 1000x6000 measured -5% for the
/// raw engine — while a chunked plan keeps every chunk well-utilized)
/// and the ratios beyond the measured 20:1 bound (50:1: the chunked
/// FMA-NTT measured +26% over the single-shot engine, growing with the
/// ratio as the single-shot working set outgrows the cache). Shapes the
/// single-shot arm claims never reach this predicate — it runs after
/// [`ifma_asym_candidate`] in [`candidate`].
///
/// The 4:1-5:1 hole above the integer-NTT threshold mirrors the chunked
/// FMA-NTT's exclusion, which measured the integer chunked NTT ahead
/// there on Apple M1; the hole keeps its int-NTT routing until the
/// IFMA-NTT chunked engine is measured on those shapes (the
/// `crossover_ifma_ntt_asymmetric` bench covers them).
#[cfg(all(
    feature = "simd",
    target_arch = "x86_64",
    not(any(
        force_bits = "16",
        force_bits = "32",
        target_pointer_width = "16",
        target_pointer_width = "32"
    ))
))]
fn ifma_chunked_candidate(a: usize, b: usize) -> Option<ifma_ntt::ChunkedPlan> {
    if !ifma_ntt::supported().is_some() {
        return None;
    }
    if ntt::is_chunked(a, b)
        && b >= threshold::ifma_ntt_mul()
        // the FMA-NTT's measured 4:1-5:1 hole above the integer-NTT
        // threshold, mirrored until this engine is measured there
        && !(b > threshold::ntt() && a >= 4 * b && a < 6 * b)
    {
        ifma_ntt::plan_chunked(a, b)
    } else {
        None
    }
}

/// Window predicate of the chunked FMA-NTT pipeline for `a >= b` words
/// under the current thresholds, mirroring [`fma_balanced_candidate`] for
/// the heavily unbalanced shapes (ratio >= 3).
#[cfg(all(
    feature = "simd",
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
        // Measured hole (Apple M1, NEON): 4:1-to-6:1 shapes with the short
        // side above the Toom-4x2 band lose ~16% to the integer NTT — its
        // per-shape 48-bit packing fits the same length in fewer
        // coefficients than the two-prime 43-bit digits, and the aligned
        // chunk split there leaves a tail large enough to pay the
        // Toom-4x2 band again. Every other measured combination (short
        // side 1000-8000 words, ratios 3, 4, 6, 10, 20) wins end to end.
        // On machines with an IFMA path the single-shot arm above claims
        // most of this ratio range first (wherever its utilization floor
        // admits a plan); the hole then matters mainly on non-IFMA
        // machines and for the floor-rejected cliffs, whose IFMA routing
        // is unmeasured.
        && !(b > threshold::ntt() && a >= 4 * b && a < 6 * b)
    {
        fma_ntt::plan_chunked(a, b)
    } else {
        None
    }
}

/// Window predicate of the balanced IFMA-NTT engine, `a >= b` words, under
/// the current thresholds: `Some(plan)` when the machine has an IFMA path
/// and the engine takes the product in a single convolution.
///
/// The window shape mirrors [`fma_balanced_candidate`] (which measured its
/// windows on Apple M1) with the IFMA thresholds substituted: the backend
/// targets the same balanced and band shapes with the same utilization
/// floors, and only its power-of-two-only transform lengths make some
/// plans infeasible where the FMA-NTT (with mixed `3 * 2^k` lengths)
/// still has one. The defaults are the crossover-bench-measured values
/// (see the threshold constants and the CHANGELOG); the `tuning`
/// overrides move the windows per machine, and the forced-threshold tests
/// exercise the whole engine.
#[cfg(all(
    feature = "simd",
    target_arch = "x86_64",
    not(any(
        force_bits = "16",
        force_bits = "32",
        target_pointer_width = "16",
        target_pointer_width = "32"
    ))
))]
fn ifma_balanced_candidate(a: usize, b: usize, op: Op) -> Option<ifma_ntt::Plan> {
    if !ifma_ntt::supported().is_some() {
        return None;
    }
    if !ntt::is_chunked(a, b) && !super::toom_4_2::in_band(a, b) {
        let plan = ifma_ntt::plan_shape(
            a,
            b,
            match op {
                Op::Mul => ifma_ntt::Op::Mul,
                Op::Sqr => ifma_ntt::Op::Sqr,
            },
        )?;
        let fits = match op {
            Op::Sqr => b >= crate::sqr::threshold::ifma_ntt_sqr() && plan.heavily_utilized(),
            Op::Mul => {
                let above_band = a * 2 > b * 5;
                if plan.utilized() {
                    b >= if above_band {
                        threshold::ifma_ntt_mul()
                    } else {
                        threshold::ifma_ntt_balanced()
                    }
                } else {
                    above_band && b >= threshold::ifma_ntt_balanced()
                }
            }
        };
        if fits {
            return Some(plan);
        }
    }
    None
}

#[cfg(all(
    test,
    feature = "simd",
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

    /// Whether the IFMA-NTT's balanced window claims this shape on this
    /// machine. The IFMA windows mirror the FMA ones, but its planner
    /// only produces pure power-of-two lengths, so the windows are not
    /// identical: a shape near a length boundary can be admitted by the
    /// FMA-NTT (mixed `3*2^k` length, higher utilization) and rejected by
    /// the IFMA-NTT, which then falls through to the FMA arm.
    #[cfg(all(
        feature = "simd",
        target_arch = "x86_64",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    fn ifma_wants(a: usize, b: usize, op: Op) -> bool {
        ifma_balanced_candidate(a, b, op).is_some()
    }

    #[cfg(not(all(
        feature = "simd",
        target_arch = "x86_64",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    )))]
    fn ifma_wants(_a: usize, _b: usize, _op: Op) -> bool {
        false
    }

    /// Whether the IFMA-NTT's chunked-territory arm claims this shape on
    /// this machine (runtime detection + measured window).
    #[cfg(all(
        feature = "simd",
        target_arch = "x86_64",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    fn ifma_asym_wants(a: usize, b: usize) -> bool {
        ifma_asym_candidate(a, b, Op::Mul).is_some()
    }

    #[cfg(not(all(
        feature = "simd",
        target_arch = "x86_64",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    )))]
    fn ifma_asym_wants(_a: usize, _b: usize) -> bool {
        false
    }

    /// The balanced-window arm the tier routes to on this machine: the
    /// IFMA-NTT (runtime-detected) consults before the FMA-NTT inside the
    /// balanced windows, and whichever rejects falls through to the
    /// other.
    fn expect_balanced(shape: (usize, usize), op: Op) {
        let routed = candidate(shape.0, shape.1, op);
        if ifma_wants(shape.0, shape.1, op) {
            assert!(
                matches!(routed, Some(TransformPlan::IfmaNtt(_))),
                "{shape:?} {op:?}: the IFMA window claims the shape, tier routed {routed:?}"
            );
        } else {
            assert!(
                matches!(routed, Some(TransformPlan::FmaBalanced(_))),
                "{shape:?} {op:?}: expected the FMA engine, tier routed {routed:?}"
            );
        }
    }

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
        // short-side threshold up, except the measured 4:1-6:1 hole above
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
    }

    /// The full tier routes each shape to the engine its windows claim:
    /// FMA where measured faster, the integer NTT for its retained
    /// regimes (the measured 4:1-6:1 hole, and balanced shapes above the
    /// transform threshold whose transforms fill too little of a length
    /// to win), and nothing below all windows (the ladder keeps those).
    /// Inside the shared balanced windows the routing is
    /// machine-dependent when the IFMA-NTT is compiled in and supported
    /// (see [`ifma_wants`]).
    #[test]
    fn test_tier_routing() {
        // Measured FMA chunked win — displaced by the IFMA-NTT's
        // chunked-territory arm on machines with the ISA (which measured
        // ahead of both chunked pipelines there; see
        // `ifma_asym_candidate`).
        if ifma_asym_wants(48000, 8000) {
            assert!(matches!(candidate(48000, 8000, Op::Mul), Some(TransformPlan::IfmaNtt(_))));
        } else {
            assert!(matches!(candidate(48000, 8000, Op::Mul), Some(TransformPlan::FmaChunked(_))));
        }
        // Measured FMA balanced win.
        expect_balanced((2800, 2800), Op::Mul);
        // The 4:1 hole returns to the integer chunked NTT — likewise
        // behind the IFMA-NTT's chunked-territory arm where supported.
        if ifma_asym_wants(32000, 8000) {
            assert!(matches!(candidate(32000, 8000, Op::Mul), Some(TransformPlan::IfmaNtt(_))));
        } else {
            assert!(matches!(candidate(32000, 8000, Op::Mul), Some(TransformPlan::IntegerNtt)));
        }
        // The beyond-bound ratios: the IFMA-NTT chunked pipeline on
        // machines with the ISA, the chunked FMA-NTT otherwise (50:1 is
        // beyond the asym arm's 20:1 bound — chunked territory either
        // way; the 6:1 cliff shape is now claimed by the asym arm, above).
        for (la, lb) in [(100000usize, 2000usize)] {
            let routed = candidate(la, lb, Op::Mul);
            #[cfg(all(
                feature = "simd",
                target_arch = "x86_64",
                not(any(
                    force_bits = "16",
                    force_bits = "32",
                    target_pointer_width = "16",
                    target_pointer_width = "32"
                ))
            ))]
            if crate::mul::ifma_ntt::supported().is_some()
                && ifma_chunked_candidate(la, lb).is_some()
            {
                assert!(matches!(routed, Some(TransformPlan::IfmaChunked(_))));
                continue;
            }
            assert!(matches!(routed, Some(TransformPlan::FmaChunked(_))));
        }
        // 6000 words: 69% of the FMA planner's mixed len 24576 — under
        // the 13/16 mixed floor; on machines with an IFMA path the
        // `{3 * 2^k}` planner fills 71% of the same length, over the 5/8
        // floor, so the IFMA balanced window claims it — the integer
        // NTT's ladder tail keeps it only on other machines.
        if crate::mul::ifma_ntt::supported().is_some() {
            assert!(matches!(candidate(6000, 6000, Op::Mul), Some(TransformPlan::IfmaNtt(_))));
        } else {
            assert!(matches!(candidate(6000, 6000, Op::Mul), Some(TransformPlan::IntegerNtt)));
        }
        // Squares route through the same two balanced arms: the FMA
        // engine inside its measured window (1400 words, 99%-full pure
        // len-4096 transform; 6000 words fills 73% of the mixed
        // len 24576 and the sqr crossover measured it ahead of its
        // ladder replacement).
        expect_balanced((1400, 1400), Op::Sqr);
        expect_balanced((6000, 6000), Op::Sqr);
        expect_balanced((2048, 2048), Op::Sqr);
        // 1900 words: 90% mixed utilization, above the sqr threshold —
        // routes to the FMA engine now (the Toom ladder kept it at 67%
        // before mixed radix raised the utilization over the 7/10 floor).
        expect_balanced((1900, 1900), Op::Sqr);
        // Below every engine's window: the ladder keeps the shape.
        assert!(candidate(2000, 500, Op::Mul).is_none());
        assert!(candidate(3000, 800, Op::Mul).is_none());
        assert!(candidate(2, 2, Op::Mul).is_none());
        assert!(candidate(2000, 500, Op::Sqr).is_none());
    }

    /// The IFMA-NTT engine's plan geometry beside the FMA-NTT's: every
    /// shape the FMA windows admit also admits an IFMA plan — the pure
    /// power-of-two length may be wider than the FMA planner's mixed
    /// length, but the plan exists. Plan-level facts hold on any machine.
    #[test]
    #[cfg(all(
        feature = "simd",
        target_arch = "x86_64",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    fn test_ifma_plans_exist_where_fma_plans_do() {
        // Mirror the shapes of test_fma_ntt_candidate_windows: wherever
        // the FMA predicate produced a plan, the IFMA planner produces
        // one too, unless the shape lands exactly on a mixed-radix length
        // the FMA planner uses to cut the padding (then the power-of-two
        // plan may still exist, just wider).
        for shape in [(2800, 2800), (2048, 2048), (1400, 1400), (2099, 700)] {
            let (a, b) = shape;
            let ifma_plan = ifma_ntt::plan_shape(a, b, ifma_ntt::Op::Mul);
            let fma_plan = fma_ntt::plan(a, b, fma_ntt::Op::Mul);
            if fma_plan.is_some() {
                assert!(
                    ifma_plan.is_some(),
                    "no IFMA plan for {shape:?} where the FMA planner has one"
                );
            }
        }
        // Squares.
        for n in [1400usize, 1900, 2048, 6000] {
            assert!(
                ifma_ntt::plan_shape(n, n, ifma_ntt::Op::Sqr).is_some(),
                "no IFMA square plan at {n} words"
            );
        }
    }
}

#[cfg(all(
    test,
    feature = "simd",
    target_arch = "x86_64",
    not(any(
        force_bits = "16",
        force_bits = "32",
        target_pointer_width = "16",
        target_pointer_width = "32"
    ))
))]
mod ifma_window_tests {
    use super::*;

    /// The IFMA-NTT window predicate: plan-level facts hold on any
    /// machine, routing facts only where the ISA is supported.
    #[test]
    fn test_ifma_balanced_candidate_windows() {
        // Plan-level (hardware-independent): feasible plans across the
        // balanced window, on power-of-two lengths.
        assert!(ifma_ntt::plan_shape(2800, 2800, ifma_ntt::Op::Mul).is_some());
        assert!(ifma_ntt::plan_shape(2, 2, ifma_ntt::Op::Mul).is_some());
        assert!(ifma_ntt::plan_shape(2896, 2896, ifma_ntt::Op::Mul).is_some());
        // Utilization floors of the plans themselves (hardware-independent):
        // 2800 words fills 97% of the len-8192 transform (heavily filled);
        // 1900 words of a square now fills 88% of the mixed len-6144
        // transform (the `{3 * 2^k}` family lifted it over the 7/10 floor
        // — before the mixed lengths it sat at 66% of len-8192).
        let plan_2800 = ifma_ntt::plan_shape(2800, 2800, ifma_ntt::Op::Mul).unwrap();
        assert!(plan_2800.utilized() && plan_2800.heavily_utilized());
        let plan_1900_sqr = ifma_ntt::plan_shape(1900, 1900, ifma_ntt::Op::Sqr).unwrap();
        assert!(plan_1900_sqr.heavily_utilized());

        // Routing at the default thresholds (balanced/squaring 2048,
        // band/asymmetry 1000 words — measured on the reference hardware,
        // see the threshold constants). On machines with an IFMA path the
        // windows route their measured ranges to the engine;
        // sub-threshold and below-the-utilization-floor shapes stay out
        // everywhere. The tuned (forced-low) windows are exercised end to
        // end by `tests/ifma_ntt.rs` and `tests/tuning.rs` through the
        // env overrides (process-global, so out of scope here).
        let supported = ifma_ntt::supported().is_some();
        for (shape, op) in [
            ((2800usize, 2800usize), Op::Mul),
            ((2048, 2048), Op::Mul),
            ((2048, 2048), Op::Sqr),
            ((2800, 2800), Op::Sqr),
        ] {
            let routed = ifma_balanced_candidate(shape.0, shape.1, op);
            let tier = candidate(shape.0, shape.1, op);
            if supported {
                assert!(routed.is_some(), "{shape:?} {op:?}: inside the measured window");
                assert!(matches!(tier, Some(TransformPlan::IfmaNtt(_))));
            } else {
                assert!(routed.is_none());
                assert!(!matches!(tier, Some(TransformPlan::IfmaNtt(_))));
            }
        }
        // Below the thresholds or under a utilization floor: never routed
        // on any machine (the rejection is a plan-level fact, independent
        // of the ISA).
        // Sub-threshold shapes stay out regardless of utilization (the
        // 1700-word product fills 80% of its mixed len-6144 transform and
        // the 1900-word square 88% of it — the `{3 * 2^k}` family lifted
        // both over the floors — but 1700/1900 sit below the 2048-word
        // balanced/squaring thresholds).
        for (shape, op) in [
            ((1400usize, 1400usize), Op::Mul),
            ((1700, 1700), Op::Mul),
            ((1900, 1900), Op::Sqr),
        ] {
            assert!(ifma_balanced_candidate(shape.0, shape.1, op).is_none());
            assert!(!matches!(candidate(shape.0, shape.1, op), Some(TransformPlan::IfmaNtt(_))));
        }

        // The chunked-territory arm (multiplication only): measured wins
        // from 3:1 up to the 20:1 bound, from the 1000-word band threshold
        // up; the beyond-bound ratios stay with the chunked engines on
        // every machine. (The former 1000x6000 utilization cliff — 62% of
        // len 16384 under the pure-power-of-two planner — is filled to 83%
        // by the mixed len-12288 and now sits inside the window; that
        // routing is unmeasured and needs a bench row on the reference
        // hardware.)
        let asym_cases = [
            ((3001usize, 1000usize), true), // 3:1, measured +4-9%
            ((4000, 1000), true),           // 4:1, measured +28%
            ((16000, 4000), true),          // 4:1, measured +40%
            ((48000, 8000), true),          // 6:1, measured ~tied
            ((80000, 4000), true),          // 20:1, the measured bound
            ((6000, 1000), true),           // 6:1, lifted over the floor by
            // the mixed len-12288 (82.9% fill; unmeasured — re-bench)
            ((100000, 2000), false), // 50:1: beyond the measured bound
        ];
        for ((la, lb), wins) in asym_cases {
            let routed = ifma_asym_candidate(la, lb, Op::Mul);
            let tier = candidate(la, lb, Op::Mul);
            if supported && wins {
                assert!(routed.is_some(), "{la}x{lb}: inside the measured asym window");
                assert!(matches!(tier, Some(TransformPlan::IfmaNtt(_))));
            } else {
                assert!(routed.is_none(), "{la}x{lb}: outside the asym window");
                assert!(!matches!(tier, Some(TransformPlan::IfmaNtt(_))));
            }
            // squares never route through the chunked-territory arm
            assert!(ifma_asym_candidate(la.max(lb), la.max(lb), Op::Sqr).is_none());
        }
        // The chunked-territory pipeline takes the shapes the single-shot
        // arm rejects: the 1000x6000 cliff (its own plan keeps every
        // chunk well-utilized) and the beyond-bound ratios, while the
        // in-window shapes were already claimed above and the holes stay
        // put. Squares never route here.
        let chunked_cases = [
            ((6000usize, 1000usize), true), // 6:1 cliff: -5% single-shot
            ((100000, 2000), true),         // 50:1: -26% single-shot
            ((100000, 1000), true),         // 100:1
            // 10:1: inside the chunked window too (the predicate is
            // window-only — at the tier level the asym arm claims these
            // well-utilized shapes first, tested in the asym_cases)
            ((40000, 4000), true),
            ((48000, 8000), true), // 6:1 well-utilized: the asym arm
            // claims it at the tier level, but the window predicate is
            // window-only and this shape is inside it
            ((3000, 1000), true), // 3:1 at the threshold, in-window
        ];
        for ((la, lb), wins) in chunked_cases {
            let routed = ifma_chunked_candidate(la, lb);
            let tier = candidate(la, lb, Op::Mul);
            if supported && wins {
                assert!(routed.is_some(), "{la}x{lb}: inside the chunked window");
                // the tier may route to either IFMA arm: the well-
                // utilized shapes inside the chunked window were already
                // claimed by the asym arm (tested in the asym_cases), the
                // cliffs reach the chunked pipeline
                assert!(
                    matches!(tier, Some(TransformPlan::IfmaChunked(_)))
                        || matches!(tier, Some(TransformPlan::IfmaNtt(_))),
                    "{la}x{lb}: tier routed {tier:?}"
                );
            } else {
                assert!(routed.is_none(), "{la}x{lb}: outside the chunked window");
                assert!(!matches!(tier, Some(TransformPlan::IfmaChunked(_))));
            }
        }
        // the band/asymmetry threshold serves the measured windows
        assert_eq!(crate::mul::threshold::ifma_ntt_mul(), 1_000);
    }
}
