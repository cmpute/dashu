//! Admission thresholds and cost comparisons for the transform tier.

use super::{
    cost::{chunked_cost, pipeline_cost, pipeline_time},
    layout::{memory_requirement_chunked_envelope, memory_requirement_envelope},
    plan::{
        plan, plan_chunked, plan_chunked_8, plan_eight_prime, plan_four_prime, plan_three_prime,
        ChunkedPlan, Packing, Plan,
    },
    FmaPlan, Op,
};
use crate::{
    memory,
    mul::{
        threshold, toom_4_2,
        transform::{is_chunked, CHUNKING_RATIO},
    },
};
use alloc::alloc::Layout;

/// The engine's plan for `a >= b` words when one of its windows claims
/// the shape: the chunked pipeline's, else the cheapest of the admitted
/// balanced pipelines under the cost model.
///
/// The candidate table holds the two-prime planner's widest feasible
/// width, the three-prime whole-word width, the four-prime 92-bit
/// width and the eight-prime 192-bit width; each is admitted by its own
/// window (the ladder-facing thresholds and utilization floors stay the
/// admission policy), and the transform cost of [`pipeline_cost`] picks
/// between the first three of the admitted ones. Where several windows
/// co-admit a shape the model routes by the transform lengths (the
/// extra primes pay wherever they halve the length); where none admits,
/// the shape falls to the Toom-4x2 band or the ladder as before — save
/// for a band shape past the band kernel's edge, which the three- or
/// four-prime pipeline takes instead ([`band_fill_in`], multiplication
/// only). The eight-prime pipeline is the exception to the
/// transform-only pricing: it takes a shape only where its
/// whole-pipeline time ([`pipeline_time`]) undercuts the pipeline picked
/// above by a margin. All the balanced windows admit squares alongside
/// products (issue #199), behind square floors of their own where the
/// measured ladders of the two operations part ways.
pub(in crate::mul) fn candidate(a: usize, b: usize, op: Op) -> Option<FmaPlan> {
    if op == Op::Mul {
        if let Some(plan) = chunked_candidate(a, b) {
            return Some(FmaPlan::Chunked(plan));
        }
    }
    let mut best = balanced_candidate(a, b, op);
    if let Some(plan) = eight_prime_window(a, b, op) {
        // Against the pipeline picked above, on the whole-pipeline
        // time; with no such pipeline (`best` is `None`) the ladder
        // or the band kernel is the alternative, and the window's
        // floor was measured against those.
        let takes = best.as_ref().map_or(true, |other| {
            pipeline_time(&plan) <= EIGHT_PRIME_MARGIN * pipeline_time(other)
        });
        if takes {
            best = Some(plan);
        }
    }
    // A band shape past the kernel's edge that nothing above admits
    // faces the ladder alone: the three- and four-prime pipelines
    // stand in. (Squares are never in the band.)
    if best.is_none() && op == Op::Mul {
        best = band_fill_in(a, b);
    }
    best.map(FmaPlan::Balanced)
}

/// The three- or four-prime plan for a shape of the Toom-4x2 band
/// (1.5:1 up to 2.5:1) past the band kernel's edge
/// ([`threshold::toom42_max`]) that no window admits: the cheaper of the
/// two by [`pipeline_cost`], each behind its own window's floor.
///
/// The three- and four-prime windows exempt the band by ratio alone,
/// leaving its shapes to the band kernel. Past the kernel's edge a band
/// shape can still fall through every window: the two-prime planner's
/// widest feasible width under its fill floors, the eight-prime pipeline
/// past its capacity (195498 words on the smaller side), and the
/// exemption for the other two. Such a shape was left to the Toom-4
/// ladder, whose recursion stays on the ladder throughout. On Ryzen 5
/// 7535U the 524288x262144 product measured 812 ms there against 80 ms
/// through the three-prime pipeline (a length-786432 transform, 99.999%
/// full). Every 2:1 shape with a power-of-two short side of 262144
/// words or more lands in that gap: it fills exactly 0.800 of its mixed
/// length, just under the two-prime window's 13/16. The fill-in only
/// ever runs where nothing else admits, so it leaves every other route
/// as it was. Its plans need no fill floor: like the eight-prime
/// window's, their lengths come from `plan_len`, which never fills a
/// transform below 2/3.
fn band_fill_in(a: usize, b: usize) -> Option<Plan> {
    if b <= threshold::toom42_max() || !toom_4_2::in_band(a, b) {
        return None;
    }
    [
        plan_three_prime(a, b, Op::Mul),
        plan_four_prime(a, b, Op::Mul),
    ]
    .into_iter()
    .zip([
        threshold::fma_ntt_three_prime(),
        threshold::fma_ntt_four_prime(),
    ])
    .filter(|(_, floor)| b >= *floor)
    .filter_map(|(plan, _)| plan)
    .reduce(|x, y| {
        if pipeline_cost(&y) < pipeline_cost(&x) {
            y
        } else {
            x
        }
    })
}

/// The cheapest balanced pipeline of the two-, three- and four-prime
/// windows under [`pipeline_cost`], or `None` when none of them admits
/// the shape.
fn balanced_candidate(a: usize, b: usize, op: Op) -> Option<Plan> {
    let mut best = two_prime_window(a, b, op);
    for plan in [three_prime_window(a, b, op), four_prime_window(a, b, op)]
        .into_iter()
        .flatten()
    {
        if best.map_or(true, |other| pipeline_cost(&plan) < pipeline_cost(&other)) {
            best = Some(plan);
        }
    }
    best
}

/// The fraction of another admitted pipeline's whole-pipeline time that
/// the eight-prime pipeline's may not exceed if it is to take the shape
/// (5% below): the margin the calibrated [`pipeline_time`] needs to
/// separate the measured wins from the ties. On Ryzen 5 7535U every
/// shape the model routes by it won end to end (7-34% against the
/// two-, three- and four-prime pipelines, 70-90% against the ladder
/// past the Toom-4x2 edge), and the shapes it declines — the
/// three-prime pipeline's full power-of-two lengths — measured within
/// 5% either way. The same margin ranks the chunked plans (see
/// [`chunked_candidate`]).
const EIGHT_PRIME_MARGIN: f64 = 0.95;

/// Scratch envelope of the engine over every product shape with total
/// length `<= total_cap` and smaller side `<= cap`.
pub(in crate::mul) fn envelope(total_cap: usize, cap: usize) -> Layout {
    // Any balanced shape within the caps whose smaller side reaches the
    // lowest (runtime-tunable) FMA-NTT threshold — the band,
    // balanced/low-utilization and squaring windows each carry one —
    // can be routed to the backend, including the chunk-loop tails
    // re-dispatched by the other wrappers. Its budget bound is
    // monotone in the total cap, so it dominates every such outcome;
    // below the lowest threshold no window can claim a shape, so the
    // gate takes the minimum across the seven (the three-, four- and
    // eight-prime windows share the same envelope). Raising one floor must
    // not strand a routed shape without budget.
    let fma_min = threshold::fma_ntt_mul()
        .min(threshold::fma_ntt_balanced())
        .min(threshold::fma_ntt_eight_prime_band())
        .min(threshold::fma_ntt_three_prime())
        .min(threshold::fma_ntt_four_prime())
        .min(threshold::fma_ntt_eight_prime())
        .min(crate::sqr::threshold::fma_ntt_sqr())
        .min(crate::sqr::threshold::fma_ntt_three_prime_sqr())
        .min(crate::sqr::threshold::fma_ntt_eight_prime_sqr());
    let mut best = memory::zero_layout();
    if cap >= fma_min {
        best = memory_requirement_envelope(total_cap);
    }
    // A chunked shape needs a >= CHUNKING_RATIO * b and a + b <= total_cap.
    let short = cap.min(total_cap / (CHUNKING_RATIO + 1));
    if short >= threshold::fma_ntt_chunked().min(threshold::fma_ntt_eight_prime()) {
        best = memory::max_layout(best, memory_requirement_chunked_envelope(short));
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
/// The Toom-4x2 band (1.5:1 to 2.5:1) is admitted like the slightly
/// unbalanced shapes — from `THRESHOLD_FMA_NTT_BALANCED_DEFAULT`, the fill
/// floors unchanged — although its shapes face that kernel rather than
/// the ladder: measured on Ryzen 5 7535U, the pipeline runs 22-62%
/// faster than the Toom-4x2 kernel on 18 band shapes from an 800-word
/// smaller side up (the eight-prime pipeline, faster still, takes most
/// of them through the cost model). Everything else the windows reject
/// measured slower than the default dispatch (down to 2.5x right after a
/// transform-length doubling).
fn two_prime_window(a: usize, b: usize, op: Op) -> Option<Plan> {
    // Squares are never in the band; the exemption keeps their window
    // exactly as calibrated.
    if !is_chunked(a, b) && (op == Op::Mul || !toom_4_2::in_band(a, b)) {
        let plan = plan(a, b, op)?;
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
/// the heavily unbalanced products (ratio >= 3), and the choice between
/// its two pipelines: the two-prime planner's adaptive plan (chunks of
/// narrow digits, a tail re-dispatched through the ladder) or the
/// eight-prime whole-divisor plan (`plan_chunked_8`, no tail).
///
/// The two score on the planner's one scale (`chunked_cost`:
/// the chunk transforms' modular multiplies plus the tail's relative
/// cost), and the eight-prime plan takes the shape when it comes out
/// [`EIGHT_PRIME_MARGIN`] below — measured on Ryzen 5 7535U over 42
/// chunked shapes: every routed plan won (4-44%) or tied (three ties
/// within 2%), and the margin kept out the shapes where the two are
/// level. Below the two-prime window's floor the eight-prime plan
/// stands alone against the chunked Toom-4 tier, from its own floor up
/// (46-55% faster at an 800-word short side).
fn chunked_candidate(a: usize, b: usize) -> Option<ChunkedPlan> {
    if !is_chunked(a, b) {
        return None;
    }
    let eight = if b >= threshold::fma_ntt_eight_prime() {
        plan_chunked_8(a, b)
    } else {
        None
    };
    if b < threshold::fma_ntt_chunked() {
        // Below the two-prime window's floor: the ladder is the
        // alternative, and the eight-prime floor was measured against it.
        return eight;
    }
    let Some(two) = plan_chunked(a, b) else {
        // Past the two-prime capacity: nothing to compare against.
        return eight;
    };
    match eight {
        None => Some(two),
        Some(eight) => {
            let cost_two = u128::from(chunked_cost(a, b, &two));
            let cost_eight = u128::from(chunked_cost(a, b, &eight));
            // `cost_eight <= EIGHT_PRIME_MARGIN * cost_two`, exactly.
            Some(if cost_eight * 20 <= 19 * cost_two {
                eight
            } else {
                two
            })
        }
    }
}

/// Admission window of the eight-prime 192-bit pipeline, `a >= b`
/// words: not chunked, from its floor up — the multiplication floors
/// (`THRESHOLD_FMA_NTT_EIGHT_PRIME_DEFAULT`, and the band floor in the
/// Toom-4x2 band) for products, `crate::sqr::threshold::
/// fma_ntt_eight_prime_sqr()` for squares.
///
/// Digits are whole 192-bit slices (`plan_eight_prime`), a
/// third of the three-prime pipeline's coefficient count, so the
/// lengths halve against every other pipeline's exactly past their
/// length doublings — at the price of eight transforms, an eight-fold
/// pack and export and a 400-bit reconstruction. Whether the pipeline
/// takes a shape another window admits is the cost model's decision on
/// the whole-pipeline time (see [`candidate`]); where no other window
/// admits, this window's floor alone decides, against whatever kernel
/// the shape otherwise gets. Measured on Ryzen 5 7535U, end to end:
/// 9.5-74% faster than the Toom-4 ladder from the floor up, at every
/// length family's minimum fill included (`plan_len` never fills a
/// transform below 2/3) — so there is no fill floor.
///
/// The Toom-4x2 band (1.5:1 to 2.5:1) is not exempt as it is from the
/// three- and four-prime windows, and has a floor of its own there: the
/// kernel those shapes otherwise get is the Toom-4x2 kernel, which this
/// pipeline pulls away from sooner than it does the ladder. Eighteen
/// band shapes with an 800-word smaller operand and up (ratios 2:1 and
/// 2.4:1) measured 39-70% faster on this pipeline than on that kernel
/// (1600x800: 39%, 4000x2000: 64%, 8000x4000: 69%), the margin growing
/// with the size as a transform's should, and 17 shapes at 600 to 750
/// words 19-45% (`THRESHOLD_FMA_NTT_EIGHT_PRIME_BAND_DEFAULT`; a
/// 600-word square against the ladder is a tie). Below the band floor
/// the band stays on its kernel; past the kernel's upper edge the
/// ladder stands in and the general floor applies. For squares the
/// pipeline clears the ladder by 13-17% at its 500-word floor and by
/// 7-39% at every calibrated size from 1100 words up, and the
/// product-calibrated cost model ranked it first — or within its 5%
/// margin of the measured first — at every calibrated square size up
/// to 22627 words (issue #199).
fn eight_prime_window(a: usize, b: usize, op: Op) -> Option<Plan> {
    let band = op == Op::Mul && b <= threshold::toom42_max() && toom_4_2::in_band(a, b);
    let floor = match op {
        Op::Mul => {
            if band {
                threshold::fma_ntt_eight_prime_band()
            } else {
                threshold::fma_ntt_eight_prime()
            }
        }
        Op::Sqr => crate::sqr::threshold::fma_ntt_eight_prime_sqr(),
    };
    if is_chunked(a, b) || b < floor {
        return None;
    }
    plan_eight_prime(a, b, op)
}

/// Admission window of the three-prime whole-word pipeline, `a >= b`
/// words, for products and squares alike.
///
/// The three-prime engine runs the convolution over `P0*P1*P2 ~ 2^150`
/// with one whole 64-bit word per digit (`plan_three_prime`),
/// so its coefficient count is far below the two-prime planner's — but
/// the third pipeline costs 50% more transforms, and its lengths are
/// pure powers of two. For products admission stays a plain rule:
/// from the `THRESHOLD_FMA_NTT_THREE_PRIME_DEFAULT` floor up, where the
/// two-prime planner's capacity is exhausted and the alternative is the
/// ladder. Whether the pipeline actually takes a co-admitted shape is
/// the cost model's decision (see [`candidate`]) — where the two-prime
/// window claims the shape the balance is the machine's (the
/// three-prime engine measured up to 43% slower right after a length
/// doubling and up to 27% faster at the perfectly filled lengths), and
/// the model prices exactly that trade by transform length.
///
/// A square packs one operand and runs one forward transform fewer per
/// prime, so the whole-word digits pay off far earlier than for a
/// product: from `crate::sqr::threshold::fma_ntt_three_prime_sqr()` up
/// the three-prime square beat the ladder by 23-40% (AMD Ryzen 5 7535U,
/// AVX2, native codegen) and outranks the two-prime square pipeline
/// wherever it wins — at 1536 words 26%, at 11300-16384 28-29%. The
/// same 5/8 fill floor applies (it is not binding: the whole-word
/// lengths come from `plan_len`, which never fills a transform below
/// 2/3).
///
/// Chunked shapes stay on the chunked pipeline: outside two shapes
/// (-70% at 13000x52000, -15% at 16384x49152) the plain three-prime
/// convolution measured 6-17% slower there, and two points are not an
/// interval. The Toom-4x2 band is the band kernel's; a band shape past
/// the kernel's edge that no window admits is [`band_fill_in`]'s.
fn three_prime_window(a: usize, b: usize, op: Op) -> Option<Plan> {
    if is_chunked(a, b) || toom_4_2::in_band(a, b) {
        return None;
    }
    let floor = match op {
        Op::Mul => threshold::fma_ntt_three_prime(),
        Op::Sqr => crate::sqr::threshold::fma_ntt_three_prime_sqr(),
    };
    if b < floor {
        return None;
    }
    let plan = plan_three_prime(a, b, op)?;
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
/// words: not chunked, not in the Toom-4x2 band, from
/// `THRESHOLD_FMA_NTT_FOUR_PRIME_DEFAULT` up for both operations, with
/// the same 5/8 power-of-two fill floor as the three-prime window.
/// Whether the pipeline takes the shape is the cost model's decision:
/// its widths (92-bit digits, `t ~ 1.39 * b` coefficients) halve the
/// transform length against both other pipelines exactly past their
/// power-of-two length doublings. For squares it stayed a ranked
/// runner-up through 22627 words on the calibration machine (the
/// eight-prime and three-prime pipelines covered the measured wins
/// first), so the window keeps the multiplication floor. A band shape
/// past the band kernel's edge that no window admits is
/// [`band_fill_in`]'s.
fn four_prime_window(a: usize, b: usize, op: Op) -> Option<Plan> {
    if is_chunked(a, b) || toom_4_2::in_band(a, b) {
        return None;
    }
    if b < threshold::fma_ntt_four_prime() {
        return None;
    }
    let plan = plan_four_prime(a, b, op)?;
    // The 92-bit width keeps the uniform 5/8 fill floor (its
    // competitor includes the two-prime pipeline, which the cost
    // model prices separately anyway). The whole-word fallback width
    // (b = 64) skips the floor entirely: it only fires past the
    // three-prime capacity ceiling, where the alternative is the
    // Toom-4 ladder — no floor needed there.
    if plan.packing == Packing::Four92 && plan.t * 8 < 5 * plan.len {
        return None;
    }
    Some(plan)
}

#[cfg(test)]
mod tests;
