//! Relative costs for ranking feasible balanced and chunked pipelines.

use super::plan::{plan_len, ChunkedPlan, Plan};
use crate::{arch::word::Word, mul::threshold};

/// Modular-multiply count of one transform of `len` points — the cost
/// unit the planner scores candidates with: `len/2 * log2(len)` for a
/// pure power-of-two length; for a mixed `3 * 2^k` length the radix-3
/// stage is netted against one radix-2 sub-stage:
/// `2*len/3 + len*(k-1)/2`.
///
/// This is a calibrated heuristic, not an executed-multiply count: the
/// sweeps do run a multiply on every butterfly (including the all-ones
/// innermost stage), and the radix-3 stage costs more than two multiplies
/// per triad. The offset between the two length families is what the
/// chunked planner's scoring was validated against (the measured shape
/// matrix of the chunked benchmark ranks correctly under it), so changing
/// the convention requires re-validating those plans.
pub(super) fn transform_mulmods(len: usize) -> u64 {
    if len % 3 == 0 {
        let k = (len / 3).trailing_zeros() as u64;
        (2 * len as u64 / 3) + (len as u64 * (k - 1) / 2)
    } else {
        (len as u64 / 2) * u64::from(len.trailing_zeros())
    }
}

/// Cost of one chunked plan on the planner's scale — the modular multiplies
/// of its chunk transforms: per prime, the short operand's forward transform
/// once plus a forward/inverse pair per full chunk, a transform of `len`
/// points costing [`transform_mulmods`] — plus the relative cost of the
/// tail re-dispatch ([`tail_dispatch_cost`]) when the chunking leaves a
/// tail. Every prime count scores on this one scale, so the plans of
/// different pipelines compare directly (the transform tier's chunked
/// candidate does exactly that).
pub(super) fn chunked_cost(la: usize, lb: usize, plan: &ChunkedPlan) -> u64 {
    let fulls = (la / plan.chunk_words) as u64;
    let mut cost = (plan.primes() as u64)
        .saturating_mul(1 + 2 * fulls)
        .saturating_mul(transform_mulmods(plan.len));
    let tail = la % plan.chunk_words;
    if tail > 0 {
        let (ta, tb) = if tail >= lb { (tail, lb) } else { (lb, tail) };
        cost = cost.saturating_add(tail_dispatch_cost(ta, tb));
    }
    cost
}

/// Relative cost of a plan's tail re-dispatch, on the scale of
/// [`chunked_cost`]. The tail `(ta, tb)` re-enters the
/// dispatcher as a fresh multiply; the estimate prices it as a
/// transform-based multiply at the integer NTT's 48-bit packing over two
/// primes, weighted by the per-butterfly work a one-shot multiply pays
/// and the chunk loop amortizes (pack, pointwise, CRT, write-back) plus
/// the tail's own dispatch overhead.
///
/// The weight is two-tier, measured on tail-sized multiplies: a tail at
/// or above the transform threshold re-enters as a full transform-tier
/// multiply whose fixed costs the chunk loop does not amortize — those
/// measured 1.5-3.5x above the flat 5/2 estimate (which steered large
/// shapes toward chunk+tail splits that whole-divisor alignments beat end
/// to end, by up to 52% at 108000x24000), so they carry 7/2. A smaller
/// tail re-enters the sub-transform ladder, which the flat 5/2 estimate
/// ranks correctly (the calibrated reference shape 600x100 measures 14%
/// faster with its chunk+tail plan than with the whole-divisor
/// alternative).
fn tail_dispatch_cost(ta: usize, tb: usize) -> u64 {
    let (ta, tb) = if ta >= tb { (ta, tb) } else { (tb, ta) };
    if ta == 0 {
        return 0;
    }
    let word_bits = u64::from(Word::BITS);
    let digits_a = (ta as u64 * word_bits + 47) / 48;
    let digits_b = (tb as u64 * word_bits + 47) / 48;
    let t = digits_a + digits_b - 1;
    let len = if let Some(l) = plan_len(t) {
        l as u64
    } else {
        return 0;
    };
    // A tail at or past the transform tier's floor pays a full
    // transform-tier multiply (see the doc above); a smaller one re-enters
    // the ladder, whose cost the flat 5/2 weight ranks correctly. The
    // floor is whichever transform engine is the tier's gate on this
    // build (the FMA-NTT where built, the SS FFT elsewhere; usize::MAX
    // where the tier is compiled out).
    let transform_floor = threshold::fma_ntt_mul().min(threshold::ss());
    let weight: u64 = if ta >= transform_floor { 7 } else { 5 };
    weight
        .saturating_mul(len / 2)
        .saturating_mul(u64::from(len.trailing_zeros()))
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
pub(super) fn pipeline_cost(plan: &Plan) -> f64 {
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

/// Whole-pipeline time of one balanced plan, in nanoseconds of the
/// calibration machine: [`pipeline_cost`] at `TRANSFORM_NS_PER_COST`
/// plus the size-proportional tail the candidate choice leaves out —
/// packing the operands, exporting the residues and the reconstruction.
///
/// The eight-prime pipeline is priced on all of it (see [`super::select::candidate`]):
/// its narrow 192-bit digits often make the eight transforms cheaper
/// than the pipeline the transform-only model picks, while its
/// eight-fold pack and export and the 400-bit reconstruction eat the
/// difference. Only the ratio between two pipelines matters, so the
/// absolute scale is free; the shape of each term was measured on the
/// kernel micro-benchmarks (Ryzen 5 7535U, AVX2, native codegen, fused
/// small-stage kernels): a pack costs per digit and prime, an export
/// per coefficient and prime, a reconstruction per coefficient.
pub(super) fn pipeline_time(plan: &Plan) -> f64 {
    /// Nanoseconds per unit of [`pipeline_cost`] (three `L`-point
    /// transforms per prime).
    const TRANSFORM_NS_PER_COST: f64 = 1.6;
    // Pack, nanoseconds per digit and prime, by digit width: the
    // 192-bit pack folds four 48-bit halves through three multiplies,
    // the 92-bit one runs the generic bit-slicing pack (five times the
    // others per digit), and the two-prime widths share one value.
    let pack_ns = match plan.b {
        192 => 1.87,
        92 => 5.4,
        64 => 0.91,
        _ => 1.0,
    };
    // Residue export, nanoseconds per coefficient and prime: the
    // eight-prime plan folds its reconstruction constant into the
    // vector round-trip, the others round each lane one by one.
    let export_ns = if plan.k == 8 { 0.26 } else { 1.0 };
    // Reconstruction, nanoseconds per coefficient: the more primes,
    // the wider the limbs and the more of them.
    let reconstruct_ns = match plan.k {
        8 => 32.3,
        4 => 13.2,
        3 => 7.9,
        _ => 6.0,
    };
    let (k, digits, t) = (plan.k as f64, (plan.m + plan.n) as f64, plan.t as f64);
    TRANSFORM_NS_PER_COST * pipeline_cost(plan)
        + pack_ns * k * digits
        + export_ns * k * t
        + reconstruct_ns * t
}
