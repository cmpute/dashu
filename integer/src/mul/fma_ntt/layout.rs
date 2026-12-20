//! Exact scratch for a selected plan and upper bounds for a range of inputs.

#[cfg(any(test, feature = "tuning"))]
use super::plan::plan;
use super::{
    ntt,
    plan::{plan_len, ChunkedPlan, Plan, MAX_DIGIT_BITS_TWO_PRIME, MAX_LEN_POINTS, MIN_DIGIT_BITS},
    Op,
};
use crate::{arch::word::Word, memory};
use alloc::alloc::Layout;
use core::mem;

/// Exact scratch budget of one [`super::add_signed_product`] or
/// [`super::square_into_zeroed`] call with this shape, or `None` when no plan
/// exists or the shape is too large to budget.
///
/// In `Word` units (64-bit words): the product (`la + lb`), the two primes'
/// residues (`2 * t`), the work arrays (`2 * len` for a multiplication, one
/// `len` for a square) and the twiddle workspace (`len / 2` for pure
/// lengths, `len - 1` for mixed-radix ones, where the fractional and
/// sub-stage tables coexist), plus the same 64-word safety margin the
/// integer NTT budget carries.
///
/// The dispatcher and the budget chain go through
/// [`crate::mul::transform::candidate`] and [`memory_requirement_plan`]
/// instead; this wrapper is for tests.
#[cfg(any(test, feature = "tuning"))]
pub(crate) fn memory_requirement(la_words: usize, lb_words: usize, op: Op) -> Option<Layout> {
    let plan = plan(la_words, lb_words, op)?;
    Some(memory_requirement_plan(&plan, la_words + lb_words))
}

/// Exact scratch layout of one call under this plan. Infallible: a feasible
/// plan bounds `t` and `len` by `2^32`, so the sum always fits.
pub(super) fn memory_requirement_plan(plan: &Plan, total_words: usize) -> Layout {
    // f64 and u64 slices both occupy one Word per element at 64-bit words.
    let lane_words = mem::size_of::<f64>() / mem::size_of::<Word>();
    // product + residues + work array A + twiddles + margin (the twiddle
    // workspace is len/2 for pure lengths and len-1 for mixed-radix ones,
    // where the fractional and sub-stage tables coexist).
    let mut total = total_words
        + plan.packing.primes() * plan.t
        + plan.len * lane_words
        + ntt::table_scratch_len(plan.len) * lane_words
        + 64;
    if plan.op == Op::Mul {
        // work array B, only for a plain multiplication
        total += plan.len * lane_words;
    }
    memory::array_layout::<Word>(total)
}

/// Monotone upper bound of `memory_requirement` over every shape with
/// total operand length `<= total_cap` words (the product region included).
///
/// At the narrowest digit width, `t <= ceil(64 * total_cap / 40)` because
/// `ceil(x) + ceil(y) - 1 <= ceil(x + y)`; the transform length is taken as
/// the next power of two above `t` (an actual plan may pick the shorter
/// mixed-radix length, which this bound safely overestimates), capped like
/// any plan. For a total of N >= 2 words, 4N residues cover every
/// packing, including the four-prime fallback to whole words. Two primes
/// need at most 2·ceil(64N/40), three or four at most 4N, and eight at
/// most 8·ceil(N/3) <= 4N. Each work array has at most `len_cap` lanes.
pub(crate) fn memory_requirement_envelope(total_cap: usize) -> Layout {
    // u128 so that even a `usize::MAX` cap cannot overflow the bit count;
    // the saturating conversion happens before the clamp, never after it.
    let bits = total_cap as u128 * u128::from(Word::BITS);
    let t_cap = u64::try_from((bits + 39) / 40)
        .unwrap_or(u64::MAX)
        .min(MAX_LEN_POINTS);
    let len_cap = t_cap.max(2).next_power_of_two().min(MAX_LEN_POINTS);
    let lane_words = mem::size_of::<f64>() / mem::size_of::<Word>();
    let residues = total_cap.saturating_mul(4).min(8 * MAX_LEN_POINTS as usize);
    let total_words = total_cap + residues + 3 * len_cap as usize * lane_words + 64;
    memory::array_layout::<Word>(total_words)
}

/// The spectra, stage tables and work arrays are dead when a partial
/// last chunk re-enters the dispatcher. Only the larger phase must fit.
pub(super) fn memory_requirement_chunked_plan(plan: &ChunkedPlan, la: usize, lb: usize) -> Layout {
    // f64 and u64 slices both occupy one Word per element at 64-bit words.
    let lane_words = mem::size_of::<f64>() / mem::size_of::<Word>();
    // spectra (k * len) + stage tables (2k * (len - 1)) + work array (len),
    // all f64; residues (k * t) and the per-chunk product (chunk_words +
    // lb), in Words.
    let k = plan.packing.primes();
    let own_words = (k * plan.len + 2 * k * (plan.len - 1) + plan.len) * lane_words
        + k * plan.t
        + plan.chunk_words
        + lb
        + 64;
    let own = memory::array_layout::<Word>(own_words);
    let tail = la % plan.chunk_words;
    if tail == 0 {
        return own;
    }
    // The tail re-dispatches through `add_signed_mul` exactly like the
    // integer NTT's chunk loop (see `add_signed_mul_split_into_chunks`).
    let (ta, tb) = if tail >= lb { (tail, lb) } else { (lb, tail) };
    let tail_layout = crate::mul::memory_chain_budget(ta, tb);
    memory::max_layout(own, tail_layout)
}

/// Scratch for the full chunks at any short side up to `smaller_cap`.
/// The transform tier bounds the tail separately under the same total
/// and short-side caps. Each candidate length is at most the transform
/// length for a chunk twice the short side. A chunk can use the full
/// capacity of that transform, including the padding above its base size.
pub(super) fn memory_requirement_chunked_envelope(smaller_cap: usize) -> Layout {
    let short_bits = smaller_cap as u128 * u128::from(Word::BITS);
    let bound = |k: usize, bits: u128, max_bits: u128| {
        // ceil(2x) + ceil(x) - 1 <= ceil(3x).
        let t = ((3 * short_bits + bits - 1) / bits).min(u128::from(MAX_LEN_POINTS));
        let len = plan_len(t as u64).unwrap();
        // At most len digits and k*len residues. The short operand
        // consumes at least one digit, so the chunk fits in len digits.
        let chunk = (len as u128 * max_bits / u128::from(Word::BITS)) as usize;
        let words = k * len + 2 * k * (len - 1) + len + k * len + chunk + smaller_cap + 64;
        memory::array_layout::<Word>(words)
    };
    memory::max_layout(
        bound(2, MIN_DIGIT_BITS.into(), MAX_DIGIT_BITS_TWO_PRIME.into()),
        bound(8, 192, 192),
    )
}
