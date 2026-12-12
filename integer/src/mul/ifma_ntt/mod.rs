//! IFMA-instruction backends.
//!
//! Currently one backend lives here: the two-prime NTT over the
//! `VPMADD52` lane kernels ([`transform`]), laid out like `mul::fma_ntt`
//! (`field` for the constants and lane kernels, `transform` for the
//! drivers, `isa` for the runtime instruction-set detection). The module
//! tree reserves room for the radix-2⁵² Karatsuba leaf/recursive kernels
//! of the same instruction family, which would share [`isa`] and the
//! packing helpers.
//! Exact integer multiplication/squaring via two radix-2 NTTs over the
//! Proth primes `p0 = 262131 * 2^32 + 1` and `p1 = 262125 * 2^32 + 1`
//! (both below `2^50`), with the modular arithmetic performed on the
//! `VPMADD52` lane kernels of [`field`] and the transforms driven
//! by [`transform`]. Eight (or four) butterflies run at once, one prime
//! pass after the other in the same scratch.
//!
//! Pipeline (multiplication): pack each operand into `2^b`-bit digits
//! (low first, `40 <= b <= 45`) directly into the zero-padded transform
//! arrays, forward-transform both spectra per prime with a shared per-stage
//! twiddle table ([`transform::forward_pair`]), multiply pointwise through
//! the Montgomery kernel (`x * y / R mod p` — the pipeline's single `R^-1`
//! factor), inverse-transform, and remove the accumulated factors
//! (`len * R^-1`) with one Montgomery pass by `c = R^2 * len^-1 mod p`
//! over the first `t` coefficients. The twiddle factors live in Montgomery
//! form and every table is generated through the same kernel in blocked
//! vector steps — no exact division anywhere in the pipeline; the cold
//! per-stage seeds and the two constants come from `num_modular`'s
//! `powm`/`mulm`/`invm` on `u64`. The first prime's residues are stored;
//! the second prime's pass combines the pairs by two-prime Garner on the
//! fly and writes each convolution coefficient into a zeroed product array
//! at its digit bit offset with carry ripple (reusing
//! [`crate::arch::shift_add::add_shifted_bits`]), which is then accumulated
//! into the caller's buffer. Squaring packs and transforms one operand
//! only.
//!
//! All lengths (digit counts, transform length) are powers of two or fit
//! `usize` by construction; the planner uses checked arithmetic
//! throughout. The prime passes are exact: every kernel requires
//! canonical residues, so no error accumulates anywhere — the backend is
//! as exact as the rest of the library.

pub(crate) mod field;
pub(crate) mod isa;
pub(crate) mod transform;

/// The fastest IFMA path this machine (and build) can execute, if any.
///
/// Cheap to call repeatedly: the underlying detection caches its answer.
#[inline]
pub(crate) fn supported() -> Option<isa::Isa> {
    isa::detect()
}

use crate::arch::word::{SignedWord, Word};
use crate::memory::{self, Memory};
use crate::{add, Sign};
use alloc::alloc::Layout;

use super::helpers;
use field::{Prime, INV_P0_MOD_P1, P0, P1, PRIMES, R};
use isa::Isa;
use num_modular::{ModularCoreOps, ModularUnaryOps};

/// Digit width bounds of the planner, in bits. Digits are canonical
/// residues of both primes automatically (`p > 2^49 >= 2^b`), so packing
/// needs no reduction.
pub(crate) const MIN_DIGIT_BITS: u32 = 40;
/// Widest digit under the two-prime capacity (`P0 * P1 ~ 2^100`).
pub(crate) const MAX_DIGIT_BITS_TWO_PRIME: u32 = 45;

/// Largest transform length (`len` counts points). The two-prime capacity
/// rejects operands long before this matters.
const MAX_LEN_POINTS: u64 = 1 << 32;

/// What the caller wants computed.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum Op {
    /// `c += sign * a * b`
    Mul,
    /// `out = a * a`, `out` pre-zeroed
    Sqr,
}

/// Transform parameters for one multiplication or square.
///
/// Only a function of the operand word lengths and [`Op`]; the executor
/// and the memory budget read identical numbers out of it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Plan {
    /// Digit width in bits (packed low digit first, zero-padded to `len`).
    pub(crate) b: u32,
    /// Digit count of the longer operand.
    pub(crate) m: usize,
    /// Digit count of the shorter operand.
    pub(crate) n: usize,
    /// Significant convolution coefficients: `m + n - 1`.
    pub(crate) t: usize,
    /// Transform length, `>= max(t, 2)` from the families `{2^j}` and
    /// `{3 * 2^j}`.
    pub(crate) len: usize,
    pub(crate) op: Op,
}

impl Plan {
    /// Moderately-filled transform (at least 5/8 of the coefficients
    /// significant). Below it the fixed `O(len log len)` transform cost
    /// dominates and the size-proportional kernels win — the same window
    /// shape the FMA-NTT measured on its hardware (see its module docs);
    /// the IFMA-specific values come from this backend's crossover bench.
    #[inline]
    pub(crate) fn utilized(&self) -> bool {
        self.t * 8 >= 5 * self.len
    }

    /// Heavily-filled transform (at least 7/10 significant): the tighter
    /// squaring window, mirroring the FMA-NTT's.
    #[inline]
    pub(crate) fn heavily_utilized(&self) -> bool {
        self.t * 10 >= 7 * self.len
    }
}

/// Select the transform parameters for operands of `la >= 0`, `lb >= 0`
/// words, or `None` when no digit width fits the two-prime capacity.
///
/// The digit widths are scanned from the widest down. Wider digits never
/// need a larger transform (fewer or equal coefficients) and minimize the
/// digit count — hence the pack, pointwise and CRT work — so the first
/// feasible width is simply the best. Feasibility means every
/// non-negative convolution coefficient fits the capacity:
/// `min(m, n) * (2^b - 1)^2 < P0 * P1` (checked in the division form to
/// avoid overflow). Unlike the FMA-NTT planner this version only produces
/// pure power-of-two lengths (the IFMA drivers below have no radix-3
/// stage yet), so a shape whose `t` sits just above a power of two may
/// fall through where the FMA-NTT would take it.
///
/// Unlike [`plan`], this is a pure function of the shape — the ISA
/// detection is not consulted — so the budget tests run on any machine.
/// Smallest transform length `>= t` from the two supported length
/// families `{2^j}` and `{3 * 2^j}` — the same families the FMA-NTT's
/// transform kernels support. The smaller candidate wins; ties go to the
/// pure power of two, whose butterflies are cheaper. Mixed lengths start
/// at `3 * 2` (`t <= 4` always lands on a pure length).
fn transform_len(t: u64) -> u64 {
    let p2 = t.max(2).checked_next_power_of_two().unwrap_or(u64::MAX);
    let s = ((t + 2) / 3)
        .max(2)
        .checked_next_power_of_two()
        .unwrap_or(u64::MAX);
    let l3 = s.saturating_mul(3);
    if l3 < p2 && l3 >= t {
        l3
    } else {
        p2
    }
}

/// Twiddle scratch (u64 slots) a single transform of `len` points needs:
/// `len / 2` for a pure power-of-two length (the per-stage column), the
/// two fractional regions plus the sub-stage column for a mixed one
/// (`2 * len / 3 + (len / 3) / 2 <= len - 1`).
fn tw_words(len: usize) -> usize {
    if len % 3 == 0 {
        len - 1
    } else {
        len / 2
    }
}

pub(crate) fn plan_shape(la_words: usize, lb_words: usize, op: Op) -> Option<Plan> {
    if la_words == 0 || lb_words == 0 {
        return None;
    }
    let la_bits = la_words as u64 * u64::from(Word::BITS);
    let lb_bits = lb_words as u64 * u64::from(Word::BITS);

    let capacity: u128 = (P0 as u128) * (P1 as u128);
    for b in (MIN_DIGIT_BITS..=MAX_DIGIT_BITS_TWO_PRIME).rev() {
        // ceil division, MSRV-friendly form
        let m = (la_bits + u64::from(b) - 1) / u64::from(b);
        let n = (lb_bits + u64::from(b) - 1) / u64::from(b);
        let t = m.checked_add(n)?.checked_sub(1)?;
        if t > MAX_LEN_POINTS {
            continue;
        }
        let len = transform_len(t);
        if len > MAX_LEN_POINTS {
            continue;
        }
        // min(m,n) * (2^b - 1)^2 < P  <=>  min(m,n) <= (P - 1) / (2^b - 1)^2
        let digit_max = (1u128 << b) - 1;
        let coeff_bound = (capacity - 1) / (digit_max * digit_max);
        if m.min(n) as u128 > coeff_bound {
            continue;
        }
        // The widest feasible width is simply the best: narrower widths
        // only grow the digit count. Every size fits `usize` from here:
        // t <= len <= 2^32 and the module is only built where pointers
        // are 64 bits wide (and sizes this large cannot be allocated).
        return Some(Plan {
            b,
            m: m as usize,
            n: n as usize,
            t: t as usize,
            len: len as usize,
            op,
        });
    }
    None
}

/// Two-prime Garner reconstruction of one coefficient:
/// `r0 + p0 * ((r1 - r0) * inv(p0 mod p1) mod p1)`, in u128 arithmetic.
#[inline]
pub(crate) fn garner_two(r0: u64, r1: u64) -> u128 {
    const P1_U: u128 = P1 as u128;
    let r0_u = r0 as u128;
    let r1_u = r1 as u128;
    // s = r0 mod p1: one conditional subtraction suffices (p0 < 2 * p1).
    let s = if r0_u >= P1_U { r0_u - P1_U } else { r0_u };
    let d = if r1_u >= s { r1_u - s } else { r1_u + P1_U - s };
    // d, inv01 < p1 < 2^50: the product fits u128 with room to spare.
    let u = d * u128::from(INV_P0_MOD_P1) % P1_U;
    r0_u + u128::from(P0) * u
}

/// Exact scratch budget of one [`add_signed_product`] or
/// [`square_into_zeroed`] call under this plan.
///
/// In `Word` units (64-bit words): the product (`la + lb`), the first
/// prime's residues (`t`), the transform arrays (`len` each; one for a
/// square), the twiddle scratch ([`tw_words`]), plus the same 64-word
/// safety margin the other engines' budgets carry. The prime passes run
/// sequentially in this space.
pub(crate) fn memory_requirement_plan(plan: &Plan, total_words: usize) -> Layout {
    let mut total = total_words + plan.t + plan.len * 2 + tw_words(plan.len) + 64;
    if plan.op == Op::Sqr {
        // a square transforms one operand instead of two
        total -= plan.len;
    }
    memory::array_layout::<Word>(total)
}

/// Monotone upper bound of the exact budget over every shape with total
/// operand length `<= total_cap` words (the product region included).
///
/// At the narrowest digit width, `t <= ceil(64 * total_cap / 40)` because
/// `ceil(x) + ceil(y) - 1 <= ceil(x + y)`; the transform length is the
/// planner's length-family selection at that `t` (capped like any plan),
/// and `transform_len` is monotone in `t`, so this overestimates every
/// actual plan's array needs. Sized for the multiplication layout, so it
/// also bounds the smaller squaring one. Monotone in `total_cap`, so it
/// also bounds the tail shapes that recursive chunked callers may
/// re-dispatch into this backend.
pub(crate) fn memory_requirement_envelope(total_cap: usize) -> Layout {
    // u128 so that even a `usize::MAX` cap cannot overflow the bit count;
    // the saturating conversion happens before the clamp, never after it.
    let bits = total_cap as u128 * u128::from(Word::BITS);
    let t_cap = u64::try_from((bits + u128::from(MIN_DIGIT_BITS) - 1) / u128::from(MIN_DIGIT_BITS))
        .unwrap_or(u64::MAX)
        .min(MAX_LEN_POINTS);
    let len_cap = transform_len(t_cap).min(MAX_LEN_POINTS) as usize;
    let total_words = total_cap
        .saturating_add(t_cap as usize)
        .saturating_add(2 * len_cap)
        .saturating_add(tw_words(len_cap))
        .saturating_add(64);
    memory::array_layout::<Word>(total_words)
}

// ---- chunked pipeline for heavily unbalanced products (ratio >= 3) ----
//
// The short operand's spectra are transformed once per prime and reused
// across every chunk of the long operand; the per-stage twiddle tables
// are built once per prime and reused too (persistent stage-major
// tables, see `transform::build_stage_tables`). This mirrors the
// FMA-NTT's chunked pipeline; it serves the shapes the single-shot
// engine's windows exclude — the transform-length cliffs (whose
// utilization the 5/8 floor rejects for one big convolution) and the
// extreme ratios beyond the measured 20:1 bound (where the single-shot
// working set outgrows the cache: at 50:1 the chunked FMA-NTT measured
// 26% ahead of the single-shot IFMA engine).

/// Transform parameters for one chunked (heavily unbalanced, ratio >= 3)
/// multiplication.
///
/// The short operand is packed and transformed once per prime; the long
/// operand is processed in chunks of `chunk_words` words, each chunk
/// convolved against the cached spectra at the same transform length.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct ChunkedPlan {
    /// Digit width in bits.
    pub(crate) b: u32,
    /// Digit count of one long-operand chunk.
    pub(crate) m: usize,
    /// Digit count of the short operand.
    pub(crate) n: usize,
    /// Significant convolution coefficients per chunk: `m + n - 1`.
    pub(crate) t: usize,
    /// Transform length, `>= max(t, 2)` from the families `{2^j}` and
    /// `{3 * 2^j}`.
    pub(crate) len: usize,
    /// Long-operand chunk size in words (`>= lb`, chosen jointly with
    /// `len` by the planner).
    pub(crate) chunk_words: usize,
}

/// Select the transform parameters for a chunked multiplication with
/// operands of `la >= 2 * lb >= lb` words, or `None` when no digit width
/// fits the two-prime capacity.
///
/// The digit width is the widest feasible one: it minimizes the digit
/// count (hence the pack/pointwise/CRT work) and maximizes the words any
/// transform length can hold. The chunk length and transform length are
/// then chosen jointly — inheriting the integer NTT's fixed `2 * lb`
/// chunking can push the chunk convolution just past a length doubling.
/// A chunk of `w` words at digit width `b` needs `ceil(64w/b) + n - 1`
/// convolution points, so a length `len` holds at most
/// `(len - n + 1) * b / 64` words per chunk; candidates are scored by
/// [`chunk_transform_butterflies`] plus the calibrated
/// [`tail_dispatch_cost`]. Unlike the FMA-NTT planner this version only
/// produces pure power-of-two lengths (the IFMA drivers have no radix-3
/// stage yet).
pub(crate) fn plan_chunked(la: usize, lb: usize) -> Option<ChunkedPlan> {
    if la == 0 || lb == 0 {
        return None;
    }
    let lb_bits = lb as u64 * u64::from(Word::BITS);
    let capacity: u128 = (P0 as u128) * (P1 as u128);

    for b in (MIN_DIGIT_BITS..=MAX_DIGIT_BITS_TWO_PRIME).rev() {
        let n = (lb_bits + u64::from(b) - 1) / u64::from(b);
        let digit_max = (1u128 << b) - 1;
        let coeff_bound = (capacity - 1) / (digit_max * digit_max);
        if n as u128 > coeff_bound {
            continue;
        }
        if let Some(plan) = best_chunked_shape(la, lb, b, n as usize) {
            return Some(plan);
        }
        // No shape at this width fits under MAX_LEN_POINTS; a narrower
        // width only produces more digits and a longer convolution, so
        // there is nothing to try below.
        return None;
    }
    None
}

/// Montgomery-multiply count of one transform of `len` points — the
/// planner's cost unit: `(len / 2) * log2(len)` radix-2 butterflies for
/// the power-of-two lengths this backend produces.
fn transform_mulmods(len: usize) -> u64 {
    debug_assert!(len.is_power_of_two());
    (len as u64 / 2) * u64::from(len.trailing_zeros())
}

/// Butterfly count of one plan's chunk transforms: per prime, the short
/// operand's forward transform once plus a forward/inverse pair per full
/// chunk, two primes in total; a transform of `len` points costs
/// `(len / 2) * log2(len)` radix-2 butterflies.
fn chunk_transform_butterflies(la: usize, chunk_words: usize, len: usize) -> u64 {
    let fulls = (la / chunk_words) as u64;
    2u64.saturating_mul(1 + 2 * fulls)
        .saturating_mul(transform_mulmods(len))
}

/// Relative cost of a plan's tail re-dispatch, on the butterfly scale of
/// [`chunk_transform_butterflies`]. The tail `(ta, tb)` re-enters the
/// dispatcher as a fresh multiply through the ladder; the estimate
/// prices it as a transform-based multiply at the integer NTT's 48-bit
/// packing over two primes, weighted by 5/2 for the per-butterfly work a
/// one-shot multiply pays and the chunk loop amortizes (pack, pointwise,
/// CRT, write-back). The 48-bit width and the 5/2 weight are the
/// FMA-NTT's calibrated constants, which rank its measured plans
/// correctly; they price this engine's identically-shaped tails.
fn tail_dispatch_cost(ta: usize, tb: usize) -> u64 {
    let (ta, tb) = if ta >= tb { (ta, tb) } else { (tb, ta) };
    if ta == 0 {
        return 0;
    }
    let word_bits = u64::from(Word::BITS);
    let digits_a = (ta as u64 * word_bits + 47) / 48;
    let digits_b = (tb as u64 * word_bits + 47) / 48;
    let t = digits_a + digits_b - 1;
    let len = t.max(2).next_power_of_two();
    5u64.saturating_mul(len / 2)
        .saturating_mul(u64::from(len.trailing_zeros()))
}

/// Best `(len, chunk_words)` pair at the given digit width, or `None`
/// when no candidate fits under [`MAX_LEN_POINTS`].
///
/// For each candidate length, three chunkings are considered: the
/// integer scheme's `2 * lb`, the length's full chunk capacity
/// `(len - n + 1) * b / 64` words, and an aligned equal-chunk split of
/// `la` (no tail). Scoring is by [`chunk_transform_butterflies`]; exact
/// ties prefer the larger chunk (fewer fixed per-chunk costs).
fn best_chunked_shape(la: usize, lb: usize, b: u32, n: usize) -> Option<ChunkedPlan> {
    let word_bits = u64::from(Word::BITS);
    let bits = u64::from(b);
    let (la64, lb64) = (la as u64, lb as u64);
    // Longest useful transform: the shortest power-of-two length past
    // the convolution of one 2*lb chunk (smaller chunks never need more
    // points).
    let m_base = (2 * lb64 * word_bits + bits - 1) / bits;
    let t_base = m_base.checked_add(n as u64)?.checked_sub(1)?;
    if t_base > MAX_LEN_POINTS {
        return None;
    }
    let len_max = t_base.max(2).next_power_of_two();

    let mut best: Option<(u64, ChunkedPlan)> = None;
    let mut consider = |len: u64, chunk: u64| {
        if chunk < lb64 || chunk > la64 {
            return; // chunk-callback contract, and at least one full chunk
        }
        let m = (chunk * word_bits + bits - 1) / bits;
        let t = m + n as u64 - 1;
        if t > len {
            return;
        }
        let mut score = chunk_transform_butterflies(la, chunk as usize, len as usize);
        let tail = la64 % chunk;
        if tail > 0 {
            let (ta, tb) = if tail >= lb64 {
                (tail, lb64)
            } else {
                (lb64, tail)
            };
            score = score.saturating_add(tail_dispatch_cost(ta as usize, tb as usize));
        }
        let plan = ChunkedPlan {
            b,
            m: m as usize,
            n,
            t: t as usize,
            len: len as usize,
            chunk_words: chunk as usize,
        };
        let better = match &best {
            None => true,
            Some((bs, bp)) => score < *bs || (score == *bs && plan.chunk_words > bp.chunk_words),
        };
        if better {
            best = Some((score, plan));
        }
    };

    let mut len = 2u64;
    while len <= len_max {
        if len + 1 >= n as u64 {
            // Maximum words one chunk may hold at this length.
            let cap = (len + 1 - n as u64) * bits / word_bits;
            consider(len, 2 * lb64); // the integer scheme's chunking
            consider(len, cap); // full capacity chunk
                                // Aligned chunking: equal chunks that divide `la` (no tail).
                                // cap == 0 means the length cannot hold a single word per
                                // chunk; checked arithmetic simply skips it.
            let fulls = cap
                .checked_sub(1)
                .and_then(|c| la64.checked_add(c))
                .and_then(|v| v.checked_div(cap));
            if let Some(fulls) = fulls {
                let chunk = la64 / fulls;
                if chunk * fulls == la64 {
                    consider(len, chunk);
                }
            }
        }
        len *= 2;
    }
    best.map(|(_, plan)| plan)
}

/// Exact scratch budget of one [`add_signed_product_chunked`] call with
/// this shape: the long-lived cached spectra and persistent stage
/// twiddle tables (both primes' b-hat plus a forward/inverse table
/// pair), the per-chunk residues, product, work array, plus the tail
/// re-dispatch budget (the chunk loop's tail re-enters the ladder while
/// the spectra stay alive, so it adds up).
pub(crate) fn memory_requirement_chunked_plan(plan: &ChunkedPlan, la: usize, lb: usize) -> Layout {
    // b-hat (2 * len) + stage tables (4 * (len - 1)) + work array (len),
    // all one Word per element at 64-bit words; residues (2 * t) and the
    // per-chunk product (chunk_words + lb), in Words.
    let own_words =
        (2 * plan.len + 4 * (plan.len - 1) + plan.len) + 2 * plan.t + plan.chunk_words + lb + 64;
    let own = memory::array_layout::<Word>(own_words);
    let tail = la % plan.chunk_words;
    if tail == 0 {
        return own;
    }
    // The tail re-dispatches through `add_signed_mul` exactly like the
    // integer NTT's chunk loop (see `add_signed_mul_split_into_chunks`).
    let (ta, tb) = if tail >= lb { (tail, lb) } else { (lb, tail) };
    let tail_layout = super::memory_chain_budget(ta, tb);
    memory::add_layout(own, tail_layout)
}

/// Monotone upper bound of [`memory_requirement_chunked_plan`] over every
/// chunked shape with smaller operand `<= smaller_cap` words (the bound
/// is independent of the total).
///
/// Every plan at this smaller side has `len <= len_cap` (the largest
/// candidate length is the `2 * smaller` chunk's convolution at the
/// narrowest digit width — the candidate lengths never exceed it) and
/// `chunk_words <= cc`: a chunk of `w` words needs
/// `ceil(64 w / b) + n - 1 <= len` points at digit width `b <= 45`, so
/// `w <= (len_cap + 1) * 45 / 64`. Both bounds depend only on the
/// smaller side, so the envelope is independent of (and monotone in) the
/// total.
///
/// The tail `(ta, tb)` re-dispatches through the ladder with
/// `ta < cc, tb <= smaller_cap`; its own sides can still sit at a ratio
/// of 3 or more, so one nested chunked level is modeled explicitly.
/// Deeper nesting is guarded empirically rather than by chunk geometry
/// alone: an exhaustive sweep of the exact dispatch chain (a in
/// `[3b, 5b)`, b in `[1000, 12500]`, ~22M shapes) never nested a chunked
/// pipeline more than one level, and the envelope-dominance tests
/// re-check the sampled shapes against this envelope on every build. The
/// exact per-shape budgets recurse through the whole chain and are exact
/// at any depth; only this closed-form envelope leans on the sweep. One
/// nested plan's own budget plus the chunk-free envelope therefore
/// dominates the swept shapes, and level 0's own budget is alive through
/// both, giving `own + (own + plain)`.
pub(crate) fn memory_requirement_chunked_envelope(smaller_cap: usize) -> Layout {
    let bits_cap = smaller_cap as u128 * 3 * u128::from(Word::BITS);
    let t_cap =
        u64::try_from((bits_cap + u128::from(MIN_DIGIT_BITS) - 1) / u128::from(MIN_DIGIT_BITS))
            .unwrap_or(u64::MAX)
            .min(MAX_LEN_POINTS);
    let len_cap = t_cap.max(2).next_power_of_two().min(MAX_LEN_POINTS);
    let cc = u64::try_from(
        u128::from(len_cap.saturating_add(1)) * u128::from(MAX_DIGIT_BITS_TWO_PRIME)
            / u128::from(Word::BITS),
    )
    .unwrap_or(u64::MAX);
    // b-hat (2*len) + stage tables (4*len) + work array (len); residues
    // (2*t), the chunk product (chunk + smaller), slack.
    let own_words = (2 * len_cap + 4 * len_cap + len_cap) as usize
        + t_cap as usize * 2
        + cc.saturating_add(smaller_cap as u64) as usize
        + 64;
    let own = memory::array_layout::<Word>(own_words);
    let plain = super::memory_chain_budget_envelope_without_chunked(
        usize::try_from(cc.saturating_add(smaller_cap as u64)).unwrap_or(usize::MAX),
        smaller_cap,
    );
    memory::add_layout(own, memory::add_layout(own, plain))
}

/// `c += sign * a * b` under the given chunked plan (`a >= 2 * b` words
/// as presented to [`plan_chunked`]).
///
/// The short operand's spectra are transformed once per prime and reused
/// across all chunks of the long operand; the persistent per-prime
/// stage twiddle tables are built once and reused by every transform.
/// Each chunk convolution is reconstructed through the two-prime Garner
/// and accumulated into its slice of `c` at the chunk's bit offset; the
/// tail re-dispatches through the ladder. Returns the carry/borrow of
/// the accumulation.
#[must_use]
pub(crate) fn add_signed_product_chunked(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    plan: &ChunkedPlan,
    memory: &mut Memory<'_>,
) -> SignedWord {
    debug_assert!(c.len() == a.len() + b.len());
    debug_assert!(a.len() >= b.len());
    // The plan must describe exactly these operand lengths.
    debug_assert_eq!(
        crate::mul::ntt::coeff_count(plan.chunk_words as u64 * u64::from(Word::BITS), plan.b),
        plan.m
    );
    debug_assert_eq!(
        crate::mul::ntt::coeff_count(b.len() as u64 * u64::from(Word::BITS), plan.b),
        plan.n
    );
    if crate::mul::ntt::bit_len(a) == 0 || crate::mul::ntt::bit_len(b) == 0 {
        return 0;
    }
    let Some(isa) = supported() else {
        unreachable!("chunked plans are only routed when the ISA is supported")
    };
    let len = plan.len;

    let prod_words = plan.chunk_words + b.len();
    let (b_hat, mut mem) = memory.allocate_slice_fill::<u64>(2 * plan.len, 0);
    // Persistent stage-major twiddle tables, one forward/inverse pair per
    // prime: built once and reused by every chunk (and by the b-hat
    // transforms).
    let (tables, mut mem) = mem.allocate_slice_fill::<u64>(4 * (plan.len - 1), 0);
    let (residues, mut mem) = mem.allocate_slice_fill::<u64>(2 * plan.t, 0);
    let (prod, mut mem) = mem.allocate_slice_fill::<Word>(prod_words, 0);
    let (work_a, mut mem) = mem.allocate_slice_fill::<u64>(plan.len, 0);
    let (b_hat0, b_hat1) = b_hat.split_at_mut(plan.len);
    let (fwd0, rest) = tables.split_at_mut(plan.len - 1);
    let (inv0, rest) = rest.split_at_mut(plan.len - 1);
    let (fwd1, inv1) = rest.split_at_mut(plan.len - 1);
    debug_assert_eq!(inv1.len(), plan.len - 1);
    // The pipeline's scaling constants (see the balanced pipeline): one
    // per prime, reused across the whole chunk loop.
    let mut c_consts = [0u64; 2];
    for (pi, &prime) in PRIMES.iter().enumerate() {
        let linv = (plan.len as u64)
            .invm(&prime.p)
            .expect("len < p is invertible");
        c_consts[pi] = R.mulm(&R, &prime.p).mulm(&linv, &prime.p);
        let (fwd, inv) = if pi == 0 {
            (&mut fwd0[..], &mut inv0[..])
        } else {
            (&mut fwd1[..], &mut inv1[..])
        };
        transform::build_stage_tables(fwd, inv, len, prime, isa);
    }

    // Transform the short operand once per prime; the spectra stay alive
    // (and are reused) across the whole chunk loop.
    for (pi, &prime) in PRIMES.iter().enumerate() {
        let b_hat_pi = if pi == 0 {
            &mut b_hat0[..]
        } else {
            &mut b_hat1[..]
        };
        crate::arch::pack::pack(b_hat_pi, b, plan.b, plan.len);
        let fwd = if pi == 0 { &fwd0[..] } else { &fwd1[..] };
        transform::forward_with_table(b_hat_pi, len, prime, isa, fwd);
    }

    // Each chunk's product is reconstructed into the fresh per-chunk
    // `prod` at local bit offsets and accumulated into the callback's
    // `c_slice`, which the split helper already positions at the chunk's
    // stride.
    let mut chunk_loop = |c_slice: &mut [Word],
                          sign: Sign,
                          a_chunk: &[Word],
                          _b: &[Word],
                          _mem: &mut Memory|
     -> SignedWord {
        if crate::mul::ntt::bit_len(a_chunk) == 0 {
            return 0;
        }
        for (pi, &prime) in PRIMES.iter().enumerate() {
            crate::arch::pack::pack(work_a, a_chunk, plan.b, plan.len);
            let fwd = if pi == 0 { &fwd0[..] } else { &fwd1[..] };
            transform::forward_with_table(work_a, len, prime, isa, fwd);
            let b_hat_pi = if pi == 0 { &b_hat0[..] } else { &b_hat1[..] };
            transform::pointwise_mul(work_a, b_hat_pi, prime, isa);
            let inv = if pi == 0 { &inv0[..] } else { &inv1[..] };
            transform::inverse_with_table(work_a, len, prime, isa, inv);
            transform::scale(work_a, plan.t, c_consts[pi], prime, isa);
            // Cyclic convolution of zero-padded digits: coefficients at
            // or past `t` are exactly zero.
            debug_assert!(work_a[plan.t..].iter().all(|&x| x == 0));
            residues[pi * plan.t..(pi + 1) * plan.t].copy_from_slice(&work_a[..plan.t]);
        }
        prod.fill(0);
        write_garner(&residues[..plan.t], &residues[plan.t..], plan.t, plan.b, prod);
        add::add_signed_in_place(c_slice, sign, prod)
    };
    helpers::add_signed_mul_split_into_chunks(
        c,
        sign,
        a,
        b,
        plan.chunk_words,
        &mut mem,
        &mut chunk_loop,
    )
}

/// One scratch block of a single call, carved from the bump allocator in
/// exactly the order [`memory_requirement_plan`] reserves it for: the
/// zeroed product, the first prime's residues, the transform arrays, and
/// the stage twiddle columns.
struct Scratch<'a> {
    prod: &'a mut [Word],
    residues: &'a mut [u64],
    work_a: &'a mut [u64],
    /// Only used by a multiplication; a square leaves it untouched.
    work_b: &'a mut [u64],
    tw: &'a mut [u64],
}

/// One prime pass of the multiplication pipeline: (re)pack both operands,
/// forward-transform both spectra, pointwise-Montgomery, inverse-transform,
/// scale, and either store the residues (first prime) or Garner-combine
/// into `prod` (second prime).
///
/// SAFETY: `isa` must come from the runtime detection.
unsafe fn run_prime_mul(
    a: &[Word],
    b: &[Word],
    prime: Prime,
    first: bool,
    plan: &Plan,
    isa: Isa,
    scratch: &mut Scratch<'_>,
) {
    let Scratch {
        prod,
        residues,
        work_a,
        work_b,
        tw,
    } = scratch;
    let len = plan.len;
    // The pipeline's scaling constant: the pointwise stage carries `R^-1`,
    // the unnormalized inverse DIT carries `len`, and the Montgomery
    // kernel divides by `R`, so `c = R^2 * len^-1` maps the scaled array
    // onto the plain convolution coefficients. Cold path, via
    // `num_modular`.
    let linv = (plan.len as u64)
        .invm(&prime.p)
        .expect("len < p is invertible");
    let c = R.mulm(&R, &prime.p).mulm(&linv, &prime.p);
    // Pack low digit first, zero-padding to the full transform length;
    // digits < 2^45 < p are canonical residues as packed. The transforms
    // consume the arrays, so each pass repacks from the source words.
    crate::arch::pack::pack(work_a, a, plan.b, plan.len);
    crate::arch::pack::pack(work_b, b, plan.b, plan.len);
    transform::forward_pair(work_a, work_b, len, prime, isa, tw);
    transform::pointwise_mul(work_a, work_b, prime, isa);
    transform::inverse_dit(work_a, len, prime, isa, tw);
    transform::scale(work_a, plan.t, c, prime, isa);
    // Cyclic convolution of zero-padded digits: coefficients at or past
    // `t` are exactly zero (i + j <= t - 1 < len never wraps).
    debug_assert!(work_a[plan.t..].iter().all(|&x| x == 0));
    if first {
        residues[..plan.t].copy_from_slice(&work_a[..plan.t]);
    } else {
        write_garner(residues, work_a, plan.t, plan.b, prod);
    }
}

/// The second prime's Garner combine: one reconstructed coefficient per
/// digit offset, with carry ripple into `prod`.
fn write_garner(r0s: &[u64], r1s: &[u64], t: usize, b: u32, prod: &mut [Word]) {
    for (k, (&r0, &r1)) in r0s[..t].iter().zip(&r1s[..t]).enumerate() {
        let ck = garner_two(r0, r1);
        debug_assert!(
            ck < (P0 as u128) * (P1 as u128),
            "coefficient must fit the two-prime capacity"
        );
        crate::arch::shift_add::add_shifted_bits(
            prod,
            &[ck as u64, (ck >> 64) as u64],
            k as u64 * b as u64,
        );
    }
}

/// `c += sign * a * b` under the given plan; `c` has length
/// `a.len() + b.len()` and may already carry a value (the product is
/// accumulated with the sign, returning the carry/borrow).
#[must_use]
pub(crate) fn add_signed_product(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    plan: &Plan,
    memory: &mut Memory<'_>,
) -> SignedWord {
    debug_assert!(c.len() == a.len() + b.len());
    // The plan must describe exactly these operand lengths.
    debug_assert_eq!(
        crate::mul::ntt::coeff_count(a.len() as u64 * u64::from(Word::BITS), plan.b),
        plan.m
    );
    debug_assert_eq!(
        crate::mul::ntt::coeff_count(b.len() as u64 * u64::from(Word::BITS), plan.b),
        plan.n
    );
    // Reachable when callers pass conservatively-sized slices (e.g.
    // modular residues with leading zeros): a zero operand changes nothing.
    if crate::mul::ntt::bit_len(a) == 0 || crate::mul::ntt::bit_len(b) == 0 {
        return 0;
    }
    let Some(isa) = supported() else {
        unreachable!("ifma plans are only routed when the ISA is supported")
    };
    let prod_len = a.len() + b.len();

    let (prod, mut mem) = memory.allocate_slice_fill::<Word>(prod_len, 0);
    let (residues, mut mem) = mem.allocate_slice_fill::<u64>(plan.t, 0);
    let (work_a, mut mem) = mem.allocate_slice_fill::<u64>(plan.len, 0);
    let (work_b, mut mem) = mem.allocate_slice_fill::<u64>(plan.len, 0);
    let (tw, _mem) = mem.allocate_slice_fill::<u64>(tw_words(plan.len), 0);

    let mut scratch = Scratch {
        prod,
        residues,
        work_a,
        work_b,
        tw,
    };
    for (pi, &prime) in PRIMES.iter().enumerate() {
        // SAFETY: `isa` comes from the runtime detection.
        unsafe {
            run_prime_mul(a, b, prime, pi == 0, plan, isa, &mut scratch);
        }
    }

    add::add_signed_in_place(c, sign, prod)
}

/// `out = a * a` under the given plan; `out` must be pre-zeroed with
/// length `2 * a.len()`.
#[must_use]
pub(crate) fn square_into_zeroed(
    out: &mut [Word],
    a: &[Word],
    plan: &Plan,
    memory: &mut Memory<'_>,
) -> SignedWord {
    debug_assert!(out.len() == 2 * a.len());
    debug_assert!(out.iter().all(|&v| v == 0));
    if crate::mul::ntt::bit_len(a) == 0 {
        return 0;
    }
    let Some(isa) = supported() else {
        unreachable!("ifma plans are only routed when the ISA is supported")
    };
    let prod_len = out.len();

    let (prod, mut mem) = memory.allocate_slice_fill::<Word>(prod_len, 0);
    let (residues, mut mem) = mem.allocate_slice_fill::<u64>(plan.t, 0);
    let (work_a, mut mem) = mem.allocate_slice_fill::<u64>(plan.len, 0);
    let (tw, _mem) = mem.allocate_slice_fill::<u64>(tw_words(plan.len), 0);

    let len = plan.len;
    for (pi, &prime) in PRIMES.iter().enumerate() {
        // The pipeline's scaling constant (see `run_prime_mul`).
        let linv = (plan.len as u64)
            .invm(&prime.p)
            .expect("len < p is invertible");
        let c = R.mulm(&R, &prime.p).mulm(&linv, &prime.p);
        crate::arch::pack::pack(work_a, a, plan.b, plan.len);
        transform::forward(work_a, len, prime, isa, tw);
        transform::pointwise_sqr(work_a, prime, isa);
        transform::inverse_dit(work_a, len, prime, isa, tw);
        transform::scale(work_a, plan.t, c, prime, isa);
        debug_assert!(work_a[plan.t..].iter().all(|&x| x == 0));
        if pi == 0 {
            residues[..plan.t].copy_from_slice(&work_a[..plan.t]);
        } else {
            write_garner(residues, work_a, plan.t, plan.b, prod);
        }
    }

    add::add_signed_in_place(out, Sign::Positive, prod)
}

#[cfg(test)]
mod tests {
    use super::*;
    use alloc::vec;
    use alloc::vec::Vec;
    use num_modular::{ModularCoreOps, ModularUnaryOps};

    /// Deterministic pseudo-random generator (no external dependencies).
    fn lcg(state: &mut u64) -> u64 {
        *state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        *state >> 16
    }

    /// Random words, no all-zero word (a zero operand would take the
    /// early-exit path this test wants to exercise past).
    fn random_words(n: usize, state: &mut u64) -> Vec<Word> {
        (0..n)
            .map(|_| {
                let v = lcg(state);
                if v == 0 {
                    1
                } else {
                    v
                }
            })
            .collect()
    }

    /// Schoolbook oracle on 64-bit words (exact, no big-multiplication
    /// dependency on the library under test).
    fn schoolbook_mul(a: &[Word], b: &[Word]) -> Vec<Word> {
        let mut out = vec![0 as Word; a.len() + b.len()];
        for (i, &x) in a.iter().enumerate() {
            let mut carry: u128 = 0;
            for (j, &y) in b.iter().enumerate() {
                let t = x as u128 * y as u128 + out[i + j] as u128 + carry;
                out[i + j] = t as u64;
                carry = t >> 64;
            }
            let mut k = i + b.len();
            while carry != 0 {
                let t = out[k] as u128 + carry;
                out[k] = t as u64;
                carry = t >> 64;
                k += 1;
            }
        }
        out
    }

    fn run_mul_scalar_model(a: &[Word], b: &[Word], plan: &Plan) -> Vec<Word> {
        use field::mont_scalar;
        use transform::{forward_dif_model, inverse_dit_model, pointwise_mul_model};
        let len = plan.len;
        let mut prod = vec![0 as Word; a.len() + b.len()];
        let mut residues = vec![0u64; plan.t];
        let mut work_a = vec![0u64; plan.len];
        let mut work_b = vec![0u64; plan.len];
        let mut tw = vec![0u64; tw_words(plan.len)];
        for (pi, &prime) in PRIMES.iter().enumerate() {
            // the pipeline's scaling constant (see `run_prime_mul`)
            let linv = (plan.len as u64).invm(&prime.p).expect("invertible");
            let c = R.mulm(&R, &prime.p).mulm(&linv, &prime.p);
            crate::arch::pack::pack(&mut work_a, a, plan.b, plan.len);
            crate::arch::pack::pack(&mut work_b, b, plan.b, plan.len);
            forward_dif_model(&mut work_a, len, prime, &mut tw);
            forward_dif_model(&mut work_b, len, prime, &mut tw);
            pointwise_mul_model(&mut work_a, &work_b, prime);
            inverse_dit_model(&mut work_a, len, prime, &mut tw);
            for x in work_a[..plan.t].iter_mut() {
                *x = mont_scalar(prime.p, prime.pinv, *x, c);
            }
            debug_assert!(work_a[plan.t..].iter().all(|&x| x == 0));
            if pi == 0 {
                residues.copy_from_slice(&work_a[..plan.t]);
            } else {
                for k in 0..plan.t {
                    let ck = garner_two(residues[k], work_a[k]);
                    crate::arch::shift_add::add_shifted_bits(
                        &mut prod,
                        &[ck as u64, (ck >> 64) as u64],
                        k as u64 * plan.b as u64,
                    );
                }
            }
        }
        prod
    }

    fn run_sqr_scalar_model(a: &[Word], plan: &Plan) -> Vec<Word> {
        use field::mont_scalar;
        use transform::{forward_dif_model, inverse_dit_model, pointwise_sqr_model};
        let len = plan.len;
        let mut prod = vec![0 as Word; 2 * a.len()];
        let mut residues = vec![0u64; plan.t];
        let mut work_a = vec![0u64; plan.len];
        let mut tw = vec![0u64; tw_words(plan.len)];
        for (pi, &prime) in PRIMES.iter().enumerate() {
            // the pipeline's scaling constant (see `run_prime_mul`)
            let linv = (plan.len as u64).invm(&prime.p).expect("invertible");
            let c = R.mulm(&R, &prime.p).mulm(&linv, &prime.p);
            crate::arch::pack::pack(&mut work_a, a, plan.b, plan.len);
            forward_dif_model(&mut work_a, len, prime, &mut tw);
            pointwise_sqr_model(&mut work_a, prime);
            inverse_dit_model(&mut work_a, len, prime, &mut tw);
            for x in work_a[..plan.t].iter_mut() {
                *x = mont_scalar(prime.p, prime.pinv, *x, c);
            }
            debug_assert!(work_a[plan.t..].iter().all(|&x| x == 0));
            if pi == 0 {
                residues.copy_from_slice(&work_a[..plan.t]);
            } else {
                for k in 0..plan.t {
                    let ck = garner_two(residues[k], work_a[k]);
                    crate::arch::shift_add::add_shifted_bits(
                        &mut prod,
                        &[ck as u64, (ck >> 64) as u64],
                        k as u64 * plan.b as u64,
                    );
                }
            }
        }
        prod
    }

    #[test]
    fn test_plan_shapes() {
        // Smallest shape: 64 bits per side -> 2 digits of 45 bits, t = 3,
        // len 4.
        let plan = plan_shape(1, 1, Op::Mul).expect("feasible");
        assert_eq!((plan.b, plan.m, plan.n, plan.t, plan.len), (45, 2, 2, 3, 4));
        // Square of one word.
        let plan = plan_shape(1, 1, Op::Sqr).expect("feasible");
        assert_eq!(plan.len, 4);
        // Lengths come from the `{2^j} U {3 * 2^j}` families throughout
        // the sweep.
        for la in 1..=64usize {
            for lb in 1..=la {
                let plan = plan_shape(la, lb, Op::Mul).expect("feasible in sweep");
                assert!(plan.len.is_power_of_two() || plan.len % 3 == 0);
                assert_eq!(plan.t, plan.m + plan.n - 1);
                assert!(plan.len >= plan.t);
                // Digit counts match the packing.
                let m_expect =
                    (la as u64 * u64::from(Word::BITS) + u64::from(plan.b) - 1) / u64::from(plan.b);
                assert_eq!(plan.m as u64, m_expect);
            }
        }
        assert_eq!(plan_shape(0, 5, Op::Mul), None);
        assert_eq!(plan_shape(5, 0, Op::Mul), None);
        // The capacity eventually rejects the widest digits, but some
        // width always fits a shape the transform tier can reach.
        assert!(plan_shape(720, 720, Op::Mul).is_some());
    }

    #[test]
    fn test_garner_boundaries() {
        // s = r0 mod p1 with p0 < 2 * p1: both branches of the conditional
        // subtraction must appear and reconstruct exactly.
        let cases = [
            (0u64, 0u64),
            (P0 - 1, P1 - 1),
            (P1, 0), // r0 crosses p1
            (P1 - 1, P1 - 1),
            (P0 - 1, 0),
        ];
        for (r0, r1) in cases {
            let ck = garner_two(r0, r1);
            assert_eq!(ck % u128::from(P0), u128::from(r0));
            assert_eq!(ck % u128::from(P1), u128::from(r1));
        }
        // Random values below the capacity reconstruct from their residues.
        let mut state = 0xdead_d00d_f00d_1234u64;
        for _ in 0..1_000 {
            let v = u128::from(lcg(&mut state)) * u128::from(lcg(&mut state))
                % ((P0 as u128) * (P1 as u128));
            let (r0, r1) = ((v % u128::from(P0)) as u64, (v % u128::from(P1)) as u64);
            assert_eq!(garner_two(r0, r1), v);
        }
    }

    #[test]
    fn test_budget_is_exact_for_sweep() {
        for la in 1..=64usize {
            for lb in 1..=la {
                for op in [Op::Mul, Op::Sqr] {
                    let plan = plan_shape(la, lb, op).expect("feasible in sweep");
                    let total = if op == Op::Mul { la + lb } else { 2 * la };
                    let layout = memory_requirement_plan(&plan, total);
                    let expected_len = match op {
                        Op::Mul => total + plan.t + 2 * plan.len + tw_words(plan.len) + 64,
                        Op::Sqr => total + plan.t + plan.len + tw_words(plan.len) + 64,
                    };
                    assert_eq!(layout.size(), expected_len * core::mem::size_of::<Word>());
                }
            }
        }
    }

    #[test]
    fn test_envelope_covers_exact_budget() {
        for la in 1..=96usize {
            for lb in 1..=la {
                let plan = plan_shape(la, lb, Op::Mul).expect("feasible in sweep");
                let exact = memory_requirement_plan(&plan, la + lb);
                let env = memory_requirement_envelope(la + lb);
                assert!(
                    env.size() >= exact.size(),
                    "envelope {} < exact {} at {}x{}",
                    env.size(),
                    exact.size(),
                    la,
                    lb
                );
            }
        }
        // Monotone in the cap.
        let mut prev = 0usize;
        for cap in [64, 128, 256, 512, 1024, 2048, 4096, 8192] {
            let env = memory_requirement_envelope(cap).size();
            assert!(env >= prev);
            prev = env;
        }
    }

    #[test]
    fn test_scalar_model_mul_matches_schoolbook() {
        let mut state = 0xabcd_ef01_2345_6789u64;
        // Sizes small enough for the scalar model to stay fast, covering
        // transform lengths 2..1024 and several digit widths.
        let shapes = [
            (1, 1),
            (1, 2),
            (2, 2),
            (3, 5),
            (4, 4),
            (5, 9),
            (8, 8),
            (7, 7),
            (13, 13),
            (16, 16),
            (17, 31),
            (32, 32),
            (24, 8),
            (48, 16),
            (64, 64),
        ];
        for (la, lb) in shapes {
            let a = random_words(la, &mut state);
            let b = random_words(lb, &mut state);
            let plan = plan_shape(la, lb, Op::Mul).expect("feasible");
            let prod = run_mul_scalar_model(&a, &b, &plan);
            assert_eq!(prod, schoolbook_mul(&a, &b), "{}x{} words", la, lb);
        }
        // Extreme digit patterns: all ones (long carry chains) and single
        // pulses.
        let ones = vec![Word::MAX; 13];
        let pulse = {
            let mut v = vec![0 as Word; 20];
            v[7] = 1;
            v
        };
        for (a, b) in [(&ones, &ones), (&pulse, &ones), (&pulse, &pulse)] {
            let plan = plan_shape(a.len(), b.len(), Op::Mul).expect("feasible");
            let prod = run_mul_scalar_model(a, b, &plan);
            assert_eq!(prod, schoolbook_mul(a, b));
        }
    }

    #[test]
    fn test_scalar_model_sqr_matches_schoolbook() {
        let mut state = 0x9876_5432_10fe_dcbau64;
        for la in [1, 2, 3, 4, 7, 8, 13, 16, 32, 48, 64] {
            let a = random_words(la, &mut state);
            let plan = plan_shape(la, la, Op::Sqr).expect("feasible");
            let prod = run_sqr_scalar_model(&a, &plan);
            assert_eq!(prod, schoolbook_mul(&a, &a), "{} words", la);
        }
        let ones = vec![Word::MAX; 13];
        let plan = plan_shape(13, 13, Op::Sqr).expect("feasible");
        assert_eq!(run_sqr_scalar_model(&ones, &plan), schoolbook_mul(&ones, &ones));
    }

    /// The production path (vector kernels + exact budget) against the
    /// schoolbook oracle. Skipped on machines without an IFMA path.
    #[test]
    fn test_end_to_end_vector_matches_schoolbook() {
        let Some(_isa) = crate::mul::ifma_ntt::supported() else {
            return;
        };
        let mut state = 0x1357_9bdf_2468_ace0u64;
        let shapes = [
            (1, 1),
            (2, 3),
            (3, 5),
            (4, 4),
            (7, 9),
            (8, 8),
            (13, 13),
            (16, 16),
            (21, 26),
            (32, 32),
            (24, 8),
            (48, 48),
            (64, 64),
        ];
        for (la, lb) in shapes {
            let a = random_words(la, &mut state);
            let b = random_words(lb, &mut state);
            let plan = plan_shape(la, lb, Op::Mul).expect("feasible");
            let layout = memory_requirement_plan(&plan, la + lb);
            let mut allocation = crate::memory::MemoryAllocation::new(layout);
            let mut memory = allocation.memory();
            let mut c = vec![0 as Word; la + lb];
            let _carry = add_signed_product(&mut c, Sign::Positive, &a, &b, &plan, &mut memory);
            assert_eq!(c, schoolbook_mul(&a, &b), "{}x{} words", la, lb);
        }
        // Squares.
        for la in [1, 3, 4, 8, 13, 16, 32, 64] {
            let a = random_words(la, &mut state);
            let plan = plan_shape(la, la, Op::Sqr).expect("feasible");
            let layout = memory_requirement_plan(&plan, 2 * la);
            let mut allocation = crate::memory::MemoryAllocation::new(layout);
            let mut memory = allocation.memory();
            let mut out = vec![0 as Word; 2 * la];
            let _carry = square_into_zeroed(&mut out, &a, &plan, &mut memory);
            assert_eq!(out, schoolbook_mul(&a, &a), "{} words", la);
        }
    }

    /// Large-shape production check against the scalar model (which the
    /// schoolbook tests above already validated): keeps the vector
    /// pipeline honest at transform lengths the small shapes never reach.
    /// Skipped on machines without an IFMA path.
    #[test]
    fn test_end_to_end_vector_matches_scalar_model() {
        let Some(_isa) = crate::mul::ifma_ntt::supported() else {
            return;
        };
        let mut state = 0x2468_ace0_1357_9bdfu64;
        for la in [100, 256, 300] {
            let a = random_words(la, &mut state);
            let b = random_words(la / 2 + 1, &mut state);
            let plan = plan_shape(la, b.len(), Op::Mul).expect("feasible");
            let layout = memory_requirement_plan(&plan, la + b.len());
            let mut allocation = crate::memory::MemoryAllocation::new(layout);
            let mut memory = allocation.memory();
            let mut c = vec![0 as Word; la + b.len()];
            let _carry = add_signed_product(&mut c, Sign::Positive, &a, &b, &plan, &mut memory);
            let expected = run_mul_scalar_model(&a, &b, &plan);
            assert_eq!(c, expected, "{} words", la);
        }
    }

    /// Interleaved best-of-`rounds` timing: all engines alternate one run
    /// per round, so machine drift (shared-VM neighbors, frequency scaling)
    /// hits every column equally instead of landing on whichever column
    /// runs last. An engine that was never pushed (feature compiled out,
    /// plan infeasible) reads back as [`None`].
    struct Interleaved<'a> {
        best: Vec<f64>,
        timers: Vec<Box<dyn FnMut() + 'a>>,
    }

    impl<'a> Interleaved<'a> {
        fn new() -> Self {
            Interleaved {
                best: Vec::new(),
                timers: Vec::new(),
            }
        }

        fn push(&mut self, f: Box<dyn FnMut() + 'a>) {
            self.best.push(f64::MAX);
            self.timers.push(f);
        }

        fn run(&mut self, rounds: usize) {
            use std::time::Instant;
            for f in &mut self.timers {
                f(); // warmup
            }
            for _ in 0..rounds {
                for (i, f) in self.timers.iter_mut().enumerate() {
                    let start = Instant::now();
                    f();
                    let ms = start.elapsed().as_secs_f64() * 1000.0;
                    if ms < self.best[i] {
                        self.best[i] = ms;
                    }
                }
            }
        }

        fn get(&self, i: usize) -> Option<f64> {
            match self.best.get(i) {
                Some(&f64::MAX) | None => None,
                Some(&v) => Some(v),
            }
        }
    }

    /// Format one optional timing column: engines that were not compiled
    /// in (or had no feasible plan) print as dashes.
    fn fmt_opt(v: Option<f64>) -> String {
        v.map(|v| format!("{v:>10.2}"))
            .unwrap_or_else(|| "-".repeat(10))
    }

    #[test]
    fn test_chunked_plan_shapes() {
        // The classic cliff shape: the single-shot engine lands on len
        // 16384 at 62% utilization, the chunked planner picks a shorter
        // well-utilized chunking instead.
        let plan = plan_chunked(6000, 1000).expect("feasible");
        assert_eq!(plan.n, (1000 * 64 + 43) / 44);
        assert!(plan.len.is_power_of_two());
        assert!(plan.t <= plan.len);
        assert_eq!(plan.t, plan.m + plan.n - 1);
        assert!(plan.chunk_words >= 1000);
        // A beyond-bound ratio: the chunk stays at least the short side
        // (the helper's contract) and at most the long side (at least one
        // full chunk).
        let plan = plan_chunked(100_000, 2_000).expect("feasible");
        assert!(plan.chunk_words >= 2000 && plan.chunk_words <= 100_000);
        // Every chunking candidate divides cleanly or leaves a handled tail.
        assert_eq!(plan_chunked(0, 5), None);
        assert_eq!(plan_chunked(5, 0), None);
    }

    #[test]
    fn test_chunked_budget_is_exact() {
        for (la, lb) in [(6000usize, 1000usize), (100000, 2000), (48000, 8000)] {
            let plan = plan_chunked(la, lb).expect("feasible");
            let layout = memory_requirement_chunked_plan(&plan, la, lb);
            let expected = 2 * plan.len
                + 4 * (plan.len - 1)
                + plan.len
                + 2 * plan.t
                + plan.chunk_words
                + lb
                + 64
                + if la % plan.chunk_words == 0 {
                    0
                } else {
                    let tail = la % plan.chunk_words;
                    let (ta, tb) = if tail >= lb { (tail, lb) } else { (lb, tail) };
                    crate::mul::memory_chain_budget(ta, tb).size() / core::mem::size_of::<Word>()
                };
            assert_eq!(layout.size(), expected * core::mem::size_of::<Word>());
        }
        // The envelope dominates every shape at its smaller side.
        for lb in [1000usize, 2000, 4000, 8000] {
            for la in [lb * 3, lb * 4, lb * 6, lb * 20, lb * 50] {
                let Some(plan) = plan_chunked(la, lb) else {
                    continue;
                };
                let exact = memory_requirement_chunked_plan(&plan, la, lb);
                let env = memory_requirement_chunked_envelope(lb);
                assert!(
                    env.size() >= exact.size(),
                    "envelope {} < exact {} at {}x{}",
                    env.size(),
                    exact.size(),
                    la,
                    lb
                );
            }
        }
        // Monotone in the cap.
        let mut prev = 0usize;
        for cap in [500usize, 1000, 2000, 4000, 8000] {
            let env = memory_requirement_chunked_envelope(cap).size();
            assert!(env >= prev);
            prev = env;
        }
    }

    /// The chunked pipeline through the production entry against the
    /// schoolbook oracle, covering the two regimes it serves: the cliff
    /// shapes (single-shot utilization floor) and the beyond-20:1
    /// ratios. Skipped on machines without an IFMA path.
    #[test]
    fn test_chunked_end_to_end_matches_schoolbook() {
        let Some(_isa) = super::supported() else {
            return;
        };
        let mut state = 0x5157_1a5e_d00d_beefu64;
        for (long, short) in [
            (6000usize, 1000usize),
            (6000, 1000),
            (100000, 2000),
            (40000, 4000),
        ] {
            let a = random_words(long, &mut state);
            let b = random_words(short, &mut state);
            let plan = plan_chunked(long, short).expect("feasible");
            let layout = memory_requirement_chunked_plan(&plan, long, short);
            let mut allocation = crate::memory::MemoryAllocation::new(layout);
            let mut memory = allocation.memory();
            let mut c = vec![0 as Word; long + short];
            let _carry =
                add_signed_product_chunked(&mut c, Sign::Positive, &a, &b, &plan, &mut memory);
            assert_eq!(c, schoolbook_mul(&a, &b), "{}x{} words", long, short);
        }
    }

    /// Threshold-setting benchmark, mirroring the FMA-NTT's `crossover`
    /// bench: geometric size sweep of balanced multiplications and squares
    /// against the FMA-NTT engine (when compiled in — build with
    /// `RUSTFLAGS="-C target-feature=+fma"`), the integer NTT, the Toom-4
    /// tier and the default dispatch, timed **interleaved** so machine
    /// drift cannot skew the column comparison. Run with `cargo test
    /// --release -p dashu-int --features ifma-ntt -- --ignored
    /// crossover_ifma_ntt --nocapture` on IFMA hardware; the current
    /// defaults (balanced/squaring 2048 words, band inert) came from this
    /// bench on a Xeon 6462C, and only windows where the IFMA column wins
    /// end to end belong in the dispatch defaults.
    #[test]
    #[ignore]
    #[allow(clippy::let_underscore_must_use)]
    #[cfg(feature = "std")]
    fn crossover_ifma_ntt() {
        use crate::Sign::Positive;

        fn max_layout_of(a: Layout, b: Layout) -> Layout {
            crate::memory::max_layout(a, b)
        }

        // One scratch block covering every engine measured at this shape
        // (allocation itself is not timed).
        fn combined_layout(la: usize, lb: usize) -> Layout {
            let smaller = la.min(lb);
            // the `mut` is only needed where the FMA-NTT budget joins the
            // candidates below
            #[cfg_attr(
                not(all(feature = "fma-ntt", target_feature = "fma")),
                allow(unused_mut)
            )]
            let mut candidates = vec![
                Some(memory_requirement_plan(
                    &plan_shape(la, lb, Op::Mul).expect("feasible"),
                    la + lb,
                )),
                Some(crate::mul::ntt::memory_requirement_up_to(la + lb, smaller)),
                Some(crate::mul::toom_4::memory_requirement_up_to(smaller)),
            ];
            #[cfg(all(feature = "fma-ntt", target_feature = "fma"))]
            candidates.push(Some(crate::mul::fma_ntt::memory_requirement_plan(
                &crate::mul::fma_ntt::plan(la, lb, crate::mul::fma_ntt::Op::Mul).expect("fma plan"),
                la + lb,
            )));
            candidates
                .into_iter()
                .flatten()
                .reduce(max_layout_of)
                .expect("non-empty")
        }

        let mut state = 0xBEEF_CAFE_F00D_1234u64;
        let mut words = |n: usize, salt: u64| -> Vec<Word> {
            (0..n)
                .map(|i| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(salt);
                    (state >> 11) ^ (i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                })
                .collect()
        };

        let balanced: &[usize] = &[
            512, 724, 1024, 1340, 1448, 1700, 2048, 2500, 2800, 2896, 4000, 5657, 8000, 11314,
            16000, 22627, 32000,
        ];

        // column order: 0 toom4 | 1 intntt | 2 fma | 3 ifma | 4 default
        println!("=== multiplication, balanced (n x n) ===");
        println!(
            "{:>7} {:>3} {:>7} {:>10} {:>10} {:>10} {:>10} {:>10}",
            "words", "b", "L", "toom4(ms)", "intntt(ms)", "fma(ms)", "ifma(ms)", "default(ms)"
        );
        println!("{}", "-".repeat(82));
        for &n in balanced {
            let a = words(n, 1);
            let b = words(n, 2);
            let layout = combined_layout(n, n);
            let plan = plan_shape(n, n, Op::Mul).expect("feasible plan");

            let mut eng = Interleaved::new();
            eng.push(Box::new(|| {
                let mut alloc = crate::memory::MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; 2 * n];
                let _ = crate::mul::toom_4::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
            }));
            eng.push(Box::new(|| {
                let mut alloc = crate::memory::MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; 2 * n];
                let _ = crate::mul::ntt::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
            }));
            #[cfg(all(feature = "fma-ntt", target_feature = "fma"))]
            eng.push(Box::new(|| {
                let fma_plan = crate::mul::fma_ntt::plan(n, n, crate::mul::fma_ntt::Op::Mul)
                    .expect("fma plan");
                let mut alloc = crate::memory::MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; 2 * n];
                let _ = crate::mul::fma_ntt::add_signed_product(
                    &mut c, Positive, &a, &b, &fma_plan, &mut mem,
                );
            }));
            eng.push(Box::new(|| {
                let mut alloc = crate::memory::MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; 2 * n];
                let _ = add_signed_product(&mut c, Positive, &a, &b, &plan, &mut mem);
            }));
            eng.push(Box::new(|| {
                let mut alloc = crate::memory::MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; 2 * n];
                let _ = crate::mul::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
            }));
            eng.run(5);

            let (t_toom4, t_ntt, t_ifma, t_default) =
                (eng.get(0), eng.get(1), eng.get(3), eng.get(4));
            println!(
                "{:>7} {:>3} {:>7} {:>10.2} {:>10.2} {} {:>10.2} {:>10.2}",
                n,
                plan.b,
                plan.len,
                t_toom4.unwrap_or_default(),
                t_ntt.unwrap_or_default(),
                fmt_opt(eng.get(2)),
                t_ifma.unwrap_or_default(),
                t_default.unwrap_or_default()
            );
        }

        // column order: 0 intntt | 1 fma | 2 ifma | 3 default
        println!("=== squaring (n x n) ===");
        println!(
            "{:>7} {:>3} {:>7} {:>10} {:>10} {:>10} {:>10}",
            "words", "b", "L", "intntt(ms)", "fma(ms)", "ifma(ms)", "default(ms)"
        );
        println!("{}", "-".repeat(70));
        for &n in balanced {
            let a = words(n, 3);
            let layout = combined_layout(n, n);
            let plan = plan_shape(n, n, Op::Sqr).expect("feasible plan");

            let mut eng = Interleaved::new();
            eng.push(Box::new(|| {
                let mut alloc = crate::memory::MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; 2 * n];
                let _ = crate::sqr::ntt::add_signed_sqr_same_len(&mut c, Positive, &a, &mut mem);
            }));
            #[cfg(all(feature = "fma-ntt", target_feature = "fma"))]
            eng.push(Box::new(|| {
                let fma_plan = crate::mul::fma_ntt::plan(n, n, crate::mul::fma_ntt::Op::Sqr)
                    .expect("fma plan");
                let mut alloc = crate::memory::MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; 2 * n];
                let _ = crate::mul::fma_ntt::square_into_zeroed(&mut c, &a, &fma_plan, &mut mem);
            }));
            eng.push(Box::new(|| {
                let mut alloc = crate::memory::MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; 2 * n];
                let _ = square_into_zeroed(&mut c, &a, &plan, &mut mem);
            }));
            eng.push(Box::new(|| {
                let mut alloc = crate::memory::MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; 2 * n];
                crate::sqr::sqr(&mut c, &a, &mut mem);
            }));
            eng.run(5);

            let (t_ntt, t_ifma, t_default) = (eng.get(0), eng.get(2), eng.get(3));
            println!(
                "{:>7} {:>3} {:>7} {:>10.2} {} {:>10.2} {:>10.2}",
                n,
                plan.b,
                plan.len,
                t_ntt.unwrap_or_default(),
                fmt_opt(eng.get(1)),
                t_ifma.unwrap_or_default(),
                t_default.unwrap_or_default()
            );
        }
    }

    /// The asymmetric regimes the balanced windows stay out of: the
    /// Toom-4x2 band (1.5:1-2.5:1), the above-band stretch (2.5:1-3:1)
    /// the balanced windows could still claim, and the chunked territory
    /// (ratio >= 3) where this backend has no pipeline yet. Measures the
    /// raw engines (window predicates aside, direct calls), interleaved
    /// like [`crossover_ifma_ntt`], to quantify both whether the band
    /// window is worth enabling and what a chunked IFMA pipeline would
    /// have to beat. Run like `crossover_ifma_ntt`.
    #[test]
    #[ignore]
    #[allow(clippy::let_underscore_must_use)]
    #[cfg(feature = "std")]
    fn crossover_ifma_ntt_asymmetric() {
        use crate::Sign::Positive;

        // One scratch block covering every engine measured at this shape.
        // The chunked pipelines carry their tails inside their own
        // budgets; the default route's exact budget covers the ladder and
        // the band kernel.
        fn combined_layout(la: usize, lb: usize) -> Layout {
            let mut best = crate::mul::memory_requirement_exact(la + lb, la.min(lb));
            // the integer NTT chunk pipeline its public entry runs above
            // the chunking ratio
            best = crate::memory::max_layout(
                best,
                crate::mul::ntt::memory_requirement_up_to(la + lb, lb),
            );
            if let Some(plan) = plan_shape(la, lb, Op::Mul) {
                best = crate::memory::max_layout(best, memory_requirement_plan(&plan, la + lb));
            }
            if let Some(plan) = plan_chunked(la, lb) {
                best =
                    crate::memory::max_layout(best, memory_requirement_chunked_plan(&plan, la, lb));
            }
            #[cfg(all(feature = "fma-ntt", target_feature = "fma"))]
            {
                if let Some(plan) = crate::mul::fma_ntt::plan(la, lb, crate::mul::fma_ntt::Op::Mul)
                {
                    best = crate::memory::max_layout(
                        best,
                        crate::mul::fma_ntt::memory_requirement_plan(&plan, la + lb),
                    );
                }
                if let Some(plan) = crate::mul::fma_ntt::plan_chunked(la, lb) {
                    best = crate::memory::max_layout(
                        best,
                        crate::mul::fma_ntt::memory_requirement_chunked_plan(&plan, la, lb),
                    );
                }
            }
            best
        }

        let mut state = 0xC0FF_EE12_3456_789Au64;
        let mut words = |n: usize, salt: u64| -> Vec<Word> {
            (0..n)
                .map(|i| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(salt);
                    (state >> 11) ^ (i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                })
                .collect()
        };

        // (short, long): band ratios, the above-band stretch, and the
        // chunked territory at the shapes the FMA-NTT's chunked bench
        // covered (short side 1000-8000 words, ratios 3-10), plus
        // transform-length cliffs (utilization just above/below the 5/8
        // floor) and extreme ratios: where a chunked pipeline's adaptive
        // chunking has the most headroom over the raw single-shot engine.
        let shapes: &[(usize, usize)] = &[
            (1000, 1500),
            (1000, 2000),
            (1000, 2400),
            (2000, 3600),
            (2000, 4800),
            (1000, 2600),
            (1000, 2999),
            (2048, 5400),
            (1000, 3001),
            (1000, 4000),
            (1000, 6000),
            (2000, 6000),
            (2000, 8000),
            (3000, 12000),
            (4000, 16000),
            (8000, 48000),
            (2000, 20000),
            (4000, 40000),
            (4000, 80000),
            (1000, 4700),
            (1000, 4900),
            (2000, 9400),
            (2000, 100000),
            (1000, 100000),
        ];

        // column order: 0 toom42 | 1 intntt | 2 fma | 3 fma-ck | 4 ifma
        // | 5 default
        println!("=== multiplication, asymmetric (short x long) ===");
        println!(
            "{:>6} {:>6} {:>4} {:>10} {:>10} {:>10} {:>10} {:>10} {:>10} {:>10}",
            "short",
            "long",
            "b",
            "toom42(ms)",
            "intntt(ms)",
            "fma(ms)",
            "fma-ck(ms)",
            "ifma(ms)",
            "ifma-ck(ms)",
            "default(ms)"
        );
        println!("{}", "-".repeat(101));
        for &(lb, la) in shapes {
            let a = words(la, 1);
            let b = words(lb, 2);
            let layout = combined_layout(la, lb);
            let plan = plan_shape(la, lb, Op::Mul).expect("feasible plan");

            // declared before `eng`: the chunked closures borrow them,
            // and the borrows must outlive the interleaved runner
            #[cfg(all(feature = "fma-ntt", target_feature = "fma"))]
            let fma_chunked = crate::mul::fma_ntt::plan_chunked(la, lb);
            let chunked = plan_chunked(la, lb);
            let mut eng = Interleaved::new();
            // the Toom-4x2 kernel asserts its band; only measurable there
            let in_band = crate::mul::toom_4_2::in_band(la, lb);
            if in_band {
                eng.push(Box::new(|| {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    let mut c = vec![0 as Word; la + lb];
                    let _ =
                        crate::mul::toom_4_2::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
                }));
            }
            eng.push(Box::new(|| {
                let mut alloc = crate::memory::MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; la + lb];
                let _ = crate::mul::ntt::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
            }));
            #[cfg(all(feature = "fma-ntt", target_feature = "fma"))]
            eng.push(Box::new(|| {
                let fma_plan = crate::mul::fma_ntt::plan(la, lb, crate::mul::fma_ntt::Op::Mul)
                    .expect("fma plan");
                let mut alloc = crate::memory::MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; la + lb];
                let _ = crate::mul::fma_ntt::add_signed_product(
                    &mut c, Positive, &a, &b, &fma_plan, &mut mem,
                );
            }));
            #[cfg(all(feature = "fma-ntt", target_feature = "fma"))]
            if fma_chunked.is_some() {
                eng.push(Box::new(|| {
                    let fma_chunked = fma_chunked.as_ref().expect("feasibility checked above");
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    let mut c = vec![0 as Word; la + lb];
                    let _ = crate::mul::fma_ntt::add_signed_product_chunked(
                        &mut c,
                        Positive,
                        &a,
                        &b,
                        fma_chunked,
                        &mut mem,
                    );
                }));
            }
            eng.push(Box::new(|| {
                let mut alloc = crate::memory::MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; la + lb];
                let _ = add_signed_product(&mut c, Positive, &a, &b, &plan, &mut mem);
            }));
            if chunked.is_some() {
                eng.push(Box::new(|| {
                    let chunked = chunked.as_ref().expect("feasibility checked above");
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    let mut c = vec![0 as Word; la + lb];
                    let _ = add_signed_product_chunked(&mut c, Positive, &a, &b, chunked, &mut mem);
                }));
            }
            eng.push(Box::new(|| {
                let mut alloc = crate::memory::MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; la + lb];
                let _ = crate::mul::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
            }));
            eng.run(5);

            // Columns: toom42(cond) | intntt | fma(cond) | fma-ck(cond)
            // | ifma | ifma-ck(cond) | default. Re-derive each column's
            // index from what was actually pushed.
            let mut idx = 0usize;
            let toom42 = in_band
                .then(|| {
                    let v = eng.get(idx);
                    idx += 1;
                    v
                })
                .flatten();
            let ntt = eng.get(idx);
            idx += 1;
            let fma = if cfg!(all(feature = "fma-ntt", target_feature = "fma")) {
                let v = eng.get(idx);
                idx += 1;
                v
            } else {
                None
            };
            let fmack = if cfg!(all(feature = "fma-ntt", target_feature = "fma"))
                && plan_chunked(la, lb).is_some()
            {
                let v = eng.get(idx);
                idx += 1;
                v
            } else {
                None
            };
            let ifma = eng.get(idx);
            idx += 1;
            let ifmack = if plan_chunked(la, lb).is_some() {
                let v = eng.get(idx);
                idx += 1;
                v
            } else {
                None
            };
            let default = eng.get(idx);
            println!(
                "{:>6} {:>6} {:>4} {} {:>10.2} {} {} {:>10.2} {} {:>10.2}",
                lb,
                la,
                plan.b,
                fmt_opt(toom42),
                ntt.unwrap_or_default(),
                fmt_opt(fma),
                fmt_opt(fmack),
                ifma.unwrap_or_default(),
                fmt_opt(ifmack),
                default.unwrap_or_default()
            );
        }
    }
}
