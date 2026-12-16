//! FMA-NTT multiplication backend.
//!
//! Exact integer multiplication/squaring via NTTs over two to eight Proth
//! primes near `2^50`, with the modular arithmetic performed on `f64` lanes
//! using fused multiply-add. Eight butterflies run at once through
//! `wide::f64x8`.
//!
//! Pipeline (multiplication): pack each operand into `2^b`-bit digits (low
//! first), forward-transform both spectra per prime, multiply pointwise,
//! inverse-transform, and reconstruct the convolution coefficients by
//! multi-prime Garner. Coefficients are written into a zeroed product word
//! array at their bit offsets with carry ripple (reusing
//! [`crate::arch::shift_add::add_shifted_bits`]), then accumulated into the
//! caller's buffer. Squaring packs and transforms one operand only.
//!
//! See the module docs of `field` and `transform` for the numerical
//! contracts.

pub(crate) mod field;
pub(crate) mod transform;

use crate::arch::word::{SignedWord, Word};
use crate::memory::{self, Memory};
use crate::{add, Sign};
use alloc::alloc::Layout;
use core::mem;

use super::helpers;
use field::{
    Field, INTEGER_ROUNDING_BIAS, INTEGER_ROUNDING_BIAS_BITS, INV_P012_MOD_P3, INV_P01_MOD_P2,
    INV_P0_MOD_P1, OMEGA0, OMEGA1, OMEGA2, OMEGA3, OMEGA4, OMEGA5, OMEGA6, OMEGA7, OMEGA_INV0,
    OMEGA_INV1, OMEGA_INV2, OMEGA_INV3, OMEGA_INV4, OMEGA_INV5, OMEGA_INV6, OMEGA_INV7, P0, P1, P2,
    P3,
};
use wide::f64x8;

/// Digit width bounds of the planner, in bits. Digits must be canonical
/// residues: all four primes exceed `2^49`, so digits of up to 49 bits are
/// automatically `< p` (50-bit digits would need a canonicalizing pack and
/// are skipped); they are also far below the exact binary64 range.
pub(crate) const MIN_DIGIT_BITS: u32 = 40;
/// Widest digit under the two-prime capacity (`P0 * P1 ~ 2^100`).
pub(crate) const MAX_DIGIT_BITS_TWO_PRIME: u32 = 45;

/// Largest transform length (`len` counts points). With digits of at least
/// `MIN_DIGIT_BITS` bits, a length of `2^32` points covers operands of
/// hundreds of gigabits — the memory budget rejects long before this.
const MAX_LEN_POINTS: u64 = 1 << 32;

/// Number of `b_pack`-bit coefficients needed for a bit length.
fn coeff_count(bit_len: u64, b_pack: u32) -> usize {
    ((bit_len + b_pack as u64 - 1) / b_pack as u64) as usize
}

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
/// Only a function of the operand word lengths and [`Op`]; the executor and
/// the memory budget read identical numbers out of it.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Plan {
    /// Digit width in bits (packed low digit first, zero-padded to `len`).
    pub(crate) b: u32,
    /// Digit count of the longer operand.
    pub(crate) m: usize,
    /// Digit count of the shorter operand.
    pub(crate) n: usize,
    /// Significant convolution coefficients: `m + n - 1`.
    pub(crate) t: usize,
    /// Transform length from `{2^j} ∪ {3·2^j}`, `>= max(t, 2)`.
    pub(crate) len: usize,
    /// Number of primes the convolution runs over (2 to 8).
    pub(crate) k: usize,
    pub(crate) op: Op,
}

impl Plan {
    /// Moderately-filled transform (at least 5/8 of the coefficients
    /// significant). Both dispatch windows only measure faster than the
    /// kernels they replace inside these windows (Apple M1, NEON, native
    /// codegen); below it the fixed O(len log len) transform cost dominates
    /// and the size-proportional kernels win — up to 2.5x right after a
    /// transform-length doubling.
    #[inline]
    pub(crate) fn utilized(&self) -> bool {
        // Mixed-radix lengths carry the radix-3 stage's two-multiplies-
        // per-triad cost, so they need a higher utilization floor: the
        // len-6144 crossover measured losses up to 79% full (1700 words,
        // 20% behind the ladder) and wins from 85% full (1800 words, 27%
        // ahead) — the floor is 13/16 (81.25%) there, vs 5/8 for pure.
        if self.len % 3 == 0 {
            self.t * 16 >= 13 * self.len
        } else {
            self.t * 8 >= 5 * self.len
        }
    }

    /// Heavily-filled transform (at least 7/10 significant). The FMA edge
    /// of squaring is smaller than multiplication's (one transform fewer
    /// against the dedicated Toom-4 squaring), so squaring needs a higher
    /// utilization floor: below 7/10 the shapes landing just under a
    /// length cliff measured up to 20% slower than their ladder
    /// replacement, while at 7/10 every admitted shape — mixed lengths
    /// included — measured faster.
    #[inline]
    pub(crate) fn heavily_utilized(&self) -> bool {
        // Mixed-radix lengths keep the same 7/10 floor: the sqr crossover
        // measured every admitted mixed shape faster than its ladder
        // replacement (the higher 13/16 mixed floor of `utilized` is
        // specific to multiplication's two-transform cost).
        self.t * 10 >= 7 * self.len
    }
}

/// Select the transform parameters for operands of `la >= 0`, `lb >= 0`
/// words, or `None` when no digit width fits the two-prime capacity.
///
/// The digit widths are scanned from the widest down. Wider digits never
/// need a larger transform (fewer or equal coefficients) and minimize the
/// digit count — hence the pack, pointwise and CRT work — so the first
/// feasible width is simply the best.
///
/// Feasibility means every non-negative convolution coefficient fits the
/// capacity: `min(m, n) * (2^b - 1)^2 < P` (checked in the division form to
/// avoid overflow).
/// Smallest transform length >= `t` from `{2^j} U {3*2^j}` — the two
/// length families the transform kernels support. The smaller candidate
/// wins; ties go to the pure power of two, whose kernel is cheaper.
/// Mixed lengths start at `3 * 2` (the sub-transforms need at least two
/// points), so shapes with `t <= 4` always land on a pure length.
fn plan_len(t: u64) -> Option<usize> {
    let p2 = t.max(2).checked_next_power_of_two()?;
    let s = ((t + 2) / 3).max(2).checked_next_power_of_two()?;
    let l3 = s.checked_mul(3)?;
    Some(if l3 < p2 { l3 as usize } else { p2 as usize })
}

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
fn transform_mulmods(len: usize) -> u64 {
    if len % 3 == 0 {
        let k = (len / 3).trailing_zeros() as u64;
        (2 * len as u64 / 3) + (len as u64 * (k - 1) / 2)
    } else {
        (len as u64 / 2) * u64::from(len.trailing_zeros())
    }
}

pub(crate) fn plan(la_words: usize, lb_words: usize, op: Op) -> Option<Plan> {
    if la_words == 0 || lb_words == 0 {
        return None;
    }
    let la_bits = la_words as u64 * u64::from(Word::BITS);
    let lb_bits = lb_words as u64 * u64::from(Word::BITS);

    // Three-prime shapes are the windowed arm's business: digits wider than
    // `MAX_DIGIT_BITS_TWO_PRIME` need whole-word packing, and the third
    // pipeline only pays where the two-prime window declines the shape, so
    // the window lives in `mul::transform` (`plan_three_prime` here provides
    // the plans).
    let capacity: u128 = (P0 as u128) * (P1 as u128);
    for b in (MIN_DIGIT_BITS..=MAX_DIGIT_BITS_TWO_PRIME).rev() {
        // ceil division, MSRV-friendly form
        let m = (la_bits + u64::from(b) - 1) / u64::from(b);
        let n = (lb_bits + u64::from(b) - 1) / u64::from(b);
        let t = m.checked_add(n)?.checked_sub(1)?;
        if t > MAX_LEN_POINTS {
            continue;
        }
        let len = plan_len(t)?;
        if len as u128 > MAX_LEN_POINTS as u128 {
            continue;
        }
        // min(m,n) * (2^b - 1)^2 < P  <=>  min(m,n) <= (P - 1) / (2^b - 1)^2
        let digit_max = (1u128 << b) - 1;
        let coeff_bound = (capacity - 1) / (digit_max * digit_max);
        if m.min(n) as u128 > coeff_bound {
            continue;
        }
        // The widest feasible width is simply the best: narrower widths only
        // grow the digit count.
        // Every size fits `usize` from here: t <= len <= 2^32 and the module
        // is only built where pointers are at least 32 bits wide (and sizes
        // this large cannot be allocated anyway).
        return Some(Plan {
            b,
            m: m as usize,
            n: n as usize,
            t: t as usize,
            len,
            k: 2,
            op,
        });
    }
    None
}

/// The `min(m, n)` word-count bound of the three-prime capacity: the
/// largest count whose coefficient products stay below
/// `P0 * P1 * P2 ~ 2^150`. The capacity exceeds `u128`, so
/// `(capacity - 1) / (2^64 - 1)^2` is evaluated by the nested-floor
/// identity `floor(floor(x/a)/b) = floor(x/(a*b))` over the 100-bit
/// product `P0 * P1`, which fits.
fn three_prime_coeff_bound() -> u64 {
    let a: u128 = (P0 as u128) * (P1 as u128);
    let d: u128 = (1u128 << 64) - 1;
    let q = a / d;
    let r = a % d;
    let p2 = P2 as u128;
    // floor((a * p2 - 1) / d) = q * p2 + floor(r * p2 / d), minus one only
    // when d divides a * p2 exactly.
    let mut n1 = q * p2 + (r * p2 / d);
    if r * p2 % d == 0 {
        n1 -= 1;
    }
    (n1 / d) as u64
}

/// `p0 * p1 mod p3` — the residual of the two-prime sub-product on the
/// fourth prime, the lane constant of [`garner_write_back_4`]'s third
/// layer (computed offline; pinned by `test_four_prime_coeff_bound`).
const PM01_MOD_P3: u64 = 713_719_720_438_668;

/// The fields of every supported pipeline, in prime order; balanced
/// candidates take the first `k` entries. Never index past a plan's `k`.
const FIELDS: [Field; 8] = [
    Field::P0,
    Field::P1,
    Field::P2,
    Field::P3,
    Field::P4,
    Field::P5,
    Field::P6,
    Field::P7,
];

/// The order-`2^32` roots of [`FIELDS`] (forward direction).
const OMEGAS: [u64; 8] = [
    OMEGA0, OMEGA1, OMEGA2, OMEGA3, OMEGA4, OMEGA5, OMEGA6, OMEGA7,
];

/// The inverses of [`OMEGAS`].
const OMEGA_INVS: [u64; 8] = [
    OMEGA_INV0, OMEGA_INV1, OMEGA_INV2, OMEGA_INV3, OMEGA_INV4, OMEGA_INV5, OMEGA_INV6, OMEGA_INV7,
];

/// Select the transform parameters for a four-prime plan
/// (`P0 * P1 * P2 * P3 ~ 2^200`), or `None` when the smaller operand
/// overflows that capacity.
///
/// The packing width is `b = 92`: the widest width whose coefficient bound
/// still covers the whole target range (`b = 96` caps the smaller operand
/// at 384 words — useless — while `b = 92` reaches 94090 words, the exact
/// bound `floor((C - 1) / (2^92 - 1)^2) = 65454` digits; pinned by
/// `test_four_prime_coeff_bound`). Digits are 92-bit slices across word
/// boundaries ([`crate::arch::pack::pack`]'s generic bit-slicing path),
/// and `k = 4` quadruples the transform count of the two-prime pipeline —
/// the dispatch window (see `mul::transform`'s candidates) only lets the
/// cost model route it where the length rewards the extra primes.
pub(crate) fn plan_four_prime(la_words: usize, lb_words: usize, op: Op) -> Option<Plan> {
    if la_words == 0 || lb_words == 0 {
        return None;
    }
    let bits = u64::from(Word::BITS);
    // Two fixed widths: 92-bit slices for the measured win band (operand
    // words up to 94090, the 92-bit capacity at the current primes), then
    // whole 64-bit words as the capacity fallback — whole words reuse
    // `pack64` as-is, and the 200-bit coefficient bound (`t < 2^72`)
    // never binds below `MAX_LEN_POINTS`. The fallback exists for shapes
    // past the three-prime capacity ceiling (4192768 words), where the
    // alternative is the Toom-4 ladder; within the three-prime range the
    // (k = 3, b = 64) pipeline is strictly cheaper and the cost model
    // keeps it.
    let (b, m, n) = {
        let m92 = (la_words as u64 * bits + 91) / 92;
        let n92 = (lb_words as u64 * bits + 91) / 92;
        // The 92-bit width while its capacity bound admits; the
        // whole-word fallback beyond (unlimited at these sizes).
        if m92.min(n92) <= four_prime_digit_bound(92) {
            (92u32, m92, n92)
        } else {
            (64u32, la_words as u64, lb_words as u64)
        }
    };
    let t = m.checked_add(n)?.checked_sub(1)?;
    if t > MAX_LEN_POINTS {
        return None;
    }
    // Every prime carries an order-3 root, so the mixed-radix lengths
    // `3 * 2^j` are available alongside pure powers of two.
    let len = plan_len(t)? as u64;
    if len > MAX_LEN_POINTS {
        return None;
    }
    Some(Plan {
        b,
        m: m as usize,
        n: n as usize,
        t: t as usize,
        len: len as usize,
        k: 4,
        op,
    })
}

/// Smaller-operand digit bound of the four-prime capacity `C =
/// P0*P1*P2*P3 ~ 2^200` at packing width `b`: a safe lower bound of
/// `floor((C - 1) / (2^b - 1)^2)` — namely `floor(C / 2^(2b))`, short by
/// only the `2^(1-b)` sliver of the `(1 - 2^-b)^-2` factor. `C` lives in
/// four limbs; `2b` is in `[168, 184]`, so the shifted bound keeps the
/// top two.
fn four_prime_digit_bound(b: u32) -> u64 {
    let p01 = u128::from(P0) * u128::from(P1);
    let m0 = u128::from(p01 as u64) * u128::from(P2);
    let m1w = (m0 >> 64) + u128::from((p01 >> 64) as u64) * u128::from(P2);
    let l = [m0 as u64, m1w as u64, (m1w >> 64) as u64]; // p012's three limbs
    let r0v = u128::from(l[0]) * u128::from(P3);
    let r1v = u128::from(l[1]) * u128::from(P3) + (r0v >> 64);
    let r2v = u128::from(l[2]) * u128::from(P3) + (r1v >> 64);
    debug_assert!((168..=184u32).contains(&(2 * b)));
    ((r1v >> (2 * b - 64)) + (r2v >> (2 * b - 128))) as u64
}

/// The smaller-operand digit bound of the eight-prime capacity
/// `C = P0*..*P7 ~ 2^400` at the fixed 192-bit packing width: the exact
/// `floor((C - 1) / (2^192 - 1)^2) = floor(C / 2^384)` (the two agree
/// here — pinned by `test_eight_prime_coeff_bound`), i.e. 65166 digits =
/// 195498 words.
const EIGHT_PRIME_COEFF_BOUND: u64 = 65_166;

/// Select the transform parameters for an eight-prime plan
/// (`P0 * .. * P7 ~ 2^400`), or `None` when the smaller operand overflows
/// that capacity.
///
/// Digits are whole 192-bit slices (three 64-bit words): each packs
/// through four exact 48-bit halves ([`pack192`]), and the 400-bit
/// coefficient bound (`t < 2^17` digits) is far below `MAX_LEN_POINTS`.
/// Multiplication only (the squaring table is not calibrated); lengths
/// come from [`plan_len`], both families available on every prime.
pub(crate) fn plan_eight_prime(la_words: usize, lb_words: usize, op: Op) -> Option<Plan> {
    if la_words == 0 || lb_words == 0 || op != Op::Mul {
        return None;
    }
    let bits = u64::from(Word::BITS);
    let m = (la_words as u64 * bits + 191) / 192;
    let n = (lb_words as u64 * bits + 191) / 192;
    if m.min(n) > EIGHT_PRIME_COEFF_BOUND {
        return None;
    }
    let t = m.checked_add(n)?.checked_sub(1)?;
    if t > MAX_LEN_POINTS {
        return None;
    }
    let len = plan_len(t)? as u64;
    if len > MAX_LEN_POINTS {
        return None;
    }
    Some(Plan {
        b: 192,
        m: m as usize,
        n: n as usize,
        t: t as usize,
        len: len as usize,
        k: 8,
        op,
    })
}

/// Select the transform parameters for a three-prime plan
/// (`P0 * P1 * P2 ~ 2^150`), or `None` when the smaller operand overflows
/// that capacity.
///
/// Digits are whole 64-bit words (`b = 64`): wider digits never need a
/// larger transform and never produce more of them, and at 150-bit
/// capacity the coefficient bound `min(m, n) * (2^64 - 1)^2 < 2^150` allows
/// a smaller side of `~2^22` words — every allocatable shape — so the
/// widest width is always feasible and always the best.
///
/// Whole-word digits exceed the `2^49` auto-canonical bound, so
/// [`pack64`] folds each word into `[0, p)` through the `p = 2^50 - d`
/// packing. All three primes carry an order-3 root, so the mixed-radix
/// lengths `3 * 2^j` are available alongside pure powers of two.
pub(crate) fn plan_three_prime(la_words: usize, lb_words: usize, op: Op) -> Option<Plan> {
    if la_words == 0 || lb_words == 0 {
        return None;
    }
    let m = (la_words as u64 * u64::from(Word::BITS) + 63) / 64;
    let n = (lb_words as u64 * u64::from(Word::BITS) + 63) / 64;
    if m.min(n) as u128 > u128::from(three_prime_coeff_bound()) {
        return None;
    }
    let t = m.checked_add(n)?.checked_sub(1)?;
    if t > MAX_LEN_POINTS {
        return None;
    }
    // All three primes carry an order-3 root, so the mixed-radix lengths
    // `3 * 2^j` are available alongside pure powers of two.
    let len = plan_len(t)? as u64;
    if len > MAX_LEN_POINTS {
        return None;
    }
    Some(Plan {
        b: 64,
        m: m as usize,
        n: n as usize,
        t: t as usize,
        len: len as usize,
        k: 3,
        op,
    })
}

/// Combine the two canonical residues into the unique value in `[0, P)`:
/// `r0 + p0 * ((r1 - r0) * inv(p0 mod p1) mod p1)`, in u128 arithmetic.
#[inline]
pub(crate) fn garner_two(r0: u64, r1: u64) -> u128 {
    const P1_U: u128 = P1 as u128;
    let r0_u = r0 as u128;
    let r1_u = r1 as u128;
    // s = r0 mod p1: one conditional subtraction suffices (p0 < 2*p1).
    let s = if r0_u >= P1_U { r0_u - P1_U } else { r0_u };
    let d = if r1_u >= s { r1_u - s } else { r1_u + P1_U - s };
    // d, inv01 < p1 < 2^50: the product fits u128 with room to spare.
    let u = d * u128::from(INV_P0_MOD_P1) % P1_U;
    r0_u + u128::from(P0) * u
}

/// Exact scratch budget of one [`add_signed_product`] or
/// [`square_into_zeroed`] call with this shape, or `None` when no plan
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
#[cfg(test)]
pub(crate) fn memory_requirement(la_words: usize, lb_words: usize, op: Op) -> Option<Layout> {
    let plan = plan(la_words, lb_words, op)?;
    Some(memory_requirement_plan(&plan, la_words + lb_words))
}

/// Exact scratch layout of one call under this plan. Infallible: a feasible
/// plan bounds `t` and `len` by `2^32`, so the sum always fits.
pub(crate) fn memory_requirement_plan(plan: &Plan, total_words: usize) -> Layout {
    // f64 and u64 slices both occupy one Word per element at 64-bit words.
    let lane_words = mem::size_of::<f64>() / mem::size_of::<Word>();
    // product + residues + work array A + twiddles + margin (the twiddle
    // workspace is len/2 for pure lengths and len-1 for mixed-radix ones,
    // where the fractional and sub-stage tables coexist).
    let mut total = total_words
        + plan.k * plan.t
        + plan.len * lane_words
        + transform::table_scratch_len(plan.len) * lane_words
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
    /// Transform length from `{2^j} ∪ {3·2^j}`, `>= max(t, 2)`.
    pub(crate) len: usize,
    /// Long-operand chunk size in words (`>= lb`, chosen jointly with
    /// `len` by the planner).
    pub(crate) chunk_words: usize,
}

impl ChunkedPlan {
    /// The pipeline's prime count: the 192-bit width is the eight-prime
    /// plan, the 64-bit width the three-prime one, every other width the
    /// two-prime one.
    pub(crate) fn primes(&self) -> usize {
        match self.b {
            192 => 8,
            92 => 4,
            64 => 3,
            _ => 2,
        }
    }
}

/// Select the transform parameters for an eight-prime chunked
/// multiplication, or `None` when no whole-divisor chunking fits.
///
/// Only chunk widths that divide the long operand are considered (no
/// tail re-dispatch): the tail's own dispatch cost and the recursive
/// budget it needs stay on the two-prime planner's side. The candidate
/// lengths enumerate both families up to the convolution of one
/// `2 * lb` chunk (a shorter chunk never needs more points); per length
/// the chunk width is `2 * lb`, the length's full capacity
/// `3 * (len - n + 1)` words, and the aligned equal split of `la` when
/// it divides. Scoring is `8 * (1 + 2F) * transform_mulmods(len)` (the
/// short operand's forward transform once plus a forward/inverse pair
/// per full chunk, eight primes in total) — no tail term, `R = 0` by
/// construction. The short side must fit the eight-prime capacity.
pub(crate) fn plan_chunked_8(la: usize, lb: usize) -> Option<ChunkedPlan> {
    if la == 0 || lb == 0 || la < 3 * lb {
        return None;
    }
    let word_bits = u64::from(Word::BITS);
    let (la64, lb64) = (la as u64, lb as u64);
    let n = (lb64 * word_bits + 191) / 192;
    if n > EIGHT_PRIME_COEFF_BOUND {
        return None;
    }
    let m_base = (2 * lb64 * word_bits + 191) / 192;
    let t_base = m_base.checked_add(n)?.checked_sub(1)?;
    if t_base > MAX_LEN_POINTS {
        return None;
    }
    let len_max = plan_len(t_base)? as u64;

    let mut best: Option<(u64, ChunkedPlan)> = None;
    let mut consider = |len: u64, chunk: u64| -> Option<()> {
        if chunk < lb64 || chunk > la64 || la64 % chunk != 0 {
            return None; // whole-divisor chunks only
        }
        let m = (chunk * word_bits + 191) / 192;
        let t = m.checked_add(n)?.checked_sub(1)?;
        if t > len {
            return None;
        }
        let plan = ChunkedPlan {
            b: 192,
            m: m as usize,
            n: n as usize,
            t: t as usize,
            len: len as usize,
            chunk_words: chunk as usize,
        };
        let score = chunked_cost(la, lb, &plan);
        let better = match &best {
            None => true,
            Some((bs, bp)) => score < *bs || (score == *bs && plan.chunk_words > bp.chunk_words),
        };
        if better {
            best = Some((score, plan));
        }
        Some(())
    };

    let mut p2 = 2u64;
    let mut p3 = 6u64;
    loop {
        let len = p2.min(p3);
        if len > len_max {
            break;
        }
        if len + 1 > n {
            // Maximum words one chunk may hold at this length (three
            // words per 192-bit digit).
            let cap = (len + 1 - n) * 3;
            let _ = consider(len, 2 * lb64);
            let _ = consider(len, cap);
            // Aligned split: the chunk count that fits the length's
            // capacity, rounding UP so the single-chunk split (cap >= la)
            // is included.
            let fulls = (la64 + cap - 1) / cap;
            let _ = consider(len, la64 / fulls);
        }
        if p2 == len {
            p2 *= 2;
        }
        if p3 == len {
            p3 *= 2;
        }
    }
    best.map(|(_, plan)| plan)
}

/// Select the transform parameters for a chunked multiplication with
/// operands of `la >= 2 * lb >= lb` words, or `None` when no digit width
/// fits the two-prime capacity (shapes below `2 * lb` may have no valid
/// chunk split and also return `None`).
///
/// The digit width is the widest feasible one: it minimizes the digit count
/// (hence the pack/pointwise/CRT work) and maximizes the words any
/// transform length can hold. The chunk length and transform length are
/// then chosen jointly — inheriting the integer NTT's fixed `2 * lb`
/// chunking can push the chunk convolution just past a length doubling
/// (e.g. 48_000 x 8_000 words lands on len 65_536 with 54% utilization,
/// measured 1.38x slower than the adaptive choice). A chunk of `w` words
/// at digit width `b` needs `ceil(64w/b) + n - 1` convolution points, so a
/// length `len` holds at most `(len - n + 1) * b / 64` words per chunk;
/// candidates are scored by [`chunked_cost`].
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

/// Cost of one chunked plan on the planner's scale — the modular multiplies
/// of its chunk transforms: per prime, the short operand's forward transform
/// once plus a forward/inverse pair per full chunk, a transform of `len`
/// points costing [`transform_mulmods`] — plus the relative cost of the
/// tail re-dispatch ([`tail_dispatch_cost`]) when the chunking leaves a
/// tail. Every prime count scores on this one scale, so the plans of
/// different pipelines compare directly (the transform tier's chunked
/// candidate does exactly that).
pub(crate) fn chunked_cost(la: usize, lb: usize, plan: &ChunkedPlan) -> u64 {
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
    let transform_floor = super::threshold::fma_ntt_mul().min(super::threshold::ss());
    let weight: u64 = if ta >= transform_floor { 7 } else { 5 };
    weight
        .saturating_mul(len / 2)
        .saturating_mul(u64::from(len.trailing_zeros()))
}

/// Best `(len, chunk_words)` pair at the given digit width, or `None` when
/// no candidate fits under [`MAX_LEN_POINTS`].
///
/// For each candidate length, three chunkings are considered: the integer
/// scheme's `2 * lb`, the length's full chunk capacity `(len - n + 1) * b /
/// 64` words, and an aligned equal-chunk split of `la` (no tail). Scoring
/// is by [`chunked_cost`]; exact ties prefer the larger
/// chunk (fewer fixed per-chunk costs).
fn best_chunked_shape(la: usize, lb: usize, b: u32, n: usize) -> Option<ChunkedPlan> {
    let word_bits = u64::from(Word::BITS);
    let bits = u64::from(b);
    let (la64, lb64) = (la as u64, lb as u64);
    // Longest useful transform: the shortest supported length (from
    // `{2^j} ∪ {3·2^j}`) past the convolution of one 2*lb chunk (smaller
    // chunks never need more points).
    let m_base = (2 * lb64 * word_bits + bits - 1) / bits;
    let t_base = m_base.checked_add(n as u64)?.checked_sub(1)?;
    if t_base > MAX_LEN_POINTS {
        return None;
    }
    let len_max = plan_len(t_base)? as u64;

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
        let plan = ChunkedPlan {
            b,
            m: m as usize,
            n,
            t: t as usize,
            len: len as usize,
            chunk_words: chunk as usize,
        };
        let score = chunked_cost(la, lb, &plan);
        let better = match &best {
            None => true,
            Some((bs, bp)) => score < *bs || (score == *bs && plan.chunk_words > bp.chunk_words),
        };
        if better {
            best = Some((score, plan));
        }
    };

    // Candidate lengths: the ascending union of {2^j} and {3*2^j} up to
    // the widest useful length (both families the kernels support).
    let (mut p2, mut p3) = (2u64, 6u64);
    loop {
        let len = p2.min(p3);
        if len > len_max {
            break;
        }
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
        if p2 == len {
            p2 *= 2;
        }
        if p3 == len {
            p3 *= 2;
        }
    }
    best.map(|(_, plan)| plan)
}

/// The backend's two pipelines, as the transform tier routes them: the
/// engine's share of a `TransformPlan`.
#[derive(Clone, Copy, Debug)]
pub(crate) enum FmaPlan {
    /// A single convolution ([`add_signed_product`], [`square_into_zeroed`]).
    Balanced(Plan),
    /// The chunked pipeline for heavily unbalanced products
    /// ([`add_signed_product_chunked`]).
    Chunked(ChunkedPlan),
}

impl FmaPlan {
    /// `c += sign * a * b` with `a >= b`, under this plan.
    #[must_use]
    pub(crate) fn execute(
        &self,
        c: &mut [Word],
        sign: Sign,
        a: &[Word],
        b: &[Word],
        memory: &mut Memory<'_>,
    ) -> SignedWord {
        match self {
            FmaPlan::Balanced(plan) => add_signed_product(c, sign, a, b, plan, memory),
            FmaPlan::Chunked(plan) if plan.b == 192 => {
                add_signed_product_chunked_8(c, sign, a, b, plan, memory)
            }
            FmaPlan::Chunked(plan) => add_signed_product_chunked(c, sign, a, b, plan, memory),
        }
    }

    /// `out = a * a` with `out` pre-zeroed, under this plan. A square's
    /// ratio is 1: the chunked pipeline's window never claims one.
    #[must_use]
    pub(crate) fn execute_sqr(
        &self,
        out: &mut [Word],
        a: &[Word],
        memory: &mut Memory<'_>,
    ) -> SignedWord {
        match self {
            FmaPlan::Balanced(plan) => square_into_zeroed(out, a, plan, memory),
            FmaPlan::Chunked(_) => unreachable!("squares are never routed to the chunked pipeline"),
        }
    }

    /// Exact scratch budget of this plan for operands of `a` and `b` words;
    /// engine-for-engine the twin of [`FmaPlan::execute`].
    pub(crate) fn memory_requirement(&self, a: usize, b: usize) -> Layout {
        match self {
            FmaPlan::Balanced(plan) => memory_requirement_plan(plan, a + b),
            FmaPlan::Chunked(plan) => memory_requirement_chunked_plan(plan, a, b),
        }
    }
}

/// The spectra, stage tables and work arrays are dead when a partial
/// last chunk re-enters the dispatcher. Only the larger phase must fit.
pub(crate) fn memory_requirement_chunked_plan(plan: &ChunkedPlan, la: usize, lb: usize) -> Layout {
    // f64 and u64 slices both occupy one Word per element at 64-bit words.
    let lane_words = mem::size_of::<f64>() / mem::size_of::<Word>();
    // spectra (k * len) + stage tables (2k * (len - 1)) + work array (len),
    // all f64; residues (k * t) and the per-chunk product (chunk_words +
    // lb), in Words.
    let k = plan.primes();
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
    let tail_layout = super::memory_chain_budget(ta, tb);
    memory::max_layout(own, tail_layout)
}

/// Scratch for the full chunks at any short side up to `smaller_cap`.
/// The transform tier bounds the tail separately under the same total
/// and short-side caps. Each candidate length is at most the transform
/// length for a chunk twice the short side. A chunk can use the full
/// capacity of that transform, including the padding above its base size.
pub(crate) fn memory_requirement_chunked_envelope(smaller_cap: usize) -> Layout {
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

/// `c += sign * a * b` under the given chunked plan (`a >= 2 * b` words as
/// presented to [`plan_chunked`]).
///
/// The short operand's spectra are transformed once per prime and reused
/// across all chunks of the long operand. Each chunk convolution
/// reconstructs through the two-prime Garner and is accumulated into its
/// slice of `c` at the chunk's bit offset; the tail re-dispatches through
/// the ladder. Returns the carry/borrow of the accumulation.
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
    debug_assert_eq!(coeff_count(plan.chunk_words as u64 * u64::from(Word::BITS), plan.b), plan.m);
    debug_assert_eq!(coeff_count(b.len() as u64 * u64::from(Word::BITS), plan.b), plan.n);
    if crate::mul::helpers::is_zero(a) || crate::mul::helpers::is_zero(b) {
        return 0;
    }

    let prod_words = plan.chunk_words + b.len();
    let (b_hat, mut mem) = memory.allocate_slice_fill::<f64>(2 * plan.len, 0.0);
    // Persistent stage-major twiddle tables, one forward/inverse pair per
    // prime: built once and reused by every chunk (and the b-hat
    // transforms). Regenerating them per transform call costs a serial
    // scalar chain each time — the integer NTT caches its tables for the
    // same reason.
    let (fwd_tables, mut mem) = mem.allocate_slice_fill::<f64>(4 * (plan.len - 1), 0.0);
    let (residues, mut mem) = mem.allocate_slice_fill::<u64>(2 * plan.t, 0);
    let (prod, mut mem) = mem.allocate_slice_fill::<Word>(prod_words, 0);
    let (work_a, mut mem) = mem.allocate_slice_fill::<f64>(plan.len, 0.0);
    let (b_hat0, b_hat1) = b_hat.split_at_mut(plan.len);
    let (fwd0, rest) = fwd_tables.split_at_mut(plan.len - 1);
    let (inv0, rest) = rest.split_at_mut(plan.len - 1);
    let (fwd1, inv1) = rest.split_at_mut(plan.len - 1);
    debug_assert_eq!(inv1.len(), plan.len - 1);
    transform::build_stage_table(fwd0, plan.len, Field::P0, OMEGA0 as f64, false);
    transform::build_stage_table(inv0, plan.len, Field::P0, OMEGA_INV0 as f64, true);
    transform::build_stage_table(fwd1, plan.len, Field::P1, OMEGA1 as f64, false);
    transform::build_stage_table(inv1, plan.len, Field::P1, OMEGA_INV1 as f64, true);

    let fields = [Field::P0, Field::P1];

    // Transform the short operand once per prime; the spectra stay alive
    // (and are reused) across the whole chunk loop.
    for (pi, &field) in fields.iter().enumerate() {
        let b_hat_pi = if pi == 0 {
            &mut b_hat0[..]
        } else {
            &mut b_hat1[..]
        };
        crate::arch::pack::pack(b_hat_pi, b, plan.b, plan.len);
        let table = if pi == 0 { &fwd0[..] } else { &fwd1[..] };
        transform::forward_with_table(b_hat_pi, plan.len, field, table);
    }

    // Each chunk's product is reconstructed into the fresh per-chunk `prod`
    // at local bit offsets and accumulated into the callback's `c_slice`,
    // which the split helper already positions at the chunk's stride.
    let chunk_loop = |c_slice: &mut [Word],
                      sign: Sign,
                      a_chunk: &[Word],
                      _b: &[Word],
                      _mem: &mut Memory|
     -> SignedWord {
        if crate::mul::helpers::is_zero(a_chunk) {
            return 0;
        }

        for (pi, &field) in fields.iter().enumerate() {
            crate::arch::pack::pack(work_a, a_chunk, plan.b, plan.len);
            let fwd = if pi == 0 { &fwd0[..] } else { &fwd1[..] };
            transform::forward_with_table(work_a, plan.len, field, fwd);
            let b_hat_pi = if pi == 0 { &b_hat0[..] } else { &b_hat1[..] };
            transform::pointwise_mul(work_a, b_hat_pi, plan.len, field);
            let inv = if pi == 0 { &inv0[..] } else { &inv1[..] };
            transform::inverse_with_table(work_a, plan.len, field, inv);
            // Cyclic convolution of zero-padded digits: coefficients at or
            // past `t` are exactly zero.
            debug_assert!(work_a[plan.t..plan.len].iter().all(|&x| x == 0.0));
            for (kk, slot) in residues[pi * plan.t..(pi + 1) * plan.t]
                .iter_mut()
                .enumerate()
            {
                *slot = field.to_u64(work_a[kk]);
            }
        }
        prod.fill(0);
        garner_write_back(residues, plan.t, 2, plan.b, prod);
        add::add_signed_in_place(c_slice, sign, prod)
    };
    // The tail may itself choose a chunked transform. Let it reuse
    // the storage of the full chunks, including their spectra.
    let full = a.len() - a.len() % plan.chunk_words;
    let carry = helpers::add_signed_mul_split_into_chunks(
        &mut c[..full + b.len()],
        sign,
        &a[..full],
        b,
        plan.chunk_words,
        &mut mem,
        false,
        chunk_loop,
    );
    helpers::add_signed_mul_tail(&mut c[full..], sign, &a[full..], b, carry, memory, false)
}

/// `c += sign * a * b` under an eight-prime chunked plan (`a >= 3 * b`
/// words, whole-divisor chunk widths only — no tail re-dispatch).
///
/// [`add_signed_product_chunked`]'s eight-prime twin: the short operand's
/// spectra are packed at 192 bits and transformed once per prime, every
/// whole chunk reuses them, and each chunk's convolution reconstructs
/// through the direct eight-prime CRT ([`crt_write_back_8`]).
#[must_use]
pub(crate) fn add_signed_product_chunked_8(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    plan: &ChunkedPlan,
    memory: &mut Memory<'_>,
) -> SignedWord {
    debug_assert!(c.len() == a.len() + b.len());
    debug_assert!(a.len() >= b.len());
    debug_assert_eq!(plan.b, 192);
    debug_assert_eq!(coeff_count(plan.chunk_words as u64 * u64::from(Word::BITS), plan.b), plan.m);
    debug_assert_eq!(coeff_count(b.len() as u64 * u64::from(Word::BITS), plan.b), plan.n);
    if crate::mul::helpers::is_zero(a) || crate::mul::helpers::is_zero(b) {
        return 0;
    }

    let prod_words = plan.chunk_words + b.len();
    // Spectra (8 * len) + stage tables (16 * (len - 1)) + work array (len),
    // f64; residues (8 * t) and the per-chunk product (chunk + lb), Words —
    // `memory_requirement_chunked_plan`'s k = 8 branch.
    let (b_hat, mut mem) = memory.allocate_slice_fill::<f64>(8 * plan.len, 0.0);
    let (fwd_tables, mut mem) = mem.allocate_slice_fill::<f64>(8 * 2 * (plan.len - 1), 0.0);
    let (residues, mut mem) = mem.allocate_slice_fill::<u64>(8 * plan.t, 0);
    let (prod, mut mem) = mem.allocate_slice_fill::<Word>(prod_words, 0);
    let (work_a, mut mem) = mem.allocate_slice_fill::<f64>(plan.len, 0.0);

    // The 16 stage tables live in one allocation: eight forward tables
    // followed by the eight inverses. Split sequentially per prime and
    // transform the short operand's spectrum while the table pair is at
    // hand.
    let mut rest = &mut fwd_tables[..];
    for (pi, field) in FIELDS.iter().enumerate() {
        let (fwd, r) = rest.split_at_mut(plan.len - 1);
        let (inv, r2) = r.split_at_mut(plan.len - 1);
        rest = r2;
        transform::build_stage_table(fwd, plan.len, *field, OMEGAS[pi] as f64, false);
        transform::build_stage_table(inv, plan.len, *field, OMEGA_INVS[pi] as f64, true);
        let b_hat_pi = &mut b_hat[pi * plan.len..(pi + 1) * plan.len];
        pack_operand(b_hat_pi, b, plan.b, plan.len, *field);
        transform::forward_with_table(b_hat_pi, plan.len, *field, fwd);
    }

    // Each whole chunk reuses the spectra; `la % chunk_words == 0` means
    // the split helper never produces a tail.
    let mut chunk_loop = |c_slice: &mut [Word],
                          sign: Sign,
                          a_chunk: &[Word],
                          _b: &[Word],
                          _mem: &mut Memory|
     -> SignedWord {
        if crate::mul::helpers::is_zero(a_chunk) {
            return 0;
        }
        for (pi, field) in FIELDS.iter().enumerate() {
            pack_operand(work_a, a_chunk, plan.b, plan.len, *field);
            // The tables are interleaved pairs: forward 2*pi, inverse 2*pi+1.
            let fwd = &fwd_tables[(2 * pi) * (plan.len - 1)..(2 * pi + 1) * (plan.len - 1)];
            transform::forward_with_table(work_a, plan.len, *field, fwd);
            let b_hat_pi = &b_hat[pi * plan.len..(pi + 1) * plan.len];
            transform::pointwise_mul(work_a, b_hat_pi, plan.len, *field);
            let inv = &fwd_tables[(2 * pi + 1) * (plan.len - 1)..(2 * pi + 2) * (plan.len - 1)];
            transform::inverse_with_table(work_a, plan.len, *field, inv);
            // Cyclic convolution of zero-padded digits: coefficients at or
            // past `t` are exactly zero.
            debug_assert!(work_a[plan.t..plan.len].iter().all(|&x| x == 0.0));
            export_crt_residues(
                &work_a[..plan.t],
                &mut residues[pi * plan.t..(pi + 1) * plan.t],
                *field,
                CRT_CI[pi],
            );
        }
        // The direct CRT writes every word of the product region.
        crt_write_back_8(residues, plan.t, prod);
        add::add_signed_in_place(c_slice, sign, prod)
    };
    helpers::add_signed_mul_split_into_chunks(
        c,
        sign,
        a,
        b,
        plan.chunk_words,
        &mut mem,
        false,
        &mut chunk_loop,
    )
}

/// Pack one operand under the plan's digit width: plain bit-slicing for
/// widths whose digits are canonical residues as-is (all primes exceed
/// `2^49`), whole-word packing with per-prime reduction for the
/// three-prime `b = 64`.
#[inline]
fn pack_operand(out: &mut [f64], src: &[Word], b: u32, len: usize, field: Field) {
    if b == 64 {
        pack64(out, src, field);
    } else if b == 92 {
        pack92(out, src, field);
    } else if b == 192 {
        pack192(out, src, field);
    } else {
        // The two-prime planner's narrow widths (40..45): plain
        // bit-slicing, exact in binary64 well past 53 bits of range.
        crate::arch::pack::pack(out, src, b, len);
    }
    debug_assert!(out[len..].iter().all(|&x| x == 0.0));
}

/// Pack 92-bit digits into canonical `[0, p)` residues, for the
/// four-prime win band. Digit `i` is the bit slice `[92i, 92i + 92)` of
/// the little-endian operand — spanning up to three words — split as
/// `a * 2^50 + b0` (`a < 2^42`, `b0 < 2^50`) and reduced through the
/// prime's own fold constant: `2^50 ≡ 2^50 - p (mod p)`, so
/// `digit ≡ a * (2^50 - p) + b0 (mod p)` — one exact `u128` remainder
/// per digit (the 92-bit slice value itself never passes through `f64`:
/// it exceeds binary64's exact range). One conditional subtraction
/// canonicalizes; the tail past the operand's digits is zeroed.
fn pack92(out: &mut [f64], src: &[Word], field: Field) {
    let p = field.modulus_u64();
    let d = u128::from((1u64 << 50) - p); // 2^50 mod p, the fold constant
    let pu = u128::from(p);
    let digits = ((src.len() as u64 * u64::from(Word::BITS) + 91) / 92) as usize;
    let wb = u128::from(u64::from(Word::BITS));
    for (i, coeff) in out.iter_mut().enumerate().take(digits) {
        let bit = u128::from(i as u64) * 92;
        let w = (bit / wb) as usize;
        let off = (bit % wb) as u32;
        // The 92-bit slice spans up to three words: 92 = (64 - off) +
        // 64 + (off - 36) whenever off > 36, so the window over
        // src[w..w + 3] is gathered and masked to 92 bits (the rest
        // belongs to the next digit).
        let s0 = u128::from(src[w]) >> off;
        let s1 = u128::from(src.get(w + 1).copied().unwrap_or(0)) << (wb - u128::from(off));
        let s2 = if off > 0 {
            u128::from(src.get(w + 2).copied().unwrap_or(0)) << (wb * 2 - u128::from(off))
        } else {
            0
        };
        let digit = (s0 | s1 | s2) & ((u128::from(1u64) << 92) - 1);
        let a = (digit >> 50) as u64; // < 2^42
        let mut b0 = (digit & ((u128::from(1u64) << 50) - 1)) as u64; // < 2^50
                                                                      // The low 50 bits can already reach `p` (they are whole words'
                                                                      // worth of bits, and `p < 2^50`), so reduce them before the add:
                                                                      // `(a·d) mod p + b0` without this reaches `~2.06p`, past what one
                                                                      // conditional subtraction canonicalizes.
        if b0 >= p {
            b0 -= p;
        }
        let r = ((u128::from(a) * d) % pu + u128::from(b0)) as u64;
        *coeff = if r >= p { (r - p) as f64 } else { r as f64 };
    }
    out[digits..].fill(0.0);
}

/// Pack whole 64-bit words as digits (`b = 64`) into canonical `[0, p)`
/// residues, for the multi-prime pipelines.
///
/// Each word satisfies `x ≡ lo + (x >> 50) * d (mod p)` with
/// `lo = x & (2^50 - 1)` and `d = 2^50 - p` (see the prime-selection
/// notes in `field`): the identity is applied twice — the first fold's
/// value `hi14 * d + lo` overflows 53 bits for the widest fold constants,
/// so both passes run in `u64` — and the second fold's result is below
/// `2p` for every prime in the set, canonicalized by one conditional
/// subtraction (matching `pack92`'s `[0, 2p)` reducer).
// The widening cast is a no-op where this module compiles (64-bit words).
#[allow(clippy::unnecessary_cast)]
fn pack64(out: &mut [f64], words: &[Word], field: Field) {
    let p = field.modulus_u64();
    let d = (1u64 << 50) - p;
    let lo_mask = (1u64 << 50) - 1;
    for (i, &w) in words.iter().enumerate() {
        let x = w as u64;
        // First pass: `v1 = lo50 + hi14 * d`, at most ~1.75 * 2^53 for the
        // widest fold constant (`d = 232 * 2^32 - 1`), exact in u64.
        // Second pass on `v1` with the same identity: its high half `h`
        // shrinks as the window fills, keeping `v2 < 2p` (the lo50-only
        // words `h = 0` cap at `2^50 - 1 < 2p` as well).
        let v1 = (x & lo_mask) + (x >> 50) * d;
        let v = (v1 & lo_mask) + (v1 >> 50) * d;
        let v = if v >= p { v - p } else { v };
        debug_assert!(v < p);
        out[i] = v as f64;
    }
    out[words.len()..].fill(0.0);
}

/// The direct-CRT inverses of the eight-prime reconstruction:
/// `C_i = (P / p_i)^-1 mod p_i` with `P = P0*..*P7` (`test_eight_prime_coeff_bound`
/// pins the product). The export pass ([`export_crt_residues`]) multiplies each
/// prime's residues by its own `C_i`, so [`crt_write_back_8`] starts from
/// `u_i = r_i * C_i mod p_i` directly.
const CRT_CI: [u64; 8] = [
    690_121_737_192_675,
    882_359_421_331_524,
    839_193_379_441_390,
    1_031_429_211_053_600,
    430_221_365_331_252,
    1_037_794_405_160_567,
    445_927_448_177_665,
    268_849_088_963_109,
];

/// `Q_i = P / p_i` in six little-endian limbs (all below `2^352`, so the
/// column sums of [`crt_write_back_8`] fit their `u128` accumulators).
const CRT_Q_LIMBS: [[u64; 6]; 8] = [
    [
        7874994335907841,
        10649889303870402204,
        13826595049966293343,
        9602096216639135325,
        1062247284231985891,
        1067742634,
    ],
    [
        7875020105711617,
        17069227852039015590,
        5062910359711365138,
        973268260186484129,
        9563713548263051548,
        1067767074,
    ],
    [
        7875213379239937,
        13556712260666414824,
        9472242822100132859,
        11665630593585449466,
        11902872343326125772,
        1067950413,
    ],
    [
        7875934933745665,
        25726345333001536,
        5428902920350486735,
        2288915436987878953,
        6656912424213545037,
        1068635436,
    ],
    [
        7875960703549441,
        2780178911961625998,
        15813251837993068065,
        4884846444117202495,
        13124898837881604592,
        1068659917,
    ],
    [
        7876179746881537,
        5655478217554294656,
        14253366386369693064,
        14278372250100723579,
        9015639174527886701,
        1068868054,
    ],
    [
        7876257056292865,
        8233163871762266438,
        17603977612016909069,
        11956249882985011725,
        16346641115869083817,
        1068941533,
    ],
    [
        7876308595900417,
        5828450973111554354,
        1840310207224778302,
        10955588847538073436,
        14092565157301229052,
        1068990525,
    ],
];

/// `P = P0*..*P7` in seven little-endian limbs. Its top limb is the
/// quotient estimator `H` of [`crt_write_back_8`] (`H + 1` exceeds
/// `floor(P / 2^384)`, so `q = floor(floor(S / 2^384) / (H + 1))` never
/// overshoots `floor(S / P)`).
const CRT_P_LIMBS: [u64; 7] = [
    9000838408175617,
    5381067533490174248,
    12824593978223759982,
    16432566759656052169,
    12593845488370585401,
    11190953957140457253,
    65166,
];

/// `2P` in seven little-endian limbs (the reference reduction's first step).
#[cfg(test)]
const CRT_2P_LIMBS: [u64; 7] = [
    18001676816351234,
    10762135066980348496,
    7202443882737968348,
    14418389445602552723,
    6740946903031619187,
    3935163840571362891,
    130333,
];

/// `4P` in seven little-endian limbs (the reference reduction's first step).
#[cfg(test)]
const CRT_4P_LIMBS: [u64; 7] = [
    36003353632702468,
    3077526060251145376,
    14404887765475936697,
    10390034817495553830,
    13481893806063238375,
    7870327681142725782,
    260666,
];

/// Pack 192-bit digits (three whole words) into canonical `[0, p)`
/// residues, for the eight-prime capacity.
///
/// Digit `i` is the 192-bit slice `[192i, 192i + 192)` of the
/// little-endian operand, split into four 48-bit halves `d0..d3` — all
/// exact in binary64 and below every prime — and reduced as
/// `d0 + d1 * 2^48 + d2 * 2^96 + d3 * 2^144 (mod p)`. Eight digits go
/// through the lanes as one group ([`pack192_block`]); a trailing partial
/// group is padded with zero words and only its valid digits are stored.
/// The tail past the operand's digits is zeroed.
fn pack192(out: &mut [f64], src: &[Word], field: Field) {
    // 2^48 < p for every prime in the set, so the first fold constant is
    // `2^48` itself; the other two are its square and cube mod p (two
    // exact lane products, off the hot loop).
    let r1 = (1u64 << 48) as f64;
    let r2 = field.mulmod(r1, r1);
    let r3 = field.mulmod(r2, r1);
    let folds = [f64x8::splat(r1), f64x8::splat(r2), f64x8::splat(r3)];
    let stride = (192 / u64::from(Word::BITS)) as usize; // 3 at the only supported width
    debug_assert_eq!(stride, 3);
    // Groups are counted in words, not digits: a last group of eight
    // digits may lack the words of its partial top digit.
    let groups = src.len() / (8 * stride);
    let digits = (src.len() + stride - 1) / stride;
    for (blk, dst) in src
        .chunks_exact(8 * stride)
        .zip(out[..groups * 8].chunks_exact_mut(8))
    {
        let blk: &[Word; 8 * 3] = blk.try_into().expect("eight whole digits");
        let v: [f64; 8] = pack192_block(blk, field, &folds).into();
        dst.copy_from_slice(&v);
    }
    debug_assert!(digits - groups * 8 <= 8);
    let rest = digits - groups * 8;
    if rest != 0 {
        // The last group: fewer than eight digits, the last of them
        // possibly a partial one (operand length not a multiple of the
        // stride).
        let mut tail = [0 as Word; 8 * 3];
        let tail_src = &src[groups * 8 * stride..];
        tail[..tail_src.len()].copy_from_slice(tail_src);
        let v: [f64; 8] = pack192_block(&tail, field, &folds).into();
        out[groups * 8..digits].copy_from_slice(&v[..rest]);
    }
    out[digits..].fill(0.0);
}

/// Eight consecutive 192-bit digits (24 words) as one lane vector of
/// canonical residues, for [`pack192`].
///
/// The four 48-bit halves of the eight digits are bit-sliced, each OR-ed
/// into the `2^52` bit pattern — exactly the value `2^52 + d` — so one
/// vector subtraction converts eight halves at once. The three fold
/// products are lane `mulmod`s, and the four terms are summed *without*
/// intermediate reductions: `d0 + y + z + w < 2^48 + 3p < 4p` is an exact
/// integer, so the canonical form costs two conditional subtractions
/// (`2p`, then `p`) instead of three `addmod`s. Nothing here widens a
/// `mulmod`'s operand domain: every product's operands are canonical.
#[inline]
fn pack192_block(blk: &[Word; 8 * 3], field: Field, folds: &[f64x8; 3]) -> f64x8 {
    const MASK48: u64 = (1 << 48) - 1;
    let mut d = [[0f64; 8]; 4];
    for i in 0..8 {
        // 64-bit words only: the backend is not built elsewhere.
        let w = |k: usize| -> u64 { blk[3 * i + k] };
        let (x0, x1, x2) = (w(0), w(1), w(2));
        // 192 = 48 + (16 | 32) + (32 | 16) + 48 across the three words.
        d[0][i] = biased_f64(x0 & MASK48);
        d[1][i] = biased_f64((x0 >> 48) | ((x1 << 16) & MASK48));
        d[2][i] = biased_f64((x1 >> 32) | ((x2 << 32) & MASK48));
        d[3][i] = biased_f64(x2 >> 16);
    }
    let base = f64x8::splat(INTEGER_ROUNDING_BIAS);
    let d0 = f64x8::from(d[0]) - base;
    let d1 = f64x8::from(d[1]) - base;
    let d2 = f64x8::from(d[2]) - base;
    let d3 = f64x8::from(d[3]) - base;
    let s = (d0 + field.mulmod_lanes(d1, folds[0]))
        + (field.mulmod_lanes(d2, folds[1]) + field.mulmod_lanes(d3, folds[2]));
    let p = f64x8::splat(field.modulus());
    let p2 = p + p;
    let s = s.simd_ge(p2).select(s - p2, s);
    s.simd_ge(p).select(s - p, s)
}

/// `x < 2^52` as an `f64` lane value biased by `2^52` (see
/// [`INTEGER_ROUNDING_BIAS_BITS`]); the caller's vector subtraction of
/// [`INTEGER_ROUNDING_BIAS`] yields `x` itself.
#[inline]
fn biased_f64(x: u64) -> f64 {
    f64::from_bits(x | INTEGER_ROUNDING_BIAS_BITS)
}

/// Export one prime's inverse-transform results as its direct-CRT inputs
/// `u = r * C mod p` (eight lanes at a time), for [`crt_write_back_8`].
/// The `2^52` bias converts the lanes back to integers: a scalar
/// `f64 as u64` would pay a saturating convert sequence per coefficient.
fn export_crt_residues(src: &[f64], out: &mut [u64], field: Field, c: u64) {
    debug_assert!(src.len() >= out.len());
    let cv = f64x8::splat(c as f64);
    let bias = f64x8::splat(INTEGER_ROUNDING_BIAS);
    let mut i = 0;
    while i + 8 <= out.len() {
        let u = field.mulmod_lanes(load8(src, i), cv) + bias;
        let arr: [f64; 8] = u.into();
        for (o, &x) in out[i..i + 8].iter_mut().zip(&arr) {
            *o = x.to_bits().wrapping_sub(INTEGER_ROUNDING_BIAS_BITS);
        }
        i += 8;
    }
    for (o, &x) in out[i..].iter_mut().zip(&src[i..]) {
        *o = field.to_u64(field.mulmod(x, c as f64));
    }
}

/// Load eight consecutive lane values starting at element `i`.
#[inline]
fn load8(buf: &[f64], i: usize) -> f64x8 {
    let mut arr = [0.0f64; 8];
    arr.copy_from_slice(&buf[i..i + 8]);
    f64x8::from(arr)
}

/// Direct eight-prime CRT write-back (product below `P = P0*..*P7`).
///
/// The seven serial Garner layers of the smaller pipelines give way to
/// the direct formula. [`export_crt_residues`] has already produced every
/// prime's inputs `u_i = r_i * C_i mod p_i`, so for coefficient `j` the
/// six limb columns of `S = sum_i u_i * Q_i` accumulate independently in
/// `u128` (`sum_i u_i * Q_i[k] < 8 * 2^50 * 2^64 = 2^117`) — six chains
/// the out-of-order window overlaps freely, in place of eight serial
/// carry ripples — and resolve into the seven limbs of `S < 8P`.
///
/// Reduction uses the product's top limb, `H = floor(P / 2^384)`:
/// `q = floor(floor(S / 2^384) / (H + 1))` never exceeds `floor(S / P)`
/// (as `P < (H + 1) * 2^384`) and, with `S < 8P`, falls short of it by at
/// most one — so `S - q * P` lies in `[0, 2P)` and one conditional
/// subtraction of `P` lands exactly on the coefficient, which the
/// capacity bound keeps below `P` itself.
///
/// A 192-bit coefficient is three whole words, so the write-back is a
/// rolling carry: each coefficient's low three words are committed to
/// `prod` and its upper four (`acc[3..7]`, below `2^256`) carry into the
/// next coefficient; what remains after the last one is the product's top
/// words (`prod` holds at most three words past `3 * t`). Every word of
/// `prod` is written (the coefficient is the raw convolution sum, far
/// past `2^192`, so the carry ripple is what forms the high words).
fn crt_write_back_8(residues: &[u64], t: usize, prod: &mut [Word]) {
    debug_assert!(residues.len() >= 8 * t);
    debug_assert!(prod.len() <= 3 * t + 3);
    let rows = [0, 1, 2, 3, 4, 5, 6, 7].map(|i| &residues[i * t..(i + 1) * t]);
    let mut carry = [0u64; 4];
    for j in 0..t {
        let mut sums = [0u128; 6];
        for (row, qi) in rows.iter().zip(&CRT_Q_LIMBS) {
            let x = u128::from(row[j]);
            for (s, &q) in sums.iter_mut().zip(qi) {
                *s += x * u128::from(q);
            }
        }
        let mut acc = [0u64; 7];
        let mut top: u128 = 0;
        for (a, &s) in acc.iter_mut().zip(&sums) {
            top += s;
            *a = top as u64;
            top >>= 64;
        }
        acc[6] = top as u64;
        debug_assert_eq!(top >> 64, 0);

        // `S -= q * P`, limb by limb with borrow (`q` is at most 7).
        let q = i128::from(acc[6] / (CRT_P_LIMBS[6] + 1));
        let mut borrow: i128 = 0;
        for (a, &pl) in acc.iter_mut().zip(&CRT_P_LIMBS) {
            let cur = i128::from(*a) - i128::from(pl) * q - borrow;
            *a = cur as u64;
            borrow = -(cur >> 64);
        }
        debug_assert_eq!(borrow, 0);
        if ge_limbs(&acc, &CRT_P_LIMBS) {
            sub_limbs_in_place(&mut acc, &CRT_P_LIMBS);
        }

        // Ripple in the previous coefficient's carry (four limbs), commit
        // the low three words, keep the upper four for the next one.
        let mut c: u128 = 0;
        for (a, &k) in acc[..4].iter_mut().zip(&carry) {
            c += u128::from(*a) + u128::from(k);
            *a = c as u64;
            c >>= 64;
        }
        for a in &mut acc[4..] {
            c += u128::from(*a);
            *a = c as u64;
            c >>= 64;
        }
        debug_assert_eq!(c, 0);
        let lo = 3 * j;
        let hi = (lo + 3).min(prod.len());
        if lo < hi {
            for (o, &a) in prod[lo..hi].iter_mut().zip(&acc) {
                *o = a;
            }
        }
        carry.copy_from_slice(&acc[3..]);
    }
    // `3 * t` already covers all but the last three words of the product
    // (and may lie one past its end: `prod.len() >= 3 * t - 1`).
    let start = (3 * t).min(prod.len());
    for (o, &a) in prod[start..].iter_mut().zip(&carry) {
        *o = a;
    }
}

/// Seven-limb little-endian comparison `a >= b`.
fn ge_limbs(a: &[u64; 7], b: &[u64; 7]) -> bool {
    for k in (0..7).rev() {
        if a[k] != b[k] {
            return a[k] > b[k];
        }
    }
    true
}

/// Seven-limb little-endian subtraction `a -= b` (requires `a >= b`).
fn sub_limbs_in_place(a: &mut [u64; 7], b: &[u64; 7]) {
    let mut borrow = 0u64;
    for (ak, &bk) in a.iter_mut().zip(b) {
        let cur = u128::from(*ak)
            .wrapping_sub(u128::from(bk))
            .wrapping_sub(u128::from(borrow));
        *ak = cur as u64;
        borrow = ((cur >> 64) & 1) as u64;
    }
    debug_assert_eq!(borrow, 0);
}

/// `c += sign * a * b` under the given plan (a and b as presented to
/// [`plan`]; leading zero words are tolerated and count conservatively).
///
/// The plan must come from [`plan`] with the same operand lengths. Returns
/// the carry/borrow of the accumulation; `c` keeps its prior value when an
/// operand is all zeros.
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
    debug_assert_eq!(coeff_count(a.len() as u64 * u64::from(Word::BITS), plan.b), plan.m);
    debug_assert_eq!(coeff_count(b.len() as u64 * u64::from(Word::BITS), plan.b), plan.n);
    // Reachable when callers pass conservatively-sized slices (e.g. modular
    // residues with leading zeros): a zero operand changes nothing.
    if crate::mul::helpers::is_zero(a) || crate::mul::helpers::is_zero(b) {
        return 0;
    }
    let prod_len = a.len() + b.len();
    let k = plan.k;

    let (prod, mut mem) = memory.allocate_slice_fill::<Word>(prod_len, 0);
    let (residues, mut mem) = mem.allocate_slice_fill::<u64>(k * plan.t, 0);
    let (work_a, mut mem) = mem.allocate_slice_fill::<f64>(plan.len, 0.0);
    let (work_b, mut mem) = mem.allocate_slice_fill::<f64>(plan.len, 0.0);
    let (twiddles, _mem) =
        mem.allocate_slice_fill::<f64>(transform::table_scratch_len(plan.len), 0.0);

    for (pi, field) in FIELDS.iter().enumerate().take(k) {
        // Pack low digit first, zero-padding to the full transform length.
        pack_operand(work_a, a, plan.b, plan.len, *field);
        pack_operand(work_b, b, plan.b, plan.len, *field);
        transform::forward_pair(work_a, work_b, plan.len, *field, OMEGAS[pi] as f64, twiddles);
        transform::pointwise_mul(work_a, work_b, plan.len, *field);
        transform::inverse(work_a, plan.len, *field, OMEGA_INVS[pi] as f64, twiddles);
        // Cyclic convolution of zero-padded digits: coefficients at or past
        // `t` are exactly zero (i + j <= t - 1 < len never wraps).
        debug_assert!(work_a[plan.t..plan.len].iter().all(|&x| x == 0.0));
        let out = &mut residues[pi * plan.t..(pi + 1) * plan.t];
        if k == 8 {
            // The direct CRT consumes `r * C_i mod p_i`: fold the constant
            // into the export pass.
            export_crt_residues(&work_a[..plan.t], out, *field, CRT_CI[pi]);
        } else {
            for (slot, &x) in out.iter_mut().zip(&work_a[..plan.t]) {
                *slot = field.to_u64(x);
            }
        }
    }

    // Multi-prime reconstruction, written back at digit bit offsets.
    garner_write_back(residues, plan.t, k, plan.b, prod);

    add::add_signed_in_place(c, sign, prod)
}

/// `out = a * a` under the given plan; `out` must be pre-zeroed with length
/// `2 * a.len()`.
#[must_use]
pub(crate) fn square_into_zeroed(
    out: &mut [Word],
    a: &[Word],
    plan: &Plan,
    memory: &mut Memory<'_>,
) -> SignedWord {
    debug_assert!(out.len() == 2 * a.len());
    debug_assert!(out.iter().all(|&v| v == 0));
    debug_assert_eq!(coeff_count(a.len() as u64 * u64::from(Word::BITS), plan.b), plan.m);
    if crate::mul::helpers::is_zero(a) {
        return 0;
    }
    let prod_len = out.len();

    let k = plan.k;

    let (prod, mut mem) = memory.allocate_slice_fill::<Word>(prod_len, 0);
    let (residues, mut mem) = mem.allocate_slice_fill::<u64>(k * plan.t, 0);
    let (work_a, mut mem) = mem.allocate_slice_fill::<f64>(plan.len, 0.0);
    let (twiddles, _mem) =
        mem.allocate_slice_fill::<f64>(transform::table_scratch_len(plan.len), 0.0);

    for (pi, field) in FIELDS.iter().enumerate().take(k) {
        pack_operand(work_a, a, plan.b, plan.len, *field);
        transform::forward(work_a, plan.len, *field, OMEGAS[pi] as f64, twiddles);
        transform::pointwise_sqr(work_a, plan.len, *field);
        transform::inverse(work_a, plan.len, *field, OMEGA_INVS[pi] as f64, twiddles);
        debug_assert!(work_a[plan.t..plan.len].iter().all(|&x| x == 0.0));
        for (kk, slot) in residues[pi * plan.t..(pi + 1) * plan.t]
            .iter_mut()
            .enumerate()
        {
            *slot = field.to_u64(work_a[kk]);
        }
    }

    garner_write_back(residues, plan.t, k, plan.b, prod);

    add::add_signed_in_place(out, Sign::Positive, prod)
}

/// Two-prime Garner reconstruction of the `t` coefficient pairs in
/// `residues` (r0 at `[0..t]`, r1 at `[t..2t]`), written into `prod` at
/// the digit bit offsets of width `b`. (Chunked callers accumulate into
/// their own product slice, so no chunk base offset is needed here.)
///
/// The modulo-`p1` arithmetic (s, d and the `d * inv01` product) runs eight
/// coefficients at a time through [`Field::P1`]'s lane operations, which
/// removes the per-coefficient u128 division of [`garner_two`]; the final
/// `r0 + p0 * u` stays scalar (one 50x50-bit product, no division). The
/// scalar tail keeps [`garner_two`].
fn garner_write_back(residues: &[u64], t: usize, k_primes: usize, b: u32, prod: &mut [Word]) {
    debug_assert!(residues.len() >= k_primes * t);
    match k_primes {
        2 => garner_write_back_2(residues, t, b, prod),
        3 => garner_write_back_3(residues, t, b, prod),
        4 => garner_write_back_4(residues, t, b, prod),
        8 => {
            debug_assert_eq!(b, 192);
            crt_write_back_8(residues, t, prod);
        }
        _ => unreachable!("unsupported prime count"),
    }
}

/// Two-prime Garner write-back (product below `P0 * P1 ~ 2^100`).
fn garner_write_back_2(residues: &[u64], t: usize, b: u32, prod: &mut [Word]) {
    let field1 = Field::P1;
    let inv01 = f64x8::splat(INV_P0_MOD_P1 as f64);

    // Append one reconstructed coefficient (little-endian limbs) at its
    // digit offset with carry ripple into `prod`.
    fn write_digit(prod: &mut [Word], k: usize, r0: u64, u: f64, b: u32) {
        let ck = u128::from(r0) + u128::from(P0) * u128::from(u as u64);
        let limbs = [ck as u64, (ck >> 64) as u64];
        crate::arch::shift_add::add_shifted_bits(prod, &limbs, k as u64 * b as u64);
    }

    let mut k = 0;
    while k + 8 <= t {
        // s = r0 mod p1 (one conditional subtraction suffices: p0 < 2 * p1),
        // d = r1 - s mod p1, u = d * inv01 mod p1; all inputs are canonical
        // [0, p1) values, so the lane path is exact.
        let r0v = load_residues(&residues[k..k + 8]);
        let r1v = load_residues(&residues[t + k..t + k + 8]);
        let s = field1.addmod_lanes(r0v, f64x8::ZERO);
        let d = field1.submod_lanes(r1v, s);
        let u = field1.mulmod_lanes(d, inv01);
        let u_arr: [f64; 8] = u.into();
        for (j, &u_lane) in u_arr.iter().enumerate() {
            write_digit(prod, k + j, residues[k + j], u_lane, b);
        }
        k += 8;
    }
    for k in k..t {
        let ck = garner_two(residues[k], residues[t + k]);
        let limbs = [ck as u64, (ck >> 64) as u64];
        crate::arch::shift_add::add_shifted_bits(prod, &limbs, k as u64 * b as u64);
    }
}

/// Three-prime Garner write-back (product below `P0 * P1 * P2 ~ 2^150`).
///
/// Incremental Garner: `u1 = (r1 - r0) * inv(p0) mod p1`, `x01 = r0 + p0 * u1`,
/// `u2 = (r2 - x01 mod p2) * inv(p0 * p1) mod p2`, `ck = x01 + (p0 * p1) * u2`.
/// The mod-`p2` steps run on lanes through [`Field::P2`]; the 150-bit
/// reconstruction stays scalar in three limbs.
fn garner_write_back_3(residues: &[u64], t: usize, b: u32, prod: &mut [Word]) {
    let field1 = Field::P1;
    let field2 = Field::P2;
    let inv01 = f64x8::splat(INV_P0_MOD_P1 as f64);
    // p0 - p2 = 2^35: both the r0 mod-p2 reduction and the pm2 factor are canonical.
    let pm2 = f64x8::splat((P0 - P2) as f64);
    let c2 = f64x8::splat(INV_P01_MOD_P2 as f64);

    /// Reconstruct one coefficient's 150-bit value into three little-endian
    /// limbs: `ck = r0 + p0 * u1 + (p0 * p1) * u2`.
    fn write_digit3(prod: &mut [Word], k: usize, r0: u64, u1: f64, u2: f64, b: u32) {
        let u1 = u1 as u64;
        let u2 = u2 as u64;
        let x01 = u128::from(r0) + u128::from(P0) * u128::from(u1); // < 2^100
        let p01 = u128::from(P0) * u128::from(P1); // < 2^100
        let t0 = u128::from(p01 as u64) * u128::from(u2); // < 2^114
        let t1 = u128::from((p01 >> 64) as u64) * u128::from(u2); // < 2^86
                                                                  // ck = x01 + t0 + t1 << 64, all limbs in u64 ranges:
        let (w0, c0) = {
            let (sum, ov) = (x01 as u64).overflowing_add(t0 as u64);
            (sum, u64::from(ov))
        };
        let mid = ((x01 >> 64) + (t0 >> 64)) as u64 + c0; // < 2^51
        let (w1, c1) = {
            let (sum, ov) = mid.overflowing_add(t1 as u64);
            (sum, u64::from(ov))
        };
        let w2 = ((t1 >> 64) as u64) + c1; // mid < 2^64: no carry into limb 2 beyond t1's
        let limbs = [w0, w1, w2];
        crate::arch::shift_add::add_shifted_bits(prod, &limbs, k as u64 * b as u64);
    }

    let mut k = 0;
    while k + 8 <= t {
        let r0v = load_residues(&residues[k..k + 8]);
        let r1v = load_residues(&residues[t + k..t + k + 8]);
        let r2v = load_residues(&residues[2 * t + k..2 * t + k + 8]);
        // First layer modulo p1.
        let s1 = field1.addmod_lanes(r0v, f64x8::ZERO);
        let d1 = field1.submod_lanes(r1v, s1);
        let u1 = field1.mulmod_lanes(d1, inv01);
        // Second layer modulo p2. u1 lives in [0, p1) with p1 slightly above
        // p2, so it is canonicalized first; every input stays canonical and
        // the lane path is exact.
        let s2 = field2.addmod_lanes(r0v, f64x8::ZERO);
        let u1c = field2.addmod_lanes(u1, f64x8::ZERO);
        let x2 = field2.addmod_lanes(s2, field2.mulmod_lanes(pm2, u1c));
        let d2 = field2.submod_lanes(r2v, x2);
        let u2 = field2.mulmod_lanes(d2, c2);
        let u1_arr: [f64; 8] = u1.into();
        let u2_arr: [f64; 8] = u2.into();
        for j in 0..8 {
            write_digit3(prod, k + j, residues[k + j], u1_arr[j], u2_arr[j], b);
        }
        k += 8;
    }
    for k in k..t {
        let ck = garner_three(residues[k], residues[t + k], residues[2 * t + k]);
        crate::arch::shift_add::add_shifted_bits(prod, &ck, k as u64 * b as u64);
    }
}

/// Scalar three-prime Garner of one coefficient into three little-endian
/// limbs (the scalar tail of [`garner_write_back_3`]).
fn garner_three(r0: u64, r1: u64, r2: u64) -> [u64; 3] {
    let s1 = if r0 >= P1 { r0 - P1 } else { r0 };
    let d1 = if r1 >= s1 { r1 - s1 } else { r1 + P1 - s1 };
    let u1 = (u128::from(d1) * u128::from(INV_P0_MOD_P1) % u128::from(P1)) as u64;
    let x01 = u128::from(r0) + u128::from(P0) * u128::from(u1);
    let x2 = (x01 % u128::from(P2)) as u64;
    let d2 = if r2 >= x2 { r2 - x2 } else { r2 + P2 - x2 };
    let u2 = (u128::from(d2) * u128::from(INV_P01_MOD_P2) % u128::from(P2)) as u64;

    let x01 = u128::from(r0) + u128::from(P0) * u128::from(u1);
    let p01 = u128::from(P0) * u128::from(P1);
    let t0 = u128::from(p01 as u64) * u128::from(u2);
    let t1 = u128::from((p01 >> 64) as u64) * u128::from(u2);
    let (w0, c0) = {
        let (sum, ov) = (x01 as u64).overflowing_add(t0 as u64);
        (sum, u64::from(ov))
    };
    let mid = ((x01 >> 64) + (t0 >> 64)) as u64 + c0;
    let (w1, c1) = {
        let (sum, ov) = mid.overflowing_add(t1 as u64);
        (sum, u64::from(ov))
    };
    let w2 = ((t1 >> 64) as u64) + c1; // mid < 2^64: no carry into limb 2 beyond t1's
    [w0, w1, w2]
}

/// Four-prime Garner write-back (product below `P0 * P1 * P2 * P3 ~ 2^200`).
///
/// Incremental Garner extended by one layer over
/// [`garner_write_back_3`]: `u3 = (r3 - x012 mod p3) * inv(p0*p1*p2) mod
/// p3`, `ck = x012 + (p0*p1*p2) * u3`. The mod-`p3` steps run on lanes
/// through [`Field::P3`], reducing the sub-products by their residuals
/// `p0 - p3 = 219 * 2^32` and `p0 * p1 mod p3` ([`PM01_MOD_P3`]); the
/// 200-bit reconstruction stays scalar in four limbs.
fn garner_write_back_4(residues: &[u64], t: usize, b: u32, prod: &mut [Word]) {
    let field1 = Field::P1;
    let field2 = Field::P2;
    let field3 = Field::P3;
    let inv01 = f64x8::splat(INV_P0_MOD_P1 as f64);
    let pm2 = f64x8::splat((P0 - P2) as f64);
    let c2 = f64x8::splat(INV_P01_MOD_P2 as f64);
    let pm3 = f64x8::splat((P0 - P3) as f64);
    let pm01 = f64x8::splat(PM01_MOD_P3 as f64);
    let c3 = f64x8::splat(INV_P012_MOD_P3 as f64);

    let mut k = 0;
    while k + 8 <= t {
        let r0v = load_residues(&residues[k..k + 8]);
        let r1v = load_residues(&residues[t + k..t + k + 8]);
        let r2v = load_residues(&residues[2 * t + k..2 * t + k + 8]);
        let r3v = load_residues(&residues[3 * t + k..3 * t + k + 8]);
        // First layer modulo p1.
        let s1 = field1.addmod_lanes(r0v, f64x8::ZERO);
        let d1 = field1.submod_lanes(r1v, s1);
        let u1 = field1.mulmod_lanes(d1, inv01);
        // Second layer modulo p2 (see `garner_write_back_3`).
        let s2 = field2.addmod_lanes(r0v, f64x8::ZERO);
        let u1c = field2.addmod_lanes(u1, f64x8::ZERO);
        let x2 = field2.addmod_lanes(s2, field2.mulmod_lanes(pm2, u1c));
        let d2 = field2.submod_lanes(r2v, x2);
        let u2 = field2.mulmod_lanes(d2, c2);
        // Third layer modulo p3: x012 = r0 + (p0 - p3) * u1
        // + (p0 * p1 mod p3) * u2 (mod p3), every input canonicalized
        // (u1 < p1 and u2 < p2 sit a hair above p3, and p0 < 2 * p3).
        let s3 = field3.addmod_lanes(r0v, f64x8::ZERO);
        let u1p = field3.addmod_lanes(u1, f64x8::ZERO);
        let u2p = field3.addmod_lanes(u2, f64x8::ZERO);
        let x3 = field3.addmod_lanes(s3, field3.mulmod_lanes(pm3, u1p));
        let x3 = field3.addmod_lanes(x3, field3.mulmod_lanes(pm01, u2p));
        let d3 = field3.submod_lanes(r3v, x3);
        let u3 = field3.mulmod_lanes(d3, c3);
        let u1_arr: [f64; 8] = u1.into();
        let u2_arr: [f64; 8] = u2.into();
        let u3_arr: [f64; 8] = u3.into();
        for j in 0..8 {
            write_digit4(
                prod,
                k + j,
                residues[k + j],
                u1_arr[j] as u64,
                u2_arr[j] as u64,
                u3_arr[j] as u64,
                b,
            );
        }
        k += 8;
    }
    for k in k..t {
        let ck =
            garner_four(residues[k], residues[t + k], residues[2 * t + k], residues[3 * t + k]);
        crate::arch::shift_add::add_shifted_bits(prod, &ck, k as u64 * b as u64);
    }
}

/// Reconstruct one four-prime coefficient
/// `ck = r0 + p0 * u1 + (p0 * p1) * u2 + (p0 * p1 * p2) * u3` (`< 2^200`)
/// into four little-endian limbs. Shared by the lane path's per-digit
/// builder and the scalar tail.
fn reconstruct4(r0: u64, u1: u64, u2: u64, u3: u64) -> [u64; 4] {
    let x01 = u128::from(r0) + u128::from(P0) * u128::from(u1); // < 2^100
    let p01 = u128::from(P0) * u128::from(P1); // < 2^100
                                               // x012 = x01 + p01 * u2 (< 2^151), in three limbs.
    let t0 = u128::from(p01 as u64) * u128::from(u2); // < 2^114
    let t1 = u128::from((p01 >> 64) as u64) * u128::from(u2); // < 2^87
    let (l0, c0) = {
        let (sum, ov) = (x01 as u64).overflowing_add(t0 as u64);
        (sum, u64::from(ov))
    };
    let mid = (x01 >> 64) + (t0 >> 64) + u128::from(c0); // < 2^51
    let (l1, c1) = {
        let (sum, ov) = (mid as u64).overflowing_add(t1 as u64);
        (sum, u64::from(ov))
    };
    let l2 = ((mid >> 64) + (t1 >> 64) + u128::from(c1)) as u64; // < 2^24
                                                                 // p012 = p01 * P2 (< 2^151), in three limbs.
    let m0 = u128::from(p01 as u64) * u128::from(P2); // < 2^114
    let m1t = u128::from((p01 >> 64) as u64) * u128::from(P2); // < 2^87
    let m1w = (m0 >> 64) + m1t; // < 2^88
    let m1 = m1w as u64;
    let m2 = (m1w >> 64) as u64; // < 2^24
                                 // ck = x012 + u3 * p012, accumulated region-wise in u128.
    let r0v = u128::from(l0) + u128::from(u3) * (m0 & u64::MAX as u128);
    let w0 = r0v as u64;
    // u3 * p012 = u3*L0 + (u3*L1) << 64 + (u3*L2) << 128: each product
    // spans two adjacent regions, and its high part travels through the
    // previous region's carry — never added explicitly.
    let r1v = u128::from(l1) + (r0v >> 64) + u128::from(u3) * u128::from(m1);
    let w1 = r1v as u64;
    let r2v = u128::from(l2) + (r1v >> 64) + u128::from(u3) * u128::from(m2);
    let w2 = r2v as u64;
    let w3 = (r2v >> 64) as u64;
    [w0, w1, w2, w3]
}

/// One four-prime coefficient's lane-path write-back: the lane round's
/// `u1`, `u2`, `u3` are canonical residues (exact in binary64), so the
/// `as u64` casts recover them exactly.
fn write_digit4(prod: &mut [Word], k: usize, r0: u64, u1: u64, u2: u64, u3: u64, b: u32) {
    let limbs = reconstruct4(r0, u1, u2, u3);
    crate::arch::shift_add::add_shifted_bits(prod, &limbs, k as u64 * b as u64);
}

/// Scalar four-prime Garner of one coefficient into four little-endian
/// limbs (the scalar tail of [`garner_write_back_4`]). The mod-`p3`
/// rounds ride the same residuals as the lane path — `x012 mod p3`
/// never materializes its 151-bit value.
fn garner_four(r0: u64, r1: u64, r2: u64, r3: u64) -> [u64; 4] {
    let s1 = if r0 >= P1 { r0 - P1 } else { r0 };
    let d1 = if r1 >= s1 { r1 - s1 } else { r1 + P1 - s1 };
    let u1 = (u128::from(d1) * u128::from(INV_P0_MOD_P1) % u128::from(P1)) as u64;
    let x2 = ((u128::from(r0) + u128::from(P0 - P2) * u128::from(u1)) % u128::from(P2)) as u64;
    let d2 = if r2 >= x2 { r2 - x2 } else { r2 + P2 - x2 };
    let u2 = (u128::from(d2) * u128::from(INV_P01_MOD_P2) % u128::from(P2)) as u64;
    let x3 = ((u128::from(r0)
        + u128::from(P0 - P3) * u128::from(u1)
        + u128::from(PM01_MOD_P3) * u128::from(u2))
        % u128::from(P3)) as u64;
    let d3 = if r3 >= x3 { r3 - x3 } else { r3 + P3 - x3 };
    let u3 = (u128::from(d3) * u128::from(INV_P012_MOD_P3) % u128::from(P3)) as u64;
    reconstruct4(r0, u1, u2, u3)
}

/// Load eight little-endian u64 residues (all below 2^50, exact in f64)
/// into a lane vector.
#[inline]
fn load_residues(residues: &[u64]) -> f64x8 {
    debug_assert!(residues.len() == 8);
    let mut arr = [0.0f64; 8];
    for (dst, &src) in arr.iter_mut().zip(residues) {
        *dst = src as f64;
    }
    f64x8::from(arr)
}

#[cfg(test)]
mod tests;
