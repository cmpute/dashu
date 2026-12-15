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
use field::banked::{
    INV_P012_MOD_P3, INV_P01_MOD_P2, OMEGA2, OMEGA3, OMEGA4, OMEGA5, OMEGA6, OMEGA7, OMEGA_INV2,
    OMEGA_INV3, OMEGA_INV4, OMEGA_INV5, OMEGA_INV6, OMEGA_INV7, P2, P3,
};
use field::{
    Field, INTEGER_ROUNDING_BIAS, INTEGER_ROUNDING_BIAS_BITS, INV_P0_MOD_P1, OMEGA0, OMEGA1,
    OMEGA_INV0, OMEGA_INV1, P0, P1,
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
/// any plan. The bound is sized for the two-prime layout the planner
/// selects; the wider pipelines carry more residues per coefficient but
/// fewer coefficients (at most `3/64`, `4/92` and `8/192` of the input bits
/// in residues against the bound's `2/40`), so their residue
/// arrays fit `2 * t_cap` too (down to a 15-word total; below that the
/// slack covers the few words of difference). Monotone in `total_cap`, so
/// it also bounds the tail shapes that recursive chunked callers may
/// re-dispatch into this backend. A square needs strictly less than the
/// multiplication layout, so the bound covers both operations.
pub(crate) fn memory_requirement_envelope(total_cap: usize) -> Layout {
    // u128 so that even a `usize::MAX` cap cannot overflow the bit count;
    // the saturating conversion happens before the clamp, never after it.
    let bits = total_cap as u128 * u128::from(Word::BITS);
    let t_cap = u64::try_from((bits + 39) / 40)
        .unwrap_or(u64::MAX)
        .min(MAX_LEN_POINTS);
    let len_cap = t_cap.max(2).next_power_of_two().min(MAX_LEN_POINTS);
    let lane_words = mem::size_of::<f64>() / mem::size_of::<Word>();
    let total_words = total_cap + 2 * t_cap as usize + 3 * len_cap as usize * lane_words + 64;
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

/// Exact scratch budget of one [`add_signed_product_chunked`] call with
/// this shape: the long-lived spectra and the persistent stage twiddle
/// tables (both primes' b-hat plus a forward/inverse table pair), the
/// per-chunk residues, product and work array, plus the tail re-dispatch
/// budget (the chunk loop's tail re-enters the ladder while the spectra
/// stay alive, so it adds up).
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
    memory::add_layout(own, tail_layout)
}

/// Monotone upper bound of [`memory_requirement_chunked_plan`] over every
/// chunked shape with smaller operand `<= smaller_cap` words (the bound is
/// independent of the total).
///
/// Every plan at this smaller side has `len <= len_cap` (the largest
/// candidate length is the `2 * smaller` chunk's convolution at the
/// narrowest digit width — the candidate lengths never exceed it) and
/// `chunk_words <= cc`: a chunk of `w` words needs
/// `ceil(64 w / b) + n - 1 <= len` points at digit width `b <= 45`, so
/// `w <= (len_cap + 1) * 45 / 64`. Both bounds depend only on the smaller
/// side, so the envelope is independent of (and monotone in) the total.
///
/// The tail `(ta, tb)` re-dispatches through the ladder with
/// `ta < cc, tb <= smaller_cap`. When `ta < 3 * smaller_cap` the
/// dispatcher cannot re-enter the chunked backend (`is_chunked` is false),
/// so a chunk-free chain envelope bounds it. When
/// `ta >= 3 * smaller_cap`, the nested chunked plan obeys the same
/// `len_cap`/`cc` bounds and its own tail is again below
/// `3 * smaller_cap`: a nested tail that large would need
/// `ta >= chunk + 3 * smaller_cap > cc + 3 * smaller_cap`, past the chunk
/// bound (the planner only picks `chunk < la`, so `ta mod chunk` subtracts
/// at least one full chunk). One nested plan's own budget plus the
/// chunk-free envelope therefore dominates either case, and level 0's own
/// budget is alive through both, giving `own + (own + plain)`.
///
/// The eight-prime chunked plans (192-bit digits, whole-divisor chunks, no
/// tail) are bounded alongside: their candidate lengths stop at the plan
/// length of the `2 * smaller` chunk's convolution — at most
/// `ceil(2 * smaller / 3) + ceil(smaller / 3)` digits, three words each —
/// and their own budget is `25 * len - 16` lanes (spectra, stage tables
/// and the work array over eight primes) plus `8 * t` residues and the
/// chunk product (`chunk + smaller`, with `chunk <= 3 * len`), so the
/// larger of the two pipelines' bounds covers every plan. Such a plan
/// leaves no tail, so it can only ever be the last level: a two-prime
/// plan's tail (bounded as above) may re-enter as an eight-prime plan, never
/// the reverse.
pub(crate) fn memory_requirement_chunked_envelope(smaller_cap: usize) -> Layout {
    let word_bits = u64::from(Word::BITS);
    let bits_cap = smaller_cap as u128 * 3 * u128::from(word_bits);
    let t_cap = u64::try_from((bits_cap + 39) / 40)
        .unwrap_or(u64::MAX)
        .min(MAX_LEN_POINTS);
    let len_cap = t_cap.max(2).next_power_of_two().min(MAX_LEN_POINTS);
    let cc = u64::try_from(
        u128::from(len_cap.saturating_add(1)) * u128::from(MAX_DIGIT_BITS_TWO_PRIME)
            / u128::from(word_bits),
    )
    .unwrap_or(u64::MAX);
    let lane_words = mem::size_of::<f64>() / mem::size_of::<Word>();
    // f64: b-hat (2*len) + stage tables (4*len) + work array (len);
    // u64: residues (2*t), the chunk product (chunk + smaller), slack.
    let own_words = (2 * len_cap + 4 * len_cap + len_cap) as usize * lane_words
        + t_cap as usize * 2
        + (cc.saturating_add(smaller_cap as u64)) as usize
        + 64;
    let own = memory::array_layout::<Word>(own_words);
    // The eight-prime plans' own budget under the length bound above
    // (`8 * t + 3 * len <= 11 * len`: `t <= len`). The saturating
    // conversions keep a `usize::MAX` cap from overflowing.
    let short_bits = smaller_cap as u128 * u128::from(word_bits);
    let t8_cap = u64::try_from((2 * short_bits + 191) / 192 + (short_bits + 191) / 192)
        .unwrap_or(u64::MAX)
        .min(MAX_LEN_POINTS);
    let len8_cap = plan_len(t8_cap).map_or(MAX_LEN_POINTS, |len| len as u64);
    let own8_words =
        (25 * len8_cap.saturating_sub(16) + 11 * len8_cap) as usize * lane_words + smaller_cap + 64;
    let own = memory::max_layout(own, memory::array_layout::<Word>(own8_words));
    let plain = super::memory_chain_budget_envelope_without_chunked(
        usize::try_from(cc.saturating_add(smaller_cap as u64)).unwrap_or(usize::MAX),
        smaller_cap,
    );
    memory::add_layout(own, memory::add_layout(own, plain))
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
    let mut chunk_loop = |c_slice: &mut [Word],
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
/// `lo = x & (2^50 - 1)` and `d = 2^50 - p` (see the `banked` selection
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
mod tests {
    use super::*;
    use crate::memory::MemoryAllocation;
    #[cfg(not(feature = "std"))]
    use alloc::vec;
    #[cfg(not(feature = "std"))]
    use alloc::vec::Vec;
    use field::banked::{P4, P5, P6, P7};

    /// Reference schoolbook product as little-endian 64-bit digits (each
    /// u128 entry is kept below 2^64, so `words_from_digits` is lossless).
    fn schoolbook_mul(a: &[Word], b: &[Word]) -> Vec<u128> {
        const MASK: u128 = u64::MAX as u128;
        let mut out = vec![0u128; a.len() + b.len()];
        for (i, &x) in a.iter().enumerate() {
            let mut carry: u128 = 0;
            for (j, &y) in b.iter().enumerate() {
                let prod = u128::from(x) * u128::from(y); // < 2^128
                let cur = out[i + j] + (prod & MASK) + carry; // < 3 * 2^64
                out[i + j] = cur & MASK;
                carry = (prod >> 64) + (cur >> 64); // < 2^64 + 2
            }
            // fold the row carry into the next digits
            let mut k = i + b.len();
            loop {
                let sum = out[k] + carry; // < 2^65
                out[k] = sum & MASK;
                carry = sum >> 64;
                if carry == 0 {
                    break;
                }
                k += 1;
            }
        }
        out
    }

    fn schoolbook_sqr(a: &[Word]) -> Vec<u128> {
        schoolbook_mul(a, a)
    }

    fn words_from_digits(digits: &[u128]) -> Vec<Word> {
        digits
            .iter()
            .map(|&d| {
                debug_assert!(d <= u64::MAX as u128);
                d as u64
            })
            .collect()
    }

    fn lcg(state: &mut u64) -> u64 {
        *state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        *state >> 16
    }

    fn random_words(len: usize, state: &mut u64) -> Vec<Word> {
        (0..len).map(|_| lcg(state)).collect()
    }

    fn run_mul(a: &[Word], b: &[Word]) -> Vec<Word> {
        let plan = plan(a.len(), b.len(), Op::Mul).expect("plan expected feasible");
        let layout = memory_requirement(a.len(), b.len(), Op::Mul).expect("budget");
        let mut alloc = MemoryAllocation::new(layout);
        let mut memory = alloc.memory();
        let mut c = vec![0 as Word; a.len() + b.len()];
        let carry = add_signed_product(&mut c, Sign::Positive, a, b, &plan, &mut memory);
        assert_eq!(carry, 0);
        c
    }

    fn run_sqr(a: &[Word]) -> Vec<Word> {
        let plan = plan(a.len(), a.len(), Op::Sqr).expect("plan expected feasible");
        let layout = memory_requirement(a.len(), a.len(), Op::Sqr).expect("budget");
        let mut alloc = MemoryAllocation::new(layout);
        let mut memory = alloc.memory();
        let mut out = vec![0 as Word; 2 * a.len()];
        let carry = square_into_zeroed(&mut out, a, &plan, &mut memory);
        assert_eq!(carry, 0);
        out
    }

    #[test]
    fn test_garner_write_back_matches_scalar() {
        // The lane path of garner_write_back must agree with the scalar
        // garner_two on every residue, including values that exercise the
        // conditional subtract/borrow (r0 >= p1) and lane boundaries.
        let t = 24usize; // three full batches of eight
        let b = 45u32;
        let mut state = 0x600d_600d_600d_600du64;
        let mut residues = vec![0u64; 2 * t];
        let hard_r0 = [0u64, 1, P0 - 1, P1 - 1, P1, P1 + 1, P0 >> 1, 12_345];
        let hard_r1 = [0u64, 1, P1 - 1, P1 >> 1, 65_535, 2_000_000, 99, 7];
        for i in 0..t {
            residues[i] = hard_r0[i % hard_r0.len()];
            residues[t + i] = hard_r1[i % hard_r1.len()];
        }
        for r0 in residues[..t].iter_mut() {
            *r0 = lcg(&mut state) % P0;
        }
        for r1 in residues[t..].iter_mut() {
            *r1 = lcg(&mut state) % P1;
        }
        // sprinkle the hard values back in so both paths see them
        residues[0] = P0 - 1;
        residues[1] = P1; // >= p1: exercises the conditional subtraction
        residues[2] = 0;
        residues[t] = P1 - 1;
        residues[t + 1] = 0;
        residues[t + 2] = P1 - 1;

        // prod buffer large enough for t digits of b bits (t * b < 8 * 64)
        let words = t * b as usize / 64 + 2;
        let mut via_simd = vec![0 as Word; words];
        let mut via_scalar = vec![0 as Word; words];
        garner_write_back(&residues, t, 2, b, &mut via_simd);
        for k in 0..t {
            let ck = garner_two(residues[k], residues[t + k]);
            let limbs = [ck as u64, (ck >> 64) as u64];
            crate::arch::shift_add::add_shifted_bits(&mut via_scalar, &limbs, k as u64 * b as u64);
        }
        assert_eq!(via_simd, via_scalar);
    }

    #[test]
    fn test_garner_three_congruences() {
        // The banked three-prime Garner must satisfy ck = r_i (mod p_i) for
        // every prime, stay below 2^150, and agree between random and
        // adversarial residues (values that exercise the conditional
        // subtracts in all three layers).
        let reduce = |limbs: &[u64; 3], m: u64| -> u64 {
            // ck = w0 + w1*2^64 + w2*2^128 (mod m), in u128 pieces
            let t1 = ((1u128 << 64) % u128::from(m)) as u64;
            let t2 = ((u128::from(t1) * u128::from(t1)) % u128::from(m)) as u64;
            let v = u128::from(limbs[0])
                + u128::from(limbs[1]) * u128::from(t1)
                + u128::from(limbs[2]) * u128::from(t2);
            (v % u128::from(m)) as u64
        };
        let mut state = 0x321_fedc_ba98_7654u64;
        let hard = [0u64, 1, P0 - 1, P1 - 1, P2 - 1, P2, P2 + 1];
        for i in 0..600u32 {
            let (r0, r1, r2) = if i < 64 {
                let a = hard[(i / 8) as usize % hard.len()];
                let b = hard[(i % 7) as usize];
                let c = hard[((i * 5 + 3) % 7) as usize];
                (a % P0, b % P1, c % P2)
            } else {
                (lcg(&mut state) % P0, lcg(&mut state) % P1, lcg(&mut state) % P2)
            };
            let limbs = garner_three(r0, r1, r2);
            assert!(limbs[2] < 1 << 30, "ck exceeds 150 bits: {limbs:?}");
            assert_eq!(reduce(&limbs, P0), r0 % P0);
            assert_eq!(reduce(&limbs, P1), r1 % P1);
            assert_eq!(reduce(&limbs, P2), r2 % P2);
        }
    }

    #[test]
    fn test_plan_chunked_reference_shapes() {
        // lb = 100 words at b = 45. The mixed-radix length 3*2^7 = 384
        // covers a chunk of (384 - 143 + 1) * 45 / 64 = 170 words (m =
        // 242, t = 384 = len) — the planner picks three 170-word chunks
        // (510 words) plus a 90-word tail over the pure length 512 with
        // its 260-word chunks, scoring fewer butterflies per chunk.
        let p = plan_chunked(600, 100).unwrap();
        assert_eq!((p.b, p.m, p.n, p.t, p.len, p.chunk_words), (45, 242, 143, 384, 384, 170));
        // la only bounds the chunk count; the plan is identical for any
        // heavily unbalanced total.
        let p2 = plan_chunked(10_000, 100).unwrap();
        assert_eq!(p2.chunk_words, p.chunk_words);
        assert_eq!(p2.len, p.len);
    }

    fn run_chunked(a: &[Word], b: &[Word]) -> Vec<Word> {
        let plan = plan_chunked(a.len(), b.len()).expect("chunked plan feasible");
        let layout = memory_requirement_chunked_plan(&plan, a.len(), b.len());
        let mut alloc = MemoryAllocation::new(layout);
        let mut memory = alloc.memory();
        let mut c = vec![0 as Word; a.len() + b.len()];
        let carry = add_signed_product_chunked(&mut c, Sign::Positive, a, b, &plan, &mut memory);
        assert_eq!(carry, 0);
        c
    }

    #[test]
    fn test_chunked_matches_schoolbook() {
        let mut state = 0x1234_5678_9abc_def0u64;
        let shapes: &[(usize, usize)] = &[
            (200, 100),   // exactly one chunk, no tail
            (201, 100),   // one chunk + 1-word tail
            (300, 100),   // one chunk + full-length tail
            (400, 100),   // two chunks, no tail
            (401, 100),   // two chunks + 1-word tail
            (599, 100),   // two chunks + tail just below the short operand
            (600, 100),   // three chunks, no tail
            (601, 100),   // three chunks + tiny tail
            (999, 100),   // tail re-dispatch swaps operands (tail < b)
            (1000, 100),  // ten chunks
            (2000, 100),  // twenty chunks
            (1600, 400),  // two chunks of 800
            (3999, 1333), // ratio ~3:1 near the chunking boundary
        ];
        for &(la, lb) in shapes {
            let a = random_words(la, &mut state);
            let b = random_words(lb, &mut state);
            let got = run_chunked(&a, &b);
            let expected = schoolbook_mul(&a, &b);
            assert_eq!(got, words_from_digits(&expected), "chunked {la}x{lb}");
            // leading-zero high words in the long operand must not matter
            let mut a_padded = a.clone();
            a_padded[la - 1] = 0;
            let got = run_chunked(&a_padded, &b);
            let expected = schoolbook_mul(&a_padded, &b);
            assert_eq!(got, words_from_digits(&expected), "chunked {la}x{lb} padded");
        }
        // all-ones operands stress the coefficient carry chains
        for &(la, lb) in &[(400usize, 100usize), (800, 200)] {
            let a = vec![Word::MAX; la];
            let b = vec![Word::MAX; lb];
            let got = run_chunked(&a, &b);
            assert_eq!(got, words_from_digits(&schoolbook_mul(&a, &b)));
        }
    }

    #[test]
    fn test_chunked_budget_is_exact() {
        // Allocating exactly the budgeted scratch must succeed for every
        // swept shape, including non-zero tails of every size class.
        let mut state = 0x0ff1_cee2_3d4c_5b6au64;
        for &lb in &[100usize, 200] {
            let b = random_words(lb, &mut state);
            let chunk_words = 2 * lb;
            // tails at chunk boundary -1/0/+1 and at the full length
            for &extra in &[
                0usize,
                chunk_words - 1,
                chunk_words,
                chunk_words + 1,
                lb - 1,
                lb,
            ] {
                let la = 2 * chunk_words + extra;
                let a = random_words(la, &mut state);
                let plan = plan_chunked(la, lb).unwrap();
                let layout = memory_requirement_chunked_plan(&plan, la, lb);
                let mut alloc = MemoryAllocation::new(layout);
                let mut memory = alloc.memory();
                let mut c = vec![0 as Word; la + lb];
                let carry =
                    add_signed_product_chunked(&mut c, Sign::Positive, &a, &b, &plan, &mut memory);
                assert_eq!(carry, 0);
                assert_eq!(c, words_from_digits(&schoolbook_mul(&a, &b)));
            }
        }
    }

    #[test]
    fn test_plan_chunked_degenerate() {
        // single-chunk degenerate: la just above 2*lb still plans; empty
        // operands do not
        assert!(plan_chunked(201, 100).is_some());
        assert!(plan_chunked(0, 100).is_none());
        assert!(plan_chunked(100, 0).is_none());
    }

    #[test]
    fn test_plan_reference_shapes() {
        // The end-to-end vector shape from the backend spec: two 2-word
        // operands plan to b=45, 3 digits each, 5 coefficients. The
        // mixed-radix length 3*2 = 6 covers t = 5 (the pure length would
        // be 8).
        let p = plan(2, 2, Op::Mul).unwrap();
        assert_eq!((p.b, p.m, p.n, p.t, p.len), (45, 3, 3, 5, 6));

        // 65,536-bit operands: b=44, 1490 digits, 2979 coefficients.
        // Mixed length 3*2^10 = 3072 covers t = 2979 (pure: 4096).
        let p = plan(1024, 1024, Op::Mul).unwrap();
        assert_eq!((p.b, p.m, p.n, p.t, p.len), (44, 1490, 1490, 2979, 3072));

        // 179,200-bit operands: b=44 (feasible with ~1% headroom). t =
        // 8145 needs more than 3*2^11 = 6144, so the pure length 8192 wins.
        let p = plan(2800, 2800, Op::Mul).unwrap();
        assert_eq!((p.b, p.m, p.n, p.t, p.len), (44, 4073, 4073, 8145, 8192));

        // Squares share the shape.
        let ps = plan(1024, 1024, Op::Sqr).unwrap();
        assert_eq!((ps.b, ps.m, ps.n, ps.t, ps.len), (44, 1490, 1490, 2979, 3072));

        // Unbalanced within the 1:3 band.
        let p = plan(300, 120, Op::Mul).unwrap();
        assert_eq!(p.m, (300 * 64 + 44) / 45);
        assert_eq!(p.n, (120 * 64 + 44) / 45);
        assert_eq!(p.t, p.m + p.n - 1);
    }

    #[test]
    fn test_plan_rejections() {
        assert!(plan(0, 5, Op::Mul).is_none());
        assert!(plan(5, 0, Op::Mul).is_none());
        // Beyond the 2^32-point cap: ~2e9 words each would need ~5.7e9
        // coefficients at the widest width. Pure arithmetic, no allocation.
        assert!(plan(2_000_000_000, 2_000_000_000, Op::Mul).is_none());
    }

    #[test]
    fn test_garner_two_boundaries() {
        let p0 = u128::from(P0);
        let p1 = u128::from(P1);
        let capacity = p0 * p1;
        // value 0
        assert_eq!(garner_two(0, 0), 0);
        // value P - 1
        assert_eq!(garner_two(P0 - 1, P1 - 1), capacity - 1);
        // value p0: r0 = 0, r1 = p0 mod p1
        assert_eq!(garner_two(0, (p0 % p1) as u64), p0);
        // value p1: r0 = p1 mod p0, r1 = 0
        assert_eq!(garner_two((p1 % p0) as u64, 0), p1);
        // random residues satisfy both congruences and stay below P
        let mut state = 0x1234_5678_9abc_def0u64;
        for _ in 0..1000 {
            let r0 = lcg(&mut state) % P0;
            let r1 = lcg(&mut state) % P1;
            let v = garner_two(r0, r1);
            assert!(v < capacity);
            assert_eq!(v % u128::from(P0), u128::from(r0));
            assert_eq!(v % u128::from(P1), u128::from(r1));
        }
    }

    #[test]
    fn test_end_to_end_reference_vector() {
        // (2^128 - 1)^2 from two all-ones operands: covers cross-word digit
        // splitting, both CRT lanes, carry between coefficients and the
        // zero padding of the top of the product.
        let a = [Word::MAX, Word::MAX];
        let expected: [u128; 4] = [1, 0, 0xffff_ffff_ffff_fffe, 0xffff_ffff_ffff_ffff];
        let expected_words: Vec<Word> = expected.iter().map(|&d| d as u64).collect();
        assert_eq!(words_from_digits(&schoolbook_sqr(&a)), expected_words);

        let got = run_mul(&a, &a);
        assert_eq!(got, expected_words);
        let got = run_sqr(&a);
        assert_eq!(got, expected_words);
    }

    #[test]
    fn test_forced_mul_matches_schoolbook() {
        let mut state = 0x0f1e_2d3c_4b5a_6978u64;
        let sizes: &[(usize, usize)] = &[
            (1, 1),
            (1, 2),
            (2, 2),
            (2, 3),
            (3, 3),
            (1, 5),
            (5, 1),
            (2, 5),
            (5, 5),
            (3, 8),
            (8, 8),
            (5, 12),
            (12, 12),
        ];
        for &(la, lb) in sizes {
            let a = random_words(la, &mut state);
            let b = random_words(lb, &mut state);
            let got = run_mul(&a, &b);
            let expected = schoolbook_mul(&a, &b);
            assert_eq!(got, words_from_digits(&expected), "mul {la}x{lb}");
        }
    }

    #[test]
    fn test_forced_sqr_matches_schoolbook() {
        let mut state = 0x0102_0304_0506_0708u64;
        for &len in &[1usize, 2, 3, 4, 5, 8, 11, 16] {
            let a = random_words(len, &mut state);
            let got = run_sqr(&a);
            let expected = schoolbook_sqr(&a);
            assert_eq!(got, words_from_digits(&expected), "sqr {len}");
        }
    }

    #[test]
    fn test_forced_all_ones_and_zero_operands() {
        // all-ones words stress the coefficient carry chains
        for &len in &[2usize, 3, 5] {
            let a = vec![Word::MAX; len];
            let got = run_mul(&a, &a);
            assert_eq!(got, words_from_digits(&schoolbook_mul(&a, &a)));
            let got = run_sqr(&a);
            assert_eq!(got, words_from_digits(&schoolbook_sqr(&a)));
        }

        // zero operand: c keeps its value, carry is zero
        let plan = plan(2, 2, Op::Mul).unwrap();
        let layout = memory_requirement(2, 2, Op::Mul).unwrap();
        let mut alloc = MemoryAllocation::new(layout);
        let mut memory = alloc.memory();
        let mut c = vec![1 as Word, 2, 3, 4];
        let carry =
            add_signed_product(&mut c, Sign::Positive, &[0, 0], &[7, 9], &plan, &mut memory);
        assert_eq!(carry, 0);
        assert_eq!(c, vec![1 as Word, 2, 3, 4]);

        // negative sign: c -= a * b from a zeroed buffer wraps, and the
        // borrow out of the 4-word buffer is returned as -1
        let mut s1 = 0x5a5a_5a5a_5a5a_5a5au64;
        let mut s2 = 0xa5a5_a5a5_a5a5_a5a5u64;
        let a = random_words(2, &mut s1);
        let b = random_words(2, &mut s2);
        let mut c = vec![0 as Word; 4];
        let borrow = add_signed_product(&mut c, Sign::Negative, &a, &b, &plan, &mut memory);
        assert_eq!(borrow, -1);
        let prod = schoolbook_mul(&a, &b);
        let mut expected = [0u64; 4];
        let mut out_borrow = 0u64;
        for k in 0..4 {
            let (w1, b1) = 0u64.overflowing_sub(prod[k] as u64);
            let (w2, b2) = w1.overflowing_sub(out_borrow);
            expected[k] = w2;
            out_borrow = u64::from(b1 | b2);
        }
        assert_eq!(c, expected);
    }

    #[test]
    fn test_budget_is_exact_for_sweep() {
        // Allocating exactly the budgeted scratch must succeed for every
        // swept shape: `allocate_slice_fill` panics on any under-budget.
        let mut state = 0x7654_3210_fedc_ba98u64;
        for &len in &[1usize, 2, 3, 4, 7, 8, 15, 16, 32, 64] {
            let a = random_words(len, &mut state);
            for op in [Op::Mul, Op::Sqr] {
                let plan = plan(len, len, op).unwrap();
                let layout = memory_requirement(len, len, op).unwrap();
                let mut alloc = MemoryAllocation::new(layout);
                let mut memory = alloc.memory();
                let mut c = vec![0 as Word; 2 * len];
                match op {
                    Op::Mul => {
                        let carry =
                            add_signed_product(&mut c, Sign::Positive, &a, &a, &plan, &mut memory);
                        assert_eq!(carry, 0);
                    }
                    Op::Sqr => {
                        let carry = square_into_zeroed(&mut c, &a, &plan, &mut memory);
                        assert_eq!(carry, 0);
                    }
                }
                assert_eq!(c, words_from_digits(&schoolbook_mul(&a, &a)));
            }
        }
        // a couple of unbalanced shapes too
        for &(la, lb) in &[(1usize, 3usize), (3, 1), (2, 6)] {
            let a = random_words(la, &mut state);
            let b = random_words(lb, &mut state);
            let plan = plan(la, lb, Op::Mul).unwrap();
            let layout = memory_requirement(la, lb, Op::Mul).unwrap();
            let mut alloc = MemoryAllocation::new(layout);
            let mut memory = alloc.memory();
            let mut c = vec![0 as Word; la + lb];
            let carry = add_signed_product(&mut c, Sign::Positive, &a, &b, &plan, &mut memory);
            assert_eq!(carry, 0);
            assert_eq!(c, words_from_digits(&schoolbook_mul(&a, &b)));
        }
    }

    #[test]
    fn test_envelope_covers_exact_budget() {
        // The envelope must dominate the exact budget of every shape within
        // its cap (dispatch may route any of them to this backend).
        for &cap in &[2usize, 3, 8, 64, 1000, 4096] {
            let envelope = memory_requirement_envelope(cap);
            for &la in &[1usize, 2, cap / 2, cap] {
                let lb = cap - la;
                if lb == 0 {
                    continue;
                }
                if let Some(exact) = memory_requirement(la, lb, Op::Mul) {
                    assert!(
                        exact.size() <= envelope.size(),
                        "exact {exact:?} > envelope {envelope:?} at cap {cap}"
                    );
                }
            }
        }
    }

    #[test]
    fn test_chunked_envelope_covers_exact_budget() {
        // The chunked envelope must dominate the exact budget of every
        // shape within its caps — division and GCD recursions route through
        // envelopes without knowing the operand lengths. The sweep covers
        // every candidate class the planner can pick (capacity chunks with
        // large tails, aligned no-tail chunkings, near-boundary shapes).
        for &(lb, la) in &[
            (100usize, 300),
            (100, 600),
            (100, 1_001),
            (100, 5_000),
            (200, 2_000),
            (333, 3_999),
            (1_000, 3_000),
            (1_000, 4_000),
            (8_000, 48_000),
            (8_000, 80_000),
        ] {
            let plan = plan_chunked(la, lb).expect("chunked plan feasible");
            let exact = memory_requirement_chunked_plan(&plan, la, lb);
            let env = memory_requirement_chunked_envelope(lb);
            assert!(
                exact.size() <= env.size(),
                "exact {exact:?} > chunked envelope {env:?} at {la}x{lb} (chunk {})",
                plan.chunk_words
            );
        }
    }

    /// The two envelopes must dominate the eight-prime plans' exact budgets
    /// as they do the two-prime ones: a routed shape is budgeted through
    /// `candidate` at the top level, but division and GCD recursions reach
    /// the same shapes through envelopes. Fixed shapes around the short
    /// side's length cliffs, where the eight-prime plan's chunk capacity
    /// (`3 * len` words) exceeds the two-prime bound the envelope was
    /// originally sized for.
    #[test]
    fn test_eight_prime_envelope_covers_exact_budget() {
        for &lb in &[
            1usize, 2, 3, 5, 7, 13, 50, 100, 266, 267, 300, 410, 411, 512, 683, 684, 800, 1_000,
            1_365, 1_366, 2_000, 4_096, 5_000, 8_192, 10_000, 16_384, 20_000,
        ] {
            for &la in &[lb, lb + 1, 2 * lb, 3 * lb - 1] {
                if let Some(plan) = plan_eight_prime(la, lb, Op::Mul) {
                    let exact = memory_requirement_plan(&plan, la + lb);
                    let env = memory_requirement_envelope(la + lb);
                    assert!(
                        exact.size() <= env.size(),
                        "balanced: exact {exact:?} > envelope {env:?} at {la}x{lb} (L {})",
                        plan.len
                    );
                }
            }
            for &la in &[
                3 * lb,
                3 * lb + 1,
                4 * lb,
                5 * lb,
                6 * lb + 7,
                7 * lb,
                9 * lb + 3,
                12 * lb,
                17 * lb + 1,
                25 * lb,
                40 * lb + 13,
            ] {
                if let Some(plan) = plan_chunked_8(la, lb) {
                    let exact = memory_requirement_chunked_plan(&plan, la, lb);
                    let env = memory_requirement_chunked_envelope(lb);
                    assert!(
                        exact.size() <= env.size(),
                        "chunked: exact {exact:?} > envelope {env:?} at {la}x{lb} (W {}, L {})",
                        plan.chunk_words,
                        plan.len
                    );
                }
            }
        }
        // The sweep reached both planners' whole-divisor plans and the
        // eight-prime plans at the tiny caps the tuning feature can route.
        assert!(plan_chunked_8(120, 40).is_some());
        assert!(plan_chunked_8(3 * 410, 410).is_some());
        assert!(plan_eight_prime(2, 1, Op::Mul).is_some());
    }

    /// Benchmark the forced FMA-NTT backend against the kernels it would
    /// replace (Toom-4, the integer NTT) and against the default dispatch
    /// (which has the backend disabled by default), for balanced shapes and
    /// shapes just inside the 3:1 chunking boundary. The squaring table
    /// lives in `sqr`'s tests (`crossover_fma_ntt_sqr`).
    ///
    /// Run on the target machine with native codegen:
    /// ```sh
    /// RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release \
    ///   --features fma-ntt,tuning --lib crossover_fma_ntt \
    ///   -- --ignored --nocapture
    /// ```
    ///
    /// The output tables (best of 5 after 1 warmup, milliseconds per call)
    /// decide the default thresholds: only ranges where the FMA-NTT column
    /// beats the default-dispatch column end to end get written into
    /// `THRESHOLD_FMA_NTT_MUL_DEFAULT`.
    #[test]
    #[ignore]
    #[allow(clippy::let_underscore_must_use)]
    #[cfg(feature = "std")]
    fn crossover_fma_ntt() {
        use crate::Sign::Positive;
        use std::time::Instant;

        // Geometric sweep (~sqrt(2) steps) with the dispatch-critical sizes
        // (1024/2800/4000 words) included, plus dense samples inside the
        // utilization windows the dispatch enables (near-full transforms
        // around every power-of-two coefficient boundary).
        let balanced: &[usize] = &[
            512, 724, 1024, 1340, 1370, 1400, 1448, 1500, 1700, 1800, 1900, 2000, 2048, 2500, 2600,
            2660, 2700, 2740, 2780, 2800, 2810, 2896, 4000, 5310, 5450, 5590, 5657, 8000, 10700,
            11000, 11250, 11314, 16000, 22627, 32000,
        ];
        // Across the 2.5:1 band edge and the 3:1 chunking boundary.
        let near_ratio: &[(usize, usize)] = &[
            (700, 2099),
            (850, 2549),
            (1000, 2999),
            (1200, 3599),
            (1400, 4197),
            (1600, 4799),
            (1750, 5249),
            (1800, 5399),
            (2000, 5997),
            (2200, 6599),
            (2400, 7199),
            (2500, 7499),
        ];

        fn best_time_ms(mut f: impl FnMut()) -> f64 {
            f(); // warmup
            let mut best = f64::MAX;
            for _ in 0..5 {
                let start = Instant::now();
                f();
                let ms = start.elapsed().as_secs_f64() * 1000.0;
                if ms < best {
                    best = ms;
                }
            }
            best
        }

        // One scratch block covering every kernel measured at this shape
        // (allocation itself is not timed).
        fn combined_layout(la: usize, lb: usize) -> alloc::alloc::Layout {
            let smaller = la.min(lb);
            let candidates = [
                memory_requirement(la, lb, Op::Mul),
                Some(crate::mul::toom_4::memory_requirement_up_to(smaller)),
                Some(crate::mul::toom_3::memory_requirement_up_to(smaller)),
                Some(memory_requirement_envelope(la + lb)),
            ];
            candidates
                .into_iter()
                .flatten()
                .reduce(max_layout_of)
                .expect("non-empty")
        }

        fn max_layout_of(a: alloc::alloc::Layout, b: alloc::alloc::Layout) -> alloc::alloc::Layout {
            crate::memory::max_layout(a, b)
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

        println!("=== multiplication, balanced (n x n) ===");
        println!(
            "{:>7} {:>3} {:>7} {:>10} {:>10} {:>10}",
            "words", "b", "L", "toom4(ms)", "fma(ms)", "default(ms)"
        );
        println!("{}", "-".repeat(58));
        for &n in balanced {
            let a = words(n, 1);
            let b = words(n, 2);
            let layout = combined_layout(n, n);
            let plan = plan(n, n, Op::Mul).expect("feasible plan");

            let t_toom4 = best_time_ms(|| {
                let mut alloc = MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; 2 * n];
                let _ = crate::mul::toom_4::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
            });
            let t_fma = best_time_ms(|| {
                let mut alloc = MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; 2 * n];
                let _ = add_signed_product(&mut c, Positive, &a, &b, &plan, &mut mem);
            });
            let t_default = best_time_ms(|| {
                let mut alloc = MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; 2 * n];
                let _ = crate::mul::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
            });
            println!(
                "{:>7} {:>3} {:>7} {:>10.3} {:>10.3} {:>10.3}",
                n, plan.b, plan.len, t_toom4, t_fma, t_default
            );
        }

        println!();
        println!("=== multiplication, chunked (short x long, ratio >= 3:1) ===");
        println!(
            "{:>10} {:>3} {:>7} {:>10} {:>10} {:>10}",
            "words", "b", "L", "toom4(ms)", "fma_ch(ms)", "default(ms)"
        );
        println!("{}", "-".repeat(62));
        // Across the chunking boundary and the asym dispatch window; the
        // direct fma_ch column runs the chunked pipeline against the same
        // operands.
        for &ratio in &[3usize, 4, 6, 10, 20] {
            for &s in &[1000usize, 2000, 4000, 8000] {
                let l = ratio * s;
                let a = words(l, 5 + ratio as u64);
                let b = words(s, 6 + ratio as u64);
                let layout = {
                    let chunked = memory_requirement_chunked_envelope(s);
                    let t4 = crate::mul::toom_4::memory_requirement_up_to(s);
                    [chunked, t4]
                        .into_iter()
                        .reduce(memory::max_layout)
                        .expect("non-empty")
                };
                let plan = plan_chunked(l, s).expect("chunked plan feasible");

                let t_toom4 = best_time_ms(|| {
                    let mut alloc = MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    let mut c = vec![0 as Word; l + s];
                    let _ = crate::mul::toom_4::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
                });
                let t_fma = best_time_ms(|| {
                    let mut alloc = MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    let mut c = vec![0 as Word; l + s];
                    let _ = add_signed_product_chunked(&mut c, Positive, &a, &b, &plan, &mut mem);
                });
                let t_default = best_time_ms(|| {
                    let mut alloc = MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    let mut c = vec![0 as Word; l + s];
                    let _ = crate::mul::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
                });
                println!(
                    "{:>10} {:>3} {:>7} {:>10.3} {:>10.3} {:>10.3}",
                    format!("{s}x{l}"),
                    plan.b,
                    plan.len,
                    t_toom4,
                    t_fma,
                    t_default
                );
            }
        }

        println!();
        println!("=== multiplication, ratio 2.99:1 (short x long) ===");
        println!(
            "{:>12} {:>3} {:>7} {:>10} {:>10} {:>10}",
            "words", "b", "L", "toom4(ms)", "fma(ms)", "default(ms)"
        );
        println!("{}", "-".repeat(63));
        for &(s, l) in near_ratio {
            let a = words(l, 3);
            let b = words(s, 4);
            let layout = combined_layout(l, s);
            let plan = plan(l, s, Op::Mul).expect("feasible plan");

            let t_toom4 = best_time_ms(|| {
                let mut alloc = MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; l + s];
                let _ = crate::mul::toom_4::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
            });
            let t_fma = best_time_ms(|| {
                let mut alloc = MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; l + s];
                let _ = add_signed_product(&mut c, Positive, &a, &b, &plan, &mut mem);
            });
            let t_default = best_time_ms(|| {
                let mut alloc = MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; l + s];
                let _ = crate::mul::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
            });
            println!(
                "{:>12} {:>3} {:>7} {:>10.3} {:>10.3} {:>10.3}",
                format!("{s}x{l}"),
                plan.b,
                plan.len,
                t_toom4,
                t_fma,
                t_default
            );
        }
    }

    /// Calibration bench of the transform-tier cost model: forced
    /// two-prime vs forced three-prime at the shapes where the two windows
    /// co-admit (the model's flip candidates and its non-flip controls),
    /// interleaved rounds in one binary. The `3p/2p` column must agree with
    /// the sign of `pipeline_cost`'s decision: < 1 wherever the model
    /// routes three-prime, > 1 wherever it keeps two-prime.
    ///
    /// Run in release with native FMA enabled:
    /// `RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release --features fma-ntt --lib mul::fma_ntt::tests::crossover_fma_ntt_window -- --ignored --nocapture --exact`
    #[test]
    #[ignore]
    #[allow(clippy::let_underscore_must_use)]
    #[cfg(feature = "std")]
    fn crossover_fma_ntt_window() {
        use crate::memory::MemoryAllocation;
        use crate::Sign::Positive;
        use std::time::Instant;

        let mut state = 0xAB_CD_12_34u64;
        let mut words = |n: usize, salt: u64| -> Vec<Word> {
            (0..n)
                .map(|i| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(salt);
                    (state >> 11) ^ (i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                })
                .collect()
        };

        for &(na, nb) in &[
            (11_000usize, 11_000),
            (13_700, 13_700),
            (16_000, 16_000),
            (16_384, 16_384),
            (16_385, 16_385),
            (32_800, 32_800),
            (30_000, 30_000),
            (32_000, 32_000),
            (32_768, 32_768),
            (36_000, 36_000),
            (40_000, 40_000),
            (45_000, 45_000),
            (47_000, 47_000),
            (49_200, 49_200),
            (56_000, 56_000),
            (64_000, 64_000),
            (65_536, 65_536),
            (65_600, 65_600),
        ] {
            let (a, b) = (words(na, 11), words(nb, 17));
            let plan2 = plan(na, nb, Op::Mul).expect("2-prime plan");
            let plan3 = plan_three_prime(na, nb, Op::Mul).expect("3-prime plan");
            let plan4 = plan_four_prime(na, nb, Op::Mul).expect("4-prime plan");
            let layout = crate::memory::max_layout(
                crate::memory::max_layout(
                    memory_requirement_plan(&plan2, na + nb),
                    memory_requirement_plan(&plan3, na + nb),
                ),
                memory_requirement_plan(&plan4, na + nb),
            );
            let mut times = [f64::MAX; 3];
            for round in 0..6 {
                for (slot, p) in [&plan2, &plan3, &plan4].into_iter().enumerate() {
                    let mut alloc = MemoryAllocation::new(layout);
                    let mut memory = alloc.memory();
                    let mut c = vec![0 as Word; na + nb];
                    let t = Instant::now();
                    let _ = add_signed_product(&mut c, Positive, &a, &b, p, &mut memory);
                    if round >= 1 {
                        times[slot] = times[slot].min(t.elapsed().as_secs_f64() * 1e3);
                    }
                }
            }
            println!(
                "{}x{}: 2p L={} {:.3} ms | 3p L={} {:.3} ms ({:.3}x) | 4p L={} {:.3} ms ({:.3}x)",
                na,
                nb,
                plan2.len,
                times[0],
                plan3.len,
                times[1],
                times[1] / times[0],
                plan4.len,
                times[2],
                times[2] / times[0]
            );
        }
    }

    /// One timed pipeline of [`crossover_fma_ntt_8x192`].
    enum Probe {
        Balanced(Plan),
        Chunked(ChunkedPlan),
    }

    /// The eight-prime pipelines' measured crossover against the routed
    /// dispatch: same binary, interleaved rounds in rotating order,
    /// per-pipeline exact scratch budgets, and every timed run checked
    /// word-by-word against the first output. Reports the median and P90
    /// of the timed rounds (`ROUNDS`, default 15, after 3 warmups).
    ///
    /// `SHAPES` lists shapes in 64-bit words — `la` for two equal-length
    /// (but distinct) operands, `laxlb` for a long x short pair; `FRESH=1`
    /// moves the scratch allocation and the output zero-fill into the
    /// timed region (production semantics). The default columns are the
    /// routed plan and the eight-prime plan; unbalanced shapes add the
    /// forced three- and four-prime chunked candidates.
    ///
    /// `RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release --features fma-ntt --lib mul::fma_ntt::tests::crossover_fma_ntt_8x192 -- --ignored --nocapture --exact`
    #[test]
    #[ignore]
    #[allow(clippy::let_underscore_must_use)]
    #[cfg(feature = "std")]
    fn crossover_fma_ntt_8x192() {
        use crate::memory::MemoryAllocation;
        use crate::mul::transform::TransformPlan;
        use crate::Sign::Positive;
        use std::hint::black_box;
        use std::time::Instant;

        let shapes: Vec<String> = std::env::var("SHAPES")
            .unwrap_or_else(|_| {
                "12000,16000,18000,24000,36000,48000,72000,4000x1000,8000x2000,16000x4000,\
                 48000x12000,48000x8000"
                    .into()
            })
            .split(',')
            .map(String::from)
            .collect();
        let rounds: usize = std::env::var("ROUNDS")
            .ok()
            .and_then(|s| s.parse().ok())
            .unwrap_or(15);
        let fresh = std::env::var_os("FRESH").is_some();

        let mut state = 0xAB_CD_12_34u64;
        let mut words = |n: usize, salt: u64| -> Vec<Word> {
            (0..n)
                .map(|i| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(salt);
                    (state >> 11) ^ (i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                })
                .collect()
        };

        for shape in &shapes {
            let (la, lb) = match shape.split_once('x') {
                Some((x, y)) => (x.parse().unwrap(), y.parse().unwrap()),
                None => {
                    let n = shape.parse().unwrap();
                    (n, n)
                }
            };
            let (a, b) = (words(la, 23), words(lb, 29));
            // (label, plan, layout) in output order.
            let mut pipelines: Vec<(&str, Probe, alloc::alloc::Layout)> = Vec::new();
            let mut desc: Vec<String> = Vec::new();
            if la == lb {
                let routed =
                    match crate::mul::transform::candidate(la, lb, crate::mul::transform::Op::Mul)
                        .expect("routed plan")
                    {
                        TransformPlan::Fma(FmaPlan::Balanced(p)) => p,
                        other => panic!("routed to the wrong engine: {other:?}"),
                    };
                desc.push(format!("routed k={} L={}", routed.k, routed.len));
                pipelines.push((
                    "routed",
                    Probe::Balanced(routed),
                    memory_requirement_plan(&routed, la + lb),
                ));
                match plan_eight_prime(la, lb, Op::Mul) {
                    Some(p8) => {
                        desc.push(format!("8p L={}", p8.len));
                        pipelines.push((
                            "8p",
                            Probe::Balanced(p8),
                            memory_requirement_plan(&p8, la + lb),
                        ));
                    }
                    None => eprintln!("{shape}: no eight-prime plan"),
                }
            } else {
                let p2 = plan_chunked(la, lb).expect("2p chunked plan");
                desc.push(format!("routed2p W={} L={}", p2.chunk_words, p2.len));
                pipelines.push((
                    "routed2p",
                    Probe::Chunked(p2),
                    memory_requirement_chunked_plan(&p2, la, lb),
                ));
                if let Some(p8) = plan_chunked_8(la, lb) {
                    desc.push(format!("8p W={} L={}", p8.chunk_words, p8.len));
                    pipelines.push((
                        "8p",
                        Probe::Chunked(p8),
                        memory_requirement_chunked_plan(&p8, la, lb),
                    ));
                } else {
                    eprintln!("{shape}: no whole-divisor 8p plan");
                }
                if let Some(p3) = plan_chunked_3_probe(la, lb) {
                    desc.push(format!("3p64 W={} L={}", p3.chunk_words, p3.len));
                    pipelines.push((
                        "3p64",
                        Probe::Chunked(p3),
                        memory_requirement_chunked_plan(&p3, la, lb),
                    ));
                }
                if let Some(p4) = plan_chunked_4_probe(la, lb) {
                    desc.push(format!("4p92 W={} L={}", p4.chunk_words, p4.len));
                    pipelines.push((
                        "4p92",
                        Probe::Chunked(p4),
                        memory_requirement_chunked_plan(&p4, la, lb),
                    ));
                }
            }
            let count = pipelines.len();
            let layouts: Vec<_> = pipelines.iter().map(|p| p.2).collect();
            // Per-pipeline exact budgets: production allocates each call's
            // own requirement, and a shared max-layout arena would tax the
            // smaller pipelines' timed region with a bigger zero-fill.
            let mut allocs: Vec<MemoryAllocation> =
                layouts.iter().map(|&l| MemoryAllocation::new(l)).collect();
            let mut times: Vec<Vec<u64>> = vec![vec![]; count];
            let mut expected: Vec<Word> = Vec::new();
            let mut c = vec![0 as Word; la + lb];
            // The frequency governor ramps with utilization: warm every
            // pipeline for a fixed *time* before timing, so short shapes
            // do not run inside the ramp-up.
            let warm_until = Instant::now() + std::time::Duration::from_millis(700);
            let mut round = 0usize;
            let mut timed = 0usize;
            while timed < rounds {
                for v in 0..count {
                    let i = (round + v) % count;
                    let mut scratch;
                    let mut fresh_out;
                    let start = Instant::now();
                    let (mut memory, cout): (Memory, &mut [Word]) = if fresh {
                        scratch = MemoryAllocation::new(layouts[i]);
                        fresh_out = vec![0 as Word; la + lb];
                        (scratch.memory(), &mut fresh_out)
                    } else {
                        c.fill(0);
                        (allocs[i].memory(), &mut c)
                    };
                    let st = if fresh { start } else { Instant::now() };
                    let carry = match (&pipelines[i].1, pipelines[i].0) {
                        (Probe::Balanced(p), _) => {
                            add_signed_product(cout, Positive, &a, &b, p, &mut memory)
                        }
                        (Probe::Chunked(p), "routed2p") => {
                            add_signed_product_chunked(cout, Positive, &a, &b, p, &mut memory)
                        }
                        (Probe::Chunked(p), "8p") => {
                            add_signed_product_chunked_8(cout, Positive, &a, &b, p, &mut memory)
                        }
                        (Probe::Chunked(p), "3p64") => add_signed_product_chunked_3_probe(
                            cout,
                            Positive,
                            &a,
                            &b,
                            p,
                            &mut memory,
                        ),
                        (Probe::Chunked(p), _) => add_signed_product_chunked_4_probe(
                            cout,
                            Positive,
                            &a,
                            &b,
                            p,
                            &mut memory,
                        ),
                    };
                    let dt = st.elapsed().as_nanos() as u64;
                    assert_eq!(carry, 0);
                    black_box(&*cout);
                    if expected.is_empty() {
                        expected = cout.to_vec();
                    }
                    assert!(*cout == expected, "mismatch {} {shape}", pipelines[i].0);
                    if Instant::now() >= warm_until && round >= 3 {
                        times[i].push(dt);
                    }
                }
                round += 1;
                if Instant::now() >= warm_until && round >= 3 {
                    timed += 1;
                }
            }
            let medians: Vec<f64> = times
                .iter()
                .map(|t| {
                    let mut t = t.clone();
                    t.sort_unstable();
                    t[rounds / 2] as f64 / 1e6
                })
                .collect();
            let p90s: Vec<f64> = times
                .iter()
                .map(|t| {
                    let mut t = t.clone();
                    t.sort_unstable();
                    t[(rounds * 9 - 1) / 10] as f64 / 1e6
                })
                .collect();
            let cells: Vec<String> = pipelines
                .iter()
                .zip(&desc)
                .zip(&medians)
                .zip(&p90s)
                .map(|(((_, d), m), p90)| {
                    format!(
                        "{} {:.3} ms (p90 {:.3}){:.1}%",
                        d,
                        m,
                        p90,
                        100.0 * (m / medians[0] - 1.0)
                    )
                })
                .collect();
            println!("{shape} [{}]: {}", if fresh { "fresh" } else { "reuse" }, cells.join(" | "));
        }
    }

    /// Micro-benchmarks of the eight-prime kernels on L2-resident inputs
    /// (diagnostic): the direct CRT per coefficient and the lane pack per
    /// digit, medians of `ROUNDS` (default 15) timed calls after a 0.7 s
    /// warm-up. For `perf stat`: cycles and instructions per coefficient
    /// tell memory stalls from arithmetic.
    ///
    /// `RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release --features fma-ntt --lib mul::fma_ntt::tests::bench_eight_prime_kernels -- --ignored --nocapture --exact`
    #[test]
    #[ignore]
    #[cfg(feature = "std")]
    fn bench_eight_prime_kernels() {
        use std::hint::black_box;
        use std::time::{Duration, Instant};

        let rounds: usize = std::env::var("ROUNDS")
            .ok()
            .and_then(|s| s.parse().ok())
            .unwrap_or(15);
        let mut state = 0x1234_5678_9abc_def0u64;
        let median = |times: &mut [u64]| {
            times.sort_unstable();
            times[rounds / 2] as f64 / 1e6
        };

        // Direct CRT: `t` coefficients, eight residue rows; the product
        // region's length in words decides whether its stores stream
        // through L3 (`prod_words`).
        for &(t, prod_words) in &[
            (1024usize, 3 * 1024 + 3),
            (16384, 3 * 16384 + 3),
            (24000, 72_000),
            (24000, 3 * 24000 + 3),
            (8000, 48_000),
            (16000, 96_000),
        ] {
            let residues: Vec<u64> = (0..8 * t).map(|_| lcg(&mut state)).collect();
            let mut prod = vec![0 as Word; prod_words];
            let mut times = Vec::new();
            let warm_until = Instant::now() + Duration::from_millis(700);
            while times.len() < rounds {
                let start = Instant::now();
                crt_write_back_8(black_box(&residues), t, black_box(&mut prod));
                let dt = start.elapsed().as_nanos() as u64;
                if Instant::now() >= warm_until {
                    times.push(dt);
                }
            }
            let ms = median(&mut times);
            println!(
                "crt8 t={t} prod={prod_words}: {ms:.3} ms -> {:.2} ns per coefficient",
                ms * 1e6 / t as f64
            );
        }

        // Lane pack: whole 192-bit digits per operand, all eight primes.
        for &n in &[3072usize, 12288, 49152] {
            let src = random_words(n, &mut state);
            let mut out = vec![0f64; (n + 2) / 3 + 16];
            let mut times = Vec::new();
            let warm_until = Instant::now() + Duration::from_millis(700);
            while times.len() < rounds {
                let start = Instant::now();
                for field in FIELDS {
                    pack192(black_box(&mut out), black_box(&src), field);
                }
                let dt = start.elapsed().as_nanos() as u64;
                if Instant::now() >= warm_until {
                    times.push(dt);
                }
            }
            let ms = median(&mut times);
            let digits = 8 * ((n + 2) / 3);
            println!(
                "pack192 n={n}: {ms:.3} ms (8 primes) -> {:.3} ns per digit",
                ms * 1e6 / digits as f64
            );
        }
    }

    /// Micro-benchmark of the transform kernels on cache-resident lengths
    /// (diagnostic): a forward pair and an inverse per round, medians of
    /// `ROUNDS` (default 11) rounds after a 0.7 s warm-up, as nanoseconds
    /// per point per prime. A depth-proportional kernel grows with the
    /// length family's depth; a flat profile means the passes themselves
    /// get cheaper as the length grows. For `perf stat` / IBS runs.
    ///
    /// `RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release --features fma-ntt --lib mul::fma_ntt::tests::bench_transform_kernels -- --ignored --nocapture --exact`
    #[test]
    #[ignore]
    #[cfg(feature = "std")]
    fn bench_transform_kernels() {
        use std::hint::black_box;
        use std::time::{Duration, Instant};

        let lens: Vec<usize> = std::env::var("SHAPES")
            .unwrap_or_else(|_| "1024,2048,3072,4096,8192,12288,16384,24576".into())
            .split(',')
            .map(|s| s.parse().unwrap())
            .collect();
        let rounds: usize = std::env::var("ROUNDS")
            .ok()
            .and_then(|s| s.parse().ok())
            .unwrap_or(11);
        let mut state = 0xfeed_face_1234_5678u64;
        let field = Field::P0;
        let (omega, omega_inv) = (OMEGA0 as f64, OMEGA_INV0 as f64);
        for &len in &lens {
            let p = field.modulus_u64();
            let mut a: Vec<f64> = (0..len).map(|_| (lcg(&mut state) % p) as f64).collect();
            let mut b: Vec<f64> = (0..len).map(|_| (lcg(&mut state) % p) as f64).collect();
            let mut w = vec![0f64; transform::table_scratch_len(len)];
            let mut pair = Vec::new();
            let mut inv = Vec::new();
            let warm_until = Instant::now() + Duration::from_millis(700);
            while pair.len() < rounds {
                let start = Instant::now();
                transform::forward_pair(
                    black_box(&mut a),
                    black_box(&mut b),
                    len,
                    field,
                    omega,
                    black_box(&mut w),
                );
                let dt = start.elapsed().as_nanos() as u64;
                let start2 = Instant::now();
                transform::inverse(black_box(&mut a), len, field, omega_inv, black_box(&mut w));
                let dt2 = start2.elapsed().as_nanos() as u64;
                if Instant::now() >= warm_until {
                    pair.push(dt);
                    inv.push(dt2);
                }
            }
            let med = |v: &mut Vec<u64>| {
                v.sort_unstable();
                v[rounds / 2] as f64 / 1e6
            };
            let (mp, mi) = (med(&mut pair), med(&mut inv));
            println!(
                "L={len} ({:.1} KiB/operand): forward pair {:.3} ms, inverse {:.3} ms -> {:.2} / {:.2} ns per point per prime",
                len * 8 / 1024,
                mp,
                mi,
                mp * 1e6 / (2 * len) as f64,
                mi * 1e6 / len as f64
            );
        }
    }

    /// End-to-end effect of routing a shape to the eight-prime pipelines
    /// against today's dispatch (diagnostic): the timed regions are the
    /// production calls themselves — `crate::mul::multiply` under its own
    /// exact budget against the forced eight-prime plan under its exact
    /// budget, allocation and zero-fill included — interleaved in rotating
    /// order, median of `ROUNDS` (default 15) after a 0.7 s warm-up, and
    /// every output checked against the dispatcher's. `SHAPES` as in
    /// [`crossover_fma_ntt_8x192`].
    ///
    /// `RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release --features fma-ntt --lib mul::fma_ntt::tests::crossover_fma_ntt_8x192_dispatch -- --ignored --nocapture --exact`
    #[test]
    #[ignore]
    #[allow(clippy::let_underscore_must_use)]
    #[cfg(feature = "std")]
    fn crossover_fma_ntt_8x192_dispatch() {
        use crate::memory::MemoryAllocation;
        use crate::Sign::Positive;
        use std::hint::black_box;
        use std::time::{Duration, Instant};

        let shapes: Vec<String> = std::env::var("SHAPES")
            .unwrap_or_else(|_| "2000,3000,4000,5000,6000,7000,8000,9000,10000,11000".into())
            .split(',')
            .map(String::from)
            .collect();
        let rounds: usize = std::env::var("ROUNDS")
            .ok()
            .and_then(|s| s.parse().ok())
            .unwrap_or(15);
        let mut state = 0xAB_CD_12_34u64;
        let mut words = |n: usize, salt: u64| -> Vec<Word> {
            (0..n)
                .map(|i| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(salt);
                    (state >> 11) ^ (i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                })
                .collect()
        };
        for shape in &shapes {
            let (la, lb) = match shape.split_once('x') {
                Some((x, y)) => (x.parse().unwrap(), y.parse().unwrap()),
                None => {
                    let n = shape.parse().unwrap();
                    (n, n)
                }
            };
            let (a, b) = (words(la, 23), words(lb, 29));
            let routed = crate::mul::transform::candidate(la, lb, crate::mul::transform::Op::Mul);
            let routed_desc = match &routed {
                None => "ladder".to_string(),
                Some(crate::mul::transform::TransformPlan::Fma(p)) => match p {
                    FmaPlan::Balanced(p) => format!("fma k={} b={} L={}", p.k, p.b, p.len),
                    FmaPlan::Chunked(p) => {
                        format!("fma chunked b={} W={} L={}", p.b, p.chunk_words, p.len)
                    }
                },
                Some(_) => "ss".to_string(),
            };
            // The forced pipelines under their exact budgets: the two-prime
            // planner's (chunked where the shape is) and the eight-prime's.
            let chunked = crate::mul::transform::is_chunked(la, lb);
            let (hi, lo) = if la >= lb { (la, lb) } else { (lb, la) };
            let two = if chunked {
                plan_chunked(hi, lo)
                    .map(|p| (Probe::Chunked(p), memory_requirement_chunked_plan(&p, hi, lo)))
            } else {
                plan(hi, lo, Op::Mul)
                    .map(|p| (Probe::Balanced(p), memory_requirement_plan(&p, la + lb)))
            };
            let eight = if chunked {
                plan_chunked_8(hi, lo)
                    .map(|p| (Probe::Chunked(p), memory_requirement_chunked_plan(&p, hi, lo)))
            } else {
                plan_eight_prime(hi, lo, Op::Mul)
                    .map(|p| (Probe::Balanced(p), memory_requirement_plan(&p, la + lb)))
            };
            if eight.is_none() {
                println!("{shape}: no eight-prime plan");
                continue;
            }
            let describe = |probe: &Probe| match probe {
                Probe::Balanced(p) => format!("k={} b={} L={}", p.k, p.b, p.len),
                Probe::Chunked(p) => format!("b={} W={} L={}", p.b, p.chunk_words, p.len),
            };
            let mut probes: Vec<(&str, (Probe, Layout))> = vec![("8p", eight.unwrap())];
            if let Some(two) = two {
                probes.insert(0, ("2p", two));
            }
            let dispatch_layout = crate::mul::memory_requirement_exact(la + lb, lb.min(la));
            let variants = 1 + probes.len();
            let mut times: Vec<Vec<u64>> = vec![vec![]; variants];
            let mut expected: Vec<Word> = Vec::new();
            let mut round = 0usize;
            let warm_until = Instant::now() + Duration::from_millis(700);
            while times[0].len() < rounds {
                for v in 0..variants {
                    let i = (round + v) % variants;
                    let mut c = vec![0 as Word; la + lb];
                    let start = Instant::now();
                    if i == 0 {
                        let mut alloc = MemoryAllocation::new(dispatch_layout);
                        crate::mul::multiply(&mut c, &a, &b, &mut alloc.memory());
                    } else {
                        let (_, (probe, layout)) = &probes[i - 1];
                        let mut alloc = MemoryAllocation::new(*layout);
                        let memory = &mut alloc.memory();
                        let _ = match probe {
                            Probe::Balanced(p) => {
                                add_signed_product(&mut c, Positive, &a, &b, p, memory)
                            }
                            Probe::Chunked(p) if p.b == 192 => {
                                add_signed_product_chunked_8(&mut c, Positive, &a, &b, p, memory)
                            }
                            Probe::Chunked(p) => {
                                add_signed_product_chunked(&mut c, Positive, &a, &b, p, memory)
                            }
                        };
                    }
                    let dt = start.elapsed().as_nanos() as u64;
                    black_box(&c);
                    if expected.is_empty() {
                        expected = c.clone();
                    }
                    let name = if i == 0 { "dispatch" } else { probes[i - 1].0 };
                    assert!(c == expected, "mismatch {name} {shape}");
                    if Instant::now() >= warm_until {
                        times[i].push(dt);
                    }
                }
                round += 1;
            }
            let med = |t: &mut Vec<u64>| {
                t.sort_unstable();
                t[rounds / 2] as f64 / 1e6
            };
            let td = med(&mut times[0]);
            let mut line = format!("{shape}: dispatch [{routed_desc}] {td:.3} ms");
            for (i, (name, (probe, _))) in probes.iter().enumerate() {
                let t = med(&mut times[i + 1]);
                line.push_str(&format!(
                    " | {name} [{}] {t:.3} ms ({:.1}%)",
                    describe(probe),
                    100.0 * (t / td - 1.0)
                ));
            }
            println!("{line}");
        }
    }

    /// Stage costs of the balanced pipelines (diagnostic): per prime, the
    /// packing of both operands; the forward pair, pointwise product and
    /// inverse (tables included); the residue export; then the
    /// reconstruction over all primes. Medians of `ROUNDS` (default 11)
    /// runs after 3 warmups, excluding the allocation and the final
    /// accumulate; the product is checked against its first value. Not a
    /// routing input — the whole-kernel probe above is.
    ///
    /// `RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release --features fma-ntt --lib mul::fma_ntt::tests::crossover_fma_ntt_8x192_stages -- --ignored --nocapture --exact`
    #[test]
    #[ignore]
    #[cfg(feature = "std")]
    fn crossover_fma_ntt_8x192_stages() {
        use crate::mul::transform::TransformPlan;
        use std::hint::black_box;
        use std::time::Instant;

        let sides: Vec<usize> = std::env::var("SHAPES")
            .unwrap_or_else(|_| "12000,18000,24000,36000,48000,72000".into())
            .split(',')
            .map(|s| s.parse().unwrap())
            .collect();
        let rounds: usize = std::env::var("ROUNDS")
            .ok()
            .and_then(|s| s.parse().ok())
            .unwrap_or(11);
        let mut state = 0x5EED_8080_8080_8080u64;
        let mut words = |n: usize| -> Vec<Word> {
            (0..n)
                .map(|_| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(11);
                    state
                })
                .collect()
        };
        for &n in &sides {
            let (a, b) = (words(n), words(n));
            let routed =
                match crate::mul::transform::candidate(n, n, crate::mul::transform::Op::Mul)
                    .unwrap()
                {
                    TransformPlan::Fma(FmaPlan::Balanced(p)) => p,
                    _ => panic!("routed to the wrong engine"),
                };
            let p8 = plan_eight_prime(n, n, Op::Mul).unwrap();
            for (name, plan) in [("default", routed), ("8p", p8)] {
                let (k, t, l) = (plan.k, plan.t, plan.len);
                let mut x = vec![0.; l];
                let mut y = vec![0.; l];
                let mut w = vec![0.; transform::table_scratch_len(l)];
                let mut res = vec![0u64; k * t];
                let mut prod = vec![0 as Word; 2 * n];
                let mut data: [Vec<u64>; 4] = Default::default();
                let mut expected: Vec<Word> = Vec::new();
                let warm_until = Instant::now() + std::time::Duration::from_millis(700);
                let mut rep = 0usize;
                let mut timed = 0usize;
                while timed < rounds {
                    prod.fill(0);
                    let mut ts = [0u64; 4];
                    for pi in 0..k {
                        let f = FIELDS[pi];
                        let st = Instant::now();
                        pack_operand(&mut x, &a, plan.b, l, f);
                        pack_operand(&mut y, &b, plan.b, l, f);
                        ts[0] += st.elapsed().as_nanos() as u64;
                        let st = Instant::now();
                        transform::forward_pair(&mut x, &mut y, l, f, OMEGAS[pi] as f64, &mut w);
                        transform::pointwise_mul(&mut x, &y, l, f);
                        transform::inverse(&mut x, l, f, OMEGA_INVS[pi] as f64, &mut w);
                        ts[1] += st.elapsed().as_nanos() as u64;
                        let st = Instant::now();
                        let out = &mut res[pi * t..(pi + 1) * t];
                        if k == 8 {
                            export_crt_residues(&x[..t], out, f, CRT_CI[pi]);
                        } else {
                            for (slot, &v) in out.iter_mut().zip(&x[..t]) {
                                *slot = f.to_u64(v);
                            }
                        }
                        ts[2] += st.elapsed().as_nanos() as u64;
                    }
                    let st = Instant::now();
                    garner_write_back(&res, t, k, plan.b, &mut prod);
                    ts[3] += st.elapsed().as_nanos() as u64;
                    black_box(&prod);
                    if expected.is_empty() {
                        expected = prod.clone();
                    }
                    assert!(prod == expected);
                    if Instant::now() >= warm_until && rep >= 3 {
                        for i in 0..4 {
                            data[i].push(ts[i]);
                        }
                        timed += 1;
                    }
                    rep += 1;
                }
                let medians: Vec<f64> = data
                    .iter()
                    .map(|v| {
                        let mut v = v.clone();
                        v.sort_unstable();
                        v[rounds / 2] as f64 / 1e6
                    })
                    .collect();
                let total: f64 = medians.iter().sum();
                println!(
                    "stages {n} {name} k={k} L={l} [pack, conv, export, crt] = {:.3?} ms (sum {total:.3})",
                    medians
                );
            }
        }
    }

    /// The four-prime 92-bit chunked candidate (probe-only): whole-
    /// divisor chunks, scoring 4*(1+2F)*transform_mulmods, capacity
    /// 65166 digits.
    fn plan_chunked_4_probe(la: usize, lb: usize) -> Option<ChunkedPlan> {
        if la == 0 || lb == 0 || la < 3 * lb {
            return None;
        }
        let (la64, lb64) = (la as u64, lb as u64);
        let n = (lb64 * 64 + 91) / 92;
        if n > four_prime_digit_bound(92) {
            return None;
        }
        let m_base = (2 * lb64 * 64 + 91) / 92;
        let t_base = m_base.checked_add(n)?.checked_sub(1)?;
        if t_base > MAX_LEN_POINTS {
            return None;
        }
        let len_max = plan_len(t_base)? as u64;
        let mut best: Option<(u64, ChunkedPlan)> = None;
        let mut consider = |len: u64, chunk: u64| -> Option<()> {
            if chunk < lb64 || chunk > la64 || la64 % chunk != 0 {
                return None;
            }
            let m = (chunk * 64 + 91) / 92;
            let t = m.checked_add(n)?.checked_sub(1)?;
            if t > len {
                return None;
            }
            let fulls = la64 / chunk;
            let score = 4u64
                .saturating_mul(1u64.saturating_add(2u64.saturating_mul(fulls)))
                .saturating_mul(transform_mulmods(len as usize));
            let plan = ChunkedPlan {
                b: 92,
                m: m as usize,
                n: n as usize,
                t: t as usize,
                len: len as usize,
                chunk_words: chunk as usize,
            };
            let better = match &best {
                None => true,
                Some((bs, bp)) => {
                    score < *bs || (score == *bs && plan.chunk_words > bp.chunk_words)
                }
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
                // Maximum words one chunk may hold at this length:
                // `ceil(64 * W / 92) <= len + 1 - n` iff
                // `W <= floor((len + 1 - n) * 92 / 64)`.
                let cap = (len + 1 - n) * 92 / 64;
                let _ = consider(len, 2 * lb64);
                let _ = consider(len, cap);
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

    /// The four-prime chunked executor (probe-only): 92-bit packing, the
    /// four-prime lane Garner.
    fn add_signed_product_chunked_4_probe(
        c: &mut [Word],
        sign: Sign,
        a: &[Word],
        b: &[Word],
        plan: &ChunkedPlan,
        memory: &mut Memory<'_>,
    ) -> SignedWord {
        debug_assert_eq!(plan.b, 92);
        if crate::mul::helpers::is_zero(a) || crate::mul::helpers::is_zero(b) {
            return 0;
        }
        let k = 4usize;
        let prod_words = plan.chunk_words + b.len();
        let (b_hat, mut mem) = memory.allocate_slice_fill::<f64>(k * plan.len, 0.0);
        let (tables, mut mem) = mem.allocate_slice_fill::<f64>(k * 2 * (plan.len - 1), 0.0);
        let (residues, mut mem) = mem.allocate_slice_fill::<u64>(k * plan.t, 0);
        let (prod, mut mem) = mem.allocate_slice_fill::<Word>(prod_words, 0);
        let (work_a, mut mem) = mem.allocate_slice_fill::<f64>(plan.len, 0.0);
        let mut rest = &mut tables[..];
        for (pi, field) in FIELDS.iter().enumerate().take(k) {
            let (fwd, r) = rest.split_at_mut(plan.len - 1);
            let (inv, r2) = r.split_at_mut(plan.len - 1);
            rest = r2;
            transform::build_stage_table(fwd, plan.len, *field, OMEGAS[pi] as f64, false);
            transform::build_stage_table(inv, plan.len, *field, OMEGA_INVS[pi] as f64, true);
            let b_hat_pi = &mut b_hat[pi * plan.len..(pi + 1) * plan.len];
            pack_operand(b_hat_pi, b, plan.b, plan.len, *field);
            transform::forward_with_table(b_hat_pi, plan.len, *field, fwd);
        }
        let mut chunk_loop = |c_slice: &mut [Word],
                              sign: Sign,
                              a_chunk: &[Word],
                              _b: &[Word],
                              _mem: &mut Memory|
         -> SignedWord {
            if crate::mul::helpers::is_zero(a_chunk) {
                return 0;
            }
            for (pi, field) in FIELDS.iter().enumerate().take(k) {
                pack_operand(work_a, a_chunk, plan.b, plan.len, *field);
                let fwd = &tables[(2 * pi) * (plan.len - 1)..(2 * pi + 1) * (plan.len - 1)];
                transform::forward_with_table(work_a, plan.len, *field, fwd);
                let b_hat_pi = &b_hat[pi * plan.len..(pi + 1) * plan.len];
                transform::pointwise_mul(work_a, b_hat_pi, plan.len, *field);
                let inv = &tables[(2 * pi + 1) * (plan.len - 1)..(2 * pi + 2) * (plan.len - 1)];
                transform::inverse_with_table(work_a, plan.len, *field, inv);
                debug_assert!(work_a[plan.t..plan.len].iter().all(|&x| x == 0.0));
                for (kk, slot) in residues[pi * plan.t..(pi + 1) * plan.t]
                    .iter_mut()
                    .enumerate()
                {
                    *slot = field.to_u64(work_a[kk]);
                }
            }
            prod.fill(0);
            garner_write_back(residues, plan.t, k, plan.b, prod);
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

    /// Correctness gate for the probe executor: forced three-prime
    /// chunked multiplies against schoolbook.
    #[test]
    fn test_chunked_3_probe_matches_schoolbook() {
        let mut state = 0x3c_04_9e_5f_u64.wrapping_mul(3);
        let mut words = |n: usize| -> Vec<Word> {
            (0..n)
                .map(|_| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(7);
                    state >> 16
                })
                .collect()
        };
        for &(la, lb) in &[
            (12usize, 3usize),
            (24, 6),
            (600, 100),
            (1200, 300),
            (4000, 1000),
            (12000, 3000),
            (12000, 4000),
        ] {
            let (a, b) = (words(la), words(lb));
            let plan = plan_chunked_3_probe(la, lb).expect("3p chunked plan");
            let layout = memory_requirement_chunked_plan(&plan, la, lb);
            let mut alloc = MemoryAllocation::new(layout);
            let mut mem = alloc.memory();
            let mut c = vec![0 as Word; la + lb];
            let carry =
                add_signed_product_chunked_3_probe(&mut c, Sign::Positive, &a, &b, &plan, &mut mem);
            assert_eq!(carry, 0, "3p chunked {la}x{lb}");
            let expected = schoolbook_mul(&a, &b);
            assert_eq!(c, words_from_digits(&expected), "3p chunked {la}x{lb}");
        }
        // four-prime chunked (92-bit) correctness
        for &(la, lb) in &[(12usize, 3usize), (600, 100), (4000, 1000), (12000, 4000)] {
            let (a, b) = (words(la), words(lb));
            let plan = plan_chunked_4_probe(la, lb).expect("4p chunked plan");
            let layout = memory_requirement_chunked_plan(&plan, la, lb);
            let mut alloc = MemoryAllocation::new(layout);
            let mut mem = alloc.memory();
            let mut c = vec![0 as Word; la + lb];
            let carry =
                add_signed_product_chunked_4_probe(&mut c, Sign::Positive, &a, &b, &plan, &mut mem);
            assert_eq!(carry, 0, "4p chunked {la}x{lb}");
            assert_eq!(c, words_from_digits(&schoolbook_mul(&a, &b)), "4p chunked {la}x{lb}");
        }
        // all-ones operands (coefficient carry chains)
        let ones = vec![Word::MAX; 1200];
        let small_ones = vec![Word::MAX; 300];
        let plan = plan_chunked_3_probe(1200, 300).expect("plan");
        let layout = memory_requirement_chunked_plan(&plan, 1200, 300);
        let mut alloc = MemoryAllocation::new(layout);
        let mut mem = alloc.memory();
        let mut c = vec![0 as Word; 1500];
        let _ = add_signed_product_chunked_3_probe(
            &mut c,
            Sign::Positive,
            &ones,
            &small_ones,
            &plan,
            &mut mem,
        );
        assert_eq!(c, words_from_digits(&schoolbook_mul(&ones, &small_ones)));
    }

    /// The three-prime whole-word chunked candidate (probe-only): the
    /// 8x192 chunked planner's twin at b = 64 — whole-divisor chunks,
    /// scoring 3*(1+2F)*transform_mulmods, capacity ~2^150.
    fn plan_chunked_3_probe(la: usize, lb: usize) -> Option<ChunkedPlan> {
        if la == 0 || lb == 0 || la < 3 * lb {
            return None;
        }
        let (la64, lb64) = (la as u64, lb as u64);
        let n = lb64;
        if n > three_prime_coeff_bound() {
            return None;
        }
        let m_base = 2 * lb64;
        let t_base = m_base.checked_add(n)?.checked_sub(1)?;
        if t_base > MAX_LEN_POINTS {
            return None;
        }
        let len_max = plan_len(t_base)? as u64;
        let mut best: Option<(u64, ChunkedPlan)> = None;
        let mut consider = |len: u64, chunk: u64| -> Option<()> {
            if chunk < lb64 || chunk > la64 || la64 % chunk != 0 {
                return None;
            }
            let m = chunk;
            let t = m.checked_add(n)?.checked_sub(1)?;
            if t > len {
                return None;
            }
            let fulls = la64 / chunk;
            let score = 3u64
                .saturating_mul(1u64.saturating_add(2u64.saturating_mul(fulls)))
                .saturating_mul(transform_mulmods(len as usize));
            let plan = ChunkedPlan {
                b: 64,
                m: m as usize,
                n: n as usize,
                t: t as usize,
                len: len as usize,
                chunk_words: chunk as usize,
            };
            let better = match &best {
                None => true,
                Some((bs, bp)) => {
                    score < *bs || (score == *bs && plan.chunk_words > bp.chunk_words)
                }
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
                let cap = len + 1 - n;
                let _ = consider(len, 2 * lb64);
                let _ = consider(len, cap);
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

    /// The three-prime chunked executor (probe-only): the eight-prime
    /// one's twin at k = 3 with whole-word packing and the lane Garner.
    fn add_signed_product_chunked_3_probe(
        c: &mut [Word],
        sign: Sign,
        a: &[Word],
        b: &[Word],
        plan: &ChunkedPlan,
        memory: &mut Memory<'_>,
    ) -> SignedWord {
        debug_assert_eq!(plan.b, 64);
        if crate::mul::helpers::is_zero(a) || crate::mul::helpers::is_zero(b) {
            return 0;
        }
        let k = 3usize;
        let prod_words = plan.chunk_words + b.len();
        let (b_hat, mut mem) = memory.allocate_slice_fill::<f64>(k * plan.len, 0.0);
        let (tables, mut mem) = mem.allocate_slice_fill::<f64>(k * 2 * (plan.len - 1), 0.0);
        let (residues, mut mem) = mem.allocate_slice_fill::<u64>(k * plan.t, 0);
        let (prod, mut mem) = mem.allocate_slice_fill::<Word>(prod_words, 0);
        let (work_a, mut mem) = mem.allocate_slice_fill::<f64>(plan.len, 0.0);
        let mut rest = &mut tables[..];
        for (pi, field) in FIELDS.iter().enumerate().take(k) {
            let (fwd, r) = rest.split_at_mut(plan.len - 1);
            let (inv, r2) = r.split_at_mut(plan.len - 1);
            rest = r2;
            transform::build_stage_table(fwd, plan.len, *field, OMEGAS[pi] as f64, false);
            transform::build_stage_table(inv, plan.len, *field, OMEGA_INVS[pi] as f64, true);
            let b_hat_pi = &mut b_hat[pi * plan.len..(pi + 1) * plan.len];
            pack_operand(b_hat_pi, b, plan.b, plan.len, *field);
            transform::forward_with_table(b_hat_pi, plan.len, *field, fwd);
        }
        let mut chunk_loop = |c_slice: &mut [Word],
                              sign: Sign,
                              a_chunk: &[Word],
                              _b: &[Word],
                              _mem: &mut Memory|
         -> SignedWord {
            if crate::mul::helpers::is_zero(a_chunk) {
                return 0;
            }
            for (pi, field) in FIELDS.iter().enumerate().take(k) {
                pack_operand(work_a, a_chunk, plan.b, plan.len, *field);
                let fwd = &tables[(2 * pi) * (plan.len - 1)..(2 * pi + 1) * (plan.len - 1)];
                transform::forward_with_table(work_a, plan.len, *field, fwd);
                let b_hat_pi = &b_hat[pi * plan.len..(pi + 1) * plan.len];
                transform::pointwise_mul(work_a, b_hat_pi, plan.len, *field);
                let inv = &tables[(2 * pi + 1) * (plan.len - 1)..(2 * pi + 2) * (plan.len - 1)];
                transform::inverse_with_table(work_a, plan.len, *field, inv);
                debug_assert!(work_a[plan.t..plan.len].iter().all(|&x| x == 0.0));
                for (kk, slot) in residues[pi * plan.t..(pi + 1) * plan.t]
                    .iter_mut()
                    .enumerate()
                {
                    *slot = field.to_u64(work_a[kk]);
                }
            }
            prod.fill(0);
            garner_write_back(residues, plan.t, k, plan.b, prod);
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

    fn run_mul_3p(a: &[Word], b: &[Word]) -> Vec<Word> {
        let plan = plan_three_prime(a.len(), b.len(), Op::Mul).expect("3-prime plan feasible");
        let layout = memory_requirement_plan(&plan, a.len() + b.len());
        let mut alloc = MemoryAllocation::new(layout);
        let mut memory = alloc.memory();
        let mut c = vec![0 as Word; a.len() + b.len()];
        let carry = add_signed_product(&mut c, Sign::Positive, a, b, &plan, &mut memory);
        assert_eq!(carry, 0);
        c
    }

    fn run_sqr_3p(a: &[Word]) -> Vec<Word> {
        let plan = plan_three_prime(a.len(), a.len(), Op::Sqr).expect("3-prime plan feasible");
        let layout = memory_requirement_plan(&plan, 2 * a.len());
        let mut alloc = MemoryAllocation::new(layout);
        let mut memory = alloc.memory();
        let mut out = vec![0 as Word; 2 * a.len()];
        let carry = square_into_zeroed(&mut out, a, &plan, &mut memory);
        assert_eq!(carry, 0);
        out
    }

    #[test]
    fn test_plan_three_prime_shapes() {
        // Whole-word digits: digit counts equal word counts, len is the pure
        // power of two covering t = m + n - 1.
        let p = plan_three_prime(2, 2, Op::Mul).unwrap();
        assert_eq!((p.b, p.m, p.n, p.t, p.len, p.k), (64, 2, 2, 3, 4, 3));

        // Just below / above the len-32768 boundary (t = 2n - 1): past
        // it the mixed length 3 * 2^14 = 49152 covers t with a far
        // better fill than the doubled power of two.
        let p = plan_three_prime(16_384, 16_384, Op::Mul).unwrap();
        assert_eq!((p.t, p.len), (32_767, 32_768));
        let p = plan_three_prime(16_385, 16_385, Op::Mul).unwrap();
        assert_eq!((p.t, p.len), (32_769, 49_152));

        // Zero operands plan to nothing.
        assert!(plan_three_prime(0, 5, Op::Mul).is_none());
        assert!(plan_three_prime(5, 0, Op::Mul).is_none());

        // Capacity: the smaller side may not exceed
        // (P0*P1*P2 - 1) / (2^64 - 1)^2 words, and the bound must be sane:
        // the coefficient products of a `bound x bound`-shaped multiply
        // stay below the 150-bit capacity, one more word breaks it.
        let bound = three_prime_coeff_bound();
        assert!(bound > 1 << 21, "unexpectedly small 3-prime bound: {bound}");
        assert!(bound < 1 << 23);
        assert!(plan_three_prime(10, bound as usize, Op::Mul).is_some());
        assert!(plan_three_prime(bound as usize, bound as usize, Op::Mul).is_some());
        assert!(plan_three_prime(bound as usize + 1, bound as usize + 1, Op::Mul).is_none());
    }

    fn run_mul_4p(a: &[Word], b: &[Word]) -> Vec<Word> {
        let plan = plan_four_prime(a.len(), b.len(), Op::Mul).expect("4-prime plan feasible");
        let layout = memory_requirement_plan(&plan, a.len() + b.len());
        let mut alloc = MemoryAllocation::new(layout);
        let mut memory = alloc.memory();
        let mut c = vec![0 as Word; a.len() + b.len()];
        let carry = add_signed_product(&mut c, Sign::Positive, a, b, &plan, &mut memory);
        assert_eq!(carry, 0);
        c
    }

    #[test]
    fn test_plan_four_prime_shapes() {
        // 92-bit digits: digit counts at ceil(words * 64 / 92), lengths
        // from the mixed lattice {2^j} ∪ {3·2^j} (every prime carries an
        // order-3 root), k = 4.
        let p = plan_four_prime(2, 2, Op::Mul).unwrap();
        assert_eq!((p.b, p.k, p.len), (92, 4, 4));
        let p = plan_four_prime(1000, 1000, Op::Mul).unwrap();
        assert_eq!((p.b, p.k, p.m, p.n), (92, 4, 696, 696));
        assert_eq!(p.t, 1391);
        assert_eq!(p.len, 1536); // 3 * 512: mixed length under 2048
                                 // The 92-bit width caps the smaller operand at 65454 digits
                                 // (94090 words); one word more narrows the packing to whole
                                 // 64-bit words, whose capacity (t < 2^72) covers every
                                 // allocatable shape — the ceiling is `MAX_LEN_POINTS` instead.
        let words_max = (u128::from(four_prime_digit_bound(92)) * 92 / 64) as usize;
        let p = plan_four_prime(words_max, words_max, Op::Mul).unwrap();
        assert_eq!(p.b, 92, "the bound's word count keeps the 92-bit width");
        let p = plan_four_prime(words_max + 1, words_max + 1, Op::Mul).unwrap();
        assert_eq!(p.b, 64, "one word more narrows to whole-word digits");
        // Past `MAX_LEN_POINTS` (t = m + n - 1 over ~2^31-word operands)
        // no plan exists; the alternative there is the Toom-4 ladder.
        assert!(plan_four_prime(1 << 33, 1 << 33, Op::Mul).is_none());
        // Zero operands plan to nothing.
        assert!(plan_four_prime(0, 5, Op::Mul).is_none());
        assert!(plan_four_prime(5, 0, Op::Mul).is_none());
    }

    #[test]
    fn test_four_prime_coeff_bound() {
        // The per-width bound must equal the safe floor(C / 2^(2b)), a
        // shade under the exact floor((C - 1) / (2^92 - 1)^2); verified in
        // u128 limb arithmetic: B * d <= C - 1 < (B + 1) * d with
        // d = (2^92 - 1)^2 = 2^184 - 2^93 + 1, four limbs.
        let b92 = four_prime_digit_bound(92);
        let d = mul_limbs(&[u64::MAX, (1u64 << 28) - 1], &[u64::MAX, (1u64 << 28) - 1]);
        // C = P0 * P1 * P2 * P3, built by repeated limbs-times-prime (the
        // same region pattern as `reconstruct4`).
        let p01 = u128::from(P0) * u128::from(P1);
        let m0 = u128::from(p01 as u64) * u128::from(P2);
        let m1w = (m0 >> 64) + u128::from((p01 >> 64) as u64) * u128::from(P2);
        let l = [m0 as u64, m1w as u64, (m1w >> 64) as u64];
        let r0v = u128::from(l[0]) * u128::from(P3);
        let r1v = u128::from(l[1]) * u128::from(P3) + (r0v >> 64);
        let r2v = u128::from(l[2]) * u128::from(P3) + (r1v >> 64);
        let c_limbs = [r0v as u64, r1v as u64, r2v as u64, (r2v >> 64) as u64];
        let c_minus_1 = sub_one(c_limbs);
        // B * d, four limbs (B < 2^16, d spans three limbs, d[3] = 0).
        let p0 = u128::from(b92) * u128::from(d[0]);
        let p1 = u128::from(b92) * u128::from(d[1]);
        let p2 = u128::from(b92) * u128::from(d[2]);
        let r1 = (p0 >> 64) + p1;
        let r2 = (r1 >> 64) + p2;
        let bd = [p0 as u64, r1 as u64, r2 as u64, (r2 >> 64) as u64];
        // compare limb-wise
        let ge = |a: &[u64], b: &[u64]| -> bool {
            for i in (0..a.len().max(b.len())).rev() {
                let av = a.get(i).copied().unwrap_or(0);
                let bv = b.get(i).copied().unwrap_or(0);
                if av != bv {
                    return av > bv;
                }
                if av > 0 || bv > 0 {
                    // keep scanning
                }
            }
            true // equal
        };
        println!("d   = {:?}", d);
        println!("cm1 = {:?}", c_minus_1);
        println!("bd  = {:?}", bd);
        println!("bd1 = {:?}", bd);
        assert!(ge(&c_minus_1, &bd), "B * d <= C - 1 must hold");
        // (B + 1) * d = bd + d, four-limb addition.
        let mut bd1 = [0u64; 4];
        let mut carry = 0u128;
        for i in 0..4 {
            let s = u128::from(bd[i]) + u128::from(d[i]) + carry;
            bd1[i] = s as u64;
            carry = s >> 64;
        }
        assert!(ge(&bd1, &c_minus_1), "(B + 1) * d > C - 1 must hold");
    }

    /// (2-limb × 2-limb) product into four limbs.
    fn mul_limbs(a: &[u64; 2], b: &[u64; 2]) -> [u64; 4] {
        let mut out = [0u64; 4];
        for i in 0..2 {
            let mut carry = 0u128;
            for j in 0..2 {
                let t = u128::from(a[i]) * u128::from(b[j]) + u128::from(out[i + j]) + carry;
                out[i + j] = t as u64;
                carry = t >> 64;
            }
            out[i + 2] = carry as u64;
        }
        out
    }

    /// Subtract one from a little-endian limb slice (the value is > 0).
    fn sub_one(mut v: [u64; 4]) -> [u64; 4] {
        for limb in v.iter_mut() {
            if *limb > 0 {
                *limb -= 1;
                break;
            }
            *limb = u64::MAX;
        }
        v
    }

    #[test]
    fn test_four_prime_fallback_width_pipeline() {
        // The b = 64 capacity fallback only triggers past the 92-bit
        // capacity; run its pipeline directly against the schoolbook at
        // shapes small enough for a fast reference.
        for &(la, lb) in &[
            (8usize, 8),
            (8, 17),
            (17, 17),
            (23, 17),
            (40, 17),
            (23, 40),
            (40, 40),
            (64, 64),
            (100, 37),
        ] {
            let plan = Plan {
                b: 64,
                m: la,
                n: lb,
                t: la + lb - 1,
                len: (la + lb - 1).max(2).next_power_of_two(),
                k: 4,
                op: Op::Mul,
            };
            let mut state = 0x4b1d_5eafu64;
            let mut random_words = |count: usize| -> Vec<Word> {
                (0..count)
                    .map(|_| {
                        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                        state
                    })
                    .collect()
            };
            let a = random_words(la);
            let bw = random_words(lb);
            let layout = memory_requirement_plan(&plan, la + lb);
            let mut alloc = MemoryAllocation::new(layout);
            let mut memory = alloc.memory();
            let mut got = vec![0 as Word; la + lb];
            let carry = add_signed_product(&mut got, Sign::Positive, &a, &bw, &plan, &mut memory);
            assert_eq!(carry, 0, "4p b=64 {la}x{lb}");
            let expected = schoolbook_mul(&a, &bw);
            assert_eq!(got, words_from_digits(&expected), "4p b=64 {la}x{lb}");
        }
    }

    #[test]
    fn test_four_prime_matches_schoolbook() {
        let mut state = 0x5678_9abc_def0_1234u64;
        // Length-boundary shapes, unbalanced shapes, and the lane-batch
        // boundary; all far below the 92-bit capacity.
        let shapes: &[(usize, usize)] = &[
            (1, 1),
            (2, 2),
            (3, 5),
            (16, 16),   // t = 21, len 32
            (17, 17),   // t = 22, len 32
            (64, 64),   // t = 91, len 128
            (100, 37),  // unbalanced within one transform
            (256, 129), // t = 268, len 512
            (300, 300),
            (1000, 700),
            (1300, 900),
        ];
        for &(la, lb) in shapes {
            let a = random_words(la, &mut state);
            let b = random_words(lb, &mut state);
            let got = run_mul_4p(&a, &b);
            let expected = schoolbook_mul(&a, &b);
            assert_eq!(got, words_from_digits(&expected), "4p mul {la}x{lb}");
            // leading-zero high words must not matter
            let mut a_padded = a.clone();
            a_padded[la - 1] = 0;
            let got = run_mul_4p(&a_padded, &b);
            let expected = schoolbook_mul(&a_padded, &b);
            assert_eq!(got, words_from_digits(&expected), "4p mul {la}x{lb} padded");
        }
    }

    #[test]
    fn test_three_prime_matches_schoolbook() {
        let mut state = 0x1234_5678_9abc_def0u64;
        // Length-boundary shapes (t just under/over several powers of two),
        // unbalanced shapes, and sizes where the lane count forces batches.
        let shapes: &[(usize, usize)] = &[
            (1, 1),
            (2, 2),
            (3, 5),
            (16, 16),   // t = 31, len 32
            (17, 17),   // t = 33, len 64
            (64, 64),   // t = 127, len 128
            (100, 37),  // unbalanced within one transform
            (256, 129), // t = 384, len 512
            (300, 300),
            (1000, 700),
            (1300, 900),
        ];
        for &(la, lb) in shapes {
            let a = random_words(la, &mut state);
            let b = random_words(lb, &mut state);
            let got = run_mul_3p(&a, &b);
            let expected = schoolbook_mul(&a, &b);
            assert_eq!(got, words_from_digits(&expected), "3p mul {la}x{lb}");
            // leading-zero high words must not matter
            let mut a_padded = a.clone();
            a_padded[la - 1] = 0;
            let got = run_mul_3p(&a_padded, &b);
            let expected = schoolbook_mul(&a_padded, &b);
            assert_eq!(got, words_from_digits(&expected), "3p mul {la}x{lb} padded");
        }
        // all-ones operands stress the coefficient carry chains (the top
        // convolution coefficient stays a single product, the middle ones
        // overflow 128 bits into the three-limb write-back)
        for &(la, lb) in &[(64usize, 64usize), (100, 35), (130, 130)] {
            let a = vec![Word::MAX; la];
            let b = vec![Word::MAX; lb];
            let got = run_mul_3p(&a, &b);
            assert_eq!(got, words_from_digits(&schoolbook_mul(&a, &b)));
        }
        // squaring
        for &n in &[1usize, 16, 17, 100, 257] {
            let a = random_words(n, &mut state);
            let got = run_sqr_3p(&a);
            assert_eq!(got, words_from_digits(&schoolbook_sqr(&a)), "3p sqr {n}");
        }
        let ones = vec![Word::MAX; 70];
        assert_eq!(run_sqr_3p(&ones), words_from_digits(&schoolbook_sqr(&ones)));
    }

    /// `pack92`/`pack64` must emit canonical residues for every word:
    /// the low 50 bits of a 92-bit slice can already reach `p`, and the
    /// folded combinations can land in `[p, 2p)` — one conditional
    /// subtraction past the pre-reduced parts has to suffice. The first
    /// case per field is the deterministic counterexample of the old
    /// single-subtraction form (high half `p / d`, low half `2^50 - 1`).
    #[test]
    fn test_pack92_pack64_canonical() {
        for field in [Field::P0, Field::P1, Field::P2, Field::P3] {
            let p = field.modulus_u64();
            let d = (1u64 << 50) - p;
            let a = p / d;
            let lo = (1u64 << 50) - 1;
            // digit 0 = a * 2^50 + lo, spread over two words
            let words = vec![lo | ((a & ((1 << 14) - 1)) << 50), a >> 14];
            let mut out = [0.0f64; 4];
            pack_operand(&mut out, &words, 92, 4, field);
            let want = ((u128::from(a) << 50 | u128::from(lo)) % u128::from(p)) as f64;
            assert_eq!(out[0], want, "pack92 counterexample high={a}");
            assert!(out[0] < p as f64);

            // random full-slice sweep against the per-digit oracle
            // (a * d + b0) mod p with the u128 intermediate the
            // implementation itself uses.
            let mut state = 0x1234_5678_9abc_def0u64;
            for _ in 0..20_000 {
                let w0 = random_words(1, &mut state)[0];
                let w1 = random_words(1, &mut state)[0];
                let w2 = random_words(1, &mut state)[0];
                let words = vec![w0, w1, w2];
                pack_operand(&mut out, &words, 92, 4, field);
                for (i, &r) in out.iter().enumerate().take(2) {
                    // digit i covers bits [92i, 92i + 92) — both digits
                    // are complete within the three words
                    let digit = if i == 0 {
                        (u128::from(w0) | (u128::from(w1) << 64)) & ((1u128 << 92) - 1)
                    } else {
                        ((u128::from(w0) | (u128::from(w1) << 64)) >> 92)
                            | ((u128::from(w2) & ((1u128 << 56) - 1)) << 36)
                    };
                    let a = (digit >> 50) as u64;
                    let mut b0 = (digit & ((1u128 << 50) - 1)) as u64;
                    if b0 >= p {
                        b0 -= p;
                    }
                    let want =
                        ((u128::from(a) * u128::from(d) % u128::from(p)) + u128::from(b0)) as u64;
                    let want = if want >= p { want - p } else { want };
                    assert_eq!(r, want as f64, "pack92 digit {i}");
                    assert!(r < p as f64);
                }
            }

            // pack64 corners: u64::MAX and values straddling p
            for &x in &[
                u64::MAX,
                (1 << 50) - 1,
                1 << 50,
                p - 1,
                p,
                p + 1,
                u64::MAX - 1,
                13 * (1 << 32),
                (1 << 63) + (1 << 49),
            ] {
                let mut out64 = [0.0f64; 1];
                pack_operand(&mut out64, &[x], 64, 1, field);
                assert_eq!(out64[0], (x % p) as f64, "pack64 x={x:#x}");
                assert!(out64[0] < p as f64);
            }
        }
    }

    fn run_mul_8p(a: &[Word], b: &[Word]) -> Vec<Word> {
        let plan = plan_eight_prime(a.len(), b.len(), Op::Mul).expect("8-prime plan feasible");
        let layout = memory_requirement_plan(&plan, a.len() + b.len());
        let mut alloc = MemoryAllocation::new(layout);
        let mut memory = alloc.memory();
        let mut c = vec![0 as Word; a.len() + b.len()];
        let carry = add_signed_product(&mut c, Sign::Positive, a, b, &plan, &mut memory);
        assert_eq!(carry, 0);
        c
    }

    /// Forced eight-prime multiplication against schoolbook: small and
    /// boundary shapes (every `t % 8` remainder rides the scalar CRT
    /// tail), unbalanced shapes, all-ones operands, and leading-zero
    /// high words.
    #[test]
    fn test_eight_prime_matches_schoolbook() {
        let mut state = 0x8bad_f00d_5eed_c0deu64;
        let shapes: &[(usize, usize)] = &[
            (1, 1),
            (2, 2),
            (3, 5),
            (6, 6),   // digit boundary: m = n = 2, t = 3
            (7, 7),   // m = n = 3 (partial top digit)
            (16, 16), // t = 10
            (31, 17), // unbalanced within one transform
            (64, 64),
            (100, 37),
            (256, 129),
            (300, 300),
            (1000, 700),
        ];
        for &(la, lb) in shapes {
            let a = random_words(la, &mut state);
            let b = random_words(lb, &mut state);
            let got = run_mul_8p(&a, &b);
            let expected = schoolbook_mul(&a, &b);
            assert_eq!(got, words_from_digits(&expected), "8p mul {la}x{lb}");
            // leading-zero high words must not matter
            let mut a_padded = a.clone();
            a_padded[la - 1] = 0;
            let got = run_mul_8p(&a_padded, &b);
            let expected = schoolbook_mul(&a_padded, &b);
            assert_eq!(got, words_from_digits(&expected), "8p mul {la}x{lb} padded");
        }
        // all-ones operands stress the coefficient carry chains
        for &(la, lb) in &[(6usize, 6usize), (16, 16), (70, 35)] {
            let a = vec![Word::MAX; la];
            let b = vec![Word::MAX; lb];
            let got = run_mul_8p(&a, &b);
            assert_eq!(got, words_from_digits(&schoolbook_mul(&a, &b)), "8p ones {la}x{lb}");
        }
        // A dense sweep over the small shapes: every `len % 3` (partial
        // top digits), every pack-group boundary (`len % 24`), every
        // product length against the `3 * t` commit boundary (`prod.len()`
        // runs from `3t - 1` to `3t + 3`, i.e. every flush width and the
        // straddling coefficient), and the `t % 8` remainders of the
        // export's lane tail — random and all-ones operands both.
        for la in 1..=76usize {
            for lb in [1usize, 2, 3, 4, 5, 8, 13, 21, la] {
                let a = random_words(la, &mut state);
                let b = random_words(lb, &mut state);
                let got = run_mul_8p(&a, &b);
                assert_eq!(got, words_from_digits(&schoolbook_mul(&a, &b)), "8p mul {la}x{lb}");
                let ones_a = vec![Word::MAX; la];
                let ones_b = vec![Word::MAX; lb];
                let got = run_mul_8p(&ones_a, &ones_b);
                assert_eq!(
                    got,
                    words_from_digits(&schoolbook_mul(&ones_a, &ones_b)),
                    "8p ones {la}x{lb}"
                );
            }
        }
        // Larger shapes: pack-group tails inside long operands, every
        // transform family, and unbalanced pairs.
        for &(la, lb) in &[
            (125usize, 125usize),
            (191, 500),
            (1200, 3001),
            (3001, 1200),
            (2048, 2047),
            (4095, 4096),
        ] {
            let a = random_words(la, &mut state);
            let b = random_words(lb, &mut state);
            let got = run_mul_8p(&a, &b);
            assert_eq!(got, words_from_digits(&schoolbook_mul(&a, &b)), "8p mul {la}x{lb}");
        }
    }

    /// `base^e mod p` by square-and-multiply (u128 intermediates): the
    /// exact-integer oracle for `pack192`'s fold constants.
    fn pow_mod(mut base: u64, mut e: u64, p: u64) -> u64 {
        let mut acc: u128 = 1;
        base %= p;
        while e > 0 {
            if e & 1 == 1 {
                acc = acc * u128::from(base) % u128::from(p);
            }
            base = (u128::from(base) * u128::from(base) % u128::from(p)) as u64;
            e >>= 1;
        }
        acc as u64
    }

    /// Exact-integer oracle for `pack192`: every 192-bit digit's residue
    /// from its four 48-bit halves and `pow_mod` fold constants.
    fn pack192_reference(src: &[Word], p: u64) -> Vec<u64> {
        let mask48 = (1u64 << 48) - 1;
        let folds: Vec<u64> = (1..=3).map(|j| pow_mod(1 << 48, j, p)).collect();
        (0..(src.len() + 2) / 3)
            .map(|i| {
                let w = |k: usize| -> u64 { src.get(3 * i + k).copied().unwrap_or(0) };
                let (x0, x1, x2) = (w(0), w(1), w(2));
                let mut acc = u128::from(x0 & mask48);
                for (j, &d) in [
                    (x0 >> 48) | ((x1 << 16) & mask48),
                    (x1 >> 32) | ((x2 << 32) & mask48),
                    x2 >> 16,
                ]
                .iter()
                .enumerate()
                {
                    acc = (acc + u128::from(d) * u128::from(folds[j])) % u128::from(p);
                }
                acc as u64
            })
            .collect()
    }

    /// The lane form of `pack192` must be bit-exact against the integer
    /// oracle on every prime — across the eight-digit group boundary
    /// (`len % 24`), the partial top digit (`len % 3`) and all-ones words
    /// (every half at its maximum) — with the fold constants themselves
    /// pinned against independently computed values.
    #[test]
    fn test_pack192_matches_reference() {
        // `2^(48j) mod p` for j = 2, 3 on the eight primes, in field
        // order: 2^96 and 2^144 mod p.
        const R2: [u64; 8] = [
            585_383_372_741_624,
            824_551_310_777_318,
            211_089_048_468_480,
            162_699_748_458_827,
            11_919_013_061_147,
            424_982_364_916_553,
            703_600_640_500_219,
            199_552_934_611_986,
        ];
        const R3: [u64; 8] = [
            59_350_062_683_154,
            991_919_767_792_564,
            1_072_839_879_819_265,
            21_274_001_298_052,
            610_888_624_647_144,
            933_032_119_844_877,
            488_075_932_133_466,
            252_936_372_648_633,
        ];
        let mut state = 0x1921_9219_2192_0192u64;
        for (pi, field) in FIELDS.iter().enumerate() {
            let p = field.modulus_u64();
            assert_eq!(pow_mod(1 << 48, 2, p), R2[pi], "2^96 mod p{pi}");
            assert_eq!(pow_mod(1 << 48, 3, p), R3[pi], "2^144 mod p{pi}");
            // the production fold constants are two lane products off 2^48
            let r1 = (1u64 << 48) as f64;
            assert_eq!(field.to_u64(field.mulmod(r1, r1)), R2[pi]);
            assert_eq!(field.to_u64(field.mulmod(R2[pi] as f64, r1)), R3[pi]);

            for n in 1..=100usize {
                let mut operand = random_words(n, &mut state);
                // every all-ones length up to and past the group boundaries
                let ones = vec![Word::MAX; n];
                for src in [&operand, &ones] {
                    let mut out = [1.0f64; 104];
                    pack192(&mut out, src, *field);
                    let want = pack192_reference(src, p);
                    let digits = (n + 2) / 3;
                    for (i, (&got, &w)) in out[..digits].iter().zip(&want).enumerate() {
                        assert_eq!(got, w as f64, "pack192 p{pi} len {n} digit {i}");
                        assert!(got < p as f64 && got >= 0.0);
                    }
                    assert!(out[digits..].iter().all(|&x| x == 0.0), "zero tail p{pi} len {n}");
                }
                operand[0] = 0; // a zero low word exercises the bias's exact zero
                operand[n - 1] = 0;
                let mut out = [1.0f64; 104];
                pack192(&mut out, &operand, *field);
                let want = pack192_reference(&operand, p);
                for (i, (&got, &w)) in out[..(n + 2) / 3].iter().zip(&want).enumerate() {
                    assert_eq!(got, w as f64, "pack192 p{pi} len {n} digit {i} (zeroed)");
                }
            }
        }
    }

    /// The pre-optimization direct CRT — serial limb ripple per prime,
    /// `4P`/`2P`/`P` conditional subtractions, generic shifted add — as the
    /// oracle for the column-accumulating, rolling-carry `crt_write_back_8`.
    fn crt_write_back_8_reference(residues: &[u64], t: usize, prod: &mut [Word]) {
        for j in 0..t {
            let u: [u64; 8] = [0, 1, 2, 3, 4, 5, 6, 7].map(|i| residues[i * t + j]);
            let mut acc = [0u64; 7];
            for (qi, &ui) in CRT_Q_LIMBS.iter().zip(&u) {
                let mut carry: u128 = 0;
                for k in 0..6 {
                    let cur = u128::from(acc[k]) + u128::from(ui) * u128::from(qi[k]) + carry;
                    acc[k] = cur as u64;
                    carry = cur >> 64;
                }
                let cur = u128::from(acc[6]) + carry;
                acc[6] = cur as u64;
                assert_eq!(cur >> 64, 0);
            }
            for limbs in [CRT_4P_LIMBS, CRT_2P_LIMBS, CRT_P_LIMBS] {
                if ge_limbs(&acc, &limbs) {
                    sub_limbs_in_place(&mut acc, &limbs);
                }
            }
            crate::arch::shift_add::add_shifted_bits(prod, &acc, j as u64 * 192);
        }
    }

    /// The rolling-carry CRT must agree with the shifted-add reference on
    /// the words a real product can occupy (`3 * t + 3`): every flush
    /// width and the straddling coefficient, lane-tail remainders, and
    /// residue patterns at both ends of the residue range (where the
    /// quotient estimate's two outcomes and the final conditional
    /// subtraction fall).
    #[test]
    fn test_crt_write_back_8_matches_reference() {
        let mut state = 0x0c17_8c17_0c17_8c17u64;
        let primes: Vec<u64> = FIELDS.iter().map(|f| f.modulus_u64()).collect();
        for t in [1usize, 2, 3, 5, 7, 8, 9, 15, 16, 17, 31, 32, 33, 64, 100] {
            let mut patterns: Vec<Vec<u64>> = Vec::new();
            // structured: constants, range ends, alternating extremes
            for r in [0u64, 1, 2, 3, 5, 7, 11, 19, 31_111] {
                let mut v = vec![0u64; 8 * t];
                for i in 0..8 {
                    for j in 0..t {
                        v[i * t + j] = match j % 4 {
                            0 => r,
                            1 => primes[i] - 1 - r,
                            2 => lcg(&mut state) % primes[i],
                            _ => primes[i] - 1,
                        };
                    }
                }
                patterns.push(v);
            }
            for _ in 0..12 {
                patterns.push(
                    (0..8 * t)
                        .map(|i| lcg(&mut state) % primes[i / t])
                        .collect(),
                );
            }
            for residues in &patterns {
                for len in [3 * t + 3, 3 * t, (3 * t).saturating_sub(1)] {
                    // the poison in `got` must be overwritten everywhere:
                    // unlike the reference's shifted adds, the rolling
                    // carry writes every word
                    let mut got = vec![0xdead_beefu64; len];
                    crt_write_back_8(residues, t, &mut got);
                    let mut want = vec![0u64; 3 * t + 7];
                    crt_write_back_8_reference(residues, t, &mut want);
                    // a real product leaves nothing past `3 * t + 3`
                    // words; only the reference's dropped high words may
                    // differ, and only when the input is not such a product
                    assert_eq!(got[..], want[..len], "crt t={t} len={len}");
                }
            }
        }
    }

    /// The eight-prime plan's shape arithmetic at fixed widths: whole
    /// 192-bit digits (three words), the mixed-radix length for small
    /// shapes, and the capacity boundary.
    #[test]
    fn test_plan_eight_prime_shapes() {
        let p = plan_eight_prime(3, 3, Op::Mul).unwrap();
        assert_eq!((p.b, p.k, p.m, p.n, p.t), (192, 8, 1, 1, 1));
        let p = plan_eight_prime(1000, 1000, Op::Mul).unwrap();
        assert_eq!((p.b, p.k, p.m, p.n), (192, 8, 334, 334));
        assert_eq!(p.t, 667);
        assert_eq!(p.len, 768); // 3 * 256: the mixed length over t = 667
        let p = plan_eight_prime(100_000, 100_000, Op::Mul).unwrap();
        assert_eq!((p.m, p.n), (33_334, 33_334)); // ceil(100000/3)
        assert_eq!(p.t, 66_667);
        assert_eq!(p.len, 98_304); // 3 * 32768: the mixed length wins here
                                   // squares are rejected (the squaring table is not calibrated)
        assert!(plan_eight_prime(100, 100, Op::Sqr).is_none());
        // capacity boundary: 65166 digits = 195498 words admit, one word
        // more is refused (the bound is digits-exact here)
        let words_max = (EIGHT_PRIME_COEFF_BOUND * 192 / 64) as usize;
        assert_eq!(words_max, 195_498);
        assert!(plan_eight_prime(words_max, words_max, Op::Mul).is_some());
        assert!(plan_eight_prime(words_max + 1, words_max + 1, Op::Mul).is_none());
    }

    fn run_mul_8p_chunked(a: &[Word], b: &[Word]) -> Vec<Word> {
        let plan = plan_chunked_8(a.len(), b.len()).expect("8-prime chunked plan feasible");
        assert_eq!(plan.b, 192);
        assert_eq!(a.len() % plan.chunk_words, 0, "whole-divisor chunks only");
        let layout = memory_requirement_chunked_plan(&plan, a.len(), b.len());
        let mut alloc = MemoryAllocation::new(layout);
        let mut memory = alloc.memory();
        let mut c = vec![0 as Word; a.len() + b.len()];
        let carry = add_signed_product_chunked_8(&mut c, Sign::Positive, a, b, &plan, &mut memory);
        assert_eq!(carry, 0);
        c
    }

    /// Forced eight-prime chunked multiplication against schoolbook:
    /// whole-divisor shapes across the candidate chunkings (the `2 * lb`
    /// scheme, the length's full capacity, and aligned splits), including
    /// all-ones operands (coefficient carry chains).
    #[test]
    fn test_eight_prime_chunked_matches_schoolbook() {
        let mut state = 0x0dd_ba11_5d1e_d1e5u64;
        let shapes: &[(usize, usize)] = &[
            (12, 3),
            (24, 6),
            (48, 12),
            (96, 24),
            (1200, 300),
            (4000, 1000),  // 4:1, two chunks at L = 1024
            (12000, 4000), // the doc's 3-chunk sample (W = 4000, L = 3072)
            (16000, 4000), // 4:1, two chunks at L = 4096
            (48000, 8000), // 6:1, three chunks, no tail
        ];
        for &(la, lb) in shapes {
            let a = random_words(la, &mut state);
            let b = random_words(lb, &mut state);
            let got = run_mul_8p_chunked(&a, &b);
            let expected = schoolbook_mul(&a, &b);
            assert_eq!(got, words_from_digits(&expected), "8p chunked {la}x{lb}");
        }
        let ones = vec![Word::MAX; 4000];
        let small_ones = vec![Word::MAX; 1000];
        let got = run_mul_8p_chunked(&ones, &small_ones);
        assert_eq!(
            got,
            words_from_digits(&schoolbook_mul(&ones, &small_ones)),
            "8p chunked all-ones"
        );
    }

    /// The eight-prime chunked planner's shape arithmetic: whole-divisor
    /// chunk widths, the capacity gate on the short side, and the 3:1
    /// band gate.
    #[test]
    fn test_plan_chunked_8_shapes() {
        let plan = plan_chunked_8(16_000, 4_000).unwrap();
        assert_eq!(plan.primes(), 8);
        assert_eq!(plan.b, 192);
        assert_eq!(16_000 % plan.chunk_words, 0);
        assert!(plan.chunk_words >= 4_000);
        assert_eq!(plan.chunk_words, 8_000); // the doc's two-chunk split
        let plan = plan_chunked_8(48_000, 8_000).unwrap();
        assert_eq!(plan.chunk_words, 16_000); // three chunks, no tail
                                              // below the 3:1 band: not an eight-prime chunked shape
        assert!(plan_chunked_8(100, 40).is_none());
        // short side past the eight-prime capacity
        assert!(plan_chunked_8(600_000, 200_000).is_none());
        // whole-divisor shape from the aligned candidate family
        let plan = plan_chunked_8(7000, 1000).expect("7000x1000 has an aligned split");
        assert_eq!(7000 % plan.chunk_words, 0);
        assert_eq!(plan.chunk_words, 1750);
    }

    /// The 192-bit capacity bound must equal the exact
    /// `floor((C - 1) / (2^192 - 1)^2)` and `floor(C / 2^384)`: recomputed
    /// in limb arithmetic, mirroring `test_four_prime_coeff_bound`.
    #[test]
    fn test_eight_prime_coeff_bound() {
        // C = P0 * .. * P7 built by repeated limb-times-prime products
        // (little-endian; the product spans 401 bits, seven limbs).
        let primes = [P0, P1, P2, P3, P4, P5, P6, P7];
        let mut c = [0u64; 7];
        c[0] = 1;
        for &prime in &primes {
            let mut carry: u128 = 0;
            for limb in c.iter_mut() {
                let cur = u128::from(*limb) * u128::from(prime) + carry;
                *limb = cur as u64;
                carry = cur >> 64;
            }
            assert_eq!(carry, 0, "product overflows the 7-limb bound");
        }
        // floor(C / 2^384) is the top limb alone.
        assert_eq!(c[6], EIGHT_PRIME_COEFF_BOUND);
        assert_eq!(c[6] * 192 / 64, 195_498);
        // The bound is also the exact floor((C - 1) / (2^192 - 1)^2):
        // verify B * d <= C - 1 < (B + 1) * d with d = (2^192 - 1)^2 =
        // 2^384 - 2^65 + 1, in eight limbs.
        let d = [1u64, 1u64 << 63, 0, 0, 0, 0, 1, 0];
        let mul_bound = |s: u64| -> [u64; 8] {
            let mut out = [0u64; 8];
            for k in 0..7 {
                let cur = u128::from(out[k]) + u128::from(s) * u128::from(d[k]);
                out[k] = cur as u64;
                let mut carry = cur >> 64;
                let mut m = k + 1;
                while carry != 0 && m < 8 {
                    let cur2 = u128::from(out[m]) + carry;
                    out[m] = cur2 as u64;
                    carry = cur2 >> 64;
                    m += 1;
                }
                assert!(carry == 0 || m < 8);
            }
            out
        };
        let ge = |a: &[u64], b: &[u64]| -> bool {
            for i in (0..a.len().max(b.len())).rev() {
                let av = a.get(i).copied().unwrap_or(0);
                let bv = b.get(i).copied().unwrap_or(0);
                if av != bv {
                    return av > bv;
                }
            }
            true
        };
        let mut c_minus_1 = [0u64; 8];
        c_minus_1[..7].copy_from_slice(&c);
        for limb in c_minus_1.iter_mut() {
            if *limb != 0 {
                *limb -= 1;
                break;
            }
            *limb = u64::MAX;
        }
        let bd = mul_bound(EIGHT_PRIME_COEFF_BOUND);
        assert!(ge(&c_minus_1, &bd), "B * d exceeds C - 1");
        let bd1 = mul_bound(EIGHT_PRIME_COEFF_BOUND + 1);
        assert!(!ge(&c_minus_1, &bd1), "(B + 1) * d fits below C - 1");
    }

    #[test]
    fn test_three_prime_matches_default_dispatch() {
        // Shapes past the two-prime capacity (short side over ~10.7K words):
        // the forced three-prime path must agree bitwise with whatever the
        // default dispatch runs there. Balanced and chunked-band shapes
        // both covered.
        let mut state = 0xfeed_beef_face_c0deu64;
        let shapes: &[(usize, usize)] = &[
            (12_000, 12_000),
            (13_001, 13_001), // t = 26001, len 32768
            (16_384, 16_384), // t = 32767, len 32768 (full transform)
            (16_385, 16_385), // t = 32769, len 65536
            (20_000, 20_000),
            (49_152, 16_384), // 3:1 band past 2-prime reach (a >= b)
            (37_500, 12_500), // 3:1, chunked on the default side
        ];
        for &(la, lb) in shapes {
            debug_assert!(la >= lb);
            let a = random_words(la, &mut state);
            let b = random_words(lb, &mut state);
            let got = run_mul_3p(&a, &b);
            let mut alloc = MemoryAllocation::new(crate::mul::memory_chain_budget(la, lb));
            let mut mem = alloc.memory();
            let mut expected = vec![0 as Word; la + lb];
            let carry = crate::mul::add_signed_mul(&mut expected, Sign::Positive, &a, &b, &mut mem);
            assert_eq!(carry, 0);
            assert_eq!(got, expected, "3p vs default {la}x{lb}");
        }
    }

    /// Measurement of the three-prime whole-word-packing path against the
    /// dispatch, at the shapes the window targets — short sides over the
    /// two-prime limit of ~10.7K words, balanced and chunked. `default` is
    /// what this target's tier runs for the shape through its windows; with
    /// the three-prime window tuned off
    /// (`DASHU_THRESHOLD_FMA_NTT_THREE_PRIME` at its maximum) that is the
    /// two-prime engine where its window claims the shape and the Toom
    /// ladder elsewhere.
    ///
    /// Run on the target machine with native codegen:
    /// ```sh
    /// RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release \
    ///   --features fma-ntt,tuning --lib mul::fma_ntt::tests::crossover_fma_ntt_three_prime \
    ///   -- --ignored --nocapture --exact
    /// ```
    ///
    /// # Verdict (AMD Ryzen 5 7535U, AVX2 with a fused multiply-add)
    ///
    /// The default taken with the window tuned off:
    ///
    /// | shape | three-prime | default | ratio |
    /// |---|---:|---|---:|
    /// | 11500² | 3.27 ms | 7.36 ms, ladder | 2.25x |
    /// | 13000² | 3.33 ms | 8.43 ms, ladder | 2.53x |
    /// | 22000² | 6.72 ms | 18.15 ms, ladder | 2.70x |
    /// | 26000² | 6.82 ms | 21.88 ms, ladder | 3.21x |
    /// | 49200² | 13.85 ms | 56.56 ms, ladder | 4.08x |
    /// | 11000² | 3.27 ms | 2.41 ms, two-prime | 0.74x |
    /// | 16384² | 3.44 ms | 4.68 ms, two-prime | 1.36x |
    /// | 32800² | 13.51 ms | 9.48 ms, two-prime | 0.70x |
    /// | 13000×52000 | 7.02 ms | 23.45 ms, chunked | 3.34x |
    /// | 24576×73728 | 13.98 ms | 12.83 ms, chunked | 0.92x |
    ///
    /// Where the two-prime window declines the shape the three-prime engine
    /// is 2.2-4x faster than the ladder that runs otherwise: the window takes
    /// every such product whose transform fills at least 5/8. Where the
    /// two-prime window claims the shape the balance is the machine's — up to
    /// 43% slower right after a length doubling, up to 27% faster at the
    /// perfectly filled lengths — so the window does not override it. In the
    /// chunked band the plain three-prime convolution loses 6-17% on seven of
    /// nine shapes (two wins: 16384×49152 and the 4:1 hole 13000×52000).
    #[test]
    #[ignore]
    #[allow(clippy::let_underscore_must_use)]
    #[cfg(feature = "std")]
    fn crossover_fma_ntt_three_prime() {
        use crate::Sign::Positive;
        use std::time::Instant;

        fn best_time_ms(mut f: impl FnMut()) -> f64 {
            f(); // warmup
            let mut best = f64::MAX;
            for _ in 0..5 {
                let start = Instant::now();
                f();
                let ms = start.elapsed().as_secs_f64() * 1000.0;
                if ms < best {
                    best = ms;
                }
            }
            best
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

        // Balanced: from the 2-prime limit (~10.7K) through several length
        // doublings; dense samples at the pure-length boundaries (t = 2n-1
        // crossing 2^j), where the missing radix-3 lengths cost utilization.
        let balanced: &[usize] = &[
            10_700, 11_000, 11_500, 12_000, 12_288, 12_300, 13_000, 13_700, 14_000, 15_000, 16_000,
            16_384, 16_400, 17_500, 20_000, 22_000, 24_576, 24_600, 26_000, 30_000, 32_000, 32_768,
            32_800, 36_000, 40_000, 45_000, 49_152, 49_200, 56_000, 64_000, 65_536, 65_600,
        ];
        // What the tier runs for the shape through its windows.
        let route = |a: usize, b: usize| {
            use crate::mul::transform::TransformPlan;
            match crate::mul::transform::candidate(a, b, crate::mul::transform::Op::Mul) {
                Some(TransformPlan::Fma(FmaPlan::Balanced(plan))) => {
                    if plan.k == 3 {
                        "fma3"
                    } else {
                        "fma2"
                    }
                }
                Some(TransformPlan::Fma(FmaPlan::Chunked(_))) => "chunk",
                _ => "ladder",
            }
        };

        println!("=== three-prime, balanced (n x n) ===");
        println!(
            "{:>7} {:>3} {:>7} {:>7} {:>10} {:>10} {:>7}",
            "words", "b", "L", "default", "fma3(ms)", "default(ms)", "ratio"
        );
        println!("{}", "-".repeat(60));
        for &n in balanced {
            let a = words(n, 1);
            let b = words(n, 2);
            let plan = plan_three_prime(n, n, Op::Mul).expect("feasible");
            // One scratch block covering both pipelines at this shape.
            let layout = crate::memory::max_layout(
                crate::mul::memory_chain_budget(n, n),
                memory_requirement_plan(&plan, 2 * n),
            );

            let t_fma3 = best_time_ms(|| {
                let mut alloc = MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; 2 * n];
                let _ = add_signed_product(&mut c, Positive, &a, &b, &plan, &mut mem);
            });
            let t_default = best_time_ms(|| {
                let mut alloc = MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; 2 * n];
                let _ = crate::mul::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
            });
            println!(
                "{:>7} {:>3} {:>7} {:>7} {:>10.3} {:>10.3} {:>6.2}x",
                n,
                plan.b,
                plan.len,
                route(n, n),
                t_fma3,
                t_default,
                t_default / t_fma3
            );
        }

        // Chunked band: the default dispatch runs its chunked pipeline there
        // (the two-prime engine's, or chunked Toom-4); the plain three-prime
        // path runs the full convolution (its chunked variant would only
        // improve utilization).
        println!();
        println!("=== three-prime, chunked band (short x long) ===");
        println!(
            "{:>12} {:>3} {:>7} {:>7} {:>10} {:>10} {:>7}",
            "words", "b", "L", "default", "fma3(ms)", "default(ms)", "ratio"
        );
        println!("{}", "-".repeat(66));
        for &(s, l) in &[
            (11_000usize, 33_000usize),
            (11_000, 110_000),
            (12_500, 37_500),
            (13_000, 52_000),
            (16_384, 49_152),
            (16_384, 163_840),
            (20_000, 60_000),
            (24_576, 73_728),
            (32_768, 327_680),
        ] {
            let a = words(l, 7);
            let b = words(s, 8);
            let plan = plan_three_prime(l, s, Op::Mul).expect("feasible");
            let layout = crate::memory::max_layout(
                crate::mul::memory_chain_budget(l, s),
                memory_requirement_plan(&plan, l + s),
            );

            let t_fma3 = best_time_ms(|| {
                let mut alloc = MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; l + s];
                let _ = add_signed_product(&mut c, Positive, &a, &b, &plan, &mut mem);
            });
            let t_default = best_time_ms(|| {
                let mut alloc = MemoryAllocation::new(layout);
                let mut mem = alloc.memory();
                let mut c = vec![0 as Word; l + s];
                let _ = crate::mul::add_signed_mul(&mut c, Positive, &a, &b, &mut mem);
            });
            println!(
                "{:>12} {:>3} {:>7} {:>7} {:>10.3} {:>10.3} {:>6.2}x",
                format!("{s}x{l}"),
                plan.b,
                plan.len,
                route(l, s),
                t_fma3,
                t_default,
                t_default / t_fma3
            );
        }
    }
}
