//! Feasible digit widths, transform lengths and chunk shapes.
//! Each candidate fits both the CRT coefficient bound and the available roots.

use super::{
    cost::chunked_cost,
    field::{P0, P1, P2, P3},
    Op,
};
use crate::arch::word::Word;

/// Digit width bounds of the planner, in bits. Digits must be canonical
/// residues: all eight primes exceed `2^49`, so digits of up to 49 bits are
/// automatically `< p` (50-bit digits would need a canonicalizing pack and
/// are skipped); they are also far below the exact binary64 range.
pub(super) const MIN_DIGIT_BITS: u32 = 40;
/// Widest digit under the two-prime capacity (`P0 * P1 ~ 2^100`).
pub(super) const MAX_DIGIT_BITS_TWO_PRIME: u32 = 45;

/// Largest transform length (`len` counts points). With digits of at least
/// `MIN_DIGIT_BITS` bits, a length of `2^32` points covers operands of
/// hundreds of gigabits — the memory budget rejects long before this.
pub(super) const MAX_LEN_POINTS: u64 = 1 << 32;

/// Number of `b_pack`-bit coefficients needed for a bit length.
pub(super) fn coeff_count(bit_len: u64, b_pack: u32) -> usize {
    ((bit_len + b_pack as u64 - 1) / b_pack as u64) as usize
}

/// Digit width and reconstruction scheme selected together by the planner.
/// A whole-word digit alone cannot distinguish the three-prime pipeline
/// from the four-prime fallback.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Packing {
    Two(u32),
    Three64,
    Four64,
    Four92,
    Eight192,
}

impl Packing {
    pub(super) fn bits(self) -> u32 {
        match self {
            Self::Two(bits) => bits,
            Self::Three64 | Self::Four64 => 64,
            Self::Four92 => 92,
            Self::Eight192 => 192,
        }
    }

    pub(super) fn primes(self) -> usize {
        match self {
            Self::Two(_) => 2,
            Self::Three64 => 3,
            Self::Four64 | Self::Four92 => 4,
            Self::Eight192 => 8,
        }
    }
}

/// Transform parameters for one multiplication or square.
///
/// Only a function of the operand word lengths and [`Op`]; the executor and
/// the memory budget read identical numbers out of it.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Plan {
    pub(super) packing: Packing,
    /// Digit count of the longer operand.
    pub(super) m: usize,
    /// Digit count of the shorter operand.
    pub(super) n: usize,
    /// Significant convolution coefficients: `m + n - 1`.
    pub(super) t: usize,
    /// Transform length from `{2^j} ∪ {3·2^j}`, `>= max(t, 2)`.
    pub(crate) len: usize,
    pub(super) op: Op,
}

impl Plan {
    pub(crate) fn digit_bits(&self) -> u32 {
        self.packing.bits()
    }

    /// Moderately-filled transform (at least 5/8 of the coefficients
    /// significant). Both dispatch windows only measure faster than the
    /// kernels they replace inside these windows (Apple M1, NEON, native
    /// codegen); below it the fixed O(len log len) transform cost dominates
    /// and the size-proportional kernels win — up to 2.5x right after a
    /// transform-length doubling.
    #[inline]
    pub(super) fn utilized(&self) -> bool {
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
    pub(super) fn heavily_utilized(&self) -> bool {
        // Mixed-radix lengths keep the same 7/10 floor: the sqr crossover
        // measured every admitted mixed shape faster than its ladder
        // replacement (the higher 13/16 mixed floor of `utilized` is
        // specific to multiplication's two-transform cost).
        self.t * 10 >= 7 * self.len
    }
}

/// Smallest transform length >= `t` from `{2^j} U {3*2^j}` — the two
/// length families the transform kernels support. The smaller candidate
/// wins; ties go to the pure power of two, whose kernel is cheaper.
/// Mixed lengths start at `3 * 2` (the sub-transforms need at least two
/// points), so shapes with `t <= 4` always land on a pure length.
pub(super) fn plan_len(t: u64) -> Option<usize> {
    let p2 = t.max(2).checked_next_power_of_two()?;
    let s = ((t + 2) / 3).max(2).checked_next_power_of_two()?;
    let l3 = s.checked_mul(3)?;
    Some(if l3 < p2 { l3 as usize } else { p2 as usize })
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
            packing: Packing::Two(b),
            m: m as usize,
            n: n as usize,
            t: t as usize,
            len,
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
pub(super) fn three_prime_coeff_bound() -> u64 {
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

/// Select the transform parameters for a four-prime plan
/// (`P0 * P1 * P2 * P3 ~ 2^200`), or `None` when the smaller operand
/// overflows that capacity.
///
/// The packing width is `b = 92`: the widest width whose coefficient bound
/// still covers the whole target range (`b = 96` caps the smaller operand
/// at 384 words — useless — while `b = 92` reaches 94090 words, the exact
/// bound `floor((C - 1) / (2^92 - 1)^2) = 65454` digits; pinned by
/// `test_four_prime_coeff_bound`). Digits are 92-bit slices across word
/// boundaries (see [`super::pack::pack92`]),
/// and `k = 4` quadruples the transform count of the two-prime pipeline —
/// the dispatch window (see `mul::transform`'s candidates) only lets the
/// cost model route it where the length rewards the extra primes.
pub(super) fn plan_four_prime(la_words: usize, lb_words: usize, op: Op) -> Option<Plan> {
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
    let (packing, m, n) = {
        let m92 = (la_words as u64 * bits + 91) / 92;
        let n92 = (lb_words as u64 * bits + 91) / 92;
        // The 92-bit width while its capacity bound admits; the
        // whole-word fallback beyond (unlimited at these sizes).
        if m92.min(n92) <= four_prime_digit_bound(92) {
            (Packing::Four92, m92, n92)
        } else {
            (Packing::Four64, la_words as u64, lb_words as u64)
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
        packing,
        m: m as usize,
        n: n as usize,
        t: t as usize,
        len: len as usize,
        op,
    })
}

/// Smaller-operand digit bound of the four-prime capacity `C =
/// P0*P1*P2*P3 ~ 2^200` at packing width `b`: a safe lower bound of
/// `floor((C - 1) / (2^b - 1)^2)` — namely `floor(C / 2^(2b))`, short by
/// only the `2^(1-b)` sliver of the `(1 - 2^-b)^-2` factor. `C` lives in
/// four limbs; `2b` is in `[168, 184]`, so the shifted bound keeps the
/// top two.
pub(super) fn four_prime_digit_bound(b: u32) -> u64 {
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
pub(super) const EIGHT_PRIME_COEFF_BOUND: u64 = 65_166;

/// Select the transform parameters for an eight-prime plan
/// (`P0 * .. * P7 ~ 2^400`), or `None` when the smaller operand overflows
/// that capacity.
///
/// Digits are whole 192-bit slices (three 64-bit words): each packs
/// through four exact 48-bit halves ([`super::pack::pack192`]), and the 400-bit
/// coefficient bound (`t < 2^17` digits) is far below `MAX_LEN_POINTS`.
/// Multiplication only (the squaring table is not calibrated); lengths
/// come from [`plan_len`], both families available on every prime.
pub(super) fn plan_eight_prime(la_words: usize, lb_words: usize, op: Op) -> Option<Plan> {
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
        packing: Packing::Eight192,
        m: m as usize,
        n: n as usize,
        t: t as usize,
        len: len as usize,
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
/// [`super::pack::pack64`] folds each word into `[0, p)` through the `p = 2^50 - d`
/// packing. All three primes carry an order-3 root, so the mixed-radix
/// lengths `3 * 2^j` are available alongside pure powers of two.
pub(super) fn plan_three_prime(la_words: usize, lb_words: usize, op: Op) -> Option<Plan> {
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
        packing: Packing::Three64,
        m: m as usize,
        n: n as usize,
        t: t as usize,
        len: len as usize,
        op,
    })
}

/// Transform parameters for one chunked (heavily unbalanced, ratio >= 3)
/// multiplication.
///
/// The short operand is packed and transformed once per prime; the long
/// operand is processed in chunks of `chunk_words` words, each chunk
/// convolved against the cached spectra at the same transform length.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct ChunkedPlan {
    pub(super) packing: Packing,
    /// Digit count of one long-operand chunk.
    pub(super) m: usize,
    /// Digit count of the short operand.
    pub(super) n: usize,
    /// Significant convolution coefficients per chunk: `m + n - 1`.
    pub(super) t: usize,
    /// Transform length from `{2^j} ∪ {3·2^j}`, `>= max(t, 2)`.
    pub(super) len: usize,
    /// Long-operand chunk size in words (`>= lb`, chosen jointly with
    /// `len` by the planner).
    pub(super) chunk_words: usize,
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
pub(super) fn plan_chunked_8(la: usize, lb: usize) -> Option<ChunkedPlan> {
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
            packing: Packing::Eight192,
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
pub(super) fn plan_chunked(la: usize, lb: usize) -> Option<ChunkedPlan> {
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
            packing: Packing::Two(b),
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
            consider(len, cap);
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
