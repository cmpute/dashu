//! Low-part multiplication kernel — the exact low words of a product.
//!
//! Three tiers, by window length:
//!
//! * the windowed column sweep, every term that reaches the window in one
//!   quadratic pass, at about half the cost of a full schoolbook
//!   multiplication;
//! * a divide-and-conquer split that computes one full product of the low
//!   parts plus two small recursive low products — a modeled 0.8-0.9 of the
//!   full product's cost while the multiplication ladder's engines stay
//!   superlinear (see [`mul_low_divide_conquer`]; on the transform tier's
//!   targets no window pays for it and the dispatch never selects it);
//! * the full product of the window-trimmed operands, low words kept, once the
//!   dispatch reaches the transform tier (whose near-linear exponent makes no
//!   split pay). (True half price in that band would take truncated
//!   transforms; the windowed kernels stop short of that, and nothing tracks
//!   the idea.)

use crate::Sign::Positive;
use crate::{
    add,
    arch::word::{DoubleWord, Word},
    buffer::Buffer,
    helper_macros::debug_assert_zero,
    math,
    memory::{self, Memory, MemoryAllocation},
    mul,
    mul::ss::PreparedOperand,
    primitive::{locate_top_word_plus_one, split_dword},
    repr::{
        Repr,
        TypedReprRef::{RefLarge, RefSmall},
    },
    ubig::UBig,
};
use alloc::alloc::Layout;
use static_assertions::const_assert;

/// If the window length is at or below this, the windowed column sweep is used
/// directly; above it, the divide-and-conquer split takes over. The sweep's
/// assembly rows are strong on x86-64 — the split only outruns them once the
/// full product itself does (measured even at 920 words, 0.98x at 960 and
/// 0.88x at 1000 on Zen 3, see the `crossover_mul_low` tuning entry).
const THRESHOLD_DIVIDE_CONQUER_DEFAULT: usize = 960;
const_assert!(THRESHOLD_DIVIDE_CONQUER_DEFAULT >= MIN_THRESHOLD_DIVIDE_CONQUER);

/// Smallest usable value of the divide-and-conquer threshold (used to clamp
/// tuning).
const MIN_THRESHOLD_DIVIDE_CONQUER: usize = 4;

/// If the window length is at or above this, the full product of the trimmed
/// operands wins: the split's modeled advantage thins out over the Toom-4
/// band (measured 0.90x at 2200 words against 1.06x at 2400 on Zen 3, see the
/// `crossover_mul_low` tuning entry), and past the transform tier's threshold
/// the near-linear exponent leaves it nothing to feed on. On the FMA-NTT's
/// targets the transform tier takes balanced shapes from 800 words on (the
/// eight-prime window's floor), which leaves the split no band at all — the
/// full product is the faster tier everywhere the sweep loses.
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
const THRESHOLD_SIMPLE_DEFAULT: usize = 800;
#[cfg(not(all(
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
)))]
const THRESHOLD_SIMPLE_DEFAULT: usize = 2300;
const_assert!(THRESHOLD_SIMPLE_DEFAULT >= MIN_THRESHOLD_SIMPLE);
#[cfg(not(all(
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
)))]
const_assert!(THRESHOLD_SIMPLE_DEFAULT > THRESHOLD_DIVIDE_CONQUER_DEFAULT);

/// Smallest usable value of the base-case threshold (used to clamp tuning).
const MIN_THRESHOLD_SIMPLE: usize = 4;

/// Environment-variable overrides for the low-product thresholds.
///
/// When the `tuning` feature is active the user may set
/// `DASHU_THRESHOLD_MUL_LOW_DIVIDE_CONQUER` (the sweep/divide-and-conquer
/// boundary) or `DASHU_THRESHOLD_MUL_LOW_SIMPLE` (the divide-and-conquer/full
/// product boundary) to override the compile-time defaults. Values below
/// [`MIN_THRESHOLD_DIVIDE_CONQUER`] and [`MIN_THRESHOLD_SIMPLE`] are clamped to
/// those constants.
mod threshold {
    #[inline]
    pub fn divide_conquer() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_MUL_LOW_DIVIDE_CONQUER") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(super::MIN_THRESHOLD_DIVIDE_CONQUER);
                }
            }
        }
        super::THRESHOLD_DIVIDE_CONQUER_DEFAULT
    }
    #[inline]
    pub fn simple() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_MUL_LOW_SIMPLE") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(super::MIN_THRESHOLD_SIMPLE);
                }
            }
        }
        super::THRESHOLD_SIMPLE_DEFAULT
    }
}

/// Temporary memory required by [`mul_low`] for operands of `na`/`nb` words
/// and a window of `window` words. Unlike the multiplication budget this is
/// exact for the given shape (the recursion's splits are derived from the
/// window alone).
pub(crate) fn memory_requirement_exact(na: usize, nb: usize, window: usize) -> Layout {
    memory_requirement(na, nb, window, false)
}

/// [`memory_requirement_exact`] for a caller that may hand [`mul_low_into`]
/// a prepared fixed multiplier (`bp`): the product then runs the SS pipeline
/// directly, whose budget is not the dispatcher's on every target.
pub(crate) fn memory_requirement_exact_prepared(na: usize, nb: usize, window: usize) -> Layout {
    memory_requirement(na, nb, window, true)
}

fn memory_requirement(na: usize, nb: usize, window: usize, prepared: bool) -> Layout {
    debug_assert!(na >= 1 && nb >= 1 && window >= 1 && window <= na + nb);
    // The budget mirrors [`route`] tier for tier: the executed path and the
    // priced budget must stay in lockstep.
    let (a, b) = (na.min(window), nb.min(window));
    match route(window, na, nb, prepared) {
        LowRoute::Full => {
            // Full product of the (window-trimmed) operands, low words kept:
            // the dispatcher's route, or the SS pipeline directly against the
            // prepared operand — which exists only where `ss::packs` admits
            // one, so its budget is covered only there.
            let mut scratch = mul::memory_requirement_exact(a + b, a.min(b));
            if prepared && mul::ss::packs(b) {
                scratch = memory::max_layout(scratch, mul::ss::memory_requirement_prepared(a, b));
            }
            memory::add_layout(memory::array_layout::<Word>(a + b), scratch)
        }
        LowRoute::DivideConquer => {
            // One full product of the low parts (its buffer is fully consumed
            // before the cross terms reuse the region), then the two cross
            // low products over one shared output buffer — the phases sum,
            // the cross products take the max of their live sets.
            let n1 = split_len(window);
            let n2 = window - n1;
            let (x0, y0) = (a.min(n2), b.min(n2));
            let (x1, y1) = (a - x0, b - y0);
            let own = memory::add_layout(
                memory::array_layout::<Word>(x0 + y0),
                mul::memory_requirement_exact(x0 + y0, x0.min(y0)),
            );
            // The cross windows trim to their operands; an empty high side
            // leaves no cross product at all.
            let cross1 = if x1 == 0 {
                memory::zero_layout()
            } else {
                memory_requirement_exact(x1, y0.min(n1), n1.min(x1 + y0.min(n1)))
            };
            let cross2 = if y1 == 0 {
                memory::zero_layout()
            } else {
                memory_requirement_exact(x0.min(n1), y1, n1.min(x0.min(n1) + y1))
            };
            memory::max_layout(
                own,
                memory::add_layout(
                    memory::array_layout::<Word>(n1),
                    memory::max_layout(cross1, cross2),
                ),
            )
        }
        LowRoute::Sweep => {
            // The sweep needs no scratch.
            memory::zero_layout()
        }
    }
}

/// Windowed column sweep for the low part: accumulate into `t` (`window`
/// words, filled with zeros on entry) every product term that reaches the
/// window, keeping only the low word of the terms sitting on the boundary
/// column. Returns whether any product content lies at or above the window.
///
/// Products below the window never influence the kept columns, so the sweep
/// is exact; the savings come from the terms it skips (the triangle above the
/// window's anti-diagonal). Unlike the high-part sweep, the two multiplier
/// words of a double-word pair have boundary columns one apart, so the pair
/// kernel of [`mul_high_basecase`](super::mul::mul_high_basecase) does not
/// transfer directly; at base-case sizes the loop overhead is dominated by
/// the skipped work either way.
fn mul_low_basecase(t: &mut [Word], ap: &[Word], bp: &[Word]) -> bool {
    let window = t.len();
    let (na, nb) = (ap.len(), bp.len());
    debug_assert!(window >= 1 && window <= na + nb);

    let mut sticky = false;
    for (j, &m) in bp.iter().enumerate() {
        if m == 0 || j >= window {
            // A zero multiplier contributes nothing; every term of a
            // multiplier at or beyond the window lies above it.
            continue;
        }
        // Full double-word terms: a_i·m lands at columns i+j and i+j+1, both
        // below the window while i <= window - 2 - j.
        let boundary = window - 1 - j;
        let len = boundary.min(na);
        if len > 0 {
            let carry = mul::add_mul_word_same_len_in_place(&mut t[j..j + len], m, &ap[..len]);
            // The chain carry is the content of column j + len (< window); its
            // own carry-out, if any, is dropped content at the window edge.
            sticky |= add::add_word_in_place(&mut t[j + len..], carry);
        }
        // The boundary term a_{boundary}·m straddles the window: only its low
        // word (the last window column) is kept.
        if boundary < na {
            let (lo, hi) = split_dword((ap[boundary] as DoubleWord) * (m as DoubleWord));
            let carry = add::add_word_in_place(&mut t[window - 1..], lo);
            sticky |= hi != 0 || carry;
        }
    }
    // Terms beyond the boundary (i >= window - j) lie entirely above the
    // window. The dropped regions nest over j, so checking the largest
    // multiplier index with a nonzero word covers them all.
    if let Some(j_max) = bp.iter().rposition(|&w| w != 0) {
        let from = window.saturating_sub(j_max);
        if from < na {
            sticky |= ap[from..].iter().any(|&w| w != 0);
        }
    }
    sticky
}

/// Length of the small high part the divide-and-conquer split cuts off a
/// `window`-word low product. The split fraction follows the product engine
/// the low part (of `(1 − a)·window` words) dispatches to: the modeled cost
/// ratio of the split against a plain full product is
/// `k(a) = (1−a)^e / (1 − 2·a^e)` over that engine's exponent `e`, minimized
/// near `a ≈ 0.31` for the Karatsuba band and `a ≈ 0.22` for the Toom bands
/// (the lower the exponent, the closer `k` creeps to 1 — past the transform
/// tier no split pays at all).
fn split_len(window: usize) -> usize {
    if window <= mul::threshold::karatsuba() * 36 / 25 {
        // The low part stays in the Karatsuba band.
        window * 11 / 36
    } else {
        // The low part dispatches to the Toom-3/Toom-4 ladder.
        window * 9 / 40
    }
}

/// Divide-and-conquer low product for windows above the sweep's band: split
/// both operands into a big low part of `n2 = window − n1` words and a small
/// high part of `n1` words (`n1 ≤ window/2`, see [`split_len`]). With
/// `x = x1·B^n2 + x0` and `y = y1·B^n2 + y0`:
///
/// * `x1·y1` starts at column `2·n2 ≥ window` — entirely above the window,
///   dropped for the price of a sticky check;
/// * `x0·y0` covers the window's low `n2` words outright and its words
///   `[n2, window)` feed the window's top segment;
/// * the cross terms `x1·y0` and `x0·y1` are `(n1, n2)`-shaped, but only their
///   low `n1` words reach the window's columns `n2..window` — and those words
///   involve only the other operand's low `n1` words, so each cross term is a
///   recursive `n1`-window low product (everything the truncated sides add
///   lands above the window and only feeds the sticky flag).
///
/// Every dropped region nests below the window's top, so the returned flag is
/// exact like the sweep's. The shape pays while the full product's engine is
/// superlinear (the model above); the caller dispatches by window length.
///
/// `t` must be filled with zeros on entry; `ap`/`bp` must be trimmed to at
/// most `t.len()` words.
fn mul_low_divide_conquer(t: &mut [Word], ap: &[Word], bp: &[Word], memory: &mut Memory) -> bool {
    let window = t.len();
    let n1 = split_len(window);
    let n2 = window - n1;
    debug_assert!(n1 >= 1 && n2 >= n1);
    debug_assert!(ap.len() <= window && bp.len() <= window);
    debug_assert!(t.iter().all(|&w| w == 0));

    let (xa, yb) = (ap.len(), bp.len());
    let x1 = &ap[xa.min(n2)..];
    let y1 = &bp[yb.min(n2)..];
    let x0 = &ap[..xa.min(n2)];
    let y0 = &bp[..yb.min(n2)];

    // One full product of the low parts: its low n2 words are the window's
    // low n2 words, its words [n2, window) (when the operands reach that far)
    // are the window's top segment, and its words beyond the window are
    // sticky-only. All of it is consumed before the cross terms reuse the
    // region.
    let (c, mut sub) = memory.allocate_slice_fill::<Word>(x0.len() + y0.len(), 0);
    mul::multiply(c, x0, y0, &mut sub);
    let low = n2.min(c.len());
    t[..low].copy_from_slice(&c[..low]);
    let segment = n2..window.min(c.len());
    if !segment.is_empty() {
        t[segment.clone()].copy_from_slice(&c[segment]);
    }
    let mut sticky = if c.len() > window {
        c[window..].iter().any(|&w| w != 0)
    } else {
        false
    };

    // The cross products share one n1-word output buffer (the first is fully
    // consumed, zeroed, and handed to the second). Each window trims to its
    // operands — a window covering the whole cross product costs no recursion
    // at all.
    let (u, mut sub2) = sub.allocate_slice_fill::<Word>(n1, 0);
    if !x1.is_empty() {
        let yc = &bp[..yb.min(n1)];
        let w1 = n1.min(x1.len() + yc.len());
        sticky |= mul_low_into(&mut u[..w1], x1, yc, None, &mut sub2);
        // The truncated side's words at or beyond n1 reach only above the
        // window (any product term with the other side's word index summing
        // past n1 lands there).
        if yb > n1 && x1.iter().any(|&w| w != 0) && bp[n1..yb.min(n2)].iter().any(|&w| w != 0) {
            sticky = true;
        }
        sticky |= add::add_in_place(&mut t[n2..], u);
    }
    if !y1.is_empty() {
        u.fill(0);
        let xc = &ap[..xa.min(n1)];
        let w2 = n1.min(xc.len() + y1.len());
        sticky |= mul_low_into(&mut u[..w2], xc, y1, None, &mut sub2);
        if xa > n1 && y1.iter().any(|&w| w != 0) && ap[n1..xa.min(n2)].iter().any(|&w| w != 0) {
            sticky = true;
        }
        sticky |= add::add_in_place(&mut t[n2..], u);
    }
    sticky
}

/// The kernel selected for a low product of `na`/`nb` words returning
/// `window` words (after the caller handled windows covering the entire
/// product).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum LowRoute {
    /// The windowed column sweep (no scratch).
    Sweep,
    /// The divide-and-conquer split: only while both operands reach above the
    /// split point (otherwise it drops nothing and only adds overhead), and
    /// never for a prepared operand (no split may re-slice a pre-transformed
    /// side).
    DivideConquer,
    /// The full product of the trimmed operands, low words kept.
    Full,
}

#[inline]
fn route(window: usize, na: usize, nb: usize, prepared: bool) -> LowRoute {
    if window >= na + nb || window > threshold::simple() {
        return LowRoute::Full;
    }
    if window <= threshold::divide_conquer() {
        return LowRoute::Sweep;
    }
    let n2 = window - split_len(window);
    if !prepared && na.min(nb) > n2 {
        LowRoute::DivideConquer
    } else {
        LowRoute::Full
    }
}

/// Full product of the window-trimmed operands, low words kept — the tier
/// above the divide-and-conquer band, where the dispatch reaches the transform
/// tier and no split pays. A pre-transformed operand (a fixed multiplier of a
/// block reduction) replaces the per-call transform of its side.
fn mul_low_full_product(
    t: &mut [Word],
    ap: &[Word],
    bp: &[Word],
    prepared: Option<&PreparedOperand<'_>>,
    memory: &mut Memory,
) -> bool {
    debug_assert!(t.len() <= ap.len() + bp.len());
    debug_assert!(ap.len() <= t.len() && bp.len() <= t.len());
    debug_assert!(t.iter().all(|&w| w == 0));
    let (na, nb) = (ap.len(), bp.len());
    let (c, mut sub) = memory.allocate_slice_fill::<Word>(na + nb, 0);
    match prepared {
        Some(p) if p.b_len() == nb && p.a_len() == na => {
            debug_assert!(t.iter().all(|&w| w == 0));
            debug_assert_zero!(mul::ss::add_signed_mul_with_prepared(c, Positive, ap, p, &mut sub));
        }
        _ => mul::multiply(c, ap, bp, &mut sub),
    }
    t.copy_from_slice(&c[..t.len()]);
    c[t.len()..].iter().any(|&w| w != 0)
}

/// Accumulate the exact low `t.len()` words of `ap * bp` into `t`, returning
/// whether any product content lies at or above the window (i.e. whether
/// `ap * bp >= 2^(WORD_BITS * t.len())`).
///
/// `t` must be filled with zeros on entry — the kernel accumulates into it.
/// Unlike the high-part kernel, the value is exact: every dropped term lies
/// strictly above the window and can only be reported through the returned
/// flag.
pub(crate) fn mul_low_into(
    t: &mut [Word],
    ap: &[Word],
    bp: &[Word],
    prepared: Option<&PreparedOperand<'_>>,
    memory: &mut Memory,
) -> bool {
    let window = t.len();
    let (na, nb) = (ap.len(), bp.len());
    debug_assert!(window >= 1 && na >= 1 && nb >= 1 && window <= na + nb);
    debug_assert!(t.iter().all(|&w| w == 0));

    if window >= na + nb {
        // The window covers the entire product.
        mul::multiply(t, ap, bp, memory);
        debug_assert_eq!(window, na + nb);
        return false;
    }

    // Terms from operand words at or beyond the window land strictly above it;
    // trimming them here keeps every split below balanced. The trimmed parts
    // are dropped content.
    let mut sticky = false;
    let nonzero = |words: &[Word]| words.iter().any(|&w| w != 0);
    if na > window && nonzero(&ap[window..]) && nonzero(bp) {
        sticky = true;
    }
    if nb > window && nonzero(&bp[window..]) && nonzero(ap) {
        sticky = true;
    }
    let ap = &ap[..na.min(window)];
    let bp = &bp[..nb.min(window)];

    match route(window, ap.len(), bp.len(), prepared.is_some()) {
        LowRoute::Sweep => sticky | mul_low_basecase(t, ap, bp),
        LowRoute::DivideConquer => sticky | mul_low_divide_conquer(t, ap, bp, memory),
        LowRoute::Full => sticky | mul_low_full_product(t, ap, bp, prepared, memory),
    }
}

/// Small×small fast path: both operands fit in a double word, so the exact
/// product fits in four words and the window and the sticky flag are read off
/// it exactly. The caller has already handled the zero operands and windows
/// covering the entire product.
fn mul_low_dword(da: DoubleWord, db: DoubleWord, out_words: usize) -> (UBig, bool) {
    debug_assert!(da != 0 && db != 0 && out_words >= 1);
    let fits_word = |d: DoubleWord| d <= Word::MAX as DoubleWord;
    let (wa, wb) = (1 + !fits_word(da) as usize, 1 + !fits_word(db) as usize);
    debug_assert!(out_words < wa + wb);

    // Exact product as four little-endian words: the window is the LOW part,
    // everything above it is dropped content.
    let (lo, hi) = math::mul_add_carry_dword(da, db, 0);
    let (lo0, lo1) = split_dword(lo);
    let (hi0, hi1) = split_dword(hi);
    let words = [lo0, lo1, hi0, hi1];

    let sticky = words[out_words..].iter().any(|&w| w != 0);
    let window = &words[..out_words];
    let window_len = locate_top_word_plus_one(window);
    (UBig::from_words(&window[..window_len]), sticky)
}

/// Word-level core of [`mul_low`]. Both slices are normalized (no trailing
/// zero words): small operands by construction, large ones by the `Repr`
/// invariant. The caller has already handled the zero operands, the empty
/// window and windows covering the entire product.
fn mul_low_words(aw: &[Word], bw: &[Word], out_words: usize) -> (UBig, bool) {
    let (wa, wb) = (aw.len(), bw.len());
    debug_assert_eq!(wa, locate_top_word_plus_one(aw));
    debug_assert_eq!(wb, locate_top_word_plus_one(bw));
    debug_assert!(out_words >= 1 && out_words < wa + wb);

    let mut buffer = Buffer::allocate(out_words);
    buffer.push_zeros(out_words);
    let mut allocation = MemoryAllocation::new(memory_requirement_exact(wa, wb, out_words));
    let sticky = mul_low_into(&mut buffer, aw, bw, None, &mut allocation.memory());

    (UBig(Repr::from_buffer(buffer)), sticky)
}

/// Compute the low `out_words` words of the product `a * b`, exactly, together
/// with a flag reporting whether any product content lies above the window
/// (i.e. whether `a * b >= 2^(WORD_BITS * out_words)`).
///
/// Unlike [`mul_high`](crate::high::mul_high) there is no error bound: dropped
/// product terms never influence the kept columns, so the returned value is
/// `(a * b) mod 2^(WORD_BITS * out_words)` precisely. Windows covering the
/// entire product return it exactly with a `false` flag.
///
/// This is the kernel behind the constant-divisor block reduction, where only
/// the low words of the quotient estimate's product are consumed.
///
/// # Examples
///
/// ```
/// use dashu_int::{high, UBig, Word};
/// use core::str::FromStr;
///
/// let a = UBig::from_str_radix("fffffffffffffffffffffffffffffffeffffffffffffffff", 16).unwrap();
/// let b = UBig::from_str_radix("100020003000400050006000700080009000a000b000c000d", 16).unwrap();
///
/// let (v, sticky) = high::mul_low(&a, &b, 2);
/// let full = &a * &b;
/// let mask = (UBig::ONE << (2 * Word::BITS as usize)) - 1u32;
///
/// // v is exactly the low window of the product ...
/// assert_eq!(v, &full & &mask);
/// // ... and sticky reports whether anything lies above it.
/// assert_eq!(sticky, &full > &mask);
/// ```
#[must_use]
pub fn mul_low(a: &UBig, b: &UBig, out_words: usize) -> (UBig, bool) {
    let (wa, wb) = (a.repr().len(), b.repr().len());

    if wa == 0 || wb == 0 {
        // A zero operand: the product and every window of it are zero.
        return (UBig::ZERO, false);
    }
    if out_words >= wa + wb {
        // The window covers the entire product.
        return (a * b, false);
    }
    if out_words == 0 {
        // An empty window: everything above it is dropped.
        return (UBig::ZERO, true);
    }

    // Dispatch on the representations like the other kernels: small (inline)
    // operands get an exact double-word product, mixed and large operands run
    // on the word slices.
    match (a.repr(), b.repr()) {
        (RefSmall(da), RefSmall(db)) => mul_low_dword(da, db, out_words),
        (RefSmall(da), RefLarge(bw)) => {
            let (lo, hi) = crate::primitive::split_dword(da);
            let aw = [lo, hi];
            mul_low_words(&aw[..1 + (hi != 0) as usize], bw, out_words)
        }
        (RefLarge(aw), RefSmall(db)) => {
            let (lo, hi) = crate::primitive::split_dword(db);
            let bw = [lo, hi];
            mul_low_words(aw, &bw[..1 + (hi != 0) as usize], out_words)
        }
        (RefLarge(aw), RefLarge(bw)) => mul_low_words(aw, bw, out_words),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        memory::{self, MemoryAllocation},
        primitive::WORD_BITS_USIZE,
        test_utils::pattern_words,
    };
    use alloc::vec;

    /// Two fixed operand-shape pairs (mirroring the high kernel's cases).
    const CASES: [(u64, u64); 2] = [
        (0x0123_4567_89ab_cdef, 0xfedc_ba98_7654_3211),
        (0x1357_9bdf_2468_ace1, 0x0f0f_0f0f_0f0f_0f0f),
    ];

    /// Check the full public contract against a schoolbook full product.
    fn check_case(a: &[Word], b: &[Word], n: usize) {
        let n = n.min(a.len() + b.len());
        let (a_u, b_u) = (UBig::from_words(a), UBig::from_words(b));
        let (v, sticky) = mul_low(&a_u, &b_u, n);
        let full = &a_u * &b_u;
        let mask = (UBig::ONE << (WORD_BITS_USIZE * n)) - 1u32;

        assert_eq!(v, &full & &mask, "window value at n={n}");
        assert_eq!(sticky, full > mask, "sticky mismatch at n={n}");
    }

    #[test]
    fn test_mul_low_sweep_range() {
        // The schoolbook oracle is quadratic, so the upper half of the sweep's
        // (wide) band is sampled.
        for n in 1..=64usize {
            for &(ta, tb) in &CASES {
                let a = pattern_words(n, ta);
                let b = pattern_words(n, tb);
                check_case(&a, &b, n);
                check_case(&a, &b, n / 2 + 1);
            }
        }
        // The sweep's upper edge is the smaller of the two thresholds (on the
        // transform tier's targets the full product takes over first).
        let top = THRESHOLD_DIVIDE_CONQUER_DEFAULT.min(THRESHOLD_SIMPLE_DEFAULT);
        let mut sampled = alloc::vec::Vec::new();
        sampled.extend([
            80usize, 96, 128, 192, 256, 320, 384, 512, 640, 768, 840, 880, 920, 960,
        ]);
        sampled.retain(|&n| n <= top);
        sampled.push(top);
        for &n in &sampled {
            for &(ta, tb) in &CASES {
                let a = pattern_words(n, ta);
                let b = pattern_words(n, tb);
                check_case(&a, &b, n);
                check_case(&a, &b, n / 2 + 1);
            }
        }
    }

    /// Check the divide-and-conquer kernel directly against a schoolbook full
    /// product. The kernel runs whatever the dispatch's routing does — on the
    /// transform tier's targets its band is empty, but the kernel must stay
    /// correct for the thresholds' environment overrides.
    fn check_dc_case(a: &[Word], b: &[Word], n: usize) {
        let n = n.min(a.len() + b.len());
        // The kernel receives window-trimmed operands (the dispatch trims).
        let a = &a[..a.len().min(n)];
        let b = &b[..b.len().min(n)];
        let (a_u, b_u) = (UBig::from_words(a), UBig::from_words(b));
        let full = &a_u * &b_u;
        let mask = (UBig::ONE << (WORD_BITS_USIZE * n)) - 1u32;

        let mut buffer = Buffer::allocate(n);
        buffer.push_zeros(n);
        let mut allocation = MemoryAllocation::new(memory::add_layout(
            memory::array_layout::<Word>(4 * n),
            mul::memory_requirement_up_to_operand_len(n),
        ));
        let sticky = mul_low_divide_conquer(&mut buffer, a, b, &mut allocation.memory());
        assert_eq!(UBig(Repr::from_buffer(buffer)), &full & &mask, "dc window value at n={n}");
        assert_eq!(sticky, full > mask, "dc sticky mismatch at n={n}");
    }

    #[test]
    fn test_mul_low_divide_conquer_range() {
        // The split kernel directly, across its modeled band and past it (the
        // schoolbook oracle is quadratic, so the upper half is sampled).
        for &n in &[
            100usize, 128, 160, 192, 256, 320, 384, 512, 640, 768, 1024, 1500, 2300,
        ] {
            for &(ta, tb) in &CASES {
                let a = pattern_words(n, ta);
                let b = pattern_words(n, tb);
                check_dc_case(&a, &b, n);
                check_dc_case(&a, &b, n / 2 + 1);
            }
        }
        // The band's edges through the public API, where the dispatch routes
        // them (threshold-relative, so the sampling follows the constants).
        let dc = THRESHOLD_DIVIDE_CONQUER_DEFAULT;
        let simple = THRESHOLD_SIMPLE_DEFAULT;
        for &n in &[dc.saturating_add(1), simple] {
            if n > simple {
                // An empty band (the transform tier's targets): the public
                // windows are covered by the other range tests.
                continue;
            }
            for &(ta, tb) in &CASES {
                let a = pattern_words(n, ta);
                let b = pattern_words(n, tb);
                check_case(&a, &b, n);
                check_case(&a, &b, n / 2 + 1);
            }
        }
    }

    #[test]
    #[cfg(not(all(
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
    )))]
    fn test_mul_low_route_selection() {
        let dc = THRESHOLD_DIVIDE_CONQUER_DEFAULT;
        let simple = THRESHOLD_SIMPLE_DEFAULT;
        // Below the split threshold: the sweep, whatever the shape.
        assert_eq!(route(dc, dc, dc, false), LowRoute::Sweep);
        assert_eq!(route(1, 1, 1, false), LowRoute::Sweep);
        assert_eq!(route(dc - 1, dc / 2, dc / 2, false), LowRoute::Sweep);
        // From the threshold up, balanced shapes split — but a prepared
        // operand keeps the full product (no split may re-slice it).
        assert_eq!(route(dc + 1, dc + 1, dc + 1, false), LowRoute::DivideConquer);
        assert_eq!(route(simple, simple, simple, false), LowRoute::DivideConquer);
        assert_eq!(route(dc + 1, dc + 1, dc + 1, true), LowRoute::Full);
        // An unbalanced shape drops nothing to the split: full product.
        assert_eq!(route(simple - 1, simple - 1, dc / 2, false), LowRoute::Full);
        // Above the band, and for windows covering the entire product: the
        // full product.
        assert_eq!(route(simple + 1, simple + 1, simple + 1, false), LowRoute::Full);
        assert_eq!(route(dc, dc / 2, dc / 2, false), LowRoute::Full);
    }

    #[test]
    fn test_mul_low_windows_beyond_operands() {
        // Windows wider than each individual operand but narrower than the
        // product (the block kernel's shape).
        for n in 1..=40usize {
            for &(ta, tb) in &CASES {
                let a = pattern_words(n, ta);
                let b = pattern_words(n, tb);
                check_case(&a, &b, n + 1);
                check_case(&a, &b, 2 * n - 1);
            }
            let a = pattern_words(n + 5, 0x0dd1_f00d_5eed_1e55);
            let b = pattern_words(n, 0x0ee5_c0de_cafe_ba5e);
            check_case(&a, &b, n + 2);
            check_case(&a, &b, 2 * n + 4);
        }
    }

    #[test]
    fn test_mul_low_full_fallback_range() {
        // Windows above the split's band take the full-product fallback; the
        // narrower window shapes of the same operands re-enter the split's
        // band through the trimmed dispatch.
        let simple = THRESHOLD_SIMPLE_DEFAULT;
        for &n in &[simple + 1, simple + 2, simple * 3 / 2, simple * 2] {
            for &(ta, tb) in &CASES {
                let a = pattern_words(n, ta);
                let b = pattern_words(n, tb);
                check_case(&a, &b, n);
                check_case(&a, &b, n + 1);
                check_case(&a, &b, n / 2);
                check_case(&a, &b, 3 * n / 2);
            }
        }
    }

    #[test]
    fn test_mul_low_unbalanced() {
        for &(wa, wb) in &[(128usize, 40usize), (300, 100), (120, 120), (500, 130)] {
            let a = pattern_words(wa, 0x1234_5678_9abc_def1);
            let b = pattern_words(wb, 0x9abc_def0_1234_5679);
            for &n in &[wb, wa.min(2 * wb), wa.min(wb) / 2 + 1] {
                check_case(&a, &b, n);
                check_case(&b, &a, n);
            }
        }
    }

    #[test]
    fn test_mul_low_edge_patterns() {
        // All-ones words: maximal carry chains.
        let ones = |len: usize| vec![Word::MAX; len];
        for n in &[3usize, 12, 40, 96, 97, 130] {
            check_case(&ones(*n), &ones(*n), *n);
            check_case(&ones(*n), &ones(*n), 2 * *n - 1);
        }
        // Single high bit: sparse products with long zero runs.
        let mut sparse = vec![0 as Word; 33];
        sparse[32] = 1;
        check_case(&sparse, &sparse.clone(), 17);
        check_case(&sparse, &pattern_words(33, 0x3333_3333_3333_3335), 40);

        // Trailing zero words: nothing lies above a low enough window.
        let mut a = vec![0 as Word; 7];
        a[6] = Word::MAX;
        let mut b = vec![0 as Word; 7];
        b[6] = 3;
        // The product's content sits at columns 12..13, above the 7-word
        // window: the window value is zero and the flag reports the drop.
        let (v, sticky) = mul_low(&UBig::from_words(&a), &UBig::from_words(&b), 7);
        assert_eq!(v, UBig::ZERO);
        assert!(sticky);
        // A low enough window covers the whole product exactly.
        let (v, sticky) = mul_low(&UBig::from_words(&a), &UBig::from_words(&b), 14);
        assert_eq!(v, UBig::from_words(&a) * UBig::from_words(&b));
        assert!(!sticky);

        // Window covering the whole product, empty window, zero operands.
        let small = UBig::from_words(&[1, 2, 3]);
        let (v, sticky) = mul_low(&small, &small, 6);
        assert_eq!(v, &small * &small);
        assert!(!sticky);
        let (v, sticky) = mul_low(&small, &small, 0);
        assert_eq!(v, UBig::ZERO);
        assert!(sticky);
        let (v, sticky) = mul_low(&UBig::ZERO, &small, 2);
        assert_eq!(v, UBig::ZERO);
        assert!(!sticky);

        // Small (inline) operands: the exact double-word fast path, plus the
        // mixed small/large dispatch.
        for &(ta, tb) in &CASES {
            for len_a in 1..=2usize {
                for len_b in 1..=2usize {
                    let a = pattern_words(len_a, ta);
                    let b = pattern_words(len_b, tb);
                    for n in 1..(len_a + len_b) {
                        check_case(&a, &b, n);
                    }
                }
            }
            let small_words = pattern_words(2, ta);
            let large_words = pattern_words(10, tb);
            for n in 1..=4 {
                check_case(&small_words, &large_words, n);
                check_case(&large_words, &small_words, n);
            }
        }
    }

    #[test]
    fn test_mul_low_memory_layout_sound() {
        // Every allocation the kernels make must fit the advertised layout:
        // the split's band (nested recursions included), the unbalanced gate
        // and the full-product fallback.
        for &(na, nb) in &[
            (97usize, 97),
            (100, 40),
            (200, 200),
            (400, 130),
            (600, 3),
            (600, 600),
            (700, 700),
        ] {
            let a = pattern_words(na, 0x0f0f_0f0f_0f0f_0f0f);
            let b = pattern_words(nb, 0xf0f0_f0f0_f0f0_f0f1);
            for &window in &[na / 2, na, na + nb - 1] {
                let window = window.clamp(1, na + nb);
                eprintln!("layout shape ({na},{nb}) window {window}");
                let mut buffer = Buffer::allocate(window);
                buffer.push_zeros(window);
                let mut allocation =
                    MemoryAllocation::new(memory_requirement_exact(na, nb, window));
                let _ = mul_low_into(&mut buffer, &a, &b, None, &mut allocation.memory());
            }
        }
    }
}

#[cfg(feature = "tuning")]
pub(crate) mod tuning {
    use super::*;
    use crate::{arch::word::Word, memory, memory::MemoryAllocation, test_utils::pattern_words};

    /// Compare the three low-product kernels — the windowed sweep, the
    /// divide-and-conquer split and the full product — to find
    /// `THRESHOLD_DIVIDE_CONQUER_DEFAULT` (sweep → split) and
    /// `THRESHOLD_SIMPLE_DEFAULT` (split → full product). Run with:
    ///   cargo bench -p dashu-int --features tuning --bench tuning -- crossover_mul_low
    ///
    /// The table times the kernels directly on window-sized dense operands
    /// (the split's band is the balanced shapes; unbalanced ones route to the
    /// full product through the dispatch's gate) and checks that all three
    /// agree. The usual `tuning`-build caveat applies: every dispatch reads
    /// its thresholds from the environment, so confirm a decision end to end.
    #[cfg(feature = "std")]
    #[allow(clippy::let_underscore_must_use)]
    fn crossover_mul_low() {
        use std::time::Instant;

        let sizes: &[usize] = &[
            64, 96, 128, 192, 256, 320, 384, 512, 640, 768, 840, 880, 920, 960, 1000, 1100, 1200,
            1500, 1800, 2200, 2400, 2600, 3200,
        ];
        println!(
            "{:>8} {:>12} {:>12} {:>12} {:>9} {:>9}",
            "words", "sweep(µs)", "dc(µs)", "full(µs)", "dc/sweep", "dc/full"
        );
        println!("{}", "-".repeat(74));

        for &n in sizes {
            let a = pattern_words(n, 0x51ed_51ed_51ed_51ed);
            let b = pattern_words(n, 0x270d_270d_270d_270f);
            // The kernels run directly, outside their dispatch bands: a
            // generous region covers every tier's allocations.
            let mut allocation = MemoryAllocation::new(memory::add_layout(
                memory::array_layout::<Word>(4 * n),
                mul::memory_requirement_up_to_operand_len(n),
            ));

            let time = |run: &mut dyn FnMut(&mut [Word])| -> f64 {
                // Best of three batches (a core that just picked up work runs
                // below its sustained clock; see crossover_redc_mul_low).
                let iters = (100_000 / n).max(4);
                let mut best = f64::MAX;
                for _ in 0..3 {
                    let mut t = vec![0 as Word; n];
                    run(&mut t);
                    let start = Instant::now();
                    for _ in 0..iters {
                        let mut t = vec![0 as Word; n];
                        run(&mut t);
                    }
                    best = best.min(start.elapsed().as_secs_f64() / iters as f64 * 1e6);
                }
                best
            };

            // All three must agree on the value and the flag.
            {
                let mut t_sweep = vec![0 as Word; n];
                let sticky_sweep = mul_low_basecase(&mut t_sweep, &a, &b);
                let mut t_dc = vec![0 as Word; n];
                let sticky_dc = mul_low_divide_conquer(&mut t_dc, &a, &b, &mut allocation.memory());
                let mut t_full = vec![0 as Word; n];
                let sticky_full =
                    mul_low_full_product(&mut t_full, &a, &b, None, &mut allocation.memory());
                assert_eq!(t_sweep, t_dc, "sweep != dc at {n} words");
                assert_eq!(t_sweep, t_full, "sweep != full at {n} words");
                assert_eq!(sticky_sweep, sticky_dc, "sweep != dc sticky at {n} words");
                assert_eq!(sticky_sweep, sticky_full, "sweep != full sticky at {n} words");
            }

            let t_sweep = time(&mut |t: &mut [Word]| {
                let _ = mul_low_basecase(t, &a, &b);
            });
            let t_dc = time(&mut |t: &mut [Word]| {
                let _ = mul_low_divide_conquer(t, &a, &b, &mut allocation.memory());
            });
            let t_full = time(&mut |t: &mut [Word]| {
                let _ = mul_low_full_product(t, &a, &b, None, &mut allocation.memory());
            });
            println!(
                "{n:>8} {:>12.2} {:>12.2} {:>12.2} {:>9.2} {:>9.2}",
                t_sweep,
                t_dc,
                t_full,
                t_dc / t_sweep,
                t_dc / t_full
            );
        }
    }

    pub(crate) fn run(name: &str) -> Result<(), String> {
        match name {
            "crossover_mul_low" => crossover_mul_low(),
            _ => return Err(format!("{name} is unavailable on this target or feature set")),
        }
        Ok(())
    }
}
