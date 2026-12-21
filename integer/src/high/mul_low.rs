//! Low-part multiplication kernel — the exact low words of a product.
//!
//! Below the base-case threshold the kernel sweeps the product's triangle
//! (every term reaching the window), at about half the cost of a full
//! schoolbook multiplication; above it the sweeping quadratic falls behind the
//! subquadratic full multiplication dispatch, and the kernel computes the
//! full product of the window-trimmed operands and keeps the low words
//! instead. (The transform band could reach half price through truncated
//! transforms; that remains future work — see issue #157.)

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
/// directly; above it, the full product of the trimmed operands wins (its
/// dispatch is subquadratic in the window, while the sweep costs a fixed
/// quarter of the trimmed square).
const THRESHOLD_SIMPLE_DEFAULT: usize = 256;
const_assert!(THRESHOLD_SIMPLE_DEFAULT >= MIN_THRESHOLD_SIMPLE);

/// Smallest usable value of the base-case threshold (used to clamp tuning).
const MIN_THRESHOLD_SIMPLE: usize = 4;

/// Environment-variable override for the base-case threshold.
///
/// When the `tuning` feature is active the user may set
/// `DASHU_THRESHOLD_MUL_LOW_SIMPLE` to override the compile-time default.
/// Values below [`MIN_THRESHOLD_SIMPLE`] are clamped to that constant.
mod threshold {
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
    if window >= na + nb || window > threshold::simple() {
        // Full product of the (window-trimmed) operands, low words kept:
        // the dispatcher's route, or the SS pipeline directly against the
        // prepared operand — which exists only where `ss::packs` admits
        // one, so its budget is covered only there.
        let (a, b) = (na.min(window), nb.min(window));
        let mut scratch = mul::memory_requirement_exact(a + b, a.min(b));
        if prepared && mul::ss::packs(b) {
            scratch = memory::max_layout(scratch, mul::ss::memory_requirement_prepared(a, b));
        }
        memory::add_layout(memory::array_layout::<Word>(a + b), scratch)
    } else {
        // The sweep needs no scratch.
        memory::zero_layout()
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
    let (na, nb) = (ap.len(), bp.len());

    if window <= threshold::simple() {
        return sticky | mul_low_basecase(t, ap, bp);
    }

    // Above the sweep's band the subquadratic full multiplication of the
    // trimmed operands beats both the quadratic sweep and any recursion over
    // it; compute it and keep the low words. A pre-transformed operand (a
    // fixed multiplier of a block reduction) replaces the per-call transform
    // of its side.
    let (c, mut sub) = memory.allocate_slice_fill::<Word>(na + nb, 0);
    match prepared {
        Some(p) if p.b_len() == nb && p.a_len() == na => {
            debug_assert!(t.iter().all(|&w| w == 0));
            debug_assert_zero!(mul::ss::add_signed_mul_with_prepared(c, Positive, ap, p, &mut sub));
        }
        _ => mul::multiply(c, ap, bp, &mut sub),
    }
    t.copy_from_slice(&c[..window]);
    sticky | c[window..].iter().any(|&w| w != 0)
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
    use crate::{memory::MemoryAllocation, primitive::WORD_BITS_USIZE, test_utils::pattern_words};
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
    fn test_mul_low_basecase_range() {
        for n in 1..=THRESHOLD_SIMPLE_DEFAULT {
            for &(ta, tb) in &CASES {
                let a = pattern_words(n, ta);
                let b = pattern_words(n, tb);
                check_case(&a, &b, n);
                check_case(&a, &b, n / 2 + 1);
            }
        }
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
        // Windows above the sweep's band take the full-product fallback.
        for &n in &[97usize, 100, 120, 160, 200, 260, 300, 385, 400] {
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
        // Every allocation the kernels make must fit the advertised layout.
        for &(na, nb) in &[(97usize, 97), (100, 40), (200, 200), (400, 130), (600, 3)] {
            let a = pattern_words(na, 0x0f0f_0f0f_0f0f_0f0f);
            let b = pattern_words(nb, 0xf0f0_f0f0_f0f0_f0f1);
            for &window in &[na / 2, na, na + nb - 1] {
                let window = window.clamp(1, na + nb);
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
    use crate::{arch::word::Word, memory::MemoryAllocation};

    /// Same fixed dense pattern as the test helper: word `i` is
    /// `(i+1)*step + i`, with a nonzero top word.
    fn pattern_words(len: usize, step: u64) -> Vec<Word> {
        (0..len)
            .map(|i| {
                let w = (i as u64 + 1).wrapping_mul(step).wrapping_add(i as u64) as Word;
                if i + 1 == len && w == 0 {
                    1
                } else {
                    w
                }
            })
            .collect()
    }

    /// Compare the windowed sweep against the full-product fallback to find
    /// `THRESHOLD_SIMPLE_DEFAULT`. Run with:
    ///   cargo bench -p dashu-int --features tuning --bench tuning -- crossover_mul_low
    #[cfg(feature = "std")]
    #[allow(clippy::let_underscore_must_use)]
    fn crossover_mul_low() {
        use std::time::Instant;

        let sizes: &[usize] = &[64, 96, 128, 192, 256, 384, 512, 768, 1024];
        println!("{:>8} {:>14} {:>14} {:>10}", "words", "sweep(µs)", "full(µs)", "ratio");
        println!("{}", "-".repeat(52));

        for &n in sizes {
            let a = pattern_words(n, 0x51ed_51ed_51ed_51ed);
            let b = pattern_words(n, 0x270d_270d_270d_270f);
            let warmup = 5;
            let iters = 200;

            let time = |sweep: bool| {
                let mut best = f64::MAX;
                let mut allocation = MemoryAllocation::new(memory_requirement_exact(n, n, n));
                for _ in 0..warmup {
                    let mut t = vec![0 as Word; n];
                    if sweep {
                        let _ = mul_low_basecase(&mut t, &a, &b);
                    } else {
                        let _ = mul_low_into(&mut t, &a, &b, None, &mut allocation.memory());
                    }
                }
                for _ in 0..iters {
                    let mut t = vec![0 as Word; n];
                    let start = Instant::now();
                    if sweep {
                        let _ = mul_low_basecase(&mut t, &a, &b);
                    } else {
                        let _ = mul_low_into(&mut t, &a, &b, None, &mut allocation.memory());
                    }
                    best = best.min(start.elapsed().as_secs_f64() * 1e6);
                }
                best
            };

            let t_sweep = time(true);
            let t_fallback = time(false);
            println!(
                "{:>8} {:>14.2} {:>14.2} {:>9.2}x",
                n,
                t_sweep,
                t_fallback,
                t_fallback / t_sweep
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
