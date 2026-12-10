//! Low-part squaring kernel — the exact low words of a square.
//!
//! Squaring mirror of [`mul_low`](crate::high::mul_low()): the low window of a
//! square depends only on the low window of the operand
//! (`low_W(a²) = (a mod B^W)² mod B^W`), so the value is exact and the flag
//! merely reports whether any content lies above the window.
//!
//! Unlike [`mul_low`](crate::high::mul_low()) there is no windowed sweep band:
//! squaring already exploits its symmetric triangle recursively at every
//! level (Karatsuba/Toom/NTT square cheaper than the equivalent multiply),
//! and a quarter-square windowed sweep measured break-even at best against
//! the dispatching [`sqr`](sqr::sqr) — the per-pair accumulation cost eats
//! exactly the term savings that give `mul_low` its sweep win. The kernel
//! therefore computes the full square of the window-trimmed operand and keeps
//! the low words; its value is the exact-window API (no `2·window`-word
//! product materialized by the caller, sticky flag included).

use crate::{
    arch::word::{DoubleWord, Word},
    buffer::Buffer,
    memory::{self, Memory, MemoryAllocation},
    primitive::{locate_top_word_plus_one, split_dword},
    repr::{
        Repr,
        TypedReprRef::{RefLarge, RefSmall},
    },
    sqr,
    ubig::UBig,
};
use alloc::alloc::Layout;

/// Temporary memory required by [`sqr_low`] for an operand of `na` words and a
/// window of `window` words.
pub(crate) fn memory_requirement_exact(na: usize, window: usize) -> Layout {
    debug_assert!(na >= 1 && window >= 1 && window <= 2 * na);
    let a = na.min(window);
    memory::add_layout(memory::array_layout::<Word>(2 * a), sqr::memory_requirement_exact(a))
}

/// Accumulate the exact low `t.len()` words of `a * a` into `t`, returning
/// whether any square content lies at or above the window (i.e. whether
/// `a * a >= 2^(WORD_BITS * t.len())`).
///
/// `t` must be filled with zeros on entry (the full-coverage path accumulates
/// through [`sqr::sqr`], exactly like the windowed one). The value is exact:
/// every dropped term lies strictly above the window and can only be
/// reported through the returned flag.
pub(crate) fn sqr_low_into(t: &mut [Word], a: &[Word], memory: &mut Memory) -> bool {
    let window = t.len();
    let na = a.len();
    debug_assert!(window >= 1 && na >= 1 && window <= 2 * na);

    if window >= 2 * na {
        // The window covers the entire square.
        if na == 1 {
            // `sqr::sqr` requires at least two words; square natively.
            let sq = (a[0] as DoubleWord) * (a[0] as DoubleWord);
            let (lo, hi) = split_dword(sq);
            t[0] = lo;
            t[1] = hi;
            return false;
        }
        sqr::sqr(t, a, memory);
        debug_assert_eq!(window, 2 * na);
        return false;
    }

    // Operand words at or beyond the window only produce terms above it; the
    // trimmed part is dropped content.
    let mut sticky = false;
    if na > window && a[window..].iter().any(|&w| w != 0) {
        sticky = true;
    }
    let a = &a[..na.min(window)];
    let na = a.len();

    // Compute the full square of the trimmed operand and keep the low words.
    let (c, mut sub) = memory.allocate_slice_fill::<Word>(2 * na, 0);
    if na == 1 {
        // `sqr::sqr` requires at least two words; square natively.
        let sq = (a[0] as DoubleWord) * (a[0] as DoubleWord);
        let (lo, hi) = split_dword(sq);
        c[0] = lo;
        c[1] = hi;
    } else {
        sqr::sqr(c, a, &mut sub);
    }
    t.copy_from_slice(&c[..window]);
    sticky | c[window..].iter().any(|&w| w != 0)
}

/// Small fast path: the operand fits a double word, so the exact square fits
/// four words and the window and the sticky flag are read off it exactly. The
/// caller has already handled the zero operand and windows covering the
/// entire square.
fn sqr_low_dword(da: DoubleWord, out_words: usize) -> (UBig, bool) {
    debug_assert!(da != 0 && out_words >= 1);
    let fits_word = |d: DoubleWord| d <= Word::MAX as DoubleWord;
    let wa = 1 + !fits_word(da) as usize;
    debug_assert!(out_words < 2 * wa);

    // Exact square as four little-endian words: the window is the LOW part,
    // everything above it is dropped content.
    let (lo, hi) = crate::math::mul_add_carry_dword(da, da, 0);
    let (lo0, lo1) = split_dword(lo);
    let (hi0, hi1) = split_dword(hi);
    let words = [lo0, lo1, hi0, hi1];

    let sticky = words[out_words..].iter().any(|&w| w != 0);
    let window = &words[..out_words];
    let window_len = locate_top_word_plus_one(window);
    (UBig::from_words(&window[..window_len]), sticky)
}

/// Word-level core of [`sqr_low`]. The slice is normalized (no trailing zero
/// words): small operands by construction, large ones by the `Repr`
/// invariant. The caller has already handled the zero operand, the empty
/// window and windows covering the entire square.
fn sqr_low_words(aw: &[Word], out_words: usize) -> (UBig, bool) {
    let wa = aw.len();
    debug_assert_eq!(wa, locate_top_word_plus_one(aw));
    debug_assert!(out_words >= 1 && out_words < 2 * wa);

    let mut buffer = Buffer::allocate(out_words);
    buffer.push_zeros(out_words);
    let mut allocation = MemoryAllocation::new(memory_requirement_exact(wa, out_words));
    let sticky = sqr_low_into(&mut buffer, aw, &mut allocation.memory());

    (UBig(Repr::from_buffer(buffer)), sticky)
}

/// Compute the low `out_words` words of the square `a * a`, exactly, together
/// with a flag reporting whether any square content lies above the window
/// (i.e. whether `a * a >= 2^(WORD_BITS * out_words)`).
///
/// The squaring counterpart of [`mul_low`](crate::high::mul_low()): dropped
/// terms never influence the kept columns, so the returned value is
/// `(a * a) mod 2^(WORD_BITS * out_words)` precisely. Windows covering the
/// entire square return it exactly with a `false` flag.
///
/// # Examples
///
/// ```
/// use dashu_int::{high, UBig, Word};
/// use core::str::FromStr;
///
/// let a = UBig::from_str_radix("fffffffffffffffffffffffffffffffeffffffffffffffff", 16).unwrap();
///
/// let (v, sticky) = high::sqr_low(&a, 2);
/// let full = &a * &a;
/// let mask = (UBig::ONE << (2 * Word::BITS as usize)) - 1u32;
///
/// // v is exactly the low window of the square ...
/// assert_eq!(v, &full & &mask);
/// // ... and sticky reports whether anything lies above it.
/// assert_eq!(sticky, &full > &mask);
/// ```
#[must_use]
pub fn sqr_low(a: &UBig, out_words: usize) -> (UBig, bool) {
    let wa = a.repr().len();

    if wa == 0 {
        // A zero operand: the square and every window of it are zero.
        return (UBig::ZERO, false);
    }
    if out_words >= 2 * wa {
        // The window covers the entire square.
        return (a.sqr(), false);
    }
    if out_words == 0 {
        // An empty window: everything above it is dropped.
        return (UBig::ZERO, true);
    }

    // Dispatch on the representation like the other kernels: small (inline)
    // operands get an exact double-word square, large operands run on the
    // word slice.
    match a.repr() {
        RefSmall(da) => sqr_low_dword(da, out_words),
        RefLarge(aw) => sqr_low_words(aw, out_words),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{memory::MemoryAllocation, primitive::WORD_BITS_USIZE, test_utils::pattern_words};
    use alloc::vec;

    /// Two fixed operand patterns (mirroring the mul_low kernel's cases).
    const CASES: [u64; 2] = [0x0123_4567_89ab_cdef, 0xfedc_ba98_7654_3211];

    /// Check the full public contract against the exact square.
    fn check_case(a: &[Word], n: usize) {
        let n = n.min(2 * a.len());
        let a_u = UBig::from_words(a);
        let (v, sticky) = sqr_low(&a_u, n);
        let full = &a_u * &a_u;
        let mask = (UBig::ONE << (n * WORD_BITS_USIZE)) - 1u32;

        assert_eq!(v, &full & &mask, "window value at n={n}");
        assert_eq!(sticky, full > mask, "sticky mismatch at n={n}");
    }

    #[test]
    fn test_sqr_low_basecase_range() {
        // Sizes spanning the simple squaring, Karatsuba and Toom bands.
        for n in [1usize, 2, 3, 12, 40, 96, 97, 130, 200, 400] {
            for &seed in &CASES {
                let a = pattern_words(n, seed);
                check_case(&a, n);
                check_case(&a, n / 2 + 1);
            }
        }
    }

    #[test]
    fn test_sqr_low_windows_beyond_operand() {
        // Windows wider than the operand but narrower than the square.
        for n in 1..=40usize {
            for &seed in &CASES {
                let a = pattern_words(n, seed);
                check_case(&a, n + 1);
                check_case(&a, 2 * n - 1);
            }
            let a = pattern_words(n + 5, 0x0dd1_f00d_5eed_1e55);
            check_case(&a, n + 2);
            check_case(&a, 2 * n + 4);
        }
    }

    #[test]
    fn test_sqr_low_full_range() {
        for &n in &[97usize, 100, 120, 160, 200, 260, 300, 385, 400] {
            for &seed in &CASES {
                let a = pattern_words(n, seed);
                check_case(&a, n);
                check_case(&a, n + 1);
                check_case(&a, n / 2);
                check_case(&a, 3 * n / 2);
            }
        }
    }

    #[test]
    fn test_sqr_low_unbalanced() {
        // Long operands with small windows and long windows into longer
        // operands (the trim + dropped-content paths).
        for &(na, window) in &[(600usize, 3), (600, 128), (600, 600), (300, 600)] {
            let a = pattern_words(na, 0x1234_5678_9abc_def1);
            let window = window.min(2 * na);
            check_case(&a, window);
        }
    }

    #[test]
    fn test_sqr_low_edge_patterns() {
        // All-ones words: maximal carry chains.
        let ones = |len: usize| vec![Word::MAX; len];
        for n in &[3usize, 12, 40, 96, 97, 130] {
            check_case(&ones(*n), *n);
            check_case(&ones(*n), 2 * *n - 1);
        }
        // Single high bit: sparse squares with long zero runs.
        let mut sparse = vec![0 as Word; 33];
        sparse[32] = 1;
        check_case(&sparse, 17);
        check_case(&sparse, 40);
        check_case(&sparse, 66);

        // Trailing zero words: nothing above a low enough window; and the
        // full square exactly when the window covers it.
        let mut a = vec![0 as Word; 7];
        a[6] = Word::MAX;
        let (v, sticky) = sqr_low(&UBig::from_words(&a), 7);
        assert_eq!(v, UBig::ZERO);
        assert!(sticky);
        let (v, sticky) = sqr_low(&UBig::from_words(&a), 14);
        assert_eq!(v, &UBig::from_words(&a) * &UBig::from_words(&a));
        assert!(!sticky);

        // Window covering the whole square, empty window, zero operand.
        let small = UBig::from_words(&[1, 2, 3]);
        let (v, sticky) = sqr_low(&small, 6);
        assert_eq!(v, &small * &small);
        assert!(!sticky);
        let (v, sticky) = sqr_low(&small, 0);
        assert_eq!(v, UBig::ZERO);
        assert!(sticky);
        let (v, sticky) = sqr_low(&UBig::ZERO, 2);
        assert_eq!(v, UBig::ZERO);
        assert!(!sticky);

        // Small (inline) operands: the exact double-word fast path.
        for &seed in &CASES {
            for len_a in 1..=2usize {
                let a = pattern_words(len_a, seed);
                for n in 1..(2 * len_a) {
                    check_case(&a, n);
                }
                // A window covering the whole square is exact.
                let a_u = UBig::from_words(&a);
                let (v, sticky) = sqr_low(&a_u, 2 * len_a);
                assert_eq!(v, &a_u * &a_u);
                assert!(!sticky);
            }
        }
    }

    #[test]
    fn test_sqr_low_memory_layout_sound() {
        // Every allocation the kernel makes must fit the advertised layout.
        for &na in &[97usize, 100, 200, 400, 600] {
            let a = pattern_words(na, 0x0f0f_0f0f_0f0f_0f0f);
            for &window in &[na / 2, na, 2 * na - 1] {
                let window = window.max(1);
                let mut buffer = Buffer::allocate(window);
                buffer.push_zeros(window);
                let mut allocation = MemoryAllocation::new(memory_requirement_exact(na, window));
                let _ = sqr_low_into(&mut buffer, &a, &mut allocation.memory());
            }
        }
    }
}
