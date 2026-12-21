//! High-part multiplication kernel.

#[cfg(test)]
use crate::primitive::WORD_BITS_USIZE;
use crate::{
    add,
    arch::word::{DoubleWord, Word},
    buffer::Buffer,
    helper_macros::debug_assert_zero,
    math,
    memory::{self, Memory, MemoryAllocation},
    mul,
    mul::ss::PreparedOperand,
    primitive::{double_word, locate_top_word_plus_one, split_dword},
    repr::{
        Repr,
        TypedReprRef::{RefLarge, RefSmall},
    },
    ubig::UBig,
    Sign::Positive,
};
use alloc::alloc::Layout;
use static_assertions::const_assert;

/// If the window length is at or below this, the windowed column sweep is used directly.
///
/// The sweep beats the recursive composition up to ~96 words: below that the
/// recursion's exact high block is a full base-case multiplication, which
/// costs more than everything the sweep saves. At 96 words the block reaches
/// the Karatsuba band (k = 72) and the recursion starts winning (measured
/// 0.90x at 128 words, 0.67x at 320; see the `tuning_bench` entry `crossover_mulhigh`).
const THRESHOLD_SIMPLE_DEFAULT: usize = 96;
const_assert!(THRESHOLD_SIMPLE_DEFAULT >= MIN_THRESHOLD_SIMPLE);

/// Smallest usable value of the base-case threshold.
///
/// The recursive split needs l = n/4 >= 1 and 2*l + 2 <= n, which holds for every
/// n >= 6; the margin keeps the recursion domain comfortably above that.
/// Used to clamp runtime tuning values.
pub(super) const MIN_THRESHOLD_SIMPLE: usize = 8;

/// Environment-variable override for the base-case threshold.
///
/// When the `tuning` feature is active the user may set
/// `DASHU_THRESHOLD_MULHIGH_SIMPLE` to override the compile-time default.
/// Values below [`MIN_THRESHOLD_SIMPLE`] are clamped to that constant.
mod threshold {
    #[inline]
    pub fn simple() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_MULHIGH_SIMPLE") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(super::MIN_THRESHOLD_SIMPLE);
                }
            }
        }
        super::THRESHOLD_SIMPLE_DEFAULT
    }
}

/// Temporary memory required by [`mul_high`] for a window of `n` words.
pub(crate) fn memory_requirement_up_to(n: usize) -> Layout {
    memory_requirement(n, false)
}

/// The two budgets differ only in whether the top-level exact block may run
/// on a prepared operand; the recursion below it never does.
fn memory_requirement(n: usize, prepared: bool) -> Layout {
    // Recursion layout (l = n/4, k = n - l); the bump allocator reuses the same
    // region across the sequential scopes, so only the larger scope matters:
    //   exact high block:  2k words + mul::memory_requirement_up_to(2k, k)
    //                      (and the SS pipeline's, on a prepared operand)
    //   cross products:    (l + 3) words + memory_requirement(l, false)
    // The max is computed exactly instead of a closed formula so that tuning
    // either this threshold or the multiplication thresholds stays sound.
    if n <= threshold::simple() {
        memory::zero_layout()
    } else {
        let l = n / 4;
        let k = n - l;
        // The exact block runs the dispatcher's route, or the SS pipeline
        // directly against the prepared operand — which exists only where
        // `ss::packs` admits one, so its budget is covered only there.
        let mut block = mul::memory_requirement_up_to(2 * k, k);
        if prepared && mul::ss::packs(k) {
            block = memory::max_layout(block, mul::ss::memory_requirement_prepared(2 * k, k));
        }
        let block = memory::add_layout(memory::array_layout::<Word>(2 * k), block);
        let cross =
            memory::add_layout(memory::array_layout::<Word>(l + 3), memory_requirement(l, false));
        memory::max_layout(block, cross)
    }
}

/// Windowed column sweep: accumulate into `t` every product term that reaches
/// the accumulator. The window is the top `window` words of the `ap * bp`
/// product (`na = ap.len() >= nb = bp.len()`, `na <= window`, `window < na + nb`
/// — sub-full windows, i.e. `window < na`, are allowed), and `t` (`window + 3`
/// words) holds the product columns from two below the window up through its
/// top.
///
/// The multiplier words of `bp` are consumed two at a time by the shared
/// double-word kernel; each pair sweeps only the suffix of `ap` whose products
/// reach the accumulator, aligned at the pair's lowest kept product. Pairs
/// whose products fall entirely below the accumulator are skipped. Every
/// neglected slice is a prefix of `ap` times one multiplier pair, worth less
/// than one unit of the accumulator's bottom column; summed over all sweeps
/// the neglected value stays below `nb/2 + 2` units of the window's least
/// significant word — within the certified `window + 2` bound.
///
/// Returns whether any contribution below the window is nonzero.
pub(super) fn mul_high_basecase(t: &mut [Word], ap: &[Word], bp: &[Word], window: usize) -> bool {
    let (na, nb) = (ap.len(), bp.len());
    debug_assert!(nb <= na && na <= window && window < na + nb && t.len() == window + 3);

    // Product column held by t[2]: the window starts at column base_col, and
    // the accumulator reaches two columns further down.
    let base_col = na + nb - window;

    let mut sticky = false;

    let mut j = 0;
    let mut pairs = bp.chunks_exact(2);
    for pair in &mut pairs {
        // Products a_i·b_j reach t[0]'s column when i+j >= base_col - 2; sweep
        // from the first such i. With `na <= window` every pair's columns start
        // strictly below the boundary, so i0 stays below na and the sweep always
        // runs; it lands at t[off..off+len].
        let i0 = base_col.saturating_sub(j + 2).min(na);
        let off = (i0 + j + 2).saturating_sub(base_col);
        let len = na - i0;
        let (carry_lo, carry_hi) = mul::add_mul_dword_same_len_in_place(
            &mut t[off..off + len],
            &ap[i0..],
            pair[0],
            pair[1],
        );
        let overflow =
            add::add_dword_in_place(&mut t[off + len..], double_word(carry_lo, carry_hi));
        debug_assert_zero!(overflow);
        // The neglected prefix ap[..i0] is dropped content when it and the
        // multiplier pair are both nonzero.
        sticky |= i0 > 0 && (pair[0] != 0 || pair[1] != 0) && ap[..i0].iter().any(|&w| w != 0);
        j += 2;
    }
    // The leftover odd multiplier word (j = nb-1) sweeps the same way.
    if let &[m] = pairs.remainder() {
        let jj = nb - 1;
        let i0 = base_col.saturating_sub(jj + 2).min(na);
        let off = (i0 + jj + 2).saturating_sub(base_col);
        let len = na - i0;
        let carry = mul::add_mul_word_same_len_in_place(&mut t[off..off + len], m, &ap[i0..]);
        let overflow = add::add_word_in_place(&mut t[off + len..], carry);
        debug_assert_zero!(overflow);
        sticky |= i0 > 0 && m != 0 && ap[..i0].iter().any(|&w| w != 0);
    }

    // The two accumulator words below the window are dropped from the value;
    // any content there means the true product is strictly above the window.
    sticky |= t[0] != 0;
    sticky |= t[1] != 0;
    sticky
}

/// Accumulate the high window of `ap * bp` (both `n` words) into `t` (`n + 3`
/// words holding the product columns `n-2 ..= 2n`). Returns whether any
/// contribution below the window (columns `< n`) is nonzero.
///
/// The value accumulated into `t[2..n+2]` (the window columns `n..2n-1`) is
/// the window of the product with the error bound stated on [`mul_high`]; the
/// additions are all into `t`, so `t` need not start zeroed for the value to
/// be correct — callers use that to skip zeroing on reuse.
///
pub(crate) fn mul_high_into(
    t: &mut [Word],
    ap: &[Word],
    bp: &[Word],
    prepared: Option<&PreparedOperand<'_>>,
    memory: &mut Memory,
) -> bool {
    let n = ap.len();
    debug_assert!(bp.len() == n && t.len() == n + 3, "into: n={n} bp={} t={}", bp.len(), t.len());

    if n <= threshold::simple() {
        return mul_high_basecase(t, ap, bp, n);
    }

    // Split with a large high part: l = n/4, k = n - l. Then
    //   * the exact block ap[l..] * bp[l..] covers columns 2l..2n-1,
    //   * the cross products ap[k..] * bp[..l] and ap[..l] * bp[k..] span
    //     columns k..n+l-1, so only their words from the window's bottom
    //     column up reach the frame, and
    //   * the low-low block ap[..l] * bp[..l] spans columns 0..2l-2, which
    //     lies entirely below the frame (2l + 2 <= n), so it is dropped.
    let l = n / 4;
    let k = n - l;
    debug_assert!(l >= 1 && 2 * l + 2 <= n);

    let mut sticky = false;

    {
        // Exact high block at columns 2l..2n-1. Only its words from column n-2
        // up are added into t; the words below only matter through their
        // bounded carry, so they are dropped and flagged.
        let (block, mut block_memory) = memory.allocate_slice_fill::<Word>(2 * k, 0);
        match prepared {
            // The prepared operand is the fixed side of exactly this shape
            // (the top level of a block reduction): its transform replaces
            // the per-call transform of `ap[l..]`.
            Some(p) if p.b_len() == k && p.a_len() == k => {
                debug_assert_zero!(mul::ss::add_signed_mul_same_len_with_prepared(
                    block,
                    Positive,
                    &bp[l..],
                    p,
                    &mut block_memory,
                ));
            }
            _ => debug_assert_zero!(mul::add_signed_mul_same_len(
                block,
                Positive,
                &ap[l..],
                &bp[l..],
                &mut block_memory
            )),
        }
        let off = n - 2 - 2 * l;
        let overflow = add::add_in_place(&mut t[..n + 2], &block[off..]);
        debug_assert_zero!(overflow);
        sticky |= block[..off].iter().any(|&w| w != 0);
    }
    {
        // Cross products. A recursive call on (top l words, bottom l words)
        // produces exactly the frame t[0..l+3] here: its columns l-2..2l are
        // our columns n-2..n+l (k + l = n), so it aligns with t directly.
        let (x, mut cross_memory) = memory.allocate_slice_fill::<Word>(l + 3, 0);
        let crosses: [(&[Word], &[Word]); 2] = [(&ap[k..], &bp[..l]), (&ap[..l], &bp[k..])];
        for (u, v) in crosses {
            sticky |= mul_high_into(x, u, v, None, &mut cross_memory);
            if add::add_same_len_in_place(&mut t[..l + 3], x) {
                debug_assert_zero!(add::add_word_in_place(&mut t[l + 3..], 1));
            }
            x.fill(0);
        }
    }

    // Dropped products: the low-low block, and the parts of the cross products
    // that the recursive calls above never see (ap[..l] * bp[l..k] and
    // ap[l..k] * bp[..l], which span columns l..n-1). Together they are
    // ap[..l] * bp[..k] and ap[..k] * bp[..l].
    let nonzero = |words: &[Word]| words.iter().any(|&w| w != 0);
    sticky |= (nonzero(&ap[..l]) && nonzero(&bp[..k])) || (nonzero(&ap[..k]) && nonzero(&bp[..l]));
    // The two accumulator words below the window hold real product columns
    // (the exact block's boundary words, the cross windows' guard words and
    // the carries into them); they are dropped from the returned value, so
    // any content there is a dropped contribution.
    sticky |= t[0] != 0;
    sticky |= t[1] != 0;
    sticky
}

/// Small×small fast path: both operands fit in a double word, so the exact
/// product fits in four words — the window and the sticky flag are read off it
/// exactly (the certified error is zero). The caller has already handled the
/// zero operands and windows covering the entire product. Also serves as the
/// squaring fast path (a small operand squared is still a small product).
pub(super) fn mul_high_dword(da: DoubleWord, db: DoubleWord, out_words: usize) -> (UBig, bool) {
    debug_assert!(da != 0 && db != 0 && out_words >= 1);
    let fits_word = |d: DoubleWord| d <= Word::MAX as DoubleWord;
    let (wa, wb) = (1 + !fits_word(da) as usize, 1 + !fits_word(db) as usize);
    debug_assert!(out_words < wa + wb);

    // The window may extend up to two words beyond the smaller operand (the
    // contract's clamping); anything wider falls back to that boundary.
    let n = out_words.min(wa.min(wb) + 2);
    debug_assert!(n >= 1 && n < wa + wb);
    let dropped = wa + wb - n;

    // Exact product as four little-endian words.
    let (lo, hi) = math::mul_add_carry_dword(da, db, 0);
    let (lo0, lo1) = split_dword(lo);
    let (hi0, hi1) = split_dword(hi);
    let words = [lo0, lo1, hi0, hi1];

    let sticky = words[..dropped].iter().any(|&w| w != 0);
    let window = &words[dropped..];
    let window_len = locate_top_word_plus_one(window);
    (UBig::from_words(&window[..window_len]), sticky)
}

/// Word-level core of [`mul_high`]. Both slices are normalized (no trailing
/// zero words): small operands by construction, large ones by the `Repr`
/// invariant. The caller has already handled the zero operands, the empty
/// window and windows covering the entire product.
fn mul_high_words(aw: &[Word], bw: &[Word], out_words: usize) -> (UBig, bool) {
    let (wa, wb) = (aw.len(), bw.len());
    debug_assert_eq!(wa, locate_top_word_plus_one(aw));
    debug_assert_eq!(wb, locate_top_word_plus_one(bw));
    debug_assert!(out_words >= 1 && out_words < wa + wb);

    // The window may extend up to two words beyond the smaller operand: the
    // windowed base case then runs directly on (nearly) full operands. Beyond
    // that, clamp to the smaller operand so the recursive path keeps its
    // square shape.
    let n = out_words.min(wa.min(wb) + 2);
    debug_assert!(n >= 1 && n < wa + wb);

    let mut buffer = Buffer::allocate(n + 3);
    buffer.push_zeros(n + 3);
    let nonzero = |words: &[Word]| words.iter().any(|&w| w != 0);
    let (ap, bp, sticky, square_frame);
    if n <= wa.min(wb) {
        // Square frame: truncate both operands to their top n words. Each
        // truncation drops a value worth less than one unit of the window's
        // least significant word, absorbed by the certified bound.
        square_frame = true;
        ap = &aw[wa - n..];
        bp = &bw[wb - n..];
        sticky = (wa > n && nonzero(&aw[..wa - n])) || (wb > n && nonzero(&bw[..wb - n]));
    } else {
        // Extended window: keep the smaller operand whole and take as many
        // words of the larger one as the window allows. Only the larger
        // operand is truncated (again below one unit of the window's last
        // word); the extended window itself adds no further error.
        square_frame = false;
        let (lo_full, hi_full) = if wa >= wb { (bw, aw) } else { (aw, bw) };
        let hi_len = hi_full.len().min(n);
        let (hi_words, lo_words) = (&hi_full[hi_full.len() - hi_len..], lo_full);
        ap = hi_words;
        bp = lo_words;
        sticky = hi_len < hi_full.len() && nonzero(&hi_full[..hi_full.len() - hi_len]);
    }

    // The recursive path needs scratch memory; the windowed base case needs none.
    let sticky_core = if square_frame {
        let mut allocation = MemoryAllocation::new(memory_requirement_up_to(n));
        mul_high_into(&mut buffer, ap, bp, None, &mut allocation.memory())
    } else {
        // Extended window: run the base case directly (correct at any size; the
        // cost is the caller's choice).
        mul_high_basecase(&mut buffer, ap, bp, n)
    };

    buffer.truncate(n + 2);
    buffer.erase_front(2);
    (UBig(Repr::from_buffer(buffer)), sticky || sticky_core)
}

/// Compute the high `out_words` words of the product `a * b`, with a certified
/// one-sided error bound. See the [module documentation](super) for the exact
/// contract.
///
/// `out_words` is clamped to `min(words(a), words(b)) + 2`: a window wider
/// than the smaller operand by one or two words keeps the smaller operand
/// whole (the sweep then runs on the (nearly) full operands), and anything
/// wider falls back to that boundary. A window covering the entire product
/// returns it exactly with a `false` sticky flag.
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
/// let (v, sticky) = high::mul_high(&a, &b, 2);
/// let full = &a * &b;
/// let s = (a.as_words().len() + b.as_words().len() - 2) * Word::BITS as usize;
/// let top = &full >> s;
///
/// // v under-estimates the truncated product by less than out_words + 2 ulps ...
/// assert!(v <= top);
/// assert!(&top - &v <= UBig::from(4u32));
/// // ... and sticky reports whether anything was dropped.
/// assert_eq!(sticky, &full != &(&top << s));
/// ```
#[must_use]
pub fn mul_high(a: &UBig, b: &UBig, out_words: usize) -> (UBig, bool) {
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
        return (UBig::ZERO, true);
    }

    // Dispatch on the representations like the other kernels: small (inline)
    // operands get an exact double-word product, mixed and large operands run
    // on the word slices. Zero operands never reach the match (handled above),
    // so a small operand here spans one word, or two when its high word is
    // nonzero.
    match (a.repr(), b.repr()) {
        (RefSmall(da), RefSmall(db)) => mul_high_dword(da, db, out_words),
        (RefSmall(da), RefLarge(bw)) => {
            let (lo, hi) = split_dword(da);
            let aw = [lo, hi];
            mul_high_words(&aw[..1 + (hi != 0) as usize], bw, out_words)
        }
        (RefLarge(aw), RefSmall(db)) => {
            let (lo, hi) = split_dword(db);
            let bw = [lo, hi];
            mul_high_words(aw, &bw[..1 + (hi != 0) as usize], out_words)
        }
        (RefLarge(aw), RefLarge(bw)) => mul_high_words(aw, bw, out_words),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{memory::MemoryAllocation, test_utils::pattern_words, UBig};
    use alloc::vec;

    /// Two fixed operand-shape pairs: dense steps with mixed bit runs, and
    /// complementary patterns so the two operands of a case never align.
    const CASES: [(u64, u64); 2] = [
        (0x0123_4567_89ab_cdef, 0xfedc_ba98_7654_3211),
        (0x1357_9bdf_2468_ace1, 0x0f0f_0f0f_0f0f_0f0f),
    ];

    /// Check the full public contract against a schoolbook full product.
    fn check_case(a: &[Word], b: &[Word], n: usize) {
        // Apply the same clamping as the public contract.
        let n = n.min(a.len().min(b.len()) + 2).min(a.len() + b.len());
        let (a_u, b_u) = (UBig::from_words(a), UBig::from_words(b));
        let (v, sticky) = mul_high(&a_u, &b_u, n);
        let full = &a_u * &b_u;
        let s = WORD_BITS_USIZE * (a.len() + b.len() - n);
        let top = &full >> s;

        assert!(v <= top, "one-sidedness violated at n={n}");
        let diff = &top - &v;
        assert!(
            diff <= UBig::from(n as u64 + 2),
            "error bound violated: diff={diff:?} n={n} a_len={} b_len={}",
            a.len(),
            b.len()
        );
        assert_eq!(sticky, full != (&top << s), "sticky mismatch at n={n}");
    }

    #[test]
    fn test_mul_high_basecase_range() {
        for n in 1..=THRESHOLD_SIMPLE_DEFAULT {
            for &(ta, tb) in &CASES {
                let a = pattern_words(n, ta);
                let b = pattern_words(n, tb);
                check_case(&a, &b, n);
            }
        }
    }

    #[test]
    fn test_mul_high_unbalanced() {
        for &(wa, wb) in &[(128usize, 40usize), (300, 100), (120, 120), (500, 130)] {
            let a = pattern_words(wa, 0x1234_5678_9abc_def1);
            let b = pattern_words(wb, 0x9abc_def0_1234_5679);
            let n = wb.min(wa).min(100);
            check_case(&a, &b, n);
            check_case(&b, &a, n);
        }
    }

    #[test]
    fn test_mul_high_edge_patterns() {
        // All-ones words: maximal carry chains.
        let ones = |len: usize| alloc::vec![Word::MAX; len];
        for n in &[3usize, 12, 40, 96, 97, 130] {
            check_case(&ones(*n), &ones(*n), *n);
            check_case(&ones(*n), &ones(*n), *n / 2 + 1);
        }
        // Single high bit: sparse products with long zero runs.
        let mut sparse = alloc::vec![0 as Word; 33];
        sparse[32] = 1;
        check_case(&sparse, &sparse, 17);
        check_case(&sparse, &pattern_words(33, 0x3333_3333_3333_3335), 20);

        // Trailing zero words: the dropped part is exactly zero, so the window
        // must be exact with a false sticky flag.
        let mut a = alloc::vec![0 as Word; 7];
        a[6] = Word::MAX;
        let mut b = alloc::vec![0 as Word; 7];
        b[6] = 3;
        let (v, sticky) = mul_high(&UBig::from_words(&a), &UBig::from_words(&b), 4);
        assert!(!sticky);
        let full = UBig::from_words(&a) * UBig::from_words(&b);
        assert_eq!(v, &full >> (WORD_BITS_USIZE * (7 + 7 - 4)));

        // Window covering the whole product, empty window, zero operands.
        let small = UBig::from_words(&[1, 2, 3]);
        let (v, sticky) = mul_high(&small, &small, 8);
        assert_eq!(v, &small * &small);
        assert!(!sticky);
        let (v, sticky) = mul_high(&small, &small, 0);
        assert_eq!(v, UBig::ZERO);
        assert!(sticky);
        let (v, sticky) = mul_high(&UBig::ZERO, &small, 2);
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
                    // A window covering the whole product is exact.
                    let (a_u, b_u) = (UBig::from_words(&a), UBig::from_words(&b));
                    let (v, sticky) = mul_high(&a_u, &b_u, len_a + len_b);
                    assert_eq!(v, &a_u * &b_u);
                    assert!(!sticky);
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
    fn test_mul_high_extended_windows() {
        // Windows reaching one and two words beyond the smaller operand: the
        // base case then covers (nearly) full operands. This is the shape the
        // floating-point layer uses for equal-precision multiplication.
        for n in 1..=40usize {
            for &(ta, tb) in &CASES {
                let a = pattern_words(n, ta);
                let b = pattern_words(n, tb);
                check_case(&a, &b, n + 1);
                check_case(&a, &b, n + 2);
                check_case(&b, &a, n + 1);
                check_case(&b, &a, n + 2);
            }
            // Rectangular operands (smaller by a few words).
            let a = pattern_words(n + 5, 0x0dd1_f00d_5eed_1e55);
            let b = pattern_words(n, 0x0ee5_c0de_cafe_ba5e);
            check_case(&a, &b, n + 2);
            check_case(&a, &b, (n + 5).min(n + 2));
        }
    }

    #[test]
    fn test_mul_high_recursive_guard_sticky() {
        // Sparse operands that deposit the exact high block's boundary word on
        // the guard column just below the window (column n - 2): the dropped
        // content is nonzero, so the sticky flag must be set even though
        // every explicitly checked drop site (block prefix, crosses, low-low
        // block, operand truncation) is zero. n = 100 > threshold: l = 25,
        // k = 75.
        let mut a = vec![0 as Word; 100];
        a[73] = 1; // k - 2: pairs with b[l] at column n - 2
        a[99] = 1;
        let mut b = vec![0 as Word; 100];
        b[25] = 1; // l
        b[99] = 1;
        let (a_u, b_u) = (UBig::from_words(&a), UBig::from_words(&b));
        let (v, sticky) = mul_high(&a_u, &b_u, 100);
        let full = &a_u * &b_u;
        let s = WORD_BITS_USIZE * (100 + 100 - 100);
        assert_eq!(v, &full >> s, "window value mismatch");
        assert!(sticky, "content dropped below the window must set sticky");
    }

    #[test]
    fn test_mul_high_recursive_range() {
        // Sizes spanning the first and second recursion levels.
        for &n in &[97usize, 100, 120, 160, 200, 260, 300, 385, 400] {
            for &(ta, tb) in &CASES {
                let a = pattern_words(n, ta);
                let b = pattern_words(n, tb);
                check_case(&a, &b, n);
                // Sub-full windows above the threshold: the operands are
                // truncated to the window before the recursion runs.
                check_case(&a, &b, n - 1);
                check_case(&a, &b, n / 2);
            }
        }
    }

    #[test]
    fn test_mul_high_memory_layout_sound() {
        // Every allocation the recursion makes must fit the advertised layout.
        for &n in &[97usize, 120, 200, 400] {
            let a = pattern_words(n, 0x0f0f_0f0f_0f0f_0f0f);
            let b = pattern_words(n, 0xf0f0_f0f0_f0f0_f0f1);
            let mut buffer = Buffer::allocate(n + 3);
            buffer.push_zeros(n + 3);
            let mut allocation = MemoryAllocation::new(memory_requirement_up_to(n));
            let _ = mul_high_into(&mut buffer, &a, &b, None, &mut allocation.memory());
        }
    }
}

#[cfg(feature = "tuning")]
pub(crate) mod tuning {
    use super::*;
    use crate::{arch::word::Word, buffer::Buffer, memory::MemoryAllocation};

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

    /// Compare the windowed sweep against the recursive composition to find
    /// `THRESHOLD_SIMPLE_DEFAULT`. Run with:
    ///   cargo bench -p dashu-int --features tuning --bench tuning -- crossover_mulhigh
    #[cfg(feature = "std")]
    #[allow(clippy::let_underscore_must_use)]
    fn crossover_mulhigh() {
        use std::time::Instant;

        let sizes: &[usize] = &[80, 96, 112, 128, 160, 200, 256, 320, 384];
        println!("{:>8} {:>14} {:>14} {:>10}", "words", "sweep(µs)", "recurse(µs)", "ratio");
        println!("{}", "-".repeat(52));

        for &n in sizes {
            let a = pattern_words(n, 0x51ed_51ed_51ed_51ed);
            let b = pattern_words(n, 0x270d_270d_270d_270f);
            let layout = memory_requirement_up_to(n);
            let warmup = 5;
            let iters = 100;

            let time = |recursive: bool| {
                let mut best = f64::MAX;
                for _ in 0..warmup {
                    let mut allocation = MemoryAllocation::new(layout);
                    let mut t = Buffer::allocate(n + 3);
                    t.push_zeros(n + 3);
                    if recursive {
                        let _ = mul_high_into(&mut t, &a, &b, None, &mut allocation.memory());
                    } else {
                        let _ = mul_high_basecase(&mut t, &a, &b, n);
                    }
                }
                for _ in 0..iters {
                    let mut allocation = MemoryAllocation::new(layout);
                    let mut t = Buffer::allocate(n + 3);
                    t.push_zeros(n + 3);
                    let start = Instant::now();
                    if recursive {
                        let _ = mul_high_into(&mut t, &a, &b, None, &mut allocation.memory());
                    } else {
                        let _ = mul_high_basecase(&mut t, &a, &b, n);
                    }
                    best = best.min(start.elapsed().as_secs_f64() * 1e6);
                }
                best
            };

            let t_sweep = time(false);
            let t_recurse = time(true);
            println!(
                "{:>8} {:>14.2} {:>14.2} {:>9.2}x",
                n,
                t_sweep,
                t_recurse,
                t_recurse / t_sweep
            );
        }
    }

    pub(crate) fn run(name: &str) -> Result<(), String> {
        match name {
            "crossover_mulhigh" => crossover_mulhigh(),
            _ => return Err(format!("{name} is unavailable on this target or feature set")),
        }
        Ok(())
    }
}
