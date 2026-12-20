//! Arithmetic on the residues modulo `2^N + 1`.
//!
//! With `N = s·W` bits (`W = Word::BITS`), every residue is kept as exactly
//! `s + 1` words holding a value in `[0, 2^N]`: the value `2^N` (which
//! represents −1) is stored as a single 1 in the top word. Since
//! `2^N ≡ −1 (mod 2^N+1)`, addition/subtraction of canonical residues is an
//! `s`-word add/sub plus a tiny integer correction, and twiddle products are
//! cyclic bit rotations.
//!
//! # Butterflies
//!
//! A butterfly combines two residues as `(u, v) ← (u + x, u − x)` with
//! `x = v·2^t`. Writing the twiddle product as `lo + hi·2^N` (so that
//! `x ≡ lo − hi`), both outputs are accumulated in a single pass over the
//! words of `u` and `v`, with `lo` and `hi` produced on the fly as two shift
//! streams of `v`. The pass steps a block of words at a time and runs the
//! carry chains of a block one after another, so that each carry stays in
//! the carry flag for a whole block. All modular reduction is deferred to
//! the end of the pass, where the carries reduce to adding an integer in
//! `[−1, 2]`. An exponent in `[N, 2N)` negates the twiddle; that negation is
//! free — it merely swaps the two outputs.
//!
//! # Rotations
//!
//! The input twist and the inverse rescale multiply single residues by powers
//! of two, so they use a rotation kernel of their own: one output where the
//! butterfly has two, and a single borrow chain where the butterfly juggles
//! four carry chains. The negated rotation (`SWAP`) and the sentinel input
//! are handled like in the butterfly.

use crate::add;
use crate::arch::add::{add_with_carry, sub_with_borrow};
use crate::arch::word::Word;

/// Reduces a twiddle exponent to `[0, N)`, reporting whether the twiddle is
/// negated (`2^(t+N) = −2^t`).
fn reduce_exp(t: u64, n: u64) -> (u64, bool) {
    let t = t % (2 * n);
    if t >= n {
        (t - n, true)
    } else {
        (t, false)
    }
}

/// Canonical top word for `value ≡ low − t (mod 2^N+1)` where `low` is the
/// `s`-word little-endian array (updated in place) and `t ∈ [−3, 3]`.
/// Returns the top word (0, 1, or all-ones for a negative coefficient).
fn finish_mod(low: &mut [Word], t: i64) -> Word {
    if t == 0 {
        return 0;
    }
    if t > 0 {
        // result = low − t
        if low_ge_t(low, t as Word) {
            let borrow = add::sub_word_in_place(low, t as Word);
            debug_assert!(!borrow, "low ≥ t excludes an underflow");
            0
        } else {
            // low < t ≤ 3: result = 2^N + 1 − (t − low) ∈ {2^N−2 … 2^N}
            let low_val = low[0];
            let d = t - low_val as i64;
            if d == 1 {
                low.fill(0);
                1
            } else {
                small_negative_into(low, (d - 1) as u64);
                0
            }
        }
    } else {
        // result = low + |t|
        let carry = add::add_word_in_place(low, (-t) as Word);
        if carry {
            // overflowed `s` words: value ≡ low_new + 2^N ≡ low_new − 1
            if low.iter().all(|&v| v == 0) {
                // −1 ≡ 2^N
                1
            } else {
                let borrow = add::sub_one_in_place(low);
                debug_assert!(!borrow, "low ≠ 0 excludes an underflow");
                0
            }
        } else {
            0
        }
    }
}

/// Whether the `s`-word integer is ≥ `t` (tiny `t ≥ 1`).
fn low_ge_t(low: &[Word], t: Word) -> bool {
    if low[1..].iter().any(|&v| v != 0) {
        return true;
    }
    low[0] >= t
}

/// Writes `2^N − d` (small `d ≥ 1`) into the `s`-word array.
fn small_negative_into(low: &mut [Word], d: u64) {
    low[1..].fill(!0);
    low[0] = Word::MAX.wrapping_sub((d - 1) as Word);
}

/// `x ← −x (mod 2^N+1)` for a canonical nonzero residue.
#[inline]
pub(super) fn negate_in_place(x: &mut [Word]) {
    let s = x.len() - 1;
    debug_assert!(x[s] != 0 || x[..s].iter().any(|&v| v != 0), "cannot negate zero");
    if x[s] == 1 && x[..s].iter().all(|&v| v == 0) {
        // −2^N ≡ 1
        x[..s].fill(0);
        x[0] = 1;
        x[s] = 0;
        return;
    }
    // −low = 2^N − low for low ≥ 1: two's-complement negation of the low
    // words (bit flip + 1), then +1 for the modulus' trailing 1. The second
    // carry means low == 1 and the result is exactly 2^N.
    for w in &mut x[..s] {
        *w = !*w;
    }
    let wrap = add::add_one_in_place(&mut x[..s]);
    debug_assert!(!wrap, "negating a nonzero low never wraps the two's complement");
    let carry = add::add_one_in_place(&mut x[..s]);
    x[s] = carry as Word;
}

/// Carries out of the two accumulations of one [`fused`] pass.
#[derive(Clone, Copy, Default)]
struct Carries {
    /// carry out of `U + lo`
    c1: Word,
    /// borrow out of the `− hi` that follows it
    b1: Word,
    /// borrow out of `U − lo`
    b2: Word,
    /// carry out of the `+ hi` that follows it
    c2: Word,
}

#[inline(always)]
fn put<const A_IS_P: bool>(a: &mut Word, b: &mut Word, p: Word, q: Word) {
    if A_IS_P {
        *a = p;
        *b = q;
    } else {
        *a = q;
        *b = p;
    }
}

/// `P = U − w` (borrow into `b1`), `Q = U + w` (carry into `c2`).
#[inline(always)]
fn step_diff_at<const A_IS_P: bool>(c: &mut Carries, a: &mut Word, b: &mut Word, w: Word) {
    let ui = *a;
    let (p, borrow) = sub_with_borrow(ui, w, c.b1);
    c.b1 = borrow;
    let (q, carry) = add_with_carry(ui, w, c.c2);
    c.c2 = carry;
    put::<A_IS_P>(a, b, p, q);
}

/// `P = U + w` (carry into `c1`), `Q = U − w` (borrow into `b2`); the `hi`
/// chains are idle here (their flags are frozen, see [`fused`]).
#[inline(always)]
fn step_sum_at<const A_IS_P: bool>(c: &mut Carries, a: &mut Word, b: &mut Word, w: Word) {
    let ui = *a;
    let (p, carry) = add_with_carry(ui, w, c.c1);
    c.c1 = carry;
    let (q, borrow) = sub_with_borrow(ui, w, c.b2);
    c.b2 = borrow;
    put::<A_IS_P>(a, b, p, q);
}

/// `P = (U + lo) − hi`, `Q = (U − lo) + hi`.
#[inline(always)]
fn step_both_at<const A_IS_P: bool>(
    c: &mut Carries,
    a: &mut Word,
    b: &mut Word,
    lo: Word,
    hi: Word,
) {
    let ui = *a;
    let (x, carry) = add_with_carry(ui, lo, c.c1);
    c.c1 = carry;
    let (p, borrow) = sub_with_borrow(x, hi, c.b1);
    c.b1 = borrow;
    let (y, borrow) = sub_with_borrow(ui, lo, c.b2);
    c.b2 = borrow;
    let (q, carry) = add_with_carry(y, hi, c.c2);
    c.c2 = carry;
    put::<A_IS_P>(a, b, p, q);
}

/// Words per block of [`fused`]. The two carry chains of a block run one
/// after another, so a target with a carry flag can keep each carry there
/// for the whole block instead of saving and reloading it around every
/// single word.
const BLOCK: usize = 4;

/// The first [`BLOCK`] words of `xs` as an array.
#[inline(always)]
fn block_mut(xs: &mut [Word]) -> &mut [Word; BLOCK] {
    xs.try_into().unwrap()
}

/// The stream words of a block from its `BLOCK + 1` window of `v`: each word
/// shifted up over its predecessor, or alone for a whole-word twiddle.
#[inline(always)]
fn stream_block<const BS0: bool>(w: &[Word], bs: u32, inv: u32) -> [Word; BLOCK] {
    let mut st = [0 as Word; BLOCK];
    if BS0 {
        st.copy_from_slice(&w[1..BLOCK + 1]);
    } else {
        for j in 0..BLOCK {
            st[j] = w[j + 1] << bs;
        }
        for j in 0..BLOCK {
            st[j] |= w[j] >> inv;
        }
    }
    st
}

/// [`step_diff_at`] over a block with stream words `hi`: `Q = U + hi` with
/// carry `c2` and `P = U − hi` with borrow `b1`. The chain landing in `b`
/// runs first (it reads `U` from `a`), then the one updating `a`.
#[inline(always)]
fn block_diff_at<const A_IS_P: bool>(
    mut c2: Word,
    mut b1: Word,
    a: &mut [Word; BLOCK],
    b: &mut [Word; BLOCK],
    hi: &[Word; BLOCK],
) -> (Word, Word) {
    if A_IS_P {
        for j in 0..BLOCK {
            let (q, carry) = add_with_carry(a[j], hi[j], c2);
            c2 = carry;
            b[j] = q;
        }
        for j in 0..BLOCK {
            let (p, borrow) = sub_with_borrow(a[j], hi[j], b1);
            b1 = borrow;
            a[j] = p;
        }
    } else {
        for j in 0..BLOCK {
            let (p, borrow) = sub_with_borrow(a[j], hi[j], b1);
            b1 = borrow;
            b[j] = p;
        }
        for j in 0..BLOCK {
            let (q, carry) = add_with_carry(a[j], hi[j], c2);
            c2 = carry;
            a[j] = q;
        }
    }
    (c2, b1)
}

/// [`step_sum_at`] over a block with stream words `lo`: `Q = U − lo` with
/// borrow `b2` and `P = U + lo` with carry `c1`; same order as
/// [`block_diff_at`].
#[inline(always)]
fn block_sum_at<const A_IS_P: bool>(
    mut c1: Word,
    mut b2: Word,
    a: &mut [Word; BLOCK],
    b: &mut [Word; BLOCK],
    lo: &[Word; BLOCK],
) -> (Word, Word) {
    if A_IS_P {
        for j in 0..BLOCK {
            let (q, borrow) = sub_with_borrow(a[j], lo[j], b2);
            b2 = borrow;
            b[j] = q;
        }
        for j in 0..BLOCK {
            let (p, carry) = add_with_carry(a[j], lo[j], c1);
            c1 = carry;
            a[j] = p;
        }
    } else {
        for j in 0..BLOCK {
            let (p, carry) = add_with_carry(a[j], lo[j], c1);
            c1 = carry;
            b[j] = p;
        }
        for j in 0..BLOCK {
            let (q, borrow) = sub_with_borrow(a[j], lo[j], b2);
            b2 = borrow;
            a[j] = q;
        }
    }
    (c1, b2)
}

/// The whole blocks of a region: [`block_diff_at`] with the stream read from
/// successive `BLOCK + 1` windows of `v`. Kept out of line so that the loop
/// owns the registers; the carries go in and out by value for the same
/// reason.
#[inline(never)]
fn diff_blocks<const A_IS_P: bool, const BS0: bool>(
    mut c2: Word,
    mut b1: Word,
    a: &mut [Word],
    b: &mut [Word],
    v: &[Word],
    bs: u32,
) -> (Word, Word) {
    let inv = Word::BITS - bs;
    for ((x, y), w) in a
        .chunks_exact_mut(BLOCK)
        .zip(b.chunks_exact_mut(BLOCK))
        .zip(v.windows(BLOCK + 1).step_by(BLOCK))
    {
        let st = stream_block::<BS0>(w, bs, inv);
        let (c, d) = block_diff_at::<A_IS_P>(c2, b1, block_mut(x), block_mut(y), &st);
        c2 = c;
        b1 = d;
    }
    (c2, b1)
}

/// The whole blocks of a region: [`block_sum_at`] with the stream read from
/// successive `BLOCK + 1` windows of `v`; see [`diff_blocks`].
#[inline(never)]
fn sum_blocks<const A_IS_P: bool, const BS0: bool>(
    mut c1: Word,
    mut b2: Word,
    a: &mut [Word],
    b: &mut [Word],
    v: &[Word],
    bs: u32,
) -> (Word, Word) {
    let inv = Word::BITS - bs;
    for ((x, y), w) in a
        .chunks_exact_mut(BLOCK)
        .zip(b.chunks_exact_mut(BLOCK))
        .zip(v.windows(BLOCK + 1).step_by(BLOCK))
    {
        let st = stream_block::<BS0>(w, bs, inv);
        let (c, d) = block_sum_at::<A_IS_P>(c1, b2, block_mut(x), block_mut(y), &st);
        c1 = c;
        b2 = d;
    }
    (c1, b2)
}

/// One pass over `a` (holding the `s` low words of `U`) and the `l ≤ s+1`
/// words of `v`, writing the low words of
///
/// * `P = U + lo − hi` and
/// * `Q = U − lo + hi`,
///
/// where `lo` and `hi` are the low part and the wrapped high part of the
/// twiddle product `v·2^(64·ds + bs)`: word `i` of `lo` pairs with word
/// `s + i` of the product as `hi_i`, so that the product is `lo + hi·2^N`
/// and `P`, `Q` are the two butterfly outputs for the twiddle `2^(64·ds+bs)`.
///
/// `P` lands in `a` (in place) and `Q` in `b`, or the other way round when
/// `A_IS_P` is false — the twiddle product negated. The pass only tracks
/// carries, a block of [`BLOCK`] words at a time; the caller completes the
/// reduction modulo `2^N+1` with [`finish_mod`].
#[inline]
fn fused<const A_IS_P: bool, const BS0: bool>(
    a: &mut [Word],
    b: &mut [Word],
    v: &[Word],
    ds: usize,
    bs: u32,
) -> Carries {
    let s = a.len() - 1;
    debug_assert_eq!(b.len(), s + 1);
    debug_assert!(v.len() <= s + 1 && ds < s && bs < Word::BITS);
    let l = v.len();
    let mut c = Carries::default();

    if l == 0 || ds >= s {
        // nothing to add (or a caller outside the contract): P = Q = U
        for (x, y) in a[..s].iter_mut().zip(&mut b[..s]) {
            *y = *x;
        }
        return c;
    }

    // `hi_i` can be nonzero only while word `s + i − ds` of `v` (plus, with a
    // bit shift, its predecessor) exists; `lo_i` from `i = ds` on, up to the
    // word past the end of `v` when a bit shift moves bits into it.
    let shifted = usize::from(!BS0);
    let hi_end = (l + ds + shifted).saturating_sub(s).min(s);
    let lo_end = (ds + l + shifted).min(s);
    let ra = ds.min(hi_end);
    let inv = Word::BITS - bs;
    let lo = |cur: Word, prev: Word| {
        if BS0 {
            cur
        } else {
            (cur << bs) | (prev >> inv)
        }
    };

    // Word `k` of `v` beyond its end reads as zero.
    let at = |k: usize| if k < l { v[k] } else { 0 };

    // `hi` only. `hi_i` pairs `v[s + i − ds]` with its predecessor; whole
    // blocks cover the words whose pair lies inside `v`.
    if ra > 0 {
        let n = ra.min(l.saturating_sub(s - ds)) / BLOCK * BLOCK;
        let k = s - ds; // `hi_i` reads `v[k + i]` and its predecessor
        if n > 0 {
            let (c2, b1) = diff_blocks::<A_IS_P, BS0>(
                c.c2,
                c.b1,
                &mut a[..n],
                &mut b[..n],
                &v[k - 1..k + n],
                bs,
            );
            c.c2 = c2;
            c.b1 = b1;
        }
        for i in n..ra {
            step_diff_at::<A_IS_P>(&mut c, &mut a[i], &mut b[i], lo(at(k + i), at(k + i - 1)));
        }
    }

    // neither (short operands only)
    for (x, y) in a[ra..ds].iter_mut().zip(&mut b[ra..ds]) {
        step_both_at::<A_IS_P>(&mut c, x, y, 0, 0);
    }

    // `lo` begins; `hi` may still be live
    let top = if s < l { v[s] } else { 0 };
    let hi = if ds < hi_end { lo(top, v[s - 1]) } else { 0 };
    let first = if BS0 { v[0] } else { v[0] << bs };
    step_both_at::<A_IS_P>(&mut c, &mut a[ds], &mut b[ds], first, hi);

    // `lo` only (two carry chains; the idle `hi` chains are frozen here and
    // completed below). `lo_i` pairs `v[i − ds]` with its predecessor; block
    // `m` reads `v[m·BLOCK + 1 .. m·BLOCK + BLOCK + 1]` and its left
    // neighbour.
    let n = lo_end - (ds + 1);
    if n > 0 {
        let full = n.min(l - 1) / BLOCK * BLOCK;
        if full > 0 {
            let (c1, b2) = sum_blocks::<A_IS_P, BS0>(
                c.c1,
                c.b2,
                &mut a[ds + 1..ds + 1 + full],
                &mut b[ds + 1..ds + 1 + full],
                &v[..full + 1],
                bs,
            );
            c.c1 = c1;
            c.b2 = b2;
        }
        for i in ds + 1 + full..lo_end {
            step_sum_at::<A_IS_P>(&mut c, &mut a[i], &mut b[i], lo(at(i - ds), at(i - ds - 1)));
        }
    }

    // A borrow out of the last live `− hi` (a carry out of the last live
    // `+ hi`) continues into the following word of P (of Q). It is applied
    // after the pass with an early-exit ripple, which stops at the first
    // word that absorbs it; running past the `lo` words means the flag is
    // still pending for what follows.
    if c.b1 != 0 && ds + 1 < lo_end {
        let p = if A_IS_P { &mut a[..] } else { &mut b[..] };
        if !add::sub_one_in_place(&mut p[ds + 1..lo_end]) {
            c.b1 = 0;
        }
    }
    if c.c2 != 0 && ds + 1 < lo_end {
        let q = if A_IS_P { &mut b[..] } else { &mut a[..] };
        if !add::add_one_in_place(&mut q[ds + 1..lo_end]) {
            c.c2 = 0;
        }
    }

    // neither again (short operands only)
    for (x, y) in a[lo_end..s].iter_mut().zip(&mut b[lo_end..s]) {
        step_both_at::<A_IS_P>(&mut c, x, y, 0, 0);
    }
    c
}

/// [`fused`] with the bit shift specialized: a whole-word twiddle needs no
/// shift at all.
#[inline]
fn fused_exec<const A_IS_P: bool>(
    a: &mut [Word],
    b: &mut [Word],
    v: &[Word],
    ds: usize,
    bs: u32,
) -> Carries {
    if bs == 0 {
        fused::<A_IS_P, true>(a, b, v, ds, 0)
    } else {
        fused::<A_IS_P, false>(a, b, v, ds, bs)
    }
}

/// Fused butterfly `(u, v) ← (u + x, u − x)` with `x = v·2^t (mod 2^N+1)` for
/// canonical `s+1`-word residues and any `t`. `tmp` and `unit` are `s+1`-word
/// scratch buffers disjoint from `u` and `v`.
#[inline]
fn butterfly(u: &mut [Word], v: &mut [Word], t: u64, tmp: &mut [Word], unit: &mut [Word]) {
    let s = u.len() - 1;
    debug_assert_eq!(v.len(), s + 1);
    let (t, mut swap) = reduce_exp(t, (s as u64) * Word::BITS as u64);
    let ds = (t / Word::BITS as u64) as usize;
    let bs = (t % Word::BITS as u64) as u32;
    let top_u = u[s];

    let x: &[Word] = if v[s] == 1 {
        // v ≡ −1: the twiddle product is −2^t·(−1)^swap, i.e. the butterfly
        // against the plain value 1 with the sign flipped
        debug_assert!(v[..s].iter().all(|&w| w == 0));
        unit.fill(0);
        unit[0] = 1;
        swap = !swap;
        &unit[..]
    } else {
        &v[..]
    };

    let c = if swap {
        // u ← Q = U + hi − lo, tmp ← P = U − hi + lo  (i.e. u ∓ (lo − hi))
        fused_exec::<false>(u, tmp, x, ds, bs)
    } else {
        fused_exec::<true>(u, tmp, x, ds, bs)
    };
    let (dp, dq) = (
        top_u as i64 + c.c1 as i64 - c.b1 as i64,
        top_u as i64 + c.c2 as i64 - c.b2 as i64,
    );
    if swap {
        u[s] = finish_mod(&mut u[..s], dq);
        tmp[s] = finish_mod(&mut tmp[..s], dp);
    } else {
        u[s] = finish_mod(&mut u[..s], dp);
        tmp[s] = finish_mod(&mut tmp[..s], dq);
    }
    v.copy_from_slice(&tmp[..s + 1]);
}

/// [`butterfly`] on the residues at the word offsets `iu < iv`.
#[inline]
pub(super) fn butterfly_at(
    spec: &mut [Word],
    stride: usize,
    iu: usize,
    iv: usize,
    t: u64,
    tmp: &mut [Word],
    unit: &mut [Word],
) {
    let (left, right) = spec.split_at_mut(iv);
    butterfly(&mut left[iu..iu + stride], &mut right[..stride], t, tmp, unit);
}

/// One [`rotate`] word: `out ← A − B − borrow` for `(A, B) = (lo, hi)`, or
/// `(hi, lo)` with `SWAP`.
#[inline(always)]
fn step_rotate<const SWAP: bool>(out: &mut Word, borrow: &mut Word, lo: Word, hi: Word) {
    let (a, b) = if SWAP { (hi, lo) } else { (lo, hi) };
    let (x, b) = sub_with_borrow(a, b, *borrow);
    *out = x;
    *borrow = b;
}

/// The rotation kernel: one pass writing the `s` low words of `lo − hi` (or
/// `hi − lo` with `SWAP`, the negated rotation) and returning the borrow out
/// of the last word. `lo`, `hi`, `ds`, `bs` and the regions of the pass are
/// those of [`fused`].
///
/// A rotation has one output where a butterfly has two, so a single borrow
/// chain runs through the whole pass where [`fused`] juggles four: a word
/// costs about one carry flag move instead of four.
fn rotate<const SWAP: bool, const BS0: bool>(
    out: &mut [Word],
    v: &[Word],
    ds: usize,
    bs: u32,
) -> Word {
    let s = out.len() - 1;
    debug_assert!(v.len() <= s + 1 && ds < s && bs < Word::BITS);
    let l = v.len();
    let mut borrow = 0 as Word;
    if l == 0 || ds >= s {
        // nothing to rotate (or a caller outside the contract)
        out[..s].fill(0);
        return borrow;
    }

    let shifted = usize::from(!BS0);
    let hi_end = (l + ds + shifted).saturating_sub(s).min(s);
    let lo_end = (ds + l + shifted).min(s);
    let ra = ds.min(hi_end);
    let inv = Word::BITS - bs;
    let lo = |cur: Word, prev: Word| {
        if BS0 {
            cur
        } else {
            (cur << bs) | (prev >> inv)
        }
    };

    // `hi` only
    if ra > 0 {
        if BS0 {
            for (o, &hi) in out[..ra].iter_mut().zip(&v[s - ds..s - ds + ra]) {
                step_rotate::<SWAP>(o, &mut borrow, 0, hi);
            }
        } else {
            let j0 = s - ds; // first word of `v` contributing to `hi` (≥ 1)
            let vh = &v[j0 - 1..(j0 + ra).min(l)];
            let n = vh.len() - 1;
            for (o, w) in out[..n].iter_mut().zip(vh.windows(2)) {
                step_rotate::<SWAP>(o, &mut borrow, 0, lo(w[1], w[0]));
            }
            if n < ra {
                // word `l` of `v` is past its end: only the bits shifted out of `v[l − 1]`
                let hi = v[l - 1] >> inv;
                step_rotate::<SWAP>(&mut out[n], &mut borrow, 0, hi);
            }
        }
    }

    // neither (short operands only): the borrow ripples through
    for o in &mut out[ra..ds] {
        step_rotate::<SWAP>(o, &mut borrow, 0, 0);
    }

    // `lo` begins; `hi` may still be live
    let top = if s < l { v[s] } else { 0 };
    let hi = if ds < hi_end { lo(top, v[s - 1]) } else { 0 };
    let first = if BS0 { v[0] } else { v[0] << bs };
    step_rotate::<SWAP>(&mut out[ds], &mut borrow, first, hi);

    // `lo` only
    let n = lo_end - (ds + 1);
    if n > 0 {
        let oo = &mut out[ds + 1..lo_end];
        if BS0 {
            for (o, &w) in oo.iter_mut().zip(&v[1..1 + n]) {
                step_rotate::<SWAP>(o, &mut borrow, w, 0);
            }
        } else {
            let vl = &v[..(1 + n).min(l)];
            let mut done = 0;
            for (o, w) in oo.iter_mut().zip(vl.windows(2)) {
                step_rotate::<SWAP>(o, &mut borrow, lo(w[1], w[0]), 0);
                done += 1;
            }
            if done < n {
                // word `l` of `v` is past its end: only the bits shifted out of `v[l − 1]`
                let w = v[l - 1] >> inv;
                step_rotate::<SWAP>(&mut oo[done], &mut borrow, w, 0);
            }
        }
    }

    // neither again (short operands only)
    for o in &mut out[lo_end..s] {
        step_rotate::<SWAP>(o, &mut borrow, 0, 0);
    }
    borrow
}

/// `out ← v·2^t (mod 2^N+1)` (canonical) for a residue, or for a short
/// operand block of at most `s+1` implicitly zero-extended words. `unit` is
/// an `s+1`-word scratch buffer disjoint from `out` and `v`.
///
/// With `v·2^t = lo + hi·2^N`, the value is `lo − hi`: a negative difference
/// leaves the borrow out of [`rotate`], and `−2^N ≡ +1` turns it into an
/// increment (which yields the sentinel `2^N` for `2^N − 1 + 1`).
///
/// No `#[inline]`: the hint demotes the out-of-line copy to an unoptimized
/// shell that calls out to [`rotate`], and the callers (the twist and the
/// rescale loops) run it as a call either way.
pub(super) fn mul_pow2(out: &mut [Word], v: &[Word], t: u64, unit: &mut [Word]) {
    let s = out.len() - 1;
    debug_assert!(v.len() <= s + 1 && unit.len() == s + 1);
    let (t, swap) = reduce_exp(t, (s as u64) * Word::BITS as u64);
    let ds = (t / Word::BITS as u64) as usize;
    let bs = (t % Word::BITS as u64) as u32;

    let (v, swap) = if v.len() == s + 1 && v[s] == 1 {
        // v ≡ −1: the product is the plain rotation of 1, negated
        debug_assert!(v[..s].iter().all(|&x| x == 0));
        unit.fill(0);
        unit[0] = 1;
        (&unit[..], !swap)
    } else {
        (v, swap)
    };

    let borrow = match (swap, bs == 0) {
        (false, true) => rotate::<false, true>(out, v, ds, 0),
        (false, false) => rotate::<false, false>(out, v, ds, bs),
        (true, true) => rotate::<true, true>(out, v, ds, 0),
        (true, false) => rotate::<true, false>(out, v, ds, bs),
    };
    out[s] = if borrow != 0 {
        add::add_one_in_place(&mut out[..s]) as Word
    } else {
        0
    };
}

#[cfg(test)]
mod tests {
    use alloc::vec;
    use alloc::vec::Vec;

    use super::*;
    use crate::mul::ss::testing::{fixed_residue, pattern_words, scratch, Ref, W};
    use crate::UBig;

    #[test]
    fn test_negate_mod() {
        for s in [2usize, 5] {
            let r = Ref::new(s);
            let mut cases: Vec<UBig> = vec![
                UBig::ZERO,
                UBig::ONE,
                UBig::from(2u8),
                &r.m - UBig::ONE,
                &r.m - UBig::from(2u8),
            ];
            for i in 0..24 {
                cases.push(r.unpack(&fixed_residue(&r, i, 0xA11CE)));
            }
            for a in &cases {
                if a.is_zero() {
                    continue;
                }
                let mut out = r.pack(a);
                negate_in_place(&mut out);
                assert_eq!(r.unpack(&out), &(&r.m - a) % &r.m, "neg {a} (s={s})");
            }
        }
    }

    #[test]
    fn test_mul_pow2() {
        for s in [2usize, 3, 5, 9] {
            let r = Ref::new(s);
            let n = (s as u64) * W;
            let exponents: Vec<u64> = [
                0,
                1,
                2,
                7,
                W - 1,
                W,
                W + 1,
                2 * W - 1,
                2 * W,
                2 * W + 1,
                n / 2,
                n / 2 + 1,
                n - W - 1,
                n - W,
                n - 1,
                n,
                n + 1,
                n + W - 1,
                n + W,
                2 * n - W,
                2 * n - 1,
                2 * n,
                2 * n + 1,
                3 * n + 17,
            ]
            .to_vec();

            // full residues: boundary values and fixed dense patterns
            let mut cases: Vec<Vec<Word>> = vec![
                r.pack(&UBig::ZERO),
                r.pack(&UBig::ONE),
                r.pack(&(&r.m - UBig::ONE)),
                r.pack(&(&r.m - UBig::from(2u8))),
            ];
            for i in 0..12 {
                cases.push(fixed_residue(&r, i + 8, 0xB0B));
            }
            for res in &cases {
                let v = r.unpack(res);
                for &t in &exponents {
                    let mut out = vec![0xCD as Word; s + 1];
                    let (mut unit, _) = scratch(s);
                    mul_pow2(&mut out, res, t, &mut unit);
                    assert_eq!(r.unpack(&out), r.rot(&v, t), "mul_pow2 v={v} t={t} (s={s})");
                }
            }

            // short operand blocks (zero-extended), fixed lengths and patterns
            for l in [1usize, 2, s / 2, s] {
                for step in [0x0101_0101_0101_0101u64, 0xfefc_badc_0de1_2345] {
                    let w = pattern_words(l, step);
                    let v = UBig::from_words(&w);
                    for &t in &exponents {
                        let mut out = vec![0xCD as Word; s + 1];
                        let (mut unit, _) = scratch(s);
                        mul_pow2(&mut out, &w, t, &mut unit);
                        assert_eq!(
                            r.unpack(&out),
                            r.rot(&v, t),
                            "mul_pow2 block v={v} t={t} (s={s})"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn test_butterfly() {
        for s in [2usize, 3, 5, 9] {
            let r = Ref::new(s);
            let n = (s as u64) * W;
            let exponents: Vec<u64> = [
                0,
                1,
                63,
                W,
                65,
                n / 2,
                n / 2 + 1,
                n - 1,
                n,
                n + 1,
                2 * n - 1,
                2 * n,
                2 * n + 1,
                4 * n + 5,
            ]
            .to_vec();
            let pairs = [
                (0usize, 1usize),
                (1, 2),
                (2, 3),
                (3, 0),
                (4, 5),
                (5, 6),
                (6, 7),
                (7, 4),
            ];

            for &(ua, vb) in &pairs {
                let mut u = fixed_residue(&r, ua + 8, 0xF00D);
                let mut v = fixed_residue(&r, vb + 8, 0xF00D);
                let (uv, vv) = (r.unpack(&u), r.unpack(&v));
                for &t in &exponents {
                    let (mut tmp, mut unit) = scratch(s);
                    tmp.fill(0xAB);
                    let (u0, v0) = (u.clone(), v.clone());
                    butterfly(&mut u, &mut v, t, &mut tmp, &mut unit);
                    let x = r.rot(&vv, t);
                    let want_u = (&uv + &x) % &r.m;
                    let want_v = (&uv + &r.m - &x) % &r.m;
                    assert_eq!(r.unpack(&u), want_u, "u' u={uv} v={vv} t={t} (s={s})");
                    assert_eq!(r.unpack(&v), want_v, "v' u={uv} v={vv} t={t} (s={s})");
                    // the inputs are consumed: restore for the next exponent
                    u = u0;
                    v = v0;
                }
            }
        }
    }

    /// Boundary exponents at widths straddling [`BLOCK`]: the shape of the
    /// pass follows `t mod W` (word shift and bit shift), and `s` decides
    /// where the block loops end and the word-at-a-time tails begin.
    #[test]
    fn test_butterfly_exponent_sweep() {
        for s in [3usize, 4, 5, 9] {
            let r = Ref::new(s);
            let n = (s as u64) * W;
            let one = UBig::from(1u8);
            let operands = [
                UBig::from(0u8),
                one.clone(),
                &r.m - &one,
                // top-biased: the additions carry out of the low words
                (&r.m >> 1) + one.clone(),
                r.unpack(&fixed_residue(&r, 5, 0xB10C)),
            ];
            let exponents: Vec<u64> = vec![
                0,
                1,
                2,
                3,
                W / 4,
                W / 2,
                W - 3,
                W - 2,
                W - 1,
                W,
                W + 1,
                2 * W - 1,
                2 * W,
                2 * W + 1,
                n / 2,
                n - 1,
                n,
                n + 1,
                2 * n - 2,
                2 * n - 1,
                2 * n,
                2 * n + 1,
                4 * n + 5,
            ];
            for b in &operands {
                let v = r.pack(b);
                for &t in &exponents {
                    let x = r.rot(b, t);
                    for a in &operands {
                        let (mut u, mut v) = (r.pack(a), v.clone());
                        let (mut tmp, mut unit) = scratch(s);
                        butterfly(&mut u, &mut v, t, &mut tmp, &mut unit);
                        let want_u = (a + &x) % &r.m;
                        let want_v = (a + &r.m - &x) % &r.m;
                        assert_eq!(r.unpack(&u), want_u, "u' a={a} b={b} t={t} (s={s})");
                        assert_eq!(r.unpack(&v), want_v, "v' a={a} b={b} t={t} (s={s})");
                    }
                }
            }
        }
    }
}
