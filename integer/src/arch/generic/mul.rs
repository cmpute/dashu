//! Portable multiply-accumulate kernels, the generic counterparts of the
//! architecture-specific kernels such as the x86-64 ADX sweeps.
//!
//! Each kernel sweeps `words` once, consuming one or more multiplier words per
//! pass; the operation modules keep the dispatch and length thresholds.

use crate::{
    arch::word::Word,
    math,
    primitive::{extend_word, split_dword},
};

/// Min length for which the manually unrolled 8-word sweep of the add kernel
/// wins over the plain scalar loop: the win starts firmly at 12 words. Below
/// it the chunks_exact setup dominates and the scalar loop is kept.
const UNROLL_ADD_MIN_LEN: usize = 12;

/// Min length for the unrolled sweep of the sub kernel: its extra borrow chain
/// makes the scalar loop costlier, so the unrolled sweep already wins from
/// 8 words.
const UNROLL_SUB_MIN_LEN: usize = 8;

/// Min length for unrolling the single-word kernels: their tighter scalar loop
/// stays ahead up to ~24 words, the unrolled sweep pulls ahead from ~32.
const UNROLL_WORD_MIN_LEN: usize = 32;

/// One word of the sweep `words[k] += rhs[k] * (mult0 + mult1 * B)`; updates the two
/// carry accumulators in place. Shared by the scalar, unrolled-chunk and tail
/// loops so all sweeps stay arithmetically identical.
#[inline(always)]
fn add_mul_dword_step(
    x: &mut Word,
    y: Word,
    mult0: Word,
    mult1: Word,
    carry_lo: &mut Word,
    carry_hi: &mut Word,
) {
    (*x, *carry_lo) = math::mul_add_2carry(y, mult0, *x, *carry_lo);
    (*carry_lo, *carry_hi) = math::mul_add_2carry(y, mult1, *carry_lo, *carry_hi);
}

/// One word of the sweep `words[k] -= rhs[k] * (mult0 + mult1 * B)`; see
/// [`add_mul_dword_step`].
#[inline(always)]
fn sub_mul_dword_step(
    x: &mut Word,
    y: Word,
    mult0: Word,
    mult1: Word,
    carry_lo: &mut Word,
    carry_hi: &mut Word,
    borrow: &mut Word,
) {
    let (prod_word, carry_a) = math::mul_add_carry(y, mult0, *carry_lo);
    (*carry_lo, *carry_hi) = math::mul_add_2carry(y, mult1, carry_a, *carry_hi);
    let (t, b1) = (*x).overflowing_sub(prod_word);
    let (t, b2) = t.overflowing_sub(*borrow);
    *x = t;
    *borrow = Word::from(b1 | b2);
}

/// One word of the sweep `words[k] += mult * rhs[k]`.
#[inline(always)]
fn add_mul_word_step(x: &mut Word, y: Word, mult: Word, carry: &mut Word) {
    let (v_lo, v_hi) = math::mul_add_2carry(mult, y, *x, *carry);
    *x = v_lo;
    *carry = v_hi;
}

/// One word of the sweep `words[k] -= mult * rhs[k]` in the `carry_plus_max`
/// representation (see [`sub_mul_word`]).
#[inline(always)]
fn sub_mul_word_step(x: &mut Word, y: Word, mult: Word, borrow: &mut Word) {
    // x -= mult * y + borrow (mod 2^64); the borrow accumulates the high half
    // of the product plus the subtraction underflows. The wrap-around form
    // keeps the per-word dependency to two single-word subtractions instead
    // of a double-word offset-carry chain.
    let (plo, phi) = split_dword(extend_word(mult) * extend_word(y));
    let (v, under1) = x.overflowing_sub(plo);
    let (v, under2) = v.overflowing_sub(*borrow);
    *x = v;
    *borrow = phi + under1 as Word + under2 as Word;
}

/// `words[k] += mult * rhs[k]` for all `k`; returns the carry into position `words.len()`.
#[inline]
pub(crate) fn add_mul_word(words: &mut [Word], mult: Word, rhs: &[Word]) -> Word {
    debug_assert!(words.len() == rhs.len());

    let mut carry: Word = 0;
    if words.len() < UNROLL_WORD_MIN_LEN {
        for (a, b) in words.iter_mut().zip(rhs.iter()) {
            add_mul_word_step(a, *b, mult, &mut carry);
        }
        return carry;
    }
    // Unroll 8 words per iteration to amortize loop overhead on long sweeps.
    let mut w_chunks = words.chunks_exact_mut(8);
    let mut r_chunks = rhs.chunks_exact(8);
    for (wc, rc) in (&mut w_chunks).zip(&mut r_chunks) {
        for j in 0..8 {
            add_mul_word_step(&mut wc[j], rc[j], mult, &mut carry);
        }
    }
    for (a, b) in w_chunks
        .into_remainder()
        .iter_mut()
        .zip(r_chunks.remainder().iter())
    {
        add_mul_word_step(a, *b, mult, &mut carry);
    }
    carry
}

/// `words[k] -= mult * rhs[k]` for all `k`; returns the borrow out of position `words.len()`.
///
/// The borrow is the amount still owed above the sweep: the true value is
/// `words - mult * rhs = words' - borrow * B^n` for the updated `words'` and `B = 2^64`.
#[inline]
pub(crate) fn sub_mul_word(words: &mut [Word], mult: Word, rhs: &[Word]) -> Word {
    debug_assert!(words.len() == rhs.len());

    // a[i] -= mult * b[i] + borrow (mod 2^64), with the borrow accumulating
    // the high half of the product plus the subtraction underflows. The
    // wrap-around subtraction keeps the per-word dependency to two
    // single-word subtractions instead of a double-word offset-carry chain.
    let mut borrow = 0;
    if words.len() < UNROLL_WORD_MIN_LEN {
        for (a, b) in words.iter_mut().zip(rhs.iter()) {
            sub_mul_word_step(a, *b, mult, &mut borrow);
        }
        return borrow;
    }
    let mut w_chunks = words.chunks_exact_mut(8);
    let mut r_chunks = rhs.chunks_exact(8);
    for (wc, rc) in (&mut w_chunks).zip(&mut r_chunks) {
        for j in 0..8 {
            sub_mul_word_step(&mut wc[j], rc[j], mult, &mut borrow);
        }
    }
    for (a, b) in w_chunks
        .into_remainder()
        .iter_mut()
        .zip(r_chunks.remainder().iter())
    {
        sub_mul_word_step(a, *b, mult, &mut borrow);
    }
    borrow
}

/// `words[k] += rhs[k] * (mult0 + mult1 * B)`; returns the two words above the sweep.
///
/// One sweep runs per multiplier word, the second offset by one word so that its
/// products land one position higher. Both carries leave at position `n`, where the
/// last product of the second sweep lands as well.
///
/// `#[inline(always)]` so the body is re-code-generated under each caller's target
/// features: the portable call site emits plain `mul`, while the x86-64 BMI2 wrapper
/// emits `mulx`. Writing the arithmetic once guarantees the two builds can never
/// diverge.
#[inline(always)]
pub(crate) fn add_mul_dword(
    words: &mut [Word],
    rhs: &[Word],
    mult0: Word,
    mult1: Word,
) -> (Word, Word) {
    debug_assert!(words.len() == rhs.len());
    let mut carry_lo: Word = 0;
    let mut carry_hi: Word = 0;
    if words.len() < UNROLL_ADD_MIN_LEN {
        for (x, &y) in words.iter_mut().zip(rhs.iter()) {
            add_mul_dword_step(x, y, mult0, mult1, &mut carry_lo, &mut carry_hi);
        }
        return (carry_lo, carry_hi);
    }
    // Unroll 8 words per iteration to amortize loop overhead over the two
    // carry chains.
    let mut w_chunks = words.chunks_exact_mut(8);
    let mut r_chunks = rhs.chunks_exact(8);
    for (wc, rc) in (&mut w_chunks).zip(&mut r_chunks) {
        for j in 0..8 {
            add_mul_dword_step(&mut wc[j], rc[j], mult0, mult1, &mut carry_lo, &mut carry_hi);
        }
    }
    for (x, &y) in w_chunks
        .into_remainder()
        .iter_mut()
        .zip(r_chunks.remainder().iter())
    {
        add_mul_dword_step(x, y, mult0, mult1, &mut carry_lo, &mut carry_hi);
    }
    (carry_lo, carry_hi)
}

/// `words[k] -= rhs[k] * (mult0 + mult1 * B)`; returns the two words still owed above
/// the sweep, to be subtracted from `words[n..]`.
///
/// See [`add_mul_dword`] for why the body is `#[inline(always)]`.
#[inline(always)]
pub(crate) fn sub_mul_dword(
    words: &mut [Word],
    rhs: &[Word],
    mult0: Word,
    mult1: Word,
) -> (Word, Word) {
    debug_assert!(words.len() == rhs.len());
    let mut carry_lo: Word = 0;
    let mut carry_hi: Word = 0;
    let mut borrow: Word = 0;
    if words.len() < UNROLL_SUB_MIN_LEN {
        for (x, &y) in words.iter_mut().zip(rhs.iter()) {
            sub_mul_dword_step(x, y, mult0, mult1, &mut carry_lo, &mut carry_hi, &mut borrow);
        }
        let (lo, overflow) = carry_lo.overflowing_add(borrow);
        return (lo, carry_hi.wrapping_add(overflow as Word));
    }
    let mut w_chunks = words.chunks_exact_mut(8);
    let mut r_chunks = rhs.chunks_exact(8);
    for (wc, rc) in (&mut w_chunks).zip(&mut r_chunks) {
        for j in 0..8 {
            sub_mul_dword_step(
                &mut wc[j],
                rc[j],
                mult0,
                mult1,
                &mut carry_lo,
                &mut carry_hi,
                &mut borrow,
            );
        }
    }
    for (x, &y) in w_chunks
        .into_remainder()
        .iter_mut()
        .zip(r_chunks.remainder().iter())
    {
        sub_mul_dword_step(x, y, mult0, mult1, &mut carry_lo, &mut carry_hi, &mut borrow);
    }
    let (lo, overflow) = carry_lo.overflowing_add(borrow);
    (lo, carry_hi.wrapping_add(overflow as Word))
}

/// One word of the sweep `words[k] += rhs[k] * (q0 + q1*B + q2*B^2 + q3*B^3)`;
/// the four carry words shift one column per row of the product, exactly like
/// two chained [`add_mul_dword_step`]s.
#[inline(always)]
fn add_mul_qword_step(
    x: &mut Word,
    y: Word,
    q0: Word,
    q1: Word,
    q2: Word,
    q3: Word,
    c: &mut [Word; 4],
) {
    (*x, c[0]) = math::mul_add_2carry(y, q0, *x, c[0]);
    (c[0], c[1]) = math::mul_add_2carry(y, q1, c[0], c[1]);
    (c[1], c[2]) = math::mul_add_2carry(y, q2, c[1], c[2]);
    (c[2], c[3]) = math::mul_add_2carry(y, q3, c[2], c[3]);
}

/// `words[k] += rhs[k] * (q0 + q1*B + q2*B^2 + q3*B^3)`; returns the four carry
/// words, which the caller adds to `words[n..]`.
#[inline]
pub(crate) fn add_mul_qword(words: &mut [Word], rhs: &[Word], q: [Word; 4]) -> [Word; 4] {
    debug_assert!(words.len() == rhs.len());
    let mut c = [0 as Word; 4];
    if words.len() < UNROLL_ADD_MIN_LEN {
        for (x, &y) in words.iter_mut().zip(rhs.iter()) {
            add_mul_qword_step(x, y, q[0], q[1], q[2], q[3], &mut c);
        }
        return c;
    }
    let mut w_chunks = words.chunks_exact_mut(8);
    let mut r_chunks = rhs.chunks_exact(8);
    for (wc, rc) in (&mut w_chunks).zip(&mut r_chunks) {
        for j in 0..8 {
            add_mul_qword_step(&mut wc[j], rc[j], q[0], q[1], q[2], q[3], &mut c);
        }
    }
    for (x, &y) in w_chunks
        .into_remainder()
        .iter_mut()
        .zip(r_chunks.remainder().iter())
    {
        add_mul_qword_step(x, y, q[0], q[1], q[2], q[3], &mut c);
    }
    c
}
