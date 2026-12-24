//! Simple multiplication algorithm.

use crate::{
    add,
    arch::word::{SignedWord, Word},
    math,
    memory::Memory,
    mul::helpers,
    primitive::{double_word, extend_word, split_dword},
    Sign::{self, *},
};

/// Split larger length into chunks of CHUNK_LEN..2 * CHUNK_LEN for memory locality.
pub const CHUNK_LEN: usize = 1024;

/// Max supported Smaller factor length.
pub const MAX_SMALLER_LEN: usize = CHUNK_LEN;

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

/// Min length for the single-word kernels to take the x86-64 assembly sweep (see
/// [`crate::arch::adx`]). Below it the two break even: the saving of about two cycles per column (on
/// Zen 3) is eaten by the feature probe, the call and the sweep's own setup; from 4
/// words on the sweep wins, 1.3x at first and 2.2x at 256 words.
#[cfg(all(target_arch = "x86_64", not(any(force_bits = "16", force_bits = "32"))))]
const THRESHOLD_ADX_WORD_MIN_LEN: usize = 4;

/// Min length for the two-word add kernel to take the x86-64 assembly path: two row
/// sweeps plus the carry composition, so the break-even sits higher than for one word.
#[cfg(all(target_arch = "x86_64", not(any(force_bits = "16", force_bits = "32"))))]
const THRESHOLD_ADX_DWORD_ADD_MIN_LEN: usize = 8;

/// Min length for the two-word sub kernel to take the x86-64 assembly path. Its
/// assembly sweep is slower than the add sweep (one more instruction per column), so
/// it breaks even later.
#[cfg(all(target_arch = "x86_64", not(any(force_bits = "16", force_bits = "32"))))]
const THRESHOLD_ADX_DWORD_SUB_MIN_LEN: usize = 16;

/// Min length for the four-word kernel to take the x86-64 assembly sweep.
#[cfg(all(target_arch = "x86_64", not(any(force_bits = "16", force_bits = "32"))))]
const THRESHOLD_ADX_QWORD_MIN_LEN: usize = 10;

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
/// representation (see [`sub_mul_word_same_len_in_place`]).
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

/// words += mult * rhs
///
/// On x86-64 (64-bit words) this dispatches at runtime to the assembly sweep (see
/// [`crate::arch::adx`]) from its calibrated length threshold on when the CPU supports BMI2 and ADX
/// (probed under `std`, or known at compile time with those features enabled). Other
/// targets and shorter sweeps use the portable loop.
///
/// Returns carry.
#[must_use]
pub fn add_mul_word_same_len_in_place(words: &mut [Word], mult: Word, rhs: &[Word]) -> Word {
    assert!(words.len() == rhs.len());
    if mult == 0 {
        return 0;
    }

    #[cfg(all(target_arch = "x86_64", not(any(force_bits = "16", force_bits = "32"))))]
    if words.len() >= THRESHOLD_ADX_WORD_MIN_LEN {
        if let Some(carry) = crate::arch::adx::try_add_mul_word(words, mult, rhs) {
            return carry;
        }
    }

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

/// words += mult * rhs
///
/// The sweep over `rhs` runs through [`add_mul_word_same_len_in_place`] and takes the
/// x86-64 assembly kernel where available; only the tail beyond `rhs.len()` is added
/// portably.
///
/// Returns carry.
#[must_use]
pub fn add_mul_word_in_place(words: &mut [Word], mult: Word, rhs: &[Word]) -> Word {
    assert!(words.len() >= rhs.len());
    if mult == 0 {
        return 0;
    }

    let n = rhs.len();
    let mut carry = add_mul_word_same_len_in_place(&mut words[..n], mult, rhs);
    if words.len() > n {
        carry = Word::from(add::add_word_in_place(&mut words[n..], carry));
    }
    carry
}

/// words -= mult * rhs
///
/// On x86-64 (64-bit words) this dispatches at runtime to the assembly sweep (see
/// [`crate::arch::adx`]) from its calibrated length threshold on when the CPU supports BMI2 and ADX
/// (probed under `std`, or known at compile time with those features enabled). Other
/// targets and shorter sweeps use the portable loop.
///
/// Returns borrow.
#[must_use]
pub fn sub_mul_word_same_len_in_place(words: &mut [Word], mult: Word, rhs: &[Word]) -> Word {
    assert!(words.len() == rhs.len());
    if mult == 0 {
        return 0;
    }

    #[cfg(all(target_arch = "x86_64", not(any(force_bits = "16", force_bits = "32"))))]
    if words.len() >= THRESHOLD_ADX_WORD_MIN_LEN {
        if let Some(borrow) = crate::arch::adx::try_sub_mul_word(words, mult, rhs) {
            return borrow;
        }
    }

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

/// c += sign * a * b
/// Simple method: O(a.len() * b.len()).
///
/// Returns carry.
pub fn add_signed_mul(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    memory: &mut Memory,
) -> SignedWord {
    debug_assert!(a.len() >= b.len() && c.len() == a.len() + b.len());
    debug_assert!(b.len() <= MAX_SMALLER_LEN);
    if a.len() <= CHUNK_LEN {
        add_signed_mul_chunk(c, sign, a, b, memory)
    } else {
        helpers::add_signed_mul_split_into_chunks(
            c,
            sign,
            a,
            b,
            CHUNK_LEN,
            memory,
            true,
            add_signed_mul_chunk,
        )
    }
}

/// c += sign * a * b
/// Simple method: O(a.len() * b.len()).
///
/// Returns carry.
pub fn add_signed_mul_same_len(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    memory: &mut Memory,
) -> SignedWord {
    debug_assert!(a.len() == b.len() && c.len() == a.len() + b.len());
    debug_assert!(b.len() <= MAX_SMALLER_LEN);
    add_signed_mul_chunk(c, sign, a, b, memory)
}

/// c += sign * a * b
/// Simple method: O(a.len() * b.len()).
///
/// Returns carry.
fn add_signed_mul_chunk(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    _memory: &mut Memory,
) -> SignedWord {
    debug_assert!(a.len() >= b.len() && c.len() == a.len() + b.len());
    debug_assert!(a.len() <= CHUNK_LEN);

    match sign {
        Positive => SignedWord::from(add_mul_chunk(c, a, b)),
        Negative => -SignedWord::from(sub_mul_chunk(c, a, b)),
    }
}

/// `words[..n] += rhs[..n] * (mult0 + mult1 * B)`, where `n == rhs.len()`.
///
/// It consumes two multiplier words per sweep over `rhs`, so the accumulator
/// word `words[k]` is loaded and stored once per two multiplier words instead
/// of once per word. This halves the memory traffic on `words` and exposes two
/// independent multiply chains.
///
/// Only `words[..n]` is modified. The two extra high words of the product
/// (the carries out of columns `n` and `n + 1`) are returned as
/// `(carry_lo, carry_hi)`, to be accumulated by the caller at `words[n]`
/// and `words[n + 1]`.
///
/// On x86-64 (64-bit words) this first dispatches at runtime to the assembly sweep
/// (see [`crate::arch::adx`]) from its calibrated length threshold on when the CPU supports BMI2
/// and ADX. Below that threshold (or without ADX) it dispatches at runtime to a BMI2
/// build of the identical arithmetic under `std`; LLVM then lowers the widening
/// multiplies to `mulx` (which leaves the flags untouched) and unrolls the loop,
/// without changing the result. This lets a portable baseline binary use `mulx` on
/// modern CPUs. If the crate is itself built with BMI2 (e.g. `-C target-cpu=native`
/// or `-C target-cpu=x86-64-v3`), the portable build already lowers to `mulx`, so the
/// runtime check is skipped entirely.
#[inline]
pub fn add_mul_dword_same_len_in_place(
    words: &mut [Word],
    rhs: &[Word],
    mult0: Word,
    mult1: Word,
) -> (Word, Word) {
    assert_eq!(words.len(), rhs.len());
    #[cfg(all(target_arch = "x86_64", not(any(force_bits = "16", force_bits = "32"))))]
    if words.len() >= THRESHOLD_ADX_DWORD_ADD_MIN_LEN {
        if let Some(carry) = crate::arch::adx::try_add_mul_dword(words, rhs, mult0, mult1) {
            return carry;
        }
    }

    // Crate already built with BMI2: `_impl` itself uses `mulx`, skip the check.
    #[cfg(target_feature = "bmi2")]
    {
        add_mul_dword_same_len_in_place_impl(words, rhs, mult0, mult1)
    }
    // Otherwise detect BMI2 at runtime so a baseline binary still uses `mulx`.
    #[cfg(not(target_feature = "bmi2"))]
    {
        #[cfg(all(target_arch = "x86_64", feature = "std"))]
        if std::is_x86_feature_detected!("bmi2") {
            // SAFETY: `bmi2` support was just confirmed at runtime.
            return unsafe { add_mul_dword_same_len_in_place_bmi2(words, rhs, mult0, mult1) };
        }
        add_mul_dword_same_len_in_place_impl(words, rhs, mult0, mult1)
    }
}

/// Shared body of [`add_mul_dword_same_len_in_place`] and its BMI2 build.
///
/// `#[inline(always)]` so the body is re-code-generated under each caller's
/// target features: the portable call site emits plain `mul`, while the BMI2
/// wrapper below emits `mulx`. Writing the arithmetic once guarantees the two
/// builds can never diverge.
#[inline(always)]
fn add_mul_dword_same_len_in_place_impl(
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

/// BMI2/`mulx` build of [`add_mul_dword_same_len_in_place_impl`].
///
/// Only called from the baseline dispatch path. When the crate is itself built
/// with BMI2 the dispatch short-circuits straight to `_impl` (which already uses
/// `mulx`), so this wrapper is then unused and dropped by the linker.
#[cfg(all(target_arch = "x86_64", feature = "std"))]
#[cfg_attr(target_feature = "bmi2", allow(dead_code))]
#[target_feature(enable = "bmi2")]
#[inline]
unsafe fn add_mul_dword_same_len_in_place_bmi2(
    words: &mut [Word],
    rhs: &[Word],
    mult0: Word,
    mult1: Word,
) -> (Word, Word) {
    add_mul_dword_same_len_in_place_impl(words, rhs, mult0, mult1)
}

/// `words += rhs * (q0 + q1*B + q2*B^2 + q3*B^3)`, where `n == rhs.len()`.
///
/// Four-word-multiplier sibling of [`add_mul_dword_same_len_in_place`]: the four
/// product rows fold through one carry chain per column (`c0..=c3`), so one pass
/// over `words` consumes four multiplier words — the shape the fused REDC's
/// four-word-quotient passes run on. Returns the four-word carry, which the
/// caller adds to `words[n..]` (its propagation may take a further carry word).
///
/// On x86-64 (64-bit words) this dispatches at runtime to the assembly sweep (see
/// [`crate::arch::adx`]) from its calibrated length threshold on when the CPU supports BMI2 and ADX
/// (probed under `std`, or known at compile time with those features enabled). Other
/// targets and shorter sweeps use the portable loop.
#[inline]
pub fn add_mul_qword_same_len_in_place(
    words: &mut [Word],
    rhs: &[Word],
    mult0: Word,
    mult1: Word,
    mult2: Word,
    mult3: Word,
) -> [Word; 4] {
    assert_eq!(words.len(), rhs.len());
    #[cfg(all(target_arch = "x86_64", not(any(force_bits = "16", force_bits = "32"))))]
    if words.len() >= THRESHOLD_ADX_QWORD_MIN_LEN {
        if let Some(carry) =
            crate::arch::adx::try_add_mul_qword(words, rhs, [mult0, mult1, mult2, mult3])
        {
            return carry;
        }
    }

    let mut c = [0 as Word; 4];
    if words.len() < UNROLL_ADD_MIN_LEN {
        for (x, &y) in words.iter_mut().zip(rhs.iter()) {
            add_mul_qword_step(x, y, mult0, mult1, mult2, mult3, &mut c);
        }
        return c;
    }
    let mut w_chunks = words.chunks_exact_mut(8);
    let mut r_chunks = rhs.chunks_exact(8);
    for (wc, rc) in (&mut w_chunks).zip(&mut r_chunks) {
        for j in 0..8 {
            add_mul_qword_step(&mut wc[j], rc[j], mult0, mult1, mult2, mult3, &mut c);
        }
    }
    for (x, &y) in w_chunks
        .into_remainder()
        .iter_mut()
        .zip(r_chunks.remainder().iter())
    {
        add_mul_qword_step(x, y, mult0, mult1, mult2, mult3, &mut c);
    }
    c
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

/// c += a * b
/// Simple method: O(a.len() * b.len()).
///
/// Returns carry.
fn add_mul_chunk(c: &mut [Word], a: &[Word], b: &[Word]) -> bool {
    debug_assert!(a.len() >= b.len() && c.len() == a.len() + b.len());
    debug_assert!(a.len() < 2 * CHUNK_LEN);
    let n = a.len();
    let mut overflow = false;
    let mut i = 0;

    // Consume the multiplier two words at a time via the add_mul_dword_same_len_in_place kernel.
    let mut pairs = b.chunks_exact(2);
    for pair in &mut pairs {
        let (carry_lo, carry_hi) =
            add_mul_dword_same_len_in_place(&mut c[i..i + n], a, pair[0], pair[1]);
        overflow |= add::add_dword_in_place(&mut c[i + n..], double_word(carry_lo, carry_hi));
        i += 2;
    }

    // Handle the leftover odd multiplier word with a plain add_mul_word_same_len_in_place.
    if let &[m] = pairs.remainder() {
        let carry_word = add_mul_word_same_len_in_place(&mut c[i..i + n], m, a);
        overflow |= add::add_word_in_place(&mut c[i + n..], carry_word);
    }

    overflow
}

/// `words[..n] -= rhs[..n] * (mult0 + mult1 * B)`, where `n == rhs.len()`.
///
/// This function is the analogue of [`add_mul_dword_same_len_in_place`]: the product limbs
/// of `rhs * (mult0 + mult1 * B)` are formed with the same two-multiplier-per-sweep
/// carry recurrence (here with a zero accumulator), and subtracted from `words` in
/// the same pass, so `words[k]` is touched once per two multiplier words.
///
/// Only `words[..n]` is modified. `borrow` from the low subtraction is folded into
/// `carry_lo`, so the caller only needs [`add::sub_dword_in_place`] on the returned
/// `(carry_lo, carry_hi)`.
///
/// On x86-64 (64-bit words) this dispatches at runtime to the assembly sweep (see
/// [`crate::arch::adx`]) from its calibrated length threshold on when the CPU supports BMI2 and ADX
/// (probed under `std`, or known at compile time with those features enabled). Below
/// that threshold (or without ADX) it dispatches at runtime to a BMI2 build of the
/// identical arithmetic under `std`.
#[inline]
pub fn sub_mul_dword_same_len_in_place(
    words: &mut [Word],
    rhs: &[Word],
    mult0: Word,
    mult1: Word,
) -> (Word, Word) {
    assert_eq!(words.len(), rhs.len());
    #[cfg(all(target_arch = "x86_64", not(any(force_bits = "16", force_bits = "32"))))]
    if words.len() >= THRESHOLD_ADX_DWORD_SUB_MIN_LEN {
        if let Some(carry) = crate::arch::adx::try_sub_mul_dword(words, rhs, mult0, mult1) {
            return carry;
        }
    }

    // Crate already built with BMI2: `_impl` itself uses `mulx`, skip the check.
    #[cfg(target_feature = "bmi2")]
    {
        sub_mul_dword_same_len_in_place_impl(words, rhs, mult0, mult1)
    }
    // Otherwise detect BMI2 at runtime so a baseline binary still uses `mulx`.
    #[cfg(not(target_feature = "bmi2"))]
    {
        #[cfg(all(target_arch = "x86_64", feature = "std"))]
        if std::is_x86_feature_detected!("bmi2") {
            // SAFETY: `bmi2` support was just confirmed at runtime.
            return unsafe { sub_mul_dword_same_len_in_place_bmi2(words, rhs, mult0, mult1) };
        }
        sub_mul_dword_same_len_in_place_impl(words, rhs, mult0, mult1)
    }
}

/// Shared body of [`sub_mul_dword_same_len_in_place`] and its BMI2 build; see
/// [`add_mul_dword_same_len_in_place_impl`] for why it is `#[inline(always)]`.
#[inline(always)]
fn sub_mul_dword_same_len_in_place_impl(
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

/// BMI2/`mulx` build of [`sub_mul_dword_same_len_in_place_impl`]; see
/// [`add_mul_dword_same_len_in_place_bmi2`] for the dead-code allowance.
#[cfg(all(target_arch = "x86_64", feature = "std"))]
#[cfg_attr(target_feature = "bmi2", allow(dead_code))]
#[target_feature(enable = "bmi2")]
#[inline]
unsafe fn sub_mul_dword_same_len_in_place_bmi2(
    words: &mut [Word],
    rhs: &[Word],
    mult0: Word,
    mult1: Word,
) -> (Word, Word) {
    sub_mul_dword_same_len_in_place_impl(words, rhs, mult0, mult1)
}

/// c -= a * b
/// Simple method: O(a.len() * b.len()).
///
/// Returns borrow.
fn sub_mul_chunk(c: &mut [Word], a: &[Word], b: &[Word]) -> bool {
    debug_assert!(a.len() >= b.len() && c.len() == a.len() + b.len());
    debug_assert!(a.len() < 2 * CHUNK_LEN);
    let n = a.len();
    let mut borrow_out = false;
    let mut i = 0;

    // Consume the multiplier two words at a time via the sub_mul_dword_same_len_in_place kernel.
    let mut pairs = b.chunks_exact(2);
    for pair in &mut pairs {
        let (carry_lo, carry_hi) =
            sub_mul_dword_same_len_in_place(&mut c[i..i + n], a, pair[0], pair[1]);
        borrow_out |= add::sub_dword_in_place(&mut c[i + n..], double_word(carry_lo, carry_hi));
        i += 2;
    }

    // Handle the leftover odd multiplier word with the single-word sub kernel.
    if let &[m] = pairs.remainder() {
        let borrow_word = sub_mul_word_same_len_in_place(&mut c[i..i + n], m, a);
        borrow_out |= add::sub_word_in_place(&mut c[i + n..], borrow_word);
    }

    borrow_out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::arch::word::Word;
    use alloc::vec::Vec;

    /// Independent reference for `words[..n] += rhs[..n] * (m0 + m1 * B)` (B = 2^Word::BITS),
    /// returning the full `n + 2` result limbs (low `n` are the updated words, the top two are
    /// the carry-out pair). Works for any `Word` width (16/32/64-bit).
    fn add_mul_dword_ref(words: &[Word], rhs: &[Word], m0: Word, m1: Word) -> Vec<Word> {
        let n = rhs.len();
        let bits = Word::BITS as usize;
        let lo = (1u128 << bits) - 1; // mask for the low `bits` of a limb
                                      // Accumulate in u128 (Word is at most u64, so two-word products fit with carry room).
        let mut col: Vec<u128> = (0..n + 2)
            .map(|i| if i < n { words[i] as u128 } else { 0 })
            .collect();
        for i in 0..n {
            let a = rhs[i] as u128 * m0 as u128;
            col[i] += a & lo;
            col[i + 1] += a >> bits;
            let b = rhs[i] as u128 * m1 as u128;
            col[i + 1] += b & lo;
            col[i + 2] += b >> bits;
        }
        let mut carry: u128 = 0;
        for v in col.iter_mut() {
            let s = *v + carry;
            carry = s >> bits; // the high part propagates to the next limb
            *v = s; // the low `bits` are extracted below
        }
        assert_eq!(carry, 0);
        col.iter().map(|&c| c as Word).collect()
    }

    /// Deterministic word patterns: zero, all-ones, alternating bits and a
    /// sparse carry-chain-like pattern.
    fn pattern_words(n: usize, kind: usize, step: u64) -> Vec<Word> {
        (0..n)
            .map(|i| match kind {
                0 => 0,
                1 => Word::MAX,
                2 => {
                    if i % 2 == 0 {
                        (Word::MAX / 3) as Word
                    } else {
                        (Word::MAX / 3 * 2) as Word
                    }
                }
                3 => {
                    if i + 1 == n {
                        Word::MAX
                    } else {
                        0
                    }
                }
                _ => (i as u64 + 1)
                    .wrapping_mul(step)
                    .wrapping_add(kind as u64)
                    .wrapping_mul(0x9e37_79b9_7f4a_7c15)
                    .rotate_left(13) as Word,
            })
            .collect()
    }

    const LENGTHS: &[usize] = &[0, 1, 2, 3, 7, 11, 12, 13, 19, 20, 24, 31, 32, 33, 40];

    #[test]
    fn add_mul_dword_matches_reference_and_bmi2() {
        for (li, &n) in LENGTHS.iter().enumerate() {
            for kind in 0..5usize {
                let words =
                    pattern_words(n, kind, 0x1234_5678_9abc_def0u64.wrapping_add(li as u64));
                let rhs = pattern_words(n, (kind + 2) % 5, 0xdead_beef_cafe_babeu64);
                let m0 = pattern_words(1, (kind + 1) % 5, 0x1111_2222_3333_4444u64)[0];
                let m1 = pattern_words(1, (kind + 3) % 5, 0x5555_6666_7777_8888u64)[0];

                let expected = add_mul_dword_ref(&words, &rhs, m0, m1);

                let mut w = words.clone();
                let (cl, ch) = add_mul_dword_same_len_in_place_impl(&mut w, &rhs, m0, m1);
                assert_eq!(&w[..], &expected[..n], "portable words mismatch n={n} kind={kind}");
                assert_eq!(cl, expected[n], "portable carry_lo mismatch n={n} kind={kind}");
                assert_eq!(ch, expected[n + 1], "portable carry_hi mismatch n={n} kind={kind}");

                #[cfg(all(target_arch = "x86_64", feature = "std"))]
                {
                    if std::is_x86_feature_detected!("bmi2") {
                        let mut w2 = words;
                        // SAFETY: bmi2 was just confirmed at runtime.
                        let (cl2, ch2) =
                            unsafe { add_mul_dword_same_len_in_place_bmi2(&mut w2, &rhs, m0, m1) };
                        assert_eq!(
                            &w2[..],
                            &expected[..n],
                            "bmi2 words mismatch n={n} kind={kind}"
                        );
                        assert_eq!(cl2, expected[n], "bmi2 carry_lo mismatch n={n} kind={kind}");
                        assert_eq!(
                            ch2,
                            expected[n + 1],
                            "bmi2 carry_hi mismatch n={n} kind={kind}"
                        );
                        assert_eq!(&w[..], &w2[..], "portable != bmi2 words n={n} kind={kind}");
                        assert_eq!(
                            (cl, ch),
                            (cl2, ch2),
                            "portable != bmi2 carries n={n} kind={kind}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn sub_mul_dword_bmi2_matches_portable() {
        for (li, &n) in LENGTHS.iter().enumerate() {
            if n == 0 {
                continue; // the sub kernel requires a non-empty slice
            }
            for kind in 0..5usize {
                let words =
                    pattern_words(n, kind, 0xdead_beef_cafe_babeu64.wrapping_add(li as u64));
                let rhs = pattern_words(n, (kind + 2) % 5, 0x1234_5678_9abc_def0u64);
                let m0 = pattern_words(1, (kind + 1) % 5, 0x1111_2222_3333_4444u64)[0];
                let m1 = pattern_words(1, (kind + 3) % 5, 0x5555_6666_7777_8888u64)[0];

                let mut w_p = words.clone();
                // The portable carries are only compared against the BMI2 kernel below; on
                // targets without that cfg there is nothing to check them against.
                #[cfg(all(target_arch = "x86_64", feature = "std"))]
                let (cl_p, ch_p) = sub_mul_dword_same_len_in_place_impl(&mut w_p, &rhs, m0, m1);
                #[cfg(not(all(target_arch = "x86_64", feature = "std")))]
                sub_mul_dword_same_len_in_place_impl(&mut w_p, &rhs, m0, m1);

                #[cfg(all(target_arch = "x86_64", feature = "std"))]
                {
                    if std::is_x86_feature_detected!("bmi2") {
                        let mut w_b = words;
                        // SAFETY: bmi2 was just confirmed at runtime.
                        let (cl_b, ch_b) =
                            unsafe { sub_mul_dword_same_len_in_place_bmi2(&mut w_b, &rhs, m0, m1) };
                        assert_eq!(
                            &w_p[..],
                            &w_b[..],
                            "sub portable != bmi2 words n={n} kind={kind}"
                        );
                        assert_eq!(
                            (cl_p, ch_p),
                            (cl_b, ch_b),
                            "sub portable != bmi2 carries n={n} kind={kind}"
                        );
                    }
                }
            }
        }
    }
}
