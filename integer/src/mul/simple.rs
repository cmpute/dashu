//! Simple multiplication algorithm.

use crate::{
    add,
    arch::word::{SignedWord, Word},
    memory::Memory,
    mul::helpers,
    primitive::double_word,
    Sign::{self, *},
};

/// Split larger length into chunks of CHUNK_LEN..2 * CHUNK_LEN for memory locality.
pub const CHUNK_LEN: usize = 1024;

/// Max supported Smaller factor length.
pub const MAX_SMALLER_LEN: usize = CHUNK_LEN;

/// Min length for the single-word kernels to take the x86-64 assembly sweep (see
/// [`crate::arch::adx`]). Below it the two break even: the saving of about two cycles per column (on
/// Zen 3) is eaten by the feature probe, the call and the sweep's own setup; from 4
/// words on the sweep wins, 1.3x at first and 2.2x at 256 words.
#[allow(dead_code)]
const THRESHOLD_ADX_WORD_MIN_LEN: usize = 4;

/// Min length for the two-word add kernel to take the x86-64 assembly path: two row
/// sweeps plus the carry composition, so the break-even sits higher than for one word.
#[allow(dead_code)]
const THRESHOLD_ADX_DWORD_ADD_MIN_LEN: usize = 8;

/// Min length for the two-word sub kernel to take the x86-64 assembly path. Its
/// assembly sweep is slower than the add sweep (one more instruction per column), so
/// it breaks even later.
#[allow(dead_code)]
const THRESHOLD_ADX_DWORD_SUB_MIN_LEN: usize = 16;

/// Min length for the four-word kernel to take the x86-64 assembly sweep.
#[allow(dead_code)]
const THRESHOLD_ADX_QWORD_MIN_LEN: usize = 10;

/// words += mult * rhs
///
/// On x86-64 (64-bit words and pointers) this dispatches at runtime to the assembly sweep (see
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

    #[cfg(all(
        target_arch = "x86_64",
        target_pointer_width = "64",
        not(any(force_bits = "16", force_bits = "32"))
    ))]
    if words.len() >= THRESHOLD_ADX_WORD_MIN_LEN {
        if let Some(carry) = crate::arch::adx::try_add_mul_word(words, mult, rhs) {
            return carry;
        }
    }

    crate::arch::generic::mul::add_mul_word(words, mult, rhs)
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
/// On x86-64 (64-bit words and pointers) this dispatches at runtime to the assembly sweep (see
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

    #[cfg(all(
        target_arch = "x86_64",
        target_pointer_width = "64",
        not(any(force_bits = "16", force_bits = "32"))
    ))]
    if words.len() >= THRESHOLD_ADX_WORD_MIN_LEN {
        if let Some(borrow) = crate::arch::adx::try_sub_mul_word(words, mult, rhs) {
            return borrow;
        }
    }

    crate::arch::generic::mul::sub_mul_word(words, mult, rhs)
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
/// On x86-64 (64-bit words and pointers) this first dispatches at runtime to the assembly sweep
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
    #[cfg(all(
        target_arch = "x86_64",
        target_pointer_width = "64",
        not(any(force_bits = "16", force_bits = "32"))
    ))]
    if words.len() >= THRESHOLD_ADX_DWORD_ADD_MIN_LEN {
        if let Some(carry) = crate::arch::adx::try_add_mul_dword(words, rhs, mult0, mult1) {
            return carry;
        }
    }

    // Crate already built with BMI2: `_impl` itself uses `mulx`, skip the check.
    #[cfg(target_feature = "bmi2")]
    {
        crate::arch::generic::mul::add_mul_dword(words, rhs, mult0, mult1)
    }
    // Otherwise detect BMI2 at runtime so a baseline binary still uses `mulx`.
    #[cfg(not(target_feature = "bmi2"))]
    {
        #[cfg(all(target_arch = "x86_64", feature = "std"))]
        if crate::arch::features::has_bmi2() {
            // SAFETY: `bmi2` support was just confirmed at runtime.
            return unsafe { add_mul_dword_same_len_in_place_bmi2(words, rhs, mult0, mult1) };
        }
        crate::arch::generic::mul::add_mul_dword(words, rhs, mult0, mult1)
    }
}

/// BMI2/`mulx` build of [`crate::arch::generic::mul::add_mul_dword`].
///
/// Only called from the baseline dispatch path. When the crate is itself built
/// with BMI2 the dispatch calls the generic kernel directly (which already uses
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
    crate::arch::generic::mul::add_mul_dword(words, rhs, mult0, mult1)
}

/// `words += rhs * (q0 + q1*B + q2*B^2 + q3*B^3)`, where `n == rhs.len()`.
///
/// Four-word-multiplier sibling of [`add_mul_dword_same_len_in_place`]: the four
/// product rows fold through one carry chain per column (`c0..=c3`), so one pass
/// over `words` consumes four multiplier words — the shape the fused REDC's
/// four-word-quotient passes run on. Returns the four-word carry, which the
/// caller adds to `words[n..]` (its propagation may take a further carry word).
///
/// On x86-64 (64-bit words and pointers) this dispatches at runtime to the assembly sweep (see
/// [`crate::arch::adx`]) from its calibrated length threshold on when the CPU supports BMI2 and ADX
/// and the target compiles with SSE2 (the four-word sweep keeps its loop bounds in
/// XMM registers; probed under `std`, or known at compile time with those features
/// enabled). Other targets and shorter sweeps use the portable loop.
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
    #[cfg(all(
        target_arch = "x86_64",
        target_pointer_width = "64",
        not(any(force_bits = "16", force_bits = "32"))
    ))]
    if words.len() >= THRESHOLD_ADX_QWORD_MIN_LEN {
        if let Some(carry) =
            crate::arch::adx::try_add_mul_qword(words, rhs, [mult0, mult1, mult2, mult3])
        {
            return carry;
        }
    }

    crate::arch::generic::mul::add_mul_qword(words, rhs, [mult0, mult1, mult2, mult3])
}

/// Max sweep length (the longer operand's words) at which the chunk loop
/// consumes the multiplier four words at a time; above it the two-word loop
/// takes over (see [`quad_chunk_pass`]).
// Defined on every target, allowed unused where the gate reads it nowhere
// (the x86-64 assembly gate is compiled out).
#[allow(dead_code)]
const THRESHOLD_QUAD_CHUNK_MAX_LEN: usize = 28;

/// Whether the chunk loop consumes the multiplier four words at a time.
///
/// The fused four-word sweep folds the four product rows per column and touches
/// each accumulator word once per four multiplier words; the two-word loop runs
/// the double-word kernel twice per pair (four row sweeps over the
/// accumulator). The choice follows the backends the two kernels reach at this
/// sweep length:
///
/// * the four-word sweep has an assembly build only where BMI2, ADX and SSE2
///   meet, and only from 10 words on ([`THRESHOLD_ADX_QWORD_MIN_LEN`]); there
///   it costs the same per multiply as the four `mulx` row sweeps it replaces
///   and keeps only its saved accumulator traffic, which pays while the sweep
///   is short: measured 0.86-0.96x to 28 words, even at 36-40 and 1.03-1.14x
///   from 48 words on (Zen 3, see the `crossover_add_mul_chunk_width` tuning
///   entry) — the same economics that put the single-word REDC pass in front
///   from 48 words on. Whole products confirm the window (whole monty
///   multiplications measure 1-6% faster from 16 words of operand on; the
///   tiniest shapes lose their few nanoseconds back to layout noise);
/// * where the double-word kernel has a `mulx` build but the four-word kernel
///   does not (BMI2 without ADX — no assembly exists for the latter, and below
///   10 words neither does its length window), the two-word loop stays far
///   ahead;
/// * on the portable kernels the four-word sweep is a measured ~1.1x win at
///   every length (one accumulator pass per four multiplier words instead of
///   four), so it always runs.
#[inline]
fn quad_chunk_pass(n: usize) -> bool {
    // `n` is read only by the x86-64 assembly gate below; the portable
    // fallbacks run the four-word sweep at every length.
    #[cfg(not(all(
        target_arch = "x86_64",
        target_pointer_width = "64",
        not(any(force_bits = "16", force_bits = "32"))
    )))]
    {
        let _ = n;
    }
    #[cfg(all(
        target_arch = "x86_64",
        target_pointer_width = "64",
        not(any(force_bits = "16", force_bits = "32"))
    ))]
    {
        if crate::arch::adx::has_xmm_kernels() {
            // The four-word sweep has its assembly: it outguns the double-word
            // kernel's `mulx` row sweeps only inside the measured window.
            (THRESHOLD_ADX_QWORD_MIN_LEN..=THRESHOLD_QUAD_CHUNK_MAX_LEN).contains(&n)
        } else {
            // The four-word sweep runs portably. It beats the portable
            // double-word kernel at every length, but the double-word kernel
            // runs `mulx` row sweeps wherever BMI2 is available (compile time,
            // or the runtime probe under `std`) — against those the portable
            // four-word loop cannot keep up.
            #[cfg(target_feature = "bmi2")]
            {
                false
            }
            #[cfg(all(not(target_feature = "bmi2"), feature = "std"))]
            {
                !crate::arch::features::has_bmi2()
            }
            // Without `std` there is no runtime probe: the double-word kernel
            // is portable here too, and the four-word sweep beats it portably.
            #[cfg(all(not(target_feature = "bmi2"), not(feature = "std")))]
            {
                true
            }
        }
    }
    #[cfg(not(all(
        target_arch = "x86_64",
        target_pointer_width = "64",
        not(any(force_bits = "16", force_bits = "32"))
    )))]
    {
        true
    }
}

/// c += a * b
/// Simple method: O(a.len() * b.len()).
///
/// Consumes the multiplier four words at a time while the sweep is short (see
/// [`quad_chunk_pass`]), two words at a time otherwise.
///
/// Returns carry.
fn add_mul_chunk(c: &mut [Word], a: &[Word], b: &[Word]) -> bool {
    debug_assert!(a.len() >= b.len() && c.len() == a.len() + b.len());
    debug_assert!(a.len() < 2 * CHUNK_LEN);
    if quad_chunk_pass(a.len()) {
        add_mul_chunk_quad(c, a, b)
    } else {
        add_mul_chunk_pairs(c, a, b)
    }
}

/// c += a * b, consuming the multiplier four words at a time through the fused
/// four-word kernel: one sweep per four multiplier words folds the four product
/// rows per column (the accumulator word is loaded and stored once), and the
/// four-word carry lands at `c[i + n..]`, propagated by the tail add. The
/// multiplier's remainder falls through the two-word and one-word kernels.
///
/// Returns carry.
fn add_mul_chunk_quad(c: &mut [Word], a: &[Word], b: &[Word]) -> bool {
    debug_assert!(a.len() >= b.len() && c.len() == a.len() + b.len());
    debug_assert!(a.len() < 2 * CHUNK_LEN);
    let n = a.len();
    let mut overflow = false;
    let mut i = 0;

    let mut quads = b.chunks_exact(4);
    for quad in &mut quads {
        let carry = add_mul_qword_same_len_in_place(
            &mut c[i..i + n],
            a,
            quad[0],
            quad[1],
            quad[2],
            quad[3],
        );
        // The four-word carry lands in `c[i + n..i + n + 4]`; its propagation
        // may run a further word, out of `c` only past the accumulator's end.
        if add::add_same_len_in_place(&mut c[i + n..i + n + 4], &carry) {
            overflow |= add::add_one_in_place(&mut c[i + n + 4..]);
        }
        i += 4;
    }

    let mut pairs = quads.remainder().chunks_exact(2);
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

/// c += a * b, consuming the multiplier two words at a time (the shape the
/// four-word pass loses to above [`quad_chunk_pass`]'s window).
///
/// Returns carry.
fn add_mul_chunk_pairs(c: &mut [Word], a: &[Word], b: &[Word]) -> bool {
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
/// On x86-64 (64-bit words and pointers) this dispatches at runtime to the assembly sweep (see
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
    #[cfg(all(
        target_arch = "x86_64",
        target_pointer_width = "64",
        not(any(force_bits = "16", force_bits = "32"))
    ))]
    if words.len() >= THRESHOLD_ADX_DWORD_SUB_MIN_LEN {
        if let Some(carry) = crate::arch::adx::try_sub_mul_dword(words, rhs, mult0, mult1) {
            return carry;
        }
    }

    // Crate already built with BMI2: `_impl` itself uses `mulx`, skip the check.
    #[cfg(target_feature = "bmi2")]
    {
        crate::arch::generic::mul::sub_mul_dword(words, rhs, mult0, mult1)
    }
    // Otherwise detect BMI2 at runtime so a baseline binary still uses `mulx`.
    #[cfg(not(target_feature = "bmi2"))]
    {
        #[cfg(all(target_arch = "x86_64", feature = "std"))]
        if crate::arch::features::has_bmi2() {
            // SAFETY: `bmi2` support was just confirmed at runtime.
            return unsafe { sub_mul_dword_same_len_in_place_bmi2(words, rhs, mult0, mult1) };
        }
        crate::arch::generic::mul::sub_mul_dword(words, rhs, mult0, mult1)
    }
}

/// BMI2/`mulx` build of [`crate::arch::generic::mul::sub_mul_dword`]; see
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
    crate::arch::generic::mul::sub_mul_dword(words, rhs, mult0, mult1)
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
    use crate::arch::word::Word;
    use crate::test_utils::pattern_words;
    use alloc::vec;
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

    /// Deterministic word patterns by kind: zero, all-ones, alternating bits,
    /// a sparse carry-chain-like pattern, or the shared dense pattern.
    fn sweep_pattern(n: usize, kind: usize, step: u64) -> Vec<Word> {
        match kind {
            0 => vec![0 as Word; n],
            1 => vec![Word::MAX; n],
            2 => (0..n)
                .map(|i| {
                    if i % 2 == 0 {
                        Word::MAX / 3
                    } else {
                        Word::MAX / 3 * 2
                    }
                })
                .collect(),
            3 => (0..n)
                .map(|i| if i + 1 == n { Word::MAX } else { 0 })
                .collect(),
            _ => pattern_words(n, step),
        }
    }

    const LENGTHS: &[usize] = &[0, 1, 2, 3, 7, 11, 12, 13, 19, 20, 24, 31, 32, 33, 40];

    #[test]
    fn add_mul_dword_matches_reference_and_bmi2() {
        for (li, &n) in LENGTHS.iter().enumerate() {
            for kind in 0..5usize {
                let words =
                    sweep_pattern(n, kind, 0x1234_5678_9abc_def0u64.wrapping_add(li as u64));
                let rhs = sweep_pattern(n, (kind + 2) % 5, 0xdead_beef_cafe_babeu64);
                let m0 = sweep_pattern(1, (kind + 1) % 5, 0x1111_2222_3333_4444u64)[0];
                let m1 = sweep_pattern(1, (kind + 3) % 5, 0x5555_6666_7777_8888u64)[0];

                let expected = add_mul_dword_ref(&words, &rhs, m0, m1);

                let mut w = words.clone();
                let (cl, ch) = crate::arch::generic::mul::add_mul_dword(&mut w, &rhs, m0, m1);
                assert_eq!(&w[..], &expected[..n], "portable words mismatch n={n} kind={kind}");
                assert_eq!(cl, expected[n], "portable carry_lo mismatch n={n} kind={kind}");
                assert_eq!(ch, expected[n + 1], "portable carry_hi mismatch n={n} kind={kind}");

                #[cfg(all(target_arch = "x86_64", feature = "std"))]
                {
                    if crate::arch::features::has_bmi2() {
                        let mut w2 = words;
                        // SAFETY: bmi2 was just confirmed at runtime.
                        let (cl2, ch2) = unsafe {
                            super::add_mul_dword_same_len_in_place_bmi2(&mut w2, &rhs, m0, m1)
                        };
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

    /// The chunk loop's two multiplier-consumption widths agree with each other
    /// and with a schoolbook product, across the four-word pass's gate and every
    /// remainder class of the multiplier length; maximal operands force the tail
    /// adds to propagate and, at the accumulator's end, to overflow out of it.
    #[test]
    fn add_mul_chunk_quad_matches_pairs_and_schoolbook() {
        use super::{add_mul_chunk_pairs, add_mul_chunk_quad};
        use crate::test_utils::schoolbook_mul;

        for &n in &[1usize, 3, 10, 15, 16, 24, 28, 29, 32, 48] {
            for bw in [1usize, 2, 3, 4, 5, 7, 8, 9, 12, 16, 24]
                .into_iter()
                .take_while(|&bw| bw <= n)
            {
                let a = pattern_words(n, 0x0123_4567_89ab_cdef);
                let b = pattern_words(bw, 0xfedc_ba98_7654_3211);
                let expected = schoolbook_mul(&a, &b);

                let mut cq = vec![0 as Word; n + bw];
                let overflow_quad = add_mul_chunk_quad(&mut cq, &a, &b);
                let mut cp = vec![0 as Word; n + bw];
                let overflow_pairs = add_mul_chunk_pairs(&mut cp, &a, &b);
                assert_eq!(cq, expected, "quad schoolbook mismatch n={n} bw={bw}");
                assert_eq!(cp, expected, "pairs schoolbook mismatch n={n} bw={bw}");
                assert!(!overflow_quad, "the product fits n={n} bw={bw}");
                assert_eq!(overflow_quad, overflow_pairs, "overflow flags differ n={n} bw={bw}");
            }
        }

        for &(n, bw) in &[
            (4usize, 4),
            (24, 4),
            (24, 5),
            (24, 8),
            (28, 4),
            (28, 5),
            (28, 8),
        ] {
            let a = vec![Word::MAX; n];
            let b = vec![Word::MAX; bw];
            let mut cq = vec![Word::MAX; n + bw];
            let overflow_quad = add_mul_chunk_quad(&mut cq, &a, &b);
            let mut cp = vec![Word::MAX; n + bw];
            let overflow_pairs = add_mul_chunk_pairs(&mut cp, &a, &b);
            assert_eq!(cq, cp, "max operands mismatch n={n} bw={bw}");
            assert_eq!(overflow_quad, overflow_pairs, "max overflow flags differ n={n} bw={bw}");
            assert!(overflow_quad, "the maximal accumulate overflows n={n} bw={bw}");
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
                    sweep_pattern(n, kind, 0xdead_beef_cafe_babeu64.wrapping_add(li as u64));
                let rhs = sweep_pattern(n, (kind + 2) % 5, 0x1234_5678_9abc_def0u64);
                let m0 = sweep_pattern(1, (kind + 1) % 5, 0x1111_2222_3333_4444u64)[0];
                let m1 = sweep_pattern(1, (kind + 3) % 5, 0x5555_6666_7777_8888u64)[0];

                let mut w_p = words.clone();
                // The portable carries are only compared against the BMI2 kernel below; on
                // targets without that cfg there is nothing to check them against.
                #[cfg(all(target_arch = "x86_64", feature = "std"))]
                let (cl_p, ch_p) = crate::arch::generic::mul::sub_mul_dword(&mut w_p, &rhs, m0, m1);
                #[cfg(not(all(target_arch = "x86_64", feature = "std")))]
                crate::arch::generic::mul::sub_mul_dword(&mut w_p, &rhs, m0, m1);

                #[cfg(all(target_arch = "x86_64", feature = "std"))]
                {
                    if crate::arch::features::has_bmi2() {
                        let mut w_b = words;
                        // SAFETY: bmi2 was just confirmed at runtime.
                        let (cl_b, ch_b) = unsafe {
                            super::sub_mul_dword_same_len_in_place_bmi2(&mut w_b, &rhs, m0, m1)
                        };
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

#[cfg(feature = "tuning")]
pub(crate) mod tuning {
    use super::{
        add, add_mul_dword_same_len_in_place, add_mul_qword_same_len_in_place,
        add_mul_word_same_len_in_place, double_word,
    };
    use crate::{arch::word::Word, test_utils::pattern_words};
    use std::time::Instant;

    /// The chunk loop consuming the multiplier four words at a time: one fused
    /// four-word sweep folds the four product rows per column, and the
    /// four-word carry lands at `c[i + n..]`, to be propagated by the caller.
    fn quad_loop(c: &mut [Word], a: &[Word], b: &[Word]) -> bool {
        let n = a.len();
        let mut overflow = false;
        let mut i = 0;
        let mut quads = b.chunks_exact(4);
        for quad in &mut quads {
            let carry = add_mul_qword_same_len_in_place(
                &mut c[i..i + n],
                a,
                quad[0],
                quad[1],
                quad[2],
                quad[3],
            );
            if add::add_same_len_in_place(&mut c[i + n..i + n + 4], &carry) {
                overflow |= add::add_one_in_place(&mut c[i + n + 4..]);
            }
            i += 4;
        }
        let mut pairs = quads.remainder().chunks_exact(2);
        for pair in &mut pairs {
            let (carry_lo, carry_hi) =
                add_mul_dword_same_len_in_place(&mut c[i..i + n], a, pair[0], pair[1]);
            overflow |= add::add_dword_in_place(&mut c[i + n..], double_word(carry_lo, carry_hi));
            i += 2;
        }
        if let &[m] = pairs.remainder() {
            let carry = add_mul_word_same_len_in_place(&mut c[i..i + n], m, a);
            overflow |= add::add_word_in_place(&mut c[i + n..], carry);
        }
        overflow
    }

    /// The chunk loop consuming the multiplier two words at a time (the shape
    /// the basecase had before the four-word kernel).
    fn pair_loop(c: &mut [Word], a: &[Word], b: &[Word]) -> bool {
        let n = a.len();
        let mut overflow = false;
        let mut i = 0;
        let mut pairs = b.chunks_exact(2);
        for pair in &mut pairs {
            let (carry_lo, carry_hi) =
                add_mul_dword_same_len_in_place(&mut c[i..i + n], a, pair[0], pair[1]);
            overflow |= add::add_dword_in_place(&mut c[i + n..], double_word(carry_lo, carry_hi));
            i += 2;
        }
        if let &[m] = pairs.remainder() {
            let carry = add_mul_word_same_len_in_place(&mut c[i..i + n], m, a);
            overflow |= add::add_word_in_place(&mut c[i + n..], carry);
        }
        overflow
    }

    /// Compare the two multiplier-consumption widths of the schoolbook chunk
    /// loop at the shapes the multiplication ladder's leaves take: balanced
    /// leaves at the basecase threshold, and the unbalanced chunk shapes of the
    /// long-operand loops. Run with:
    ///   cargo bench -p dashu-int --features tuning --bench tuning -- crossover_add_mul_chunk_width
    ///
    /// The leaf-level columns decide the chunk width only together with an
    /// end-to-end check (a whole product pays these loops through Karatsuba and
    /// Toom recursion, whose leaves are what the first four shapes model); the
    /// criterion `modular_pow` and `modular_mul` benches are the end-to-end
    /// cross-check. The portable-kernel columns at the end inform a feature
    /// gate for the four-word path on targets without the assembly sweeps.
    #[allow(clippy::let_underscore_must_use)]
    fn crossover_add_mul_chunk_width() {
        type ChunkLoop = fn(&mut [Word], &[Word], &[Word]) -> bool;
        // Warm the core to its sustained clock (see crossover_redc_mul_low).
        {
            let start = Instant::now();
            let mut acc = 0 as Word;
            while start.elapsed().as_secs_f64() < 2.0 {
                for k in 0..1000 as Word {
                    acc = acc
                        .wrapping_mul(6364136223846793005u64 as Word)
                        .wrapping_add(k);
                }
            }
            std::hint::black_box(acc);
        }

        let shapes: &[(usize, usize)] = &[
            (12, 12),
            (16, 16),
            (20, 20),
            (24, 24),
            (28, 28),
            (32, 32),
            (40, 40),
            (28, 24),
            (36, 24),
            (48, 24),
            (128, 16),
            (256, 24),
            (1024, 16),
        ];
        println!(
            "{:>8} {:>6} {:>12} {:>12} {:>10}",
            "n", "bw", "quad(µs)", "pair(µs)", "quad/pair"
        );
        println!("{}", "-".repeat(52));
        for &(n, bw) in shapes {
            let a = pattern_words(n, 0x0123_4567_89ab_cdef);
            let b = pattern_words(bw, 0xfedc_ba98_7654_3211);
            let pristine = pattern_words(n + bw, 0x5555_5555_5555_5559);
            let iters = (2_000_000 / (n * bw)).max(50);
            let time = |run: ChunkLoop| -> f64 {
                let mut best = f64::MAX;
                for _ in 0..9 {
                    let mut c = pristine.clone();
                    let start = Instant::now();
                    for _ in 0..iters {
                        c.copy_from_slice(&pristine);
                        std::hint::black_box(run(&mut c, &a, &b));
                    }
                    best = best.min(start.elapsed().as_secs_f64() / iters as f64);
                }
                best
            };
            {
                let mut cq = pristine.clone();
                let overflow_quad = quad_loop(&mut cq, &a, &b);
                let mut cp = pristine.clone();
                let overflow_pair = pair_loop(&mut cp, &a, &b);
                assert_eq!(cq, cp, "quad != pair at n={n} bw={bw}");
                assert_eq!(overflow_quad, overflow_pair, "overflow flags differ at n={n} bw={bw}");
            }
            let t_quad = time(quad_loop);
            let t_pair = time(pair_loop);
            println!(
                "{n:>8} {bw:>6} {:>12.2} {:>12.2} {:>10.2}",
                t_quad * 1e6,
                t_pair * 1e6,
                t_quad / t_pair
            );
        }

        // The portable backends, kernels direct (the dispatcher takes these
        // below the assembly's sweep thresholds and on targets without the
        // assembly): one four-word sweep against the two double-word sweeps
        // that consume the same four multiplier words. The tail adds are the
        // same shape both ways and stay out of the micro.
        println!();
        println!("{:>8} {:>14} {:>14} {:>10}", "n", "qword(µs)", "2*dword(µs)", "qword/pair");
        println!("{}", "-".repeat(50));
        for &n in &[4usize, 8, 12, 16, 24, 48, 96, 192] {
            let a = pattern_words(n, 0x0123_4567_89ab_cdef);
            let pristine = pattern_words(n + 4, 0x5555_5555_5555_5559);
            let (m0, m1, m2, m3) = (
                0x9e37_79b9_7f4a_7c15u64 as Word,
                0xdead_beef_cafe_babeu64 as Word,
                0x1234_5678_9abc_def0u64 as Word,
                0x0f0f_0f0f_0f0f_0f01u64 as Word,
            );
            let iters = (2_000_000 / (4 * n)).max(50);
            let time = |run: &dyn Fn(&mut [Word]) -> Word| -> f64 {
                let mut best = f64::MAX;
                for _ in 0..9 {
                    let mut c = pristine.clone();
                    let start = Instant::now();
                    for _ in 0..iters {
                        c.copy_from_slice(&pristine);
                        std::hint::black_box(run(&mut c));
                    }
                    best = best.min(start.elapsed().as_secs_f64() / iters as f64);
                }
                best
            };
            let t_qword = time(&|c: &mut [Word]| {
                let carry =
                    crate::arch::generic::mul::add_mul_qword(&mut c[..n], &a, [m0, m1, m2, m3]);
                carry[0] ^ carry[3]
            });
            let t_dword = time(&|c: &mut [Word]| {
                let (cl, ch) = crate::arch::generic::mul::add_mul_dword(&mut c[..n], &a, m0, m1);
                let (cl2, ch2) =
                    crate::arch::generic::mul::add_mul_dword(&mut c[2..2 + n], &a, m2, m3);
                cl ^ ch ^ cl2 ^ ch2
            });
            println!(
                "{n:>8} {:>14.2} {:>14.2} {:>10.2}",
                t_qword * 1e6,
                t_dword * 1e6,
                t_qword / t_dword
            );
        }
    }

    pub(crate) fn run(name: &str) -> Result<(), String> {
        match name {
            "crossover_add_mul_chunk_width" => crossover_add_mul_chunk_width(),
            _ => return Err(format!("{name} is unavailable on this target or feature set")),
        }
        Ok(())
    }
}
