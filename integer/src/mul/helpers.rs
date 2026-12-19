//! Helper functions for multiplication algorithms.

use crate::{
    add,
    arch::word::{SignedWord, Word},
    memory::Memory,
    mul, Sign,
};

/// Whether the operand is zero. The operand slices are not always normalized
/// (exponentiation squares fixed-size windows), so leading zero words are
/// possible and the check must cover every word.
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
#[must_use]
pub(crate) fn is_zero(words: &[Word]) -> bool {
    words.iter().all(|&w| w == 0)
}

/// c += sign * a * b
///
/// Splits a into chunks of chunk_len, using regular multiplication for the remainder if any.
///
/// The chunk callback receives the slice of `c` the chunk product must be
/// accumulated into, the full `b`, and the remaining scratch memory; it may
/// mutate state it has captured (the FMA-NTT backend keeps its work arrays
/// there). Tail re-dispatch goes through [`mul::add_signed_mul`], or
/// through [`mul::add_signed_mul_below_fft`] when `below_fft` is set —
/// callers whose scratch budgets are closed-form ladder formulas (the
/// Karatsuba / Toom-3 / Toom-4 wrappers) pass `true`, so their recursion
/// children stay on the ladder and never re-enter a transform engine their
/// budget cannot model.
///
/// Returns carry.
#[allow(clippy::too_many_arguments)]
pub fn add_signed_mul_split_into_chunks<F>(
    mut c: &mut [Word],
    sign: Sign,
    mut a: &[Word],
    b: &[Word],
    chunk_len: usize,
    memory: &mut Memory,
    below_fft: bool,
    mut f_add_signed_mul_chunk: F,
) -> SignedWord
where
    F: FnMut(&mut [Word], Sign, &[Word], &[Word], &mut Memory) -> SignedWord,
{
    debug_assert!(a.len() >= b.len() && c.len() == a.len() + b.len());
    debug_assert!(b.len() <= chunk_len);

    let n = b.len();
    let mut carry_n = 0; // at c[n]
    while a.len() >= chunk_len {
        let (a_lo, a_hi) = a.split_at(chunk_len);
        // Propagate carry_n
        carry_n = add::add_signed_word_in_place(&mut c[n..chunk_len + n], carry_n);
        carry_n += f_add_signed_mul_chunk(&mut c[..chunk_len + n], sign, a_lo, b, memory);
        a = a_hi;
        c = &mut c[chunk_len..];
    }
    add_signed_mul_tail(c, sign, a, b, carry_n, memory, below_fft)
}

/// Finish a chunked product, propagating the carry from the last full
/// chunk. Transform callers can release their spectra before this step
/// and give the tail the entire original scratch region.
pub(super) fn add_signed_mul_tail(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    carry_n: SignedWord,
    memory: &mut Memory,
    below_fft: bool,
) -> SignedWord {
    debug_assert_eq!(c.len(), a.len() + b.len());
    let mut carry = add::add_signed_word_in_place(&mut c[b.len()..], carry_n);
    if !a.is_empty() {
        carry += if below_fft {
            mul::add_signed_mul_below_fft(c, sign, a, b, memory)
        } else {
            mul::add_signed_mul(c, sign, a, b, memory)
        };
    }
    carry
}
