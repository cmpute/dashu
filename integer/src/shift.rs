//! Bit shift functions.

use crate::{
    arch::word::Word,
    helper_macros::debug_assert_zero,
    math::shr_word,
    primitive::{extend_word, split_dword, WORD_BITS},
};

/// Shift left by less than WORD_BITS in place.
/// Returns carry.
pub fn shl_in_place(words: &mut [Word], shift: u32) -> Word {
    debug_assert!(shift < WORD_BITS);
    if shift == 0 {
        return 0;
    }
    let mut carry = 0;
    for word in words {
        let (new_word, new_carry) = split_dword(extend_word(*word) << shift);
        *word = new_word | carry;
        carry = new_carry;
    }
    carry
}

/// Write `value << shift` into `words` (assumed longer than the result), which
/// is fully overwritten. The bit part of the shift must not push anything out
/// of the top of `words`.
pub(crate) fn shl_words_into(words: &mut [Word], value: &[Word], shift: usize) {
    let (word_shift, bit_shift) = (shift / WORD_BITS as usize, shift % WORD_BITS as usize);
    debug_assert!(words.len() >= value.len() + word_shift);
    words.fill(0);
    words[word_shift..word_shift + value.len()].copy_from_slice(value);
    if bit_shift > 0 {
        debug_assert_zero!(shl_in_place(words, bit_shift as u32));
    }
}

/// Shift right by at most WORD_BITS in place.
/// Returns shifted bits in the high bits of a Word.
#[inline]
pub fn shr_in_place(words: &mut [Word], shift: u32) -> Word {
    debug_assert!(shift <= WORD_BITS);
    if shift == WORD_BITS {
        shr_in_place_one_word(words)
    } else {
        shr_in_place_with_carry(words, shift, 0)
    }
}

/// Shift right by less than WORD_BITS in place.
/// An optional carry could be provided from a higher word.
/// Returns shifted bits in the high bits of a Word.
pub fn shr_in_place_with_carry(words: &mut [Word], shift: u32, mut carry: Word) -> Word {
    debug_assert!(shift < WORD_BITS);
    if shift == 0 {
        debug_assert_eq!(carry, 0);
        return 0;
    }
    for word in words.iter_mut().rev() {
        let (new_word, new_carry) = shr_word(*word, shift);
        *word = new_word | carry;
        carry = new_carry;
    }
    carry
}

/// Shift right by WORD_BITS in place
pub fn shr_in_place_one_word(words: &mut [Word]) -> Word {
    // SAFETY: the ptr and len all comes from the slice, so it's safe
    unsafe {
        let ptr = words.as_mut_ptr();
        let rem = ptr.read();
        ptr.copy_from(ptr.add(1), words.len() - 1);
        ptr.add(words.len() - 1).write(0);
        rem
    }
}

/// Write `value >> shift` into `words` (assumed longer than the result), which
/// is fully overwritten. Nothing is left of the value when it is shifted out
/// entirely.
pub(crate) fn shr_words_into(words: &mut [Word], value: &[Word], shift: usize) {
    let (word_shift, bit_shift) = (shift / WORD_BITS as usize, shift % WORD_BITS as usize);
    let value = &value[word_shift.min(value.len())..];
    debug_assert!(words.len() >= value.len());
    words.fill(0);
    let head = &mut words[..value.len()];
    head.copy_from_slice(value);
    if bit_shift > 0 {
        shr_in_place(head, bit_shift as u32);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::UBig;

    #[test]
    fn test_shr_words_into() {
        // the low bits of the words are dropped, the high ones move down, and what is left
        // of a fully shifted out value is all zeros
        let value = [0x1234, 0x5678, 0x9abc, 0xdef0];
        for shift in [0, 1, 7, 14, 15, 16, 17, 31, 32, 33, 63, 64, 65] {
            let expected = &(UBig::from_words(&value) >> shift);
            let expected = expected.as_words();
            let mut out = [Word::MAX; 6];
            shr_words_into(&mut out, &value, shift);
            assert_eq!(out[..expected.len()], *expected, "shift = {shift}");
            assert!(out[expected.len()..].iter().all(|&w| w == 0), "shift = {shift}");
        }
    }
}
