use crate::Word;
#[cfg(test)]
use alloc::vec;
use alloc::vec::Vec;

/// Fixed dense operand pattern (no generator state): the i-th word is
/// `(i+1)·step + i`, wrapping — distinct, carry-rich words, identical on
/// every run (and sharing their low bits across word sizes, since the
/// arithmetic is modular). The top word is kept nonzero so the operand
/// really spans `len` words.
pub(crate) fn pattern_words(len: usize, step: u64) -> Vec<Word> {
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

/// Naive schoolbook multiplication for private kernel comparisons (`Vec<Word>` result).
#[cfg(test)]
pub(crate) fn schoolbook_mul(a: &[Word], b: &[Word]) -> Vec<Word> {
    let mut c = vec![0 as Word; a.len() + b.len()];
    for (i, &ai) in a.iter().enumerate() {
        let mut carry: u128 = 0;
        for (j, &bj) in b.iter().enumerate() {
            let idx = i + j;
            let prod = (ai as u128) * (bj as u128) + (c[idx] as u128) + carry;
            c[idx] = prod as Word;
            carry = prod >> Word::BITS;
        }
        let mut k = i + b.len();
        while carry != 0 {
            let sum = (c[k] as u128) + carry;
            c[k] = sum as Word;
            carry = sum >> Word::BITS;
            k += 1;
        }
    }
    c
}
