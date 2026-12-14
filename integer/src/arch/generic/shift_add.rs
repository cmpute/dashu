// Unused where the FMA-NTT is not built (its only consumer); see `arch`.
#![cfg_attr(
    not(all(
        feature = "fma-ntt",
        any(
            target_feature = "fma",
            all(target_arch = "aarch64", target_feature = "neon")
        ),
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    )),
    allow(dead_code)
)]

use crate::arch::word::Word;

/// Add a `Word`-sized limb value to `prod`, shifted left by `shift_bits`.
///
/// Words of the shifted value that lie beyond the end of `prod` are dropped (they are zero
/// whenever the full product fits in `prod`). The bit-offset form serves the chunked
/// FMA-NTT pipeline, whose chunk base offsets are not multiples of the digit width.
pub fn add_shifted_bits(prod: &mut [Word], words: &[Word], shift_bits: u64) {
    let start_idx = (shift_bits / Word::BITS as u64) as usize;
    let bit_shift = (shift_bits % Word::BITS as u64) as u32;
    if start_idx >= prod.len() {
        return;
    }

    // Add the shifted value limb by limb. `spill` holds the bits of the previous word that were
    // shifted across the word boundary, and `carry` is the carry of the previous limb addition:
    // both belong to the current position.
    let mut spill: Word = 0;
    let mut carry = false;
    let mut dest = prod[start_idx..].iter_mut();
    for &word in words {
        let limb = (word << bit_shift) | spill;
        spill = if bit_shift == 0 {
            0
        } else {
            word >> (Word::BITS - bit_shift)
        };
        let slot = match dest.next() {
            Some(slot) => slot,
            None => return,
        };
        let (sum, c1) = slot.overflowing_add(limb);
        let (sum, c2) = sum.overflowing_add(Word::from(carry));
        *slot = sum;
        carry = c1 | c2;
    }

    // The spilled top bits and the carry, then the carry alone, ripple through the higher words.
    let mut pending = spill;
    for slot in dest {
        if pending == 0 && !carry {
            break;
        }
        let (sum, c1) = slot.overflowing_add(pending);
        let (sum, c2) = sum.overflowing_add(Word::from(carry));
        *slot = sum;
        carry = c1 | c2;
        pending = 0;
    }
}
