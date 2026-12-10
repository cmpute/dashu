//! Bit-level packing / unpacking of `b`-bit coefficients.

use crate::arch::word::Word;

#[cfg(test)]
use crate::arch::ntt::Lane;

/// A type that can hold a `b_pack`-bit packed coefficient exactly.
///
/// Implementations: the integer `Lane` types (u64/u32) used by the integer
/// NTT, and `f64` for the FMA-NTT backend (whose coefficients are at most 45
/// bits, far below the 53-bit exact range of binary64).
pub trait PackedCoeff: Copy {
    /// Whether `Self` has the same layout as [`Word`], enabling the
    /// one-coefficient-per-word fast path of [`pack`].
    const WORD_SIZED: bool;

    /// The zero coefficient.
    fn zero() -> Self;

    /// Build a coefficient from its `b_pack`-bit value. The value must be
    /// exactly representable: at most `2^32 - 1` for `u32`, `2^53 - 1` for
    /// `f64`.
    fn from_bits(bits: u64) -> Self;
}

impl PackedCoeff for u64 {
    const WORD_SIZED: bool = Word::BITS == 64;

    #[inline]
    fn zero() -> Self {
        0
    }

    #[inline]
    fn from_bits(bits: u64) -> Self {
        bits
    }
}

impl PackedCoeff for u32 {
    const WORD_SIZED: bool = Word::BITS == 32;

    #[inline]
    fn zero() -> Self {
        0
    }

    #[inline]
    fn from_bits(bits: u64) -> Self {
        debug_assert!(bits <= u32::MAX as u64);
        bits as u32
    }
}

impl PackedCoeff for f64 {
    const WORD_SIZED: bool = false;

    #[inline]
    fn zero() -> Self {
        0.0
    }

    #[inline]
    fn from_bits(bits: u64) -> Self {
        debug_assert!(bits < (1u64 << 53), "coefficient not exact in binary64");
        bits as f64
    }
}

/// Pack a big integer (given as `&[Word]`, little-endian) into `out`,
/// producing `n` coefficients of `b_pack` bits each, zero-padded.
///
/// Each coefficient `c_i` satisfies `0 ≤ c_i < 2^{b_pack}`.
/// Panics if `out.len() < n`.
// The widening casts to u64 are necessary on 32-bit-word builds and no-ops
// on 64-bit ones, hence the allow.
#[allow(clippy::unnecessary_cast)]
pub fn pack<T: PackedCoeff>(out: &mut [T], words: &[Word], b_pack: u32, n: usize) {
    assert!(out.len() >= n);

    // Fast path: one coefficient per word, no bit shifting needed.
    if b_pack == Word::BITS && T::WORD_SIZED {
        let len = words.len().min(n);
        // SAFETY: T::WORD_SIZED guarantees T and Word have the same size and
        // alignment (both are the arch-defined Lane/Word types).
        #[allow(clippy::unnecessary_cast)]
        let words_t = unsafe { &*(words as *const [Word] as *const [T]) };
        out[..len].copy_from_slice(&words_t[..len]);
        out[len..n].fill(T::zero());
        return;
    }

    let word_bits = Word::BITS;
    let mask: u64 = if b_pack < 64 {
        (1u64 << b_pack) - 1
    } else {
        u64::MAX
    };
    let mut word_idx = 0usize;
    let mut bit_offset = 0u32;

    for coeff in out.iter_mut().take(n) {
        if word_idx >= words.len() {
            *coeff = T::zero();
            continue;
        }

        if bit_offset + b_pack <= word_bits {
            *coeff = T::from_bits(((words[word_idx] >> bit_offset) as u64) & mask);
            bit_offset += b_pack;
            if bit_offset == word_bits {
                bit_offset = 0;
                word_idx += 1;
            }
        } else {
            let bits_first = word_bits - bit_offset;
            let bits_second = b_pack - bits_first;
            let mut val = ((words[word_idx] >> bit_offset) as u64) & ((1u64 << bits_first) - 1);
            word_idx += 1;
            if word_idx < words.len() {
                val |= ((words[word_idx] as u64) & ((1u64 << bits_second) - 1)) << bits_first;
            }
            *coeff = T::from_bits(val);
            bit_offset = bits_second;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[cfg(not(feature = "std"))]
    use alloc::vec;
    #[cfg(not(feature = "std"))]
    use alloc::vec::Vec;

    /// Accumulate CRT-recovered convolution coefficients into the output limb
    /// array with carry propagation.
    ///
    /// Each coefficient `c_k` contributes `c_k << (k * b_pack)` bits to the
    /// output.  `output` must have capacity for `c.len()` coefficients plus any
    /// carry overflow.
    fn unpack_accumulate(output: &mut [Word], coeffs: &[Lane], b_pack: u32, output_len: usize) {
        let word_bits = Word::BITS;

        for (k, &coeff) in coeffs.iter().enumerate().take(output_len) {
            if coeff == 0 {
                continue;
            }
            let shift_bits = (k as u32).wrapping_mul(b_pack);
            let word_idx = (shift_bits / word_bits) as usize;
            let bit_shift = shift_bits % word_bits;

            let lo = coeff;
            let mut carry: Word;
            let mut idx = word_idx;

            if bit_shift == 0 {
                let (sum, c) = output.get(idx).copied().unwrap_or(0).overflowing_add(lo);
                carry = Word::from(c);
                if idx < output.len() {
                    output[idx] = sum;
                }
                idx += 1;
            } else {
                let val = (lo as u128) << bit_shift;
                let lo_part = val as Word;
                let hi_part = (val >> word_bits) as Word;

                let (sum, c1) = output
                    .get(idx)
                    .copied()
                    .unwrap_or(0)
                    .overflowing_add(lo_part);
                carry = Word::from(c1);
                if idx < output.len() {
                    output[idx] = sum;
                }
                idx += 1;

                let (sum2, c2) = output
                    .get(idx)
                    .copied()
                    .unwrap_or(0)
                    .overflowing_add(hi_part + carry);
                carry = Word::from(c2);
                if idx < output.len() {
                    output[idx] = sum2;
                }
                idx += 1;
            }

            // Propagate remaining carry
            while carry != 0 && idx < output.len() {
                let (sum, c) = output[idx].overflowing_add(carry);
                output[idx] = sum;
                carry = Word::from(c);
                idx += 1;
            }
        }
    }

    #[test]
    fn test_pack_unpack_roundtrip() {
        let b_pack = 16u32;
        let test_words: Vec<Word> = vec![0xDEADBEEF, 0x12345678];
        let coeffs_per_word = (Word::BITS / b_pack) as usize;
        let n = test_words.len() * coeffs_per_word;

        let mut packed: Vec<Lane> = vec![0; n];
        pack(&mut packed, &test_words, b_pack, n);

        let output_len = test_words.len() + 1;
        let mut output: Vec<Word> = vec![0; output_len];
        unpack_accumulate(&mut output, &packed, b_pack, n);
        assert_eq!(&output[..test_words.len()], &test_words[..]);
    }

    #[test]
    fn test_pack_zero_pads() {
        let words: Vec<Word> = vec![0xFFFF];
        let n = 32;
        let mut packed: Vec<Lane> = vec![0; n];
        pack(&mut packed, &words, 16, n);
        assert_eq!(packed[0], 0xFFFF);
        for &c in packed.iter().skip(1) {
            assert_eq!(c, 0);
        }
    }

    #[test]
    fn test_pack_empty_input() {
        let mut packed: Vec<Lane> = vec![0; 8];
        pack(&mut packed, &[], 16, 8);
        assert_eq!(packed, vec![0; 8]);
    }

    #[test]
    fn test_pack_f64_matches_integer() {
        // The f64 destination (FMA-NTT backend) must produce exactly the same
        // coefficients as the integer Lane destination, for widths that cross
        // word boundaries and widths that do not. The 40-45 range is the one
        // the FMA-NTT planner actually picks on 64-bit words, where a digit
        // straddles two words and the two-word extraction path runs (an
        // integer Lane cannot hold a wider-than-word digit, so the wide cases
        // only exist when `Word::BITS` allows them).
        let test_words: Vec<Word> = vec![0xDEADBEEF, 0x12345678, 0x0F0F0F0F];
        let mut widths = vec![7u32, 13, 16, 24, 31];
        if Word::BITS >= 45 {
            widths.extend_from_slice(&[40, 44, 45]);
        }
        for &b in &widths {
            let n = ((test_words.len() as u64 * Word::BITS as u64) / b as u64) as usize;
            let mut packed_int: Vec<Lane> = vec![0; n + 4];
            let mut packed_f64: Vec<f64> = vec![0.0; n + 4];
            pack(&mut packed_int, &test_words, b, n);
            pack(&mut packed_f64, &test_words, b, n);
            for i in 0..n {
                assert_eq!(packed_f64[i], packed_int[i] as u64 as f64, "b={b} i={i}");
            }
            for coeff in &packed_f64[n..] {
                assert_eq!(*coeff, 0.0);
            }
        }
    }

    #[test]
    fn test_unpack_single_coeff() {
        let mut output: Vec<Word> = vec![0; 2];
        unpack_accumulate(&mut output, &[0xABCD], 16, 1);
        assert_eq!(output[0], 0xABCD);
        assert_eq!(output[1], 0);
    }

    #[test]
    fn test_unpack_carry_propagation() {
        // Coefficient at k = Word::BITS/16 shifts by exactly Word::BITS bits = 1 word.
        let k = (Word::BITS / 16) as usize;
        let mut coeffs: Vec<Lane> = vec![0; k + 1];
        coeffs[k] = 1;
        let mut output: Vec<Word> = vec![0; 3];
        unpack_accumulate(&mut output, &coeffs, 16, k + 1);
        assert_eq!(output[0], 0);
        assert_eq!(output[1], 1);
        assert_eq!(output[2], 0);
    }
}
