//! Convert little-endian words into canonical residues for one prime.

use super::field::{Field, INTEGER_ROUNDING_BIAS, INTEGER_ROUNDING_BIAS_BITS};
use super::plan::Packing;
use crate::arch::word::Word;
use fearless_simd::{dispatch, f64x8, prelude::*};

/// Produce canonical residues in `[0, p)`, zero-padded to the transform length.
#[inline]
pub(super) fn pack_operand(out: &mut [f64], src: &[Word], packing: Packing, field: Field) {
    match packing {
        // All two-prime digits fit exactly in binary64 and are smaller than p.
        Packing::Two(bits) => pack_narrow(out, src, bits),
        Packing::Three64 | Packing::Four64 => pack64(out, src, field),
        Packing::Four92 => pack92(out, src, field),
        Packing::Eight192 => pack192(out, src, field),
    }
}

/// Extract little-endian digits for the two-prime plan. Each digit
/// spans at most two words and has at most 45 significant bits.
pub(super) fn pack_narrow(out: &mut [f64], src: &[Word], bits: u32) {
    debug_assert!((1..=super::plan::MAX_DIGIT_BITS_TWO_PRIME).contains(&bits));
    let mask = (1u64 << bits) - 1;
    for (i, slot) in out.iter_mut().enumerate() {
        let bit = i * bits as usize;
        let word = bit / Word::BITS as usize;
        if word >= src.len() {
            *slot = 0.0;
            continue;
        }
        let shift = (bit % Word::BITS as usize) as u32;
        let mut digit = src[word] >> shift;
        if shift + bits > Word::BITS && word + 1 < src.len() {
            digit |= src[word + 1] << (Word::BITS - shift);
        }
        *slot = (digit & mask) as f64;
    }
}

/// Pack 92-bit digits into canonical `[0, p)` residues, for the
/// four-prime win band. Digit `i` is the bit slice `[92i, 92i + 92)` of
/// the little-endian operand — spanning up to three words — split as
/// `a * 2^50 + b0` (`a < 2^42`, `b0 < 2^50`) and reduced through the
/// prime's own fold constant: `2^50 ≡ 2^50 - p (mod p)`, so
/// `digit ≡ a * (2^50 - p) + b0 (mod p)` — one exact `u128` remainder
/// per digit (the 92-bit slice value itself never passes through `f64`:
/// it exceeds binary64's exact range). One conditional subtraction
/// canonicalizes; the tail past the operand's digits is zeroed.
pub(super) fn pack92(out: &mut [f64], src: &[Word], field: Field) {
    let p = field.modulus_u64();
    let d = u128::from((1u64 << 50) - p); // 2^50 mod p, the fold constant
    let pu = u128::from(p);
    let digits = ((src.len() as u64 * u64::from(Word::BITS) + 91) / 92) as usize;
    let wb = u128::from(u64::from(Word::BITS));
    for (i, coeff) in out.iter_mut().enumerate().take(digits) {
        let bit = u128::from(i as u64) * 92;
        let w = (bit / wb) as usize;
        let off = (bit % wb) as u32;
        // The 92-bit slice spans up to three words: 92 = (64 - off) +
        // 64 + (off - 36) whenever off > 36, so the window over
        // src[w..w + 3] is gathered and masked to 92 bits (the rest
        // belongs to the next digit).
        let s0 = u128::from(src[w]) >> off;
        let s1 = u128::from(src.get(w + 1).copied().unwrap_or(0)) << (wb - u128::from(off));
        let s2 = if off > 0 {
            u128::from(src.get(w + 2).copied().unwrap_or(0)) << (wb * 2 - u128::from(off))
        } else {
            0
        };
        let digit = (s0 | s1 | s2) & ((u128::from(1u64) << 92) - 1);
        let a = (digit >> 50) as u64; // < 2^42
        let mut b0 = (digit & ((u128::from(1u64) << 50) - 1)) as u64;
        // The low 50 bits can already reach `p` (they are whole words'
        // worth of bits, and `p < 2^50`), so reduce them before the add:
        // `(a·d) mod p + b0` without this reaches `~2.06p`, past what one
        // conditional subtraction canonicalizes.
        if b0 >= p {
            b0 -= p;
        }
        let r = ((u128::from(a) * d) % pu + u128::from(b0)) as u64;
        *coeff = if r >= p { (r - p) as f64 } else { r as f64 };
    }
    out[digits..].fill(0.0);
}

/// Pack whole 64-bit words as digits (`b = 64`) into canonical `[0, p)`
/// residues, for the multi-prime pipelines.
///
/// Each word satisfies `x ≡ lo + (x >> 50) * d (mod p)` with
/// `lo = x & (2^50 - 1)` and `d = 2^50 - p` (see the prime-selection
/// notes in `field`): the identity is applied twice — the first fold's
/// value `hi14 * d + lo` overflows 53 bits for the widest fold constants,
/// so both passes run in `u64` — and the second fold's result is below
/// `2p` for every prime in the set, canonicalized by one conditional
/// subtraction (matching `pack92`'s `[0, 2p)` reducer).
// The widening cast is a no-op where this module compiles (64-bit words).
#[allow(clippy::unnecessary_cast)]
pub(super) fn pack64(out: &mut [f64], words: &[Word], field: Field) {
    let p = field.modulus_u64();
    let d = (1u64 << 50) - p;
    let lo_mask = (1u64 << 50) - 1;
    for (i, &w) in words.iter().enumerate() {
        let x = w as u64;
        // First pass: `v1 = lo50 + hi14 * d`, at most ~1.75 * 2^53 for the
        // widest fold constant (`d = 232 * 2^32 - 1`), exact in u64.
        // Second pass on `v1` with the same identity: its high half `h`
        // shrinks as the window fills, keeping `v2 < 2p` (the lo50-only
        // words `h = 0` cap at `2^50 - 1 < 2p` as well).
        let v1 = (x & lo_mask) + (x >> 50) * d;
        let v = (v1 & lo_mask) + (v1 >> 50) * d;
        let v = if v >= p { v - p } else { v };
        debug_assert!(v < p);
        out[i] = v as f64;
    }
    out[words.len()..].fill(0.0);
}

/// Pack 192-bit digits (three whole words) into canonical `[0, p)`
/// residues, for the eight-prime capacity.
///
/// Digit `i` is the 192-bit slice `[192i, 192i + 192)` of the
/// little-endian operand, split into four 48-bit halves `d0..d3` — all
/// exact in binary64 and below every prime — and reduced as
/// `d0 + d1 * 2^48 + d2 * 2^96 + d3 * 2^144 (mod p)`. Eight digits go
/// through the lanes as one group ([`pack192_block`]); a trailing partial
/// group is padded with zero words and only its valid digits are stored.
/// The tail past the operand's digits is zeroed.
pub(super) fn pack192(out: &mut [f64], src: &[Word], field: Field) {
    dispatch!(super::level(), simd => pack192_impl(simd, out, src, field));
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn pack192_impl<S: Simd>(simd: S, out: &mut [f64], src: &[Word], field: Field) {
    // 2^48 < p for every prime in the set, so the first fold constant is
    // `2^48` itself; the other two are its square and cube mod p (two
    // exact lane products, off the hot loop).
    let r1 = (1u64 << 48) as f64;
    let r2 = field.mulmod(r1, r1);
    let r3 = field.mulmod(r2, r1);
    let folds = [
        f64x8::splat(simd, r1),
        f64x8::splat(simd, r2),
        f64x8::splat(simd, r3),
    ];
    let stride = (192 / u64::from(Word::BITS)) as usize; // 3 at the only supported width
    debug_assert_eq!(stride, 3);
    // Groups are counted in words, not digits: a last group of eight
    // digits may lack the words of its partial top digit.
    let groups = src.len() / (8 * stride);
    let digits = (src.len() + stride - 1) / stride;
    for (blk, dst) in src
        .chunks_exact(8 * stride)
        .zip(out[..groups * 8].chunks_exact_mut(8))
    {
        let blk: &[Word; 8 * 3] = blk.try_into().expect("eight whole digits");
        let v: [f64; 8] = pack192_block(simd, blk, field, &folds).into();
        dst.copy_from_slice(&v);
    }
    debug_assert!(digits - groups * 8 <= 8);
    let rest = digits - groups * 8;
    if rest != 0 {
        // The last group: fewer than eight digits, the last of them
        // possibly a partial one (operand length not a multiple of the
        // stride).
        let mut tail = [0 as Word; 8 * 3];
        let tail_src = &src[groups * 8 * stride..];
        tail[..tail_src.len()].copy_from_slice(tail_src);
        let v: [f64; 8] = pack192_block(simd, &tail, field, &folds).into();
        out[groups * 8..digits].copy_from_slice(&v[..rest]);
    }
    out[digits..].fill(0.0);
}

/// Eight consecutive 192-bit digits (24 words) as one lane vector of
/// canonical residues, for [`pack192`].
///
/// The four 48-bit halves of the eight digits are bit-sliced, each OR-ed
/// into the `2^52` bit pattern — exactly the value `2^52 + d` — so one
/// vector subtraction converts eight halves at once. The three fold
/// products are lane `mulmod`s, and the four terms are summed *without*
/// intermediate reductions: `d0 + y + z + w < 2^48 + 3p < 4p` is an exact
/// integer, so the canonical form costs two conditional subtractions
/// (`2p`, then `p`) instead of three `addmod`s. Nothing here widens a
/// `mulmod`'s operand domain: every product's operands are canonical.
#[cfg_attr(not(debug_assertions), inline(always))]
fn pack192_block<S: Simd>(
    simd: S,
    blk: &[Word; 8 * 3],
    field: Field,
    folds: &[f64x8<S>; 3],
) -> f64x8<S> {
    const MASK48: u64 = (1 << 48) - 1;
    let mut d = [[0f64; 8]; 4];
    for i in 0..8 {
        // 64-bit words only: the backend is not built elsewhere.
        let w = |k: usize| -> u64 { blk[3 * i + k] };
        let (x0, x1, x2) = (w(0), w(1), w(2));
        // 192 = 48 + (16 | 32) + (32 | 16) + 48 across the three words.
        d[0][i] = biased_f64(x0 & MASK48);
        d[1][i] = biased_f64((x0 >> 48) | ((x1 << 16) & MASK48));
        d[2][i] = biased_f64((x1 >> 32) | ((x2 << 32) & MASK48));
        d[3][i] = biased_f64(x2 >> 16);
    }
    let base = f64x8::splat(simd, INTEGER_ROUNDING_BIAS);
    let d0 = f64x8::simd_from(simd, d[0]) - base;
    let d1 = f64x8::simd_from(simd, d[1]) - base;
    let d2 = f64x8::simd_from(simd, d[2]) - base;
    let d3 = f64x8::simd_from(simd, d[3]) - base;
    let s = (d0 + field.mulmod_lanes(d1, folds[0]))
        + (field.mulmod_lanes(d2, folds[1]) + field.mulmod_lanes(d3, folds[2]));
    let p = f64x8::splat(simd, field.modulus());
    let p2 = p + p;
    let s = s.simd_ge(p2).select(s - p2, s);
    s.simd_ge(p).select(s - p, s)
}

/// `x < 2^52` as an `f64` lane value biased by `2^52` (see
/// [`INTEGER_ROUNDING_BIAS_BITS`]); the caller's vector subtraction of
/// [`INTEGER_ROUNDING_BIAS`] yields `x` itself.
#[inline]
fn biased_f64(x: u64) -> f64 {
    f64::from_bits(x | INTEGER_ROUNDING_BIAS_BITS)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::arch::shift_add::add_shifted_bits;

    #[test]
    fn test_pack_unpack_roundtrip() {
        let words = [0xdead_beef_0123_4567, 0xfedc_ba98_7654_3210];
        let mut packed = [0.0; 8];
        pack_narrow(&mut packed, &words, 16);
        let mut out = [0; 2];
        for (i, &x) in packed.iter().enumerate() {
            add_shifted_bits(&mut out, &[x as Word], i as u64 * 16);
        }
        assert_eq!(out, words);
    }

    #[test]
    fn test_pack_zero_pads() {
        let mut out = [-1.0; 4];
        pack_narrow(&mut out, &[0xffff], 40);
        assert_eq!(out, [65535.0, 0.0, 0.0, 0.0]);
    }

    #[test]
    fn test_pack_empty_input() {
        let mut out = [-1.0; 8];
        pack_narrow(&mut out, &[], 45);
        assert_eq!(out, [0.0; 8]);
    }

    #[test]
    fn test_pack_f64_matches_integer() {
        let x = 0xfedc_ba98_7654_3210_0123_4567_89ab_cdefu128;
        let words = [x as Word, (x >> 64) as Word];
        for bits in [7, 13, 16, 24, 31, 40, 41, 42, 43, 44, 45] {
            let mut out = [-1.0; 20];
            pack_narrow(&mut out, &words, bits);
            let mut remaining = x;
            for digit in out {
                assert_eq!(digit, (remaining & ((1u128 << bits) - 1)) as f64);
                remaining >>= bits;
            }
            assert_eq!(remaining, 0);
        }
    }

    #[test]
    fn test_unpack_single_coeff() {
        let mut out = [0; 2];
        add_shifted_bits(&mut out, &[0xabcd], 0);
        assert_eq!(out, [0xabcd, 0]);
    }

    #[test]
    fn test_unpack_carry_propagation() {
        let mut out = [0, Word::MAX, 0];
        add_shifted_bits(&mut out, &[1], 64);
        assert_eq!(out, [0, 0, 1]);
    }
}
