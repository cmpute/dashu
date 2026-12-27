//! Eight-prime direct CRT with scaled residues and a seven-word accumulator.

use super::field::{Field, INTEGER_ROUNDING_BIAS, INTEGER_ROUNDING_BIAS_BITS};
use crate::arch::word::Word;
use fearless_simd::{dispatch, f64x8, prelude::*};

/// The direct-CRT inverses of the eight-prime reconstruction:
/// `C_i = (P / p_i)^-1 mod p_i` with `P = P0*..*P7` (`test_eight_prime_coeff_bound`
/// pins the product). The export pass ([`export_crt_residues`]) multiplies each
/// prime's residues by its own `C_i`, so [`crt_write_back_8`] starts from
/// `u_i = r_i * C_i mod p_i` directly.
pub(super) const CRT_CI: [u64; 8] = [
    690_121_737_192_675,
    882_359_421_331_524,
    839_193_379_441_390,
    1_031_429_211_053_600,
    430_221_365_331_252,
    1_037_794_405_160_567,
    445_927_448_177_665,
    268_849_088_963_109,
];

/// `Q_i = P / p_i` in six little-endian limbs (all below `2^352`, so the
/// column sums of [`crt_write_back_8`] fit their `u128` accumulators).
pub(super) const CRT_Q_LIMBS: [[u64; 6]; 8] = [
    [
        7874994335907841,
        10649889303870402204,
        13826595049966293343,
        9602096216639135325,
        1062247284231985891,
        1067742634,
    ],
    [
        7875020105711617,
        17069227852039015590,
        5062910359711365138,
        973268260186484129,
        9563713548263051548,
        1067767074,
    ],
    [
        7875213379239937,
        13556712260666414824,
        9472242822100132859,
        11665630593585449466,
        11902872343326125772,
        1067950413,
    ],
    [
        7875934933745665,
        25726345333001536,
        5428902920350486735,
        2288915436987878953,
        6656912424213545037,
        1068635436,
    ],
    [
        7875960703549441,
        2780178911961625998,
        15813251837993068065,
        4884846444117202495,
        13124898837881604592,
        1068659917,
    ],
    [
        7876179746881537,
        5655478217554294656,
        14253366386369693064,
        14278372250100723579,
        9015639174527886701,
        1068868054,
    ],
    [
        7876257056292865,
        8233163871762266438,
        17603977612016909069,
        11956249882985011725,
        16346641115869083817,
        1068941533,
    ],
    [
        7876308595900417,
        5828450973111554354,
        1840310207224778302,
        10955588847538073436,
        14092565157301229052,
        1068990525,
    ],
];

/// `P = P0*..*P7` in seven little-endian limbs. Its top limb is the
/// quotient estimator `H` of [`crt_write_back_8`] (`H + 1` exceeds
/// `floor(P / 2^384)`, so `q = floor(floor(S / 2^384) / (H + 1))` never
/// overshoots `floor(S / P)`).
pub(super) const CRT_P_LIMBS: [u64; 7] = [
    9000838408175617,
    5381067533490174248,
    12824593978223759982,
    16432566759656052169,
    12593845488370585401,
    11190953957140457253,
    65166,
];

/// `2P` in seven little-endian limbs (the reference reduction's first step).
#[cfg(test)]
pub(super) const CRT_2P_LIMBS: [u64; 7] = [
    18001676816351234,
    10762135066980348496,
    7202443882737968348,
    14418389445602552723,
    6740946903031619187,
    3935163840571362891,
    130333,
];

/// `4P` in seven little-endian limbs (the reference reduction's first step).
#[cfg(test)]
pub(super) const CRT_4P_LIMBS: [u64; 7] = [
    36003353632702468,
    3077526060251145376,
    14404887765475936697,
    10390034817495553830,
    13481893806063238375,
    7870327681142725782,
    260666,
];

/// Export one prime's inverse-transform results as its direct-CRT inputs
/// `u = r * C mod p` (eight lanes at a time), for [`crt_write_back_8`].
/// The `2^52` bias converts the lanes back to integers: a scalar
/// `f64 as u64` would pay a saturating convert sequence per coefficient.
pub(super) fn export_crt_residues(src: &[f64], out: &mut [u64], field: Field, c: u64) {
    dispatch!(super::level(), simd => export_crt_residues_impl(simd, src, out, field, c));
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn export_crt_residues_impl<S: Simd>(simd: S, src: &[f64], out: &mut [u64], field: Field, c: u64) {
    debug_assert!(src.len() >= out.len());
    let cv = f64x8::splat(simd, c as f64);
    let bias = f64x8::splat(simd, INTEGER_ROUNDING_BIAS);
    let mut i = 0;
    while i + 8 <= out.len() {
        let u = field.mulmod_lanes(load8(simd, src, i), cv) + bias;
        let arr: [f64; 8] = u.into();
        for (o, &x) in out[i..i + 8].iter_mut().zip(&arr) {
            *o = x.to_bits().wrapping_sub(INTEGER_ROUNDING_BIAS_BITS);
        }
        i += 8;
    }
    for (o, &x) in out[i..].iter_mut().zip(&src[i..]) {
        *o = field.to_u64(field.mulmod(x, c as f64));
    }
}

/// Load eight consecutive lane values starting at element `i`.
#[cfg_attr(not(debug_assertions), inline(always))]
fn load8<S: Simd>(simd: S, buf: &[f64], i: usize) -> f64x8<S> {
    f64x8::from_slice(simd, &buf[i..i + 8])
}

/// Direct eight-prime CRT write-back (product below `P = P0*..*P7`).
///
/// The seven serial Garner layers of the smaller pipelines give way to
/// the direct formula. [`export_crt_residues`] has already produced every
/// prime's inputs `u_i = r_i * C_i mod p_i`, so for coefficient `j` the
/// six limb columns of `S = sum_i u_i * Q_i` accumulate independently in
/// `u128` (`sum_i u_i * Q_i[k] < 8 * 2^50 * 2^64 = 2^117`) — six chains
/// the out-of-order window overlaps freely, in place of eight serial
/// carry ripples — and resolve into the seven limbs of `S < 8P`.
///
/// Reduction uses the product's top limb, `H = floor(P / 2^384)`:
/// `q = floor(floor(S / 2^384) / (H + 1))` never exceeds `floor(S / P)`
/// (as `P < (H + 1) * 2^384`) and, with `S < 8P`, falls short of it by at
/// most one — so `S - q * P` lies in `[0, 2P)` and one conditional
/// subtraction of `P` lands exactly on the coefficient, which the
/// capacity bound keeps below `P` itself.
///
/// A 192-bit coefficient is three whole words, so the write-back is a
/// rolling carry: each coefficient's low three words are committed to
/// `prod` and its upper four (`acc[3..7]`, below `2^256`) carry into the
/// next coefficient; what remains after the last one is the product's top
/// words (`prod` holds at most three words past `3 * t`). Every word of
/// `prod` is written (the coefficient is the raw convolution sum, far
/// past `2^192`, so the carry ripple is what forms the high words).
pub(super) fn crt_write_back_8(residues: &[u64], t: usize, prod: &mut [Word]) {
    debug_assert!(residues.len() >= 8 * t);
    debug_assert!(prod.len() <= 3 * t + 3);
    let rows = [0, 1, 2, 3, 4, 5, 6, 7].map(|i| &residues[i * t..(i + 1) * t]);
    let mut carry = [0u64; 4];
    for j in 0..t {
        let mut sums = [0u128; 6];
        for (row, qi) in rows.iter().zip(&CRT_Q_LIMBS) {
            let x = u128::from(row[j]);
            for (s, &q) in sums.iter_mut().zip(qi) {
                *s += x * u128::from(q);
            }
        }
        let mut acc = [0u64; 7];
        let mut top: u128 = 0;
        for (a, &s) in acc.iter_mut().zip(&sums) {
            top += s;
            *a = top as u64;
            top >>= 64;
        }
        acc[6] = top as u64;
        debug_assert_eq!(top >> 64, 0);

        // `S -= q * P`, limb by limb with borrow (`q` is at most 7).
        let q = i128::from(acc[6] / (CRT_P_LIMBS[6] + 1));
        let mut borrow: i128 = 0;
        for (a, &pl) in acc.iter_mut().zip(&CRT_P_LIMBS) {
            let cur = i128::from(*a) - i128::from(pl) * q - borrow;
            *a = cur as u64;
            borrow = -(cur >> 64);
        }
        debug_assert_eq!(borrow, 0);
        if ge_limbs(&acc, &CRT_P_LIMBS) {
            sub_limbs_in_place(&mut acc, &CRT_P_LIMBS);
        }

        // Ripple in the previous coefficient's carry (four limbs), commit
        // the low three words, keep the upper four for the next one.
        let mut c: u128 = 0;
        for (a, &k) in acc[..4].iter_mut().zip(&carry) {
            c += u128::from(*a) + u128::from(k);
            *a = c as u64;
            c >>= 64;
        }
        for a in &mut acc[4..] {
            c += u128::from(*a);
            *a = c as u64;
            c >>= 64;
        }
        debug_assert_eq!(c, 0);
        let lo = 3 * j;
        let hi = (lo + 3).min(prod.len());
        if lo < hi {
            for (o, &a) in prod[lo..hi].iter_mut().zip(&acc) {
                *o = a;
            }
        }
        carry.copy_from_slice(&acc[3..]);
    }
    // `3 * t` already covers all but the last three words of the product
    // (and may lie one past its end: `prod.len() >= 3 * t - 1`).
    let start = (3 * t).min(prod.len());
    for (o, &a) in prod[start..].iter_mut().zip(&carry) {
        *o = a;
    }
}

/// Seven-limb little-endian comparison `a >= b`.
pub(super) fn ge_limbs(a: &[u64; 7], b: &[u64; 7]) -> bool {
    for k in (0..7).rev() {
        if a[k] != b[k] {
            return a[k] > b[k];
        }
    }
    true
}

/// Seven-limb little-endian subtraction `a -= b` (requires `a >= b`).
pub(super) fn sub_limbs_in_place(a: &mut [u64; 7], b: &[u64; 7]) {
    let mut borrow = 0u64;
    for (ak, &bk) in a.iter_mut().zip(b) {
        let cur = u128::from(*ak)
            .wrapping_sub(u128::from(bk))
            .wrapping_sub(u128::from(borrow));
        *ak = cur as u64;
        borrow = ((cur >> 64) & 1) as u64;
    }
    debug_assert_eq!(borrow, 0);
}
