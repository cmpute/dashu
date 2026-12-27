//! Mixed-radix reconstruction for two, three and four primes.

use super::field::{Field, INV_P012_MOD_P3, INV_P01_MOD_P2, INV_P0_MOD_P1, P0, P1, P2, P3};
use crate::arch::word::Word;
use fearless_simd::{dispatch, f64x8, prelude::*};

/// `p0 * p1 mod p3` — the residual of the two-prime sub-product on the
/// fourth prime, the lane constant of [`garner_write_back_4`]'s third
/// layer (computed offline; pinned by `test_four_prime_coeff_bound`).
pub(super) const PM01_MOD_P3: u64 = 713_719_720_438_668;

/// Combine the two canonical residues into the unique value in `[0, P)`:
/// `r0 + p0 * ((r1 - r0) * inv(p0 mod p1) mod p1)`, in u128 arithmetic.
#[inline]
pub(super) fn garner_two(r0: u64, r1: u64) -> u128 {
    const P1_U: u128 = P1 as u128;
    let r0_u = r0 as u128;
    let r1_u = r1 as u128;
    // s = r0 mod p1: one conditional subtraction suffices (p0 < 2*p1).
    let s = if r0_u >= P1_U { r0_u - P1_U } else { r0_u };
    let d = if r1_u >= s { r1_u - s } else { r1_u + P1_U - s };
    // d, inv01 < p1 < 2^50: the product fits u128 with room to spare.
    let u = d * u128::from(INV_P0_MOD_P1) % P1_U;
    r0_u + u128::from(P0) * u
}

/// Two-prime Garner reconstruction of the `t` coefficient pairs in
/// `residues` (r0 at `[0..t]`, r1 at `[t..2t]`), written into `prod` at
/// the digit bit offsets of width `b`. (Chunked callers accumulate into
/// their own product slice, so no chunk base offset is needed here.)
///
/// The modulo-`p1` arithmetic (s, d and the `d * inv01` product) runs eight
/// coefficients at a time through [`Field::P1`]'s lane operations, which
/// removes the per-coefficient u128 division of [`garner_two`]; the final
/// `r0 + p0 * u` stays scalar (one 50x50-bit product, no division). The
/// scalar tail keeps [`garner_two`].
pub(super) fn garner_write_back_2(residues: &[u64], t: usize, b: u32, prod: &mut [Word]) {
    dispatch!(super::level(), simd => garner_write_back_2_impl(simd, residues, t, b, prod));
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn garner_write_back_2_impl<S: Simd>(
    simd: S,
    residues: &[u64],
    t: usize,
    b: u32,
    prod: &mut [Word],
) {
    let field1 = Field::P1;
    let inv01 = f64x8::splat(simd, INV_P0_MOD_P1 as f64);

    // Append one reconstructed coefficient (little-endian limbs) at its
    // digit offset with carry ripple into `prod`.
    fn write_digit(prod: &mut [Word], k: usize, r0: u64, u: f64, b: u32) {
        let ck = u128::from(r0) + u128::from(P0) * u128::from(u as u64);
        let limbs = [ck as u64, (ck >> 64) as u64];
        crate::arch::shift_add::add_shifted_bits(prod, &limbs, k as u64 * b as u64);
    }

    let mut k = 0;
    while k + 8 <= t {
        // s = r0 mod p1 (one conditional subtraction suffices: p0 < 2 * p1),
        // d = r1 - s mod p1, u = d * inv01 mod p1; all inputs are canonical
        // [0, p1) values, so the lane path is exact.
        let r0v = load_residues(simd, &residues[k..k + 8]);
        let r1v = load_residues(simd, &residues[t + k..t + k + 8]);
        let s = field1.addmod_lanes(r0v, f64x8::splat(simd, 0.0));
        let d = field1.submod_lanes(r1v, s);
        let u = field1.mulmod_lanes(d, inv01);
        let u_arr: [f64; 8] = u.into();
        for (j, &u_lane) in u_arr.iter().enumerate() {
            write_digit(prod, k + j, residues[k + j], u_lane, b);
        }
        k += 8;
    }
    for k in k..t {
        let ck = garner_two(residues[k], residues[t + k]);
        let limbs = [ck as u64, (ck >> 64) as u64];
        crate::arch::shift_add::add_shifted_bits(prod, &limbs, k as u64 * b as u64);
    }
}

/// Three-prime Garner write-back (product below `P0 * P1 * P2 ~ 2^150`).
///
/// Incremental Garner: `u1 = (r1 - r0) * inv(p0) mod p1`, `x01 = r0 + p0 * u1`,
/// `u2 = (r2 - x01 mod p2) * inv(p0 * p1) mod p2`, `ck = x01 + (p0 * p1) * u2`.
/// The mod-`p2` steps run on lanes through [`Field::P2`]; the 150-bit
/// reconstruction stays scalar in three limbs.
pub(super) fn garner_write_back_3(residues: &[u64], t: usize, b: u32, prod: &mut [Word]) {
    dispatch!(super::level(), simd => garner_write_back_3_impl(simd, residues, t, b, prod));
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn garner_write_back_3_impl<S: Simd>(
    simd: S,
    residues: &[u64],
    t: usize,
    b: u32,
    prod: &mut [Word],
) {
    let field1 = Field::P1;
    let field2 = Field::P2;
    let inv01 = f64x8::splat(simd, INV_P0_MOD_P1 as f64);
    // p0 - p2 = 2^35: both the r0 mod-p2 reduction and the pm2 factor are canonical.
    let pm2 = f64x8::splat(simd, (P0 - P2) as f64);
    let c2 = f64x8::splat(simd, INV_P01_MOD_P2 as f64);

    /// Reconstruct one coefficient's 150-bit value into three little-endian
    /// limbs: `ck = r0 + p0 * u1 + (p0 * p1) * u2`.
    fn write_digit3(prod: &mut [Word], k: usize, r0: u64, u1: f64, u2: f64, b: u32) {
        let u1 = u1 as u64;
        let u2 = u2 as u64;
        let x01 = u128::from(r0) + u128::from(P0) * u128::from(u1); // < 2^100
        let p01 = u128::from(P0) * u128::from(P1); // < 2^100
        let t0 = u128::from(p01 as u64) * u128::from(u2); // < 2^114
        let t1 = u128::from((p01 >> 64) as u64) * u128::from(u2); // < 2^86

        // ck = x01 + t0 + (t1 << 64), all limbs in u64 ranges.
        let (w0, c0) = {
            let (sum, ov) = (x01 as u64).overflowing_add(t0 as u64);
            (sum, u64::from(ov))
        };
        let mid = ((x01 >> 64) + (t0 >> 64)) as u64 + c0; // < 2^51
        let (w1, c1) = {
            let (sum, ov) = mid.overflowing_add(t1 as u64);
            (sum, u64::from(ov))
        };
        let w2 = ((t1 >> 64) as u64) + c1; // mid < 2^64: no carry into limb 2 beyond t1's
        let limbs = [w0, w1, w2];
        crate::arch::shift_add::add_shifted_bits(prod, &limbs, k as u64 * b as u64);
    }

    let mut k = 0;
    while k + 8 <= t {
        let r0v = load_residues(simd, &residues[k..k + 8]);
        let r1v = load_residues(simd, &residues[t + k..t + k + 8]);
        let r2v = load_residues(simd, &residues[2 * t + k..2 * t + k + 8]);
        // First layer modulo p1.
        let s1 = field1.addmod_lanes(r0v, f64x8::splat(simd, 0.0));
        let d1 = field1.submod_lanes(r1v, s1);
        let u1 = field1.mulmod_lanes(d1, inv01);
        // Second layer modulo p2. u1 lives in [0, p1) with p1 slightly above
        // p2, so it is canonicalized first; every input stays canonical and
        // the lane path is exact.
        let s2 = field2.addmod_lanes(r0v, f64x8::splat(simd, 0.0));
        let u1c = field2.addmod_lanes(u1, f64x8::splat(simd, 0.0));
        let x2 = field2.addmod_lanes(s2, field2.mulmod_lanes(pm2, u1c));
        let d2 = field2.submod_lanes(r2v, x2);
        let u2 = field2.mulmod_lanes(d2, c2);
        let u1_arr: [f64; 8] = u1.into();
        let u2_arr: [f64; 8] = u2.into();
        for j in 0..8 {
            write_digit3(prod, k + j, residues[k + j], u1_arr[j], u2_arr[j], b);
        }
        k += 8;
    }
    for k in k..t {
        let ck = garner_three(residues[k], residues[t + k], residues[2 * t + k]);
        crate::arch::shift_add::add_shifted_bits(prod, &ck, k as u64 * b as u64);
    }
}

/// Scalar three-prime Garner of one coefficient into three little-endian
/// limbs (the scalar tail of [`garner_write_back_3`]).
pub(super) fn garner_three(r0: u64, r1: u64, r2: u64) -> [u64; 3] {
    let s1 = if r0 >= P1 { r0 - P1 } else { r0 };
    let d1 = if r1 >= s1 { r1 - s1 } else { r1 + P1 - s1 };
    let u1 = (u128::from(d1) * u128::from(INV_P0_MOD_P1) % u128::from(P1)) as u64;
    let x01 = u128::from(r0) + u128::from(P0) * u128::from(u1);
    let x2 = (x01 % u128::from(P2)) as u64;
    let d2 = if r2 >= x2 { r2 - x2 } else { r2 + P2 - x2 };
    let u2 = (u128::from(d2) * u128::from(INV_P01_MOD_P2) % u128::from(P2)) as u64;

    let x01 = u128::from(r0) + u128::from(P0) * u128::from(u1);
    let p01 = u128::from(P0) * u128::from(P1);
    let t0 = u128::from(p01 as u64) * u128::from(u2);
    let t1 = u128::from((p01 >> 64) as u64) * u128::from(u2);
    let (w0, c0) = {
        let (sum, ov) = (x01 as u64).overflowing_add(t0 as u64);
        (sum, u64::from(ov))
    };
    let mid = ((x01 >> 64) + (t0 >> 64)) as u64 + c0;
    let (w1, c1) = {
        let (sum, ov) = mid.overflowing_add(t1 as u64);
        (sum, u64::from(ov))
    };
    let w2 = ((t1 >> 64) as u64) + c1; // mid < 2^64: no carry into limb 2 beyond t1's
    [w0, w1, w2]
}

/// Four-prime Garner write-back (product below `P0 * P1 * P2 * P3 ~ 2^200`).
///
/// Incremental Garner extended by one layer over
/// [`garner_write_back_3`]: `u3 = (r3 - x012 mod p3) * inv(p0*p1*p2) mod
/// p3`, `ck = x012 + (p0*p1*p2) * u3`. The mod-`p3` steps run on lanes
/// through [`Field::P3`], reducing the sub-products by their residuals
/// `p0 - p3 = 219 * 2^32` and `p0 * p1 mod p3` ([`PM01_MOD_P3`]); the
/// 200-bit reconstruction stays scalar in four limbs.
pub(super) fn garner_write_back_4(residues: &[u64], t: usize, b: u32, prod: &mut [Word]) {
    dispatch!(super::level(), simd => garner_write_back_4_impl(simd, residues, t, b, prod));
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn garner_write_back_4_impl<S: Simd>(
    simd: S,
    residues: &[u64],
    t: usize,
    b: u32,
    prod: &mut [Word],
) {
    let field1 = Field::P1;
    let field2 = Field::P2;
    let field3 = Field::P3;
    let inv01 = f64x8::splat(simd, INV_P0_MOD_P1 as f64);
    let pm2 = f64x8::splat(simd, (P0 - P2) as f64);
    let c2 = f64x8::splat(simd, INV_P01_MOD_P2 as f64);
    let pm3 = f64x8::splat(simd, (P0 - P3) as f64);
    let pm01 = f64x8::splat(simd, PM01_MOD_P3 as f64);
    let c3 = f64x8::splat(simd, INV_P012_MOD_P3 as f64);

    let mut k = 0;
    while k + 8 <= t {
        let r0v = load_residues(simd, &residues[k..k + 8]);
        let r1v = load_residues(simd, &residues[t + k..t + k + 8]);
        let r2v = load_residues(simd, &residues[2 * t + k..2 * t + k + 8]);
        let r3v = load_residues(simd, &residues[3 * t + k..3 * t + k + 8]);
        // First layer modulo p1.
        let s1 = field1.addmod_lanes(r0v, f64x8::splat(simd, 0.0));
        let d1 = field1.submod_lanes(r1v, s1);
        let u1 = field1.mulmod_lanes(d1, inv01);
        // Second layer modulo p2 (see `garner_write_back_3`).
        let s2 = field2.addmod_lanes(r0v, f64x8::splat(simd, 0.0));
        let u1c = field2.addmod_lanes(u1, f64x8::splat(simd, 0.0));
        let x2 = field2.addmod_lanes(s2, field2.mulmod_lanes(pm2, u1c));
        let d2 = field2.submod_lanes(r2v, x2);
        let u2 = field2.mulmod_lanes(d2, c2);
        // Third layer modulo p3: x012 = r0 + (p0 - p3) * u1
        // + (p0 * p1 mod p3) * u2 (mod p3), every input canonicalized
        // (u1 < p1 and u2 < p2 sit a hair above p3, and p0 < 2 * p3).
        let s3 = field3.addmod_lanes(r0v, f64x8::splat(simd, 0.0));
        let u1p = field3.addmod_lanes(u1, f64x8::splat(simd, 0.0));
        let u2p = field3.addmod_lanes(u2, f64x8::splat(simd, 0.0));
        let x3 = field3.addmod_lanes(s3, field3.mulmod_lanes(pm3, u1p));
        let x3 = field3.addmod_lanes(x3, field3.mulmod_lanes(pm01, u2p));
        let d3 = field3.submod_lanes(r3v, x3);
        let u3 = field3.mulmod_lanes(d3, c3);
        let u1_arr: [f64; 8] = u1.into();
        let u2_arr: [f64; 8] = u2.into();
        let u3_arr: [f64; 8] = u3.into();
        for j in 0..8 {
            write_digit4(
                prod,
                k + j,
                residues[k + j],
                u1_arr[j] as u64,
                u2_arr[j] as u64,
                u3_arr[j] as u64,
                b,
            );
        }
        k += 8;
    }
    for k in k..t {
        let ck =
            garner_four(residues[k], residues[t + k], residues[2 * t + k], residues[3 * t + k]);
        crate::arch::shift_add::add_shifted_bits(prod, &ck, k as u64 * b as u64);
    }
}

/// Reconstruct one four-prime coefficient
/// `ck = r0 + p0 * u1 + (p0 * p1) * u2 + (p0 * p1 * p2) * u3` (`< 2^200`)
/// into four little-endian limbs. Shared by the lane path's per-digit
/// builder and the scalar tail.
fn reconstruct4(r0: u64, u1: u64, u2: u64, u3: u64) -> [u64; 4] {
    let x01 = u128::from(r0) + u128::from(P0) * u128::from(u1); // < 2^100
    let p01 = u128::from(P0) * u128::from(P1); // < 2^100

    // x012 = x01 + p01 * u2 (< 2^151), in three limbs.
    let t0 = u128::from(p01 as u64) * u128::from(u2); // < 2^114
    let t1 = u128::from((p01 >> 64) as u64) * u128::from(u2); // < 2^87
    let (l0, c0) = {
        let (sum, ov) = (x01 as u64).overflowing_add(t0 as u64);
        (sum, u64::from(ov))
    };
    let mid = (x01 >> 64) + (t0 >> 64) + u128::from(c0); // < 2^51
    let (l1, c1) = {
        let (sum, ov) = (mid as u64).overflowing_add(t1 as u64);
        (sum, u64::from(ov))
    };
    let l2 = ((mid >> 64) + (t1 >> 64) + u128::from(c1)) as u64; // < 2^24

    // p012 = p01 * P2 (< 2^151), in three limbs.
    let m0 = u128::from(p01 as u64) * u128::from(P2); // < 2^114
    let m1t = u128::from((p01 >> 64) as u64) * u128::from(P2); // < 2^87
    let m1w = (m0 >> 64) + m1t; // < 2^88
    let m1 = m1w as u64;
    let m2 = (m1w >> 64) as u64; // < 2^24
                                 // ck = x012 + u3 * p012, accumulated region-wise in u128.
    let r0v = u128::from(l0) + u128::from(u3) * (m0 & u64::MAX as u128);
    let w0 = r0v as u64;
    // u3 * p012 = u3*L0 + (u3*L1) << 64 + (u3*L2) << 128: each product
    // spans two adjacent regions, and its high part travels through the
    // previous region's carry — never added explicitly.
    let r1v = u128::from(l1) + (r0v >> 64) + u128::from(u3) * u128::from(m1);
    let w1 = r1v as u64;
    let r2v = u128::from(l2) + (r1v >> 64) + u128::from(u3) * u128::from(m2);
    let w2 = r2v as u64;
    let w3 = (r2v >> 64) as u64;
    [w0, w1, w2, w3]
}

/// One four-prime coefficient's lane-path write-back: the lane round's
/// `u1`, `u2`, `u3` are canonical residues (exact in binary64), so the
/// `as u64` casts recover them exactly.
fn write_digit4(prod: &mut [Word], k: usize, r0: u64, u1: u64, u2: u64, u3: u64, b: u32) {
    let limbs = reconstruct4(r0, u1, u2, u3);
    crate::arch::shift_add::add_shifted_bits(prod, &limbs, k as u64 * b as u64);
}

/// Scalar four-prime Garner of one coefficient into four little-endian
/// limbs (the scalar tail of [`garner_write_back_4`]). The mod-`p3`
/// rounds ride the same residuals as the lane path — `x012 mod p3`
/// never materializes its 151-bit value.
pub(super) fn garner_four(r0: u64, r1: u64, r2: u64, r3: u64) -> [u64; 4] {
    let s1 = if r0 >= P1 { r0 - P1 } else { r0 };
    let d1 = if r1 >= s1 { r1 - s1 } else { r1 + P1 - s1 };
    let u1 = (u128::from(d1) * u128::from(INV_P0_MOD_P1) % u128::from(P1)) as u64;
    let x2 = ((u128::from(r0) + u128::from(P0 - P2) * u128::from(u1)) % u128::from(P2)) as u64;
    let d2 = if r2 >= x2 { r2 - x2 } else { r2 + P2 - x2 };
    let u2 = (u128::from(d2) * u128::from(INV_P01_MOD_P2) % u128::from(P2)) as u64;
    let x3 = ((u128::from(r0)
        + u128::from(P0 - P3) * u128::from(u1)
        + u128::from(PM01_MOD_P3) * u128::from(u2))
        % u128::from(P3)) as u64;
    let d3 = if r3 >= x3 { r3 - x3 } else { r3 + P3 - x3 };
    let u3 = (u128::from(d3) * u128::from(INV_P012_MOD_P3) % u128::from(P3)) as u64;
    reconstruct4(r0, u1, u2, u3)
}

/// Load eight little-endian u64 residues (all below 2^50, exact in f64)
/// into a lane vector.
#[cfg_attr(not(debug_assertions), inline(always))]
fn load_residues<S: Simd>(simd: S, residues: &[u64]) -> f64x8<S> {
    debug_assert!(residues.len() == 8);
    f64x8::from_fn(simd, |i| residues[i] as f64)
}
