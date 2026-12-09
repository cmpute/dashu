//! Radix-2 DIT NTT on `f64` lanes over a [`Field`](super::field::Field).
//!
//! Both directions take natural-order input and produce natural-order output:
//! the array is bit-reversed first, then the transform length grows from 2 by
//! successive doubling. Stage twiddle tables are generated once per stage
//! (by exact modular multiplication, never by floating-point trigonometry)
//! and shared by all blocks of the stage.
//!
//! Butterfly inputs, outputs and roots all stay in the canonical range
//! `[0, p)`; see the [`field`](super::field) module for the arithmetic
//! contracts. Stages smaller than 16 points run a scalar kernel; from 16
//! points up, the half-stage length is a multiple of 8 and the butterflies
//! process eight lanes at a time.

use super::field::Field;
use crate::mul::ntt::transform::bit_reverse;
use wide::f64x8;

/// In-place forward transform of `a[..len]` (natural order in and out).
///
/// `scratch` is twiddle workspace, `scratch.len() >= len / 2`.
pub(crate) fn forward(a: &mut [f64], len: usize, field: Field, omega: f64, scratch: &mut [f64]) {
    transform(a, len, field, omega, scratch);
}

/// In-place forward transform of two arrays sharing each stage's twiddle
/// table (halves the root-table cost of a plain multiplication).
///
/// Both arrays must have length `len`; `scratch.len() >= len / 2`.
pub(crate) fn forward_pair(
    a: &mut [f64],
    b: &mut [f64],
    len: usize,
    field: Field,
    omega: f64,
    scratch: &mut [f64],
) {
    transform_pair(a, b, len, field, omega, scratch);
}

/// In-place inverse transform of `a[..len]` (natural order in and out),
/// normalized by the factor `1/len`.
///
/// `omega_inv` is the inverse of the order-`2^32` root of unity modulo the
/// field's prime; `scratch.len() >= len / 2`.
pub(crate) fn inverse(
    a: &mut [f64],
    len: usize,
    field: Field,
    omega_inv: f64,
    scratch: &mut [f64],
) {
    transform(a, len, field, omega_inv, scratch);
    // Scale by the inverse of len (len is a power of two below 2^32).
    let inv_len = inverse_power_of_two_mod_p(len.trailing_zeros(), field.modulus_u64()) as f64;
    debug_assert!(inv_len < field.modulus());
    for chunk in a[..len].chunks_exact_mut(8) {
        let v = load8(chunk, 0);
        store8(chunk, 0, field.mulmod_lanes(v, f64x8::splat(inv_len)));
    }
    for x in &mut a[len - len % 8..] {
        *x = field.mulmod(*x, inv_len);
    }
}

/// Pointwise modular product of two transformed spectra, in place on `a`.
pub(crate) fn pointwise_mul(a: &mut [f64], b: &[f64], len: usize, field: Field) {
    debug_assert!(a.len() >= len && b.len() >= len);
    let mut i = 0;
    while i + 8 <= len {
        let va = load8(a, i);
        let vb = load8(b, i);
        store8(a, i, field.mulmod_lanes(va, vb));
        i += 8;
    }
    for (x, &y) in a[i..len].iter_mut().zip(&b[i..len]) {
        *x = field.mulmod(*x, y);
    }
}

/// Pointwise modular square of a transformed spectrum, in place.
pub(crate) fn pointwise_sqr(a: &mut [f64], len: usize, field: Field) {
    let mut i = 0;
    while i + 8 <= len {
        let v = load8(a, i);
        store8(a, i, field.mulmod_lanes(v, v));
        i += 8;
    }
    for x in &mut a[i..len] {
        *x = field.mulmod(*x, *x);
    }
}

/// Shared butterfly sweep: bit-reverse, then grow the block size `m` from 2
/// to `len`, generating each stage's twiddle table once.
fn transform(a: &mut [f64], len: usize, field: Field, omega: f64, scratch: &mut [f64]) {
    transform_pair_impl(None, a, len, field, omega, scratch);
}

fn transform_pair(
    a: &mut [f64],
    b: &mut [f64],
    len: usize,
    field: Field,
    omega: f64,
    scratch: &mut [f64],
) {
    transform_pair_impl(Some(b), a, len, field, omega, scratch);
}

fn transform_pair_impl(
    mut b: Option<&mut [f64]>,
    a: &mut [f64],
    len: usize,
    field: Field,
    omega: f64,
    scratch: &mut [f64],
) {
    debug_assert!(a.len() >= len && scratch.len() >= len / 2);
    debug_assert!(len.is_power_of_two() && len >= 2);
    if let Some(b) = &b {
        debug_assert!(b.len() >= len);
    }

    bit_reverse(&mut a[..len]);
    if let Some(b) = b.as_deref_mut() {
        bit_reverse(&mut b[..len]);
    }

    // Stage root for size m is omega^(2^32/m): order-m root of unity. The
    // root for the full length needs `32 - log2(len)` squarings of omega;
    // each smaller stage's root is the square of the next-larger stage's
    // root. roots[i] holds the root for block size 2^i.
    let log_len = len.trailing_zeros();
    let mut roots = [1.0f64; 33];
    roots[log_len as usize] = pow_squarings(field, omega, 32 - log_len);
    for i in (1..log_len as usize).rev() {
        roots[i] = field.mulmod(roots[i + 1], roots[i + 1]);
    }

    for (stage, &root) in roots[..=log_len as usize].iter().enumerate().skip(1) {
        let m = 1 << stage;
        let h = m / 2;
        // W[j] = w_m^j for j in 0..h, assembled from the base powers
        // w^0..w^7 and the stride chain (w^8)^q: only h/8 + 7 of the
        // entries are computed on the sequential scalar chain, the rest
        // come from one vectorized modular multiply per group of eight.
        if h <= 8 {
            scratch[0] = 1.0;
            for j in 1..h {
                scratch[j] = field.mulmod(scratch[j - 1], root);
            }
        } else {
            debug_assert!(h % 8 == 0);
            for j in 1..8 {
                scratch[j] = field.mulmod(scratch[j - 1], root);
            }
            let base = load8(scratch, 0);
            let w8 = {
                let w2 = field.mulmod(root, root);
                let w4 = field.mulmod(w2, w2);
                field.mulmod(w4, w4)
            };
            let mut stride = w8;
            for chunk in (8..h).step_by(8) {
                store8(scratch, chunk, field.mulmod_lanes(f64x8::splat(stride), base));
                stride = field.mulmod(stride, w8);
            }
        }

        if m < 16 {
            scalar_stage(a, b.as_deref_mut(), len, m, h, field, scratch);
        } else {
            simd_stage(a, b.as_deref_mut(), len, m, h, field, scratch);
        }
    }
}

/// Butterflies for one stage, one lane at a time. The two operands'
/// blocks are processed interleaved so each twiddle load serves both.
fn scalar_stage(
    a: &mut [f64],
    b: Option<&mut [f64]>,
    len: usize,
    m: usize,
    h: usize,
    field: Field,
    scratch: &[f64],
) {
    match b {
        Some(b) => {
            let mut b_blocks = b[..len].chunks_exact_mut(m);
            for a_block in a[..len].chunks_exact_mut(m) {
                let b_block = b_blocks.next().unwrap();
                let (lo, hi) = a_block.split_at_mut(h);
                let (blo, bhi) = b_block.split_at_mut(h);
                for j in 0..h {
                    butterfly1(&mut lo[j], &mut hi[j], scratch[j], field);
                    butterfly1(&mut blo[j], &mut bhi[j], scratch[j], field);
                }
            }
        }
        None => {
            for block in a[..len].chunks_exact_mut(m) {
                let (lo, hi) = block.split_at_mut(h);
                for j in 0..h {
                    butterfly1(&mut lo[j], &mut hi[j], scratch[j], field);
                }
            }
        }
    }
}

/// One butterfly on a single pair: `(lo, hi) <- (lo + w·hi, lo - w·hi)`.
#[inline]
fn butterfly1(lo: &mut f64, hi: &mut f64, w: f64, field: Field) {
    let u = *lo;
    let v = if w == 1.0 { *hi } else { field.mulmod(*hi, w) };
    *lo = field.addmod(u, v);
    *hi = field.submod(u, v);
}

/// Butterflies for one 2h-point block, eight lanes at a time. Requires
/// `h % 8 == 0`, which holds for every stage of at least 16 points.
#[inline]
fn simd_block(lo: &mut [f64], hi: &mut [f64], scratch: &[f64], h: usize, field: Field) {
    for j in (0..h).step_by(8) {
        let w = load8(scratch, j);
        let u = load8(lo, j);
        let v = field.mulmod_lanes(load8(hi, j), w);
        store8(lo, j, field.addmod_lanes(u, v));
        store8(hi, j, field.submod_lanes(u, v));
    }
}

/// Butterflies for one stage, eight lanes at a time. The two operands'
/// blocks are processed interleaved so each twiddle load serves both.
fn simd_stage(
    a: &mut [f64],
    b: Option<&mut [f64]>,
    len: usize,
    m: usize,
    h: usize,
    field: Field,
    scratch: &[f64],
) {
    debug_assert!(h >= 8 && h % 8 == 0);
    match b {
        Some(b) => {
            let mut b_blocks = b[..len].chunks_exact_mut(m);
            for a_block in a[..len].chunks_exact_mut(m) {
                let b_block = b_blocks.next().unwrap();
                let (lo, hi) = a_block.split_at_mut(h);
                let (blo, bhi) = b_block.split_at_mut(h);
                simd_block(lo, hi, scratch, h, field);
                simd_block(blo, bhi, scratch, h, field);
            }
        }
        None => {
            for block in a[..len].chunks_exact_mut(m) {
                let (lo, hi) = block.split_at_mut(h);
                simd_block(lo, hi, scratch, h, field);
            }
        }
    }
}

#[inline]
fn load8(buf: &[f64], i: usize) -> f64x8 {
    let mut arr = [0.0f64; 8];
    arr.copy_from_slice(&buf[i..i + 8]);
    f64x8::from(arr)
}

#[inline]
fn store8(buf: &mut [f64], i: usize, v: f64x8) {
    let arr: [f64; 8] = v.into();
    buf[i..i + 8].copy_from_slice(&arr);
}

/// `omega` raised to `2^exp` modulo the field's prime, by exact squarings.
fn pow_squarings(field: Field, omega: f64, exp: u32) -> f64 {
    let mut v = omega;
    for _ in 0..exp {
        v = field.mulmod(v, v);
    }
    v
}

/// The inverse of `2^k` modulo `p`: successive "divide by two with
/// conditional addition of the odd prime".
fn inverse_power_of_two_mod_p(k: u32, p: u64) -> u64 {
    let mut r = (p + 1) / 2; // inverse of 2
    for _ in 1..k {
        r = if r & 1 == 0 { r / 2 } else { (r + p) / 2 };
    }
    r
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mul::fma_ntt::field::{OMEGA0, OMEGA1, OMEGA_INV0, OMEGA_INV1, P0};

    fn omega_of(field: Field) -> (f64, f64) {
        if field.modulus_u64() == P0 {
            (OMEGA0 as f64, OMEGA_INV0 as f64)
        } else {
            (OMEGA1 as f64, OMEGA_INV1 as f64)
        }
    }

    /// x^e mod p with u128 intermediates, for reference computations.
    fn pow_mod(x: u64, mut e: u64, p: u64) -> u64 {
        let mut acc: u128 = 1;
        let mut base: u128 = x as u128 % p as u128;
        while e > 0 {
            if e & 1 == 1 {
                acc = acc * base % p as u128;
            }
            base = base * base % p as u128;
            e >>= 1;
        }
        acc as u64
    }

    /// Naive integer DFT with the same length-L root the transform uses.
    fn naive_dft(input: &[u64], field: Field) -> Vec<u64> {
        let p = field.modulus_u64();
        let (omega, _) = omega_of(field);
        let l = input.len() as u64;
        // The transform's root is omega^(2^32/l), of order l.
        let lroot = pow_mod(omega as u64, (1u64 << 32) / l, p);
        (0..l as usize)
            .map(|k| {
                let mut acc: u128 = 0;
                for (j, &x) in input.iter().enumerate() {
                    let w = pow_mod(lroot, (j as u64 * k as u64) % l, p);
                    acc += (x as u128 * w as u128) % p as u128;
                }
                (acc % p as u128) as u64
            })
            .collect()
    }

    /// Naive cyclic convolution modulo p.
    fn naive_cyclic_conv(a: &[u64], b: &[u64], field: Field) -> Vec<u64> {
        let p = field.modulus_u64();
        let l = a.len();
        (0..l)
            .map(|k| {
                let mut acc: u128 = 0;
                for j in 0..l {
                    acc += (a[j] as u128 * b[(k + l - j) % l] as u128) % p as u128;
                }
                (acc % p as u128) as u64
            })
            .collect()
    }

    fn lcg(state: &mut u64) -> u64 {
        *state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        *state >> 16
    }

    fn random_input(field: Field, len: usize, state: &mut u64) -> Vec<u64> {
        (0..len).map(|_| lcg(state) % field.modulus_u64()).collect()
    }

    fn as_f64(input: &[u64]) -> Vec<f64> {
        input.iter().map(|&x| x as f64).collect()
    }

    #[test]
    fn test_forward_matches_naive_dft() {
        for field in [Field::P0, Field::P1] {
            let mut state = 0xdead_beef_cafe_0001u64;
            for &len in &[2usize, 4, 8, 16, 32] {
                let input = random_input(field, len, &mut state);
                let expected = naive_dft(&input, field);

                let mut buf = as_f64(&input);
                forward(&mut buf, len, field, omega_of(field).0, &mut vec![0.0; len / 2]);
                for (i, &e) in expected.iter().enumerate() {
                    assert_eq!(buf[i], e as f64, "field {field:?} len {len} k={k}", k = i);
                }
            }
        }
    }

    #[test]
    fn test_inverse_roundtrip() {
        for field in [Field::P0, Field::P1] {
            let (omega, omega_inv) = omega_of(field);
            let mut state = 0xdead_beef_cafe_0002u64;
            for &len in &[2usize, 4, 8, 16, 32, 64] {
                let input = random_input(field, len, &mut state);
                let mut buf = as_f64(&input);
                let mut scratch = vec![0.0; len / 2];
                forward(&mut buf, len, field, omega, &mut scratch);
                inverse(&mut buf, len, field, omega_inv, &mut scratch);
                for (i, &x) in input.iter().enumerate() {
                    assert_eq!(buf[i], x as f64, "roundtrip len {len} i={i}");
                }
            }
        }
    }

    #[test]
    fn test_impulse_and_constant() {
        for field in [Field::P0, Field::P1] {
            let (omega, omega_inv) = omega_of(field);
            let p = field.modulus_u64();
            let mut scratch = vec![0.0; 16];

            // Unit impulse transforms to the all-ones spectrum.
            let mut buf = vec![0.0f64; 16];
            buf[0] = 1.0;
            forward(&mut buf, 16, field, omega, &mut scratch);
            assert!(buf.iter().all(|&x| x == 1.0));

            // Constant input transforms to c*L at k = 0 and zero elsewhere.
            let c = 123_456_789u64;
            let mut buf = vec![c as f64; 16];
            forward(&mut buf, 16, field, omega, &mut scratch);
            assert_eq!(buf[0], ((c as u128 * 16) % p as u128) as f64);
            assert!(buf[1..].iter().all(|&x| x == 0.0));
            // And the inverse restores it.
            inverse(&mut buf, 16, field, omega_inv, &mut scratch);
            assert!(buf.iter().all(|&x| x == c as f64));
        }
    }

    #[test]
    fn test_convolution_via_pointwise() {
        for field in [Field::P0, Field::P1] {
            let (omega, omega_inv) = omega_of(field);
            let mut state = 0xdead_beef_cafe_0003u64;
            for &len in &[4usize, 8, 16, 32] {
                let a = random_input(field, len, &mut state);
                let b = random_input(field, len, &mut state);
                let expected = naive_cyclic_conv(&a, &b, field);

                let mut fa = as_f64(&a);
                let mut fb = as_f64(&b);
                let mut scratch = vec![0.0; len / 2];
                forward_pair(&mut fa, &mut fb, len, field, omega, &mut scratch);
                pointwise_mul(&mut fa, &fb, len, field);
                inverse(&mut fa, len, field, omega_inv, &mut scratch);
                for (i, &e) in expected.iter().enumerate() {
                    assert_eq!(fa[i], e as f64, "conv len {len} k={k}", k = i);
                }
            }
        }
    }

    #[test]
    fn test_inverse_power_of_two_mod_p() {
        for field in [Field::P0, Field::P1] {
            let p = field.modulus_u64();
            for k in 1u32..=32 {
                let inv = inverse_power_of_two_mod_p(k, p);
                assert_eq!((inv as u128 * (1u128 << k)) % p as u128, 1, "inv(2^{k}) mod p");
                assert!(inv < p);
            }
        }
    }

    #[test]
    fn test_transform_short_stages_below_simd_width() {
        // Lengths whose every stage runs the scalar kernel (m < 16).
        for field in [Field::P0] {
            let (omega, omega_inv) = omega_of(field);
            let mut state = 0xdead_beef_cafe_0004u64;
            for &len in &[2usize, 4, 8] {
                let input = random_input(field, len, &mut state);
                let expected = naive_dft(&input, field);
                let mut buf = as_f64(&input);
                let mut scratch = vec![0.0; len / 2];
                forward(&mut buf, len, field, omega, &mut scratch);
                for (i, &e) in expected.iter().enumerate() {
                    assert_eq!(buf[i], e as f64, "short-stage len {len} k={k}", k = i);
                }
                inverse(&mut buf, len, field, omega_inv, &mut scratch);
                assert_eq!(&buf[..len], &as_f64(&input)[..]);
            }
        }
    }
}
