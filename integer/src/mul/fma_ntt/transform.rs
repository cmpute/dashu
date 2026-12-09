//! Radix-2 DIF/DIT NTT on `f64` lanes over a [`Field`](super::field::Field).
//!
//! The forward transform is a Gentleman-Sande decimation-in-frequency sweep:
//! natural-order input, **bit-reversed output** (blocks halve each stage, the
//! twiddle multiply rides on the difference). The inverse transform is a
//! Cooley-Tukey decimation-in-time sweep: **bit-reversed input**, natural-
//! order output (blocks double each stage, the twiddle multiply rides on the
//! upper half). Composed around the pointwise product the bit-reversals
//! cancel, so the multiplication pipeline runs no explicit permutation.
//!
//! Stage twiddle tables are generated once per stage (by exact modular
//! multiplication, never by floating-point trigonometry) and shared by all
//! blocks of the stage.
//!
//! Butterfly inputs, outputs and roots all stay in the canonical range
//! `[0, p)`; see the [`field`](super::field) module for the arithmetic
//! contracts. Stages smaller than 16 points run a scalar kernel; from 16
//! points up, the half-stage length is a multiple of 8 and the butterflies
//! process eight lanes at a time.

use super::field::Field;
use wide::f64x8;
/// In-place forward transform of `a[..len]`: natural order in,
/// **bit-reversed order out** (Gentleman-Sande decimation in frequency).
///
/// `scratch` is twiddle workspace, `scratch.len() >= len / 2`.
pub(crate) fn forward(a: &mut [f64], len: usize, field: Field, omega: f64, scratch: &mut [f64]) {
    dif_sweep(a, len, field, omega, scratch);
}

/// In-place forward transform of two arrays sharing each stage's twiddle
/// table (halves the root-table cost of a plain multiplication).
///
/// Both arrays must have length `len`; `scratch.len() >= len / 2`. Outputs
/// are in bit-reversed order.
pub(crate) fn forward_pair(
    a: &mut [f64],
    b: &mut [f64],
    len: usize,
    field: Field,
    omega: f64,
    scratch: &mut [f64],
) {
    dif_sweep_pair(a, b, len, field, omega, scratch);
}

/// In-place inverse transform of `a[..len]`: **bit-reversed order in**,
/// natural order out (Cooley-Tukey decimation in time), normalized by the
/// factor `1/len`.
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
    dit_sweep(a, len, field, omega_inv, scratch);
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

/// Stage-major twiddle table for transforms of `len` points in one
/// direction: the per-stage tables (half sizes 1, 2, 4, .., len/2)
/// concatenated in increasing order, `table.len() >= len - 1`; the stage
/// with half-size `h` starts at offset `h - 1`. Building once and reusing
/// across transforms replaces the per-stage regeneration that otherwise
/// runs a serial scalar chain per transform call.
pub(crate) fn build_stage_table(table: &mut [f64], len: usize, field: Field, root: f64) {
    debug_assert!(len.is_power_of_two() && len >= 2 && table.len() + 1 >= len);
    let log_len = len.trailing_zeros();
    let roots = stage_roots(field, root, log_len);
    let mut offset = 0;
    for (stage, &r) in roots[..=log_len as usize].iter().enumerate().skip(1) {
        let h = (1usize << stage) / 2;
        gen_twiddles(&mut table[offset..], h, r, field);
        offset += h;
    }
    debug_assert_eq!(offset + 1, len);
}

/// In-place forward transform over a [`build_stage_table`] layout:
/// natural order in, **bit-reversed order out**.
pub(crate) fn forward_with_table(a: &mut [f64], len: usize, field: Field, table: &[f64]) {
    debug_assert!(a.len() >= len && table.len() + 1 >= len);
    for stage in (1..=len.trailing_zeros()).rev() {
        let m = 1usize << stage;
        let h = m / 2;
        let w = &table[h - 1..2 * h - 1];
        if m < 16 {
            scalar_stage_dif(a, None, len, m, h, field, w);
        } else {
            simd_stage_dif(a, None, len, m, h, field, w);
        }
    }
}

/// In-place inverse transform over a [`build_stage_table`] layout built
/// from `omega_inv`: **bit-reversed order in**, natural order out,
/// normalized by `1/len`.
pub(crate) fn inverse_with_table(a: &mut [f64], len: usize, field: Field, table: &[f64]) {
    debug_assert!(a.len() >= len && table.len() + 1 >= len);
    for stage in 1..=len.trailing_zeros() {
        let m = 1usize << stage;
        let h = m / 2;
        let w = &table[h - 1..2 * h - 1];
        if m < 16 {
            scalar_stage_dit(a, len, m, h, field, w);
        } else {
            simd_stage_dit(a, len, m, h, field, w);
        }
    }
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

/// Stage twiddle table W[j] = w^j for j in 0..h, assembled from the base
/// powers w^0..w^7 and the stride chain (w^8)^q: only h/8 + 7 of the
/// entries run on the sequential scalar chain, the rest come from one
/// vectorized modular multiply per group of eight.
fn gen_twiddles(scratch: &mut [f64], h: usize, root: f64, field: Field) {
    // W[0] = root^0 = 1 must be set explicitly: this function may run
    // before any other stage (the DIF sweep starts at the full length),
    // and a freshly allocated scratch is zero-filled.
    scratch[0] = 1.0;
    if h <= 8 {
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
}

/// Per-stage root table for block sizes 2^1..2^log_len: roots[i] is
/// omega^(2^32 / 2^i), an order-2^i root of unity. The largest root needs
/// `32 - log_len` squarings of omega; each smaller root is the square of
/// the next-larger one.
fn stage_roots(field: Field, omega: f64, log_len: u32) -> [f64; 33] {
    let mut roots = [1.0f64; 33];
    roots[log_len as usize] = pow_squarings(field, omega, 32 - log_len);
    for i in (1..log_len as usize).rev() {
        roots[i] = field.mulmod(roots[i + 1], roots[i + 1]);
    }
    roots
}

/// Gentleman-Sande decimation-in-frequency sweep: blocks halve from `len`
/// down to 2, each butterfly folds the pair's sum into the lower half and
/// the twiddle-multiplied difference into the upper half. Natural order in,
/// bit-reversed order out. Two operands may share the sweep.
fn dif_sweep_pair_impl(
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

    let log_len = len.trailing_zeros();
    let roots = stage_roots(field, omega, log_len);

    for (stage, &root) in roots[..=log_len as usize].iter().enumerate().skip(1).rev() {
        let m = 1 << stage;
        let h = m / 2;
        gen_twiddles(scratch, h, root, field);

        if m < 16 {
            scalar_stage_dif(a, b.as_deref_mut(), len, m, h, field, scratch);
        } else {
            simd_stage_dif(a, b.as_deref_mut(), len, m, h, field, scratch);
        }
    }
}

fn dif_sweep(a: &mut [f64], len: usize, field: Field, omega: f64, scratch: &mut [f64]) {
    dif_sweep_pair_impl(None, a, len, field, omega, scratch);
}

fn dif_sweep_pair(
    a: &mut [f64],
    b: &mut [f64],
    len: usize,
    field: Field,
    omega: f64,
    scratch: &mut [f64],
) {
    dif_sweep_pair_impl(Some(b), a, len, field, omega, scratch);
}

/// Cooley-Tukey decimation-in-time sweep: blocks grow from 2 to `len`, each
/// butterfly multiplies the upper half by the stage twiddle and folds it
/// into both halves. Bit-reversed order in, natural order out. `b`, when
/// present, is transformed alongside `a`.
fn dit_sweep(a: &mut [f64], len: usize, field: Field, omega_inv: f64, scratch: &mut [f64]) {
    let log_len = len.trailing_zeros();
    let roots = stage_roots(field, omega_inv, log_len);

    for (stage, &root) in roots[..=log_len as usize].iter().enumerate().skip(1) {
        let m = 1 << stage;
        let h = m / 2;
        gen_twiddles(scratch, h, root, field);
        if m < 16 {
            scalar_stage_dit(a, len, m, h, field, scratch);
        } else {
            simd_stage_dit(a, len, m, h, field, scratch);
        }
    }
}

/// DIF butterflies for one stage, one lane at a time: the pair's sum stays
/// in the lower half, the twiddle-multiplied difference moves to the upper
/// half. The two operands' blocks are interleaved so each twiddle load
/// serves both.
fn scalar_stage_dif(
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
                    butterfly_dif(&mut lo[j], &mut hi[j], scratch[j], field);
                    butterfly_dif(&mut blo[j], &mut bhi[j], scratch[j], field);
                }
            }
        }
        None => {
            for block in a[..len].chunks_exact_mut(m) {
                let (lo, hi) = block.split_at_mut(h);
                for j in 0..h {
                    butterfly_dif(&mut lo[j], &mut hi[j], scratch[j], field);
                }
            }
        }
    }
}

/// One DIF butterfly: `(lo, hi) <- (u + v, (u - v) * w)`.
#[inline]
fn butterfly_dif(lo: &mut f64, hi: &mut f64, w: f64, field: Field) {
    let u = *lo;
    let v = *hi;
    *lo = field.addmod(u, v);
    let d = field.submod(u, v);
    *hi = if w == 1.0 { d } else { field.mulmod(d, w) };
}

/// DIF butterflies for one 2h-point block, eight lanes at a time. Requires
/// `h % 8 == 0`, which holds for every stage of at least 16 points.
#[inline]
fn simd_block_dif(lo: &mut [f64], hi: &mut [f64], scratch: &[f64], h: usize, field: Field) {
    for j in (0..h).step_by(8) {
        let w = load8(scratch, j);
        let u = load8(lo, j);
        let v = load8(hi, j);
        let s = field.addmod_lanes(u, v);
        let d = field.mulmod_lanes(field.submod_lanes(u, v), w);
        store8(lo, j, s);
        store8(hi, j, d);
    }
}

/// DIF butterflies for one stage, eight lanes at a time, interleaving the
/// two operands' blocks.
fn simd_stage_dif(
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
                simd_block_dif(lo, hi, scratch, h, field);
                simd_block_dif(blo, bhi, scratch, h, field);
            }
        }
        None => {
            for block in a[..len].chunks_exact_mut(m) {
                let (lo, hi) = block.split_at_mut(h);
                simd_block_dif(lo, hi, scratch, h, field);
            }
        }
    }
}

/// DIT butterflies for one stage, one lane at a time: the twiddle-multiplied
/// upper half folds into both output halves.
fn scalar_stage_dit(
    operand: &mut [f64],
    len: usize,
    m: usize,
    h: usize,
    field: Field,
    scratch: &[f64],
) {
    for block in operand[..len].chunks_exact_mut(m) {
        let (lo, hi) = block.split_at_mut(h);
        for j in 0..h {
            butterfly_dit(&mut lo[j], &mut hi[j], scratch[j], field);
        }
    }
}

/// One DIT butterfly: `(lo, hi) <- (u + w*v, u - w*v)`.
#[inline]
fn butterfly_dit(lo: &mut f64, hi: &mut f64, w: f64, field: Field) {
    let v = if w == 1.0 { *hi } else { field.mulmod(*hi, w) };
    let u = *lo;
    *lo = field.addmod(u, v);
    *hi = field.submod(u, v);
}

/// DIT butterflies for one 2h-point block, eight lanes at a time. Requires
/// `h % 8 == 0`.
#[inline]
fn simd_block_dit(lo: &mut [f64], hi: &mut [f64], scratch: &[f64], h: usize, field: Field) {
    for j in (0..h).step_by(8) {
        let w = load8(scratch, j);
        let u = load8(lo, j);
        let v = field.mulmod_lanes(load8(hi, j), w);
        store8(lo, j, field.addmod_lanes(u, v));
        store8(hi, j, field.submod_lanes(u, v));
    }
}

/// DIT butterflies for one stage, eight lanes at a time.
fn simd_stage_dit(
    operand: &mut [f64],
    len: usize,
    m: usize,
    h: usize,
    field: Field,
    scratch: &[f64],
) {
    debug_assert!(h >= 8 && h % 8 == 0);
    for block in operand[..len].chunks_exact_mut(m) {
        let (lo, hi) = block.split_at_mut(h);
        simd_block_dit(lo, hi, scratch, h, field);
    }
}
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

    /// Index bit-reversed within `len` bits: position i of the
    /// Gentleman-Sande output holds X[rev(i)].
    fn rev_index(i: usize, len: usize) -> usize {
        (i.reverse_bits()) >> (usize::BITS - len.trailing_zeros())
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
                // The GS-DIF output is bit-reversed: position i holds
                // X[rev(i)] of the natural-order spectrum.
                for (i, &e) in expected.iter().enumerate() {
                    assert_eq!(
                        buf[rev_index(i, len)],
                        e as f64,
                        "field {field:?} len {len} k={k}",
                        k = i
                    );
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
    fn test_table_transforms_match_oneshot() {
        // The prebuilt-table variants must produce bit-identical results to
        // the generate-per-call ones (same tables, same sweep order).
        for field in [Field::P0, Field::P1] {
            let (omega, omega_inv) = omega_of(field);
            let mut state = 0xdead_beef_cafe_0005u64;
            for &len in &[2usize, 4, 8, 32, 64] {
                let input = random_input(field, len, &mut state);
                let mut scratch = vec![0.0; len / 2];

                let mut buf1 = as_f64(&input);
                forward(&mut buf1, len, field, omega, &mut scratch);
                inverse(&mut buf1, len, field, omega_inv, &mut scratch);

                let mut fwd_table = vec![0.0; len - 1];
                let mut inv_table = vec![0.0; len - 1];
                build_stage_table(&mut fwd_table, len, field, omega);
                build_stage_table(&mut inv_table, len, field, omega_inv);
                let mut buf2 = as_f64(&input);
                forward_with_table(&mut buf2, len, field, &fwd_table);
                inverse_with_table(&mut buf2, len, field, &inv_table);

                assert_eq!(buf1, buf2, "table roundtrip len {len}");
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
                    assert_eq!(
                        buf[rev_index(i, len)],
                        e as f64,
                        "short-stage len {len} k={k}",
                        k = i
                    );
                }
                inverse(&mut buf, len, field, omega_inv, &mut scratch);
                assert_eq!(&buf[..len], &as_f64(&input)[..]);
            }
        }
    }
}
