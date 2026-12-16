//! Radix-2 DIF/DIT NTT on `f64` lanes over a `Field`.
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
//! Mixed-radix lengths `3 * 2^k` are supported alongside pure powers of
//! two: the forward runs one radix-3 stage first (three-point butterflies
//! over the three `2^k`-strided blocks, then the fractional pre-twiddles
//! `w^{n}` / `w^{2n}`), after which the three sub-transforms are pure
//! `2^k` and reuse the radix-2 machinery unchanged; the inverse runs the
//! sub-sweeps first and the radix-3 combine last, carrying the whole
//! `1/len` normalization in the fractional table. The radix-3 stage needs
//! an order-3 root, which lives outside the order-`2^32` root's coset, so
//! it is a separate per-field constant.
//!
//! Butterfly inputs, outputs and roots stay in the canonical range
//! `[0, p)`, with one deliberate exception: the DIF sweeps pass the biased
//! difference `u − v + p` (in `(0, 2p)`) as `mulmod`'s first operand,
//! which its budget admits — see the [`field`](super::field) module. The
//! DIF butterfly stays self-canonical (its difference rides *into* the
//! multiply, whose output is canonical); the DIT butterfly cannot do the
//! same, because its difference is taken *after* the multiply and a
//! biased upper half would re-enter the next stage's `addmod` through the
//! even sub-block. Stages smaller than 16 points run a scalar kernel;
//! from 16 points up, the half-stage length is a multiple of 8 and the
//! butterflies process eight lanes at a time.
//!
//! Measured verdict on the sweep shapes (why they look as they do): the
//! two operands of a product already share each stage's loop, and running
//! both primes' sweeps in one interleaved loop — four independent
//! butterfly chains per iteration instead of two — measured a few percent
//! slower on AVX2 at mixed-radix lengths and up to 15% slower at pure
//! powers of two: the out-of-order window already extracts the ILP the
//! dependency chains leave, and the extra concurrent load streams only
//! dilute the hardware prefetchers. The sweep kernels stay separate per
//! prime.

use super::field::Field;
use wide::f64x8;
/// In-place forward transform of `a[..len]`: natural order in,
/// **bit-reversed order out** (Gentleman-Sande decimation in frequency).
///
/// `scratch` is twiddle workspace, `scratch.len() >= table_scratch_len(len)`.
pub(crate) fn forward(a: &mut [f64], len: usize, field: Field, omega: f64, scratch: &mut [f64]) {
    if len % 3 == 0 {
        build_stage_table(scratch, len, field, omega, false);
        forward_with_table(a, len, field, scratch);
        return;
    }
    dif_sweep(a, len, field, omega, scratch);
}

/// In-place forward transform of two arrays sharing each stage's twiddle
/// table (halves the root-table cost of a plain multiplication).
///
/// Both arrays must have length `len`; `scratch.len() >= table_scratch_len(len)`.
/// Outputs are in bit-reversed order.
pub(crate) fn forward_pair(
    a: &mut [f64],
    b: &mut [f64],
    len: usize,
    field: Field,
    omega: f64,
    scratch: &mut [f64],
) {
    if len % 3 == 0 {
        build_stage_table(scratch, len, field, omega, false);
        let (_, s) = mixed_parts(len);
        let (frac, stage) = (&scratch[..2 * s], &scratch[2 * s..]);
        let omega3 = frac[s + s / 2];
        mixed_dif_pair_impl(Some(b), a, field, omega3, frac, stage);
        return;
    }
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
    if len % 3 == 0 {
        build_stage_table(scratch, len, field, omega_inv, true);
        inverse_with_table(a, len, field, scratch);
        return;
    }
    dit_sweep(a, len, field, omega_inv, scratch);
    scale_by_inverse_len(a, len, field);
}

/// Stage-major twiddle table for transforms of `len` points in one
/// direction: the per-stage tables (half sizes 1, 2, 4, .., len/2)
/// concatenated in increasing order, `table.len() >= len - 1`; the stage
/// with half-size `h` starts at offset `h - 1`. Building once and reusing
/// across transforms replaces the per-stage regeneration that otherwise
/// runs a serial scalar chain per transform call.
pub(crate) fn build_stage_table(
    table: &mut [f64],
    len: usize,
    field: Field,
    root: f64,
    inverse: bool,
) {
    debug_assert!(table.len() + 1 >= len && len >= 2);
    if len % 3 == 0 {
        let (k, s) = mixed_parts(len);
        let omega3 = field.omega3().expect("mixed lengths need a factor-3 field");
        // The full-length root: lenroot carries the 2^k order, omega3 the
        // 3 order; the inverse pairs lenroot^{-1} with omega3^{-1} =
        // omega3^2. The sub-transform root is w^3 (= lenroot^3: the
        // omega3 part cancels under the cube, leaving order 2^k).
        let lenroot = pow_squarings(field, root, 32 - k);
        let omega3x = if inverse {
            field.mulmod(omega3, omega3)
        } else {
            omega3
        };
        let w = field.mulmod(lenroot, omega3x);
        let w2 = field.mulmod(w, w);
        let sub_lenroot = field.mulmod(w, w2);
        // Fractional twiddles in two stride-1 regions (the radix-3
        // stage's SIMD butterflies load eight consecutive entries): the
        // r = 1 outputs need w^{n}, the r = 2 outputs w^{2n}. The inverse
        // regions fold in scale = inv3 * inv_s = 1/(3 * s): the sub-sweeps
        // run unscaled, so the combine carries the whole 1/len
        // normalization.
        let inv_s = inverse_power_of_two_mod_p(k, field.modulus_u64()) as f64;
        let scale = field.mulmod(field.inverse_of_three(), inv_s);
        gen_twiddles(&mut table[..s], s, w, field);
        gen_twiddles(&mut table[s..2 * s], s, w2, field);
        if inverse {
            let (region1, region2) = table[..2 * s].split_at_mut(s);
            for region in [region1, region2] {
                let mut i = 0;
                for chunk in region.chunks_exact_mut(8) {
                    store8(chunk, 0, field.mulmod_lanes(load8(chunk, 0), f64x8::splat(scale)));
                    i += 8;
                }
                for x in &mut region[i..] {
                    *x = field.mulmod(*x, scale);
                }
            }
        }
        // Sub-stage table (stages of the s-point sub-transform), written
        // in ascending-h order: the prebuilt sub-sweep walk reads stage
        // m's twiddles at offset (m/2) - 1, matching the pure layout.
        // Stage m = 2^j uses the root sub_lenroot^(s/m) — descending
        // squarings from sub_lenroot.
        let mut stage_roots_sub = [1.0f64; 32];
        stage_roots_sub[k as usize] = sub_lenroot;
        for j in (1..k as usize).rev() {
            stage_roots_sub[j] = field.mulmod(stage_roots_sub[j + 1], stage_roots_sub[j + 1]);
        }
        let mut offset = 2 * s;
        for (stage, &root) in stage_roots_sub.iter().enumerate().skip(1).take(k as usize) {
            let h = (1usize << stage) / 2;
            gen_twiddles(&mut table[offset..], h, root, field);
            offset += h;
        }
        debug_assert_eq!(offset + 1, len);
        return;
    }
    debug_assert!(len.is_power_of_two());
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
    if len % 3 == 0 {
        let (_, s) = mixed_parts(len);
        // The radix-3 stage uses omega3 = w^s = frac[s + s/2] (the second
        // fractional region holds w^{2i}, so its s/2 entry is exactly the
        // order-3 root of this transform).
        let (frac, stage) = (&table[..2 * s], &table[2 * s..]);
        let omega3 = frac[s + s / 2];
        mixed_dif_pair_impl(None, a, field, omega3, frac, stage);
        return;
    }
    dif_prebuilt(a, len, field, table);
}

/// In-place inverse transform over a [`build_stage_table`] layout built
/// from `omega_inv`: **bit-reversed order in**, natural order out,
/// normalized by `1/len`.
pub(crate) fn inverse_with_table(a: &mut [f64], len: usize, field: Field, table: &[f64]) {
    debug_assert!(a.len() >= len && table.len() + 1 >= len);
    if len % 3 == 0 {
        let (k, s) = mixed_parts(len);
        // The three s-point sub-sweeps first (unscaled — the fractional
        // table carries the whole 1/len normalization), then the radix-3
        // combine. The combine's omega3^{-1} is of the same root family
        // the forward's radix-3 stage used (omega3^(s mod 3), w^s with
        // s = 2^k), so it alternates with k's parity.
        let omega3 = field.omega3().expect("mixed lengths need a factor-3 field");
        let omega3sq = field.mulmod(omega3, omega3);
        let omega3inv = if k % 2 == 0 { omega3sq } else { omega3 };
        let frac = &table[..2 * s];
        let stage = &table[2 * s..];
        for r in 0..3 {
            dit_prebuilt(&mut a[r * s..(r + 1) * s], s, field, stage);
        }
        r3_dit_combine(&mut a[..len], s, field, omega3inv, frac);
        return;
    }
    dit_prebuilt(a, len, field, table);
    scale_by_inverse_len(a, len, field);
}

/// Scale `a[..len]` by the inverse of `len` on lanes (len a power of two
/// below 2^32): the shared normalization tail of the inverse transforms.
fn scale_by_inverse_len(a: &mut [f64], len: usize, field: Field) {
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

/// Prebuilt-table GS-DIF walk for a pure power-of-two length: natural
/// order in, bit-reversed order out.
fn dif_prebuilt(a: &mut [f64], len: usize, field: Field, table: &[f64]) {
    for stage in (1..=len.trailing_zeros()).rev() {
        if stage == 3 && len >= 16 {
            // covers the 16-, 8- and 4-point stages together
            tail_dif(a, len, table, field);
            break;
        }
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

/// Prebuilt-table CT-DIT walk for a pure power-of-two length: bit-reversed
/// order in, natural order out, **unscaled**.
fn dit_prebuilt(a: &mut [f64], len: usize, field: Field, table: &[f64]) {
    for stage in 1..=len.trailing_zeros() {
        if stage == 3 && len >= 16 {
            // covers the 4-, 8- and 16-point stages together
            tail_dit(a, len, table, field);
            continue;
        }
        if stage < 3 && len >= 16 {
            continue;
        }
        let m = 1usize << stage;
        let h = m / 2;
        let w = &table[h - 1..2 * h - 1];
        if m < 16 {
            scalar_stage_dit(a, len, m, h, field, w);
        } else {
            simd_stage_dit(a, len, m, h, field, w);
        }
    }
}

// --- Mixed-radix lengths 3 * 2^k -----------------------------------------

/// Mixed-radix transform lengths: `len == 3 * 2^k` with `k >= 1` (the
/// sub-transform kernels need at least two points). Returns `(k, len/3)`.
fn mixed_parts(len: usize) -> (u32, usize) {
    debug_assert!(len % 3 == 0 && len >= 6);
    let s = len / 3;
    debug_assert!(s.is_power_of_two());
    (s.trailing_zeros(), s)
}

/// Twiddle-table entries one transform of `len` points needs: `len / 2`
/// for pure power-of-two lengths (per-stage tables regenerate into the
/// scratch), `len - 1` for mixed-radix lengths (fractional and sub-stage
/// tables coexist).
pub(crate) fn table_scratch_len(len: usize) -> usize {
    if len % 3 == 0 {
        len - 1
    } else {
        len / 2
    }
}

/// Radix-3 decimation-in-frequency stage for a `3 * 2^k`-point transform:
/// three-point butterflies over the three `s`-strided blocks, then the
/// fractional pre-twiddles `w^{n}` / `w^{2n}` that make each third a plain
/// `s`-point transform of root `w^3`. Natural order in, three `s`-point
/// sub-spectra out: `X(3*j + r)` lives in slice `r`.
///
/// The butterfly folds the two `omega3` multiplies of the direct form into
/// one: since `omega3^2 = -1 - omega3` (order-3 root), with
/// `t = omega3 * (x1 - x2)` the triad is `x0 + x1 + x2`,
/// `x0 - x2 + t`, `x0 - x1 - t` — the same three field elements the
/// textbook form produces, at one `mulmod` per triad. The shared `t`
/// serializes the two outputs' tail; across triads the independent chains
/// keep the multiplier ports fed.
fn r3_dif_stage(a: &mut [f64], s: usize, field: Field, omega3: f64, frac: &[f64]) {
    if s < 8 {
        for n1 in 0..s {
            let x0 = a[n1];
            let x1 = a[n1 + s];
            let x2 = a[n1 + 2 * s];
            let t = field.mulmod(omega3, field.submod(x1, x2));
            let v0 = field.addmod(field.addmod(x0, x1), x2);
            let v1 = field.addmod(field.submod(x0, x2), t);
            let v2 = field.submod(field.submod(x0, x1), t);
            a[n1] = v0;
            a[n1 + s] = field.mulmod(v1, frac[n1]);
            a[n1 + 2 * s] = field.mulmod(v2, frac[s + n1]);
        }
    } else {
        let w3 = f64x8::splat(omega3);
        for n1 in (0..s).step_by(8) {
            let x0 = load8(a, n1);
            let x1 = load8(a, n1 + s);
            let x2 = load8(a, n1 + 2 * s);
            let t = field.mulmod_lanes(w3, field.submod_lanes(x1, x2));
            let v0 = field.addmod_lanes(field.addmod_lanes(x0, x1), x2);
            let v1 = field.addmod_lanes(field.submod_lanes(x0, x2), t);
            let v2 = field.submod_lanes(field.submod_lanes(x0, x1), t);
            let o1 = field.mulmod_lanes(v1, load8(frac, n1));
            let o2 = field.mulmod_lanes(v2, load8(frac, s + n1));
            store8(a, n1, v0);
            store8(a, n1 + s, o1);
            store8(a, n1 + 2 * s, o2);
        }
    }
}

/// Radix-3 decimation-in-time combine for a `3 * 2^k`-point transform
/// (inverse): the three unscaled `s`-point sub-spectra are un-twiddled by
/// the fractional table (`frac[0]` carries the whole `1/(3 * 2^k)`
/// normalization) and summed with the `omega3inv^{-r}` weights.
///
/// Like [`r3_dif_stage`], the butterfly folds the two internal `omega3inv`
/// multiplies into one via `omega3inv^2 = -1 - omega3inv`:
/// `t = omega3inv * (u1 - u2)`, outputs `u0 + u1 + u2`, `u0 - u2 + t`,
/// `u0 - u1 - t` — the same field elements as the textbook form.
fn r3_dit_combine(a: &mut [f64], s: usize, field: Field, omega3inv: f64, frac: &[f64]) {
    // Every difference below is exact (`u0 - u2 > -p` on canonical
    // inputs), so each `submod` chain tail is one compare + one add.
    if s < 8 {
        for n1 in 0..s {
            let u0 = field.mulmod(a[n1], frac[0]);
            let u1 = field.mulmod(a[n1 + s], frac[n1]);
            let u2 = field.mulmod(a[n1 + 2 * s], frac[s + n1]);
            let t = field.mulmod(omega3inv, field.submod(u1, u2));
            a[n1] = field.addmod(field.addmod(u0, u1), u2);
            a[n1 + s] = field.addmod(field.submod(u0, u2), t);
            a[n1 + 2 * s] = field.submod(field.submod(u0, u1), t);
        }
    } else {
        let w1 = f64x8::splat(omega3inv);
        let t0 = f64x8::splat(frac[0]);
        for n1 in (0..s).step_by(8) {
            let u0 = field.mulmod_lanes(load8(a, n1), t0);
            let u1 = field.mulmod_lanes(load8(a, n1 + s), load8(frac, n1));
            let u2 = field.mulmod_lanes(load8(a, n1 + 2 * s), load8(frac, s + n1));
            let t = field.mulmod_lanes(w1, field.submod_lanes(u1, u2));
            store8(a, n1, field.addmod_lanes(field.addmod_lanes(u0, u1), u2));
            store8(a, n1 + s, field.addmod_lanes(field.submod_lanes(u0, u2), t));
            store8(a, n1 + 2 * s, field.submod_lanes(field.submod_lanes(u0, u1), t));
        }
    }
}

/// Mixed-radix GS-DIF: the radix-3 stage first, then the three `s`-point
/// radix-2 sub-sweeps over the contiguous slices. `b`, when present, is
/// transformed alongside `a`.
fn mixed_dif_pair_impl(
    mut b: Option<&mut [f64]>,
    a: &mut [f64],
    field: Field,
    omega3: f64,
    frac: &[f64],
    stage: &[f64],
) {
    let s = frac.len() / 2;
    let len = 3 * s;
    debug_assert!(a.len() >= len && stage.len() + 1 >= s);
    if let Some(bb) = &b {
        debug_assert!(bb.len() >= len);
    }
    match b.as_deref_mut() {
        None => r3_dif_stage(a, s, field, omega3, frac),
        Some(bb) => {
            r3_dif_stage(a, s, field, omega3, frac);
            r3_dif_stage(bb, s, field, omega3, frac);
        }
    }
    for r in 0..3 {
        let lo = r * s;
        dif_prebuilt(&mut a[lo..lo + s], s, field, stage);
        if let Some(bb) = b.as_deref_mut() {
            dif_prebuilt(&mut bb[lo..lo + s], s, field, stage);
        }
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

/// Stage twiddle table `W[j] = w^j` for `j in 0..h`, assembled from the base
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

/// Per-stage root table for block sizes `2^1..2^log_len`: `roots[i]` is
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
        if stage == 3 && len >= 16 {
            // The three smallest stages run fused; their twiddles go to
            // the prebuilt layout the fused kernel reads.
            gen_twiddles(&mut scratch[3..], 4, roots[3], field);
            gen_twiddles(&mut scratch[1..], 2, roots[2], field);
            tail_dif(a, len, scratch, field);
            if let Some(b) = b.as_deref_mut() {
                tail_dif(b, len, scratch, field);
            }
            break;
        }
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
        if stage == 3 && len >= 16 {
            // The three smallest stages run fused; their twiddles go to
            // the prebuilt layout the fused kernel reads.
            gen_twiddles(&mut scratch[3..], 4, roots[3], field);
            gen_twiddles(&mut scratch[1..], 2, roots[2], field);
            tail_dit(a, len, scratch, field);
            continue;
        }
        if stage < 3 && len >= 16 {
            continue;
        }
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

/// The three smallest stages of a GS-DIF sweep — the 16-, 8- and 4-point
/// ones — over `a[..len]` (`len` a multiple of 16) in one pass, eight lanes
/// at a time.
///
/// Each pass takes two adjacent 8-point blocks (two lane vectors) through
/// all three stages in registers. The lanes are regathered before each
/// stage so that every butterfly is lane-aligned:
/// * the 16-point stage pairs element `j` with `j + 4`: one vector holds
///   the low halves of both blocks, the other the high halves;
/// * the 8-point stage pairs `j` with `j + 2`, at twiddles `1, w, 1, w`:
///   the vectors interleave the two blocks' low and high pair members;
/// * the 4-point stage pairs neighbours at the unit twiddle: one vector
///   holds the even elements, the other the odd ones.
///
/// The results go back in natural order. `table[..7]` is [`build_stage_table`]'s
/// layout for these stages: the 4-point stage's unit twiddle at 0, the
/// 8-point stage's two at `1..3`, the 16-point stage's four at `3..7`.
///
/// The butterflies themselves are the scalar kernels' ([`butterfly_dif`]),
/// eight at a time. As scalar kernels these three stages cost more than all
/// the vectorized stages of a transform together on x86: each scalar
/// butterfly's data-dependent corrections compile to branches that
/// mispredict about half the time, and every mispredict discards the
/// independent butterflies the out-of-order window had started.
fn tail_dif(a: &mut [f64], len: usize, table: &[f64], field: Field) {
    debug_assert!(len % 16 == 0 && a.len() >= len && table.len() >= 7);
    let w8: [f64; 4] = table[3..7].try_into().expect("four 16-point twiddles");
    let big = f64x8::from([w8[0], w8[1], w8[2], w8[3], w8[0], w8[1], w8[2], w8[3]]);
    let w = table[2];
    let half = f64x8::from([1.0, w, 1.0, w, 1.0, w, 1.0, w]);
    let pv = f64x8::splat(field.modulus());
    for blk in a[..len].chunks_exact_mut(16) {
        let x: [f64; 8] = load8(blk, 0).into();
        let y: [f64; 8] = load8(blk, 8).into();
        // 16-point stage: low halves against high halves.
        let lo = f64x8::from([x[0], x[1], x[2], x[3], y[0], y[1], y[2], y[3]]);
        let hi = f64x8::from([x[4], x[5], x[6], x[7], y[4], y[5], y[6], y[7]]);
        let s = field.addmod_lanes(lo, hi);
        let d = field.mulmod_lanes(lo - hi + pv, big);
        let (s, d): ([f64; 8], [f64; 8]) = (s.into(), d.into());
        // 8-point stage: `s` holds the blocks' elements 0..4, `d` 4..8;
        // pair members (0, 2), (1, 3), (4, 6), (5, 7) of each block.
        let lo = f64x8::from([s[0], s[1], d[0], d[1], s[4], s[5], d[4], d[5]]);
        let hi = f64x8::from([s[2], s[3], d[2], d[3], s[6], s[7], d[6], d[7]]);
        let e = field.addmod_lanes(lo, hi);
        let f = field.mulmod_lanes(lo - hi + pv, half);
        let (e, f): ([f64; 8], [f64; 8]) = (e.into(), f.into());
        // 4-point stage: `e` holds elements 0, 1, 4, 5, `f` 2, 3, 6, 7 of
        // each block; the pairs are neighbours.
        let lo = f64x8::from([e[0], f[0], e[2], f[2], e[4], f[4], e[6], f[6]]);
        let hi = f64x8::from([e[1], f[1], e[3], f[3], e[5], f[5], e[7], f[7]]);
        let r = field.addmod_lanes(lo, hi);
        let dif = lo - hi + pv;
        let s = dif.simd_ge(pv).select(dif - pv, dif);
        let (r, s): ([f64; 8], [f64; 8]) = (r.into(), s.into());
        store8(blk, 0, f64x8::from([r[0], s[0], r[1], s[1], r[2], s[2], r[3], s[3]]));
        store8(blk, 8, f64x8::from([r[4], s[4], r[5], s[5], r[6], s[6], r[7], s[7]]));
    }
}

/// The three smallest stages of a CT-DIT sweep — the 4-, 8- and 16-point
/// ones — over `a[..len]` (`len` a multiple of 16) in one pass, eight lanes
/// at a time; the decimation-in-time twin of [`tail_dif`], with the same
/// pairings in the opposite order and the butterflies of [`butterfly_dit`].
fn tail_dit(a: &mut [f64], len: usize, table: &[f64], field: Field) {
    debug_assert!(len % 16 == 0 && a.len() >= len && table.len() >= 7);
    let w8: [f64; 4] = table[3..7].try_into().expect("four 16-point twiddles");
    let big = f64x8::from([w8[0], w8[1], w8[2], w8[3], w8[0], w8[1], w8[2], w8[3]]);
    let w = table[2];
    let half = f64x8::from([1.0, w, 1.0, w, 1.0, w, 1.0, w]);
    for blk in a[..len].chunks_exact_mut(16) {
        let x: [f64; 8] = load8(blk, 0).into();
        let y: [f64; 8] = load8(blk, 8).into();
        // 4-point stage: even elements against odd ones (unit twiddle).
        let lo = f64x8::from([x[0], x[2], x[4], x[6], y[0], y[2], y[4], y[6]]);
        let hi = f64x8::from([x[1], x[3], x[5], x[7], y[1], y[3], y[5], y[7]]);
        let e = field.addmod_lanes(lo, hi);
        let f = field.submod_lanes(lo, hi);
        let (e, f): ([f64; 8], [f64; 8]) = (e.into(), f.into());
        // 8-point stage: `e` holds elements 0, 2, 4, 6, `f` 1, 3, 5, 7 of
        // each block; pairs (0, 2), (1, 3), (4, 6), (5, 7).
        let lo = f64x8::from([e[0], f[0], e[2], f[2], e[4], f[4], e[6], f[6]]);
        let hi =
            field.mulmod_lanes(f64x8::from([e[1], f[1], e[3], f[3], e[5], f[5], e[7], f[7]]), half);
        let s = field.addmod_lanes(lo, hi);
        let d = field.submod_lanes(lo, hi);
        let (s, d): ([f64; 8], [f64; 8]) = (s.into(), d.into());
        // 16-point stage: `s` holds elements 0, 1, 4, 5, `d` 2, 3, 6, 7 of
        // each block; pairs (j, j + 4).
        let lo = f64x8::from([s[0], s[1], d[0], d[1], s[4], s[5], d[4], d[5]]);
        let hi =
            field.mulmod_lanes(f64x8::from([s[2], s[3], d[2], d[3], s[6], s[7], d[6], d[7]]), big);
        let sum = field.addmod_lanes(lo, hi);
        let dif = field.submod_lanes(lo, hi);
        let (sum, dif): ([f64; 8], [f64; 8]) = (sum.into(), dif.into());
        store8(
            blk,
            0,
            f64x8::from([
                sum[0], sum[1], sum[2], sum[3], dif[0], dif[1], dif[2], dif[3],
            ]),
        );
        store8(
            blk,
            8,
            f64x8::from([
                sum[4], sum[5], sum[6], sum[7], dif[4], dif[5], dif[6], dif[7],
            ]),
        );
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

/// One DIF butterfly: `(lo, hi) <- (u + v, (u - v + p) * w)`.
///
/// The difference is biased by `p` into `(0, 2p)` before the multiply —
/// a domain `mulmod`'s first operand admits — so the reduction of `u − v`
/// rides inside the product instead of paying its own conditional.
#[inline]
fn butterfly_dif(lo: &mut f64, hi: &mut f64, w: f64, field: Field) {
    let u = *lo;
    let v = *hi;
    *lo = field.addmod(u, v);
    let p = field.modulus();
    let d = u - v + p;
    *hi = if w == 1.0 {
        if d >= p {
            d - p
        } else {
            d
        }
    } else {
        field.mulmod(d, w)
    };
}

/// DIF butterflies for one 2h-point block, eight lanes at a time. Requires
/// `h % 8 == 0`, which holds for every stage of at least 16 points.
#[inline]
fn simd_block_dif(
    lo: &mut [f64],
    hi: &mut [f64],
    scratch: &[f64],
    h: usize,
    field: Field,
    pv: f64x8,
) {
    for j in (0..h).step_by(8) {
        let w = load8(scratch, j);
        let u = load8(lo, j);
        let v = load8(hi, j);
        let s = field.addmod_lanes(u, v);
        let d = field.mulmod_lanes(u - v + pv, w);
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
    // The butterflies' biased differences all use this one constant.
    let pv = f64x8::splat(field.modulus());
    match b {
        Some(b) => {
            let mut b_blocks = b[..len].chunks_exact_mut(m);
            for a_block in a[..len].chunks_exact_mut(m) {
                let b_block = b_blocks.next().unwrap();
                let (lo, hi) = a_block.split_at_mut(h);
                let (blo, bhi) = b_block.split_at_mut(h);
                simd_block_dif(lo, hi, scratch, h, field, pv);
                simd_block_dif(blo, bhi, scratch, h, field, pv);
            }
        }
        None => {
            for block in a[..len].chunks_exact_mut(m) {
                let (lo, hi) = block.split_at_mut(h);
                simd_block_dif(lo, hi, scratch, h, field, pv);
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
///
/// Unlike the DIF butterfly, the difference here is taken *after* the
/// multiply, so it cannot ride into `mulmod`'s first operand — and a
/// biased `(0, 2p)` upper half would re-enter the next stage's `addmod`
/// (whose single correction assumes both inputs canonical) through the
/// even sub-block. Both outputs stay canonical.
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
/// Load eight consecutive lane values starting at element `i`.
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
    debug_assert!(k >= 1, "transform lengths are at least two points");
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
    #[cfg(not(feature = "std"))]
    use alloc::vec;
    #[cfg(not(feature = "std"))]
    use alloc::vec::Vec;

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

    /// The fused small stages must be bit-identical to the three scalar
    /// stages they replace, on real stage tables of both directions, for
    /// every length from the first the fused form covers up.
    #[test]
    fn test_fused_tail_matches_scalar_stages() {
        let mut state = 0x0dd_ba11_5eed_f00du64;
        let mut residue = |p: u64| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((state >> 16) % p) as f64
        };
        for field in [Field::P0, Field::P1] {
            let (omega, omega_inv) = omega_of(field);
            let p = field.modulus_u64();
            for log_len in 4..=10 {
                let len = 1usize << log_len;
                let input: Vec<f64> = (0..len).map(|_| residue(p)).collect();
                for inverse in [false, true] {
                    let mut table = vec![0.0; len - 1];
                    build_stage_table(
                        &mut table,
                        len,
                        field,
                        if inverse { omega_inv } else { omega },
                        inverse,
                    );
                    let mut fused = input.clone();
                    let mut scalar = input.clone();
                    if inverse {
                        tail_dit(&mut fused, len, &table, field);
                        for (m, h) in [(2usize, 1usize), (4, 2), (8, 4)] {
                            scalar_stage_dit(
                                &mut scalar,
                                len,
                                m,
                                h,
                                field,
                                &table[h - 1..2 * h - 1],
                            );
                        }
                    } else {
                        tail_dif(&mut fused, len, &table, field);
                        for (m, h) in [(8usize, 4usize), (4, 2), (2, 1)] {
                            scalar_stage_dif(
                                &mut scalar,
                                None,
                                len,
                                m,
                                h,
                                field,
                                &table[h - 1..2 * h - 1],
                            );
                        }
                    }
                    assert_eq!(fused, scalar, "len {len} inverse {inverse}");
                    assert!(fused.iter().all(|&v| (0.0..field.modulus()).contains(&v)));
                }
            }
        }
    }

    /// Throughput of the stage kernels on L1-resident blocks (diagnostic):
    /// four independent blocks in round-robin, so nothing chains across
    /// calls; the median nanoseconds per butterfly over 15 batches of
    /// 2000 calls after a 0.7 s warm-up.
    ///
    /// `RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release --features fma-ntt --lib mul::fma_ntt::transform::tests::bench_stage_kernels -- --ignored --nocapture --exact`
    #[test]
    #[ignore]
    #[cfg(feature = "std")]
    fn bench_stage_kernels() {
        use std::hint::black_box;
        use std::time::{Duration, Instant};

        fn time(label: String, butterflies: f64, mut call: impl FnMut()) {
            let mut times = Vec::new();
            let warm_until = Instant::now() + Duration::from_millis(700);
            while times.len() < 15 {
                let start = Instant::now();
                for _ in 0..2000 {
                    call();
                }
                let dt = start.elapsed().as_nanos() as f64 / 2000.0;
                if Instant::now() >= warm_until {
                    times.push(dt);
                }
            }
            times.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let ns = times[7];
            println!("{label}: {ns:.2} ns per call, {:.3} ns per butterfly", ns / butterflies);
        }

        let field = Field::P0;
        let p = field.modulus_u64();
        let mut state = 0x1234_5678_9abc_def0u64;
        let mut residue = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((state >> 16) % p) as f64
        };
        // Eight iterations of eight butterflies fit one 64-element slice;
        // four slices keep the calls independent.
        const N: usize = 64;
        let mut lo: Vec<f64> = (0..4 * N).map(|_| residue()).collect();
        let mut hi: Vec<f64> = (0..4 * N).map(|_| residue()).collect();
        let w: Vec<f64> = (0..N).map(|_| residue()).collect();
        let pv = f64x8::splat(field.modulus());
        for h in [8usize, 64] {
            let (l, r, ww) = (&mut lo, &mut hi, &w);
            time(format!("simd_block_dif h={h}"), (4 * h) as f64, move || {
                for b in 0..4 {
                    simd_block_dif(
                        &mut l[b * N..b * N + h],
                        &mut r[b * N..b * N + h],
                        &ww[..h],
                        h,
                        field,
                        pv,
                    );
                }
                black_box((&l[..8], &r[..8]));
            });
        }
        for h in [8usize, 64] {
            let (l, r, ww) = (&mut lo, &mut hi, &w);
            time(format!("simd_block_dit h={h}"), (4 * h) as f64, move || {
                for b in 0..4 {
                    simd_block_dit(
                        &mut l[b * N..b * N + h],
                        &mut r[b * N..b * N + h],
                        &ww[..h],
                        h,
                        field,
                    );
                }
                black_box((&l[..8], &r[..8]));
            });
        }
        // The scalar stages of a 64-point transform (m = 8, 4, 2), the
        // DIF ones over two operands as the sweep interleaves them.
        for (m, h) in [(8usize, 4usize), (4, 2), (2, 1)] {
            let (l, r, ww) = (&mut lo, &mut hi, &w);
            time(format!("scalar_stage_dif m={m} (pair)"), 4.0 * 64.0, move || {
                for b in 0..4 {
                    scalar_stage_dif(
                        &mut l[b * N..b * N + N],
                        Some(&mut r[b * N..b * N + N]),
                        N,
                        m,
                        h,
                        field,
                        &ww[..h],
                    );
                }
                black_box((&l[..8], &r[..8]));
            });
        }
        for (m, h) in [(8usize, 4usize), (4, 2), (2, 1)] {
            let l = &mut lo;
            let ww = &w;
            time(format!("scalar_stage_dit m={m}"), 2.0 * 64.0, move || {
                for b in 0..4 {
                    scalar_stage_dit(&mut l[b * N..b * N + N], N, m, h, field, &ww[..h]);
                }
                black_box(&l[..8]);
            });
        }
        // The fused small stages against the three scalar stages they
        // replace, on a real stage table.
        for h in [16usize, 64] {
            let (l, ww) = (&mut lo, &w);
            time(format!("tail_dif len={} (vs scalar)", 4 * h), 4.0 * 1.5 * h as f64, move || {
                for b in 0..4 {
                    tail_dif(&mut l[b * N..b * N + h], h, &ww[..7], field);
                }
                black_box(&l[..8]);
            });
        }
        for h in [16usize, 64] {
            let (r, ww) = (&mut hi, &w);
            time(format!("tail_dit len={} (vs scalar)", 4 * h), 4.0 * 1.5 * h as f64, move || {
                for b in 0..4 {
                    tail_dit(&mut r[b * N..b * N + h], h, &ww[..7], field);
                }
                black_box(&r[..8]);
            });
        }
    }

    /// Naive integer DFT with the same length-L root the transform uses.
    fn naive_dft(input: &[u64], field: Field) -> Vec<u64> {
        let p = field.modulus_u64();
        let (omega, _) = omega_of(field);
        let l = input.len() as u64;
        // The transform's root is omega^(2^32/l) for pure powers of two;
        // for mixed 3*2^k lengths, omega^(2^(32-k)) * omega3 (the order-3
        // part of the group lives outside <omega>).
        let lroot = if l % 3 == 0 {
            let k = (l / 3).trailing_zeros();
            let lr2 = pow_mod(omega as u64, 1u64 << (32 - k), p) as u128;
            let omega3 = field.omega3().expect("test field") as u128;
            (lr2 * omega3 % p as u128) as u64
        } else {
            pow_mod(omega as u64, (1u64 << 32) / l, p)
        };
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
        state.rotate_right(16)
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

    /// The direct (textbook) radix-3 DIF butterfly: four internal
    /// multiplies per triad. Kept only for the A/B probe below.
    #[cfg(feature = "std")]
    fn r3_dif_stage_direct(
        a: &mut [f64],
        s: usize,
        field: Field,
        omega3: f64,
        omega3sq: f64,
        frac: &[f64],
    ) {
        if s < 8 {
            for n1 in 0..s {
                let x0 = a[n1];
                let x1 = a[n1 + s];
                let x2 = a[n1 + 2 * s];
                let v0 = field.addmod(field.addmod(x0, x1), x2);
                let v1 = field
                    .addmod(field.addmod(x0, field.mulmod(omega3, x1)), field.mulmod(omega3sq, x2));
                let v2 = field
                    .addmod(field.addmod(x0, field.mulmod(omega3sq, x1)), field.mulmod(omega3, x2));
                a[n1] = v0;
                a[n1 + s] = field.mulmod(v1, frac[n1]);
                a[n1 + 2 * s] = field.mulmod(v2, frac[s + n1]);
            }
        } else {
            let w3 = f64x8::splat(omega3);
            let w3sq = f64x8::splat(omega3sq);
            for n1 in (0..s).step_by(8) {
                let x0 = load8(a, n1);
                let x1 = load8(a, n1 + s);
                let x2 = load8(a, n1 + 2 * s);
                let v0 = field.addmod_lanes(field.addmod_lanes(x0, x1), x2);
                let v1 = field.addmod_lanes(
                    field.addmod_lanes(x0, field.mulmod_lanes(w3, x1)),
                    field.mulmod_lanes(w3sq, x2),
                );
                let v2 = field.addmod_lanes(
                    field.addmod_lanes(x0, field.mulmod_lanes(w3sq, x1)),
                    field.mulmod_lanes(w3, x2),
                );
                let o1 = field.mulmod_lanes(v1, load8(frac, n1));
                let o2 = field.mulmod_lanes(v2, load8(frac, s + n1));
                store8(a, n1, v0);
                store8(a, n1 + s, o1);
                store8(a, n1 + 2 * s, o2);
            }
        }
    }

    /// The direct (textbook) radix-3 DIT combine: four internal
    /// multiplies per triad. Kept only for the A/B probe below.
    #[cfg(feature = "std")]
    fn r3_dit_combine_direct(
        a: &mut [f64],
        s: usize,
        field: Field,
        omega3inv: f64,
        omega3inv2: f64,
        frac: &[f64],
    ) {
        if s < 8 {
            for n1 in 0..s {
                let u0 = field.mulmod(a[n1], frac[0]);
                let u1 = field.mulmod(a[n1 + s], frac[n1]);
                let u2 = field.mulmod(a[n1 + 2 * s], frac[s + n1]);
                a[n1] = field.addmod(field.addmod(u0, u1), u2);
                a[n1 + s] = field.addmod(
                    field.addmod(u0, field.mulmod(omega3inv, u1)),
                    field.mulmod(omega3inv2, u2),
                );
                a[n1 + 2 * s] = field.addmod(
                    field.addmod(u0, field.mulmod(omega3inv2, u1)),
                    field.mulmod(omega3inv, u2),
                );
            }
        } else {
            let w1 = f64x8::splat(omega3inv);
            let w2 = f64x8::splat(omega3inv2);
            let t0 = f64x8::splat(frac[0]);
            for n1 in (0..s).step_by(8) {
                let u0 = field.mulmod_lanes(load8(a, n1), t0);
                let u1 = field.mulmod_lanes(load8(a, n1 + s), load8(frac, n1));
                let u2 = field.mulmod_lanes(load8(a, n1 + 2 * s), load8(frac, s + n1));
                let m11 = field.mulmod_lanes(w1, u1);
                let m12 = field.mulmod_lanes(w2, u2);
                let m21 = field.mulmod_lanes(w2, u1);
                let m22 = field.mulmod_lanes(w1, u2);
                store8(a, n1, field.addmod_lanes(field.addmod_lanes(u0, u1), u2));
                store8(a, n1 + s, field.addmod_lanes(field.addmod_lanes(u0, m11), m12));
                store8(a, n1 + 2 * s, field.addmod_lanes(field.addmod_lanes(u0, m21), m22));
            }
        }
    }

    /// Same-binary A/B of the folded radix-3 butterfly (one internal
    /// multiply, `omega3^2 = -1 - omega3`) against the direct textbook
    /// form (four multiplies), on the radix-3 stage/combine kernels over
    /// mixed lengths. Run with:
    /// `RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release --features fma-ntt --lib radix3_butterfly_ab -- --ignored --nocapture --exact`
    #[test]
    #[ignore]
    #[cfg(feature = "std")]
    fn radix3_butterfly_ab() {
        use std::time::Instant;
        for field in [Field::P2, Field::P3] {
            for &len in &[1536usize, 49152] {
                let (_, s) = mixed_parts(len);
                let mut scratch = vec![0.0; table_scratch_len(len)];
                build_stage_table(&mut scratch, len, field, omega_of2(field), false);
                let frac = &scratch[..2 * s];
                let omega3 = frac[s + s / 2];
                let omega3sq = field.mulmod(omega3, omega3);
                // inverse-side constants, same parity rule as
                // `inverse_with_table` (s = 2^k, k = s.trailing_zeros()).
                let k = s.trailing_zeros();
                let omega3inv = if k % 2 == 0 { omega3sq } else { omega3 };
                let omega3inv2 = field.mulmod(omega3inv, omega3inv);

                let mut state = 0xfeed_beef_1234_5678u64;
                let base: Vec<f64> = (0..len)
                    .map(|_| (lcg(&mut state) % field.modulus_u64()) as f64)
                    .collect();

                // Bit-exactness: the folded form must produce the very
                // same field elements as the direct form.
                let mut new_a = base.clone();
                let mut old_a = base.clone();
                r3_dif_stage(&mut new_a, s, field, omega3, frac);
                r3_dif_stage_direct(&mut old_a, s, field, omega3, omega3sq, frac);
                assert_eq!(new_a, old_a, "DIF butterfly mismatch");
                let mut new_b = old_a.clone();
                let mut old_b = old_a.clone();
                r3_dit_combine(&mut new_b, s, field, omega3inv, frac);
                r3_dit_combine_direct(&mut old_b, s, field, omega3inv, omega3inv2, frac);
                assert_eq!(new_b, old_b, "DIT combine mismatch");

                // Interleaved timing, best of the rounds after warmup.
                let mut t_new = f64::MAX;
                let mut t_old = f64::MAX;
                for round in 0..9 {
                    let mut wa = base.clone();
                    let mut wb = base.clone();
                    let t = Instant::now();
                    r3_dif_stage(&mut wa, s, field, omega3, frac);
                    r3_dit_combine(&mut wa, s, field, omega3inv, frac);
                    let tn = t.elapsed().as_secs_f64() * 1e6;
                    let t = Instant::now();
                    r3_dif_stage_direct(&mut wb, s, field, omega3, omega3sq, frac);
                    r3_dit_combine_direct(&mut wb, s, field, omega3inv, omega3inv2, frac);
                    let to = t.elapsed().as_secs_f64() * 1e6;
                    if round >= 2 {
                        t_new = t_new.min(tn);
                        t_old = t_old.min(to);
                    }
                }
                println!(
                    "{field:?} len={len}: folded {t_new:.1} us vs direct {t_old:.1} us ({:.3}x)",
                    t_new / t_old
                );
            }
        }
    }

    /// The order-2^32 root for the multi-prime fields (the two-prime helper
    /// above only knows P0/P1).
    #[cfg(feature = "std")]
    fn omega_of2(field: Field) -> f64 {
        match field.modulus_u64() {
            P0 => OMEGA0 as f64,
            crate::mul::fma_ntt::field::P1 => OMEGA1 as f64,
            crate::mul::fma_ntt::field::P2 => crate::mul::fma_ntt::field::OMEGA2 as f64,
            _ => crate::mul::fma_ntt::field::OMEGA3 as f64,
        }
    }

    #[test]
    fn test_forward_matches_naive_dft() {
        for field in [Field::P0, Field::P1] {
            let mut state = 0xdead_beef_cafe_0001u64;
            for &len in &[2usize, 4, 6, 8, 12, 16, 24, 32, 48, 96] {
                let input = random_input(field, len, &mut state);
                let expected = naive_dft(&input, field);

                let mut buf = as_f64(&input);
                forward(
                    &mut buf,
                    len,
                    field,
                    omega_of(field).0,
                    &mut vec![0.0; table_scratch_len(len)],
                );
                // Pure lengths: position i holds X[rev(i)]. Mixed
                // lengths: position s*S + j' holds X[3*rev_S(j') + s]
                // (the radix-3 stage makes every third frequency a
                // slice; the sub-sweep bit-reverses within it).
                let freq_at = |i: usize| -> usize {
                    if len % 3 == 0 {
                        let s = len / 3;
                        3 * rev_index(i % s, s) + i / s
                    } else {
                        rev_index(i, len)
                    }
                };
                for i in 0..len {
                    assert_eq!(
                        buf[i],
                        expected[freq_at(i)] as f64,
                        "field {field:?} len {len} pos {i}"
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
            for &len in &[2usize, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96] {
                let input = random_input(field, len, &mut state);
                let mut buf = as_f64(&input);
                let mut scratch = vec![0.0; table_scratch_len(len)];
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
                let mut scratch = vec![0.0; table_scratch_len(len)];

                let mut buf1 = as_f64(&input);
                forward(&mut buf1, len, field, omega, &mut scratch);
                inverse(&mut buf1, len, field, omega_inv, &mut scratch);

                let mut fwd_table = vec![0.0; len - 1];
                let mut inv_table = vec![0.0; len - 1];
                build_stage_table(&mut fwd_table, len, field, omega, false);
                build_stage_table(&mut inv_table, len, field, omega_inv, true);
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
            for &len in &[4usize, 6, 8, 12, 16, 24, 32, 48] {
                let a = random_input(field, len, &mut state);
                let b = random_input(field, len, &mut state);
                let expected = naive_cyclic_conv(&a, &b, field);

                let mut fa = as_f64(&a);
                let mut fb = as_f64(&b);
                let mut scratch = vec![0.0; table_scratch_len(len)];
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
                let mut scratch = vec![0.0; table_scratch_len(len)];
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
