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
//!
//! The SIMD level is picked at run time (see `super::level()`): every
//! entry point below dispatches to an instantiation of the kernels for the
//! detected level. In optimized builds the generic bodies are inlined into
//! that level's context (see the module notes on inlining); the entry
//! points are the only places that dispatch, and the generic bodies call
//! each other directly.

use super::field::Field;
use fearless_simd::{dispatch, f64x8, prelude::*};
/// In-place forward transform of `a[..len]`: natural order in,
/// **bit-reversed order out** (Gentleman-Sande decimation in frequency).
///
/// `scratch` is twiddle workspace, `scratch.len() >= table_scratch_len(len)`.
pub(super) fn forward(a: &mut [f64], len: usize, field: Field, omega: f64, scratch: &mut [f64]) {
    dispatch!(super::level(), simd => forward_impl(simd, a, len, field, omega, scratch));
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn forward_impl<S: Simd>(
    simd: S,
    a: &mut [f64],
    len: usize,
    field: Field,
    omega: f64,
    scratch: &mut [f64],
) {
    if len % 3 == 0 {
        build_stage_table_impl(simd, scratch, len, field, omega, false);
        forward_with_table_impl(simd, a, len, field, scratch);
        return;
    }
    dif_sweep(simd, a, len, field, omega, scratch);
}

/// In-place forward transform of two arrays sharing each stage's twiddle
/// table (halves the root-table cost of a plain multiplication).
///
/// Both arrays must have length `len`; `scratch.len() >= table_scratch_len(len)`.
/// Outputs are in bit-reversed order.
pub(super) fn forward_pair(
    a: &mut [f64],
    b: &mut [f64],
    len: usize,
    field: Field,
    omega: f64,
    scratch: &mut [f64],
) {
    dispatch!(super::level(), simd => forward_pair_impl(simd, a, b, len, field, omega, scratch));
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn forward_pair_impl<S: Simd>(
    simd: S,
    a: &mut [f64],
    b: &mut [f64],
    len: usize,
    field: Field,
    omega: f64,
    scratch: &mut [f64],
) {
    if len % 3 == 0 {
        build_stage_table_impl(simd, scratch, len, field, omega, false);
        let (_, s) = mixed_parts(len);
        let (frac, stage) = (&scratch[..2 * s], &scratch[2 * s..]);
        let omega3 = frac[s + s / 2];
        mixed_dif_pair_impl(simd, Some(b), a, field, omega3, frac, stage);
        return;
    }
    dif_sweep_pair(simd, a, b, len, field, omega, scratch);
}

/// In-place inverse transform of `a[..len]`: **bit-reversed order in**,
/// natural order out (Cooley-Tukey decimation in time), normalized by the
/// factor `1/len`.
///
/// `omega_inv` is the inverse of the order-`2^32` root of unity modulo the
/// field's prime; `scratch.len() >= len / 2`.
pub(super) fn inverse(
    a: &mut [f64],
    len: usize,
    field: Field,
    omega_inv: f64,
    scratch: &mut [f64],
) {
    dispatch!(super::level(), simd => inverse_impl(simd, a, len, field, omega_inv, scratch));
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn inverse_impl<S: Simd>(
    simd: S,
    a: &mut [f64],
    len: usize,
    field: Field,
    omega_inv: f64,
    scratch: &mut [f64],
) {
    if len % 3 == 0 {
        build_stage_table_impl(simd, scratch, len, field, omega_inv, true);
        inverse_with_table_impl(simd, a, len, field, scratch);
        return;
    }
    dit_sweep(simd, a, len, field, omega_inv, scratch);
    scale_by_inverse_len(simd, a, len, field);
}

/// Stage-major twiddle table for transforms of `len` points in one
/// direction: the per-stage tables (half sizes 1, 2, 4, .., len/2)
/// concatenated in increasing order, `table.len() >= len - 1`; the stage
/// with half-size `h` starts at offset `h - 1`. Building once and reusing
/// across transforms replaces the per-stage regeneration that otherwise
/// runs a serial scalar chain per transform call.
pub(super) fn build_stage_table(
    table: &mut [f64],
    len: usize,
    field: Field,
    root: f64,
    inverse: bool,
) {
    dispatch!(
        super::level(),
        simd => build_stage_table_impl(simd, table, len, field, root, inverse)
    );
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn build_stage_table_impl<S: Simd>(
    simd: S,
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
        gen_twiddles(simd, &mut table[..s], s, w, field);
        gen_twiddles(simd, &mut table[s..2 * s], s, w2, field);
        if inverse {
            let (region1, region2) = table[..2 * s].split_at_mut(s);
            for region in [region1, region2] {
                let mut i = 0;
                for chunk in region.chunks_exact_mut(8) {
                    let twiddles = load8(simd, chunk, 0);
                    let scaled = field.mulmod_lanes(twiddles, f64x8::splat(simd, scale));
                    store8(chunk, 0, scaled);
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
            gen_twiddles(simd, &mut table[offset..], h, root, field);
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
        gen_twiddles(simd, &mut table[offset..], h, r, field);
        offset += h;
    }
    debug_assert_eq!(offset + 1, len);
}

/// In-place forward transform over a [`build_stage_table`] layout:
/// natural order in, **bit-reversed order out**.
pub(super) fn forward_with_table(a: &mut [f64], len: usize, field: Field, table: &[f64]) {
    dispatch!(super::level(), simd => forward_with_table_impl(simd, a, len, field, table));
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn forward_with_table_impl<S: Simd>(
    simd: S,
    a: &mut [f64],
    len: usize,
    field: Field,
    table: &[f64],
) {
    debug_assert!(a.len() >= len && table.len() + 1 >= len);
    if len % 3 == 0 {
        let (_, s) = mixed_parts(len);
        // The radix-3 stage uses omega3 = w^s = frac[s + s/2] (the second
        // fractional region holds w^{2i}, so its s/2 entry is exactly the
        // order-3 root of this transform).
        let (frac, stage) = (&table[..2 * s], &table[2 * s..]);
        let omega3 = frac[s + s / 2];
        mixed_dif_pair_impl(simd, None, a, field, omega3, frac, stage);
        return;
    }
    dif_prebuilt(simd, a, len, field, table);
}

/// In-place inverse transform over a [`build_stage_table`] layout built
/// from `omega_inv`: **bit-reversed order in**, natural order out,
/// normalized by `1/len`.
pub(super) fn inverse_with_table(a: &mut [f64], len: usize, field: Field, table: &[f64]) {
    dispatch!(super::level(), simd => inverse_with_table_impl(simd, a, len, field, table));
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn inverse_with_table_impl<S: Simd>(
    simd: S,
    a: &mut [f64],
    len: usize,
    field: Field,
    table: &[f64],
) {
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
            dit_prebuilt(simd, &mut a[r * s..(r + 1) * s], s, field, stage);
        }
        r3_dit_combine(simd, &mut a[..len], s, field, omega3inv, frac);
        return;
    }
    dit_prebuilt(simd, a, len, field, table);
    scale_by_inverse_len(simd, a, len, field);
}

/// Scale `a[..len]` by the inverse of `len` on lanes (len a power of two
/// below 2^32): the shared normalization tail of the inverse transforms.
#[cfg_attr(not(debug_assertions), inline(always))]
fn scale_by_inverse_len<S: Simd>(simd: S, a: &mut [f64], len: usize, field: Field) {
    let inv_len = inverse_power_of_two_mod_p(len.trailing_zeros(), field.modulus_u64()) as f64;
    debug_assert!(inv_len < field.modulus());
    for chunk in a[..len].chunks_exact_mut(8) {
        let v = load8(simd, chunk, 0);
        store8(chunk, 0, field.mulmod_lanes(v, f64x8::splat(simd, inv_len)));
    }
    for x in &mut a[len - len % 8..] {
        *x = field.mulmod(*x, inv_len);
    }
}

/// Prebuilt-table GS-DIF walk for a pure power-of-two length: natural
/// order in, bit-reversed order out.
#[cfg_attr(not(debug_assertions), inline(always))]
fn dif_prebuilt<S: Simd>(simd: S, a: &mut [f64], len: usize, field: Field, table: &[f64]) {
    for stage in (1..=len.trailing_zeros()).rev() {
        if stage == 3 && len >= 16 {
            // covers the 16-, 8- and 4-point stages together
            tail_dif(simd, a, len, table, field);
            break;
        }
        let m = 1usize << stage;
        let h = m / 2;
        let w = &table[h - 1..2 * h - 1];
        if m < 16 {
            scalar_stage_dif(a, None, len, m, h, field, w);
        } else {
            simd_stage_dif(simd, a, None, len, m, h, field, w);
        }
    }
}

/// Prebuilt-table CT-DIT walk for a pure power-of-two length: bit-reversed
/// order in, natural order out, **unscaled**.
#[cfg_attr(not(debug_assertions), inline(always))]
fn dit_prebuilt<S: Simd>(simd: S, a: &mut [f64], len: usize, field: Field, table: &[f64]) {
    for stage in 1..=len.trailing_zeros() {
        if stage == 3 && len >= 16 {
            // covers the 4-, 8- and 16-point stages together
            tail_dit(simd, a, len, table, field);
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
            simd_stage_dit(simd, a, len, m, h, field, w);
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
pub(super) fn table_scratch_len(len: usize) -> usize {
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
#[cfg_attr(not(debug_assertions), inline(always))]
fn r3_dif_stage<S: Simd>(
    simd: S,
    a: &mut [f64],
    s: usize,
    field: Field,
    omega3: f64,
    frac: &[f64],
) {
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
        let w3 = f64x8::splat(simd, omega3);
        for n1 in (0..s).step_by(8) {
            let x0 = load8(simd, a, n1);
            let x1 = load8(simd, a, n1 + s);
            let x2 = load8(simd, a, n1 + 2 * s);
            let t = field.mulmod_lanes(w3, field.submod_lanes(x1, x2));
            let v0 = field.addmod_lanes(field.addmod_lanes(x0, x1), x2);
            let v1 = field.addmod_lanes(field.submod_lanes(x0, x2), t);
            let v2 = field.submod_lanes(field.submod_lanes(x0, x1), t);
            let o1 = field.mulmod_lanes(v1, load8(simd, frac, n1));
            let o2 = field.mulmod_lanes(v2, load8(simd, frac, s + n1));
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
#[cfg_attr(not(debug_assertions), inline(always))]
fn r3_dit_combine<S: Simd>(
    simd: S,
    a: &mut [f64],
    s: usize,
    field: Field,
    omega3inv: f64,
    frac: &[f64],
) {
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
        let w1 = f64x8::splat(simd, omega3inv);
        let t0 = f64x8::splat(simd, frac[0]);
        for n1 in (0..s).step_by(8) {
            let u0 = field.mulmod_lanes(load8(simd, a, n1), t0);
            let u1 = field.mulmod_lanes(load8(simd, a, n1 + s), load8(simd, frac, n1));
            let u2 = field.mulmod_lanes(load8(simd, a, n1 + 2 * s), load8(simd, frac, s + n1));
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
#[cfg_attr(not(debug_assertions), inline(always))]
fn mixed_dif_pair_impl<S: Simd>(
    simd: S,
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
        None => r3_dif_stage(simd, a, s, field, omega3, frac),
        Some(bb) => {
            r3_dif_stage(simd, a, s, field, omega3, frac);
            r3_dif_stage(simd, bb, s, field, omega3, frac);
        }
    }
    for r in 0..3 {
        let lo = r * s;
        dif_prebuilt(simd, &mut a[lo..lo + s], s, field, stage);
        if let Some(bb) = b.as_deref_mut() {
            dif_prebuilt(simd, &mut bb[lo..lo + s], s, field, stage);
        }
    }
}

pub(super) fn pointwise_mul(a: &mut [f64], b: &[f64], len: usize, field: Field) {
    dispatch!(super::level(), simd => pointwise_mul_impl(simd, a, b, len, field));
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn pointwise_mul_impl<S: Simd>(simd: S, a: &mut [f64], b: &[f64], len: usize, field: Field) {
    debug_assert!(a.len() >= len && b.len() >= len);
    let mut i = 0;
    while i + 8 <= len {
        let va = load8(simd, a, i);
        let vb = load8(simd, b, i);
        store8(a, i, field.mulmod_lanes(va, vb));
        i += 8;
    }
    for (x, &y) in a[i..len].iter_mut().zip(&b[i..len]) {
        *x = field.mulmod(*x, y);
    }
}

/// Pointwise modular square of a transformed spectrum, in place.
pub(super) fn pointwise_sqr(a: &mut [f64], len: usize, field: Field) {
    dispatch!(super::level(), simd => pointwise_sqr_impl(simd, a, len, field));
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn pointwise_sqr_impl<S: Simd>(simd: S, a: &mut [f64], len: usize, field: Field) {
    let mut i = 0;
    while i + 8 <= len {
        let v = load8(simd, a, i);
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
#[cfg_attr(not(debug_assertions), inline(always))]
fn gen_twiddles<S: Simd>(simd: S, scratch: &mut [f64], h: usize, root: f64, field: Field) {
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
        let base = load8(simd, scratch, 0);
        let w8 = {
            let w2 = field.mulmod(root, root);
            let w4 = field.mulmod(w2, w2);
            field.mulmod(w4, w4)
        };
        let mut stride = w8;
        for chunk in (8..h).step_by(8) {
            let next = field.mulmod_lanes(f64x8::splat(simd, stride), base);
            store8(scratch, chunk, next);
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
#[cfg_attr(not(debug_assertions), inline(always))]
fn dif_sweep_pair_impl<S: Simd>(
    simd: S,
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
            gen_twiddles(simd, &mut scratch[3..], 4, roots[3], field);
            gen_twiddles(simd, &mut scratch[1..], 2, roots[2], field);
            tail_dif(simd, a, len, scratch, field);
            if let Some(b) = b.as_deref_mut() {
                tail_dif(simd, b, len, scratch, field);
            }
            break;
        }
        let m = 1 << stage;
        let h = m / 2;
        gen_twiddles(simd, scratch, h, root, field);

        if m < 16 {
            scalar_stage_dif(a, b.as_deref_mut(), len, m, h, field, scratch);
        } else {
            simd_stage_dif(simd, a, b.as_deref_mut(), len, m, h, field, scratch);
        }
    }
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn dif_sweep<S: Simd>(
    simd: S,
    a: &mut [f64],
    len: usize,
    field: Field,
    omega: f64,
    scratch: &mut [f64],
) {
    dif_sweep_pair_impl(simd, None, a, len, field, omega, scratch);
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn dif_sweep_pair<S: Simd>(
    simd: S,
    a: &mut [f64],
    b: &mut [f64],
    len: usize,
    field: Field,
    omega: f64,
    scratch: &mut [f64],
) {
    dif_sweep_pair_impl(simd, Some(b), a, len, field, omega, scratch);
}

/// Cooley-Tukey decimation-in-time sweep: blocks grow from 2 to `len`, each
/// butterfly multiplies the upper half by the stage twiddle and folds it
/// into both halves. Bit-reversed order in, natural order out. `b`, when
/// present, is transformed alongside `a`.
#[cfg_attr(not(debug_assertions), inline(always))]
fn dit_sweep<S: Simd>(
    simd: S,
    a: &mut [f64],
    len: usize,
    field: Field,
    omega_inv: f64,
    scratch: &mut [f64],
) {
    let log_len = len.trailing_zeros();
    let roots = stage_roots(field, omega_inv, log_len);

    for (stage, &root) in roots[..=log_len as usize].iter().enumerate().skip(1) {
        if stage == 3 && len >= 16 {
            // The three smallest stages run fused; their twiddles go to
            // the prebuilt layout the fused kernel reads.
            gen_twiddles(simd, &mut scratch[3..], 4, roots[3], field);
            gen_twiddles(simd, &mut scratch[1..], 2, roots[2], field);
            tail_dit(simd, a, len, scratch, field);
            continue;
        }
        if stage < 3 && len >= 16 {
            continue;
        }
        let m = 1 << stage;
        let h = m / 2;
        gen_twiddles(simd, scratch, h, root, field);
        if m < 16 {
            scalar_stage_dit(a, len, m, h, field, scratch);
        } else {
            simd_stage_dit(simd, a, len, m, h, field, scratch);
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
#[cfg_attr(not(debug_assertions), inline(always))]
fn tail_dif<S: Simd>(simd: S, a: &mut [f64], len: usize, table: &[f64], field: Field) {
    debug_assert!(len % 16 == 0 && a.len() >= len && table.len() >= 7);
    let w8: [f64; 4] = table[3..7].try_into().expect("four 16-point twiddles");
    let big = f64x8::simd_from(simd, [w8[0], w8[1], w8[2], w8[3], w8[0], w8[1], w8[2], w8[3]]);
    let w = table[2];
    let half = f64x8::simd_from(simd, [1.0, w, 1.0, w, 1.0, w, 1.0, w]);
    let pv = f64x8::splat(simd, field.modulus());
    for blk in a[..len].chunks_exact_mut(16) {
        let x: [f64; 8] = load8(simd, blk, 0).into();
        let y: [f64; 8] = load8(simd, blk, 8).into();
        // 16-point stage: low halves against high halves.
        let lo = f64x8::simd_from(simd, [x[0], x[1], x[2], x[3], y[0], y[1], y[2], y[3]]);
        let hi = f64x8::simd_from(simd, [x[4], x[5], x[6], x[7], y[4], y[5], y[6], y[7]]);
        let s = field.addmod_lanes(lo, hi);
        let d = field.mulmod_lanes(lo - hi + pv, big);
        let (s, d): ([f64; 8], [f64; 8]) = (s.into(), d.into());
        // 8-point stage: `s` holds the blocks' elements 0..4, `d` 4..8;
        // pair members (0, 2), (1, 3), (4, 6), (5, 7) of each block.
        let lo = f64x8::simd_from(simd, [s[0], s[1], d[0], d[1], s[4], s[5], d[4], d[5]]);
        let hi = f64x8::simd_from(simd, [s[2], s[3], d[2], d[3], s[6], s[7], d[6], d[7]]);
        let e = field.addmod_lanes(lo, hi);
        let f = field.mulmod_lanes(lo - hi + pv, half);
        let (e, f): ([f64; 8], [f64; 8]) = (e.into(), f.into());
        // 4-point stage: `e` holds elements 0, 1, 4, 5, `f` 2, 3, 6, 7 of
        // each block; the pairs are neighbours.
        let lo = f64x8::simd_from(simd, [e[0], f[0], e[2], f[2], e[4], f[4], e[6], f[6]]);
        let hi = f64x8::simd_from(simd, [e[1], f[1], e[3], f[3], e[5], f[5], e[7], f[7]]);
        let r = field.addmod_lanes(lo, hi);
        let dif = lo - hi + pv;
        let s = dif.simd_ge(pv).select(dif - pv, dif);
        let (r, s): ([f64; 8], [f64; 8]) = (r.into(), s.into());
        store8(blk, 0, f64x8::simd_from(simd, [r[0], s[0], r[1], s[1], r[2], s[2], r[3], s[3]]));
        store8(blk, 8, f64x8::simd_from(simd, [r[4], s[4], r[5], s[5], r[6], s[6], r[7], s[7]]));
    }
}

/// The three smallest stages of a CT-DIT sweep — the 4-, 8- and 16-point
/// ones — over `a[..len]` (`len` a multiple of 16) in one pass, eight lanes
/// at a time; the decimation-in-time twin of [`tail_dif`], with the same
/// pairings in the opposite order and the butterflies of [`butterfly_dit`].
#[cfg_attr(not(debug_assertions), inline(always))]
fn tail_dit<S: Simd>(simd: S, a: &mut [f64], len: usize, table: &[f64], field: Field) {
    debug_assert!(len % 16 == 0 && a.len() >= len && table.len() >= 7);
    let w8: [f64; 4] = table[3..7].try_into().expect("four 16-point twiddles");
    let big = f64x8::simd_from(simd, [w8[0], w8[1], w8[2], w8[3], w8[0], w8[1], w8[2], w8[3]]);
    let w = table[2];
    let half = f64x8::simd_from(simd, [1.0, w, 1.0, w, 1.0, w, 1.0, w]);
    for blk in a[..len].chunks_exact_mut(16) {
        let x: [f64; 8] = load8(simd, blk, 0).into();
        let y: [f64; 8] = load8(simd, blk, 8).into();
        // 4-point stage: even elements against odd ones (unit twiddle).
        let lo = f64x8::simd_from(simd, [x[0], x[2], x[4], x[6], y[0], y[2], y[4], y[6]]);
        let hi = f64x8::simd_from(simd, [x[1], x[3], x[5], x[7], y[1], y[3], y[5], y[7]]);
        let e = field.addmod_lanes(lo, hi);
        let f = field.submod_lanes(lo, hi);
        let (e, f): ([f64; 8], [f64; 8]) = (e.into(), f.into());
        // 8-point stage: `e` holds elements 0, 2, 4, 6, `f` 1, 3, 5, 7 of
        // each block; pairs (0, 2), (1, 3), (4, 6), (5, 7).
        let lo = f64x8::simd_from(simd, [e[0], f[0], e[2], f[2], e[4], f[4], e[6], f[6]]);
        let hi = field.mulmod_lanes(
            f64x8::simd_from(simd, [e[1], f[1], e[3], f[3], e[5], f[5], e[7], f[7]]),
            half,
        );
        let s = field.addmod_lanes(lo, hi);
        let d = field.submod_lanes(lo, hi);
        let (s, d): ([f64; 8], [f64; 8]) = (s.into(), d.into());
        // 16-point stage: `s` holds elements 0, 1, 4, 5, `d` 2, 3, 6, 7 of
        // each block; pairs (j, j + 4).
        let lo = f64x8::simd_from(simd, [s[0], s[1], d[0], d[1], s[4], s[5], d[4], d[5]]);
        let hi = field.mulmod_lanes(
            f64x8::simd_from(simd, [s[2], s[3], d[2], d[3], s[6], s[7], d[6], d[7]]),
            big,
        );
        let sum = field.addmod_lanes(lo, hi);
        let dif = field.submod_lanes(lo, hi);
        let (sum, dif): ([f64; 8], [f64; 8]) = (sum.into(), dif.into());
        store8(
            blk,
            0,
            f64x8::simd_from(
                simd,
                [
                    sum[0], sum[1], sum[2], sum[3], dif[0], dif[1], dif[2], dif[3],
                ],
            ),
        );
        store8(
            blk,
            8,
            f64x8::simd_from(
                simd,
                [
                    sum[4], sum[5], sum[6], sum[7], dif[4], dif[5], dif[6], dif[7],
                ],
            ),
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
#[cfg_attr(not(debug_assertions), inline(always))]
fn simd_block_dif<S: Simd>(
    simd: S,
    lo: &mut [f64],
    hi: &mut [f64],
    scratch: &[f64],
    h: usize,
    field: Field,
    pv: f64x8<S>,
) {
    for j in (0..h).step_by(8) {
        let w = load8(simd, scratch, j);
        let u = load8(simd, lo, j);
        let v = load8(simd, hi, j);
        let s = field.addmod_lanes(u, v);
        let d = field.mulmod_lanes(u - v + pv, w);
        store8(lo, j, s);
        store8(hi, j, d);
    }
}

/// DIF butterflies for one stage, eight lanes at a time, interleaving the
/// two operands' blocks.
#[allow(clippy::too_many_arguments)]
#[cfg_attr(not(debug_assertions), inline(always))]
fn simd_stage_dif<S: Simd>(
    simd: S,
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
    let pv = f64x8::splat(simd, field.modulus());
    match b {
        Some(b) => {
            let mut b_blocks = b[..len].chunks_exact_mut(m);
            for a_block in a[..len].chunks_exact_mut(m) {
                let b_block = b_blocks.next().unwrap();
                let (lo, hi) = a_block.split_at_mut(h);
                let (blo, bhi) = b_block.split_at_mut(h);
                simd_block_dif(simd, lo, hi, scratch, h, field, pv);
                simd_block_dif(simd, blo, bhi, scratch, h, field, pv);
            }
        }
        None => {
            for block in a[..len].chunks_exact_mut(m) {
                let (lo, hi) = block.split_at_mut(h);
                simd_block_dif(simd, lo, hi, scratch, h, field, pv);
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
#[cfg_attr(not(debug_assertions), inline(always))]
fn simd_block_dit<S: Simd>(
    simd: S,
    lo: &mut [f64],
    hi: &mut [f64],
    scratch: &[f64],
    h: usize,
    field: Field,
) {
    for j in (0..h).step_by(8) {
        let w = load8(simd, scratch, j);
        let u = load8(simd, lo, j);
        let v = field.mulmod_lanes(load8(simd, hi, j), w);
        store8(lo, j, field.addmod_lanes(u, v));
        store8(hi, j, field.submod_lanes(u, v));
    }
}

/// DIT butterflies for one stage, eight lanes at a time.
#[cfg_attr(not(debug_assertions), inline(always))]
fn simd_stage_dit<S: Simd>(
    simd: S,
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
        simd_block_dit(simd, lo, hi, scratch, h, field);
    }
}
/// Load eight consecutive lane values starting at element `i`.
#[cfg_attr(not(debug_assertions), inline(always))]
fn load8<S: Simd>(simd: S, buf: &[f64], i: usize) -> f64x8<S> {
    f64x8::from_slice(simd, &buf[i..i + 8])
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn store8<S: Simd>(buf: &mut [f64], i: usize, v: f64x8<S>) {
    v.store_slice(&mut buf[i..i + 8]);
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

#[cfg(feature = "tuning")]
pub(crate) mod tuning;

#[cfg(test)]
mod tests;
