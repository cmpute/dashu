//! Reuse the short operand's spectrum across full chunks of the long operand.

use super::{
    crt8::{crt_write_back_8, export_crt_residues, CRT_CI},
    field::{Field, FIELDS, OMEGA0, OMEGA1, OMEGAS, OMEGA_INV0, OMEGA_INV1, OMEGA_INVS},
    ntt,
    pack::pack_operand,
    plan::{coeff_count, ChunkedPlan, Packing},
    write_back,
};
use crate::{
    add,
    arch::word::{SignedWord, Word},
    memory::Memory,
    mul::helpers,
    Sign,
};

/// `c += sign * a * b` under the given chunked plan (`a >= 2 * b` words as
/// presented to [`super::plan::plan_chunked`]).
///
/// The short operand's spectra are transformed once per prime and reused
/// across all chunks of the long operand. Each chunk convolution
/// reconstructs through the two-prime Garner and is accumulated into its
/// slice of `c` at the chunk's bit offset; the tail re-dispatches through
/// the ladder. Returns the carry/borrow of the accumulation.
#[must_use]
pub(super) fn add_signed_product_chunked(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    plan: &ChunkedPlan,
    memory: &mut Memory<'_>,
) -> SignedWord {
    debug_assert!(c.len() == a.len() + b.len());
    debug_assert!(a.len() >= b.len());
    // The plan must describe exactly these operand lengths.
    debug_assert_eq!(
        coeff_count(plan.chunk_words as u64 * u64::from(Word::BITS), plan.packing.bits()),
        plan.m
    );
    debug_assert_eq!(
        coeff_count(b.len() as u64 * u64::from(Word::BITS), plan.packing.bits()),
        plan.n
    );
    if crate::mul::helpers::is_zero(a) || crate::mul::helpers::is_zero(b) {
        return 0;
    }

    let prod_words = plan.chunk_words + b.len();
    let (b_hat, mut mem) = memory.allocate_slice_fill::<f64>(2 * plan.len, 0.0);
    // Persistent stage-major twiddle tables, one forward/inverse pair per
    // prime: built once and reused by every chunk (and the b-hat
    // transforms). Regenerating them per transform call costs a serial
    // scalar chain each time — the integer NTT caches its tables for the
    // same reason.
    let (fwd_tables, mut mem) = mem.allocate_slice_fill::<f64>(4 * (plan.len - 1), 0.0);
    let (residues, mut mem) = mem.allocate_slice_fill::<u64>(2 * plan.t, 0);
    let (prod, mut mem) = mem.allocate_slice_fill::<Word>(prod_words, 0);
    let (work_a, mut mem) = mem.allocate_slice_fill::<f64>(plan.len, 0.0);
    let (b_hat0, b_hat1) = b_hat.split_at_mut(plan.len);
    let (fwd0, rest) = fwd_tables.split_at_mut(plan.len - 1);
    let (inv0, rest) = rest.split_at_mut(plan.len - 1);
    let (fwd1, inv1) = rest.split_at_mut(plan.len - 1);
    debug_assert_eq!(inv1.len(), plan.len - 1);
    ntt::build_stage_table(fwd0, plan.len, Field::P0, OMEGA0 as f64, false);
    ntt::build_stage_table(inv0, plan.len, Field::P0, OMEGA_INV0 as f64, true);
    ntt::build_stage_table(fwd1, plan.len, Field::P1, OMEGA1 as f64, false);
    ntt::build_stage_table(inv1, plan.len, Field::P1, OMEGA_INV1 as f64, true);

    let fields = [Field::P0, Field::P1];

    // Transform the short operand once per prime; the spectra stay alive
    // (and are reused) across the whole chunk loop.
    for (pi, &field) in fields.iter().enumerate() {
        let b_hat_pi = if pi == 0 {
            &mut b_hat0[..]
        } else {
            &mut b_hat1[..]
        };
        crate::arch::pack::pack(b_hat_pi, b, plan.packing.bits(), plan.len);
        let table = if pi == 0 { &fwd0[..] } else { &fwd1[..] };
        ntt::forward_with_table(b_hat_pi, plan.len, field, table);
    }

    // Each chunk's product is reconstructed into the fresh per-chunk `prod`
    // at local bit offsets and accumulated into the callback's `c_slice`,
    // which the split helper already positions at the chunk's stride.
    let chunk_loop = |c_slice: &mut [Word],
                      sign: Sign,
                      a_chunk: &[Word],
                      _b: &[Word],
                      _mem: &mut Memory|
     -> SignedWord {
        if crate::mul::helpers::is_zero(a_chunk) {
            return 0;
        }

        for (pi, &field) in fields.iter().enumerate() {
            crate::arch::pack::pack(work_a, a_chunk, plan.packing.bits(), plan.len);
            let fwd = if pi == 0 { &fwd0[..] } else { &fwd1[..] };
            ntt::forward_with_table(work_a, plan.len, field, fwd);
            let b_hat_pi = if pi == 0 { &b_hat0[..] } else { &b_hat1[..] };
            ntt::pointwise_mul(work_a, b_hat_pi, plan.len, field);
            let inv = if pi == 0 { &inv0[..] } else { &inv1[..] };
            ntt::inverse_with_table(work_a, plan.len, field, inv);
            // Cyclic convolution of zero-padded digits: coefficients at or
            // past `t` are exactly zero.
            debug_assert!(work_a[plan.t..plan.len].iter().all(|&x| x == 0.0));
            for (kk, slot) in residues[pi * plan.t..(pi + 1) * plan.t]
                .iter_mut()
                .enumerate()
            {
                *slot = field.to_u64(work_a[kk]);
            }
        }
        prod.fill(0);
        write_back(residues, plan.t, plan.packing, prod);
        add::add_signed_in_place(c_slice, sign, prod)
    };
    // The tail may itself choose a chunked transform. Let it reuse
    // the storage of the full chunks, including their spectra.
    let full = a.len() - a.len() % plan.chunk_words;
    let carry = helpers::add_signed_mul_split_into_chunks(
        &mut c[..full + b.len()],
        sign,
        &a[..full],
        b,
        plan.chunk_words,
        &mut mem,
        false,
        chunk_loop,
    );
    helpers::add_signed_mul_tail(&mut c[full..], sign, &a[full..], b, carry, memory, false)
}

/// `c += sign * a * b` under an eight-prime chunked plan (`a >= 3 * b`
/// words, whole-divisor chunk widths only — no tail re-dispatch).
///
/// [`add_signed_product_chunked`]'s eight-prime twin: the short operand's
/// spectra are packed at 192 bits and transformed once per prime, every
/// whole chunk reuses them, and each chunk's convolution reconstructs
/// through the direct eight-prime CRT ([`crt_write_back_8`]).
#[must_use]
pub(super) fn add_signed_product_chunked_8(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    plan: &ChunkedPlan,
    memory: &mut Memory<'_>,
) -> SignedWord {
    debug_assert!(c.len() == a.len() + b.len());
    debug_assert!(a.len() >= b.len());
    debug_assert_eq!(plan.packing, Packing::Eight192);
    debug_assert_eq!(
        coeff_count(plan.chunk_words as u64 * u64::from(Word::BITS), plan.packing.bits()),
        plan.m
    );
    debug_assert_eq!(
        coeff_count(b.len() as u64 * u64::from(Word::BITS), plan.packing.bits()),
        plan.n
    );
    if crate::mul::helpers::is_zero(a) || crate::mul::helpers::is_zero(b) {
        return 0;
    }

    let prod_words = plan.chunk_words + b.len();
    // Spectra (8 * len) + stage tables (16 * (len - 1)) + work array (len),
    // f64; residues (8 * t) and the per-chunk product (chunk + lb), Words —
    // `memory_requirement_chunked_plan`'s k = 8 branch.
    let (b_hat, mut mem) = memory.allocate_slice_fill::<f64>(8 * plan.len, 0.0);
    let (fwd_tables, mut mem) = mem.allocate_slice_fill::<f64>(8 * 2 * (plan.len - 1), 0.0);
    let (residues, mut mem) = mem.allocate_slice_fill::<u64>(8 * plan.t, 0);
    let (prod, mut mem) = mem.allocate_slice_fill::<Word>(prod_words, 0);
    let (work_a, mut mem) = mem.allocate_slice_fill::<f64>(plan.len, 0.0);

    // The 16 stage tables live in one allocation: eight forward tables
    // followed by the eight inverses. Split sequentially per prime and
    // transform the short operand's spectrum while the table pair is at
    // hand.
    let mut rest = &mut fwd_tables[..];
    for (pi, field) in FIELDS.iter().enumerate() {
        let (fwd, r) = rest.split_at_mut(plan.len - 1);
        let (inv, r2) = r.split_at_mut(plan.len - 1);
        rest = r2;
        ntt::build_stage_table(fwd, plan.len, *field, OMEGAS[pi] as f64, false);
        ntt::build_stage_table(inv, plan.len, *field, OMEGA_INVS[pi] as f64, true);
        let b_hat_pi = &mut b_hat[pi * plan.len..(pi + 1) * plan.len];
        pack_operand(b_hat_pi, b, plan.packing, plan.len, *field);
        ntt::forward_with_table(b_hat_pi, plan.len, *field, fwd);
    }

    // Each whole chunk reuses the spectra; `la % chunk_words == 0` means
    // the split helper never produces a tail.
    let mut chunk_loop = |c_slice: &mut [Word],
                          sign: Sign,
                          a_chunk: &[Word],
                          _b: &[Word],
                          _mem: &mut Memory|
     -> SignedWord {
        if crate::mul::helpers::is_zero(a_chunk) {
            return 0;
        }
        for (pi, field) in FIELDS.iter().enumerate() {
            pack_operand(work_a, a_chunk, plan.packing, plan.len, *field);
            // The tables are interleaved pairs: forward 2*pi, inverse 2*pi+1.
            let fwd = &fwd_tables[(2 * pi) * (plan.len - 1)..(2 * pi + 1) * (plan.len - 1)];
            ntt::forward_with_table(work_a, plan.len, *field, fwd);
            let b_hat_pi = &b_hat[pi * plan.len..(pi + 1) * plan.len];
            ntt::pointwise_mul(work_a, b_hat_pi, plan.len, *field);
            let inv = &fwd_tables[(2 * pi + 1) * (plan.len - 1)..(2 * pi + 2) * (plan.len - 1)];
            ntt::inverse_with_table(work_a, plan.len, *field, inv);
            // Cyclic convolution of zero-padded digits: coefficients at or
            // past `t` are exactly zero.
            debug_assert!(work_a[plan.t..plan.len].iter().all(|&x| x == 0.0));
            export_crt_residues(
                &work_a[..plan.t],
                &mut residues[pi * plan.t..(pi + 1) * plan.t],
                *field,
                CRT_CI[pi],
            );
        }
        // The direct CRT writes every word of the product region.
        crt_write_back_8(residues, plan.t, prod);
        add::add_signed_in_place(c_slice, sign, prod)
    };
    helpers::add_signed_mul_split_into_chunks(
        c,
        sign,
        a,
        b,
        plan.chunk_words,
        &mut mem,
        false,
        &mut chunk_loop,
    )
}
