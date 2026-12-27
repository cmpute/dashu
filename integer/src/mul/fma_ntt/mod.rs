//! Exact large products and squares using fused multiply-add on binary64 lanes.
//!
//! `plan` checks coefficient capacity and transform lengths. `select`
//! ranks the feasible pipelines using `cost`. The selected `FmaPlan`
//! determines both the scratch `layout` and execution.
//!
//! Each prime receives canonical digits from `pack`. After the forward
//! transforms, pointwise product and inverse transform in `ntt`, `garner`
//! or `crt8` reconstructs the product. `chunked` reuses the short
//! operand's spectrum for unbalanced shapes.
//!
//! # Kernel inlining
//!
//! The lane kernels are generic over the SIMD level and only get that
//! level's instructions once inlined into its context, so they are
//! `#[inline(always)]` in optimized builds. Debug builds drop the forced
//! inlining: fully inlined and unoptimized, a transform's frames reach
//! megabytes and overflow the default thread stack. Uninlined kernels are
//! still exact — every lane operation carries its own level context —
//! only slow, which a debug build is anyway.

mod chunked;
mod cost;
mod crt8;
mod field;
mod garner;
mod layout;
mod ntt;
mod pack;
mod plan;
mod select;

use super::transform::Op;
use crate::{
    add,
    arch::word::{SignedWord, Word},
    memory::Memory,
    Sign,
};
use alloc::alloc::Layout;
use chunked::{add_signed_product_chunked, add_signed_product_chunked_8};
use crt8::{export_crt_residues, CRT_CI};
use fearless_simd::Level;
use field::{FIELDS, OMEGAS, OMEGA_INVS};
use layout::{memory_requirement_chunked_plan, memory_requirement_plan};
use pack::pack_operand;
use plan::{coeff_count, ChunkedPlan, Packing, Plan};

#[cfg(any(test, feature = "tuning"))]
pub(crate) use layout::memory_requirement;
pub(crate) use layout::memory_requirement_envelope;
#[cfg(any(test, feature = "tuning"))]
pub(crate) use plan::plan;
pub(super) use select::{candidate, envelope};

/// The SIMD level the lane kernels run at.
///
/// With `std`, the x86 level is detected from the CPU on the first call and
/// cached by `fearless_simd`; the other targets have a fixed level. A
/// `no_std` build gets the level its compile-time target features
/// guarantee, so the fused kernels need an AVX2-capable build there (for
/// example `-C target-cpu=x86-64-v3`).
#[inline]
pub(super) fn level() -> Level {
    #[cfg(feature = "std")]
    {
        Level::new()
    }
    #[cfg(not(feature = "std"))]
    {
        Level::baseline()
    }
}

/// The backend's two pipelines, as the transform tier routes them: the
/// engine's share of a `TransformPlan`.
#[derive(Clone, Copy, Debug)]
pub(crate) enum FmaPlan {
    /// A single convolution ([`add_signed_product`], [`square_into_zeroed`]).
    Balanced(Plan),
    /// The chunked pipeline for heavily unbalanced products
    /// ([`add_signed_product_chunked`]).
    Chunked(ChunkedPlan),
}

impl FmaPlan {
    /// `c += sign * a * b` with `a >= b`, under this plan.
    #[must_use]
    pub(super) fn execute(
        &self,
        c: &mut [Word],
        sign: Sign,
        a: &[Word],
        b: &[Word],
        memory: &mut Memory<'_>,
    ) -> SignedWord {
        match self {
            FmaPlan::Balanced(plan) => add_signed_product(c, sign, a, b, plan, memory),
            FmaPlan::Chunked(plan) => match plan.packing {
                Packing::Two(_) => add_signed_product_chunked(c, sign, a, b, plan, memory),
                Packing::Eight192 => add_signed_product_chunked_8(c, sign, a, b, plan, memory),
                _ => unreachable!("only two- and eight-prime chunks are dispatched"),
            },
        }
    }

    /// `out = a * a` with `out` pre-zeroed, under this plan. A square's
    /// ratio is 1: the chunked pipeline's window never claims one.
    #[must_use]
    pub(super) fn execute_sqr(
        &self,
        out: &mut [Word],
        a: &[Word],
        memory: &mut Memory<'_>,
    ) -> SignedWord {
        match self {
            FmaPlan::Balanced(plan) => square_into_zeroed(out, a, plan, memory),
            FmaPlan::Chunked(_) => unreachable!("squares are never routed to the chunked pipeline"),
        }
    }

    /// Exact scratch budget of this plan for operands of `a` and `b` words;
    /// engine-for-engine the twin of [`FmaPlan::execute`].
    pub(super) fn memory_requirement(&self, a: usize, b: usize) -> Layout {
        match self {
            FmaPlan::Balanced(plan) => memory_requirement_plan(plan, a + b),
            FmaPlan::Chunked(plan) => memory_requirement_chunked_plan(plan, a, b),
        }
    }
}

/// `c += sign * a * b` under the given plan (a and b as presented to
/// [`plan::plan`]; leading zero words are tolerated and count conservatively).
///
/// The plan must come from [`plan::plan`] with the same operand lengths. Returns
/// the carry/borrow of the accumulation; `c` keeps its prior value when an
/// operand is all zeros.
#[must_use]
fn add_signed_product(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    plan: &Plan,
    memory: &mut Memory<'_>,
) -> SignedWord {
    debug_assert!(c.len() == a.len() + b.len());
    // The plan must describe exactly these operand lengths.
    debug_assert_eq!(
        coeff_count(a.len() as u64 * u64::from(Word::BITS), plan.digit_bits()),
        plan.m
    );
    debug_assert_eq!(
        coeff_count(b.len() as u64 * u64::from(Word::BITS), plan.digit_bits()),
        plan.n
    );
    // Reachable when callers pass conservatively-sized slices (e.g. modular
    // residues with leading zeros): a zero operand changes nothing.
    if crate::mul::helpers::is_zero(a) || crate::mul::helpers::is_zero(b) {
        return 0;
    }
    let prod_len = a.len() + b.len();
    let k = plan.packing.primes();

    let (prod, mut mem) = memory.allocate_slice_fill::<Word>(prod_len, 0);
    let (residues, mut mem) = mem.allocate_slice_fill::<u64>(k * plan.t, 0);
    let (work_a, mut mem) = mem.allocate_slice_fill::<f64>(plan.len, 0.0);
    let (work_b, mut mem) = mem.allocate_slice_fill::<f64>(plan.len, 0.0);
    let (twiddles, _mem) = mem.allocate_slice_fill::<f64>(ntt::table_scratch_len(plan.len), 0.0);

    for (pi, field) in FIELDS.iter().enumerate().take(k) {
        // Pack low digit first, zero-padding to the full transform length.
        pack_operand(work_a, a, plan.packing, *field);
        pack_operand(work_b, b, plan.packing, *field);
        ntt::forward_pair(work_a, work_b, plan.len, *field, OMEGAS[pi] as f64, twiddles);
        ntt::pointwise_mul(work_a, work_b, plan.len, *field);
        ntt::inverse(work_a, plan.len, *field, OMEGA_INVS[pi] as f64, twiddles);
        // Cyclic convolution of zero-padded digits: coefficients at or past
        // `t` are exactly zero (i + j <= t - 1 < len never wraps).
        debug_assert!(work_a[plan.t..plan.len].iter().all(|&x| x == 0.0));
        let out = &mut residues[pi * plan.t..(pi + 1) * plan.t];
        if plan.packing == Packing::Eight192 {
            // The direct CRT consumes `r * C_i mod p_i`: fold the constant
            // into the export pass.
            export_crt_residues(&work_a[..plan.t], out, *field, CRT_CI[pi]);
        } else {
            for (slot, &x) in out.iter_mut().zip(&work_a[..plan.t]) {
                *slot = field.to_u64(x);
            }
        }
    }

    // Multi-prime reconstruction, written back at digit bit offsets.
    write_back(residues, plan.t, plan.packing, prod);

    add::add_signed_in_place(c, sign, prod)
}

/// `out = a * a` under the given plan; `out` must be pre-zeroed with length
/// `2 * a.len()`.
#[must_use]
pub(crate) fn square_into_zeroed(
    out: &mut [Word],
    a: &[Word],
    plan: &Plan,
    memory: &mut Memory<'_>,
) -> SignedWord {
    debug_assert!(out.len() == 2 * a.len());
    debug_assert!(out.iter().all(|&v| v == 0));
    debug_assert_eq!(
        coeff_count(a.len() as u64 * u64::from(Word::BITS), plan.digit_bits()),
        plan.m
    );
    if crate::mul::helpers::is_zero(a) {
        return 0;
    }
    let prod_len = out.len();

    let k = plan.packing.primes();

    let (prod, mut mem) = memory.allocate_slice_fill::<Word>(prod_len, 0);
    let (residues, mut mem) = mem.allocate_slice_fill::<u64>(k * plan.t, 0);
    let (work_a, mut mem) = mem.allocate_slice_fill::<f64>(plan.len, 0.0);
    let (twiddles, _mem) = mem.allocate_slice_fill::<f64>(ntt::table_scratch_len(plan.len), 0.0);

    for (pi, field) in FIELDS.iter().enumerate().take(k) {
        pack_operand(work_a, a, plan.packing, *field);
        ntt::forward(work_a, plan.len, *field, OMEGAS[pi] as f64, twiddles);
        ntt::pointwise_sqr(work_a, plan.len, *field);
        ntt::inverse(work_a, plan.len, *field, OMEGA_INVS[pi] as f64, twiddles);
        // Cyclic convolution of zero-padded digits: coefficients at or past
        // `t` are exactly zero (i + j <= t - 1 < len never wraps).
        debug_assert!(work_a[plan.t..plan.len].iter().all(|&x| x == 0.0));
        let out = &mut residues[pi * plan.t..(pi + 1) * plan.t];
        if plan.packing == Packing::Eight192 {
            // The direct CRT consumes `r * C_i mod p_i`: fold the constant
            // into the export pass (as [`add_signed_product`] does).
            export_crt_residues(&work_a[..plan.t], out, *field, CRT_CI[pi]);
        } else {
            for (slot, &x) in out.iter_mut().zip(&work_a[..plan.t]) {
                *slot = field.to_u64(x);
            }
        }
    }

    write_back(residues, plan.t, plan.packing, prod);

    add::add_signed_in_place(out, Sign::Positive, prod)
}

/// Reconstruct one coefficient per column of the prime-major residue table.
/// Only the eight-prime CRT expects residues scaled on export.
fn write_back(residues: &[u64], t: usize, packing: Packing, prod: &mut [Word]) {
    debug_assert!(residues.len() >= packing.primes() * t);
    match packing {
        Packing::Two(bits) => garner::garner_write_back_2(residues, t, bits, prod),
        Packing::Three64 => garner::garner_write_back_3(residues, t, 64, prod),
        Packing::Four64 | Packing::Four92 => {
            garner::garner_write_back_4(residues, t, packing.bits(), prod)
        }
        Packing::Eight192 => crt8::crt_write_back_8(residues, t, prod),
    }
}

#[cfg(feature = "tuning")]
pub(crate) mod tuning;

#[cfg(feature = "tuning")]
pub(crate) use ntt::tuning as ntt_tuning;

#[cfg(test)]
mod tests;
