//! Montgomery multiplication and squaring.

use crate::{
    add,
    arch::word::Word,
    buffer::Buffer,
    cmp,
    error::panic_different_rings,
    helper_macros::debug_assert_zero,
    helper_macros::{forward_modular_binop_to_assign, impl_modular_commutative_op_for_ref},
    high::{mul_low_into, mul_low_memory_exact_prepared},
    memory::{self, Memory, MemoryAllocation},
    mul::{self, add_mul_qword_same_len_in_place},
    primitive::{double_word, extend_word, locate_top_word_plus_one, split_dword},
    sqr,
    Sign::Positive,
};
use alloc::alloc::Layout;
use core::ops::{Mul, MulAssign};
use num_modular::Reducer;
use static_assertions::const_assert;

use super::repr::{
    mul_low_qword, Montgomery, MontgomeryInner, MontgomeryLargeRepr, MontgomeryLargeVal,
};

/// Below this modulus size (in words) a quadratic per-limb REDC loop wins: it is a
/// tight in-cache sweep whose quadratic work is still cheaper than the two products
/// the mul_low-based reduction pays for. At and above it, the products dispatch to
/// Karatsuba/Toom (and eventually the transform kernels) and the quadratic loop
/// loses. On the portable kernels the fused four-word pass wins 1.02x at 640 words
/// and loses 1.07x at 704 (see the `tuning_bench` entry `crossover_redc_mul_low`),
/// so the portable boundary sits at 704 words.
const THRESHOLD_REDC_MUL_LOW_DEFAULT: usize = 704;

/// The mul_low-REDC threshold where the x86-64 assembly sweeps run (the fused route
/// uses the four-word sweep, so this needs the XMM kernels: SSE2 as well as BMI2
/// and ADX). On Zen 3 the two
/// routes come out even at 544 words of modulus and the mul_low-based reduction is
/// 1.05x / 1.07x / 1.14x / 1.19x faster at 576 / 640 / 704 / 768 words, measured end
/// to end on modular exponentiation with two builds that differ only in this constant,
/// the same with and without the `fma-ntt` feature (see the `tuning_bench` entry
/// `crossover_redc_mul_low` for the reduction alone).
#[allow(dead_code)]
const THRESHOLD_REDC_MUL_LOW_ADX: usize = 544;

/// Smallest usable value of the mul_low-REDC threshold (used to clamp tuning).
const MIN_THRESHOLD_REDC_MUL_LOW: usize = 3;
const_assert!(THRESHOLD_REDC_MUL_LOW_DEFAULT >= MIN_THRESHOLD_REDC_MUL_LOW);

/// Smallest modulus length (in words) at which the reduction takes one quotient word
/// per pass when the x86-64 assembly sweep is available. That sweep costs the same per
/// multiply whether a pass adds four quotient words or one, so the fused four-word pass
/// keeps only its extra quotient product and carry handling: on Zen 3 the single-word
/// loop reduces 1.1x faster from 48 words on (`tuning_bench` entry
/// `crossover_redc_mul_low`), which is 0.6% / 1.3% / 2.7% of a whole modular
/// exponentiation at 48 / 64 / 96 words, and the two are even at 32 words and below.
/// On the portable kernels the fused pass wins at every size up to the mul_low
/// threshold, so it stays the default there.
#[allow(dead_code)]
const THRESHOLD_REDC_SINGLE_MIN_LEN: usize = 48;

/// Whether the single-word reduction is the faster one below the mul_low threshold.
#[inline]
fn redc_single_is_faster(s: usize) -> bool {
    #[cfg(all(
        target_arch = "x86_64",
        target_pointer_width = "64",
        not(any(force_bits = "16", force_bits = "32"))
    ))]
    {
        s >= THRESHOLD_REDC_SINGLE_MIN_LEN && crate::arch::features::has_bmi2_adx()
    }
    #[cfg(not(all(
        target_arch = "x86_64",
        target_pointer_width = "64",
        not(any(force_bits = "16", force_bits = "32"))
    )))]
    {
        let _ = s;
        false
    }
}

/// Environment-variable override for the mul_low-REDC threshold.
///
/// When the `tuning` feature is active the user may set
/// `DASHU_THRESHOLD_REDC_MUL_LOW` to override the compile-time default.
/// Values below [`MIN_THRESHOLD_REDC_MUL_LOW`] are clamped to that constant.
pub(super) mod threshold {
    #[inline]
    pub fn redc_mul_low() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_REDC_MUL_LOW") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(super::MIN_THRESHOLD_REDC_MUL_LOW);
                }
            }
        }
        #[cfg(all(
            target_arch = "x86_64",
            target_pointer_width = "64",
            not(any(force_bits = "16", force_bits = "32"))
        ))]
        if crate::arch::adx::has_xmm_kernels() {
            return super::THRESHOLD_REDC_MUL_LOW_ADX;
        }
        super::THRESHOLD_REDC_MUL_LOW_DEFAULT
    }
}

forward_modular_binop_to_assign!(impl Mul, mul, MulAssign, mul_assign for Montgomery);
impl_modular_commutative_op_for_ref!(impl Mul, mul for Montgomery);

impl<'a> Mul<&Montgomery<'a>> for &Montgomery<'a> {
    type Output = Montgomery<'a>;

    #[inline]
    fn mul(self, rhs: &Montgomery<'a>) -> Montgomery<'a> {
        // For Large operands, build the result directly from scratch instead of
        // cloning self then overwriting every word via mul_in_place_large.
        // Single/Double are Copy — the clone path is zero-cost for them.
        match (self.repr(), rhs.repr()) {
            (MontgomeryInner::Large(raw0, ring), MontgomeryInner::Large(raw1, ring1)) => {
                Montgomery::check_same_ring_large(ring, ring1);
                let memory_requirement = mul_memory_requirement(ring);
                let mut allocation = MemoryAllocation::new(memory_requirement);
                let mut memory = allocation.memory();
                // If lhs and rhs are the same allocation, use the fast squaring path.
                let prod = if raw0.0.as_ptr() == raw1.0.as_ptr() {
                    sqr_normalized_large(ring, &raw0.0, &mut memory)
                } else {
                    mul_normalized_large(ring, &raw0.0, &raw1.0, &mut memory)
                };
                Montgomery::from_large(
                    MontgomeryLargeVal(Buffer::from(prod).into_boxed_slice()),
                    ring,
                )
            }
            _ => self.clone().mul(rhs),
        }
    }
}

impl<'a> MulAssign<&Montgomery<'a>> for Montgomery<'a> {
    #[inline]
    fn mul_assign(&mut self, rhs: &Montgomery<'a>) {
        match (self.repr_mut(), rhs.repr()) {
            (MontgomeryInner::Single(raw0, ring), MontgomeryInner::Single(raw1, ring1)) => {
                Montgomery::check_same_ring_single(ring, ring1);
                ring.0.mul_in_place(raw0, raw1);
            }
            (MontgomeryInner::Double(raw0, ring), MontgomeryInner::Double(raw1, ring1)) => {
                Montgomery::check_same_ring_double(ring, ring1);
                ring.0.mul_in_place(raw0, raw1);
            }
            (MontgomeryInner::Large(raw0, ring), MontgomeryInner::Large(raw1, ring1)) => {
                Montgomery::check_same_ring_large(ring, ring1);
                let memory_requirement = mul_memory_requirement(ring);
                let mut allocation = MemoryAllocation::new(memory_requirement);
                mul_in_place_large(ring, raw0, raw1, &mut allocation.memory());
            }
            _ => panic_different_rings(),
        }
    }
}

impl<'a> Montgomery<'a> {
    /// Calculate target^2 mod m in Montgomery form.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(0x1234_5679u32));
    /// let a = ring.reduce(4000u32);
    /// assert_eq!(a.sqr(), ring.reduce(4000u32 * 4000u32));
    /// ```
    pub fn sqr(&self) -> Self {
        match self.repr() {
            MontgomeryInner::Single(raw, ring) => Montgomery::from_single(ring.0.sqr(*raw), ring),
            MontgomeryInner::Double(raw, ring) => Montgomery::from_double(ring.0.sqr(*raw), ring),
            MontgomeryInner::Large(raw, ring) => {
                let memory_requirement = mul_memory_requirement(ring);
                let mut allocation = MemoryAllocation::new(memory_requirement);
                let mut memory = allocation.memory();
                let prod = sqr_normalized_large(ring, &raw.0, &mut memory);
                Montgomery::from_large(
                    MontgomeryLargeVal(Buffer::from(prod).into_boxed_slice()),
                    ring,
                )
            }
        }
    }
}

/// Scratch budget of the operand-product fill (shared by both reduction
/// variants). The leading zero words of the operands are trimmed before
/// multiplying, so the product can have any shape with operands of at most `s`
/// words — and the budget of a shorter, unbalanced product can exceed that of
/// the full `s` by `s` one.
fn product_fill_budget(s: usize) -> Layout {
    memory::max_layout(
        mul::memory_requirement_up_to_operand_len(s),
        // fill_sqr_product trims the leading zero words before squaring, so
        // the squaring budget must cover shorter shapes too (the exact
        // budget is piecewise-monotone under tuned thresholds)
        sqr::memory_requirement_envelope(s),
    )
}

/// Scratch budget of the mul_low-based REDC itself. The two products run in
/// separate phases over one scratch region: `allocate_slice_fill` hands out a
/// new handle without advancing the caller's, so phase 2's scratch overlaps
/// phase 1's dead scratch — the phases take the max of their live sets, not
/// the sum. Phase 1 holds the low-window multiplier `q` (s words) alongside
/// the low window's own budget; phase 2 holds `q` plus the accumulate's
/// multiplication scratch (the `q·m` product lands in the caller's buffer).
fn redc_mul_low_budget(s: usize) -> Layout {
    // Phase 2's `q·m` product runs the SS pipeline directly when the
    // modulus's spectrum is pre-transformed (bypassing the transform tier),
    // whose budget is not the dispatcher's: cover it too. Such a spectrum
    // exists only where `ss::packs` admits one (`MontgomeryLargeRepr::new`).
    let mut product_scratch = mul::memory_requirement_exact(2 * s, s);
    if mul::ss::packs(s) {
        product_scratch = memory::max_layout(
            product_scratch,
            crate::mul::ss::memory_requirement_prepared(2 * s, s),
        );
    }
    // Phase 1's low window may likewise run against the ring's other
    // prepared spectrum.
    memory::max_layout(
        memory::add_layout(memory::array_layout::<Word>(s), mul_low_memory_exact_prepared(s, s, s)),
        memory::add_layout(memory::array_layout::<Word>(s), product_scratch),
    )
}

/// Temporary scratch space required for Montgomery multiplication on a large
/// ring: the product buffer plus the budget of the route the ring's size
/// selects — the same predicate the reduction dispatch applies, so the budget
/// always describes the route that will run.
pub(crate) fn mul_memory_requirement(ring: &MontgomeryLargeRepr) -> Layout {
    let s = ring.modulus.len();
    memory::add_layout(
        // Product buffer: 2s words for a*b plus one word for the REDC carry.
        memory::array_layout::<Word>(2 * s + 1),
        if ring.modulus.len() >= threshold::redc_mul_low() {
            // The operand product has run and its scratch is dead by the time the
            // reduction starts, but the budget must still cover its peak — model
            // envelopes overestimate, but they are the contract the kernels are
            // held to everywhere else.
            memory::max_layout(product_fill_budget(s), redc_mul_low_budget(s))
        } else {
            // The fused per-limb REDC is in place; the scratch serves the operand
            // product alone.
            product_fill_budget(s)
        },
    )
}

/// The budget of both reduction routes (tests invoke the kernels directly,
/// regardless of the route a ring's size would select).
#[cfg(any(test, feature = "tuning"))]
pub(crate) fn mul_memory_requirement_any_route(ring: &MontgomeryLargeRepr) -> Layout {
    let s = ring.modulus.len();
    memory::add_layout(
        memory::array_layout::<Word>(2 * s + 1),
        memory::max_layout(product_fill_budget(s), redc_mul_low_budget(s)),
    )
}

/// Montgomery reduction (REDC) of a `(2s+1)`-word buffer `t` in place, choosing
/// the variant by the modulus size: at and above [`threshold::redc_mul_low`] the
/// mul_low-based reduction, below it the quadratic per-limb loop — the fused
/// four-word pass, or the single-word one where that is faster (see
/// [`redc_single_is_faster`]).
pub(crate) fn redc_in_place(t: &mut [Word], ring: &MontgomeryLargeRepr, memory: &mut Memory) {
    let s = ring.modulus.len();
    if s >= threshold::redc_mul_low() {
        redc_mul_low_in_place(t, ring, memory);
    } else if redc_single_is_faster(s) {
        redc_single_in_place(t, ring);
    } else {
        redc_fused_in_place(t, ring);
    }
}

/// Montgomery reduction (REDC) of a `(2s+1)`-word buffer `t` in place.
///
/// Clears the low half in passes. While at least four words remain, each pass
/// takes the low qword `t[i..i+4]`, forms `q = t[i..i+4] * n0_qword mod B^4`
/// (the four quotient words are the low window of one qword product), and adds
/// `q * modulus` at position `i` with [`add_mul_qword_same_len_in_place`],
/// which clears four words of `t` at once; the four-word carry is propagated
/// from `t[i + s]`. While at least two words remain, the next pass is the
/// two-word version with `n0_dword` and the fused multiply-subtract kernel,
/// which clears two words at once. A final lone word (when `s` is odd) goes
/// through the single-word path. After `s` words are cleared, `t[0..s]` is zero
/// and the result — lying in `[0, 2m)` — occupies `t[s..2s+1]`.
///
/// On the portable kernels this variant is the fastest on dense inputs below the
/// mul_low-REDC threshold (see [`threshold::redc_mul_low`]); its word work is quadratic
/// in the modulus size.
pub(crate) fn redc_fused_in_place(t: &mut [Word], ring: &MontgomeryLargeRepr) {
    let s = ring.modulus.len();
    let n0_qword = ring.n0_qword;
    let n0_dword = ring.n0_dword;
    let n0 = ring.n0_word();
    let modulus = &ring.modulus;
    debug_assert_eq!(t.len(), 2 * s + 1);

    let mut i = 0;
    // Four words per iteration: the quotient is the low window of
    // `t * n0_qword` mod B^4, and all four product rows are added by one sweep
    // of the four-word kernel `add_mul_qword_same_len_in_place`. Halving (vs
    // two-word quotients) the number of loop-carried quotient computations is
    // worth ~1.2x on the reduction (see the `crossover_redc_mul_low` calibration
    // table).
    while i + 4 <= s {
        let t4 = [t[i], t[i + 1], t[i + 2], t[i + 3]];
        let q = mul_low_qword(&t4, &n0_qword);
        let carry =
            add_mul_qword_same_len_in_place(&mut t[i..i + s], modulus, q[0], q[1], q[2], q[3]);
        // The four-word carry lands in `t[i + s..i + s + 4]`; its propagation
        // may run a further word.
        if add::add_same_len_in_place(&mut t[i + s..i + s + 4], &carry) {
            debug_assert_zero!(add::add_one_in_place(&mut t[i + s + 4..]));
        }
        debug_assert_eq!(t[i], 0);
        debug_assert_eq!(t[i + 1], 0);
        debug_assert_eq!(t[i + 2], 0);
        debug_assert_eq!(t[i + 3], 0);
        i += 4;
    }
    // Two words per iteration via the fused multiply-subtract kernel (clears words i and i+1).
    while i + 2 <= s {
        let ti = double_word(t[i], t[i + 1]);
        let q = ti.wrapping_mul(n0_dword);
        let (q0, q1) = split_dword(q);
        let (carry_lo, carry_hi) =
            mul::add_mul_dword_same_len_in_place(&mut t[i..i + s], modulus, q0, q1);
        debug_assert_zero!(add::add_dword_in_place(
            &mut t[i + s..],
            double_word(carry_lo, carry_hi)
        ));
        debug_assert_eq!(t[i], 0);
        debug_assert_eq!(t[i + 1], 0);
        i += 2;
    }
    // Handle the last word when the modulus has an odd word count.
    if i < s {
        let q = t[i].wrapping_mul(n0);
        let carry = mul::add_mul_word_same_len_in_place(&mut t[i..i + s], q, modulus);
        debug_assert_zero!(add::add_word_in_place(&mut t[i + s..], carry));
        debug_assert_eq!(t[i], 0);
    }
}

/// Montgomery reduction (REDC) of a `(2s+1)`-word buffer `t` in place, via two
/// full-width products instead of the quadratic per-limb sweep.
///
/// With `T = T_hi·B^s + T_lo`, the multiplier `q = T_lo · c mod B^s` (where
/// `c = -m^{-1} mod B^s`, the ring's full-width Montgomery constant) makes the
/// low half of `q·m` cancel `T_lo` modulo `B^s`: `T_lo + low_s(q·m) = j·B^s`
/// with `j ∈ {0, 1}`. Both addends are below `B^s`, so the carry is exactly
/// `j = [T_lo != 0]` — known without touching the low half. The reduced value
/// is then `u = T_hi + high_s(q·m) + j = (T + q·m) / B^s`, and it lies in
/// `[0, 2m)` exactly as in the fused variant (`T + q·m < m² + m·B^s < 2m·B^s`).
///
/// The low window is an exact `mul_low` (dropped terms never influence the kept
/// columns) and the second product is accumulated straight into `t`
/// (`t[..2s] += q·m`): the cancellation zeroes the low half and propagates `j`
/// through the top half on its own, so a compute-then-merge product buffer and
/// its merge pass disappear. Both products ride the subquadratic multiplication
/// dispatches — this variant wins where the fused loop's quadratic word work
/// dominates, i.e. for large moduli (see [`threshold::redc_mul_low`]). In the
/// transform band a ring built with
/// [`new_with_spectra`](crate::monty::MontgomeryRepr::new_with_spectra) carries its
/// fixed multipliers' spectra (the `prepared_*` fields), which replace their
/// per-call transforms.
///
/// On return the low half `t[..s]` is zero and the reduced value occupies
/// `t[s..2s+1]` (as everywhere else, the result lies in `[0, 2m)`).
pub(crate) fn redc_mul_low_in_place(
    t: &mut [Word],
    ring: &MontgomeryLargeRepr,
    memory: &mut Memory,
) {
    let s = ring.modulus.len();
    let modulus = &ring.modulus;
    debug_assert_eq!(t.len(), 2 * s + 1);

    // The carry of `T_lo + low_s(q·m) = j·B^s` is 1 exactly when `T_lo` is
    // nonzero; in the accumulate below it emerges as the carry into word `s`.
    let t_lo_nonzero = t[..s].iter().any(|&w| w != 0);

    // q = T_lo · c mod B^s — the exact low window of a full-width product.
    let (q, mut sub) = memory.allocate_slice_fill::<Word>(s, 0);
    if t_lo_nonzero {
        let prepared = ring
            .prepared_neg_mod_inv
            .as_ref()
            .map(|packed| packed.prepared());
        let _ = mul_low_into(q, &t[..s], &ring.neg_mod_inv, prepared.as_ref(), &mut sub);
    }

    let nq = locate_top_word_plus_one(q);
    if nq > 0 {
        // T += q·m in place, at the padded width the cached spectra are
        // prepared for: the low half cancels to zero (carrying `j` into the
        // top half) and `t[s..2s+1]` is left holding `(T + q·m) / B^s`.
        let carry = match ring
            .prepared_modulus
            .as_ref()
            .map(|packed| packed.prepared())
        {
            Some(prepared) => {
                debug_assert_eq!(q.len(), prepared.a_len());
                mul::ss::add_signed_mul_with_prepared(
                    &mut t[..2 * s],
                    Positive,
                    q,
                    &prepared,
                    &mut sub,
                )
            }
            None => mul::add_signed_mul(&mut t[..2 * s], Positive, q, modulus, &mut sub),
        };
        // The word above the accumulate: T + q·m < m² + m·B^s < 2·B^(2s).
        debug_assert!(carry == 0 || carry == 1);
        debug_assert_zero!(add::add_signed_word_in_place(&mut t[2 * s..], carry));
        debug_assert!(t[..s].iter().all(|&w| w == 0));
        debug_assert!(t[2 * s] <= 1, "the reduced value must stay below 2·B^s");
    }
    // q == 0 happens exactly when T_lo == 0; then u = T_hi + 0 + 0 and the
    // output half already holds it.
}

/// Single-word Montgomery reduction (one word per iteration).
///
/// Used for the exit path ([`residue_normalized_large`]), where the input buffer is
/// sparse (`[a, 0, …, 0]`) and this variant measures noticeably faster than the fused
/// pass; and by [`redc_in_place`] wherever [`redc_single_is_faster`] holds.
pub(crate) fn redc_single_in_place(t: &mut [Word], ring: &MontgomeryLargeRepr) {
    let s = ring.modulus.len();
    let n0 = ring.n0_word();
    let modulus = &ring.modulus;
    debug_assert_eq!(t.len(), 2 * s + 1);

    for i in 0..s {
        let q = t[i].wrapping_mul(n0);
        let carry = mul::add_mul_word_same_len_in_place(&mut t[i..i + s], q, modulus);
        debug_assert_zero!(add::add_word_in_place(&mut t[i + s..], carry));
        debug_assert_eq!(t[i], 0);
    }
}

/// Reduce the REDC output in `t[s..2s+1]` (value in `[0, 2m)`) down to the canonical `[0, m)`,
/// returning the `s`-word result slice `t[s..2s]`.
fn canonicalize<'a>(t: &'a mut [Word], ring: &MontgomeryLargeRepr) -> &'a [Word] {
    let s = ring.modulus.len();
    let modulus = &ring.modulus;
    // result >= m iff the top carry word are set, or the low s words exceed the modulus.
    if t[2 * s] != 0 || cmp::cmp_same_len(&t[s..2 * s], modulus).is_ge() {
        debug_assert_zero!(add::sub_in_place(&mut t[s..2 * s + 1], modulus));
    }
    debug_assert_eq!(t[2 * s], 0);
    &t[s..2 * s]
}

/// Subtract `sub` from the value `T` in `product[s..2s+1]` (given as `s + 1` little-endian
/// words) and reduce the difference modulo `m`, in place. The result is canonical in `[0, m)`
/// with `product[2s] == 0`, so the step can be repeated.
///
/// With `T` in `[0, 2m)` and `sub` in `[0, m)`, the difference `T - sub` is in `(-m, 2m)` and
/// one correction settles it: `m` is added when it went negative, and subtracted when it stayed
/// above the modulus. Each correction is conditional, so the subtraction rides on the
/// reduction without a pass of its own.
fn subtract_in_place(product: &mut [Word], ring: &MontgomeryLargeRepr, sub: &[Word]) {
    let s = ring.modulus.len();
    let modulus = &ring.modulus;
    if add::sub_in_place(&mut product[s..], sub) {
        // The difference is negative, and the subtraction left it in two's complement over the
        // s + 1 words, with the carry word holding -1. Adding m to that wraps around to
        // T - sub + m in [0, m), and the carry out cancels the -1.
        let overflow = add::add_in_place(&mut product[s..], modulus);
        debug_assert!(overflow);
    } else if product[2 * s] != 0 || cmp::cmp_same_len(&product[s..2 * s], modulus).is_ge() {
        debug_assert_zero!(add::sub_in_place(&mut product[s..2 * s + 1], modulus));
    }
    debug_assert_eq!(product[2 * s], 0);
}

/// REDC + canonicalize — the shared tail of `mul_normalized_large` and
/// `sqr_normalized_large`.
#[inline]
fn finish_monty_product<'a>(
    product: &'a mut [Word],
    ring: &MontgomeryLargeRepr,
    memory: &mut Memory,
) -> &'a [Word] {
    redc_in_place(product, ring, memory);
    canonicalize(product, ring)
}

/// REDC + subtract `times * sub` — the shared tail of `mul_sub_normalized_large` and
/// `sqr_sub_normalized_large`. The subtractions take the place of the canonicalization: the
/// unreduced REDC output is subtracted from directly and corrected in the same step.
#[inline]
fn finish_monty_product_sub<'a>(
    product: &'a mut [Word],
    ring: &MontgomeryLargeRepr,
    sub: &[Word],
    times: u32,
    memory: &mut Memory,
) -> &'a [Word] {
    redc_in_place(product, ring, memory);
    let s = ring.modulus.len();
    for _ in 0..times {
        subtract_in_place(product, ring, sub);
    }
    &product[s..2 * s]
}

/// `product = a * b` in a zero-filled `(2s+1)`-word buffer. Returns whether the product is
/// nonzero (a zero product needs no reduction: its high half is already the result 0).
fn fill_mul_product(product: &mut [Word], a: &[Word], b: &[Word], memory: &mut Memory) -> bool {
    let na = locate_top_word_plus_one(a);
    let nb = locate_top_word_plus_one(b);

    if na | nb == 0 {
        false
    } else if na == 1 && nb == 1 {
        let (lo, hi) = split_dword(extend_word(a[0]) * extend_word(b[0]));
        product[0] = lo;
        product[1] = hi;
        true
    } else {
        mul::multiply(&mut product[..na + nb], &a[..na], &b[..nb], memory);
        true
    }
}

/// `product = a^2` in a zero-filled `(2s+1)`-word buffer. Returns whether the product is
/// nonzero.
fn fill_sqr_product(product: &mut [Word], a: &[Word], memory: &mut Memory) -> bool {
    let na = locate_top_word_plus_one(a);

    if na == 0 {
        false
    } else if na == 1 {
        let (lo, hi) = split_dword(extend_word(a[0]) * extend_word(a[0]));
        product[0] = lo;
        product[1] = hi;
        true
    } else {
        sqr::sqr(&mut product[..2 * na], &a[..na], memory);
        true
    }
}

/// Returns `a * b` (Montgomery product) as an `s`-word slice allocated in `memory`.
pub(crate) fn mul_normalized_large<'a>(
    ring: &MontgomeryLargeRepr,
    a: &[Word],
    b: &[Word],
    memory: &'a mut Memory,
) -> &'a [Word] {
    let s = ring.modulus.len();
    debug_assert!(a.len() == s && b.len() == s);

    // product = a * b (2s words + 1 carry word, zero-filled)
    let (product, mut memory) = memory.allocate_slice_fill::<Word>(2 * s + 1, 0);
    if !fill_mul_product(product, a, b, &mut memory) {
        return &product[s..2 * s];
    }

    finish_monty_product(product, ring, &mut memory)
}

/// Returns `a^2` (Montgomery square) as an `s`-word slice allocated in `memory`.
pub(crate) fn sqr_normalized_large<'a>(
    ring: &MontgomeryLargeRepr,
    a: &[Word],
    memory: &'a mut Memory,
) -> &'a [Word] {
    let s = ring.modulus.len();
    debug_assert!(a.len() == s);

    // product = a * a
    let (product, mut memory) = memory.allocate_slice_fill::<Word>(2 * s + 1, 0);
    if !fill_sqr_product(product, a, &mut memory) {
        return &product[s..2 * s];
    }

    finish_monty_product(product, ring, &mut memory)
}

/// Returns `a * b - times * sub` (mod m, Montgomery form) as an `s`-word slice allocated in
/// `memory`. `times` is 1 or 2, and `sub` must be an `s`-word value in `[0, m)`.
pub(super) fn mul_sub_normalized_large<'a>(
    ring: &MontgomeryLargeRepr,
    a: &[Word],
    b: &[Word],
    sub: &[Word],
    times: u32,
    memory: &'a mut Memory,
) -> &'a [Word] {
    let s = ring.modulus.len();
    debug_assert!(a.len() == s && b.len() == s && sub.len() == s);
    debug_assert!(times == 1 || times == 2);

    let (product, mut memory) = memory.allocate_slice_fill::<Word>(2 * s + 1, 0);
    if fill_mul_product(product, a, b, &mut memory) {
        return finish_monty_product_sub(product, ring, sub, times, &mut memory);
    }

    // A zero product is its own reduction, but the subtrahend still applies.
    for _ in 0..times {
        subtract_in_place(product, ring, sub);
    }
    &product[s..2 * s]
}

/// Returns `a^2 - times * sub` (mod m, Montgomery form) as an `s`-word slice allocated in
/// `memory`. `times` is 1 or 2, and `sub` must be an `s`-word value in `[0, m)`.
pub(super) fn sqr_sub_normalized_large<'a>(
    ring: &MontgomeryLargeRepr,
    a: &[Word],
    sub: &[Word],
    times: u32,
    memory: &'a mut Memory,
) -> &'a [Word] {
    let s = ring.modulus.len();
    debug_assert!(a.len() == s && sub.len() == s);
    debug_assert!(times == 1 || times == 2);

    let (product, mut memory) = memory.allocate_slice_fill::<Word>(2 * s + 1, 0);
    if fill_sqr_product(product, a, &mut memory) {
        return finish_monty_product_sub(product, ring, sub, times, &mut memory);
    }

    // A zero product is its own reduction, but the subtrahend still applies.
    for _ in 0..times {
        subtract_in_place(product, ring, sub);
    }
    &product[s..2 * s]
}

/// Returns the plain residue `a * R^{-1} mod m` (i.e. exit Montgomery form) as an `s`-word
/// slice allocated in `memory`. Computed as `REDC(a)` with `a` placed in the low half of a
/// zero-filled buffer.
pub(crate) fn residue_normalized_large<'a>(
    ring: &MontgomeryLargeRepr,
    a: &[Word],
    memory: &'a mut Memory,
) -> &'a [Word] {
    let s = ring.modulus.len();
    debug_assert_eq!(a.len(), s);

    let (product, mut memory) = memory.allocate_slice_fill::<Word>(2 * s + 1, 0);
    product[..s].copy_from_slice(a);

    // The input is sparse (`[a, 0, …, 0]`): below the mul_low threshold the
    // single-word fused REDC measures faster than the double-word one, above it
    // the two-product variant wins as everywhere else.
    if s >= threshold::redc_mul_low() {
        redc_mul_low_in_place(product, ring, &mut memory);
    } else {
        redc_single_in_place(product, ring);
    }
    canonicalize(product, ring)
}

/// The Montgomery form of 1, i.e. `R mod m`, derived on demand as `REDC(R^2 mod m)`.
pub(crate) fn one_large(ring: &MontgomeryLargeRepr) -> MontgomeryLargeVal {
    let memory_requirement = mul_memory_requirement(ring);
    let mut allocation = MemoryAllocation::new(memory_requirement);
    let mut memory = allocation.memory();
    let res = residue_normalized_large(ring, &ring.r2_mod_m, &mut memory);
    MontgomeryLargeVal(Buffer::from(res).into_boxed_slice())
}

/// lhs *= rhs
pub(crate) fn mul_in_place_large(
    ring: &MontgomeryLargeRepr,
    lhs: &mut MontgomeryLargeVal,
    rhs: &MontgomeryLargeVal,
    memory: &mut Memory,
) {
    // Pointer-identity check: when lhs and rhs are the same allocation (e.g.
    // `a *= a`), use the fast squaring path. Distinct-but-equal values are
    // rare in practice and are handled correctly (just slower) by the mul path.
    let prod = if lhs.0.as_ptr() == rhs.0.as_ptr() {
        sqr_normalized_large(ring, &lhs.0, memory)
    } else {
        mul_normalized_large(ring, &lhs.0, &rhs.0, memory)
    };
    lhs.0.copy_from_slice(prod);
}

/// raw = raw^2
pub(crate) fn sqr_in_place_large(
    ring: &MontgomeryLargeRepr,
    raw: &mut MontgomeryLargeVal,
    memory: &mut Memory,
) {
    let prod = sqr_normalized_large(ring, &raw.0, memory);
    raw.0.copy_from_slice(prod);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        monty::repr::{to_exact_words, MontgomeryRepr, MontgomeryReprData},
        primitive::WORD_BITS_USIZE,
        test_utils::pattern_words,
        ubig::UBig,
    };
    use alloc::vec;

    #[test]
    fn test_subtract_in_place() {
        let m = (UBig::ONE << 193) - UBig::from(159u8);
        let ring = MontgomeryRepr::new(m.clone());
        let r = match ring.data() {
            MontgomeryReprData::Large(r) => r,
            _ => unreachable!("a 193-bit modulus is multi-word"),
        };
        let s = r.modulus.len();
        let one = UBig::ONE;
        let two_m = &m + &m;
        // (value before, subtrahend, number of subtractions)
        let cases = [
            (UBig::ZERO, one.clone(), 1),
            (UBig::from(3u8), UBig::from(4u8), 1),
            (&m - &one, &m - 2u8, 1),
            (&two_m - &one, &m - &one, 1),
            (UBig::from(5u8), UBig::from(7u8), 2),
            (&two_m - &one, &m - &one, 2),
        ];
        for (value, sub, times) in cases {
            let mut product = vec![0 as Word; 2 * s + 1];
            let value_words = value.as_words();
            product[s..s + value_words.len()].copy_from_slice(value_words);
            for _ in 0..times {
                subtract_in_place(&mut product, r, sub.as_words());
            }
            let times = UBig::from(times as u8);
            let expected = (&value + &m * &times - &sub * &times) % &m;
            let mut expected_words = vec![0 as Word; s];
            expected_words[..expected.as_words().len()].copy_from_slice(expected.as_words());
            assert_eq!(&product[s..2 * s], &expected_words[..]);
            assert_eq!(product[2 * s], 0);
        }
    }

    fn odd_modulus(words: usize) -> UBig {
        (UBig::ONE << (words * WORD_BITS_USIZE)) - UBig::from(9u8)
    }

    fn large_ring(m: &UBig) -> MontgomeryLargeRepr {
        let ring = MontgomeryRepr::new_with_spectra(m.clone());
        match ring.data() {
            MontgomeryReprData::Large(r) => r.clone(),
            _ => unreachable!("a multi-word modulus must select the large representation"),
        }
    }

    #[test]
    fn test_redc_mul_low_matches_fused_fixed() {
        let words = 12;
        let m = odd_modulus(words);
        let r = large_ring(&m);
        let a = to_exact_words(&(&m - UBig::ONE), words);
        let b = to_exact_words(&(&m - UBig::from(2u8)), words);
        let mut allocation = MemoryAllocation::new(mul_memory_requirement_any_route(&r));
        let mut memory = allocation.memory();
        let mut fused = vec![0 as Word; 2 * words + 1];
        assert!(fill_mul_product(&mut fused, &a, &b, &mut memory));
        let mut mul_low = fused.clone();
        redc_fused_in_place(&mut fused, &r);
        redc_mul_low_in_place(&mut mul_low, &r, &mut memory);
        assert_eq!(&fused[words..], &mul_low[words..]);
        assert_eq!(canonicalize(&mut fused, &r), canonicalize(&mut mul_low, &r));
    }

    /// REDC lengths that exercise every remainder of the four-word quotient loop:
    /// `s % 4` in 1..3 falls through to the two-word and single-word passes.
    #[test]
    fn test_redc_fused_matches_mul_low_lengths_fixed() {
        for words in [3usize, 4, 5, 6, 7, 8, 9, 11, 13] {
            let m = odd_modulus(words);
            let r = large_ring(&m);
            let a = to_exact_words(&(&m - UBig::ONE), words);
            let b = to_exact_words(&(&m - UBig::ONE), words);
            let mut allocation = MemoryAllocation::new(mul_memory_requirement_any_route(&r));
            let mut memory = allocation.memory();
            let mut fused = vec![0 as Word; 2 * words + 1];
            assert!(fill_mul_product(&mut fused, &a, &b, &mut memory));
            let mut mul_low = fused.clone();
            redc_fused_in_place(&mut fused, &r);
            redc_mul_low_in_place(&mut mul_low, &r, &mut memory);
            assert_eq!(&fused[words..], &mul_low[words..], "words={words}");
            assert_eq!(
                canonicalize(&mut fused, &r),
                canonicalize(&mut mul_low, &r),
                "words={words}"
            );
        }
    }

    #[test]
    #[cfg(all(
        not(any(force_bits = "16", target_pointer_width = "16")),
        not(all(
            feature = "fma-ntt",
            any(
                target_feature = "fma",
                all(target_arch = "aarch64", target_feature = "neon")
            ),
            not(any(
                force_bits = "16",
                force_bits = "32",
                target_pointer_width = "16",
                target_pointer_width = "32"
            ))
        ))
    ))]
    fn test_prepared_spectra_engagement() {
        let fft_threshold = crate::mul::threshold::ss();
        let mut words_list = alloc::vec![3usize, 400, 4200];
        if fft_threshold < 100_000 {
            words_list.extend([fft_threshold - 1, fft_threshold, fft_threshold + 1]);
        }
        for words in words_list {
            let m = odd_modulus(words);
            let plain = MontgomeryRepr::new(m.clone());
            let requested = MontgomeryRepr::new_with_spectra(m.clone());
            match (plain.data(), requested.data()) {
                (MontgomeryReprData::Large(plain), MontgomeryReprData::Large(requested)) => {
                    let packed = |r: &MontgomeryLargeRepr| {
                        r.prepared_neg_mod_inv.is_some() && r.prepared_modulus.is_some()
                    };
                    assert!(!packed(plain));
                    assert_eq!(
                        packed(requested),
                        words >= fft_threshold && words >= threshold::redc_mul_low()
                    );
                }
                _ => unreachable!("a multi-word modulus must select the large representation"),
            }
        }
    }

    #[test]
    fn test_redc_mul_low_zero_low_half() {
        let words = 12;
        let m = odd_modulus(words);
        let r = large_ring(&m);
        let mut allocation = MemoryAllocation::new(mul_memory_requirement_any_route(&r));
        let mut memory = allocation.memory();
        let half = words / 2;
        let a = to_exact_words(&(UBig::ONE << (half * WORD_BITS_USIZE)), words);
        let mut fused = vec![0 as Word; 2 * words + 1];
        assert!(fill_mul_product(&mut fused, &a, &a, &mut memory));
        assert!(fused[..words].iter().all(|&w| w == 0));
        assert_eq!(fused[words], 1);
        let mut mullo = fused.clone();
        redc_fused_in_place(&mut fused, &r);
        redc_mul_low_in_place(&mut mullo, &r, &mut memory);
        assert_eq!(&fused[words..], &mullo[words..]);
        assert_eq!(&mullo[words..2 * words], &to_exact_words(&UBig::ONE, words)[..]);
    }

    #[test]
    fn test_redc_mul_low_sparse_matches_single_fixed() {
        let words = 12;
        let m = odd_modulus(words);
        let r = large_ring(&m);
        let mut allocation = MemoryAllocation::new(mul_memory_requirement_any_route(&r));
        let mut memory = allocation.memory();
        let values = [
            UBig::ZERO,
            UBig::from(123456789u32),
            &m - UBig::ONE,
            UBig::from_words(&pattern_words(words, 0xfedc_ba98_7654_3211)) % &m,
        ];
        for value in values {
            let mut single = vec![0 as Word; 2 * words + 1];
            single[..words].copy_from_slice(&to_exact_words(&value, words));
            let mut mul_low = single.clone();
            redc_single_in_place(&mut single, &r);
            redc_mul_low_in_place(&mut mul_low, &r, &mut memory);
            let single_res = canonicalize(&mut single, &r);
            let mul_low_res = canonicalize(&mut mul_low, &r);
            assert_eq!(single_res, mul_low_res);
            let res = UBig::from_words(mul_low_res);
            let b_s = UBig::ONE << (words * WORD_BITS_USIZE);
            assert_eq!(&res * &b_s % &m, &value % &m);
        }
    }

    #[test]
    fn test_neg_mod_inv_ladder_fixed() {
        for words in [3usize, 12, 130] {
            let m = odd_modulus(words);
            let r = large_ring(&m);
            assert_eq!(r.neg_mod_inv.len(), words);
            let b_s = UBig::ONE << (words * WORD_BITS_USIZE);
            let c = UBig::from_words(&r.neg_mod_inv);
            assert_eq!((&m * &c + UBig::ONE) % &b_s, UBig::ZERO);
            assert_eq!(c.as_words()[0] & 1, 1);
        }
    }
}

#[cfg(feature = "tuning")]
pub(crate) mod tuning {
    use super::{
        fill_mul_product, mul_memory_requirement_any_route, redc_fused_in_place, redc_in_place,
        redc_mul_low_in_place, redc_single_in_place,
    };
    use crate::{
        arch::word::Word,
        memory::MemoryAllocation,
        monty::repr::{to_exact_words, MontgomeryRepr, MontgomeryReprData},
        primitive::WORD_BITS_USIZE,
        ubig::UBig,
    };
    use alloc::vec;
    use std::time::Instant;

    /// Compare the two quadratic REDC loops against the mul_low-based reduction at
    /// various modulus sizes, to find the mul_low-REDC threshold (portable and
    /// assembly defaults) and `THRESHOLD_REDC_SINGLE_MIN_LEN`. Run with:
    ///   cargo bench -p dashu-int --features tuning --bench tuning -- crossover_redc_mul_low
    ///
    /// Two things make this table less reliable than it looks. This build has the
    /// `tuning` feature, so every dispatch — and every node of the Toom/Karatsuba
    /// recursion — reads its threshold from the environment: a cost per call that
    /// dominates below ~64 words and adds about 50 µs to the mul_low route around
    /// 512-768 words. And a core that was idle runs below its sustained clock for its
    /// first second or so, so the table starts after a warm-up spin. Confirm a decision
    /// from this table with an end-to-end A/B of two builds that differ only in the
    /// constant.
    #[allow(clippy::let_underscore_must_use)]
    fn crossover_redc_mul_low() {
        // Warm the core to its sustained clock: a core that was idle runs its first
        // second or so well below it, which would skew the small rows.
        {
            let start = Instant::now();
            let mut acc = 0 as Word;
            while start.elapsed().as_secs_f64() < 2.0 {
                for k in 0..1000 as Word {
                    acc = acc
                        .wrapping_mul(6364136223846793005u64 as Word)
                        .wrapping_add(k);
                }
            }
            std::hint::black_box(acc);
        }

        let sizes: &[usize] = &[
            8, 16, 24, 32, 40, 48, 64, 80, 96, 128, 192, 256, 384, 512, 576, 640, 704, 768, 832,
            896, 1024, 1536, 2048, 3072, 4096, 6144, 8192, 16384,
        ];

        println!(
            "{:>8} {:>14} {:>14} {:>10} {:>14} {:>12}",
            "words", "fused(µs)", "mul_low(µs)", "single(µs)", "fused/mul_low", "fused/single"
        );
        println!("{}", "-".repeat(77));
        for &words in sizes {
            let m = (UBig::ONE << (words * WORD_BITS_USIZE)) - UBig::from(9u8);
            let ring = MontgomeryRepr::new(m.clone());
            let r = match ring.data() {
                MontgomeryReprData::Large(r) => r.clone(),
                _ => unreachable!(),
            };
            // A dense near-modulus product: a = m − 1, b = m − 2.
            let a = to_exact_words(&(&m - UBig::ONE), words);
            let b = to_exact_words(&(&m - UBig::from(2u8)), words);

            let mut allocation = MemoryAllocation::new(mul_memory_requirement_any_route(&r));
            let mut memory = allocation.memory();
            let mut fused = vec![0 as Word; 2 * words + 1];
            assert!(fill_mul_product(&mut fused, &a, &b, &mut memory));

            // Best of nine batches of a few tens of microseconds each.
            let iters = (4096 / words).max(5);
            let time = |op: &mut dyn FnMut()| -> f64 {
                let mut best = f64::MAX;
                for _ in 0..9 {
                    let start = Instant::now();
                    for _ in 0..iters {
                        op();
                    }
                    best = best.min(start.elapsed().as_secs_f64() / iters as f64);
                }
                best
            };
            let mut mul_low = fused.clone();
            let t_mul_low = time(&mut || {
                mul_low.copy_from_slice(&fused);
                redc_mul_low_in_place(&mut mul_low, &r, &mut memory);
            });

            let mut work = fused.clone();
            let t_fused = time(&mut || {
                work.copy_from_slice(&fused);
                redc_fused_in_place(&mut work, &r);
            });

            assert_eq!(&work[words..], &mul_low[words..], "paths disagree at {words} words");

            let mut single = fused.clone();
            let t_single = time(&mut || {
                single.copy_from_slice(&fused);
                redc_single_in_place(&mut single, &r);
            });
            assert_eq!(&work[words..], &single[words..], "single disagrees at {words} words");

            println!(
                "{words:>8} {:>14.1} {:>14.1} {:>10.2} {:>14.2} {:>12.2}",
                t_fused * 1e6,
                t_mul_low * 1e6,
                t_single * 1e6,
                t_fused / t_mul_low,
                t_fused / t_single,
            );
        }
    }

    /// Per-step cost and end-to-end time of Fermat-shaped modular exponentiations
    /// at the sizes where the reduction route meets the product ladder (issue
    /// #201): the bare operand product and square one Montgomery step pays, the
    /// reduction the ring's size dispatches, and `3^(m-1) mod m` over an
    /// all-ones-shaped exponent (the primality-prover hot path: a multiply at
    /// nearly every step, where a random prime's exponent has about half as
    /// many). Run with:
    ///   cargo bench -p dashu-int --features tuning --bench tuning -- modpow_breakdown
    ///
    /// Shares the `tuning` build's caveats with `crossover_redc_mul_low`: every
    /// dispatch reads its threshold from the environment, so absolute numbers
    /// are skewed (the end-to-end column least). Confirm decisions with the
    /// criterion `modular_pow` bench on release builds.
    #[allow(clippy::let_underscore_must_use)]
    fn modpow_breakdown() {
        // Warm the core to its sustained clock (see crossover_redc_mul_low).
        {
            let start = Instant::now();
            let mut acc = 0 as Word;
            while start.elapsed().as_secs_f64() < 2.0 {
                for k in 0..1000 as Word {
                    acc = acc
                        .wrapping_mul(6364136223846793005u64 as Word)
                        .wrapping_add(k);
                }
            }
            std::hint::black_box(acc);
        }

        let sizes: &[usize] = &[256, 384, 512, 544, 640, 768];

        println!(
            "{:>8} {:>12} {:>12} {:>12} {:>12} {:>12} {:>10}",
            "words", "mul(µs)", "sqr(µs)", "redc(µs)", "step(µs)", "powm(ms)", "powm/step"
        );
        println!("{}", "-".repeat(80));
        for &words in sizes {
            let m = (UBig::ONE << (words * WORD_BITS_USIZE)) - UBig::from(9u8);
            let ring = MontgomeryRepr::new(m.clone());
            let r = match ring.data() {
                MontgomeryReprData::Large(r) => r.clone(),
                _ => unreachable!(),
            };
            // Dense near-modulus operands: a = m − 1, b = m − 2.
            let a = to_exact_words(&(&m - UBig::ONE), words);
            let b = to_exact_words(&(&m - UBig::from(2u8)), words);

            let mut allocation = MemoryAllocation::new(mul_memory_requirement_any_route(&r));
            let mut memory = allocation.memory();

            // Best of nine batches of a few tens of microseconds each.
            let iters = (4096 / words).max(5);
            let time = |op: &mut dyn FnMut()| -> f64 {
                let mut best = f64::MAX;
                for _ in 0..9 {
                    let start = Instant::now();
                    for _ in 0..iters {
                        op();
                    }
                    best = best.min(start.elapsed().as_secs_f64() / iters as f64);
                }
                best
            };

            let mut prod = vec![0 as Word; 2 * words];
            let t_mul = time(&mut || {
                prod.fill(0);
                crate::mul::multiply(&mut prod, &a, &b, &mut memory);
            });
            let t_sqr = time(&mut || {
                prod.fill(0);
                crate::sqr::sqr(&mut prod, &a, &mut memory);
            });

            // A dense near-modulus product for the dispatched reduction route.
            let mut fused = vec![0 as Word; 2 * words + 1];
            assert!(fill_mul_product(&mut fused, &a, &b, &mut memory));
            let mut work = fused.clone();
            let t_redc = time(&mut || {
                work.copy_from_slice(&fused);
                redc_in_place(&mut work, &r, &mut memory);
            });

            // 3^(m-1) mod m. The exponent m − 1 of m = B^words − 9 is all ones
            // above its low four bits, so left-to-right square-and-multiply runs
            // a multiply at nearly every step.
            let exp = &m - UBig::ONE;
            let base = ring.reduce(UBig::from(3u8));
            let mut t_powm = f64::MAX;
            for _ in 0..3 {
                let start = Instant::now();
                std::hint::black_box(base.pow(&exp));
                t_powm = t_powm.min(start.elapsed().as_secs_f64());
            }

            // One squaring per exponent bit above the top, one multiply per set
            // bit below it: popcount(B^words − 10) = words·bits − 2.
            let bits = words * WORD_BITS_USIZE;
            let steps = (bits - 1) + (bits - 3);
            println!(
                "{words:>8} {:>12.1} {:>12.1} {:>12.1} {:>12.1} {:>12.1} {:>10.2}",
                t_mul * 1e6,
                t_sqr * 1e6,
                t_redc * 1e6,
                (t_mul + t_sqr + t_redc) * 1e6,
                t_powm * 1e3,
                t_powm * 1e6 / steps as f64,
            );
        }
    }

    pub(crate) fn run(name: &str) -> Result<(), String> {
        match name {
            "crossover_redc_mul_low" => crossover_redc_mul_low(),
            "modpow_breakdown" => modpow_breakdown(),
            _ => return Err(format!("{name} is unavailable on this target or feature set")),
        }
        Ok(())
    }
}
