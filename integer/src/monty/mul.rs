//! Montgomery multiplication and squaring.

use crate::{
    add,
    arch::word::Word,
    buffer::Buffer,
    cmp,
    error::panic_different_rings,
    helper_macros::{forward_modular_binop_to_assign, impl_modular_commutative_op_for_ref},
    high::{mul_low_into, mul_low_memory_exact},
    memory::{self, Memory, MemoryAllocation},
    mul,
    primitive::{double_word, extend_word, locate_top_word_plus_one, split_dword},
    sqr,
    Sign::Positive,
};
use alloc::alloc::Layout;
use core::ops::{Mul, MulAssign};
use num_modular::Reducer;
use static_assertions::const_assert;

use super::repr::{Montgomery, MontgomeryInner, MontgomeryLargeRepr, MontgomeryLargeVal};

/// Below this modulus size (in words) the fused per-limb REDC loop wins: it is a
/// tight in-cache sweep whose quadratic work is still cheaper than the two
/// full-size products the mul_low-based reduction pays for. At and above it, the
/// products dispatch to Karatsuba/Toom (and eventually the transform kernels)
/// and the quadratic loop loses: the reduction-only measurements put the
/// break-even at ~576 words and a 1.08× win at 640, growing to ~12× at 16 384
/// words (see `threshold_tests::crossover_redc_mul_low`).
const THRESHOLD_REDC_MUL_LOW_DEFAULT: usize = 640;

/// Smallest usable value of the mul_low-REDC threshold (used to clamp tuning).
const MIN_THRESHOLD_REDC_MUL_LOW: usize = 3;
const_assert!(THRESHOLD_REDC_MUL_LOW_DEFAULT >= MIN_THRESHOLD_REDC_MUL_LOW);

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
/// new handle without advancing the caller's, so phase 2's `p` lands right
/// after `q`, overlapping phase 1's dead scratch — the phases take the max of
/// their live sets, not the sum. Phase 1 holds the low-window multiplier `q`
/// (s words) alongside the low window's own budget; phase 2 holds `q` plus the
/// full `q·m` product `p` (2s words) plus that product's multiplication
/// scratch.
fn redc_mul_low_budget(s: usize) -> Layout {
    // Phase 2's `q·m` product runs the SS pipeline directly when the
    // modulus's spectra are pre-transformed (bypassing the transform tier),
    // so the direct SS budget must be covered on top of the generic one
    // (on targets whose tier is the FMA-NTT the prepared route runs there
    // and the generic tier budget already covers it).
    #[cfg_attr(
        any(
            force_bits = "16",
            target_pointer_width = "16",
            all(
                feature = "fma-ntt",
                any(
                    target_feature = "fma",
                    all(target_arch = "aarch64", target_feature = "neon")
                )
            )
        ),
        allow(unused_mut)
    )]
    let mut product_scratch = mul::memory_requirement_exact(2 * s, s);
    // (32-bit words keep the SS engine, where the mut is used)
    #[cfg(all(
        not(any(force_bits = "16", target_pointer_width = "16")),
        not(all(
            feature = "fma-ntt",
            any(
                target_feature = "fma",
                all(target_arch = "aarch64", target_feature = "neon")
            )
        ))
    ))]
    {
        product_scratch =
            memory::max_layout(product_scratch, crate::mul::ss::memory_requirement_exact(2 * s, s));
    }
    memory::max_layout(
        memory::add_layout(memory::array_layout::<Word>(s), mul_low_memory_exact(s, s, s)),
        memory::add_layout(memory::array_layout::<Word>(3 * s), product_scratch),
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
#[cfg(test)]
pub(crate) fn mul_memory_requirement_any_route(ring: &MontgomeryLargeRepr) -> Layout {
    let s = ring.modulus.len();
    memory::add_layout(
        memory::array_layout::<Word>(2 * s + 1),
        memory::max_layout(product_fill_budget(s), redc_mul_low_budget(s)),
    )
}

/// Montgomery reduction (REDC) of a `(2s+1)`-word buffer `t` in place, choosing
/// the variant by the modulus size: below [`threshold::redc_mul_low`] the fused
/// per-limb loop, at and above it the mul_low-based reduction.
pub(crate) fn redc_in_place(t: &mut [Word], ring: &MontgomeryLargeRepr, memory: &mut Memory) {
    if ring.modulus.len() >= threshold::redc_mul_low() {
        redc_mul_low_in_place(t, ring, memory);
    } else {
        redc_fused_in_place(t, ring);
    }
}

/// Montgomery reduction (REDC) of a `(2s+1)`-word buffer `t` in place.
///
/// Uses the double-word constant `n0_dword = -m^{-1} mod 2^(2*WORD_BITS)`: each iteration takes the
/// low double word `t[i..i+2]`, forms `q = t[i..i+2] * n0_dword mod 2^(2*WORD_BITS)`, and adds
/// `q * modulus` at position `i` via the fused multiply-subtract kernel — which clears two words at once. After
/// `s` words are cleared, `t[0..s]` is zero and the result — lying in `[0, 2m)` — occupies
/// `t[s..2s+1]`. (When `s` is odd the final lone word is handled with the single-word path.)
///
/// This variant is fastest on dense inputs below the mul_low-REDC threshold (see
/// [`threshold::redc_mul_low`]); its word work is quadratic in the modulus size.
pub(crate) fn redc_fused_in_place(t: &mut [Word], ring: &MontgomeryLargeRepr) {
    let s = ring.modulus.len();
    let n0_dword = ring.n0_dword;
    let n0 = ring.n0_word();
    let modulus = &ring.modulus;
    debug_assert_eq!(t.len(), 2 * s + 1);

    let mut i = 0;
    // Two words per iteration via the fused multiply-subtract kernel (clears words i and i+1).
    while i + 1 < s {
        let ti = double_word(t[i], t[i + 1]);
        let q = ti.wrapping_mul(n0_dword);
        let (q0, q1) = split_dword(q);
        let (carry_lo, carry_hi) =
            mul::add_mul_dword_same_len_in_place(&mut t[i..i + s], modulus, q0, q1);
        let overflow = add::add_dword_in_place(&mut t[i + s..], double_word(carry_lo, carry_hi));
        debug_assert!(!overflow);
        debug_assert_eq!(t[i], 0);
        debug_assert_eq!(t[i + 1], 0);
        i += 2;
    }
    // Handle the last word when the modulus has an odd word count.
    if i < s {
        let q = t[i].wrapping_mul(n0);
        let carry = mul::add_mul_word_same_len_in_place(&mut t[i..i + s], q, modulus);
        let overflow = add::add_word_in_place(&mut t[i + s..], carry);
        debug_assert!(!overflow);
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
/// columns) and the second product is a plain full multiplication, so both ride
/// the subquadratic multiplication dispatches — this variant wins where the
/// fused loop's quadratic word work dominates, i.e. for large moduli (see
/// [`threshold::redc_mul_low`]). In the transform band a ring built with
/// [`new_with_spectra`](crate::monty::MontgomeryRepr::new_with_spectra) carries its
/// fixed multipliers' spectra (the `prepared_*` fields), which replace their
/// per-call transforms.
pub(crate) fn redc_mul_low_in_place(
    t: &mut [Word],
    ring: &MontgomeryLargeRepr,
    memory: &mut Memory,
) {
    let s = ring.modulus.len();
    let modulus = &ring.modulus;
    debug_assert_eq!(t.len(), 2 * s + 1);

    // The carry of `T_lo + low_s(q·m) = j·B^s`: it is 1 exactly when `T_lo` is
    // nonzero (read before the buffer's low half stops being needed).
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
        // P = q·m in full, at the padded width the cached spectra are prepared
        // for; its high s words are high_s(P).
        let (p, mut sub) = sub.allocate_slice_fill::<Word>(2 * s, 0);
        match ring
            .prepared_modulus
            .as_ref()
            .map(|packed| packed.prepared())
        {
            Some(prepared) => {
                debug_assert_eq!(q.len(), prepared.a_len());
                let carry =
                    mul::ss::add_signed_mul_with_prepared(p, Positive, q, &prepared, &mut sub);
                debug_assert!(carry == 0);
            }
            None => mul::multiply(p, q, modulus, &mut sub),
        }

        // u = T_hi + high_s(P) + j, assembled in the output half of `t`. The
        // `j` is part of the value, not a carry into the top word: it enters at
        // the bottom of the (s-word) sum and propagates like any other carry.
        let overflow = add::add_in_place(&mut t[s..2 * s], &p[s..2 * s]);
        let carry = add::add_word_in_place(&mut t[s..2 * s], t_lo_nonzero as Word);
        t[2 * s] += overflow as Word + carry as Word;
        debug_assert!(t[2 * s] <= 1, "the reduced value must stay below 2·B^s");
    }
    // q == 0 happens exactly when T_lo == 0; then u = T_hi + 0 + 0 and the
    // output half already holds it.
}

/// Single-word Montgomery reduction (one word per iteration). Used for the exit path
/// ([`residue_normalized_large`]), where the input buffer is sparse (`[a, 0, …, 0]`) and this
/// variant measures noticeably faster than the double-word [`redc_in_place`].
pub(crate) fn redc_single_in_place(t: &mut [Word], ring: &MontgomeryLargeRepr) {
    let s = ring.modulus.len();
    let n0 = ring.n0_word();
    let modulus = &ring.modulus;
    debug_assert_eq!(t.len(), 2 * s + 1);

    for i in 0..s {
        let q = t[i].wrapping_mul(n0);
        let carry = mul::add_mul_word_same_len_in_place(&mut t[i..i + s], q, modulus);
        let overflow = add::add_word_in_place(&mut t[i + s..], carry);
        debug_assert!(!overflow);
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
        let borrow = add::sub_in_place(&mut t[s..2 * s + 1], modulus);
        debug_assert!(!borrow);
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
        let borrow = add::sub_in_place(&mut product[s..2 * s + 1], modulus);
        debug_assert!(!borrow);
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

    /// `subtract_in_place` on an explicit buffer, through each of its three outcomes — the
    /// difference goes negative and `m` is added, it stays below the modulus untouched, or it
    /// reaches the modulus and `m` is subtracted — and through a repeated subtraction. The
    /// modulus is dense, so the values in `[m, 2m)` have the carry word above the result set.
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
        let cases = vec![
            (UBig::ZERO, one.clone(), 1),          // 0 - 1
            (UBig::from(3u8), UBig::from(4u8), 1), // negative
            (UBig::from(5u8), UBig::from(5u8), 1), // zero, uncorrected
            (&m - &one, &m - 2u8, 1),              // 1, uncorrected
            (&m + 7u8, UBig::from(3u8), 1),        // above the modulus
            (&two_m - &one, &m - &one, 1),         // above the modulus, carry word set
            (m.clone(), UBig::ZERO, 1),            // m itself
            (&two_m - &one, UBig::ZERO, 1),        // the largest value, uncorrected
            (&m + 5u8, UBig::from(5u8), 1),        // down to zero from above
            (UBig::from(5u8), UBig::from(7u8), 2), // 5 - 14
            (&m + 10u8, UBig::from(7u8), 2),       // above, then below
            (&two_m - &one, &m - &one, 2),         // 1
            (UBig::ZERO, &m - &one, 2),            // 2
            (&m + &one, one, 2),                   // m - 1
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
            let expected_len = expected.as_words().len();
            expected_words[..expected_len].copy_from_slice(expected.as_words());
            assert_eq!(&product[s..2 * s], &expected_words[..], "value = {value:?}, sub = {sub:?}");
            assert_eq!(product[2 * s], 0, "value = {value:?}, sub = {sub:?}");
        }
    }

    /// An odd multi-word modulus with a nonzero top word: `2^(WORD_BITS * words) − 9`
    /// has exactly `words` words at every word width (top word `MAX`, low word odd).
    fn odd_modulus(words: usize) -> UBig {
        (UBig::ONE << (words * WORD_BITS_USIZE)) - UBig::from(9u8)
    }

    /// Build the ring with packed spectra and return its large representation.
    fn large_ring(m: &UBig) -> MontgomeryLargeRepr {
        let ring = MontgomeryRepr::new_with_spectra(m.clone());
        match ring.data() {
            MontgomeryReprData::Large(r) => r.clone(),
            _ => unreachable!("a multi-word modulus must select the large representation"),
        }
    }

    /// Differential: the mul_low-based REDC against the trusted fused loop on the same
    /// product buffer, across sizes around the dispatch boundaries of the two products
    /// it makes (the low-window sweep, Karatsuba/Toom and the transform kernels).
    #[test]
    #[cfg(not(all(
        feature = "fma-ntt",
        any(
            target_feature = "fma",
            all(target_arch = "aarch64", target_feature = "neon")
        )
    )))]
    fn test_redc_mul_low_matches_fused() {
        // `[a, b]` operand pairs: dense, unbalanced-shape and sparse-valued cases.
        let pairs_of = |m: &UBig, words: usize| {
            let pattern = to_exact_words(
                &(UBig::from_words(&pattern_words(words, 0x0123_4567_89ab_cdef)) % m),
                words,
            );
            let m1 = to_exact_words(&(m - UBig::ONE), words);
            let m2 = to_exact_words(&(m - UBig::from(2u8)), words);
            let small = to_exact_words(&UBig::from(123456789u32), words);
            alloc::vec::Vec::from([
                (m1.clone(), m2.clone()),           // dense, both near the modulus
                (pattern.clone(), m1.clone()),      // dense, arbitrary shape
                (pattern.clone(), pattern.clone()), // squaring shape
                (small.clone(), m2.clone()),        // sparse top half
                (m1, small),                        // sparse low half
            ])
        };

        for words in [3usize, 4, 5, 12, 40, 96, 130, 260, 1100] {
            let m = odd_modulus(words);
            let r = large_ring(&m);
            assert_eq!(r.modulus.len(), words);

            let mut allocation = MemoryAllocation::new(mul_memory_requirement_any_route(&r));
            let mut memory = allocation.memory();
            for (a, b) in pairs_of(&m, words) {
                let mut fused = alloc::vec![0 as Word; 2 * words + 1];
                assert!(fill_mul_product(&mut fused, &a, &b, &mut memory));
                let mut mul_low = fused.clone();
                redc_fused_in_place(&mut fused, &r);
                redc_mul_low_in_place(&mut mul_low, &r, &mut memory);
                assert_eq!(&fused[words..], &mul_low[words..], "{words}-word ring");

                // Both halves must land in `[0, 2m)`; canonicalize agrees.
                let fused_res = canonicalize(&mut fused, &r);
                let mul_low_res = canonicalize(&mut mul_low, &r);
                assert_eq!(fused_res, mul_low_res, "{words}-word ring canonicalized");
            }
        }

        // One shape in the transform band (the products dispatch to the FFT and
        // the ring carries cached spectra): mul_low against fused, and mul_low with
        // the ring's cached spectra against mul_low without them (per-call
        // transforms) — both fixed sides take both routes.
        let words = 4200;
        let m = odd_modulus(words);
        let r = large_ring(&m);
        let mut r_plain = r.clone();
        r_plain.prepared_neg_mod_inv = None;
        r_plain.prepared_modulus = None;
        let mut allocation = MemoryAllocation::new(mul_memory_requirement_any_route(&r));
        let mut memory = allocation.memory();
        let pairs = pairs_of(&m, words);
        for (a, b) in [&pairs[0], &pairs[1]] {
            let mut fused = alloc::vec![0 as Word; 2 * words + 1];
            assert!(fill_mul_product(&mut fused, a, b, &mut memory));
            let mut mul_low = fused.clone();
            let mut mul_low_plain = fused.clone();
            redc_fused_in_place(&mut fused, &r);
            redc_mul_low_in_place(&mut mul_low, &r, &mut memory);
            redc_mul_low_in_place(&mut mul_low_plain, &r_plain, &mut memory);
            assert_eq!(&fused[words..], &mul_low[words..], "{words}-word ring");
            assert_eq!(
                &mul_low[words..],
                &mul_low_plain[words..],
                "{words}-word ring, spectra stripped"
            );
        }
    }

    /// The ring caches its two fixed multipliers' spectra exactly when it was
    /// constructed with
    /// [`new_with_spectra`](crate::monty::MontgomeryRepr::new_with_spectra) **and** the mul_low REDC's
    /// products dispatch to the transform kernels; plain rings never carry them.
    #[test]
    #[cfg(not(all(
        feature = "fma-ntt",
        any(
            target_feature = "fma",
            all(target_arch = "aarch64", target_feature = "neon")
        )
    )))]
    fn test_prepared_spectra_engagement() {
        let fft_threshold = crate::mul::threshold::ss();
        let mut words_list = alloc::vec![3usize, 40, 400, 4200];
        // The pack gate is strict (the dispatcher's cut): the boundary itself must
        // not pack, one word above it must.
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
                    assert!(!packed(plain), "{words}-word ring without the request");
                    assert_eq!(packed(requested), words > fft_threshold, "{words}-word ring");
                }
                _ => unreachable!("a multi-word modulus must select the large representation"),
            }
        }
    }

    /// Dense products whose low half is exactly zero (`T_lo == 0`, `T_hi != 0`): the
    /// reduction must still take the `j = [T_lo != 0]` carry without reading the low
    /// half back — with `a = b = B^(s/2)` the product is exactly `B^s` and the reduced
    /// value is `B^(s/2)`.
    #[test]
    fn test_redc_mul_low_zero_low_half() {
        for words in [4usize, 12, 40, 130] {
            let m = odd_modulus(words);
            let r = large_ring(&m);
            let mut allocation = MemoryAllocation::new(mul_memory_requirement_any_route(&r));
            let mut memory = allocation.memory();

            let half = words / 2;
            let a = to_exact_words(&(UBig::ONE << (half * WORD_BITS_USIZE)), words);
            for b in [
                a.clone(),
                to_exact_words(&(UBig::ONE << (half * WORD_BITS_USIZE)), words),
            ] {
                let mut fused = alloc::vec![0 as Word; 2 * words + 1];
                assert!(fill_mul_product(&mut fused, &a, &b, &mut memory));
                assert!(fused[..words].iter().all(|&w| w == 0), "the low half must be zero");
                assert!(fused[words] == 1, "the high half must be exactly B^(s/2)");
                let mut mullo = fused.clone();
                redc_fused_in_place(&mut fused, &r);
                redc_mul_low_in_place(&mut mullo, &r, &mut memory);
                assert_eq!(&fused[words..], &mullo[words..], "{words}-word ring");
                // REDC(B^s) = B^(s/2) mod m, and B^(s/2) < m, so no correction applies.
                // REDC(B^s) = B^s·B^{-s} = 1 (and 1 < m, so no correction applies).
                assert_eq!(
                    &mullo[words..2 * words],
                    &to_exact_words(&UBig::ONE, words)[..],
                    "{words}-word ring, reduced value"
                );
            }
        }
    }

    /// The mul_low variant also serves the sparse exit path (`residue_normalized_large`):
    /// against the single-word fused REDC on `[a, 0, …, 0]` buffers.
    #[test]
    fn test_redc_mul_low_sparse_matches_single() {
        for words in [3usize, 4, 12, 130] {
            let m = odd_modulus(words);
            let r = large_ring(&m);
            let mut allocation = MemoryAllocation::new(mul_memory_requirement_any_route(&r));
            let mut memory = allocation.memory();

            let values = [
                UBig::ZERO,
                UBig::ONE,
                UBig::from(123456789u32),
                &m - UBig::ONE,
                UBig::from_words(&pattern_words(words, 0xfedc_ba98_7654_3211)) % &m,
            ];
            for value in values {
                let mut single = alloc::vec![0 as Word; 2 * words + 1];
                single[..words].copy_from_slice(&to_exact_words(&value, words));
                let mut mul_low = single.clone();
                redc_single_in_place(&mut single, &r);
                redc_mul_low_in_place(&mut mul_low, &r, &mut memory);
                let single_res = canonicalize(&mut single, &r);
                let mul_low_res = canonicalize(&mut mul_low, &r);
                assert_eq!(single_res, mul_low_res, "{words}-word ring, value {value:?}");
                // The reduced value is `value·B^{-s} mod m`: it must satisfy the
                // defining congruence `result·B^s ≡ value (mod m)`.
                let res = UBig::from_words(mul_low_res);
                let b_s = UBig::ONE << (words * WORD_BITS_USIZE);
                assert_eq!(&res * &b_s % &m, &value % &m, "{words}-word ring, value {value:?}");
            }
        }
    }

    /// The full-width Montgomery constant satisfies `m·c ≡ −1 (mod 2^(WORD_BITS * s))`
    /// (the construction asserts this on every ring in debug builds; here it is explicit
    /// over a spread of sizes, exercising every rung of the Hensel doubling).
    #[test]
    fn test_neg_mod_inv_ladder() {
        for words in [3usize, 4, 5, 12, 130] {
            let m = odd_modulus(words);
            let r = large_ring(&m);
            assert_eq!(r.neg_mod_inv.len(), words);
            let b_s = UBig::ONE << (words * WORD_BITS_USIZE);
            let c = UBig::from_words(&r.neg_mod_inv);
            assert_eq!((&m * &c + UBig::ONE) % &b_s, UBig::ZERO, "{words}-word modulus");
            assert_eq!(c.as_words()[0] & 1, 1, "the constant must be odd");
        }
    }
}

#[cfg(all(test, feature = "std"))]
mod threshold_tests {
    use super::{
        fill_mul_product, mul_memory_requirement_any_route, redc_fused_in_place,
        redc_mul_low_in_place,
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

    /// Compare the fused per-limb REDC loop against the mul_low-based reduction at various
    /// modulus sizes to find [`super::THRESHOLD_REDC_MUL_LOW_DEFAULT`]. Run with:
    ///   cargo test -p dashu-int --release --features tuning \
    ///     monty::mul::threshold_tests::crossover_redc_mul_low -- --nocapture --ignored
    #[test]
    #[ignore]
    fn crossover_redc_mul_low() {
        let sizes: &[usize] = &[
            96, 128, 192, 256, 384, 512, 576, 640, 704, 768, 1024, 1536, 2048, 3072, 4096, 6144,
            8192, 16384,
        ];

        println!("{:>8} {:>14} {:>14} {:>10}", "words", "fused(µs)", "mul_low(µs)", "ratio");
        println!("{}", "-".repeat(50));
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

            const ITERS: usize = 5;
            let mut mul_low = fused.clone();
            let start = Instant::now();
            for _ in 0..ITERS {
                mul_low.copy_from_slice(&fused);
                redc_mul_low_in_place(&mut mul_low, &r, &mut memory);
            }
            let t_mul_low = start.elapsed().as_secs_f64() / ITERS as f64;

            let mut work = fused.clone();
            let start = Instant::now();
            for _ in 0..ITERS {
                work.copy_from_slice(&fused);
                redc_fused_in_place(&mut work, &r);
            }
            let t_fused = start.elapsed().as_secs_f64() / ITERS as f64;

            assert_eq!(&work[words..], &mul_low[words..], "paths disagree at {words} words");
            println!(
                "{words:>8} {:>14.1} {:>14.1} {:>10.2}",
                t_fused * 1e6,
                t_mul_low * 1e6,
                t_fused / t_mul_low,
            );
        }
    }
}
