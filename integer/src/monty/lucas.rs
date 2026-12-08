//! Lucas sequences in Montgomery form.

use crate::ubig::UBig;

use super::repr::{Montgomery, MontgomeryRepr, MontgomeryReprData};

impl MontgomeryRepr {
    /// `(U_k, V_k, Q^k)` of the [Lucas sequence] with parameters `P` and `Q` modulo the ring's
    /// modulus, in Montgomery form.
    ///
    /// The sequences are defined by `U_0 = 0`, `U_1 = 1`, `V_0 = 2`, `V_1 = P` and the
    /// recurrence `X_{k+1} = P·X_k − Q·X_{k−1}`. The third component is the power `Q^k`, which
    /// recurrences continuing from the result consume alongside the terms.
    ///
    /// When the discriminant `D = P² − 4Q` is invertible modulo the modulus, the terms are
    /// computed by a V-chain over consecutive `V`-terms (`V_{2j} = V_j² − 2Q^j`,
    /// `V_{2j+1} = V_j·V_{j+1} − P·Q^j`), reusing a single scratch allocation across the whole
    /// loop and multiplying by the plain integer parameters `P` and `Q` directly, then recovering
    /// `U_k = (2·V_{k+1} − P·V_k) / D`. When `D` shares a factor with the modulus, the `(U, V)`
    /// ladder is run instead.
    ///
    /// A strong Lucas probable-prime test always takes the V-chain: its discriminant is chosen
    /// with Jacobi symbol `(D/n) = −1`, which makes `D` a unit modulo `n`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(1_000_000_007u32));
    ///
    /// // The Fibonacci numbers are U_k(P = 1, Q = -1), the Lucas numbers are V_k.
    /// let (u, v, qk) = ring.lucas_uv(1, -1, &UBig::from(100u8));
    /// assert_eq!(u.residue(), UBig::from(687_995_182u32));
    /// assert_eq!(v.residue(), UBig::from(876_413_006u32));
    /// assert_eq!(qk.residue(), UBig::ONE); // (-1)^100
    /// ```
    ///
    /// [Lucas sequence]: https://en.wikipedia.org/wiki/Lucas_sequence
    pub fn lucas_uv(
        &self,
        p: i32,
        q: i32,
        k: &UBig,
    ) -> (Montgomery<'_>, Montgomery<'_>, Montgomery<'_>) {
        match self.data() {
            MontgomeryReprData::Single(r) => {
                let (u, v, qk) = single::lucas_uv(r, p, q, k);
                (
                    Montgomery::from_single(u, r),
                    Montgomery::from_single(v, r),
                    Montgomery::from_single(qk, r),
                )
            }
            MontgomeryReprData::Double(r) => {
                let (u, v, qk) = double::lucas_uv(r, p, q, k);
                (
                    Montgomery::from_double(u, r),
                    Montgomery::from_double(v, r),
                    Montgomery::from_double(qk, r),
                )
            }
            MontgomeryReprData::Large(r) => {
                let (u, v, qk) = large::lucas_uv(r, p, q, k);
                (
                    Montgomery::from_large(u, r),
                    Montgomery::from_large(v, r),
                    Montgomery::from_large(qk, r),
                )
            }
        }
    }
}

/// Discriminant `D = P² − 4Q` (exact in `i64`: `|P| ≤ 2^31` implies `P² + 4|Q| ≤ 2^62 + 2^33 < 2^63`).
#[inline]
const fn discriminant(p: i32, q: i32) -> i64 {
    let p = p as i64;
    let q = q as i64;
    p * p - 4 * q
}

/// Initial term `V_2 = P² − 2Q` (exact in `i64`).
#[inline]
const fn initial_v2(p: i32, q: i32) -> i64 {
    let p = p as i64;
    let q = q as i64;
    p * p - 2 * q
}

macro_rules! impl_monty_lucas_for_primitive {
    ($ns:ident, $ring:ident, $raw:ty, $bits:expr, $wide:ty) => {
        mod $ns {
            use super::super::repr::$ring;
            use super::{discriminant, initial_v2};
            use crate::ubig::UBig;
            use dashu_base::BitTest;
            use num_modular::Reducer;

            #[inline]
            #[allow(clippy::unnecessary_cast)]
            fn transform_i64(ring: &$ring, x: i64) -> $raw {
                let m = ring.0.modulus();
                let r = (x.unsigned_abs() as $wide % m as $wide) as $raw;
                let t = ring.0.transform(r);
                if x < 0 {
                    ring.0.neg(t)
                } else {
                    t
                }
            }

            #[inline]
            fn halve(ring: &$ring, x: $raw) -> $raw {
                if x & 1 == 0 {
                    x >> 1
                } else {
                    let (sum, carry) = x.overflowing_add(ring.0.modulus());
                    (sum >> 1) | ((carry as $raw) << ($bits - 1))
                }
            }

            #[inline]
            fn mul_i32(ring: &$ring, x: $raw, c: i32, c_raw: $raw) -> $raw {
                match c {
                    0 => 0,
                    1 => x,
                    -1 => ring.0.neg(x),
                    2 => ring.0.dbl(x),
                    -2 => ring.0.neg(ring.0.dbl(x)),
                    _ => ring.0.mul(&x, &c_raw),
                }
            }

            pub(super) fn lucas_uv(ring: &$ring, p: i32, q: i32, k: &UBig) -> ($raw, $raw, $raw) {
                if k.is_zero() {
                    return (0, transform_i64(ring, 2), ring.0.transform(1));
                }
                if k.is_one() {
                    return (
                        ring.0.transform(1),
                        transform_i64(ring, p as i64),
                        transform_i64(ring, q as i64),
                    );
                }

                let d_raw = transform_i64(ring, discriminant(p, q));
                match ring.0.inv(d_raw) {
                    Some(d_inv) => lucas_v_chain(ring, p, q, d_inv, k),
                    None => lucas_ladder(ring, p, q, d_raw, k),
                }
            }

            pub(super) fn lucas_v_chain(
                ring: &$ring,
                p: i32,
                q: i32,
                d_inv: $raw,
                k: &UBig,
            ) -> ($raw, $raw, $raw) {
                let one = ring.0.transform(1);
                let neg_one = ring.0.neg(one);
                let p_raw = transform_i64(ring, p as i64);
                let q_raw = transform_i64(ring, q as i64);

                let mut v = p_raw;
                let mut w = transform_i64(ring, initial_v2(p, q));
                let mut qk = q_raw;

                for i in (0..k.bit_len() - 1).rev() {
                    let pq = mul_i32(ring, qk, p, p_raw);
                    let x = ring.0.sub(&ring.0.mul(&v, &w), &pq);

                    if k.bit(i) {
                        let q_next = mul_i32(ring, qk, q, q_raw);
                        w = ring.0.sub(&ring.0.sqr(w), &ring.0.dbl(q_next));
                        qk = match q {
                            0 => 0,
                            1 => one,
                            -1 => neg_one,
                            _ => mul_i32(ring, ring.0.sqr(qk), q, q_raw),
                        };
                        v = x;
                    } else {
                        v = ring.0.sub(&ring.0.sqr(v), &ring.0.dbl(qk));
                        qk = match q {
                            0 => 0,
                            1 | -1 => one,
                            _ => ring.0.sqr(qk),
                        };
                        w = x;
                    }
                }

                let pv = mul_i32(ring, v, p, p_raw);
                let u = ring.0.mul(&ring.0.sub(&ring.0.dbl(w), &pv), &d_inv);
                (u, v, qk)
            }

            pub(super) fn lucas_ladder(
                ring: &$ring,
                p: i32,
                q: i32,
                d_raw: $raw,
                k: &UBig,
            ) -> ($raw, $raw, $raw) {
                let one = ring.0.transform(1);
                let neg_one = ring.0.neg(one);
                let p_raw = transform_i64(ring, p as i64);
                let q_raw = transform_i64(ring, q as i64);

                let (mut u, mut v, mut qk) = (one, p_raw, q_raw);

                for i in (0..k.bit_len() - 1).rev() {
                    let u2 = ring.0.mul(&u, &v);
                    let v2 = ring.0.sub(&ring.0.sqr(v), &ring.0.dbl(qk));
                    u = u2;
                    v = v2;

                    if k.bit(i) {
                        let pu = mul_i32(ring, u, p, p_raw);
                        let pv = mul_i32(ring, v, p, p_raw);
                        let du = ring.0.mul(&d_raw, &u);
                        u = halve(ring, ring.0.add(&pu, &v));
                        v = halve(ring, ring.0.add(&du, &pv));
                        qk = match q {
                            0 => 0,
                            1 => one,
                            -1 => neg_one,
                            _ => mul_i32(ring, ring.0.sqr(qk), q, q_raw),
                        };
                    } else {
                        qk = match q {
                            0 => 0,
                            1 | -1 => one,
                            _ => ring.0.sqr(qk),
                        };
                    }
                }

                (u, v, qk)
            }
        }
    };
}

impl_monty_lucas_for_primitive!(
    single,
    MontgomerySingleRepr,
    crate::arch::word::Word,
    crate::primitive::WORD_BITS,
    u64
);
impl_monty_lucas_for_primitive!(
    double,
    MontgomeryDoubleRepr,
    crate::arch::word::DoubleWord,
    crate::primitive::DWORD_BITS,
    u128
);

mod large {
    use alloc::{boxed::Box, vec};
    use core::{convert::TryInto, mem};

    use dashu_base::BitTest;

    use super::super::add::{
        add_slice_in_place_large, dbl_slice_in_place_large, negate_slice_in_place_large,
        sub_slice_in_place_large,
    };
    use super::super::mul::{
        mul_memory_requirement, mul_normalized_large, mul_sub_normalized_large,
        residue_normalized_large, sqr_normalized_large, sqr_sub_normalized_large,
    };
    use super::super::repr::{MontgomeryLargeRepr, MontgomeryLargeVal};
    use super::{discriminant, initial_v2};
    use crate::{
        add,
        arch::word::{DoubleWord, Word},
        buffer::Buffer,
        div, gcd,
        math::FastDivideNormalized2,
        memory::{self, Memory, MemoryAllocation},
        mul,
        primitive::{lowest_dword, split_dword, WORD_BITS},
        repr::Repr,
        shift,
        ubig::UBig,
        Sign,
    };

    #[inline]
    fn try_into_word<T: TryInto<Word>>(x: T) -> Option<Word> {
        x.try_into().ok()
    }

    #[inline]
    fn try_into_dword<T: TryInto<DoubleWord>>(x: T) -> Option<DoubleWord> {
        x.try_into().ok()
    }

    #[inline]
    fn needs_norm(c: i32) -> bool {
        let abs = c.unsigned_abs();
        abs >= 5 && try_into_word(abs).is_some()
    }

    #[inline]
    fn to_val(words: &[Word]) -> MontgomeryLargeVal {
        MontgomeryLargeVal(Box::from(words))
    }

    /// `x = x / 2 (mod m)` for an odd modulus `m`, in place.
    pub(super) fn halve_slice_large(ring: &MontgomeryLargeRepr, x: &mut [Word]) {
        let carry = if x[0] & 1 != 0 {
            if add::add_same_len_in_place(x, &ring.modulus) {
                1 << (WORD_BITS - 1)
            } else {
                0
            }
        } else {
            0
        };
        let rem = shift::shr_in_place_with_carry(x, 1, carry);
        debug_assert_eq!(rem, 0);
    }

    /// `dst = (w * dst) mod m` where `dst < m`, `w >= 1`, and `norm_m = m << norm_shift` is
    /// normalized with `fast_div`.
    pub(super) fn mul_word_mod_large(
        dst: &mut [Word],
        w: Word,
        norm_m: &[Word],
        norm_shift: u32,
        fast_div: FastDivideNormalized2,
    ) {
        let carry = mul::mul_word_in_place(dst, w);
        let shl_carry = shift::shl_in_place(dst, norm_shift);
        debug_assert!(norm_shift == 0 || (carry >> (WORD_BITS - norm_shift)) == 0);
        let top = (carry << norm_shift) | shl_carry;
        div::div_rem_highest_word(top, dst, norm_m, fast_div);
        let rem = shift::shr_in_place(dst, norm_shift);
        debug_assert_eq!(rem, 0);
    }

    /// `dst = (c * src) mod m` in Montgomery form (`src` and `dst` are distinct `s`-word slices),
    /// for a `c` whose magnitude `w` fits in a `Word`.
    fn mul_small_word_into_large(
        ring: &MontgomeryLargeRepr,
        dst: &mut [Word],
        src: &[Word],
        c: i32,
        w: Word,
        norm: Option<(&[Word], u32, FastDivideNormalized2)>,
    ) {
        match w {
            0 => {
                dst.fill(0);
                return;
            }
            1 => dst.copy_from_slice(src),
            2 => {
                dst.copy_from_slice(src);
                dbl_slice_in_place_large(ring, dst);
            }
            3 => {
                dst.copy_from_slice(src);
                dbl_slice_in_place_large(ring, dst);
                add_slice_in_place_large(ring, dst, src);
            }
            4 => {
                dst.copy_from_slice(src);
                dbl_slice_in_place_large(ring, dst);
                dbl_slice_in_place_large(ring, dst);
            }
            _ => {
                let (norm_m, norm_shift, fast_div) =
                    norm.expect("modulus normalized when |c| >= 5 fits in a word");
                dst.copy_from_slice(src);
                mul_word_mod_large(dst, w, norm_m, norm_shift, fast_div);
            }
        }
        if c < 0 {
            negate_slice_in_place_large(ring, dst);
        }
    }

    /// `dst = (c * src) mod m` in Montgomery form (`src` and `dst` are distinct `s`-word slices).
    fn mul_i32_into_large(
        ring: &MontgomeryLargeRepr,
        dst: &mut [Word],
        src: &[Word],
        c: i32,
        c_monty: &[Word],
        norm: Option<(&[Word], u32, FastDivideNormalized2)>,
        memory: &mut Memory,
    ) {
        if let Some(w) = try_into_word(c.unsigned_abs()) {
            mul_small_word_into_large(ring, dst, src, c, w, norm);
        } else {
            // Only reachable on 16-bit word targets when |c| > u16::MAX.
            let prod = mul_normalized_large(ring, src, c_monty, memory);
            dst.copy_from_slice(prod);
        }
    }

    /// Update `qk = Q * qk²` (the odd-bit step for `Q^j → Q^{2j+1}`).
    #[allow(clippy::too_many_arguments)]
    fn update_qk_odd(
        ring: &MontgomeryLargeRepr,
        qk: &mut [Word],
        q: i32,
        q_monty: &[Word],
        neg_one: &[Word],
        norm: Option<(&[Word], u32, FastDivideNormalized2)>,
        memory: &mut Memory,
    ) {
        match q {
            0 | 1 => {}
            -1 => qk.copy_from_slice(neg_one),
            _ => {
                if let Some(qw) = try_into_word(q.unsigned_abs()) {
                    let prod = sqr_normalized_large(ring, qk, memory);
                    mul_small_word_into_large(ring, qk, prod, q, qw, norm);
                } else {
                    let prod = sqr_normalized_large(ring, qk, memory);
                    qk.copy_from_slice(prod);
                    let prod2 = mul_normalized_large(ring, qk, q_monty, memory);
                    qk.copy_from_slice(prod2);
                }
            }
        }
    }

    /// Update `qk = qk²` (the even-bit step for `Q^j → Q^{2j}`).
    #[inline]
    fn update_qk_even(
        ring: &MontgomeryLargeRepr,
        qk: &mut [Word],
        q: i32,
        one: &[Word],
        memory: &mut Memory,
    ) {
        match q {
            0 | 1 => {}
            -1 => qk.copy_from_slice(one),
            _ => qk.copy_from_slice(sqr_normalized_large(ring, qk, memory)),
        }
    }

    /// Write the Montgomery form of `x` into `dst` (an `s`-word slice).
    fn reduce_i64_into_large(
        ring: &MontgomeryLargeRepr,
        x: i64,
        one: &[Word],
        neg_one: &[Word],
        dst: &mut [Word],
        memory: &mut Memory,
    ) {
        let abs = x.unsigned_abs();
        if abs == 0 {
            dst.fill(0);
            return;
        }
        if abs == 1 {
            dst.copy_from_slice(if x < 0 { neg_one } else { one });
            return;
        }
        dst.fill(0);
        if let Some(w) = try_into_word(abs) {
            dst[0] = w;
        } else if let Some(dw) = try_into_dword(abs) {
            let (lo, hi) = split_dword(dw);
            dst[0] = lo;
            dst[1] = hi;
        } else {
            // Only reachable on 16-bit word targets when |x| > u32::MAX (which may exceed m).
            let modulus = UBig(Repr::from_buffer(Buffer::from(&ring.modulus[..])));
            let rem = UBig::from(abs) % modulus;
            let words = rem.as_words();
            dst[..words.len()].copy_from_slice(words);
        }
        let monty = mul_normalized_large(ring, dst, &ring.r2_mod_m, memory);
        dst.copy_from_slice(monty);
        if x < 0 {
            negate_slice_in_place_large(ring, dst);
        }
    }

    /// Compute `d^{-1} mod m` in Montgomery form directly from the plain integer `d`, writing it
    /// into `out` and returning `true` when `gcd(d, m) == 1`. `bezout` is an `s`-word scratch
    /// buffer distinct from `out`.
    pub(super) fn inv_i64_large(
        ring: &MontgomeryLargeRepr,
        d: i64,
        out: &mut [Word],
        bezout: &mut [Word],
        memory: &mut Memory,
    ) -> bool {
        if d == 0 {
            return false;
        }
        let s = ring.modulus.len();
        bezout.copy_from_slice(&ring.modulus);

        let d_abs = d.unsigned_abs();
        let b_sign = if let Some(w) = try_into_word(d_abs) {
            let (g, _, sign) = gcd::gcd_ext_word(bezout, w);
            if g != 1 {
                return false;
            }
            sign
        } else if let Some(dw) = try_into_dword(d_abs) {
            let (g, _, sign) = gcd::gcd_ext_dword(bezout, dw);
            if g != 1 {
                return false;
            }
            sign
        } else {
            // Only reachable on 16-bit word targets when |d| > u32::MAX.
            let modulus = UBig(Repr::from_buffer(Buffer::from(&ring.modulus[..])));
            let rem = UBig::from(d_abs) % modulus;
            let mut rem_buf = Buffer::from(rem.as_words());
            match rem_buf.len() {
                0 => return false,
                1 => {
                    let (g, _, sign) = gcd::gcd_ext_word(bezout, rem_buf[0]);
                    if g != 1 {
                        return false;
                    }
                    sign
                }
                2 => {
                    let (g, _, sign) = gcd::gcd_ext_dword(bezout, lowest_dword(&rem_buf));
                    if g != 1 {
                        return false;
                    }
                    sign
                }
                raw_len => {
                    let mut gcd_alloc =
                        MemoryAllocation::new(gcd::memory_requirement_ext_exact(s, raw_len));
                    let (g_len, b_len, sign) = gcd::gcd_ext_in_place(
                        bezout,
                        &mut rem_buf[..raw_len],
                        &mut gcd_alloc.memory(),
                    );
                    if g_len != 1 || rem_buf[0] != 1 {
                        return false;
                    }
                    bezout[b_len..].fill(0);
                    sign
                }
            }
        };

        out.copy_from_slice(mul_normalized_large(ring, bezout, &ring.r2_mod_m, memory));
        if (b_sign == Sign::Negative) ^ (d < 0) {
            negate_slice_in_place_large(ring, out);
        }
        true
    }

    pub(super) fn lucas_uv(
        ring: &MontgomeryLargeRepr,
        p: i32,
        q: i32,
        k: &UBig,
    ) -> (MontgomeryLargeVal, MontgomeryLargeVal, MontgomeryLargeVal) {
        let s = ring.modulus.len();

        if k.is_zero() {
            let mut allocation = MemoryAllocation::new(mul_memory_requirement(ring));
            let mut memory = allocation.memory();
            let one = residue_normalized_large(ring, &ring.r2_mod_m, &mut memory);
            let zero = vec![0 as Word; s].into_boxed_slice();
            let mut two: Box<[Word]> = Box::from(one);
            dbl_slice_in_place_large(ring, &mut two);
            return (MontgomeryLargeVal(zero), MontgomeryLargeVal(two), to_val(one));
        }

        if k.is_one() {
            let layout = memory::add_layout(
                memory::array_layout::<Word>(4 * s),
                mul_memory_requirement(ring),
            );
            let mut allocation = MemoryAllocation::new(layout);
            let mut memory = allocation.memory();
            let (slots, mut memory) = memory.allocate_slice_fill::<Word>(4 * s, 0);
            let (one, rest) = slots.split_at_mut(s);
            let (neg_one, rest) = rest.split_at_mut(s);
            let (v, qk) = rest.split_at_mut(s);
            one.copy_from_slice(residue_normalized_large(ring, &ring.r2_mod_m, &mut memory));
            neg_one.copy_from_slice(one);
            negate_slice_in_place_large(ring, neg_one);
            reduce_i64_into_large(ring, p as i64, one, neg_one, v, &mut memory);
            reduce_i64_into_large(ring, q as i64, one, neg_one, qk, &mut memory);
            return (to_val(one), to_val(v), to_val(qk));
        }

        let need_norm = needs_norm(p) || needs_norm(q);
        let need_p_monty = try_into_word(p.unsigned_abs()).is_none();
        let need_q_monty = try_into_word(q.unsigned_abs()).is_none();
        let num_slots =
            8 + usize::from(need_norm) + usize::from(need_p_monty) + usize::from(need_q_monty);

        let layout = memory::add_layout(
            memory::array_layout::<Word>(num_slots * s),
            mul_memory_requirement(ring),
        );
        let mut allocation = MemoryAllocation::new(layout);
        let mut memory = allocation.memory();
        let (slots, mut memory) = memory.allocate_slice_fill::<Word>(num_slots * s, 0);

        let (one, rest) = slots.split_at_mut(s);
        let (neg_one, rest) = rest.split_at_mut(s);
        let (v, rest) = rest.split_at_mut(s);
        let (w, rest) = rest.split_at_mut(s);
        let (qk, rest) = rest.split_at_mut(s);
        let (t, rest) = rest.split_at_mut(s);
        let (x, rest) = rest.split_at_mut(s);
        let (aux, rest) = rest.split_at_mut(s);
        let (norm, rest) = if need_norm {
            let (norm_m, rest) = rest.split_at_mut(s);
            norm_m.copy_from_slice(&ring.modulus);
            let (norm_shift, fast_div) = div::normalize(norm_m);
            (Some((&*norm_m, norm_shift, fast_div)), rest)
        } else {
            (None, rest)
        };
        let (p_monty_slot, rest) = rest.split_at_mut(if need_p_monty { s } else { 0 });
        let q_monty_slot = rest;

        one.copy_from_slice(residue_normalized_large(ring, &ring.r2_mod_m, &mut memory));
        neg_one.copy_from_slice(one);
        negate_slice_in_place_large(ring, neg_one);

        if need_p_monty {
            reduce_i64_into_large(ring, p as i64, one, neg_one, p_monty_slot, &mut memory);
        }
        if need_q_monty {
            reduce_i64_into_large(ring, q as i64, one, neg_one, q_monty_slot, &mut memory);
        }
        let p_monty: &[Word] = p_monty_slot;
        let q_monty: &[Word] = q_monty_slot;

        let d = discriminant(p, q);
        if inv_i64_large(ring, d, aux, t, &mut memory) {
            lucas_v_chain(
                ring,
                p,
                q,
                k,
                one,
                neg_one,
                v,
                w,
                qk,
                t,
                x,
                aux,
                p_monty,
                q_monty,
                norm,
                &mut memory,
            )
        } else {
            reduce_i64_into_large(ring, d, one, neg_one, aux, &mut memory);
            lucas_ladder(
                ring,
                p,
                q,
                k,
                one,
                neg_one,
                w,
                v,
                qk,
                t,
                x,
                aux,
                p_monty,
                q_monty,
                norm,
                &mut memory,
            )
        }
    }

    /// V-chain over `(V_j, V_{j+1}, Q^j)` with `U_k = (2·V_{k+1} − P·V_k) · D^{-1}`.
    /// `d_inv` holds `D^{-1}` in Montgomery form, and `k >= 2`.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn lucas_v_chain<'a>(
        ring: &MontgomeryLargeRepr,
        p: i32,
        q: i32,
        k: &UBig,
        one: &[Word],
        neg_one: &[Word],
        mut v: &'a mut [Word],
        mut w: &'a mut [Word],
        qk: &mut [Word],
        t: &mut [Word],
        mut x: &'a mut [Word],
        d_inv: &[Word],
        p_monty: &[Word],
        q_monty: &[Word],
        norm: Option<(&[Word], u32, FastDivideNormalized2)>,
        memory: &mut Memory,
    ) -> (MontgomeryLargeVal, MontgomeryLargeVal, MontgomeryLargeVal) {
        // Start at j = 1: (V_1, V_2, Q^1) = (P, P² − 2Q, Q).
        reduce_i64_into_large(ring, p as i64, one, neg_one, v, memory);
        reduce_i64_into_large(ring, initial_v2(p, q), one, neg_one, w, memory);
        reduce_i64_into_large(ring, q as i64, one, neg_one, qk, memory);

        for i in (0..k.bit_len() - 1).rev() {
            // x = V_{2j+1} = V_j·V_{j+1} − P·Q^j
            match p {
                0 => x.copy_from_slice(mul_normalized_large(ring, v, w, memory)),
                1 => x.copy_from_slice(mul_sub_normalized_large(ring, v, w, qk, 1, memory)),
                -1 => {
                    x.copy_from_slice(mul_normalized_large(ring, v, w, memory));
                    add_slice_in_place_large(ring, x, qk);
                }
                2 => x.copy_from_slice(mul_sub_normalized_large(ring, v, w, qk, 2, memory)),
                _ => {
                    mul_i32_into_large(ring, t, qk, p, p_monty, norm, memory);
                    x.copy_from_slice(mul_sub_normalized_large(ring, v, w, t, 1, memory));
                }
            }

            if k.bit(i) {
                // j → 2j + 1: (V_{2j+1}, V_{2j+2}, Q^{2j+1})
                mul_i32_into_large(ring, t, qk, q, q_monty, norm, memory); // Q^{j+1}
                w.copy_from_slice(sqr_sub_normalized_large(ring, w, t, 2, memory)); // V_{2j+2}
                update_qk_odd(ring, qk, q, q_monty, neg_one, norm, memory); // Q^{2j+1}
                mem::swap(&mut v, &mut x);
            } else {
                // j → 2j: (V_{2j}, V_{2j+1}, Q^{2j})
                v.copy_from_slice(sqr_sub_normalized_large(ring, v, qk, 2, memory)); // V_{2j}
                update_qk_even(ring, qk, q, one, memory); // Q^{2j}
                mem::swap(&mut w, &mut x);
            }
        }

        // (v, w, qk) = (V_k, V_{k+1}, Q^k). Recover U_k = (2·V_{k+1} − P·V_k) · D^{-1}.
        dbl_slice_in_place_large(ring, w);
        match p {
            0 => {}
            1 => sub_slice_in_place_large(ring, w, v),
            -1 => add_slice_in_place_large(ring, w, v),
            _ => {
                mul_i32_into_large(ring, t, v, p, p_monty, norm, memory);
                sub_slice_in_place_large(ring, w, t);
            }
        }
        w.copy_from_slice(mul_normalized_large(ring, w, d_inv, memory));
        (to_val(w), to_val(v), to_val(qk))
    }

    /// The `(U, V)` ladder over `(U_j, V_j, Q^j)` for a discriminant that shares a factor with
    /// the modulus. `d_monty` holds `D` in Montgomery form, and `k >= 2`.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn lucas_ladder<'a>(
        ring: &MontgomeryLargeRepr,
        p: i32,
        q: i32,
        k: &UBig,
        one: &[Word],
        neg_one: &[Word],
        mut u: &'a mut [Word],
        mut v: &'a mut [Word],
        qk: &mut [Word],
        mut t: &'a mut [Word],
        mut x: &'a mut [Word],
        d_monty: &[Word],
        p_monty: &[Word],
        q_monty: &[Word],
        norm: Option<(&[Word], u32, FastDivideNormalized2)>,
        memory: &mut Memory,
    ) -> (MontgomeryLargeVal, MontgomeryLargeVal, MontgomeryLargeVal) {
        // Start at j = 1: (U_1, V_1, Q^1) = (1, P, Q).
        u.copy_from_slice(one);
        reduce_i64_into_large(ring, p as i64, one, neg_one, v, memory);
        reduce_i64_into_large(ring, q as i64, one, neg_one, qk, memory);

        for i in (0..k.bit_len() - 1).rev() {
            // j → 2j: U_{2j} = U_j·V_j, V_{2j} = V_j² − 2Q^j
            x.copy_from_slice(mul_normalized_large(ring, u, v, memory));
            v.copy_from_slice(sqr_sub_normalized_large(ring, v, qk, 2, memory));
            mem::swap(&mut u, &mut x);

            if k.bit(i) {
                // 2j → 2j + 1:
                // U_{2j+1} = (P·U_{2j} + V_{2j}) / 2
                // V_{2j+1} = (D·U_{2j} + P·V_{2j}) / 2
                mul_i32_into_large(ring, x, u, p, p_monty, norm, memory);
                add_slice_in_place_large(ring, x, v);
                halve_slice_large(ring, x);

                mul_i32_into_large(ring, t, v, p, p_monty, norm, memory);
                {
                    let du = mul_normalized_large(ring, d_monty, u, memory);
                    add_slice_in_place_large(ring, t, du);
                }
                halve_slice_large(ring, t);

                mem::swap(&mut u, &mut x);
                mem::swap(&mut v, &mut t);
                update_qk_odd(ring, qk, q, q_monty, neg_one, norm, memory);
            } else {
                update_qk_even(ring, qk, q, one, memory);
            }
        }

        (to_val(u), to_val(v), to_val(qk))
    }

    #[cfg(test)]
    pub(super) fn run_ladder_only(
        ring: &MontgomeryLargeRepr,
        p: i32,
        q: i32,
        k: &UBig,
    ) -> (MontgomeryLargeVal, MontgomeryLargeVal, MontgomeryLargeVal) {
        let s = ring.modulus.len();
        let need_norm = needs_norm(p) || needs_norm(q);
        let need_p_monty = try_into_word(p.unsigned_abs()).is_none();
        let need_q_monty = try_into_word(q.unsigned_abs()).is_none();
        let num_slots =
            8 + usize::from(need_norm) + usize::from(need_p_monty) + usize::from(need_q_monty);

        let layout = memory::add_layout(
            memory::array_layout::<Word>(num_slots * s),
            mul_memory_requirement(ring),
        );
        let mut allocation = MemoryAllocation::new(layout);
        let mut memory = allocation.memory();
        let (slots, mut memory) = memory.allocate_slice_fill::<Word>(num_slots * s, 0);

        let (one, rest) = slots.split_at_mut(s);
        let (neg_one, rest) = rest.split_at_mut(s);
        let (v, rest) = rest.split_at_mut(s);
        let (u, rest) = rest.split_at_mut(s);
        let (qk, rest) = rest.split_at_mut(s);
        let (t, rest) = rest.split_at_mut(s);
        let (x, rest) = rest.split_at_mut(s);
        let (d_monty, rest) = rest.split_at_mut(s);
        let (norm, rest) = if need_norm {
            let (norm_m, rest) = rest.split_at_mut(s);
            norm_m.copy_from_slice(&ring.modulus);
            let (norm_shift, fast_div) = div::normalize(norm_m);
            (Some((&*norm_m, norm_shift, fast_div)), rest)
        } else {
            (None, rest)
        };
        let (p_monty, q_monty) = rest.split_at_mut(if need_p_monty { s } else { 0 });

        one.copy_from_slice(residue_normalized_large(ring, &ring.r2_mod_m, &mut memory));
        neg_one.copy_from_slice(one);
        negate_slice_in_place_large(ring, neg_one);
        if need_p_monty {
            reduce_i64_into_large(ring, p as i64, one, neg_one, p_monty, &mut memory);
        }
        if need_q_monty {
            reduce_i64_into_large(ring, q as i64, one, neg_one, q_monty, &mut memory);
        }
        reduce_i64_into_large(ring, discriminant(p, q), one, neg_one, d_monty, &mut memory);

        lucas_ladder(
            ring,
            p,
            q,
            k,
            one,
            neg_one,
            u,
            v,
            qk,
            t,
            x,
            d_monty,
            p_monty,
            q_monty,
            norm,
            &mut memory,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        arch::word::Word, div, memory::MemoryAllocation, monty::mul::mul_memory_requirement,
        primitive::WORD_BITS_USIZE,
    };
    use alloc::vec;
    use num_modular::Reducer;

    /// The Fibonacci numbers `U_k(1, -1)` and the Lucas numbers `V_k(1, -1)`, for `k < 13`.
    const FIBONACCI: [u32; 13] = [0, 1, 1, 2, 3, 5, 8, 13, 21, 34, 55, 89, 144];
    const LUCAS: [u32; 13] = [2, 1, 3, 4, 7, 11, 18, 29, 47, 76, 123, 199, 322];

    /// The Pell numbers `U_k(2, -1)` and their companions `V_k(2, -1)`, for `k < 6`.
    const PELL: [u32; 6] = [0, 1, 2, 5, 12, 29];
    const PELL_LUCAS: [u32; 6] = [2, 2, 6, 14, 34, 82];

    /// The terms of a table with `Q = -1` modulo `n`.
    fn expected_neg_one(n: &UBig, u: &[u32], v: &[u32], k: usize) -> (UBig, UBig, UBig) {
        (
            UBig::from(u[k]) % n,
            UBig::from(v[k]) % n,
            if k % 2 == 0 { UBig::ONE } else { n - UBig::ONE },
        )
    }

    fn residues(res: (Montgomery<'_>, Montgomery<'_>, Montgomery<'_>)) -> (UBig, UBig, UBig) {
        (res.0.residue(), res.1.residue(), res.2.residue())
    }

    /// Build a modulus for each of the three size classes (`Single`, `Double`, `Large`),
    /// independent of word width.
    fn three_moduli() -> [UBig; 3] {
        [
            UBig::from(101u8),
            (UBig::ONE << (WORD_BITS_USIZE * 3 / 2)) | UBig::ONE,
            (UBig::ONE << (3 * WORD_BITS_USIZE)) + UBig::from(19u8),
        ]
    }

    /// The public entry dispatches across all three size classes and takes the V-chain when the
    /// discriminant is a unit and the ladder when it shares a factor with the modulus.
    #[test]
    fn test_dispatch_and_small_indices() {
        let [m_s, m_d, m_l] = three_moduli();
        assert!(matches!(MontgomeryRepr::new(m_s.clone()).data(), MontgomeryReprData::Single(_)));
        assert!(matches!(MontgomeryRepr::new(m_d.clone()).data(), MontgomeryReprData::Double(_)));
        assert!(matches!(MontgomeryRepr::new(m_l.clone()).data(), MontgomeryReprData::Large(_)));

        for m in [&m_s, &m_d, &m_l] {
            let ring = MontgomeryRepr::new(m.clone());
            // k = 0 and k = 1
            assert_eq!(
                residues(ring.lucas_uv(1, -1, &UBig::ZERO)),
                (UBig::ZERO, UBig::from(2u8), UBig::ONE)
            );
            assert_eq!(
                residues(ring.lucas_uv(1, -1, &UBig::ONE)),
                (UBig::ONE, UBig::ONE, m - UBig::ONE)
            );
            assert_eq!(
                residues(ring.lucas_uv(-2, 7, &UBig::ONE)),
                (UBig::ONE, m - UBig::from(2u8), UBig::from(7u8))
            );
            // Fibonacci & Pell across k = 2..
            for k in 2..13 {
                assert_eq!(
                    residues(ring.lucas_uv(1, -1, &UBig::from(k as u32))),
                    expected_neg_one(m, &FIBONACCI, &LUCAS, k),
                    "m = {m:?}, k = {k}"
                );
            }
            for k in 2..6 {
                assert_eq!(
                    residues(ring.lucas_uv(2, -1, &UBig::from(k as u32))),
                    expected_neg_one(m, &PELL, &PELL_LUCAS, k),
                    "m = {m:?}, k = {k}"
                );
            }
        }
    }

    /// Directly verify both the V-chain and the ladder on the same inputs, and verify `inv_i64_large`
    /// selects the V-chain iff `gcd(D, m) == 1`.
    #[test]
    fn test_v_chain_and_ladder_routes() {
        // Single: D = 5 is a unit mod 101, shares factor 5 with 15.
        let r101 = MontgomeryRepr::new(UBig::from(101u8));
        if let MontgomeryReprData::Single(r) = r101.data() {
            let d_raw = r.0.transform(5);
            let d_inv = r.0.inv(d_raw).expect("5 is a unit mod 101");
            for k in 2..13 {
                let kv = UBig::from(k as u32);
                let vc = single::lucas_v_chain(r, 1, -1, d_inv, &kv);
                let ld = single::lucas_ladder(r, 1, -1, d_raw, &kv);
                assert_eq!(vc, ld, "single k = {k}");
            }
        }

        let r15 = MontgomeryRepr::new(UBig::from(15u8));
        if let MontgomeryReprData::Single(r) = r15.data() {
            assert!(r.0.inv(r.0.transform(5)).is_none());
            for k in 2..13 {
                assert_eq!(
                    residues(r15.lucas_uv(1, -1, &UBig::from(k as u32))),
                    expected_neg_one(&UBig::from(15u8), &FIBONACCI, &LUCAS, k)
                );
            }
        }

        // Large: coprime vs shared factor 5 (D = 5 for Fibonacci).
        // 3 * WORD_BITS is divisible by 4, so 2^(3*W) ≡ 1 (mod 5) on 16/32/64-bit words.
        let m_coprime = (UBig::ONE << (3 * WORD_BITS_USIZE)) + UBig::from(21u8);
        assert_ne!(&m_coprime % 5u8, 0);
        let m_div5 = ((UBig::ONE << (3 * WORD_BITS_USIZE)) | UBig::ONE) * UBig::from(5u8);

        let ring_c = MontgomeryRepr::new(m_coprime.clone());
        let ring_5 = MontgomeryRepr::new(m_div5.clone());
        let (rc, r5) = match (ring_c.data(), ring_5.data()) {
            (MontgomeryReprData::Large(rc), MontgomeryReprData::Large(r5)) => (rc, r5),
            _ => unreachable!("multi-word moduli"),
        };

        let mut alloc_c = MemoryAllocation::new(mul_memory_requirement(rc));
        let mut out_c = vec![0 as Word; rc.modulus.len()];
        let mut bez_c = vec![0 as Word; rc.modulus.len()];
        assert!(large::inv_i64_large(rc, 5, &mut out_c, &mut bez_c, &mut alloc_c.memory()));

        let mut alloc_5 = MemoryAllocation::new(mul_memory_requirement(r5));
        let mut out_5 = vec![0 as Word; r5.modulus.len()];
        let mut bez_5 = vec![0 as Word; r5.modulus.len()];
        assert!(!large::inv_i64_large(r5, 5, &mut out_5, &mut bez_5, &mut alloc_5.memory()));
        assert!(!large::inv_i64_large(r5, 0, &mut out_5, &mut bez_5, &mut alloc_5.memory()));

        // Direct V-chain (via lucas_uv on m_coprime) vs explicit ladder on the same parameters,
        // covering |Q| in {0, 1, 2, 3, 4, >4} and > u16::MAX (exercises 16-bit fallback).
        for (p, q) in [
            (1, -1),
            (2, -1),
            (1, 2),
            (1, -3),
            (1, 4),
            (7, -11),
            (100_000, -70_000),
        ] {
            for k in [2u32, 3, 12, 37] {
                let kv = UBig::from(k);
                let by_uv = residues(ring_c.lucas_uv(p, q, &kv));
                let (lu, lv, lq) = large::run_ladder_only(rc, p, q, &kv);
                let by_ladder = (
                    Montgomery::from_large(lu, rc).residue(),
                    Montgomery::from_large(lv, rc).residue(),
                    Montgomery::from_large(lq, rc).residue(),
                );
                assert_eq!(by_uv, by_ladder, "p = {p}, q = {q}, k = {k}");
            }
        }
    }

    /// Boundary tests for `mul_word_mod_large` across zero/maximal normalization shifts, zero and
    /// `m - 1` operands, and `Word::MAX` scalar factor.
    #[test]
    fn test_mul_word_mod_large() {
        let moduli = [
            // norm_shift == 0 (top bit set)
            (UBig::ONE << (3 * WORD_BITS_USIZE)) - UBig::ONE,
            // norm_shift == WORD_BITS - 1 (top word is 1)
            (UBig::ONE << (2 * WORD_BITS_USIZE)) + UBig::ONE,
            // norm_shift == WORD_BITS - 1, dense lower words: 2*B^2 - 1
            (UBig::ONE << (2 * WORD_BITS_USIZE + 1)) - UBig::ONE,
            // intermediate shift
            (UBig::ONE << (3 * WORD_BITS_USIZE - 5)) + UBig::from(12345u32),
        ];

        for m in moduli {
            let ring = MontgomeryRepr::new(m.clone());
            let r = match ring.data() {
                MontgomeryReprData::Large(r) => r,
                _ => unreachable!("3-word modulus is Large"),
            };
            let s = r.modulus.len();
            let mut norm_m = r.modulus.clone();
            let (norm_shift, fast_div) = div::normalize(&mut norm_m);

            let operands = [
                UBig::ZERO,
                UBig::ONE,
                &m - UBig::ONE,
                &m >> 1usize,
                (&m / UBig::from(7u8)) + UBig::ONE,
            ];
            let scalars: [Word; 5] = [1, 2, 5, Word::MAX / 2, Word::MAX];

            for x in &operands {
                for &w in &scalars {
                    let mut dst = vec![0 as Word; s];
                    let xw = x.as_words();
                    dst[..xw.len()].copy_from_slice(xw);
                    large::mul_word_mod_large(&mut dst, w, &norm_m, norm_shift, fast_div);

                    let expected = (x * UBig::from_word(w)) % &m;
                    let mut exp_words = vec![0 as Word; s];
                    let ew = expected.as_words();
                    exp_words[..ew.len()].copy_from_slice(ew);
                    assert_eq!(dst, exp_words, "m = {m:?}, x = {x:?}, w = {w}");
                }
            }
        }
    }

    /// Boundary tests for `halve_slice_large`, including carry-out when `x + m >= B^s`.
    #[test]
    fn test_halve_slice_large() {
        let m = (UBig::ONE << (3 * WORD_BITS_USIZE)) - UBig::ONE;
        let ring = MontgomeryRepr::new(m.clone());
        let r = match ring.data() {
            MontgomeryReprData::Large(r) => r,
            _ => unreachable!(),
        };
        let s = r.modulus.len();

        for x in [
            UBig::ZERO,
            UBig::ONE,
            UBig::from(2u8),
            &m - UBig::from(2u8),
            &m - UBig::ONE,
        ] {
            let mut buf = vec![0 as Word; s];
            let xw = x.as_words();
            buf[..xw.len()].copy_from_slice(xw);
            large::halve_slice_large(r, &mut buf);

            let half = UBig::from_words(&buf);
            assert!(half < m);
            assert_eq!((&half + &half) % &m, x, "x = {x:?}");
        }
    }
}
