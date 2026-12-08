//! Lucas sequences in Montgomery form.

use core::mem;

use dashu_base::BitTest;

use super::arena::{MontgomeryArena, Value};
use crate::ubig::UBig;

impl<'a> MontgomeryArena<'a> {
    /// `(U_k, V_k, Q^k)` of the [Lucas sequence] with parameters `P` and `Q` modulo the ring's
    /// modulus, in Montgomery form.
    ///
    /// The sequences are defined by `U_0 = 0`, `U_1 = 1`, `V_0 = 2`, `V_1 = P` and the
    /// recurrence `X_{k+1} = P·X_k − Q·X_{k−1}`. The third component is the power `Q^k`: the
    /// recurrences that continue from the result consume it alongside the terms.
    ///
    /// The terms are computed by a chain over pairs of consecutive `V`-terms —
    /// `V_{2k} = V_k² − 2Q^k` and `V_{2k+1} = V_k·V_{k+1} − P·Q^k` — at three Montgomery
    /// products per bit of `k` and a fourth on each set bit, without the halving steps of the
    /// `(U, V)` ladder. `U_k` then follows from `D·U_k = 2·V_{k+1} − P·V_k`, where
    /// `D = P² − 4Q` is the discriminant. When `D` shares a factor with the modulus it has no
    /// inverse, and the `(U, V)` ladder is run instead, at three products per bit and five on
    /// each set bit.
    ///
    /// A strong Lucas test always takes the chain: its discriminant is chosen with
    /// `(D/n) = -1`, which makes it a unit modulo the modulus.
    ///
    /// This is the operation on the ring. What the sequences say about the integers — the
    /// primality tests among them — is left to the caller.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(1_000_000_007u32));
    /// let mut arena = ring.arena();
    ///
    /// // The Fibonacci numbers are U_k(P = 1, Q = -1), the Lucas numbers are V_k.
    /// let (u, v, q) = arena.lucas_uv(1, -1, &UBig::from(100u8));
    /// assert_eq!(u.residue(), UBig::from(687_995_182u32));
    /// assert_eq!(v.residue(), UBig::from(876_413_006u32));
    /// assert_eq!(q.residue(), UBig::ONE); // (-1)^100
    /// ```
    ///
    /// [Lucas sequence]: https://en.wikipedia.org/wiki/Lucas_sequence
    pub fn lucas_uv(&mut self, p: i64, q: i64, k: &UBig) -> (Value<'a>, Value<'a>, Value<'a>) {
        // (U_0, V_0, Q^0) = (0, 2, 1) and (U_1, V_1, Q^1) = (1, P, Q).
        if k.is_zero() {
            return (self.new_value(), self.value(2), self.value(1));
        }
        if k.is_one() {
            return (self.value(1), self.value(p), self.value(q));
        }

        // The discriminant D = P² − 4Q.
        let d = p as i128 * p as i128 - 4 * q as i128;
        match self.ring().reduce(d).inv() {
            Some(d_inv) => self.lucas_v_chain(p, q, self.value(d_inv), k),
            None => self.lucas_ladder(p, q, d, k),
        }
    }

    /// The V-chain: the terms by `(V_j, V_{j+1}, Q^j)`, with `U_k` recovered from the inverse
    /// of the discriminant. Requires `k >= 2` and `d_inv` to be the inverse of `P² − 4Q`.
    fn lucas_v_chain(
        &mut self,
        p: i64,
        q: i64,
        d_inv: Value<'a>,
        k: &UBig,
    ) -> (Value<'a>, Value<'a>, Value<'a>) {
        let (p_value, q_value) = (self.value(p), self.value(q));
        let (mut t, mut x) = (self.new_value(), self.new_value());
        // (v, w, qk) = (V_j, V_{j+1}, Q^j), starting from j = 1 with V_2 = P² − 2Q.
        let (mut v, mut qk) = (self.value(p), self.value(q));
        let mut w = self.value(p as i128 * p as i128 - 2 * q as i128);

        for i in (0..k.bit_len() - 1).rev() {
            // x = V_{2j+1} = V_j·V_{j+1} − P·Q^j
            if p == 1 {
                self.mul_sub_into(&mut x, &v, &w, &qk);
            } else if p == -1 {
                self.mul_into(&mut x, &v, &w);
                self.add_in_place(&mut x, &qk);
            } else {
                self.mul_into(&mut t, &p_value, &qk);
                self.mul_sub_into(&mut x, &v, &w, &t);
            }

            if k.bit(i) {
                // j → 2j + 1: (V_{2j+1}, V_{2j+2}, Q^{2j+1}), with V_{2j+2} = V_{j+1}² − 2Q^{j+1}
                self.mul_into(&mut t, &qk, &q_value); // Q^{j+1}
                self.mul_in_place(&mut qk, &t); // Q^{2j+1} = Q^j · Q^{j+1}
                self.sqr_sub_dbl_in_place(&mut w, &t); // V_{2j+2}
                mem::swap(&mut v, &mut x);
            } else {
                // j → 2j: (V_{2j}, V_{2j+1}, Q^{2j}), with V_{2j} = V_j² − 2Q^j
                self.sqr_sub_dbl_in_place(&mut v, &qk); // V_{2j}
                self.sqr_in_place(&mut qk); // Q^{2j}
                mem::swap(&mut w, &mut x);
            }
        }

        // (v, w, qk) = (V_k, V_{k+1}, Q^k). U_k = (2·V_{k+1} − P·V_k) / D.
        self.dbl_in_place(&mut w);
        if p == 1 {
            self.sub_in_place(&mut w, &v);
        } else if p == -1 {
            self.add_in_place(&mut w, &v);
        } else {
            self.mul_into(&mut t, &p_value, &v);
            self.sub_in_place(&mut w, &t);
        }
        self.mul_in_place(&mut w, &d_inv);
        (w, v, qk)
    }

    /// The `(U, V)` ladder: the terms by `(U_j, V_j, Q^j)`, halving on every set bit. The route
    /// for a discriminant that shares a factor with the modulus. Requires `k >= 2` and `d` to
    /// be `P² − 4Q`.
    fn lucas_ladder(
        &mut self,
        p: i64,
        q: i64,
        d: i128,
        k: &UBig,
    ) -> (Value<'a>, Value<'a>, Value<'a>) {
        let (p_value, q_value, d_value) = (self.value(p), self.value(q), self.value(d));
        // Halving is the multiplication by the inverse of 2, which is (n + 1) / 2 for the odd
        // modulus n.
        let n = self.ring().modulus();
        let half = self.value(&(&n + UBig::ONE) >> 1usize);
        let (mut t, mut x) = (self.new_value(), self.new_value());
        // (u, v, qk) = (U_j, V_j, Q^j), starting from j = 1.
        let (mut u, mut v, mut qk) = (self.value(1), self.value(p), self.value(q));

        for i in (0..k.bit_len() - 1).rev() {
            // j → 2j: U_{2j} = U_j·V_j, V_{2j} = V_j² − 2Q^j, Q^{2j} = (Q^j)²
            self.mul_into(&mut x, &u, &v);
            self.sqr_sub_dbl_in_place(&mut v, &qk);
            self.sqr_in_place(&mut qk);
            mem::swap(&mut u, &mut x);

            if k.bit(i) {
                // 2j → 2j + 1: U_{2j+1} = (P·U_{2j} + V_{2j}) / 2 and
                // V_{2j+1} = (D·U_{2j} + P·V_{2j}) / 2
                x.copy_from(&v);
                self.add_scaled(&mut x, &u, p, &p_value, &mut t);
                self.mul_into(&mut t, &d_value, &u);
                self.add_scaled(&mut t, &v, p, &p_value, &mut u);
                self.mul_in_place(&mut x, &half);
                self.mul_in_place(&mut t, &half);
                mem::swap(&mut u, &mut x);
                mem::swap(&mut v, &mut t);
                self.mul_in_place(&mut qk, &q_value); // Q^{2j+1}
            }
        }
        (u, v, qk)
    }

    /// `x += p * a`, where the integer parameter `p` is held in Montgomery form by `p_value`.
    /// `tmp` is scratch, distinct from `x` and `a`.
    fn add_scaled(
        &mut self,
        x: &mut Value<'_>,
        a: &Value<'_>,
        p: i64,
        p_value: &Value<'_>,
        tmp: &mut Value<'_>,
    ) {
        if p == 1 {
            self.add_in_place(x, a);
        } else if p == -1 {
            self.sub_in_place(x, a);
        } else {
            self.mul_into(tmp, p_value, a);
            self.add_in_place(x, tmp);
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::monty::MontgomeryRepr;

    use super::*;

    /// The Fibonacci numbers `U_k(1, -1)` and the Lucas numbers `V_k(1, -1)`, for `k < 13`.
    const FIBONACCI: [u32; 13] = [0, 1, 1, 2, 3, 5, 8, 13, 21, 34, 55, 89, 144];
    const LUCAS: [u32; 13] = [2, 1, 3, 4, 7, 11, 18, 29, 47, 76, 123, 199, 322];

    /// The Pell numbers `U_k(2, -1)` and their companions `V_k(2, -1)`, for `k < 6`.
    const PELL: [u32; 6] = [0, 1, 2, 5, 12, 29];
    const PELL_LUCAS: [u32; 6] = [2, 2, 6, 14, 34, 82];

    /// `(U_k, V_k, Q^k)` by the public entry, reduced by `n`.
    fn terms(n: u64, p: i64, q: i64, k: usize) -> (UBig, UBig, UBig) {
        let ring = MontgomeryRepr::new(UBig::from(n));
        let (u, v, qk) = ring.arena().lucas_uv(p, q, &UBig::from(k as u32));
        (u.residue(), v.residue(), qk.residue())
    }

    /// `(U_k, V_k, Q^k)` by the V-chain alone. It needs the inverse of the discriminant
    /// `D = P² − 4Q`, which the caller supplies, so the chain runs on any modulus.
    fn v_chain(n: u64, p: i64, q: i64, k: usize) -> (UBig, UBig, UBig) {
        let ring = MontgomeryRepr::new(UBig::from(n));
        let d = p as i128 * p as i128 - 4 * q as i128;
        let d_inv = ring
            .reduce(d)
            .inv()
            .expect("the discriminant is a unit modulo the modulus");
        let mut arena = ring.arena();
        let d_inv = arena.value(d_inv);
        let (u, v, qk) = arena.lucas_v_chain(p, q, d_inv, &UBig::from(k as u32));
        (u.residue(), v.residue(), qk.residue())
    }

    /// `(U_k, V_k, Q^k)` by the `(U, V)` ladder alone.
    fn ladder(n: u64, p: i64, q: i64, k: usize) -> (UBig, UBig, UBig) {
        let ring = MontgomeryRepr::new(UBig::from(n));
        let d = p as i128 * p as i128 - 4 * q as i128;
        let (u, v, qk) = ring.arena().lucas_ladder(p, q, d, &UBig::from(k as u32));
        (u.residue(), v.residue(), qk.residue())
    }

    /// The terms of the tables modulo `n`. Both sequences have `Q = -1`.
    fn expected(n: u64, u: &[u32], v: &[u32], k: usize) -> (UBig, UBig, UBig) {
        (
            UBig::from(u[k] as u64 % n),
            UBig::from(v[k] as u64 % n),
            UBig::from(if k % 2 == 0 { 1 } else { n - 1 }),
        )
    }

    /// The V-chain gives the terms of the defining recurrence. `P = 1` reads `Q^j` directly,
    /// and the composite modulus 15 takes the chain too when its discriminant is a unit there
    /// (`D = 8` of the Pell numbers, as against `D = 5` of the Fibonacci numbers).
    #[test]
    fn test_v_chain() {
        for k in 2..13 {
            assert_eq!(v_chain(101, 1, -1, k), expected(101, &FIBONACCI, &LUCAS, k), "k = {k}");
        }
        for k in 2..6 {
            assert_eq!(v_chain(15, 2, -1, k), expected(15, &PELL, &PELL_LUCAS, k), "k = {k}");
        }
    }

    /// The ladder gives the terms of the defining recurrence on both routes of the dispatch:
    /// with a discriminant that is a unit modulo the modulus, and one that shares the factor 5
    /// with 15.
    #[test]
    fn test_ladder() {
        for k in 2..13 {
            assert_eq!(ladder(101, 1, -1, k), expected(101, &FIBONACCI, &LUCAS, k), "k = {k}");
            assert_eq!(ladder(15, 1, -1, k), expected(15, &FIBONACCI, &LUCAS, k), "k = {k}");
        }
        for k in 2..6 {
            assert_eq!(ladder(15, 2, -1, k), expected(15, &PELL, &PELL_LUCAS, k), "k = {k}");
        }
    }

    /// The public entry takes the route of the discriminant: `D = 5` of the Fibonacci numbers
    /// is a unit modulo 101 and shares a factor with 15.
    #[test]
    fn test_dispatch() {
        assert_eq!(terms(101, 1, -1, 12), expected(101, &FIBONACCI, &LUCAS, 12));
        assert_eq!(terms(15, 1, -1, 12), expected(15, &FIBONACCI, &LUCAS, 12));
        assert_eq!(terms(15, 2, -1, 5), expected(15, &PELL, &PELL_LUCAS, 5));
    }

    /// The indices 0 and 1 are answered directly: `(0, 2, 1)` and `(1, P, Q)`.
    #[test]
    fn test_small_indices() {
        assert_eq!(terms(101, 1, -1, 0), (UBig::ZERO, UBig::from(2u8), UBig::ONE));
        assert_eq!(terms(101, 1, -1, 1), (UBig::ONE, UBig::ONE, UBig::from(100u8)));
        assert_eq!(terms(15, -2, 7, 1), (UBig::ONE, UBig::from(13u8), UBig::from(7u8)));
    }
}
