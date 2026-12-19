//! Modular inverse and division.

use alloc::boxed::Box;

use crate::{
    buffer::Buffer,
    error::panic_divide_by_invalid_modulo,
    gcd,
    helper_macros::{forward_modular_binop_to_ref_ref, impl_modular_invert_batch},
    memory::MemoryAllocation,
    modular::Inversion,
    primitive::{locate_top_word_plus_one, lowest_dword},
    ubig::UBig,
    Sign,
};

use core::ops::{Div, DivAssign};
use num_modular::Reducer;

use super::{
    add::negate_in_place_large,
    mul::{mul_memory_requirement, mul_normalized_large, residue_normalized_large},
    repr::{Montgomery, MontgomeryInner, MontgomeryLargeRepr, MontgomeryLargeVal, MontgomeryRepr},
};

impl<'a> Montgomery<'a> {
    /// Multiplicative inverse.
    ///
    /// # Performance
    ///
    /// This is notably slower than the Barrett-based
    /// [`Reduced::inv`](crate::modular::Reduced::inv): it must exit Montgomery form, run the
    /// extended GCD, then re-enter Montgomery form. For inverse-heavy computation, prefer
    /// [`modular::Reduced`](crate::modular::Reduced).
    ///
    /// For many inverses under one modulus, build them all with
    /// [`MontgomeryRepr::invert_batch`]: the round trip is paid once for the whole batch,
    /// and the rest is three Montgomery multiplications per element.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// // A Mersenne prime.
    /// let p = UBig::from(2u8).pow(127) - UBig::ONE;
    /// let ring = MontgomeryRepr::new(p.clone());
    /// // Fermat's little theorem: a^(p-2) = a^-1 (mod p)
    /// let a = ring.reduce(123);
    /// let ainv = a.clone().inv().unwrap();
    /// assert_eq!(ainv, a.pow(&(p - UBig::from(2u8))));
    /// assert_eq!((a * ainv).residue(), UBig::ONE);
    /// ```
    #[inline]
    pub fn inv(&self) -> Option<Montgomery<'a>> {
        self.inv_or_gcd().inverse()
    }

    /// The inverse of the element, or the exact `gcd(element, modulus)` when it has none.
    #[inline]
    pub(crate) fn inv_or_gcd(&self) -> Inversion<Montgomery<'a>> {
        match self.repr() {
            MontgomeryInner::Single(raw, ring) => match ring.0.inv(*raw) {
                Some(v) => Inversion::Inverse(Montgomery::from_single(v, ring)),
                None => Inversion::NonInvertible(word_gcd(ring.0.modulus(), ring.0.residue(*raw))),
            },
            MontgomeryInner::Double(raw, ring) => match ring.0.inv(*raw) {
                Some(v) => Inversion::Inverse(Montgomery::from_double(v, ring)),
                None => Inversion::NonInvertible(dword_gcd(ring.0.modulus(), ring.0.residue(*raw))),
            },
            MontgomeryInner::Large(raw, ring) => match inv_or_gcd_large(ring, raw) {
                Inversion::Inverse(v) => Inversion::Inverse(Montgomery::from_large(v, ring)),
                Inversion::NonInvertible(g) => Inversion::NonInvertible(g),
            },
        }
    }
}

/// `gcd(z, m)` for a single-word ring element whose plain residue is `z` and which has no
/// inverse. The zero residue is answered with `m` itself.
fn word_gcd(m: crate::arch::word::Word, z: crate::arch::word::Word) -> UBig {
    if z == 0 {
        return UBig::from(m);
    }
    debug_assert!(z < m);
    let mut lhs = [m];
    let (g, _, _) = gcd::gcd_ext_word(&mut lhs, z);
    UBig::from(g)
}

/// `gcd(z, m)` for a double-word ring element whose plain residue is `z` and which has no
/// inverse. The zero residue is answered with `m` itself.
fn dword_gcd(m: crate::arch::word::DoubleWord, z: crate::arch::word::DoubleWord) -> UBig {
    if z == 0 {
        return UBig::from(m);
    }
    debug_assert!(z < m);
    let (lo, hi) = crate::primitive::split_dword(m);
    let mut lhs = [lo, hi];
    match crate::primitive::shrink_dword(z) {
        Some(w) => UBig::from(gcd::gcd_ext_word(&mut lhs, w).0),
        None => UBig::from(gcd::gcd_ext_dword(&mut lhs, z).0),
    }
}

/// The inverse of a multi-word ring element, or the exact `gcd(element, modulus)` when it
/// has none. The element must be valid for the ring.
fn inv_or_gcd_large(
    ring: &MontgomeryLargeRepr,
    raw: &MontgomeryLargeVal,
) -> Inversion<MontgomeryLargeVal> {
    // 1. Exit Montgomery form to get the plain residue.
    let memory_requirement = mul_memory_requirement(ring);
    let mut allocation = MemoryAllocation::new(memory_requirement);
    let mut memory = allocation.memory();
    let residue_slice = residue_normalized_large(ring, &raw.0, &mut memory);
    let mut residue = Buffer::from(residue_slice);

    // 2. Extended GCD of (modulus, residue): the gcd ends up stored in the residue buffer,
    //    the bezout coefficient for the residue (= the inverse candidate) in the modulus
    //    buffer.
    let mut modulus = Buffer::from(&ring.modulus[..]);
    let raw_len = locate_top_word_plus_one(&residue);

    let (is_g_one, b_sign, g) = match raw_len {
        // the element is zero: gcd(0, modulus) = modulus
        0 => return Inversion::NonInvertible(UBig::from_words(&ring.modulus)),
        1 => {
            let (g, _, b_sign) = gcd::gcd_ext_word(&mut modulus, residue[0]);
            (g == 1, b_sign, UBig::from(g))
        }
        2 => {
            let (g, _, b_sign) = gcd::gcd_ext_dword(&mut modulus, lowest_dword(&residue));
            (g == 1, b_sign, UBig::from(g))
        }
        _ => {
            let mut allocation =
                MemoryAllocation::new(gcd::memory_requirement_ext_exact(modulus.len(), raw_len));
            let (g_len, b_len, b_sign) = gcd::gcd_ext_in_place(
                &mut modulus,
                &mut residue[..raw_len],
                &mut allocation.memory(),
            );
            modulus[b_len..].fill(0);

            let g = UBig::from_words(&residue[..g_len]);

            // check if inverse exists (gcd == 1)
            (g_len == 1 && residue[0] == 1, b_sign, g)
        }
    };
    if !is_g_one {
        return Inversion::NonInvertible(g);
    }

    // 3. Re-enter Montgomery form: REDC(|b| * R^2 mod m) = b * R mod m.
    let memory_requirement = mul_memory_requirement(ring);
    let mut allocation = MemoryAllocation::new(memory_requirement);
    let mut memory = allocation.memory();
    let monty = mul_normalized_large(ring, &modulus, &ring.r2_mod_m, &mut memory);
    let mut inv = MontgomeryLargeVal(Buffer::from(monty).into_boxed_slice());
    if b_sign == Sign::Negative {
        negate_in_place_large(ring, &mut inv.0);
    }
    Inversion::Inverse(inv)
}

impl MontgomeryRepr {
    /// Invert many elements of this ring at once.
    ///
    /// The batch replaces the `k` extended gcds of [`Montgomery::inv`] by one extended gcd
    /// on the product of the elements plus `3(k-1)` multiplications, so it pays off for any
    /// `k >= 2` — and unlike the single-element inverse, the exit/enter round trip of
    /// Montgomery form is paid once for the whole batch, not once per element. Elements
    /// without an inverse do not sink the batch: every element is answered exactly as
    /// [`Montgomery::inv`] answers it alone, and a
    /// [`NonInvertible`](crate::modular::Inversion::NonInvertible) additionally carries the
    /// exact `gcd(element, modulus)`.
    ///
    /// The results are boxed in the order of the inputs. The worst case — every element
    /// non-invertible — costs `O(k log k)` multiplications instead of the `3(k-1)` of a
    /// batch of units.
    ///
    /// # Panics
    ///
    /// Panics if any element is from another ring (even with the same modulus).
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{modular::Inversion, monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(15u8));
    /// let xs = [ring.reduce(7u8), ring.reduce(10u8), ring.reduce(3u8)];
    /// let results = ring.invert_batch(&xs);
    /// // 7 · 13 = 91 ≡ 1 (mod 15)
    /// assert_eq!(results[0], Inversion::Inverse(ring.reduce(13u8)));
    /// // 10 and 3 share factors with 15, but the batch still inverts 7
    /// assert_eq!(results[1], Inversion::NonInvertible(UBig::from(5u8)));
    /// assert_eq!(results[2], Inversion::NonInvertible(UBig::from(3u8)));
    /// ```
    pub fn invert_batch<'a>(&'a self, xs: &[Montgomery<'a>]) -> Box<[Inversion<Montgomery<'a>>]> {
        // The identity of a ring is its address, so an element of the ring answers for it.
        let one = self.reduce(UBig::ONE);
        for x in xs {
            one.check_same_ring(x);
        }
        Montgomery::invert_batch_impl(xs)
    }
}

forward_modular_binop_to_ref_ref!(impl Div, div, DivAssign, div_assign for Montgomery);

impl<'a> Div<&Montgomery<'a>> for &Montgomery<'a> {
    type Output = Montgomery<'a>;

    #[inline]
    fn div(self, rhs: &Montgomery<'a>) -> Montgomery<'a> {
        // Clippy doesn't like that div is implemented using mul.
        #[allow(clippy::suspicious_arithmetic_impl)]
        match rhs.inv() {
            None => panic_divide_by_invalid_modulo(),
            Some(inv_rhs) => self * inv_rhs,
        }
    }
}

impl_modular_invert_batch!(for Montgomery);

#[cfg(test)]
mod tests {
    use crate::{modular::Inversion, monty::MontgomeryRepr, ubig::UBig};

    /// A batch of units answers exactly as the per-element inverses do, and every inverse
    /// is verified by its product.
    #[test]
    fn test_invert_batch_happy() {
        let ring = MontgomeryRepr::new(UBig::from(101u8));
        let xs = [
            ring.reduce(2u8),
            ring.reduce(3u8),
            ring.reduce(5u8),
            ring.reduce(7u8),
        ];
        let results = ring.invert_batch(&xs);
        let one = ring.reduce(1u8);
        for (x, result) in xs.iter().zip(&results) {
            let v = match result {
                Inversion::Inverse(v) => v,
                Inversion::NonInvertible(_) => panic!("a unit must invert"),
            };
            assert_eq!(v.residue(), x.clone().inv().unwrap().residue());
            assert_eq!((x * v).residue(), one.residue());
        }
        // 2·51 = 102 ≡ 1 (mod 101)
        assert_eq!(results[0], Inversion::Inverse(ring.reduce(51u8)));
    }

    /// A batch containing non-invertible elements still answers every element: the good
    /// ones with their inverses, the bad ones with their exact gcds.
    #[test]
    fn test_invert_batch_recovery() {
        let ring = MontgomeryRepr::new(UBig::from(15u8));
        let xs = [ring.reduce(7u8), ring.reduce(10u8), ring.reduce(3u8)];
        let results = ring.invert_batch(&xs);
        assert_eq!(results[0], Inversion::Inverse(ring.reduce(13u8)));
        assert_eq!(results[1], Inversion::NonInvertible(UBig::from(5u8)));
        assert_eq!(results[2], Inversion::NonInvertible(UBig::from(3u8)));

        // the same at the head and at the tail of the batch
        let xs = [ring.reduce(10u8), ring.reduce(7u8), ring.reduce(5u8)];
        let results = ring.invert_batch(&xs);
        assert_eq!(results[0], Inversion::NonInvertible(UBig::from(5u8)));
        assert_eq!(results[1], Inversion::Inverse(ring.reduce(13u8)));
        assert_eq!(results[2], Inversion::NonInvertible(UBig::from(5u8)));

        let xs = [ring.reduce(7u8), ring.reduce(3u8), ring.reduce(11u8)];
        let results = ring.invert_batch(&xs);
        assert_eq!(results[0], Inversion::Inverse(ring.reduce(13u8)));
        assert_eq!(results[1], Inversion::NonInvertible(UBig::from(3u8)));
        assert_eq!(results[2], Inversion::Inverse(ring.reduce(11u8)));
    }

    /// Zero elements carry the modulus as their gcd.
    #[test]
    fn test_invert_batch_zero() {
        let ring = MontgomeryRepr::new(UBig::from(15u8));
        let xs = [ring.reduce(0u8), ring.reduce(7u8), ring.reduce(0u8)];
        let results = ring.invert_batch(&xs);
        assert_eq!(results[0], Inversion::NonInvertible(UBig::from(15u8)));
        assert_eq!(results[1], Inversion::Inverse(ring.reduce(13u8)));
        assert_eq!(results[2], Inversion::NonInvertible(UBig::from(15u8)));

        // a batch of nothing but zeros (the worst case of the bisection)
        let xs = [
            ring.reduce(0u8),
            ring.reduce(0u8),
            ring.reduce(0u8),
            ring.reduce(0u8),
        ];
        for result in ring.invert_batch(&xs) {
            assert_eq!(result, Inversion::NonInvertible(UBig::from(15u8)));
        }
    }

    /// The empty batch is empty, and a batch of one is its element's own answer.
    #[test]
    fn test_invert_batch_empty_and_single() {
        let ring = MontgomeryRepr::new(UBig::from(15u8));
        assert!(ring.invert_batch(&[]).is_empty());

        let x = ring.reduce(7u8);
        assert_eq!(
            ring.invert_batch(core::slice::from_ref(&x))[0],
            Inversion::Inverse(ring.reduce(13u8))
        );
    }

    /// The multi-word representation: `m = (2^61 − 1)(2^127 − 1)` is a product of two
    /// Mersenne primes, so `2^61 − 1` is a non-invertible element with itself as gcd, and
    /// the unit between the bad elements still inverts.
    #[test]
    fn test_invert_batch_large_repr() {
        let m61 = UBig::from(2u8).pow(61) - UBig::ONE;
        let m127 = UBig::from(2u8).pow(127) - UBig::ONE;
        let ring = MontgomeryRepr::new(&m61 * &m127);
        let xs = [ring.reduce(2u8), ring.reduce(m61.clone()), ring.reduce(3u8)];
        let results = ring.invert_batch(&xs);
        assert_eq!(results[0], Inversion::Inverse(ring.reduce(2u8).inv().unwrap()));
        assert_eq!(results[1], Inversion::NonInvertible(m61));
        assert_eq!(results[2], Inversion::Inverse(ring.reduce(3u8).inv().unwrap()));
    }

    #[test]
    #[should_panic(expected = "Modulo values from different rings")]
    fn test_invert_batch_different_ring() {
        let ring = MontgomeryRepr::new(UBig::from(15u8));
        let other = MontgomeryRepr::new(UBig::from(15u8));
        let xs = [other.reduce(7u8), other.reduce(10u8)];
        ring.invert_batch(&xs);
    }
}
