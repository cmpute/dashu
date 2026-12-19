//! Modular inverse and division.

use alloc::boxed::Box;

use crate::{
    arch::word::{DoubleWord, Word},
    buffer::Buffer,
    div_const::{ConstDivisor, ConstLargeDivisor},
    error::panic_divide_by_invalid_modulo,
    gcd,
    helper_macros::{
        debug_assert_zero, forward_modular_binop_to_ref_ref, impl_modular_invert_batch,
    },
    memory::MemoryAllocation,
    primitive::{locate_top_word_plus_one, lowest_dword, shrink_dword, split_dword},
    repr::Repr,
    shift::{shl_in_place, shr_in_place},
    ubig::UBig,
    Sign,
};

use core::ops::{Deref, Div, DivAssign};

use num_modular::Reducer;

use super::{
    add::negate_in_place,
    repr::{Reduced, ReducedDword, ReducedLarge, ReducedRepr, ReducedWord},
};

/// The outcome of a batch inversion ([`ConstDivisor::invert_batch`] /
/// [`MontgomeryRepr::invert_batch`](crate::monty::MontgomeryRepr::invert_batch)) for one
/// element.
///
/// Each [`Inverse`] answers exactly as the single-element inverse
/// ([`Reduced::inv`] / [`Montgomery::inv`](crate::monty::Montgomery::inv)) does. Each
/// [`NonInvertible`] carries `gcd(element, modulus)`, which is greater than 1 (otherwise the
/// inverse would exist) and equals the modulus for the zero element. Whether a
/// [`NonInvertible`] stands for a zero element or a genuine factor of the modulus is the
/// caller's to tell from the element itself.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Inversion<T> {
    /// The element has an inverse; the payload is the inverse.
    Inverse(T),
    /// The element has no inverse; the payload is `gcd(element, modulus)`.
    NonInvertible(UBig),
}

impl<T> Inversion<T> {
    /// The inverse, answering exactly as the single-element inverse does: `Some` iff the
    /// element is invertible.
    pub fn inverse(self) -> Option<T> {
        match self {
            Inversion::Inverse(v) => Some(v),
            Inversion::NonInvertible(_) => None,
        }
    }
}

/// `gcd(z, m)` for a single-word ring element whose plain residue is `z` and which has no
/// inverse. The zero residue (which has no inverse for `m > 1`) is answered with `m` itself.
fn word_gcd(m: Word, z: Word) -> UBig {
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
fn dword_gcd(m: DoubleWord, z: DoubleWord) -> UBig {
    if z == 0 {
        return UBig::from(m);
    }
    debug_assert!(z < m);
    let (lo, hi) = split_dword(m);
    let mut lhs = [lo, hi];
    match shrink_dword(z) {
        Some(w) => UBig::from(gcd::gcd_ext_word(&mut lhs, w).0),
        None => UBig::from(gcd::gcd_ext_dword(&mut lhs, z).0),
    }
}

impl ConstDivisor {
    /// Invert many elements of this ring at once.
    ///
    /// The batch replaces the `k` extended gcds of [`Reduced::inv`] by one extended gcd on
    /// the product of the elements plus `3(k-1)` multiplications, so it pays off for any
    /// `k >= 2`. Elements without an inverse do not sink the batch: every element is
    /// answered exactly as [`Reduced::inv`] answers it alone, and a [`NonInvertible`]
    /// additionally carries the exact `gcd(element, modulus)`.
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
    /// # use dashu_int::{fast_div::ConstDivisor, modular::Inversion, UBig};
    /// let ring = ConstDivisor::new(UBig::from(30u8));
    /// let xs = [ring.reduce(7u8), ring.reduce(10u8), ring.reduce(3u8)];
    /// let results = ring.invert_batch(&xs);
    /// // 7 · 13 = 91 ≡ 1 (mod 30)
    /// assert_eq!(results[0], Inversion::Inverse(ring.reduce(13u8)));
    /// // 10 and 3 share factors with 30, but the batch still inverts 7
    /// assert_eq!(results[1], Inversion::NonInvertible(UBig::from(10u8)));
    /// assert_eq!(results[2], Inversion::NonInvertible(UBig::from(3u8)));
    /// ```
    pub fn invert_batch<'a>(&'a self, xs: &[Reduced<'a>]) -> Box<[Inversion<Reduced<'a>>]> {
        // The identity of a ring is its address, so an element of the ring answers for it.
        let one = self.reduce(UBig::ONE);
        for x in xs {
            one.check_same_ring(x);
        }
        Reduced::invert_batch_impl(xs)
    }
}

impl<'a> Reduced<'a> {
    /// Multiplicative inverse.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{fast_div::ConstDivisor, UBig};
    /// // A Mersenne prime.
    /// let p = UBig::from(2u8).pow(127) - UBig::ONE;
    /// let ring = ConstDivisor::new(p.clone());
    /// // Fermat's little theorem: a^(p-2) = a^-1 (mod p)
    /// let a = ring.reduce(123);
    /// let ainv = a.clone().inv().unwrap();
    /// assert_eq!(ainv, a.pow(&(p - UBig::from(2u8))));
    /// assert_eq!((a * ainv).residue(), UBig::ONE);
    /// ```
    ///
    /// For many inverses under one modulus, build them all with
    /// [`ConstDivisor::invert_batch`] at the cost of one extended gcd and three
    /// multiplications per element.
    #[inline]
    pub fn inv(&self) -> Option<Reduced<'a>> {
        self.inv_or_gcd().inverse()
    }

    /// The inverse of the element, or the exact `gcd(element, modulus)` when it has none.
    #[inline]
    pub(crate) fn inv_or_gcd(&self) -> Inversion<Reduced<'a>> {
        match self.repr() {
            ReducedRepr::Single(raw, ring) => match ring.0.inv(raw.0) {
                Some(v) => Inversion::Inverse(Reduced::from_single(ReducedWord(v), ring)),
                None => Inversion::NonInvertible(word_gcd(ring.0.modulus(), ring.0.residue(raw.0))),
            },
            ReducedRepr::Double(raw, ring) => match ring.0.inv(raw.0) {
                Some(v) => Inversion::Inverse(Reduced::from_double(ReducedDword(v), ring)),
                None => {
                    Inversion::NonInvertible(dword_gcd(ring.0.modulus(), ring.0.residue(raw.0)))
                }
            },
            ReducedRepr::Large(raw, ring) => match inv_or_gcd_large(ring, raw.clone()) {
                Inversion::Inverse(v) => Inversion::Inverse(Reduced::from_large(v, ring)),
                Inversion::NonInvertible(g) => Inversion::NonInvertible(g),
            },
        }
    }
}

/// The inverse of a multi-word ring element, or the exact `gcd(element, modulus)` when it
/// has none. The element must be valid for the ring.
fn inv_or_gcd_large(ring: &ConstLargeDivisor, mut raw: ReducedLarge) -> Inversion<ReducedLarge> {
    // prepare modulus
    let mut modulus = Buffer::from(ring.normalized_divisor.deref());
    debug_assert_zero!(shr_in_place(&mut modulus, ring.shift));

    // prepare modulo value
    debug_assert_zero!(shr_in_place(&mut raw.0, ring.shift));
    let raw_len = locate_top_word_plus_one(&raw.0);

    // extended gcd of (modulus, residue): the gcd ends up in the residue buffer, the bezout
    // coefficient for the residue (the inverse candidate) in the modulus buffer
    let (is_g_one, b_sign, g) = match raw_len {
        // the element is zero: gcd(0, modulus) = modulus
        0 => return Inversion::NonInvertible(UBig(Repr::from_buffer(ring.divisor()))),
        1 => {
            let (g, _, b_sign) = gcd::gcd_ext_word(&mut modulus, *raw.0.first().unwrap());
            (g == 1, b_sign, UBig::from(g))
        }
        2 => {
            let (g, _, b_sign) = gcd::gcd_ext_dword(&mut modulus, lowest_dword(&raw.0));
            (g == 1, b_sign, UBig::from(g))
        }
        _ => {
            let mut allocation =
                MemoryAllocation::new(gcd::memory_requirement_ext_exact(modulus.len(), raw_len));
            let (g_len, b_len, b_sign) = gcd::gcd_ext_in_place(
                &mut modulus,
                &mut raw.0[..raw_len],
                &mut allocation.memory(),
            );
            modulus[b_len..].fill(0);

            let g = UBig::from_words(&raw.0[..g_len]);

            // check if inverse exists (gcd == 1)
            (g_len == 1 && *raw.0.first().unwrap() == 1, b_sign, g)
        }
    };
    if !is_g_one {
        return Inversion::NonInvertible(g);
    }

    // return inverse
    shl_in_place(&mut modulus, ring.shift);
    let mut inv = ReducedLarge(modulus.into_boxed_slice());
    debug_assert!(inv.is_valid(ring));
    if b_sign == Sign::Negative {
        negate_in_place(ring, &mut inv);
    }
    Inversion::Inverse(inv)
}

forward_modular_binop_to_ref_ref!(impl Div, div, DivAssign, div_assign for Reduced);

impl<'a> Div<&Reduced<'a>> for &Reduced<'a> {
    type Output = Reduced<'a>;

    #[inline]
    fn div(self, rhs: &Reduced<'a>) -> Reduced<'a> {
        // Clippy doesn't like that div is implemented using mul.
        #[allow(clippy::suspicious_arithmetic_impl)]
        match rhs.inv() {
            None => panic_divide_by_invalid_modulo(),
            Some(inv_rhs) => self * inv_rhs,
        }
    }
}

impl_modular_invert_batch!(for Reduced);

#[cfg(test)]
mod tests {
    use crate::{fast_div::ConstDivisor, modular::Inversion, ubig::UBig};

    /// A batch of units answers exactly as the per-element inverses do, and every inverse
    /// is verified by its product.
    #[test]
    fn test_invert_batch_happy() {
        let ring = ConstDivisor::new(UBig::from(103u8));
        let xs = [ring.reduce(2u8), ring.reduce(3u8), ring.reduce(5u8)];
        let results = ring.invert_batch(&xs);
        for (x, result) in xs.iter().zip(&results) {
            let v = match result {
                Inversion::Inverse(v) => v,
                Inversion::NonInvertible(_) => panic!("a unit must invert"),
            };
            assert_eq!(v.residue(), x.clone().inv().unwrap().residue());
            assert_eq!((x * v).residue(), UBig::ONE);
        }
        // 2·52 = 104 ≡ 1 (mod 103)
        assert_eq!(results[0], Inversion::Inverse(ring.reduce(52u8)));
    }

    /// A batch containing non-invertible elements still answers every element: the good
    /// ones with their inverses, the bad ones with their exact gcds.
    #[test]
    fn test_invert_batch_recovery() {
        let ring = ConstDivisor::new(UBig::from(30u8));
        let xs = [ring.reduce(7u8), ring.reduce(10u8), ring.reduce(3u8)];
        let results = ring.invert_batch(&xs);
        assert_eq!(results[0], Inversion::Inverse(ring.reduce(13u8)));
        assert_eq!(results[1], Inversion::NonInvertible(UBig::from(10u8)));
        assert_eq!(results[2], Inversion::NonInvertible(UBig::from(3u8)));

        // the same at the head and at the tail of the batch
        let xs = [ring.reduce(10u8), ring.reduce(7u8), ring.reduce(9u8)];
        let results = ring.invert_batch(&xs);
        assert_eq!(results[0], Inversion::NonInvertible(UBig::from(10u8)));
        assert_eq!(results[1], Inversion::Inverse(ring.reduce(13u8)));
        assert_eq!(results[2], Inversion::NonInvertible(UBig::from(3u8)));

        let xs = [ring.reduce(7u8), ring.reduce(9u8), ring.reduce(11u8)];
        let results = ring.invert_batch(&xs);
        assert_eq!(results[0], Inversion::Inverse(ring.reduce(13u8)));
        assert_eq!(results[1], Inversion::NonInvertible(UBig::from(3u8)));
        assert_eq!(results[2], Inversion::Inverse(ring.reduce(11u8)));
    }

    /// The empty batch is empty, and a batch of one is its element's own answer.
    #[test]
    fn test_invert_batch_empty_and_single() {
        let ring = ConstDivisor::new(UBig::from(30u8));
        assert!(ring.invert_batch(&[]).is_empty());

        let x = ring.reduce(7u8);
        assert_eq!(
            ring.invert_batch(core::slice::from_ref(&x))[0],
            Inversion::Inverse(ring.reduce(13u8))
        );

        let x = ring.reduce(10u8);
        assert_eq!(
            ring.invert_batch(core::slice::from_ref(&x))[0],
            Inversion::NonInvertible(UBig::from(10u8))
        );
    }

    /// Zero elements carry the modulus as their gcd, and a batch of nothing but zeros (the
    /// worst case of the bisection) answers all of them.
    #[test]
    fn test_invert_batch_all_zero() {
        let ring = ConstDivisor::new(UBig::from(30u8));
        let xs = [
            ring.reduce(0u8),
            ring.reduce(0u8),
            ring.reduce(0u8),
            ring.reduce(0u8),
            ring.reduce(0u8),
        ];
        for result in ring.invert_batch(&xs) {
            assert_eq!(result, Inversion::NonInvertible(UBig::from(30u8)));
        }
    }

    /// The zero ring: 0 is its own inverse, as `inv` answers alone.
    #[test]
    fn test_invert_batch_zero_ring() {
        let ring = ConstDivisor::new(UBig::ONE);
        let xs = [ring.reduce(0u8), ring.reduce(0u8)];
        let results = ring.invert_batch(&xs);
        assert_eq!(results[0], Inversion::Inverse(ring.reduce(0u8)));
        assert_eq!(results[1], Inversion::Inverse(ring.reduce(0u8)));
    }

    /// An even modulus with a normalization shift: the gcds are of the plain residues with
    /// the plain modulus (59 and 9 are units modulo 100, 6 shares the factor 2 and 10 the
    /// factor 10).
    #[test]
    fn test_invert_batch_even_modulus() {
        let ring = ConstDivisor::new(UBig::from(100u8));
        let xs = [
            ring.reduce(59u8),
            ring.reduce(10u8),
            ring.reduce(6u8),
            ring.reduce(9u8),
        ];
        let results = ring.invert_batch(&xs);
        assert_eq!(results[0], Inversion::Inverse(ring.reduce(39u8)));
        assert_eq!(results[1], Inversion::NonInvertible(UBig::from(10u8)));
        assert_eq!(results[2], Inversion::NonInvertible(UBig::from(2u8)));
        assert_eq!(results[3], Inversion::Inverse(ring.reduce(89u8)));
    }

    /// The multi-word representation: `m = (2^61 − 1)(2^127 − 1)` is a product of two
    /// Mersenne primes, so `2^61 − 1` is a non-invertible element with itself as gcd, and
    /// the unit between the bad elements still inverts.
    #[test]
    fn test_invert_batch_large_repr() {
        let m61 = UBig::from(2u8).pow(61) - UBig::ONE;
        let m127 = UBig::from(2u8).pow(127) - UBig::ONE;
        let ring = ConstDivisor::new(&m61 * &m127);
        let xs = [ring.reduce(2u8), ring.reduce(m61.clone()), ring.reduce(3u8)];
        let results = ring.invert_batch(&xs);
        assert_eq!(results[0], Inversion::Inverse(ring.reduce(2u8).inv().unwrap()));
        assert_eq!(results[1], Inversion::NonInvertible(m61));
        assert_eq!(results[2], Inversion::Inverse(ring.reduce(3u8).inv().unwrap()));
    }

    #[test]
    #[should_panic(expected = "Modulo values from different rings")]
    fn test_invert_batch_different_ring() {
        let ring = ConstDivisor::new(UBig::from(30u8));
        let other = ConstDivisor::new(UBig::from(30u8));
        let xs = [other.reduce(7u8), other.reduce(10u8)];
        ring.invert_batch(&xs);
    }
}
