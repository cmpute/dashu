//! Modular square root.

use dashu_base::{BitTest, SquareRootRem};
use num_modular::ModularSymbols;

use crate::ubig::UBig;

use super::repr::{Reduced, ReducedDword, ReducedLarge, ReducedRepr, ReducedWord};

/// The largest integer examined when searching for a quadratic non-residue.
///
/// The least quadratic non-residue modulo a prime `p` is below `√p + 1`, so the search is
/// exhaustive for primes below `2^32`. Beyond that it bounds the work for a modulus that has
/// no non-residue at all among its units, such as a square.
const NON_RESIDUE_LIMIT: u64 = 1 << 16;

/// The candidate at which the modulus is checked for being a square.
///
/// A square has no quadratic non-residue among its units, so the search would always run to
/// [NON_RESIDUE_LIMIT]. The least non-residue of a prime is almost always among the first few
/// candidates, so the check — an integer square root — rarely runs.
const SQUARE_CHECK_AT: u64 = 16;

impl<'a> Reduced<'a> {
    /// Square root: a root `r` of `r² = self`, the smaller of `r` and `-r`, or `None`.
    ///
    /// The modulus does not have to be prime:
    ///
    /// - For a prime modulus the result is complete: the roots of a nonzero residue are exactly
    ///   `r` and `-r`, so the smaller one is returned, and `None` means that `self` is a
    ///   quadratic non-residue.
    /// - For any other odd modulus a returned root is always a true root, but the residue may
    ///   have roots other than `r` and `-r`. `None` rules out a root only when the Jacobi
    ///   symbol of `self` is `-1`; otherwise no root was found.
    /// - An even modulus is answered only for `0` and `1`.
    ///
    /// The search for a quadratic non-residue is exhaustive for primes below `2^32`; a larger
    /// prime is assumed to have one below `2^16`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{fast_div::ConstDivisor, UBig};
    /// let ring = ConstDivisor::new(UBig::from(17u8));
    /// // 13² = 4 (mod 17), and 2 is the smaller of the roots of 4
    /// assert_eq!(ring.reduce(4).sqrt().map(|r| r.residue()), Some(UBig::from(2u8)));
    /// // 3 is a quadratic non-residue modulo 17
    /// assert!(ring.reduce(3).sqrt().is_none());
    /// ```
    pub fn sqrt(&self) -> Option<Reduced<'a>> {
        let residue = self.residue();
        // 0 and 1 are their own smaller root.
        if residue <= UBig::ONE {
            return Some(self.clone());
        }
        let modulus = self.modulus();
        // 0 and 1 are the only elements modulo 2, both answered above. The other even moduli
        // would need a separate treatment of their powers of two.
        if !modulus.bit(0) {
            return None;
        }
        // A Jacobi symbol of -1 rules out a root for every odd modulus, and 0 means that
        // `self` shares a factor with the modulus. Only 1 goes on to the algorithm.
        if residue.checked_jacobi(&modulus) != Some(1) {
            return None;
        }
        self.odd_sqrt(&modulus)
    }

    /// The multiplicative identity of the ring of `self`.
    fn one(&self) -> Self {
        match self.repr() {
            ReducedRepr::Single(_, ring) => Reduced::from_single(ReducedWord::one(ring), ring),
            ReducedRepr::Double(_, ring) => Reduced::from_double(ReducedDword::one(ring), ring),
            ReducedRepr::Large(_, ring) => Reduced::from_large(ReducedLarge::one(ring), ring),
        }
    }

    /// The root of `self`, a unit of odd `modulus` whose Jacobi symbol is 1: a closed form for
    /// `modulus ≡ 3 (mod 4)`, Tonelli–Shanks otherwise.
    fn odd_sqrt(&self, modulus: &UBig) -> Option<Reduced<'a>> {
        let n_minus_one = modulus - UBig::ONE;
        let s = n_minus_one.trailing_zeros().unwrap();

        // modulus ≡ 3 (mod 4): self^((modulus + 1) / 4) is a root exactly when
        // self^((modulus - 1) / 2) = 1, which Euler's criterion gives for a prime modulus. No
        // quadratic non-residue is needed.
        if s == 1 {
            let root = self.pow(&((&n_minus_one >> 2) + UBig::ONE));
            return (root.sqr() == *self).then(|| smaller_root(root, modulus));
        }

        // The search comes first: when it fails, there is nothing to raise to a power.
        let one = self.one();
        let z = non_residue(modulus, &one)?;

        // modulus - 1 = q * 2^s with q odd. The order of z is divisible by 2^s for a prime
        // modulus, so c generates the subgroup in which the square root is recovered step by
        // step.
        let q = &n_minus_one >> s;
        let mut c = z.pow(&q);
        let mut t = self.pow(&q);
        let mut r = self.pow(&((&q + UBig::ONE) >> 1));
        let mut m = s;
        while t != one {
            // The least i < m with t^(2^i) = 1. For a prime modulus it exists; otherwise the
            // bound ends the search instead of looping forever.
            let mut t_pow = t.clone();
            let mut i = 0;
            while t_pow != one && i < m {
                t_pow = t_pow.sqr();
                i += 1;
            }
            if i == m {
                return None;
            }
            let b = c.pow(&(UBig::ONE << (m - i - 1)));
            c = b.sqr();
            t *= &c;
            r *= &b;
            m = i;
        }

        // Always true for a prime modulus; for another modulus it rejects a wrong result.
        (r.sqr() == *self).then(|| smaller_root(r, modulus))
    }
}

/// The smaller of the root `root` and its negation.
fn smaller_root<'a>(root: Reduced<'a>, modulus: &UBig) -> Reduced<'a> {
    if root.residue() << 1usize > *modulus {
        -&root
    } else {
        root
    }
}

/// Find a quadratic non-residue modulo the odd `modulus`, as an element of the ring of `one`.
///
/// Returns `None` when a candidate shares a factor with the modulus (which is then composite),
/// when the modulus is a square (which has no non-residue at all), or when there is none below
/// [NON_RESIDUE_LIMIT].
fn non_residue<'a>(modulus: &UBig, one: &Reduced<'a>) -> Option<Reduced<'a>> {
    let mut candidate = one.clone();
    for z in 2..=NON_RESIDUE_LIMIT {
        candidate += one;
        match UBig::from(z).checked_jacobi(modulus) {
            Some(-1) => return Some(candidate),
            Some(0) => return None,
            _ => {}
        }
        if z == SQUARE_CHECK_AT && modulus.sqrt_rem().1.is_zero() {
            return None;
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fast_div::ConstDivisor;

    /// The quadratic non-residue found is the least one for a prime. For a composite modulus
    /// the search stops at a factor.
    #[test]
    fn test_non_residue() {
        let ring = ConstDivisor::new(UBig::from(7u8));
        let one = ring.reduce(1).one();
        assert_eq!(non_residue(&ring.value(), &one).map(|z| z.residue()), Some(UBig::from(3u8)));

        let ring = ConstDivisor::new(UBig::from(9u8));
        let one = ring.reduce(1).one();
        assert!(non_residue(&ring.value(), &one).is_none());

        // a square is recognized by its square root once the first candidates fail: no
        // candidate below 101 has a Jacobi symbol of -1 or 0 modulo 101²
        let ring = ConstDivisor::new(&UBig::from(101u8) * UBig::from(101u8));
        let one = ring.reduce(1).one();
        assert!(non_residue(&ring.value(), &one).is_none());
    }

    /// On a composite modulus the algorithm can fail, but only by returning `None`. The ladder
    /// searches for an index no further than `m`, so (n = 65, a = 2) does not loop forever; a
    /// square has no quadratic non-residue, and the search for one recognizes that (25); and a
    /// root is returned only when it is verified (10² = 9 mod 91).
    #[test]
    fn test_sqrt_composite_modulus() {
        let ring = ConstDivisor::new(UBig::from(65u8));
        assert!(ring.reduce(2).sqrt().is_none());

        // a square has no quadratic non-residue at all
        let ring = ConstDivisor::new(UBig::from(25u8));
        assert!(ring.reduce(7).sqrt().is_none());

        // a verified root of a composite modulus: 10² = 9 (mod 91)
        let ring = ConstDivisor::new(UBig::from(91u8));
        assert_eq!(ring.reduce(9).sqrt().map(|r| r.residue()), Some(UBig::from(10u8)));
    }

    /// A modulus ≡ 3 (mod 4) takes the closed form, which needs no quadratic non-residue and is
    /// verified: 2^4 = 1 is not a root of 2 (mod 15).
    ///
    /// The search for a non-residue would stop at the factor 11 of 671, so the root of 375 is
    /// found by the closed form alone: 186² = 375 (mod 671).
    #[test]
    fn test_sqrt_closed_form() {
        let ring = ConstDivisor::new(UBig::from(15u8));
        assert!(ring.reduce(2).sqrt().is_none());

        let ring = ConstDivisor::new(UBig::from(671u16));
        let one = ring.reduce(1).one();
        assert!(non_residue(&ring.value(), &one).is_none());
        assert_eq!(ring.reduce(375).sqrt().map(|r| r.residue()), Some(UBig::from(186u8)));
    }

    /// An element that shares a factor with the modulus gets `None`, even where it has a root:
    /// 6² = 6 (mod 15).
    #[test]
    fn test_sqrt_not_a_unit() {
        let ring = ConstDivisor::new(UBig::from(15u8));
        assert!(ring.reduce(6).sqrt().is_none());
    }
}
