//! Modular square root.

use num_modular::ModularSymbols;

use crate::{helper_macros::impl_modular_odd_sqrt, modular::repr::Reduced, ubig::UBig};

impl<'a> Reduced<'a> {
    /// Square root: a root `r` of `r² = self`, the smaller of `r` and `-r`, or `None`.
    ///
    /// The modulus does not have to be prime:
    ///
    /// - For a prime modulus the result is complete: the roots of a nonzero residue are exactly
    ///   `r` and `-r`, so the smaller one is returned, and `None` means that `self` is a
    ///   quadratic non-residue.
    /// - For any other odd modulus a returned root is always a true root, but the residue may
    ///   have roots other than `r` and `-r`. `None` rules out a root only when the Jacobi symbol
    ///   of `self` is `-1`; otherwise no root was found.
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
        // A Jacobi symbol of -1 rules out a root for every odd modulus, and 0 means that
        // `self` shares a factor with the modulus. Only 1 goes on to the algorithm. An
        // even modulus has no Jacobi symbol, so it ends here too.
        if residue.checked_jacobi(&modulus) != Some(1) {
            return None;
        }
        self.odd_sqrt(&modulus)
    }
}

impl_modular_odd_sqrt!(for Reduced);

#[cfg(test)]
mod tests {
    use crate::{fast_div::ConstDivisor, ubig::UBig};

    /// On a composite modulus the algorithm can fail, but only by returning `None`.
    ///
    /// The ladder searches for an index no further than `m`, so (n = 65, a = 2) does not loop
    /// forever. The search for a non-residue stops at 5, a factor of 25, so the root 2 of 4 is
    /// not found there. A root can be found too: 10² = 9 (mod 91).
    #[test]
    fn test_sqrt_composite_modulus() {
        let ring = ConstDivisor::new(UBig::from(65u8));
        assert!(ring.reduce(2).sqrt().is_none());

        let ring = ConstDivisor::new(UBig::from(25u8));
        assert!(ring.reduce(4).sqrt().is_none());

        let ring = ConstDivisor::new(UBig::from(91u8));
        assert_eq!(ring.reduce(9).sqrt().map(|r| r.residue()), Some(UBig::from(10u8)));
    }

    /// A modulus ≡ 3 (mod 4) takes the closed form, which needs no quadratic non-residue and is
    /// verified: 2^4 = 1 is not a root of 2 (mod 15).
    ///
    /// No integer from 2 to 10 has Jacobi symbol -1 modulo 671 = 11 · 61, and 11 shares a factor
    /// with it, so the search for a non-residue finds none and the ladder cannot run. The root of
    /// 375 is found by the closed form alone: 186² = 375 (mod 671).
    #[test]
    fn test_sqrt_closed_form() {
        let ring = ConstDivisor::new(UBig::from(15u8));
        assert!(ring.reduce(2).sqrt().is_none());

        let ring = ConstDivisor::new(UBig::from(671u16));
        assert_eq!(ring.reduce(375).sqrt().map(|r| r.residue()), Some(UBig::from(186u8)));
    }

    /// A modulus ≡ 5 (mod 8) takes a closed form with two candidates, each returned only when
    /// it is verified. Modulo 13 the first candidate is a root of 9 but not of 4, which takes the
    /// second: 3² = 9 and 2² = 4.
    ///
    /// On a composite modulus both candidates can fail: 11 has Jacobi symbol 1 modulo 45 and no
    /// root, and 16 has the root 4 but is not found. And the ladder would fail on 34 (mod 45),
    /// so its root comes from the closed form alone: 22² = 34.
    #[test]
    fn test_sqrt_modulus_5_mod_8() {
        let ring = ConstDivisor::new(UBig::from(13u8));
        assert_eq!(ring.reduce(9).sqrt().map(|r| r.residue()), Some(UBig::from(3u8)));
        assert_eq!(ring.reduce(4).sqrt().map(|r| r.residue()), Some(UBig::from(2u8)));

        let ring = ConstDivisor::new(UBig::from(45u8));
        assert!(ring.reduce(11).sqrt().is_none());
        assert!(ring.reduce(16).sqrt().is_none());
        assert_eq!(ring.reduce(34).sqrt().map(|r| r.residue()), Some(UBig::from(22u8)));
    }

    /// An element that shares a factor with the modulus gets `None`, even where it has a root:
    /// 6² = 6 (mod 15).
    #[test]
    fn test_sqrt_not_a_unit() {
        let ring = ConstDivisor::new(UBig::from(15u8));
        assert!(ring.reduce(6).sqrt().is_none());
    }
}
