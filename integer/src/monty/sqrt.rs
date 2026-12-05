//! Modular square root in Montgomery form.

use crate::{helper_macros::impl_modular_sqrt, monty::repr::Montgomery};

impl_modular_sqrt!(for Montgomery, "monty::MontgomeryRepr");

#[cfg(test)]
mod tests {
    use super::Montgomery;
    use crate::{monty::MontgomeryRepr, ubig::UBig};

    /// The quadratic non-residue found is the least one for a prime. For a composite modulus
    /// the search stops at a factor.
    #[test]
    fn test_non_residue() {
        let ring = MontgomeryRepr::new(UBig::from(7u8));
        let one = ring.reduce(1);
        assert_eq!(
            Montgomery::non_residue(&ring.modulus(), &one).map(|z| z.residue()),
            Some(UBig::from(3u8))
        );

        let ring = MontgomeryRepr::new(UBig::from(9u8));
        let one = ring.reduce(1);
        assert!(Montgomery::non_residue(&ring.modulus(), &one).is_none());

        // a square is recognized by its square root once the first candidates fail: no
        // candidate below 101 has a Jacobi symbol of -1 or 0 modulo 101²
        let ring = MontgomeryRepr::new(&UBig::from(101u8) * UBig::from(101u8));
        let one = ring.reduce(1);
        assert!(Montgomery::non_residue(&ring.modulus(), &one).is_none());
    }

    /// On a composite modulus the algorithm can fail, but only by returning `None`. The ladder
    /// searches for an index no further than `m`, so (n = 65, a = 2) does not loop forever; a
    /// square has no quadratic non-residue, and the search for one recognizes that (25); and a
    /// root is returned only when it is verified (10² = 9 mod 91).
    #[test]
    fn test_sqrt_composite_modulus() {
        let ring = MontgomeryRepr::new(UBig::from(65u8));
        assert!(ring.reduce(2).sqrt().is_none());

        // a square has no quadratic non-residue at all
        let ring = MontgomeryRepr::new(UBig::from(25u8));
        assert!(ring.reduce(7).sqrt().is_none());

        // a verified root of a composite modulus: 10² = 9 (mod 91)
        let ring = MontgomeryRepr::new(UBig::from(91u8));
        assert_eq!(ring.reduce(9).sqrt().map(|r| r.residue()), Some(UBig::from(10u8)));
    }

    /// A modulus ≡ 3 (mod 4) takes the closed form, which needs no quadratic non-residue and is
    /// verified: 2^4 = 1 is not a root of 2 (mod 15).
    ///
    /// The search for a non-residue would stop at the factor 11 of 671, so the root of 375 is
    /// found by the closed form alone: 186² = 375 (mod 671).
    #[test]
    fn test_sqrt_closed_form() {
        let ring = MontgomeryRepr::new(UBig::from(15u8));
        assert!(ring.reduce(2).sqrt().is_none());

        let ring = MontgomeryRepr::new(UBig::from(671u16));
        let one = ring.reduce(1);
        assert!(Montgomery::non_residue(&ring.modulus(), &one).is_none());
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
        let ring = MontgomeryRepr::new(UBig::from(13u8));
        assert_eq!(ring.reduce(9).sqrt().map(|r| r.residue()), Some(UBig::from(3u8)));
        assert_eq!(ring.reduce(4).sqrt().map(|r| r.residue()), Some(UBig::from(2u8)));

        let ring = MontgomeryRepr::new(UBig::from(45u8));
        assert!(ring.reduce(11).sqrt().is_none());
        assert!(ring.reduce(16).sqrt().is_none());
        assert_eq!(ring.reduce(34).sqrt().map(|r| r.residue()), Some(UBig::from(22u8)));
    }

    /// An element that shares a factor with the modulus gets `None`, even where it has a root:
    /// 6² = 6 (mod 15).
    #[test]
    fn test_sqrt_not_a_unit() {
        let ring = MontgomeryRepr::new(UBig::from(15u8));
        assert!(ring.reduce(6).sqrt().is_none());
    }
}
