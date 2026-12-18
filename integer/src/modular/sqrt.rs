//! Modular square root.

use num_modular::ModularSymbols;

use crate::{
    fast_div::ConstDivisor, helper_macros::impl_modular_odd_sqrt, modular::repr::Reduced,
    ubig::UBig,
};

impl ConstDivisor {
    /// The [`SqrtPlan`] of this ring: the part of the modular square root that depends on the
    /// modulus only, computed once for any number of roots.
    ///
    /// [`Reduced::sqrt`] redoes that part for every element. When one modulus needs many square
    /// roots, build the plan and call [`SqrtPlan::sqrt`] on each element instead: for a prime
    /// modulus `≡ 1 (mod 8)` that is one power per element instead of three, while the plan
    /// itself costs at most two. The plan borrows the ring and can be shared between threads.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{fast_div::ConstDivisor, UBig};
    /// let ring = ConstDivisor::new(UBig::from(17u8));
    /// let plan = ring.sqrt_plan();
    /// // 13² = 4 (mod 17), and 2 is the smaller of the roots of 4
    /// assert_eq!(plan.sqrt(ring.reduce(4)).map(|r| r.residue()), Some(UBig::from(2u8)));
    /// // 3 is a quadratic non-residue modulo 17
    /// assert!(plan.sqrt(ring.reduce(3)).is_none());
    /// ```
    pub fn sqrt_plan(&self) -> SqrtPlan<'_> {
        SqrtPlan::new(self.reduce(UBig::ONE))
    }
}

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
    /// For many square roots under one modulus, build a [`SqrtPlan`] with
    /// [`ConstDivisor::sqrt_plan`] once and take each root from it.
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
    use crate::{fast_div::ConstDivisor, modular::SqrtPlan, ubig::UBig};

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

    /// The plan takes its case from the residue of the modulus modulo 8. It has none when the
    /// search for a quadratic non-residue fails: 3 shares a factor with 9, and modulo 289 = 17²
    /// every candidate below 16 is a unit with Jacobi symbol 1, so the modulus is found to be a
    /// square.
    #[test]
    fn test_sqrt_plan_case() {
        let case = |m: u32| ConstDivisor::new(UBig::from(m)).sqrt_plan().case();
        assert_eq!(case(7), "closed form");
        assert_eq!(case(11), "closed form");
        assert_eq!(case(5), "candidate");
        assert_eq!(case(13), "candidate");
        assert_eq!(case(17), "Tonelli-Shanks");
        assert_eq!(case(65), "Tonelli-Shanks"); // 3 is a quadratic non-residue
        assert_eq!(case(9), "no non-residue");
        assert_eq!(case(289), "no non-residue");
    }

    /// What the plan shares is what its case promises: a root of -1 for a prime modulus
    /// ≡ 5 (mod 8), and a power of order 2^s for ≡ 1 (mod 8), which the ladder walks down.
    #[test]
    fn test_sqrt_plan_shared() {
        let ring = ConstDivisor::new(UBig::from(29u8));
        let plan = ring.sqrt_plan();
        assert_eq!(plan.shared().unwrap().sqr().residue(), UBig::from(28u8));

        let ring = ConstDivisor::new(UBig::from(17u8));
        let plan = ring.sqrt_plan();
        assert_eq!(plan.s(), Some(4));
        let mut shared_pow = plan.shared().unwrap().clone();
        for _ in 0..3 {
            shared_pow = shared_pow.sqr();
        }
        assert_eq!(shared_pow.residue(), UBig::from(16u8));
    }

    /// Each case answers as `sqrt` does: the closed form modulo 7, both candidates modulo 13
    /// (9 → 3 by the first, 4 → 2 by the second) and the ladder modulo 17.
    #[test]
    fn test_sqrt_plan() {
        let ring = ConstDivisor::new(UBig::from(7u8));
        let plan = ring.sqrt_plan();
        assert_eq!(plan.sqrt(ring.reduce(0)).map(|r| r.residue()), Some(UBig::ZERO));
        assert_eq!(plan.sqrt(ring.reduce(1)).map(|r| r.residue()), Some(UBig::ONE));
        assert_eq!(plan.sqrt(ring.reduce(2)).map(|r| r.residue()), Some(UBig::from(3u8)));
        assert!(plan.sqrt(ring.reduce(3)).is_none());

        let ring = ConstDivisor::new(UBig::from(13u8));
        let plan = ring.sqrt_plan();
        assert_eq!(plan.sqrt(ring.reduce(9)).map(|r| r.residue()), Some(UBig::from(3u8)));
        assert_eq!(plan.sqrt(ring.reduce(4)).map(|r| r.residue()), Some(UBig::from(2u8)));

        let ring = ConstDivisor::new(UBig::from(17u8));
        let plan = ring.sqrt_plan();
        for (a, root) in [
            (2u8, 6u8),
            (4, 2),
            (8, 5),
            (9, 3),
            (13, 8),
            (15, 7),
            (16, 4),
        ] {
            assert_eq!(
                plan.sqrt(ring.reduce(a)).map(|r| r.residue()),
                Some(UBig::from(root)),
                "sqrt of {a} mod 17"
            );
        }
        for a in [3u8, 5, 6, 7, 10, 11, 12, 14] {
            assert!(plan.sqrt(ring.reduce(a)).is_none(), "sqrt of {a} mod 17");
        }
    }

    /// The plan fails exactly where `sqrt` fails on a composite modulus, and finds the same
    /// roots.
    #[test]
    fn test_sqrt_plan_composite_modulus() {
        for (n, a) in [
            (65u32, 2u32),
            (25, 4),
            (91, 9),
            (15, 2),
            (671, 375),
            (45, 11),
            (45, 16),
            (45, 34),
            (15, 6),
        ] {
            let ring = ConstDivisor::new(UBig::from(n));
            let x = ring.reduce(a);
            assert_eq!(
                ring.sqrt_plan().sqrt(x.clone()).map(|r| r.residue()),
                x.sqrt().map(|r| r.residue()),
                "sqrt of {a} mod {n}"
            );
        }
    }

    /// The modulus 1 and an even modulus get no case: 0 and 1 are their own root and every other
    /// element has no Jacobi symbol, so all of them are answered before the plan is consulted.
    #[test]
    fn test_sqrt_plan_trivial_modulus() {
        for n in [1u32, 2, 8, 100] {
            assert_eq!(ConstDivisor::new(UBig::from(n)).sqrt_plan().case(), "no non-residue");
        }

        let ring = ConstDivisor::new(UBig::from(8u8));
        let plan = ring.sqrt_plan();
        assert_eq!(plan.sqrt(ring.reduce(0)).map(|r| r.residue()), Some(UBig::ZERO));
        assert_eq!(plan.sqrt(ring.reduce(1)).map(|r| r.residue()), Some(UBig::ONE));
        // 4 = 2² (mod 8)
        assert!(plan.sqrt(ring.reduce(4)).is_none());

        let ring = ConstDivisor::new(UBig::from(100u8));
        // 25 = 5² (mod 100)
        assert!(ring.sqrt_plan().sqrt(ring.reduce(25)).is_none());

        // the ring modulo 1 has the single element 0
        let ring = ConstDivisor::new(UBig::ONE);
        assert_eq!(ring.sqrt_plan().sqrt(ring.reduce(0)).map(|r| r.residue()), Some(UBig::ZERO));
    }

    /// A plan takes only the elements of its own ring, whether or not it has a shared value to
    /// catch them by.
    #[test]
    #[should_panic(expected = "Modulo values from different rings")]
    fn test_sqrt_plan_different_ring() {
        let ring = ConstDivisor::new(UBig::from(17u8));
        let other = ConstDivisor::new(UBig::from(17u8));
        ring.sqrt_plan().sqrt(other.reduce(2));
    }

    #[test]
    #[should_panic(expected = "Modulo values from different rings")]
    fn test_sqrt_plan_different_ring_closed_form() {
        let ring = ConstDivisor::new(UBig::from(7u8));
        let other = ConstDivisor::new(UBig::from(7u8));
        ring.sqrt_plan().sqrt(other.reduce(2));
    }

    /// The plan can be shared between threads.
    #[test]
    fn test_sqrt_plan_send_sync() {
        fn assert_send_sync<T: Send + Sync>() {}
        assert_send_sync::<SqrtPlan<'static>>();
    }
}
