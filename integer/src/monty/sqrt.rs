//! Modular square root in Montgomery form.

use num_modular::ModularSymbols;

use crate::{
    helper_macros::impl_modular_odd_sqrt, monty::repr::Montgomery, monty::MontgomeryRepr,
    ubig::UBig,
};

impl MontgomeryRepr {
    /// The [`SqrtPlan`] of this ring: the part of the modular square root that depends on the
    /// modulus only, computed once for any number of roots.
    ///
    /// [`Montgomery::sqrt`] redoes that part for every element. When one modulus needs many
    /// square roots, build the plan and call [`SqrtPlan::sqrt`] on each element instead: for a
    /// prime modulus `≡ 1 (mod 8)` that is one power per element instead of three, while the
    /// plan itself costs at most two. The plan borrows the ring and can be shared between
    /// threads.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(17u8));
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

impl<'a> Montgomery<'a> {
    /// Square root: a root `r` of `r² = self`, the smaller of `r` and `-r`, or `None`.
    ///
    /// The modulus does not have to be prime:
    ///
    /// - For a prime modulus the result is complete: the roots of a nonzero residue are exactly
    ///   `r` and `-r`, so the smaller one is returned, and `None` means that `self` is a
    ///   quadratic non-residue.
    /// - For a composite modulus a returned root is always a true root, but the residue may have
    ///   roots other than `r` and `-r`. `None` rules out a root only when the Jacobi symbol of
    ///   `self` is `-1`; otherwise no root was found.
    ///
    /// The search for a quadratic non-residue is exhaustive for primes below `2^32`; a larger
    /// prime is assumed to have one below `2^16`.
    ///
    /// For many square roots under one modulus, build a [`SqrtPlan`] with
    /// [`MontgomeryRepr::sqrt_plan`] once and take each root from it.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(17u8));
    /// // 13² = 4 (mod 17), and 2 is the smaller of the roots of 4
    /// assert_eq!(ring.reduce(4).sqrt().map(|r| r.residue()), Some(UBig::from(2u8)));
    /// // 3 is a quadratic non-residue modulo 17
    /// assert!(ring.reduce(3).sqrt().is_none());
    /// ```
    pub fn sqrt(&self) -> Option<Montgomery<'a>> {
        let residue = self.residue();
        // 0 and 1 are their own smaller root.
        if residue <= UBig::ONE {
            return Some(self.clone());
        }
        let modulus = self.modulus();
        // A Jacobi symbol of -1 rules out a root for every odd modulus, and 0 means that
        // `self` shares a factor with the modulus. Only 1 goes on to the algorithm.
        if residue.checked_jacobi(&modulus) != Some(1) {
            return None;
        }
        self.odd_sqrt(&modulus)
    }
}

impl_modular_odd_sqrt!(for Montgomery);
