//! The [`Reducer`] bridge between the Montgomery ring and the generic
//! modular-arithmetic layer, paralleling the
//! [`ConstDivisor`][crate::div_const::ConstDivisor] reducer in
//! [modular](crate::modular). It supports odd moduli via Montgomery
//! multiplication — the fastest choice for primality testing style workloads
//! (repeated modular multiplications) in the 256–4096-bit range.

use num_modular::Reducer;

use super::repr::{to_exact_words, MontgomeryInner, MontgomeryLargeVal, MontgomeryReprData};
use super::{Montgomery, MontgomeryRepr};
use crate::{buffer::Buffer, repr::Repr, ubig::UBig};

impl MontgomeryRepr {
    /// Get the modulus of the ring.
    pub(crate) fn modulus(&self) -> UBig {
        match self.data() {
            MontgomeryReprData::Single(r) => UBig::from_word(r.0.modulus()),
            MontgomeryReprData::Double(r) => UBig::from_dword(r.0.modulus()),
            MontgomeryReprData::Large(r) => UBig(Repr::from_buffer(Buffer::from(&r.modulus[..]))),
        }
    }
}

/// Re-interpret a raw Montgomery-form value (stored in a plain `UBig`) as a
/// [`Montgomery`] value in the given ring.
fn monty_from_raw<'a>(raw: &UBig, ring: &'a MontgomeryRepr) -> Montgomery<'a> {
    match ring.data() {
        MontgomeryReprData::Single(r) => Montgomery::from_single(raw.to_word(), r),
        MontgomeryReprData::Double(r) => Montgomery::from_double(raw.to_dword(), r),
        MontgomeryReprData::Large(r) => {
            Montgomery::from_large(MontgomeryLargeVal(to_exact_words(raw, r.modulus.len())), r)
        }
    }
}

/// Convert a [`Montgomery`] value into its raw Montgomery-form representation.
fn monty_into_raw(m: Montgomery<'_>) -> UBig {
    match m.into_repr() {
        MontgomeryInner::Single(w, _) => UBig::from_word(w),
        MontgomeryInner::Double(d, _) => UBig::from_dword(d),
        MontgomeryInner::Large(v, _) => UBig::from_words(&v.0),
    }
}

impl Reducer<UBig> for MontgomeryRepr {
    /// # Panics
    ///
    /// Panics if the modulus is even or smaller than 2. Montgomery reduction
    /// is only defined for odd moduli greater than one.
    #[inline]
    fn new(m: &UBig) -> Self {
        MontgomeryRepr::new(m.clone())
    }

    #[inline]
    fn transform(&self, target: UBig) -> UBig {
        monty_into_raw(self.reduce(target))
    }

    #[inline]
    fn check(&self, target: &UBig) -> bool {
        // Montgomery-form values are kept in the canonical range [0, m)
        *target < self.modulus()
    }

    #[inline]
    fn modulus(&self) -> UBig {
        MontgomeryRepr::modulus(self)
    }

    #[inline]
    fn residue(&self, target: UBig) -> UBig {
        monty_from_raw(&target, self).residue()
    }

    #[inline]
    fn is_zero(&self, target: &UBig) -> bool {
        // zero is its own Montgomery form
        target.is_zero()
    }

    #[inline]
    fn add(&self, lhs: &UBig, rhs: &UBig) -> UBig {
        monty_into_raw(monty_from_raw(lhs, self) + monty_from_raw(rhs, self))
    }

    #[inline]
    fn dbl(&self, target: UBig) -> UBig {
        monty_into_raw(monty_from_raw(&target, self).dbl())
    }

    fn sub(&self, lhs: &UBig, rhs: &UBig) -> UBig {
        monty_into_raw(monty_from_raw(lhs, self) - monty_from_raw(rhs, self))
    }

    #[inline]
    fn neg(&self, target: UBig) -> UBig {
        monty_into_raw(-monty_from_raw(&target, self))
    }

    #[inline]
    fn mul(&self, lhs: &UBig, rhs: &UBig) -> UBig {
        monty_into_raw(monty_from_raw(lhs, self) * monty_from_raw(rhs, self))
    }

    fn inv(&self, target: UBig) -> Option<UBig> {
        monty_from_raw(&target, self).inv().map(monty_into_raw)
    }

    #[inline]
    fn sqr(&self, target: UBig) -> UBig {
        monty_into_raw(monty_from_raw(&target, self).sqr())
    }

    #[inline]
    fn pow(&self, base: UBig, exp: &UBig) -> UBig {
        monty_into_raw(monty_from_raw(&base, self).pow(exp))
    }
}
