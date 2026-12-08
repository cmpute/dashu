//! Conversion between Montgomery form, UBig and IBig.

use crate::{
    buffer::Buffer, error::panic_different_rings, ibig::IBig, memory::MemoryAllocation, repr::Repr,
    ubig::UBig, Sign,
};
use core::ptr;
use dashu_base::UnsignedAbs;
use num_modular::Reducer;

use super::mul::{mul_memory_requirement, mul_normalized_large, residue_normalized_large};
use super::repr::{
    to_exact_words, Montgomery, MontgomeryInner, MontgomeryLargeVal, MontgomeryRepr,
    MontgomeryReprData,
};

impl Montgomery<'_> {
    /// Get the residue in range `0..m`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(101u8));
    /// let x = ring.reduce(UBig::from(234u8));
    /// assert_eq!(x.residue(), UBig::from(32u8));
    /// ```
    #[inline]
    pub fn residue(&self) -> UBig {
        match self.repr() {
            MontgomeryInner::Single(raw, ring) => UBig::from_word(ring.0.residue(*raw)),
            MontgomeryInner::Double(raw, ring) => UBig::from_dword(ring.0.residue(*raw)),
            MontgomeryInner::Large(raw, ring) => {
                let memory_requirement = mul_memory_requirement(ring);
                let mut allocation = MemoryAllocation::new(memory_requirement);
                let mut memory = allocation.memory();
                let res = residue_normalized_large(ring, &raw.0, &mut memory);
                UBig(Repr::from_buffer(Buffer::from(res)))
            }
        }
    }

    /// Get the modulus of the ring that this element belongs to.
    pub fn modulus(&self) -> UBig {
        match self.repr() {
            MontgomeryInner::Single(_, ring) => UBig::from_word(ring.0.modulus()),
            MontgomeryInner::Double(_, ring) => UBig::from_dword(ring.0.modulus()),
            MontgomeryInner::Large(_, ring) => {
                UBig(Repr::from_buffer(Buffer::from(&ring.modulus[..])))
            }
        }
    }

    /// Check whether the value is the additive identity of the ring (the residue is 0).
    ///
    /// To test for the multiplicative identity, compare with `ring.reduce(1)` from the same
    /// ring. For a multi-word modulus that value costs a Montgomery reduction, so compute it
    /// once and reuse it.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(101u8));
    /// assert!(ring.reduce(0).is_zero());
    /// assert!(ring.reduce(101).is_zero());
    /// assert!(!ring.reduce(1).is_zero());
    ///
    /// // the multiplicative identity
    /// let one = ring.reduce(1);
    /// assert_eq!(ring.reduce(102), one);
    /// assert_ne!(ring.reduce(2), one);
    /// ```
    #[inline]
    pub fn is_zero(&self) -> bool {
        match self.repr() {
            MontgomeryInner::Single(raw, _) => *raw == 0,
            MontgomeryInner::Double(raw, _) => *raw == 0,
            MontgomeryInner::Large(raw, _) => raw.0.iter().all(|w| *w == 0),
        }
    }
}

/// Trait for types that can be converted into a [`Montgomery`] value by a [`MontgomeryRepr`].
pub trait IntoMontgomeryRing<'a, Ring> {
    /// The Montgomery-form element produced by transforming `self` into the ring.
    type RingElement: 'a;
    /// Transform `self` into Montgomery form within `ring`.
    fn into_monty(self, ring: &'a Ring) -> Self::RingElement;
}

impl<'a> IntoMontgomeryRing<'a, MontgomeryRepr> for UBig {
    type RingElement = Montgomery<'a>;

    #[inline]
    fn into_monty(self, ring: &'a MontgomeryRepr) -> Montgomery<'a> {
        match ring.data() {
            MontgomeryReprData::Single(r) => {
                let modulus = r.0.modulus();
                let residue = &self % &UBig::from_word(modulus);
                Montgomery::from_single(r.0.transform(residue.to_word()), r)
            }
            MontgomeryReprData::Double(r) => {
                let modulus = r.0.modulus();
                let residue = &self % &UBig::from_dword(modulus);
                Montgomery::from_double(r.0.transform(residue.to_dword()), r)
            }
            MontgomeryReprData::Large(r) => {
                let s = r.modulus.len();
                let modulus = UBig(Repr::from_buffer(Buffer::from(&r.modulus[..])));
                let residue = &self % &modulus;
                let residue_words = to_exact_words(&residue, s);
                let memory_requirement = mul_memory_requirement(r);
                let mut allocation = MemoryAllocation::new(memory_requirement);
                let mut memory = allocation.memory();
                let monty = mul_normalized_large(r, &residue_words, &r.r2_mod_m, &mut memory);
                Montgomery::from_large(
                    MontgomeryLargeVal(Buffer::from(monty).into_boxed_slice()),
                    r,
                )
            }
        }
    }
}

impl<'a> IntoMontgomeryRing<'a, MontgomeryRepr> for IBig {
    type RingElement = Montgomery<'a>;

    #[inline]
    fn into_monty(self, ring: &'a MontgomeryRepr) -> Montgomery<'a> {
        let sign = self.sign();
        let modulo = self.unsigned_abs().into_monty(ring);
        match sign {
            Sign::Positive => modulo,
            Sign::Negative => -modulo,
        }
    }
}

/// A value is already in the Montgomery form of its ring, so the transformation is the identity.
///
/// # Panics
///
/// Panics if the value belongs to a different ring than the one it's transformed into.
impl<'a> IntoMontgomeryRing<'a, MontgomeryRepr> for Montgomery<'a> {
    type RingElement = Montgomery<'a>;

    #[inline]
    fn into_monty(self, ring: &'a MontgomeryRepr) -> Montgomery<'a> {
        let same_ring = match (self.repr(), ring.data()) {
            (MontgomeryInner::Single(_, r0), MontgomeryReprData::Single(r1)) => ptr::eq(*r0, r1),
            (MontgomeryInner::Double(_, r0), MontgomeryReprData::Double(r1)) => ptr::eq(*r0, r1),
            (MontgomeryInner::Large(_, r0), MontgomeryReprData::Large(r1)) => ptr::eq(*r0, r1),
            _ => false,
        };
        if !same_ring {
            panic_different_rings();
        }
        self
    }
}

/// Implement [`IntoMontgomeryRing`] for unsigned primitives.
macro_rules! impl_into_monty_for_unsigned {
    ($t:ty) => {
        impl<'a> IntoMontgomeryRing<'a, MontgomeryRepr> for $t {
            type RingElement = Montgomery<'a>;
            #[inline]
            fn into_monty(self, ring: &'a MontgomeryRepr) -> Montgomery<'a> {
                UBig::from(self).into_monty(ring)
            }
        }
    };
}

/// Implement [`IntoMontgomeryRing`] for signed primitives.
macro_rules! impl_into_monty_for_signed {
    ($t:ty) => {
        impl<'a> IntoMontgomeryRing<'a, MontgomeryRepr> for $t {
            type RingElement = Montgomery<'a>;
            #[inline]
            fn into_monty(self, ring: &'a MontgomeryRepr) -> Montgomery<'a> {
                IBig::from(self).into_monty(ring)
            }
        }
    };
}

impl_into_monty_for_unsigned!(bool);
impl_into_monty_for_unsigned!(u8);
impl_into_monty_for_unsigned!(u16);
impl_into_monty_for_unsigned!(u32);
impl_into_monty_for_unsigned!(u64);
impl_into_monty_for_unsigned!(u128);
impl_into_monty_for_unsigned!(usize);
impl_into_monty_for_signed!(i8);
impl_into_monty_for_signed!(i16);
impl_into_monty_for_signed!(i32);
impl_into_monty_for_signed!(i64);
impl_into_monty_for_signed!(i128);
impl_into_monty_for_signed!(isize);

impl MontgomeryRepr {
    /// Create an element of the Montgomery ring from another type.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig, IBig};
    /// let ring = MontgomeryRepr::new(UBig::from(101u8));
    /// let x = ring.reduce(-5);
    /// let y = ring.reduce(IBig::from(96));
    /// assert!(x == y);
    /// ```
    pub fn reduce<'a, T: IntoMontgomeryRing<'a, MontgomeryRepr, RingElement = Montgomery<'a>>>(
        &'a self,
        x: T,
    ) -> Montgomery<'a> {
        x.into_monty(self)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{monty::repr::MontgomeryReprData, primitive::WORD_BITS_USIZE};

    /// `is_zero` on each of the three representations. The moduli are chosen so that the size
    /// class does not depend on the word size.
    #[test]
    fn test_is_zero() {
        let single = MontgomeryRepr::new(UBig::from_word(101));
        let double = MontgomeryRepr::new((UBig::ONE << (WORD_BITS_USIZE * 3 / 2)) | UBig::ONE);
        let large = MontgomeryRepr::new((UBig::ONE << 200) | UBig::ONE);
        assert!(matches!(single.data(), MontgomeryReprData::Single(..)));
        assert!(matches!(double.data(), MontgomeryReprData::Double(..)));
        assert!(matches!(large.data(), MontgomeryReprData::Large(..)));

        for ring in [&single, &double, &large] {
            let m = ring.modulus();
            assert!(ring.reduce(0).is_zero());
            assert!(ring.reduce(m.clone()).is_zero());
            assert!(ring.reduce(m.clone() * 3u8).is_zero());
            assert!(!ring.reduce(1).is_zero());
            assert!(!ring.reduce(m - UBig::ONE).is_zero());
        }

        // A multi-word value whose low word is zero but whose higher words are not must not be
        // mistaken for zero. It stays below the modulus.
        let ring = match large.data() {
            MontgomeryReprData::Large(ring) => ring,
            _ => unreachable!(),
        };
        let raw = to_exact_words(&(UBig::ONE << WORD_BITS_USIZE), ring.modulus.len());
        let x = Montgomery::from_large(MontgomeryLargeVal(raw), ring);
        assert!(!x.is_zero());
    }
}
