//! Operators for finding greatest common divisor.

use crate::{
    helper_macros::{
        debug_assert_zero, forward_ibig_binop_to_repr, forward_ibig_ubig_binop_to_repr,
        forward_ubig_binop_to_repr, forward_ubig_ibig_binop_to_repr,
    },
    ibig::IBig,
    ubig::UBig,
    Sign,
};
use dashu_base::ring::{ExtendedGcd, Gcd, PartialEuclid};
use dashu_base::UnsignedAbs;

forward_ubig_binop_to_repr!(impl Gcd, gcd);
macro_rules! impl_ubig_gcd_ext {
    ($repr0:ident, $repr1:ident) => {{
        let (r, s, t) = $repr0.gcd_ext($repr1);
        (UBig(r), IBig(s), IBig(t))
    }};
}
forward_ubig_binop_to_repr!(
    impl ExtendedGcd, gcd_ext -> (UBig, IBig, IBig),
    OutputGcd = UBig, OutputCoeff = IBig,
    impl_ubig_gcd_ext
);

macro_rules! impl_ibig_gcd {
    ($sign0:ident, $mag0:ident, $sign1:ident, $mag1:ident) => {{
        let _unused = ($sign0, $sign1);
        UBig($mag0.gcd($mag1))
    }};
}
macro_rules! impl_ibig_gcd_ext {
    ($sign0:ident, $mag0:ident, $sign1:ident, $mag1:ident) => {{
        let (r, s, t) = $mag0.gcd_ext($mag1);
        (UBig(r), $sign0 * IBig(s), $sign1 * IBig(t))
    }};
}
forward_ibig_binop_to_repr!(impl Gcd, gcd, Output = UBig, impl_ibig_gcd);
forward_ibig_binop_to_repr!(
    impl ExtendedGcd, gcd_ext -> (UBig, IBig, IBig),
    OutputGcd = UBig, OutputCoeff = IBig,
    impl_ibig_gcd_ext
);

forward_ubig_ibig_binop_to_repr!(impl Gcd, gcd, Output = UBig, impl_ibig_gcd);
forward_ibig_ubig_binop_to_repr!(impl Gcd, gcd, Output = UBig, impl_ibig_gcd);
forward_ubig_ibig_binop_to_repr!(impl ExtendedGcd, gcd_ext -> (UBig, IBig, IBig), OutputGcd = UBig, OutputCoeff = IBig, impl_ibig_gcd_ext);
forward_ibig_ubig_binop_to_repr!(impl ExtendedGcd, gcd_ext -> (UBig, IBig, IBig), OutputGcd = UBig, OutputCoeff = IBig, impl_ibig_gcd_ext);

/// Validate the preconditions and run the partial Euclidean kernel on the
/// unsigned magnitudes.
#[inline]
fn partial_euclid_checked(a: UBig, b: UBig, bound: &UBig) -> (UBig, UBig) {
    assert!(a > b, "partial_euclid requires a > b");
    assert!(a > *bound, "partial_euclid requires a > bound");
    let (prev, curr) = a.into_repr().partial_euclid(b.into_repr(), &bound.0);
    (UBig(prev), UBig(curr))
}

impl PartialEuclid<UBig> for UBig {
    /// Perform the Euclidean algorithm on `(self, rhs)` and stop at the first
    /// adjacent remainder pair `(prev, curr)` where `curr <= bound`, i.e.
    /// `prev > bound >= curr`. This is useful for Cornacchia's method, which
    /// inspects the remainder pair when the second element drops below
    /// `sqrt(m)`.
    ///
    /// # Examples
    /// ```
    /// use dashu_base::PartialEuclid;
    /// use dashu_int::UBig;
    ///
    /// // The Euclid sequence of (34889, 12125) is
    /// // 34889, 12125, 10639, 1486, 237, 64, 45, ...
    /// // with bound = 186 the first crossing pair is (237, 64)
    /// let a = UBig::from(34889u32);
    /// let b = UBig::from(12125u32);
    /// let bound = UBig::from(186u32);
    /// let (prev, curr) = a.partial_euclid(b, &bound);
    /// assert_eq!(prev, UBig::from(237u32));
    /// assert_eq!(curr, UBig::from(64u32));
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if `a <= b` or `a <= bound`.
    type Output = UBig;

    #[inline]
    fn partial_euclid(self, rhs: UBig, bound: &UBig) -> (UBig, UBig) {
        partial_euclid_checked(self, rhs, bound)
    }
}

impl PartialEuclid<&UBig> for UBig {
    type Output = UBig;
    #[inline]
    fn partial_euclid(self, rhs: &UBig, bound: &UBig) -> (UBig, UBig) {
        partial_euclid_checked(self, rhs.clone(), bound)
    }
}

impl PartialEuclid<UBig> for &UBig {
    type Output = UBig;
    #[inline]
    fn partial_euclid(self, rhs: UBig, bound: &UBig) -> (UBig, UBig) {
        partial_euclid_checked(self.clone(), rhs, bound)
    }
}

impl PartialEuclid<&UBig> for &UBig {
    type Output = UBig;
    #[inline]
    fn partial_euclid(self, rhs: &UBig, bound: &UBig) -> (UBig, UBig) {
        partial_euclid_checked(self.clone(), rhs.clone(), bound)
    }
}
/// Implement `PartialEuclid` (with `Output = UBig`) for the four
/// owned/reference combinations of a (receiver, rhs) magnitude pair. The
/// four paths convert the receiver / rhs into the owned `UBig` magnitude
/// (`UBig::from` is the identity, `UBig::clone` clones a reference,
/// `IBig::unsigned_abs` consumes an owned operand and
/// `UnsignedAbs::unsigned_abs` accepts both kinds of references).
macro_rules! impl_partial_euclid_magnitude_pair {
    ($self_ty:ident, $rhs_ty:ident, $self_owned:path, $self_ref:path, $rhs_owned:path, $rhs_ref:path) => {
        impl PartialEuclid<$rhs_ty> for $self_ty {
            type Output = UBig;

            #[inline]
            fn partial_euclid(self, rhs: $rhs_ty, bound: &UBig) -> (UBig, UBig) {
                partial_euclid_checked($self_owned(self), $rhs_owned(rhs), bound)
            }
        }

        impl PartialEuclid<&$rhs_ty> for $self_ty {
            type Output = UBig;

            #[inline]
            fn partial_euclid(self, rhs: &$rhs_ty, bound: &UBig) -> (UBig, UBig) {
                partial_euclid_checked($self_owned(self), $rhs_ref(rhs), bound)
            }
        }

        impl PartialEuclid<$rhs_ty> for &$self_ty {
            type Output = UBig;

            #[inline]
            fn partial_euclid(self, rhs: $rhs_ty, bound: &UBig) -> (UBig, UBig) {
                partial_euclid_checked($self_ref(self), $rhs_owned(rhs), bound)
            }
        }

        impl PartialEuclid<&$rhs_ty> for &$self_ty {
            type Output = UBig;

            #[inline]
            fn partial_euclid(self, rhs: &$rhs_ty, bound: &UBig) -> (UBig, UBig) {
                partial_euclid_checked($self_ref(self), $rhs_ref(rhs), bound)
            }
        }
    };
}

impl_partial_euclid_magnitude_pair!(
    UBig,
    IBig,
    UBig::from,
    UBig::clone,
    IBig::unsigned_abs,
    UnsignedAbs::unsigned_abs
);
impl_partial_euclid_magnitude_pair!(
    IBig,
    UBig,
    IBig::unsigned_abs,
    UnsignedAbs::unsigned_abs,
    UBig::from,
    UBig::clone
);
impl_partial_euclid_magnitude_pair!(
    IBig,
    IBig,
    IBig::unsigned_abs,
    UnsignedAbs::unsigned_abs,
    IBig::unsigned_abs,
    UnsignedAbs::unsigned_abs
);

mod repr {
    use super::*;
    use crate::{
        add,
        arch::word::{DoubleWord, Word},
        buffer::Buffer,
        cmp, div, gcd, memory,
        memory::MemoryAllocation,
        mul,
        primitive::{
            extend_word, locate_top_word_plus_one, shrink_dword, split_dword, PrimitiveSigned,
        },
        repr::{
            Repr,
            TypedRepr::{self, *},
            TypedReprRef::{self, *},
        },
    };
    use core::cmp::Ordering;

    impl<'l, 'r> Gcd<TypedReprRef<'r>> for TypedReprRef<'l> {
        type Output = Repr;

        fn gcd(self, rhs: TypedReprRef) -> Repr {
            match (self, rhs) {
                (RefSmall(dword0), RefSmall(dword1)) => Repr::from_dword(dword0.gcd(dword1)),
                (RefSmall(dword0), RefLarge(words1)) => gcd_large_dword(words1, dword0),
                (RefLarge(words0), RefSmall(dword1)) => gcd_large_dword(words0, dword1),
                (RefLarge(words0), RefLarge(words1)) => gcd_large(words0.into(), words1.into()),
            }
        }
    }

    impl<'l> Gcd<TypedRepr> for TypedReprRef<'l> {
        type Output = Repr;
        #[inline]
        fn gcd(self, rhs: TypedRepr) -> Self::Output {
            self.gcd(rhs.as_ref())
        }
    }

    impl<'r> Gcd<TypedReprRef<'r>> for TypedRepr {
        type Output = Repr;
        #[inline]
        fn gcd(self, rhs: TypedReprRef) -> Self::Output {
            self.as_ref().gcd(rhs)
        }
    }

    impl Gcd<TypedRepr> for TypedRepr {
        type Output = Repr;
        #[inline]
        fn gcd(self, rhs: TypedRepr) -> Self::Output {
            self.as_ref().gcd(rhs.as_ref())
        }
    }

    /// Perform gcd on a large number with a `DoubleWord`.
    #[inline]
    fn gcd_large_dword(buffer: &[Word], rhs: DoubleWord) -> Repr {
        if rhs == 0 {
            Repr::from_buffer(buffer.into())
        } else if let Some(word) = shrink_dword(rhs) {
            // reduce the large number by single word rhs
            let rem = div::rem_by_word(buffer, word);
            if rem == 0 {
                Repr::from_word(word)
            } else {
                Repr::from_word(rem.gcd(word))
            }
        } else {
            // reduce the large number by double word rhs
            let rem = div::rem_by_dword(buffer, rhs);
            if rem == 0 {
                Repr::from_dword(rhs)
            } else {
                Repr::from_dword(rem.gcd(rhs))
            }
        }
    }

    /// Perform gcd on two large numbers.
    #[inline]
    fn gcd_large(mut lhs: Buffer, mut rhs: Buffer) -> Repr {
        // make sure lhs > rhs
        match cmp::cmp_in_place(&lhs, &rhs) {
            Ordering::Greater => {}
            Ordering::Equal => return Repr::from_buffer(lhs),
            Ordering::Less => core::mem::swap(&mut lhs, &mut rhs),
        };

        let mut allocation =
            MemoryAllocation::new(gcd::memory_requirement_exact(lhs.len(), rhs.len()));

        let (len, swapped) = gcd::gcd_in_place(&mut lhs, &mut rhs, &mut allocation.memory());
        if swapped {
            rhs.truncate(len);
            Repr::from_buffer(rhs)
        } else {
            lhs.truncate(len);
            Repr::from_buffer(lhs)
        }
    }

    /// Shared body for the `PartialEuclid` implementations on two double
    /// words.
    fn partial_euclid_dwords(
        dword0: DoubleWord,
        dword1: DoubleWord,
        bound: DoubleWord,
    ) -> (Repr, Repr) {
        let (mut x, mut y) = (dword0, dword1);
        while y > bound {
            let next = x % y;
            (x, y) = (y, next);
        }
        (Repr::from_dword(x), Repr::from_dword(y))
    }

    /// Shared body for the `PartialEuclid` implementations on a large number
    /// with a double-word rhs.
    fn partial_euclid_large_dword(
        buffer: Buffer,
        dword1: DoubleWord,
        bound: TypedReprRef<'_>,
    ) -> (Repr, Repr) {
        match bound {
            // a bound above the double word range is above rhs too, so the
            // first pair (lhs, rhs) is already the answer
            RefLarge(_) => (Repr::from_buffer(buffer), Repr::from_dword(dword1)),
            RefSmall(bound) => {
                if dword1 <= bound {
                    // the first pair (lhs, rhs) is already the crossing pair
                    return (Repr::from_buffer(buffer), Repr::from_dword(dword1));
                }
                // one exact step with the large number, then the pair stays
                // in the double word range (all following values are < rhs)
                let r = match shrink_dword(dword1) {
                    Some(word) => extend_word(div::rem_by_word(&buffer, word)),
                    None => div::rem_by_dword(&buffer, dword1),
                };
                partial_euclid_dwords(dword1, r, bound)
            }
        }
    }

    /// Shared body for the `PartialEuclid` implementations on two large
    /// numbers.
    fn partial_euclid_large(
        mut lhs: Buffer,
        mut rhs: Buffer,
        bound: TypedReprRef<'_>,
    ) -> (Repr, Repr) {
        debug_assert!(cmp::cmp_in_place(&lhs, &rhs).is_gt());
        // spill a small bound into a stack buffer, so that the kernel can
        // access the bound as a word slice
        let bound_storage;
        let bound_words: &[Word] = match bound {
            RefLarge(words) => words,
            RefSmall(dword) => {
                let (lo, hi) = split_dword(dword);
                bound_storage = [lo, hi];
                &bound_storage[..locate_top_word_plus_one(&bound_storage)]
            }
        };

        let mut allocation =
            MemoryAllocation::new(gcd::memory_requirement_exact(lhs.len(), rhs.len()));
        let (prev_len, curr_len, curr_in_rhs) =
            gcd::partial_gcd_in_place(&mut lhs, &mut rhs, bound_words, &mut allocation.memory());
        if curr_in_rhs {
            rhs.truncate(curr_len);
            lhs.truncate(prev_len);
            (Repr::from_buffer(lhs), Repr::from_buffer(rhs))
        } else {
            lhs.truncate(curr_len);
            rhs.truncate(prev_len);
            (Repr::from_buffer(rhs), Repr::from_buffer(lhs))
        }
    }

    impl PartialEuclid<TypedRepr> for TypedRepr {
        type Output = Repr;

        #[inline]
        fn partial_euclid(self, rhs: TypedRepr, bound: &Repr) -> (Repr, Repr) {
            let bound = bound.as_typed();
            match (self, rhs) {
                (Small(dword0), Small(dword1)) => {
                    let bound = match bound {
                        RefSmall(dword) => dword,
                        RefLarge(_) => unreachable!("bound < lhs fits in a double word"),
                    };
                    partial_euclid_dwords(dword0, dword1, bound)
                }
                (Large(buffer0), Small(dword1)) => {
                    partial_euclid_large_dword(buffer0, dword1, bound)
                }
                (Large(buffer0), Large(buffer1)) => partial_euclid_large(buffer0, buffer1, bound),
                (Small(_), Large(_)) => unreachable!("lhs > rhs is guaranteed by the caller"),
            }
        }
    }

    impl<'r> PartialEuclid<TypedReprRef<'r>> for TypedRepr {
        type Output = Repr;

        #[inline]
        fn partial_euclid(self, rhs: TypedReprRef<'r>, bound: &Repr) -> (Repr, Repr) {
            let bound = bound.as_typed();
            match (self, rhs) {
                (Small(dword0), RefSmall(dword1)) => {
                    let bound = match bound {
                        RefSmall(dword) => dword,
                        RefLarge(_) => unreachable!("bound < lhs fits in a double word"),
                    };
                    partial_euclid_dwords(dword0, dword1, bound)
                }
                (Large(buffer0), RefSmall(dword1)) => {
                    partial_euclid_large_dword(buffer0, dword1, bound)
                }
                (Large(buffer0), RefLarge(words1)) => {
                    partial_euclid_large(buffer0, words1.into(), bound)
                }
                (Small(_), RefLarge(_)) => unreachable!("lhs > rhs is guaranteed by the caller"),
            }
        }
    }

    impl<'l> PartialEuclid<TypedRepr> for TypedReprRef<'l> {
        type Output = Repr;

        #[inline]
        fn partial_euclid(self, rhs: TypedRepr, bound: &Repr) -> (Repr, Repr) {
            let bound = bound.as_typed();
            match (self, rhs) {
                (RefSmall(dword0), Small(dword1)) => {
                    let bound = match bound {
                        RefSmall(dword) => dword,
                        RefLarge(_) => unreachable!("bound < lhs fits in a double word"),
                    };
                    partial_euclid_dwords(dword0, dword1, bound)
                }
                (RefLarge(words0), Small(dword1)) => {
                    partial_euclid_large_dword(words0.into(), dword1, bound)
                }
                (RefLarge(words0), Large(buffer1)) => {
                    partial_euclid_large(words0.into(), buffer1, bound)
                }
                (RefSmall(_), Large(_)) => unreachable!("lhs > rhs is guaranteed by the caller"),
            }
        }
    }

    impl<'l, 'r> PartialEuclid<TypedReprRef<'r>> for TypedReprRef<'l> {
        type Output = Repr;

        #[inline]
        fn partial_euclid(self, rhs: TypedReprRef<'r>, bound: &Repr) -> (Repr, Repr) {
            let bound = bound.as_typed();
            match (self, rhs) {
                (RefSmall(dword0), RefSmall(dword1)) => {
                    let bound = match bound {
                        RefSmall(dword) => dword,
                        RefLarge(_) => unreachable!("bound < lhs fits in a double word"),
                    };
                    partial_euclid_dwords(dword0, dword1, bound)
                }
                (RefLarge(words0), RefSmall(dword1)) => {
                    partial_euclid_large_dword(words0.into(), dword1, bound)
                }
                (RefLarge(words0), RefLarge(words1)) => {
                    partial_euclid_large(words0.into(), words1.into(), bound)
                }
                (RefSmall(_), RefLarge(_)) => unreachable!("lhs > rhs is guaranteed by the caller"),
            }
        }
    }

    impl<'l, 'r> ExtendedGcd<TypedReprRef<'r>> for TypedReprRef<'l> {
        type OutputCoeff = Repr;
        type OutputGcd = Repr;

        fn gcd_ext(self, rhs: TypedReprRef<'r>) -> (Repr, Repr, Repr) {
            match (self, rhs) {
                (RefSmall(dword0), RefSmall(dword1)) => gcd_ext_dword(dword0, dword1),
                (RefLarge(words0), RefSmall(dword1)) => gcd_ext_large_dword(words0.into(), dword1),
                (RefSmall(dword0), RefLarge(words1)) => {
                    let (g, s, t) = gcd_ext_large_dword(words1.into(), dword0);
                    (g, t, s)
                }
                (RefLarge(words0), RefLarge(words1)) => gcd_ext_large(words0.into(), words1.into()),
            }
        }
    }

    impl<'r> ExtendedGcd<TypedReprRef<'r>> for TypedRepr {
        type OutputCoeff = Repr;
        type OutputGcd = Repr;

        fn gcd_ext(self, rhs: TypedReprRef<'r>) -> (Repr, Repr, Repr) {
            match (self, rhs) {
                (Small(dword0), RefSmall(dword1)) => gcd_ext_dword(dword0, dword1),
                (Large(buffer0), RefSmall(dword1)) => gcd_ext_large_dword(buffer0, dword1),
                (Small(dword0), RefLarge(words1)) => {
                    let (g, s, t) = gcd_ext_large_dword(words1.into(), dword0);
                    (g, t, s)
                }
                (Large(buffer0), RefLarge(words1)) => gcd_ext_large(buffer0, words1.into()),
            }
        }
    }

    impl<'l> ExtendedGcd<TypedRepr> for TypedReprRef<'l> {
        type OutputCoeff = Repr;
        type OutputGcd = Repr;

        fn gcd_ext(self, rhs: TypedRepr) -> (Repr, Repr, Repr) {
            match (self, rhs) {
                (RefSmall(dword0), Small(dword1)) => gcd_ext_dword(dword0, dword1),
                (RefLarge(words0), Small(dword1)) => gcd_ext_large_dword(words0.into(), dword1),
                (RefSmall(dword0), Large(buffer1)) => {
                    let (g, s, t) = gcd_ext_large_dword(buffer1, dword0);
                    (g, t, s)
                }
                (RefLarge(words0), Large(buffer1)) => gcd_ext_large(words0.into(), buffer1),
            }
        }
    }

    impl ExtendedGcd<TypedRepr> for TypedRepr {
        type OutputCoeff = Repr;
        type OutputGcd = Repr;

        #[inline]
        fn gcd_ext(self, rhs: TypedRepr) -> (Repr, Repr, Repr) {
            match (self, rhs) {
                (Small(dword0), Small(dword1)) => gcd_ext_dword(dword0, dword1),
                (Large(buffer0), Small(dword1)) => gcd_ext_large_dword(buffer0, dword1),
                (Small(dword0), Large(buffer1)) => {
                    let (g, s, t) = gcd_ext_large_dword(buffer1, dword0);
                    (g, t, s)
                }
                (Large(buffer0), Large(buffer1)) => gcd_ext_large(buffer0, buffer1),
            }
        }
    }

    #[inline]
    fn gcd_ext_dword(lhs: DoubleWord, rhs: DoubleWord) -> (Repr, Repr, Repr) {
        let (g, s, t) = lhs.gcd_ext(rhs);
        let (s_sign, s_mag) = s.to_sign_magnitude();
        let (t_sign, t_mag) = t.to_sign_magnitude();
        (
            Repr::from_dword(g),
            Repr::from_dword(s_mag).with_sign(s_sign),
            Repr::from_dword(t_mag).with_sign(t_sign),
        )
    }

    /// Perform extended gcd on a large number with a `Word`.
    #[inline]
    fn gcd_ext_large_dword(mut buffer: Buffer, rhs: DoubleWord) -> (Repr, Repr, Repr) {
        if rhs == 0 {
            (Repr::from_buffer(buffer), Repr::one(), Repr::zero())
        } else if let Some(word) = shrink_dword(rhs) {
            // reduce the large number by single word rhs
            let (g, a, b_sign) = gcd::gcd_ext_word(&mut buffer, word);
            let (a_sign, a_mag) = a.to_sign_magnitude();
            (
                Repr::from_word(g),
                Repr::from_word(a_mag).with_sign(a_sign),
                Repr::from_buffer(buffer).with_sign(b_sign),
            )
        } else {
            let (g, a, b_sign) = gcd::gcd_ext_dword(&mut buffer, rhs);
            let (a_sign, a_mag) = a.to_sign_magnitude();
            (
                Repr::from_dword(g),
                Repr::from_dword(a_mag).with_sign(a_sign),
                Repr::from_buffer(buffer).with_sign(b_sign),
            )
        }
    }

    /// Perform extended gcd on two large numbers.
    #[inline]
    fn gcd_ext_large(mut lhs: Buffer, mut rhs: Buffer) -> (Repr, Repr, Repr) {
        // make sure lhs > rhs
        let swapped = match cmp::cmp_in_place(&lhs, &rhs) {
            Ordering::Greater => false,
            Ordering::Equal => return (Repr::from_buffer(lhs), Repr::one(), Repr::zero()),
            Ordering::Less => {
                core::mem::swap(&mut lhs, &mut rhs);
                true
            }
        };
        let (lhs_len, rhs_len) = (lhs.len(), rhs.len());

        // allocate memory
        let clone_mem = memory::array_layout::<Word>(lhs_len + rhs_len);
        let gcd_mem = gcd::memory_requirement_ext_exact(lhs_len, rhs_len);
        let post_mem = memory::add_layout(
            // temporary space to store residue
            memory::array_layout::<Word>(lhs_len + rhs_len),
            memory::max_layout(
                // memory required for post processing: one multiplication + one division.
                //
                // The multiplication is rhs * b, where the coefficient b can have any
                // length up to lhs_len: its exact shape is not known in advance, and the
                // multiplication budget is not monotone in the operand lengths.
                mul::memory_chain_budget_envelope(lhs_len + rhs_len, rhs_len),
                // The division is by lhs, with a dividend of at most lhs_len + rhs_len + 1
                // words.
                div::memory_requirement_exact(lhs_len + rhs_len + 1, lhs_len),
            ),
        );
        let mut allocation = MemoryAllocation::new(memory::add_layout(
            clone_mem,
            memory::max_layout(gcd_mem, post_mem),
        ));
        let mut memory = allocation.memory();

        // copy oprands for post processing
        let (lhs_clone, mut memory) = memory.allocate_slice_copy(&lhs);
        let (rhs_clone, mut memory) = memory.allocate_slice_copy(&rhs);

        // actual computation
        let (g_len, b_len, b_sign) = gcd::gcd_ext_in_place(&mut lhs, &mut rhs, &mut memory);

        // the result from the internal function is g = gcd(lhs, rhs), b s.t g = b*rhs mod lhs
        // post processing: a = (g - rhs * b) / lhs
        rhs.truncate(g_len);
        let g = rhs;
        lhs.truncate(b_len);
        let b = lhs;

        // residue = g - rhs * b
        let brhs_len = rhs_clone.len() + b.len();
        let (residue, mut memory) = memory.allocate_slice_fill(brhs_len + 1, 0);
        mul::multiply(&mut residue[..brhs_len], rhs_clone, &b, &mut memory);
        match b_sign {
            Sign::Negative => {
                *residue.last_mut().unwrap() = add::add_in_place(residue, &g) as Word;
            }
            Sign::Positive => {
                debug_assert_zero!(add::sub_in_place(residue, &g));
            }
        };

        // a = residue / lhs (an exact division)
        //
        // When `lhs` is a multiple of `rhs`, `a` is zero and `residue` is
        // shorter than `lhs`. The division helper requires the dividend to be
        // at least as long as the divisor, so handle that case directly instead
        // of calling it with too short a dividend.
        if locate_top_word_plus_one(residue) < lhs_len {
            debug_assert!(residue.iter().all(|&w| w == 0));
            let g = Repr::from_buffer(g);
            let b = Repr::from_buffer(b).with_sign(b_sign);
            if swapped {
                return (g, b, Repr::zero());
            } else {
                return (g, Repr::zero(), b);
            }
        }

        let (shift, fast_div_top) = div::normalize(lhs_clone);
        let overflow =
            div::div_rem_unshifted_in_place(residue, lhs_clone, shift, fast_div_top, &mut memory);
        let mut a = Buffer::from(&residue[lhs_len..]);
        debug_assert_eq!(residue[0], 0); // this division is an exact division
        if overflow > 0 {
            a.push(overflow);
        }

        let g = Repr::from_buffer(g);
        let a = Repr::from_buffer(a).with_sign(-b_sign);
        let b = Repr::from_buffer(b).with_sign(b_sign);
        if swapped {
            (g, b, a)
        } else {
            (g, a, b)
        }
    }
}
