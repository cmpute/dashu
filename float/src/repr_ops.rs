//! Core trait impls for [`Repr`]: [`PartialEq`]/[`Eq`] (value equality — `+0`/`-0` and same-sign
//! infinities compare equal), [`Neg`], and exact [`Add`]/[`Sub`]/[`Mul`].
//!
//! A [`Repr`] carries no precision limit, so the arithmetic ops are lossless (no rounding). These
//! are the shared primitives the crate reaches for whenever it needs an exact intermediate — the
//! Ziv containment test, the correctly-rounded `Sum`, and the `FBig` multiply path.
//!
//! Each arithmetic operator's logic lives in the `&Repr`-by-`&Repr` primary impl; the val/ref
//! forwarders delegate to it without cloning (a `Repr`'s significand is heap-backed, so the ref/ref
//! form is the no-extra-allocation path). [`Mul`] saturates exponent overflow/underflow to the
//! signed infinity/zero sentinels so the operator is infallible; the precision-limited
//! [`Context`](crate::Context) multiply re-derives the [`FpError`] it needs from that saturated
//! result.

use core::cmp::Ordering;
use core::ops::{Add, Mul, Neg, Sub};

use crate::error::FpError;
use crate::repr::{Repr, Word};
use crate::utils::shl_digits;
use dashu_base::Sign;
use dashu_int::IBig;

impl<const B: Word> PartialEq for Repr<B> {
    /// Two representations are equal when they denote the same value. In particular `+0`
    /// and `-0` compare equal, as do two infinities of the same sign.
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        if self.significand.is_zero() && other.significand.is_zero() {
            let (self_inf, other_inf) = (self.is_infinite(), other.is_infinite());
            match (self_inf, other_inf) {
                (true, true) => self.sign() == other.sign(),
                (false, false) => true, // both are ±0
                _ => false,             // one is zero, the other is infinite
            }
        } else {
            self.significand == other.significand && self.exponent == other.exponent
        }
    }
}

impl<const B: Word> Eq for Repr<B> {}

impl<const B: Word> Neg for Repr<B> {
    type Output = Self;
    #[inline]
    fn neg(self) -> Self::Output {
        Repr::neg(self)
    }
}

/// Build the result of an exact sum or difference of two nonzero operands. An exact
/// cancellation is `+0` (IEEE 754 §6.3, round-to-nearest); it must not go through
/// [`Repr::new`], which would read a zero significand at a special-value exponent (`-1`,
/// `isize::MAX`, `isize::MIN`) back as `-0` or an infinity.
#[inline]
fn exact_sum_repr<const B: Word>(significand: IBig, exponent: isize) -> Repr<B> {
    if significand.is_zero() {
        Repr::zero()
    } else {
        Repr::new(significand, exponent)
    }
}

impl<const B: Word> Add<&Repr<B>> for &Repr<B> {
    type Output = Repr<B>;

    #[inline]
    fn add(self, rhs: &Repr<B>) -> Repr<B> {
        debug_assert!(self.is_finite());
        debug_assert!(rhs.is_finite());

        // Zero operands short-circuit so a `-0` operand's sentinel exponent (-1) can't bleed into
        // the result exponent — `precise_sum` (the `Sum` impl) relies on this. The aligned path
        // below would compute the same value but would rebuild via `Repr::new`, normalizing away
        // the operand's own representation.
        //
        // A sum of two zeros follows IEEE 754 §6.3 for a round-to-nearest context (a `Repr` has
        // no rounding mode of its own): `(-0) + (-0)` is `-0`, any other combination is `+0`.
        if self.significand.is_zero() {
            if rhs.significand.is_zero() {
                return Repr::zero_with_sign(Sign::from(self.is_neg_zero() && rhs.is_neg_zero()));
            }
            return rhs.clone();
        }
        if rhs.significand.is_zero() {
            return self.clone();
        }

        // Result exponent is min(lhs, rhs); shift the larger-exponent significand up (appending
        // trailing base-`B` zero-digits is lossless) and add. `IBig` add handles opposite signs.
        match self.exponent.cmp(&rhs.exponent) {
            Ordering::Equal => {
                exact_sum_repr(&self.significand + &rhs.significand, self.exponent)
            }
            Ordering::Greater => exact_sum_repr(
                shl_digits::<B>(&self.significand, self.exponent.abs_diff(rhs.exponent))
                    + &rhs.significand,
                rhs.exponent,
            ),
            Ordering::Less => exact_sum_repr(
                &self.significand
                    + shl_digits::<B>(&rhs.significand, rhs.exponent.abs_diff(self.exponent)),
                self.exponent,
            ),
        }
    }
}

impl<const B: Word> Add<&Repr<B>> for Repr<B> {
    type Output = Repr<B>;
    #[inline]
    fn add(self, rhs: &Repr<B>) -> Repr<B> {
        (&self) + rhs
    }
}
impl<const B: Word> Add<Repr<B>> for &Repr<B> {
    type Output = Repr<B>;
    #[inline]
    fn add(self, rhs: Repr<B>) -> Repr<B> {
        self + &rhs
    }
}
impl<const B: Word> Add<Repr<B>> for Repr<B> {
    type Output = Repr<B>;
    #[inline]
    fn add(self, rhs: Repr<B>) -> Repr<B> {
        (&self) + &rhs
    }
}

impl<const B: Word> Sub<&Repr<B>> for &Repr<B> {
    type Output = Repr<B>;

    #[inline]
    fn sub(self, rhs: &Repr<B>) -> Repr<B> {
        debug_assert!(self.is_finite());
        debug_assert!(rhs.is_finite());

        // Zero short-circuits: `x - 0 = x` (keep x), `0 - x = -x` (negate x). As with `Add`, this
        // keeps a zero operand's own representation rather than rebuilding via `Repr::new`.
        // A difference of two zeros is the sum `self + (-rhs)` (see `Add`): only `(-0) - (+0)`
        // is `-0`.
        if rhs.significand.is_zero() {
            if self.significand.is_zero() {
                return Repr::zero_with_sign(Sign::from(self.is_neg_zero() && rhs.is_pos_zero()));
            }
            return self.clone();
        }
        if self.significand.is_zero() {
            return rhs.clone().neg();
        }

        // Mirror `Add`: align to the smaller exponent, then subtract significands.
        match self.exponent.cmp(&rhs.exponent) {
            Ordering::Equal => {
                exact_sum_repr(&self.significand - &rhs.significand, self.exponent)
            }
            Ordering::Greater => exact_sum_repr(
                shl_digits::<B>(&self.significand, self.exponent.abs_diff(rhs.exponent))
                    - &rhs.significand,
                rhs.exponent,
            ),
            Ordering::Less => exact_sum_repr(
                &self.significand
                    - shl_digits::<B>(&rhs.significand, rhs.exponent.abs_diff(self.exponent)),
                self.exponent,
            ),
        }
    }
}

impl<const B: Word> Sub<&Repr<B>> for Repr<B> {
    type Output = Repr<B>;
    #[inline]
    fn sub(self, rhs: &Repr<B>) -> Repr<B> {
        (&self) - rhs
    }
}
impl<const B: Word> Sub<Repr<B>> for &Repr<B> {
    type Output = Repr<B>;
    #[inline]
    fn sub(self, rhs: Repr<B>) -> Repr<B> {
        self - &rhs
    }
}
impl<const B: Word> Sub<Repr<B>> for Repr<B> {
    type Output = Repr<B>;
    #[inline]
    fn sub(self, rhs: Repr<B>) -> Repr<B> {
        (&self) - &rhs
    }
}

impl<const B: Word> Mul<&Repr<B>> for &Repr<B> {
    type Output = Repr<B>;

    #[inline]
    fn mul(self, rhs: &Repr<B>) -> Repr<B> {
        debug_assert!(self.is_finite());
        debug_assert!(rhs.is_finite());

        let significand = &self.significand * &rhs.significand;
        if significand.is_zero() {
            // The product significand is `+0`; attach the XOR sign of the operands.
            return if self.sign() != rhs.sign() {
                Repr::neg_zero()
            } else {
                Repr::zero()
            };
        }
        let sign = self.sign() * rhs.sign();
        // Exponent = lhs + rhs; saturate an `isize` overflow to the signed infinity/zero sentinel
        // so the operator stays infallible (unreachable for real inputs — it needs operands with
        // exponents ~±2^62). `Context::mul` re-derives the `FpError` from this saturated result.
        let exponent = match self.exponent.checked_add(rhs.exponent) {
            Some(e) => e,
            None => {
                debug_assert!(
                    self.exponent.is_positive() == rhs.exponent.is_positive(),
                    "checked_add overflow with mixed-sign exponents is impossible"
                );
                return if self.exponent > 0 {
                    Repr::infinity_with_sign(sign)
                } else {
                    Repr::zero_with_sign(sign)
                };
            }
        };
        let repr = Repr::new(significand, exponent);
        match repr.check_finite_exponent() {
            Ok(()) => repr,
            Err(FpError::Overflow(s)) => Repr::infinity_with_sign(s),
            Err(FpError::Underflow(s)) => Repr::zero_with_sign(s),
            Err(_) => unreachable!(),
        }
    }
}

impl<const B: Word> Mul<&Repr<B>> for Repr<B> {
    type Output = Repr<B>;
    #[inline]
    fn mul(self, rhs: &Repr<B>) -> Repr<B> {
        (&self) * rhs
    }
}
impl<const B: Word> Mul<Repr<B>> for &Repr<B> {
    type Output = Repr<B>;
    #[inline]
    fn mul(self, rhs: Repr<B>) -> Repr<B> {
        self * &rhs
    }
}
impl<const B: Word> Mul<Repr<B>> for Repr<B> {
    type Output = Repr<B>;
    #[inline]
    fn mul(self, rhs: Repr<B>) -> Repr<B> {
        (&self) * &rhs
    }
}
