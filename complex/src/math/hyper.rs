//! Complex hyperbolic functions, built from the complex circular functions via the rotation
//! identities
//!
//! ```text
//!   sinh z = -i·sin(i·z)      asinh z = -i·asin(i·z)
//!   cosh z =  cos(i·z)        acosh z =  ±i·acos z       (sign of ± follows Im z)
//!   tanh z = -i·tan(i·z)      atanh z = -i·atan(i·z)
//! ```
//!
//! Each identity rotates the argument by `i` (an exact part swap `(x, y) → (−y, x)`), evaluates the
//! already correctly-rounded complex circular function, and rotates the result back
//! (`(u, v) → (v, −u)`). The rotations are sign-exact — they move existing digits, never round — so
//! the hyperbolic result carries the inner function's rounding certification unchanged; no separate
//! Ziv loop or guard precision is needed.
//!
//! The exactly-zero cases are handled explicitly with the Annex-G signed-zero values: the rotation
//! through `cos` would mis-sign `cosh`'s imaginary zero (the circular `cos`'s signed-product rule
//! applies to the *rotated* argument's swapped signs), and `tan`/`tanh` at zero has no exact shortcut
//! of its own (it would trip the Ziv limited-precision check for an unlimited-precision zero).

use dashu_base::Approximation;
use dashu_base::Sign;
use dashu_float::round::{ErrorBounds, Rounding};
use dashu_float::{ConstCache, FBig, FpError, Repr};
use dashu_int::Word;

use crate::cbig::CBig;
use crate::repr::{exact, reborrow_cache, CRounded, CfpResult, Context};

impl<R: ErrorBounds> Context<R> {
    /// Hyperbolic sine (context layer), correctly rounded via `sinh z = -i·sin(i·z)`.
    ///
    /// Special values: `sinh(±0 ± i·0) = ±0 + i·±0` (the signed zeros carry the input parts'
    /// signs); an infinite input maps to [`FpError::Indeterminate`].
    pub fn sinh<const B: Word>(
        &self,
        z: &CBig<R, B>,
        mut cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        if z.is_infinite() {
            return Err(FpError::Indeterminate);
        }
        if z.is_zero() {
            return Ok(exact(
                FBig::from_repr(Repr::zero_with_sign(z.re().sign()), self.float()),
                FBig::from_repr(Repr::zero_with_sign(z.im().sign()), self.float()),
            ));
        }
        self.assert_limited();
        let iz = CBig::new(-z.im().clone(), z.re().clone(), *self);
        Ok(rotate_neg_i(self.sin::<B>(&iz, reborrow_cache(&mut cache))?))
    }

    /// Hyperbolic cosine (context layer), correctly rounded via `cosh z = cos(i·z)`.
    ///
    /// Special values: `cosh(±0 ± i·0) = 1 ± i·0`, where the imaginary zero is `−0` iff the two
    /// parts are opposite-signed zeros (the signed product); an infinite input maps to
    /// [`FpError::Indeterminate`].
    pub fn cosh<const B: Word>(
        &self,
        z: &CBig<R, B>,
        mut cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        if z.is_infinite() {
            return Err(FpError::Indeterminate);
        }
        if z.is_zero() {
            let im = if z.re().sign() != z.im().sign() {
                Repr::zero_with_sign(Sign::Negative)
            } else {
                Repr::zero_with_sign(Sign::Positive)
            };
            return Ok(exact(
                FBig::from_repr(Repr::one(), self.float()),
                FBig::from_repr(im, self.float()),
            ));
        }
        self.assert_limited();
        let iz = CBig::new(-z.im().clone(), z.re().clone(), *self);
        self.cos::<B>(&iz, reborrow_cache(&mut cache))
    }

    /// Simultaneously compute `sinh z` and `cosh z` (context layer), sharing one evaluation of the
    /// inner `sin_cos(iz)`. Returns `(sinh_result, cosh_result)`, each an [`CfpResult`].
    pub fn sinh_cosh<const B: Word>(
        &self,
        z: &CBig<R, B>,
        mut cache: Option<&mut ConstCache>,
    ) -> (CfpResult<R, B>, CfpResult<R, B>) {
        if z.is_infinite() {
            return (Err(FpError::Indeterminate), Err(FpError::Indeterminate));
        }
        if z.is_zero() {
            let sinh = exact(
                FBig::from_repr(Repr::zero_with_sign(z.re().sign()), self.float()),
                FBig::from_repr(Repr::zero_with_sign(z.im().sign()), self.float()),
            );
            let cosh_im = if z.re().sign() != z.im().sign() {
                Repr::zero_with_sign(Sign::Negative)
            } else {
                Repr::zero_with_sign(Sign::Positive)
            };
            let cosh = exact(
                FBig::from_repr(Repr::one(), self.float()),
                FBig::from_repr(cosh_im, self.float()),
            );
            return (Ok(sinh), Ok(cosh));
        }
        self.assert_limited();
        let iz = CBig::new(-z.im().clone(), z.re().clone(), *self);
        let (sin_iz, cos_iz) = self.sin_cos::<B>(&iz, reborrow_cache(&mut cache));
        match (sin_iz, cos_iz) {
            (Ok(s), Ok(c)) => (Ok(rotate_neg_i(s)), Ok(c)),
            // an error in the shared evaluation fails both parts together.
            (Err(e), _) | (_, Err(e)) => (Err(e), Err(e)),
        }
    }

    /// Hyperbolic tangent (context layer), correctly rounded via `tanh z = -i·tan(i·z)`.
    ///
    /// Special values: `tanh(±0 ± i·0) = ±0 + i·±0`; an infinite input maps to
    /// [`FpError::Indeterminate`].
    pub fn tanh<const B: Word>(
        &self,
        z: &CBig<R, B>,
        mut cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        if z.is_infinite() {
            return Err(FpError::Indeterminate);
        }
        if z.is_zero() {
            return Ok(exact(
                FBig::from_repr(Repr::zero_with_sign(z.re().sign()), self.float()),
                FBig::from_repr(Repr::zero_with_sign(z.im().sign()), self.float()),
            ));
        }
        self.assert_limited();
        let iz = CBig::new(-z.im().clone(), z.re().clone(), *self);
        Ok(rotate_neg_i(self.tan::<B>(&iz, reborrow_cache(&mut cache))?))
    }

    /// Inverse hyperbolic sine (context layer), correctly rounded via `asinh z = -i·asin(i·z)`.
    ///
    /// An infinite input maps to [`FpError::Indeterminate`] (mirroring `asin`).
    pub fn asinh<const B: Word>(
        &self,
        z: &CBig<R, B>,
        mut cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        if z.is_infinite() {
            return Err(FpError::Indeterminate);
        }
        self.assert_limited();
        let iz = CBig::new(-z.im().clone(), z.re().clone(), *self);
        Ok(rotate_neg_i(self.asin::<B>(&iz, reborrow_cache(&mut cache))?))
    }

    /// Inverse hyperbolic cosine (context layer), correctly rounded via `acosh z = ±i·acos z`,
    /// where the sign follows `Im z` so the branch cut on `]−∞, 1]` lands on the correct side
    /// (a negative — including negative-zero — imaginary part selects `−i`, matching `acos`'s
    /// own signed-zero cut).
    ///
    /// An infinite input maps to [`FpError::Indeterminate`] (mirroring `acos`).
    pub fn acosh<const B: Word>(
        &self,
        z: &CBig<R, B>,
        mut cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        if z.is_infinite() {
            return Err(FpError::Indeterminate);
        }
        self.assert_limited();
        let acos_z = self.acos::<B>(z, reborrow_cache(&mut cache))?;
        if z.im().sign() == Sign::Negative {
            Ok(rotate_neg_i(acos_z))
        } else {
            Ok(rotate_pos_i(acos_z))
        }
    }

    /// Inverse hyperbolic tangent (context layer), correctly rounded via `atanh z = -i·atan(i·z)`.
    ///
    /// An infinite input maps to [`FpError::Indeterminate`] (mirroring `atan`).
    pub fn atanh<const B: Word>(
        &self,
        z: &CBig<R, B>,
        mut cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        if z.is_infinite() {
            return Err(FpError::Indeterminate);
        }
        self.assert_limited();
        let iz = CBig::new(-z.im().clone(), z.re().clone(), *self);
        Ok(rotate_neg_i(self.atan::<B>(&iz, reborrow_cache(&mut cache))?))
    }
}

impl<R: ErrorBounds, const B: Word> CBig<R, B> {
    /// Hyperbolic sine (convenience layer).
    ///
    /// # Panics
    ///
    /// Panics if the precision is unlimited or on an indeterminate special value.
    #[inline]
    pub fn sinh(&self) -> Self {
        self.context().unwrap_cfp(self.context().sinh(self, None))
    }

    /// Hyperbolic cosine (convenience layer).
    ///
    /// # Panics
    ///
    /// Panics if the precision is unlimited or on an indeterminate special value.
    #[inline]
    pub fn cosh(&self) -> Self {
        self.context().unwrap_cfp(self.context().cosh(self, None))
    }

    /// Simultaneously compute `(sinh z, cosh z)` (convenience layer).
    #[inline]
    pub fn sinh_cosh(&self) -> (Self, Self) {
        let (s, c) = self.context().sinh_cosh(self, None);
        (self.context().unwrap_cfp(s), self.context().unwrap_cfp(c))
    }

    /// Hyperbolic tangent (convenience layer).
    ///
    /// # Panics
    ///
    /// Panics if the precision is unlimited or on an indeterminate special value.
    #[inline]
    pub fn tanh(&self) -> Self {
        self.context().unwrap_cfp(self.context().tanh(self, None))
    }

    /// Inverse hyperbolic sine (convenience layer).
    ///
    /// # Panics
    ///
    /// Panics if the precision is unlimited or on an indeterminate special value.
    #[inline]
    pub fn asinh(&self) -> Self {
        self.context().unwrap_cfp(self.context().asinh(self, None))
    }

    /// Inverse hyperbolic cosine (convenience layer).
    ///
    /// # Panics
    ///
    /// Panics if the precision is unlimited or on an indeterminate special value.
    #[inline]
    pub fn acosh(&self) -> Self {
        self.context().unwrap_cfp(self.context().acosh(self, None))
    }

    /// Inverse hyperbolic tangent (convenience layer).
    ///
    /// # Panics
    ///
    /// Panics if the precision is unlimited or on an indeterminate special value.
    #[inline]
    pub fn atanh(&self) -> Self {
        self.context().unwrap_cfp(self.context().atanh(self, None))
    }
}

/// `-i·(u + iv) = v - i·u`: swap the parts and negate the new imaginary part. Sign-exact, so an
/// `Exact` result stays exact. For an inexact result the parts' rounding flags swap along with the
/// parts, and the negated part's direction flips (`AddOne ↔ SubOne`).
fn rotate_neg_i<R: ErrorBounds, const B: Word>(r: CRounded<R, B>) -> CRounded<R, B> {
    match r {
        Approximation::Exact(v) => {
            let (re, im) = v.into_parts();
            Approximation::Exact(CBig::from_parts(im, -re))
        }
        Approximation::Inexact(v, (r_re, r_im)) => {
            let (re, im) = v.into_parts();
            Approximation::Inexact(CBig::from_parts(im, -re), (r_im, neg_rounding(r_re)))
        }
    }
}

/// `+i·(u + iv) = -v + i·u`: swap the parts and negate the new real part.
fn rotate_pos_i<R: ErrorBounds, const B: Word>(r: CRounded<R, B>) -> CRounded<R, B> {
    match r {
        Approximation::Exact(v) => {
            let (re, im) = v.into_parts();
            Approximation::Exact(CBig::from_parts(-im, re))
        }
        Approximation::Inexact(v, (r_re, r_im)) => {
            let (re, im) = v.into_parts();
            Approximation::Inexact(CBig::from_parts(-im, re), (neg_rounding(r_im), r_re))
        }
    }
}

/// Negating a value flips the direction of its rounding adjustment (`AddOne ↔ SubOne`); see
/// `log`'s zero-path `-π` handling for the same reasoning.
fn neg_rounding(r: Rounding) -> Rounding {
    match r {
        Rounding::NoOp => Rounding::NoOp,
        Rounding::AddOne => Rounding::SubOne,
        Rounding::SubOne => Rounding::AddOne,
    }
}
