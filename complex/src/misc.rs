//! Decomposition and miscellaneous operations: `neg`, `conj`, `proj`, `mul_i`, `norm`, `arg`.

use crate::cbig::CBig;
use crate::repr::{exact, CfpResult, Context};
use core::ops::Neg;
use dashu_base::Sign;
use dashu_float::round::{ErrorBounds, Round};
use dashu_float::{FBig, FpResult, Repr};
use dashu_int::Word;

/// Guard digits (base-B) used by `norm` — well-conditioned (sum of squares, no cancellation), so a
/// small fixed guard comfortably settles the accumulated rounding of two squarings and an add.
const NORM_GUARD: usize = 8;

impl<R: Round, const B: Word> CBig<R, B> {
    /// The complex conjugate `x - iy`. Exact (sign flip of the imaginary part, including `-0`/`-inf`).
    #[inline]
    pub fn conj(&self) -> Self {
        self.context.unwrap_cfp(self.context.conj(self))
    }

    /// Project onto the Riemann sphere (`proj`): any part-infinite value maps to `+∞ + i·0` (the
    /// imaginary zero carrying the sign of the original imaginary part); finite values are unchanged.
    #[inline]
    pub fn proj(&self) -> Self {
        self.context.unwrap_cfp(self.context.proj(self))
    }

    /// Multiply by `±i` (exact rotation): `×i` maps `(re, im) -> (-im, re)`, `×(-i)` maps
    /// `(re, im) -> (im, -re)`.
    #[inline]
    pub fn mul_i(&self, negative: bool) -> Self {
        self.context.unwrap_cfp(self.context.mul_i(self, negative))
    }

    /// The squared modulus `re² + im²` (a real [`FBig`]). Cheap and near-exact — it avoids the
    /// `sqrt` of [`CBig::abs`]. Matches num-complex's `norm_sqr`.
    #[inline]
    pub fn norm(&self) -> FBig<R, B> {
        self.context.float().unwrap_fp(self.context.norm(self))
    }
}

impl<R: Round, const B: Word> Neg for CBig<R, B> {
    type Output = CBig<R, B>;
    #[inline]
    fn neg(self) -> Self::Output {
        self.context().unwrap_cfp(self.context().neg(&self))
    }
}

impl<R: Round, const B: Word> Neg for &CBig<R, B> {
    type Output = CBig<R, B>;
    #[inline]
    fn neg(self) -> Self::Output {
        self.context().unwrap_cfp(self.context().neg(self))
    }
}

impl<R: Round> Context<R> {
    /// Negate under this context (context layer). Exact.
    pub fn neg<const B: Word>(&self, z: &CBig<R, B>) -> CfpResult<R, B> {
        Ok(exact(
            FBig::from_repr(-z.re.clone(), self.float()),
            FBig::from_repr(-z.im.clone(), self.float()),
        ))
    }

    /// Complex conjugate under this context (context layer). Exact.
    pub fn conj<const B: Word>(&self, z: &CBig<R, B>) -> CfpResult<R, B> {
        Ok(exact(
            FBig::from_repr(z.re.clone(), self.float()),
            FBig::from_repr(-z.im.clone(), self.float()),
        ))
    }

    /// Riemann projection under this context (context layer). Exact.
    pub fn proj<const B: Word>(&self, z: &CBig<R, B>) -> CfpResult<R, B> {
        if z.is_infinite() {
            // +∞ on the real part; the imaginary zero carries the sign of the original imag part.
            let im = if z.im().sign() == Sign::Negative {
                Repr::neg_zero()
            } else {
                Repr::zero()
            };
            Ok(exact(
                FBig::from_repr(Repr::infinity(), self.float()),
                FBig::from_repr(im, self.float()),
            ))
        } else {
            Ok(exact(
                FBig::from_repr(z.re.clone(), self.float()),
                FBig::from_repr(z.im.clone(), self.float()),
            ))
        }
    }

    /// Multiply by `±i` under this context (context layer). Exact rotation.
    pub fn mul_i<const B: Word>(&self, z: &CBig<R, B>, negative: bool) -> CfpResult<R, B> {
        let (re, im) = if negative {
            // ×(-i): (x, y) -> (y, -x)
            (z.im.clone(), -z.re.clone())
        } else {
            // ×i: (x, y) -> (-y, x)
            (-z.im.clone(), z.re.clone())
        };
        Ok(exact(FBig::from_repr(re, self.float()), FBig::from_repr(im, self.float())))
    }

    /// The squared modulus `re² + im²` (context layer). Near-exact; returns `+∞` for an infinite
    /// input and propagates overflow to a signed infinity via the float `unwrap_fp` policy.
    pub fn norm<const B: Word>(&self, z: &CBig<R, B>) -> FpResult<FBig<R, B>> {
        if z.is_infinite() {
            return Ok(dashu_base::Approximation::Exact(FBig::from_repr(
                Repr::infinity(),
                self.float(),
            )));
        }
        // `work_context` (not `guard`): at unlimited precision `sqr`/`add` are exact, so `norm`
        // is too — it shouldn't panic or round there.
        let gctx = self.work_context(NORM_GUARD);
        let re2 = gctx.unwrap_fp(gctx.sqr(z.re()));
        let im2 = gctx.unwrap_fp(gctx.sqr(z.im()));
        let n = gctx.unwrap_fp(gctx.add(re2.repr(), im2.repr()));
        Ok(n.with_precision(self.precision()))
    }
}

impl<R: ErrorBounds> Context<R> {
    /// The modulus `|z| = hypot(re, im)` (context layer), correctly rounded. Returns `+∞` for an
    /// infinite input. `abs` is a single real operation, so it delegates directly to
    /// [`dashu_float::Context::hypot`] (itself Ziv-correctly-rounded at the target precision) —
    /// computing at `p + guard` and re-rounding would be a *double* rounding that can break correct
    /// rounding.
    ///
    /// # Panics
    ///
    /// Panics if the precision is unlimited.
    pub fn abs<const B: Word>(&self, z: &CBig<R, B>) -> FpResult<FBig<R, B>> {
        // Assert limited up front to keep the "transcendentals reject unlimited" contract — the
        // float `hypot` would otherwise short-circuit unlimited to an exact value.
        self.assert_limited();
        self.float().hypot(z.re(), z.im())
    }

    /// The argument `atan2(im, re)` (context layer). Delegates to `dashu-float`'s Annex-G `atan2`;
    /// the cache threads into it (the convenience layer passes `None`).
    pub fn arg<const B: Word>(
        &self,
        z: &CBig<R, B>,
        cache: Option<&mut dashu_float::ConstCache>,
    ) -> FpResult<FBig<R, B>> {
        self.float().atan2(z.im(), z.re(), cache)
    }
}

impl<R: ErrorBounds, const B: Word> CBig<R, B> {
    /// The modulus `|z| = sqrt(re² + im²)` (a real [`FBig`]). A thin composition over
    /// [`dashu_float::Context::hypot`] (the overflow-safe scaled sum-of-squares, Ziv-correctly
    /// rounded), evaluated at guard precision and re-rounded.
    ///
    /// # Panics
    ///
    /// Panics if the precision is unlimited.
    #[inline]
    pub fn abs(&self) -> FBig<R, B> {
        self.context.float().unwrap_fp(self.context.abs(self))
    }

    /// The argument (phase) `atan2(im, re) ∈ ]-π, π]`. The branch cut lies on `]−∞, 0]`; signed zero
    /// and infinities are handled per the C99 Annex G `atan2` table (reused from `dashu-float`).
    #[inline]
    pub fn arg(&self) -> FBig<R, B> {
        self.context.float().unwrap_fp(self.context.arg(self, None))
    }
}
