//! Complex trigonometric functions via the real–imaginary decomposition, reusing `dashu-float`'s
//! real `sin`/`cos` and cancellation-free `sinh`/`cosh` — plus their ×π variants on the real
//! `sin_cos_pi`/`sinh_cosh_pi`.
//!
//! `sin(x+iy) = sin x·cosh y + i·cos x·sinh y`, `cos(x+iy) = cos x·cosh y − i·sin x·sinh y`. This
//! form avoids the `exp(±iz)` identity's exponential blow-up for large `|Im z|`.

use crate::ball::CBall;
use crate::cbig::CBig;
use crate::repr::{combine_parts, reborrow_cache, CfpResult, Context};
use dashu_base::{Approximation, EstimatedLog2};
use dashu_float::round::ErrorBounds;
use dashu_float::{Ball, ConstCache, Context as FloatCtxt, FBig, FpError, Repr};
use dashu_int::{IBig, Word};

/// Guard digits (base-B) for the forward trig. Composes real `sin_cos` + `sinh_cosh` + two
/// products; the cancellation near the trig zeros is absorbed by the re-round.
const TRIG_GUARD: usize = 16;

impl<R: ErrorBounds> Context<R> {
    /// Simultaneously compute `sin z` and `cos z` (context layer), correctly rounded via a shared
    /// Ziv loop. Returns `(sin, cos)` each as a [`CfpResult`]. An infinite input maps to
    /// [`FpError::Indeterminate`] (the C99 NaN cases).
    pub fn sin_cos<const B: Word>(
        &self,
        z: &CBig<R, B>,
        mut cache: Option<&mut ConstCache>,
    ) -> (CfpResult<R, B>, CfpResult<R, B>) {
        if z.is_infinite() {
            return (Err(FpError::Indeterminate), Err(FpError::Indeterminate));
        }
        if z.is_zero() {
            let (re, im) = (z.re(), z.im());
            // sin(x+iy) = sinx·coshy + i·cosx·sinhy: at ±0 the parts carry the input zeros' signs
            // (sin(±0) = ±0, sinh(±0) = ±0, cos(±0) = cosh(±0) = 1), so e.g. `csin(-0 + i·0) = -0 + i·0`.
            let sin = crate::repr::exact(
                FBig::from_repr(Repr::zero_with_sign(re.sign()), self.float()),
                FBig::from_repr(Repr::zero_with_sign(im.sign()), self.float()),
            );
            // cos(x+iy) = cosx·coshy − i·sinx·sinhy: real = 1; the imaginary part is the signed
            // product `x·y` (`−0` iff the two parts are opposite-signed zeros) — the Annex-G table
            // value, which differs from the naive `−sinx·sinhy` propagation (`ccos(-0 + i·0) = 1 - i·0`).
            let cos_im = re.sign() * im.sign(); // Annex G: negative iff the signs differ
            let cos = crate::repr::exact(
                FBig::from_repr(Repr::one(), self.float()),
                FBig::from_repr(Repr::zero_with_sign(cos_im), self.float()),
            );
            return (Ok(sin), Ok(cos));
        }

        // `sin z = sinx·coshy + i·cosx·sinhy`, `cos z = cosx·coshy − i·sinx·sinhy`. The four
        // products share one evaluation of the real `sin_cos`/`sinh_cosh` (each correctly-rounded
        // at the working precision, folded to one work-ulp by `from_rounded`) and are tracked by
        // the ball product rule — the radius is mechanical, so the cancellation near the trig
        // zeros prices itself. A single 4-part Ziv loop certifies all of `sin` and `cos`
        // together; the entry is exact, so the input-error folds are all zero.
        let p = self.precision();
        let parts = self.ziv(TRIG_GUARD, |guard| {
            let pw = p + guard;
            let gctx = FloatCtxt::<R>::new(pw);
            let cb = CBall::from_parts(z.re(), z.im(), pw);
            let (sinx, cosx) = gctx.sin_cos(&cb.re.mid, reborrow_cache(&mut cache));
            let mut sx = Ball::from_rounded(sinx?.map(FBig::into_repr), pw);
            let mut cx = Ball::from_rounded(cosx?.map(FBig::into_repr), pw);
            // the kernels run on the midpoints: the seed rounding of an over-precise input
            // propagates (|Δsin|, |Δcos| ≤ |δx|; |Δsinh|, |Δcosh| ≤ 2·‖cosh ball‖·e^{δy}·|δy|)
            sx.add_error(cb.re.rad);
            cx.add_error(cb.re.rad);
            let (sinhy, coshy) = gctx.sinh_cosh(&cb.im.mid, reborrow_cache(&mut cache));
            let mut shy = Ball::from_rounded(sinhy?.map(FBig::into_repr), pw);
            let mut chy = Ball::from_rounded(coshy?.map(FBig::into_repr), pw);
            let y_fold = chy.mag().mul(&cb.im.rad.exp_upper()).mul(&cb.im.rad).mul2();
            shy.add_error(y_fold);
            chy.add_error(y_fold);
            let sin_re = sx.mul(&chy, pw)?;
            let sin_im = cx.mul(&shy, pw)?;
            let cos_re = cx.mul(&chy, pw)?;
            let cos_im = -sx.mul(&shy, pw)?; // cos z's imaginary part is −sinx·sinhy
            Ok([
                sin_re.to_value_radius(&gctx),
                sin_im.to_value_radius(&gctx),
                cos_re.to_value_radius(&gctx),
                cos_im.to_value_radius(&gctx),
            ])
        });
        let [sin_re, sin_im, cos_re, cos_im] = match parts {
            Ok(arr) => arr,
            // an overflow (e.g. `cosh` of a huge imaginary part) fails both sin and cos together.
            Err(e) => return (Err(e), Err(e)),
        };
        (Ok(combine_parts(sin_re, sin_im)), Ok(combine_parts(cos_re, cos_im)))
    }

    /// Complex sine (context layer).
    #[inline]
    pub fn sin<const B: Word>(
        &self,
        z: &CBig<R, B>,
        cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        self.sin_cos(z, cache).0
    }

    /// Complex cosine (context layer).
    #[inline]
    pub fn cos<const B: Word>(
        &self,
        z: &CBig<R, B>,
        cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        self.sin_cos(z, cache).1
    }

    /// Complex tangent (context layer), correctly rounded via a Ziv loop, using the cancellation-free
    /// double-angle identity
    ///
    /// `tan(x+iy) = (sin 2x + i·sinh 2y) / (cos 2x + cosh 2y)`.
    ///
    /// The denominator `cos 2x + cosh 2y` is a sum of a bounded term (`cos 2x ∈ [−1, 1]`) and a
    /// term `≥ 1` (`cosh 2y`), so it never cancels to a *true* zero — unlike `sin z / cos z`, whose
    /// `sin·conj(cos)` real part cancels from `~cosh²y` down to `O(1)` for large `|Im z|`. The result
    /// is accurate for all finite `|Im z|`; the only small-denominator points are the real-axis poles
    /// (`y = 0, x = π/2 + kπ`), where the large value is genuine, not an artifact — near them the
    /// *computed* sum can still round onto an exact zero (a precision artifact), which retries at
    /// higher guard rather than dividing (see the collapsed-denominator guard below).
    pub fn tan<const B: Word>(
        &self,
        z: &CBig<R, B>,
        mut cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        if z.is_infinite() {
            // An infinite input maps to Indeterminate (the C99 NaN case), like the other complex
            // transcendentals — not the float layer's InfiniteInput.
            return Err(FpError::Indeterminate);
        }
        if z.is_zero() {
            let (re, im) = (z.re(), z.im());
            // tan(x+iy) = sin(x+iy)/cos(x+iy); at ±0 the parts carry the input zeros' signs, like
            // sin(±0) = ±0 — so ctan(-0 + i·0) = -0 + i·0. (Also bypasses the Ziv loop, which
            // rejects unlimited precision, e.g. `CBig::ZERO.tan()`.)
            return Ok(crate::repr::exact(
                FBig::from_repr(Repr::zero_with_sign(re.sign()), self.float()),
                FBig::from_repr(Repr::zero_with_sign(im.sign()), self.float()),
            ));
        }

        // The saturation gate and the Ziv recipe below are limited-precision techniques — reject
        // an unlimited context before either runs, like the float layer's `tanh` and this crate's
        // `exp`. (The Ziv driver would also reject — the saturated path still enters it for the
        // real part — but the contract belongs to the caller, not to the driver being reached
        // through a pre-driver shortcut like the gate.)
        self.assert_limited();

        // Through the tracked composition: exact doublings, the real `sin_cos`/`sinh_cosh`
        // kernels on the doubled midpoints (folded to one work-ulp each), the shared
        // denominator `cos 2x + cosh 2y` as a real ball, and one componentwise ball division —
        // the radius (including the genuine amplification near the real-axis poles, where the
        // denominator touches zero) is mechanical. The Ziv driver asserts a limited context.
        let p = self.precision();

        // For a large enough |Im z| the imaginary part saturates: im = sinh 2y / D lies within
        // (1+e^{−2y})/(cosh 2y − 1) ≤ 4·e^{−2y} of sign(y) (for |y| ≥ 1), which is below half an
        // ulp of ±1 once 2|y| > p·ln B + ln 8 — its rounding is then fully determined, but the
        // componentwise division's working-precision mid collapses onto exactly ±1, the boundary
        // of a one-sided directed preimage, which the Ziv containment cannot certify (it would
        // climb toward ~2|y|/ln B working digits — an effective hang for a plain input like
        // tan(i·10⁵), and `tanh = −i·tan(i·z)` of a large real part lands here too). Pin the
        // mode-aware endpoint directly via dashu-float's `Context::near_one_endpoint`, mirroring
        // that crate's `tanh` gate; the real part
        // sin 2x / D stays a genuine tiny value (no underflow — e^{2y} is a huge exponent over a
        // small significand, cheap at any working precision), so it keeps flowing through a
        // single-part Ziv loop on the same composition. Compare the lower bound of log2|y|
        // against an upper bound of log2(threshold) so a borderline input still falls through.
        let thresh =
            p as f32 * B.log2_est() * core::f32::consts::LN_2 / 2.0 + 1.5 * core::f32::consts::LN_2;
        if z.im().log2_bounds().0 > thresh.log2_bounds().1 {
            let im_sign = z.im().sign();
            let [re] = self.ziv::<B, 1>(TRIG_GUARD, |guard| {
                // re = sin 2x / D: the tan composition minus the saturated imaginary part.
                let pw = p + guard;
                let (sx2, _shy2, denom) = Self::tan_kernel_balls::<B>(z, pw, &mut cache)?;
                let re = sx2.div(&denom, pw)?;
                Ok([re.to_value_radius(&FloatCtxt::<R>::new(pw))])
            })?;
            return Ok(combine_parts(re, self.float().near_one_endpoint::<B>(im_sign)));
        }

        let [re, im] = self.ziv(TRIG_GUARD, |guard| {
            let pw = p + guard;
            let (sx2, shy2, denom) = Self::tan_kernel_balls::<B>(z, pw, &mut cache)?;
            let out = CBall { re: sx2, im: shy2 }.div_by_real(&denom, pw)?;
            Ok(out.to_parts_radius(&FloatCtxt::<R>::new(pw)))
        })?;
        Ok(combine_parts(re, im))
    }

    /// The shared kernel evaluation of the `tan` composition at working precision `pw`: the exact
    /// doubled arguments, the real `sin_cos`/`sinh_cosh` kernels on the doubled midpoints (each
    /// folded to one work-ulp, with the input-radius folds propagated), and the shared denominator
    /// `D = cos 2x + cosh 2y` (a benign sum: a bounded term plus one ≥ 1). Returns
    /// `(sin 2x, sinh 2y, D)` as balls at `pw` — the general `tan` divides both numerator balls by
    /// `D` componentwise; the saturated path (a large `|Im z|`) divides only the real part.
    fn tan_kernel_balls<const B: Word>(
        z: &CBig<R, B>,
        pw: usize,
        cache: &mut Option<&mut ConstCache>,
    ) -> Result<(Ball<B>, Ball<B>, Ball<B>), FpError> {
        let gctx = FloatCtxt::<R>::new(pw);
        let cb = CBall::from_parts(z.re(), z.im(), pw);
        // 2x, 2y (exact doublings — same significand, exponent +1; the entry is exact)
        let x2 = cb.re.add(&cb.re, pw)?;
        let y2 = cb.im.add(&cb.im, pw)?;
        let (sin2x, cos2x) = gctx.sin_cos(&x2.mid, reborrow_cache(cache));
        let mut sx2 = Ball::from_rounded(sin2x?.map(FBig::into_repr), pw);
        let mut cx2 = Ball::from_rounded(cos2x?.map(FBig::into_repr), pw);
        // the kernels run on the midpoints: the seed rounding of an over-precise input propagates
        // (|Δsin|, |Δcos| ≤ |δx|; |Δsinh|, |Δcosh| ≤ 2·‖cosh ball‖·e^{δy}·|δy|)
        sx2.add_error(x2.rad);
        cx2.add_error(x2.rad);
        let (sinh2y, cosh2y) = gctx.sinh_cosh(&y2.mid, reborrow_cache(cache));
        let mut shy2 = Ball::from_rounded(sinh2y?.map(FBig::into_repr), pw);
        let mut chy2 = Ball::from_rounded(cosh2y?.map(FBig::into_repr), pw);
        let y2_fold = chy2.mag().mul(&y2.rad.exp_upper()).mul(&y2.rad).mul2();
        shy2.add_error(y2_fold);
        chy2.add_error(y2_fold);
        let denom = cx2.add(&chy2, pw)?;
        Ok((sx2, shy2, denom))
    }

    /// Simultaneously compute `sin(z·π)` and `cos(z·π)` (context layer), correctly rounded via
    /// a shared Ziv loop. An infinite input maps to [`FpError::Indeterminate`] (the C99 NaN
    /// cases).
    ///
    /// The real part reduces through the real [`sin_cos_pi`](dashu_float::Context::sin_cos_pi)
    /// (exact quarter-integer cases included — e.g. `sin_pi` of a half-integer real part is
    /// exactly ±1), the imaginary part through the hyperbolic
    /// [`sinh_cosh_pi`](dashu_float::Context::sinh_cosh_pi) on the pre-scaled argument.
    pub fn sin_cos_pi<const B: Word>(
        &self,
        z: &CBig<R, B>,
        mut cache: Option<&mut ConstCache>,
    ) -> (CfpResult<R, B>, CfpResult<R, B>) {
        if z.is_infinite() {
            return (Err(FpError::Indeterminate), Err(FpError::Indeterminate));
        }
        if z.is_zero() {
            // sin(x+iy)·π = sinx·coshy + i·cosx·sinhy: at ±0 the parts carry the input zeros'
            // signs (sin_pi(±0) = ±0, sinh(±0) = ±0, cos_pi(±0) = cosh(±0) = 1), so e.g.
            // `csin_pi(-0 + i·0) = -0 + i·0` — the same table as the radian `sin_cos`.
            let (re, im) = (z.re(), z.im());
            let sin = crate::repr::exact(
                FBig::from_repr(Repr::zero_with_sign(re.sign()), self.float()),
                FBig::from_repr(Repr::zero_with_sign(im.sign()), self.float()),
            );
            // cos(x+iy)·π = cosx·coshy − i·sinx·sinhy: real = 1; the imaginary part is the
            // signed product `x·y` — the Annex-G table value (see the radian `sin_cos`).
            let cos_im = re.sign() * im.sign(); // Annex G: negative iff the signs differ
            let cos = crate::repr::exact(
                FBig::from_repr(Repr::one(), self.float()),
                FBig::from_repr(Repr::zero_with_sign(cos_im), self.float()),
            );
            return (Ok(sin), Ok(cos));
        }

        // `sin zπ = sin_pi(x)·cosh(πy) + i·cos_pi(x)·sinh(πy)`,
        // `cos zπ = cos_pi(x)·cosh(πy) − i·sin_pi(x)·sinh(πy)`. Each factor is correctly
        // rounded at the working precision (contributing ~½ ulp each), so only the products
        // round — a few working-ULPs, like the radian `sin_cos`. The π-scaling lives inside the
        // real ×π kernels (their argument balls carry π's radius), NOT in a pre-multiplied
        // `π·y` (whose ½-ulp error the hyperbolic derivative would amplify to ~2π|y| ulps).
        // Like the radian `sin_cos`: the four products are ball-tracked, the π-scaling lives
        // inside the real ×π kernels (their argument balls carry π's radius), and the entry is
        // exact — so only the kernel work-ulps and the products price the radius.
        let p = self.precision();
        let parts = self.ziv(TRIG_GUARD, |guard| {
            let pw = p + guard;
            let gctx = FloatCtxt::<R>::new(pw);
            let cb = CBall::from_parts(z.re(), z.im(), pw);
            let (sinx, cosx) = gctx.sin_cos_pi(&cb.re.mid, reborrow_cache(&mut cache));
            let mut sx = Ball::from_rounded(sinx?.map(FBig::into_repr), pw);
            let mut cx = Ball::from_rounded(cosx?.map(FBig::into_repr), pw);
            sx.add_error(cb.re.rad);
            cx.add_error(cb.re.rad);
            let (sinhy, coshy) = gctx.sinh_cosh_pi(&cb.im.mid, reborrow_cache(&mut cache));
            let mut shy = Ball::from_rounded(sinhy?.map(FBig::into_repr), pw);
            let mut chy = Ball::from_rounded(coshy?.map(FBig::into_repr), pw);
            let y_fold = chy.mag().mul(&cb.im.rad.exp_upper()).mul(&cb.im.rad).mul2();
            shy.add_error(y_fold);
            chy.add_error(y_fold);
            let sin_re = sx.mul(&chy, pw)?;
            let sin_im = cx.mul(&shy, pw)?;
            let cos_re = cx.mul(&chy, pw)?;
            let cos_im = -sx.mul(&shy, pw)?; // cos zπ's imaginary part is −sin_pi(x)·sinh(πy)
            Ok([
                sin_re.to_value_radius(&gctx),
                sin_im.to_value_radius(&gctx),
                cos_re.to_value_radius(&gctx),
                cos_im.to_value_radius(&gctx),
            ])
        });
        let [sin_re, sin_im, cos_re, cos_im] = match parts {
            Ok(arr) => arr,
            // an overflow (e.g. `cosh` of a huge imaginary part) fails both sin and cos together.
            Err(e) => return (Err(e), Err(e)),
        };
        (Ok(combine_parts(sin_re, sin_im)), Ok(combine_parts(cos_re, cos_im)))
    }

    /// Complex sine of `z·π` (context layer).
    #[inline]
    pub fn sin_pi<const B: Word>(
        &self,
        z: &CBig<R, B>,
        cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        self.sin_cos_pi(z, cache).0
    }

    /// Complex cosine of `z·π` (context layer).
    #[inline]
    pub fn cos_pi<const B: Word>(
        &self,
        z: &CBig<R, B>,
        cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        self.sin_cos_pi(z, cache).1
    }

    /// Complex tangent of `z·π` (context layer), correctly rounded via a Ziv loop, using the
    /// cancellation-free double-angle identity
    ///
    /// `tan(z·π) = (sin_pi(2x) + i·sinh(2πy)) / (cos_pi(2x) + cosh(2πy))`.
    ///
    /// As for the radian [`tan`](Self::tan), the denominator is a sum of a bounded term
    /// (`cos_pi(2x) ∈ [−1, 1]`) and a term `≥ 1` (`cosh(2πy)`) — for `y ≠ 0` the true value
    /// is `≥ cosh(2πy) − 1 > 0`, so it never cancels to zero exactly. Near the real-axis
    /// poles, though, both terms round to `∓1` and the *computed* sum collapses onto zero;
    /// a purely real argument bypasses that via the real [`tan_pi`](dashu_float::Context::tan_pi)
    /// kernel (whose pole guard certifies the huge near-pole values, and whose exact poles
    /// return [`FpError::Indeterminate`] — the same `0/0` convention), and a nonzero tiny `y`
    /// retries until the (always positive) true difference re-emerges at higher guard.
    pub fn tan_pi<const B: Word>(
        &self,
        z: &CBig<R, B>,
        mut cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        if z.is_infinite() {
            return Err(FpError::Indeterminate);
        }
        if z.is_zero() {
            let (re, im) = (z.re(), z.im());
            // tan is odd in both parts: the parts carry the input zeros' signs (bypasses the
            // Ziv loop, which rejects unlimited precision).
            return Ok(crate::repr::exact(
                FBig::from_repr(Repr::zero_with_sign(re.sign()), self.float()),
                FBig::from_repr(Repr::zero_with_sign(im.sign()), self.float()),
            ));
        }
        if z.im().significand().is_zero() {
            // A purely real argument reduces exactly to the real ×π kernel — the double-angle
            // denominator would cancel `cos_pi(2x)` against `cosh(0) = 1` down to (and past)
            // zero near the poles, while the real kernel's own guard handles them. The
            // imaginary part is `sinh(±0)/D` with `D = cos_pi(2x) + 1 ≥ 0`: ±0 with the sign
            // of `y`.
            return FloatCtxt::<R>::new(self.precision())
                .tan_pi::<B>(z.re(), reborrow_cache(&mut cache))
                .map(|t| {
                    crate::repr::exact(
                        t.value(),
                        FBig::from_repr(Repr::zero_with_sign(z.im().sign()), self.float()),
                    )
                });
        }

        // Like the radian `tan`: exact doublings, the ×π kernels on the doubled midpoints
        // (with their input folds), the shared denominator as a real ball, and one tracked
        // componentwise division. An exact pole (`y = 0`, x an odd multiple of `1/2`, where
        // `cos_pi(2x)` is exactly −1) fails the midpoint division first — `0/0` maps to
        // `Err(Indeterminate)` before any radius work.
        let p = self.precision();
        let [re, im] = self.ziv(TRIG_GUARD, |guard| {
            let pw = p + guard;
            let gctx = FloatCtxt::<R>::new(pw);
            let cb = CBall::from_parts(z.re(), z.im(), pw);
            let x2 = cb.re.add(&cb.re, pw)?;
            let y2 = cb.im.add(&cb.im, pw)?;
            let (sin2x, cos2x) = gctx.sin_cos_pi(&x2.mid, reborrow_cache(&mut cache));
            let mut sx2 = Ball::from_rounded(sin2x?.map(FBig::into_repr), pw);
            let mut cx2 = Ball::from_rounded(cos2x?.map(FBig::into_repr), pw);
            sx2.add_error(x2.rad);
            cx2.add_error(x2.rad);
            let (sinh2y, cosh2y) = gctx.sinh_cosh_pi(&y2.mid, reborrow_cache(&mut cache));
            let mut shy2 = Ball::from_rounded(sinh2y?.map(FBig::into_repr), pw);
            let mut chy2 = Ball::from_rounded(cosh2y?.map(FBig::into_repr), pw);
            let y2_fold = chy2.mag().mul(&y2.rad.exp_upper()).mul(&y2.rad).mul2();
            shy2.add_error(y2_fold);
            chy2.add_error(y2_fold);
            // D = cos_pi(2x) + cosh(2πy)  (a benign sum: a bounded term plus one ≥ 1)
            let denom = cx2.add(&chy2, pw)?;
            let out = CBall { re: sx2, im: shy2 }.div_by_real(&denom, pw)?;
            Ok(out.to_parts_radius(&gctx))
        })?;
        Ok(combine_parts(re, im))
    }

    /// Inverse sine `asin z = -i·log(iz + sqrt(1-z²))` (context layer, Kahan form), correctly
    /// rounded via a Ziv loop. The argument of the inner `log` always has positive real part, so the
    /// branch cut comes entirely from the `sqrt`; an infinite input maps to
    /// [`FpError::Indeterminate`]. The `1-z²` under the `sqrt` is computed in the factored form
    /// `(1-z)(1+z)`, which is Sterbenz-exact near `z = ±1` (where the direct `1-z²` would
    /// catastrophically cancel against the `sqr` rounding error), so the well-conditioned regime
    /// extends right up to the singularities — and because the composition is ball-tracked, the
    /// radius grows mechanically as `1-z² → 0` (the `sqrt` fold divides by the shrinking root and
    /// the `log` fold by the shrinking `‖w‖`), so the Ziv retries price themselves instead of
    /// relying on a blanket constant.
    pub fn asin<const B: Word>(
        &self,
        z: &CBig<R, B>,
        mut cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        if z.is_infinite() {
            return Err(FpError::Indeterminate);
        }
        let p = self.precision();
        let [re, im] = self.ziv(ITRIG_GUARD, |guard| {
            let pw = p + guard;
            let fctx = FloatCtxt::<R>::new(pw);
            let cz = CBall::from_parts(z.re(), z.im(), pw);
            let one = CBall::exact(Repr::one(), Repr::zero());
            // Factor `1-z² = (1-z)(1+z)`. Near `z = ±1` the direct `1 - z²` subtracts a value
            // dominated by the `sqr` rounding error from 1 (catastrophic cancellation); the factored
            // form is Sterbenz-exact there (`1-z` is computed exactly, since the subtraction's
            // significand difference is exact), so the radius stays sound right up to the singularity.
            let one_m_z = one.sub(&cz, pw)?;
            let one_p_z = one.add(&cz, pw)?;
            let sqrt_term = one_m_z.mul(&one_p_z, pw)?.sqrt(&fctx, pw)?;
            let w = cz.mul_i(false).add(&sqrt_term, pw)?; // i·z + sqrt(1-z²)
            let log_w = w.log(&fctx, pw, reborrow_cache(&mut cache))?;
            Ok(log_w.mul_i(true).to_parts_radius(&fctx)) // -i·log(w)
        })?;
        Ok(combine_parts(re, im))
    }

    /// Inverse cosine `acos z = -i·log(z + i·sqrt(1-z²))` (context layer, Kahan form), correctly
    /// rounded via a Ziv loop. Same composition and singularity structure as `asin` (including the
    /// factored `1-z² = (1-z)(1+z)` near `z = ±1`).
    pub fn acos<const B: Word>(
        &self,
        z: &CBig<R, B>,
        mut cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        if z.is_infinite() {
            return Err(FpError::Indeterminate);
        }
        let p = self.precision();
        let [re, im] = self.ziv(ITRIG_GUARD, |guard| {
            let pw = p + guard;
            let fctx = FloatCtxt::<R>::new(pw);
            let cz = CBall::from_parts(z.re(), z.im(), pw);
            let one = CBall::exact(Repr::one(), Repr::zero());
            // Factored `1-z² = (1-z)(1+z)` — Sterbenz-exact near `z = ±1` (see `asin`).
            let one_m_z = one.sub(&cz, pw)?;
            let one_p_z = one.add(&cz, pw)?;
            let sqrt_term = one_m_z.mul(&one_p_z, pw)?.sqrt(&fctx, pw)?;
            let w = cz.add(&sqrt_term.mul_i(false), pw)?; // z + i·sqrt(1-z²)
            let log_w = w.log(&fctx, pw, reborrow_cache(&mut cache))?;
            Ok(log_w.mul_i(true).to_parts_radius(&fctx)) // -i·log(w)
        })?;
        Ok(combine_parts(re, im))
    }

    /// Inverse tangent `atan z = (i/2)·(log(1-iz) - log(1+iz))` (context layer), correctly rounded
    /// via a Ziv loop. The two logs nearly cancel for small `z`; near `z = ±i` one of `1∓iz`
    /// vanishes and its log diverges. The Ziv retries absorb the cancellation in the
    /// well-conditioned regime.
    pub fn atan<const B: Word>(
        &self,
        z: &CBig<R, B>,
        mut cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        if z.is_infinite() {
            // atan(±∞) = ±π/2; defer the exact constant to the formula via the limit, but the
            // 1±iz terms become infinite and the log diverges — report Indeterminate for now.
            return Err(FpError::Indeterminate);
        }
        // Axis dispatch (Annex-G): on the real axis the result is real (`atan(x) ± i·0`), and
        // on the imaginary axis with `|y| < 1` it is `±0 + i·atanh(y)` — in both cases one
        // component is *exactly* zero, which the two-log difference can never certify (its
        // seed-rounding radius stays nonzero while the mids cancel to an exact 0, and no
        // containment can ever fit a nonzero radius around an exact zero). The real kernels
        // are correctly rounded and the zeros are exact, so these paths certify under every
        // mode; off-axis inputs, and `|y| ≥ 1` on the imaginary axis (the inexact `±π/2` real
        // part above it, the `±i` poles on it), take the general path.
        let (re_in, im_in) = (z.re(), z.im());
        let f = self.float();
        if im_in.significand().is_zero() {
            // atan(x ± i·0) = atan(x) ± i·0
            let at = f.atan(re_in, reborrow_cache(&mut cache))?;
            let im_zero =
                Approximation::Exact(FBig::from_repr(Repr::zero_with_sign(im_in.sign()), f));
            return Ok(combine_parts(at, im_zero));
        }
        if re_in.significand().is_zero() {
            // atan(±0 + i·y) = ±0 + i·atanh(y) for |y| < 1. Only `|y| > 1` is an `atanh` error
            // — the `|y| = 1` branch points come back as `±∞`, which must *not* take this path:
            // `atan(±i)` has no limit (the two-log form diverges), so the pole stays with the
            // general path's `Err(OutOfDomain)` rather than surfacing an infinite result.
            if let Ok(ath) = f.atanh(im_in, reborrow_cache(&mut cache)) {
                if !ath.value_ref().repr().is_infinite() {
                    let re_zero = Approximation::Exact(FBig::from_repr(
                        Repr::zero_with_sign(re_in.sign()),
                        f,
                    ));
                    return Ok(combine_parts(re_zero, ath));
                }
            }
        }
        let p = self.precision();
        let [re, im] = self.ziv(ITRIG_GUARD, |guard| {
            let pw = p + guard;
            let fctx = FloatCtxt::<R>::new(pw);
            let cz = CBall::from_parts(z.re(), z.im(), pw);
            let one = CBall::exact(Repr::one(), Repr::zero());
            let iz = cz.mul_i(false); // exact rotation
            let a = one.sub(&iz, pw)?; // 1 - iz
            let b = one.add(&iz, pw)?; // 1 + iz
            let log_a = a.log(&fctx, pw, reborrow_cache(&mut cache))?;
            let log_b = b.log(&fctx, pw, reborrow_cache(&mut cache))?;
            // the near-cancellation of the two logs for small `z` is *tracked* (the difference's
            // radius is the sum), not absorbed by a blanket constant
            let diff = log_a.sub(&log_b, pw)?;
            let two = Ball::exact(Repr::new(IBig::from(2u8), 0));
            let out = diff.mul_i(false).div_by_real(&two, pw)?; // i·diff / 2
            Ok(out.to_parts_radius(&fctx))
        })?;
        Ok(combine_parts(re, im))
    }
}

/// Guard digits (base-B) for the inverse trig (squares, a sqrt, logs, and a divide).
const ITRIG_GUARD: usize = 18;

impl<R: ErrorBounds, const B: Word> CBig<R, B> {
    /// Complex sine (convenience layer). Panics on an indeterminate special value.
    #[inline]
    pub fn sin(&self) -> Self {
        self.context().unwrap_cfp(self.context().sin(self, None))
    }

    /// Complex cosine (convenience layer). Panics on an indeterminate special value.
    #[inline]
    pub fn cos(&self) -> Self {
        self.context().unwrap_cfp(self.context().cos(self, None))
    }

    /// Simultaneously compute `(sin z, cos z)` (convenience layer).
    #[inline]
    pub fn sin_cos(&self) -> (Self, Self) {
        let (s, c) = self.context().sin_cos(self, None);
        (self.context().unwrap_cfp(s), self.context().unwrap_cfp(c))
    }

    /// Complex tangent (convenience layer).
    #[inline]
    pub fn tan(&self) -> Self {
        self.context().unwrap_cfp(self.context().tan(self, None))
    }

    /// Complex sine of `z·π` (convenience layer). Panics on an indeterminate special value.
    ///
    /// On the real axis the ×π kernels' exact lattice resolves exactly: `sin_pi(1/2) = 1`.
    ///
    /// # Examples
    ///
    /// ```
    /// use dashu_cmplx::CBig;
    /// use dashu_float::{FBig, round::mode::HalfAway};
    ///
    /// type C = CBig<HalfAway, 10>;
    /// type F = FBig<HalfAway, 10>;
    /// let ctx = |v: i32| F::from(v).with_precision(53).value();
    /// let half = ctx(1) / ctx(2); // the parts share one significant-digit width
    /// let s = C::from_parts(half, ctx(0)).sin_pi();
    /// assert!(s == C::ONE);
    /// ```
    #[inline]
    pub fn sin_pi(&self) -> Self {
        self.context().unwrap_cfp(self.context().sin_pi(self, None))
    }

    /// Complex cosine of `z·π` (convenience layer). Panics on an indeterminate special value.
    ///
    /// The exact lattice applies here too: the cosine of an exactly representable half-integer
    /// real part is exactly zero, and of an integer is `±1`.
    ///
    /// # Examples
    ///
    /// ```
    /// use dashu_cmplx::CBig;
    /// use dashu_float::{FBig, round::mode::HalfAway};
    ///
    /// type C = CBig<HalfAway, 10>;
    /// type F = FBig<HalfAway, 10>;
    /// let ctx = |v: i32| F::from(v).with_precision(53).value();
    /// let c = C::from_parts(ctx(1), ctx(0)).cos_pi();
    /// assert!(c == C::NEG_ONE); // cos(π) = -1
    /// ```
    #[inline]
    pub fn cos_pi(&self) -> Self {
        self.context().unwrap_cfp(self.context().cos_pi(self, None))
    }

    /// Simultaneously compute `(sin(z·π), cos(z·π))` (convenience layer).
    ///
    /// # Examples
    ///
    /// ```
    /// use dashu_cmplx::CBig;
    /// use dashu_float::{FBig, round::mode::HalfAway};
    ///
    /// type C = CBig<HalfAway, 10>;
    /// type F = FBig<HalfAway, 10>;
    /// let ctx = |v: i32| F::from(v).with_precision(53).value();
    /// let half = ctx(1) / ctx(2);
    /// let (s, c) = C::from_parts(half, ctx(0)).sin_cos_pi();
    /// assert!(s == C::ONE);
    /// assert!(c == C::ZERO);
    /// ```
    #[inline]
    pub fn sin_cos_pi(&self) -> (Self, Self) {
        let (s, c) = self.context().sin_cos_pi(self, None);
        (self.context().unwrap_cfp(s), self.context().unwrap_cfp(c))
    }

    /// Complex tangent of `z·π` (convenience layer). Panics at the real-axis poles
    /// (`y = 0`, x an odd multiple of `1/2`, where the result is indeterminate).
    ///
    /// # Examples
    ///
    /// ```
    /// use dashu_cmplx::CBig;
    /// use dashu_float::{FBig, round::mode::HalfAway};
    ///
    /// type C = CBig<HalfAway, 10>;
    /// type F = FBig<HalfAway, 10>;
    /// let ctx = |v: i32| F::from(v).with_precision(53).value();
    /// let quarter = ctx(1) / ctx(4);
    /// let t = C::from_parts(quarter, ctx(0)).tan_pi();
    /// assert!(t == C::ONE); // tan(π/4) = 1
    /// ```
    #[inline]
    pub fn tan_pi(&self) -> Self {
        self.context().unwrap_cfp(self.context().tan_pi(self, None))
    }

    /// Inverse sine (convenience layer).
    #[inline]
    pub fn asin(&self) -> Self {
        self.context().unwrap_cfp(self.context().asin(self, None))
    }

    /// Inverse cosine (convenience layer).
    #[inline]
    pub fn acos(&self) -> Self {
        self.context().unwrap_cfp(self.context().acos(self, None))
    }

    /// Inverse tangent (convenience layer).
    #[inline]
    pub fn atan(&self) -> Self {
        self.context().unwrap_cfp(self.context().atan(self, None))
    }
}
