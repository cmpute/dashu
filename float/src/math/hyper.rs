//! Hyperbolic functions, built from the cancellation-free `exp_m1` / `ln_1p` primitives:
//!
//! - `sinh(x) = (exp_m1(x) - exp_m1(-x)) / 2`
//! - `cosh(x) = (exp_m1(x) + exp_m1(-x)) / 2 + 1`
//! - `tanh(x) = exp_m1(2x) / (exp_m1(2x) + 2)`
//! - `asinh(x) = sign(x) · ln_1p(|x| + x²/(sqrt(x²+1)+1))`
//! - `acosh(x) = ln_1p((x-1) + sqrt((x-1)(x+1)))`  (x ≥ 1)
//! - `atanh(x) = ln_1p(2x/(1-x)) / 2`  (|x| < 1)
//!
//! The `exp_m1` / `ln_1p` forms avoid the catastrophic cancellation that the naive
//! `(exp(x)-exp(-x))/2` and `ln(1+…)` formulas suffer for small arguments. Special
//! values follow IEEE 754: infinities are values (not errors) for the forward functions
//! and `asinh`; `acosh(x<1)` and `atanh(|x|>1)` are domain errors.

use crate::{
    ball::{ulp_mag, ulps, Ball},
    cmp::repr_cmp_same_base,
    error::{assert_limited_precision, FpError},
    exp::pow_chain_guard,
    fbig::FBig,
    math::{
        cache::{reborrow_cache, ConstCache},
        trig::{
            bottom_exp, even_negligible, odd_negligible, square_negligible, top_exp, TinyScale,
        },
        FpResult,
    },
    repr::{Context, Repr, Word},
    round::{mode, ErrorBounds},
};
use dashu_base::{Abs, Approximation::Exact, BitTest, EstimatedLog2, Sign};
use dashu_int::IBig;

impl<R: ErrorBounds> Context<R> {
    /// Hyperbolic sine.
    pub fn sinh<const B: Word>(
        &self,
        x: &Repr<B>,
        mut cache: Option<&mut ConstCache>,
    ) -> FpResult<FBig<R, B>> {
        if x.is_infinite() {
            return Ok(Exact(FBig::new(Repr::infinity_with_sign(x.sign()), *self)));
        }
        // Exact results first: a zero carrying unlimited precision (`FBig::ZERO`,
        // `try_from(0.0)`) must not trip the limited-precision assertion.
        if x.significand.is_zero() {
            // sinh(±0) = ±0
            return Ok(Exact(FBig::new(signed_zero_repr(x), *self)));
        }
        assert_limited_precision(self.precision);
        // A tiny argument: the result is `x` displaced by less than `|x|³`, on a known side.
        if let Some(r) = self.tiny_odd(x, true) {
            return r;
        }
        if exp_certainly_overflows(x) {
            // far past the exponent range: no need to reduce an astronomically large argument
            return Err(FpError::Overflow(x.sign()));
        }
        // sinh(x) = (exp_m1(x) - exp_m1(-x)) / 2  (cancellation-free). Both `exp_m1` come from the
        // Ball-based `exp_compute`; the subtraction/division roundings, the `exp_m1` errors *and
        // the input's own rounding* are tracked mechanically by the Ball propagation (the raw `x`
        // is passed in — `exp_compute` rounds it to the working precision and carries the error).
        // For huge |x|, `exp_m1` overflows inside the closure and propagates; sinh(±huge) = ±inf,
        // so the sign follows `x` (the propagated error carries an intermediate sign, remapped
        // below).
        // `+ pow_chain_guard`: the closure's `exp_compute` runs the `Bⁿ` powering chain, whose
        // radius slack is charged by the target precision (the in-closure `n` keeps deriving from
        // the growing work precision, as before). Sized once, outside the loop.
        let initial_guard = self.base_guard_digits::<B>()
            + 10
            + pow_chain_guard::<B>(1usize << (self.precision.bit_len() / 2));
        self.ziv_irrational(initial_guard, |guard| {
            let work = Context::<mode::HalfEven>::new(self.precision + guard);
            let n = 1usize << (work.precision.bit_len() / 2);
            let neg_x = -x.clone();
            let ep =
                work.exp_compute::<B>(x, work.precision, true, n, reborrow_cache(&mut cache))?;
            let em =
                work.exp_compute::<B>(&neg_x, work.precision, true, n, reborrow_cache(&mut cache))?;
            let wp = work.precision;
            let s2 = addsub_guarded(&ep, &em, true, wp)?;
            let d2 = s2.div_int(2, wp)?;
            Ok(d2.to_value_radius::<R>(&Context::<R>::new(wp)))
        })
        .map_err(|_| FpError::Overflow(x.sign()))
    }

    /// Hyperbolic cosine.
    pub fn cosh<const B: Word>(
        &self,
        x: &Repr<B>,
        mut cache: Option<&mut ConstCache>,
    ) -> FpResult<FBig<R, B>> {
        if x.is_infinite() {
            // cosh(±inf) = +inf
            return Ok(Exact(FBig::new(Repr::infinity(), *self)));
        }
        if x.significand.is_zero() {
            // cosh(±0) = 1
            return Ok(Exact(FBig::new(Repr::one(), *self)));
        }
        assert_limited_precision(self.precision);
        // A tiny argument: `cosh(x) = 1 + δ` with `0 < δ ≤ x²`.
        if let Some(r) = self.tiny_even(x, Sign::Positive, 0) {
            return Ok(r);
        }
        if exp_certainly_overflows(x) {
            // far past the exponent range: no need to reduce an astronomically large argument
            return Err(FpError::Overflow(Sign::Positive));
        }

        // cosh(x) = (exp_m1(x) + exp_m1(-x)) / 2 + 1 (no cancellation: same-sign sum). Both
        // `exp_m1` come from the Ball-based `exp_compute`; the sum/divide/+1 roundings and the
        // input's own rounding (folded by `exp_compute` from the raw `x`) are tracked
        // mechanically. For huge |x|, `exp_m1` overflows inside the closure and propagates;
        // cosh(±huge) = +inf (always positive).
        // `+ pow_chain_guard`: the closure's `exp_compute` runs the `Bⁿ` powering chain, whose
        // radius slack is charged by the target precision (the in-closure `n` keeps deriving from
        // the growing work precision, as before). Sized once, outside the loop.
        let initial_guard = self.base_guard_digits::<B>()
            + 10
            + pow_chain_guard::<B>(1usize << (self.precision.bit_len() / 2));
        self.ziv_irrational(initial_guard, |guard| {
            let work = Context::<mode::HalfEven>::new(self.precision + guard);
            let n = 1usize << (work.precision.bit_len() / 2);
            let neg_x = -x.clone();
            let ep =
                work.exp_compute::<B>(x, work.precision, true, n, reborrow_cache(&mut cache))?;
            let em =
                work.exp_compute::<B>(&neg_x, work.precision, true, n, reborrow_cache(&mut cache))?;
            let wp = work.precision;
            let one = Ball::exact_int(IBig::ONE, wp);
            let half_sum = addsub_guarded(&ep, &em, false, wp)?.div_int(2, wp)?;
            Ok(addsub_guarded(&half_sum, &one, false, wp)?
                .to_value_radius::<R>(&Context::<R>::new(wp)))
        })
        .map_err(|_| FpError::Overflow(Sign::Positive))
    }

    /// Simultaneously compute `sinh(x)` and `cosh(x)` (context layer). Returns
    /// `(sinh_result, cosh_result)` where each is a [`FpResult`].
    ///
    /// This is more efficient than calling [`sinh`](Context::sinh) and [`cosh`](Context::cosh)
    /// separately, since the two share the `exp_m1(±x)` sub-computations.
    pub fn sinh_cosh<const B: Word>(
        &self,
        x: &Repr<B>,
        mut cache: Option<&mut ConstCache>,
    ) -> (FpResult<FBig<R, B>>, FpResult<FBig<R, B>>) {
        if x.is_infinite() {
            return (
                Ok(Exact(FBig::new(Repr::infinity_with_sign(x.sign()), *self))),
                Ok(Exact(FBig::new(Repr::infinity(), *self))),
            );
        }
        if x.significand.is_zero() {
            return (
                Ok(Exact(FBig::new(signed_zero_repr(x), *self))),
                Ok(Exact(FBig::new(Repr::one(), *self))),
            );
        }
        assert_limited_precision(self.precision);
        // A tiny argument: `sinh(x) = x + δ` and `cosh(x) = 1 + δ'` (see `sinh` / `cosh`). The
        // two shortcuts engage at different magnitudes, so either may leave its half to the loop.
        match (self.tiny_odd(x, true), self.tiny_even(x, Sign::Positive, 0)) {
            (Some(s), Some(c)) => return (s, Ok(c)),
            (Some(s), None) => return (s, self.cosh(x, cache)),
            (None, Some(c)) => return (self.sinh(x, cache), Ok(c)),
            (None, None) => {}
        }
        if exp_certainly_overflows(x) {
            // far past the exponent range: no need to reduce an astronomically large argument
            return (Err(FpError::Overflow(x.sign())), Err(FpError::Overflow(Sign::Positive)));
        }

        // sinh = (ep - em)/2; cosh = (ep + em)/2 + 1, sharing the two `exp_m1` calls. Certified as a
        // pair via `ziv_pair_irrational` (retry while either endpoint straddles a boundary); the input's own
        // rounding is folded by `exp_compute` from the raw `x`. For huge |x|, `exp_m1` overflows
        // inside the closure and propagates to both slots; sinh(±huge) = ±inf, cosh(±huge) = +inf,
        // so each slot's overflow sign is remapped below.
        // `+ pow_chain_guard`: the closure's `exp_compute` runs the `Bⁿ` powering chain, whose
        // radius slack is charged by the target precision (the in-closure `n` keeps deriving from
        // the growing work precision, as before). Sized once, outside the loop.
        let initial_guard = self.base_guard_digits::<B>()
            + 10
            + pow_chain_guard::<B>(1usize << (self.precision.bit_len() / 2));
        let (sinh_r, cosh_r) = self.ziv_pair_irrational(initial_guard, |guard| {
            let work = Context::<mode::HalfEven>::new(self.precision + guard);
            let n = 1usize << (work.precision.bit_len() / 2);
            let neg_x = -x.clone();
            let ep =
                work.exp_compute::<B>(x, work.precision, true, n, reborrow_cache(&mut cache))?;
            let em =
                work.exp_compute::<B>(&neg_x, work.precision, true, n, reborrow_cache(&mut cache))?;
            let wp = work.precision;
            let one = Ball::exact_int(IBig::ONE, wp);
            let sinh_ball = addsub_guarded(&ep, &em, true, wp)?.div_int(2, wp)?;
            let half_sum = addsub_guarded(&ep, &em, false, wp)?.div_int(2, wp)?;
            let cosh_ball = addsub_guarded(&half_sum, &one, false, wp)?;
            let ctx = Context::<R>::new(wp);
            Ok((sinh_ball.to_value_radius::<R>(&ctx), cosh_ball.to_value_radius::<R>(&ctx)))
        });
        (
            sinh_r.map_err(|_| FpError::Overflow(x.sign())),
            cosh_r.map_err(|_| FpError::Overflow(Sign::Positive)),
        )
    }

    /// Hyperbolic sine of `x·π`, i.e. `sinh(x·π)`.
    ///
    /// # Methodology
    /// The argument ball `t = π·x` (π from the shared constant cache, both roundings tracked by
    /// the ball arithmetic) feeds the all-positive sinh Maclaurin series for `|t| ≤ 1` — where
    /// the exponential form's `exp(t) − exp(−t)` would catastrophically cancel — and the
    /// ball `exp` composition beyond (`|exp(t)| / |exp(−t)| ≥ e²` there, a benign difference).
    /// Unlike the circular ×π functions there are no rational special points (π·x is
    /// transcendental for every nonzero rational x), so the zero case is the only exact one.
    pub fn sinh_pi<const B: Word>(
        &self,
        x: &Repr<B>,
        mut cache: Option<&mut ConstCache>,
    ) -> FpResult<FBig<R, B>> {
        if x.is_infinite() {
            return Ok(Exact(FBig::new(Repr::infinity_with_sign(x.sign()), *self)));
        }
        if x.significand.is_zero() {
            // sinh(±0) = ±0
            return Ok(Exact(FBig::new(signed_zero_repr(x), *self)));
        }
        assert_limited_precision(self.precision);
        if exp_certainly_overflows(x) {
            // far past the exponent range: no need to reduce an astronomically large argument
            return Err(FpError::Overflow(x.sign()));
        }
        // at the bottom of the exponent range: `π·x`, placed at the exponent of `x` (forming
        // `π·x` at the working precision underflows there, for a result that may not)
        if let Some(r) = self.tiny_scaled(x, TinyScale::Pi, reborrow_cache(&mut cache)) {
            return r;
        }

        // For huge |x| the exp composition overflows inside the closure and propagates;
        // sinh(±π·huge) = ±∞, so the sign follows x.
        // `+ pow_chain_guard`: the closure's `exp_compute` runs the `Bⁿ` powering chain, whose
        // radius slack is charged by the target precision (the in-closure `n` keeps deriving from
        // the growing work precision, as before). Sized once, outside the loop.
        let initial_guard = self.base_guard_digits::<B>()
            + 10
            + pow_chain_guard::<B>(1usize << (self.precision.bit_len() / 2))
            + pi_argument_guard(x);
        self.ziv_irrational(initial_guard, |guard| {
            let work = Context::<mode::HalfEven>::new(self.precision + guard);
            let wp = work.precision;
            let t = crate::math::trig::pi_scaled_ball(&work, x, reborrow_cache(&mut cache))?;
            let one = Ball::exact_int(IBig::ONE, wp);
            let val = if repr_cmp_same_base::<B, true>(&t.mid, &one.mid, None).is_le() {
                work.sinh_series(&t)?
            } else {
                let ep = work.exp_ball::<B>(&t, wp, reborrow_cache(&mut cache))?;
                let em = work.exp_ball::<B>(&-t.clone(), wp, reborrow_cache(&mut cache))?;
                addsub_guarded(&ep, &em, true, wp)?.div_int(2, wp)?
            };
            Ok(val.to_value_radius::<R>(&Context::<R>::new(wp)))
        })
        .map_err(|_| odd_range_error(x))
    }

    /// Hyperbolic cosine of `x·π`, i.e. `cosh(x·π)`.
    ///
    /// # Methodology
    /// The same `t = π·x` ball as [`sinh_pi`](Self::sinh_pi): the all-positive cosh series for
    /// `|t| ≤ 1`, the `(exp(t) + exp(−t))/2` sum beyond (same-sign terms, no cancellation).
    pub fn cosh_pi<const B: Word>(
        &self,
        x: &Repr<B>,
        mut cache: Option<&mut ConstCache>,
    ) -> FpResult<FBig<R, B>> {
        if x.is_infinite() {
            // cosh(±inf) = +inf
            return Ok(Exact(FBig::new(Repr::infinity(), *self)));
        }
        if x.significand.is_zero() {
            // cosh(±0) = 1
            return Ok(Exact(FBig::new(Repr::one(), *self)));
        }
        assert_limited_precision(self.precision);
        // A tiny argument: `cosh(π·x) = 1 + δ` with `0 < δ ≤ (π·x)² < x²·B^4` (`|π·x| ≤ 1`).
        if top_exp(x) < -2 {
            if let Some(r) = self.tiny_even(x, Sign::Positive, 4) {
                return Ok(r);
            }
        }
        if exp_certainly_overflows(x) {
            // far past the exponent range: no need to reduce an astronomically large argument
            return Err(FpError::Overflow(Sign::Positive));
        }

        // For huge |x| the exp composition overflows inside the closure and propagates;
        // cosh(±π·huge) = +∞ (always positive).
        // `+ pow_chain_guard`: the closure's `exp_compute` runs the `Bⁿ` powering chain, whose
        // radius slack is charged by the target precision (the in-closure `n` keeps deriving from
        // the growing work precision, as before). Sized once, outside the loop.
        let initial_guard = self.base_guard_digits::<B>()
            + 10
            + pow_chain_guard::<B>(1usize << (self.precision.bit_len() / 2))
            + pi_argument_guard(x);
        self.ziv_irrational(initial_guard, |guard| {
            let work = Context::<mode::HalfEven>::new(self.precision + guard);
            let wp = work.precision;
            let t = crate::math::trig::pi_scaled_ball(&work, x, reborrow_cache(&mut cache))?;
            let one = Ball::exact_int(IBig::ONE, wp);
            let val = if repr_cmp_same_base::<B, true>(&t.mid, &one.mid, None).is_le() {
                work.cosh_series(&t)?
            } else {
                // cosh(t) = (e^t + e^−t)/2 with the *true* exponentials (no `+1` — that belongs
                // to the exp_m1 form `cosh` uses below on the radian side).
                let ep = work.exp_ball::<B>(&t, wp, reborrow_cache(&mut cache))?;
                let em = work.exp_ball::<B>(&-t.clone(), wp, reborrow_cache(&mut cache))?;
                addsub_guarded(&ep, &em, false, wp)?.div_int(2, wp)?
            };
            Ok(val.to_value_radius::<R>(&Context::<R>::new(wp)))
        })
        .map_err(|_| FpError::Overflow(Sign::Positive))
    }

    /// Simultaneously compute `sinh(x·π)` and `cosh(x·π)` (context layer).
    ///
    /// This is more efficient than calling [`sinh_pi`](Self::sinh_pi) and
    /// [`cosh_pi`](Self::cosh_pi) separately, since the two share the argument ball and the
    /// exponential composition.
    pub fn sinh_cosh_pi<const B: Word>(
        &self,
        x: &Repr<B>,
        mut cache: Option<&mut ConstCache>,
    ) -> (FpResult<FBig<R, B>>, FpResult<FBig<R, B>>) {
        if x.is_infinite() {
            return (
                Ok(Exact(FBig::new(Repr::infinity_with_sign(x.sign()), *self))),
                Ok(Exact(FBig::new(Repr::infinity(), *self))),
            );
        }
        if x.significand.is_zero() {
            return (
                Ok(Exact(FBig::new(signed_zero_repr(x), *self))),
                Ok(Exact(FBig::new(Repr::one(), *self))),
            );
        }
        assert_limited_precision(self.precision);
        // A tiny argument: `cosh(π·x) = 1 + δ` with `0 < δ ≤ (π·x)² < x²·B^4` (`|π·x| ≤ 1`).
        if top_exp(x) < -2 {
            if let Some(r) = self.tiny_even(x, Sign::Positive, 4) {
                return (self.sinh_pi(x, cache), Ok(r));
            }
        }
        if exp_certainly_overflows(x) {
            // far past the exponent range: no need to reduce an astronomically large argument
            return (Err(FpError::Overflow(x.sign())), Err(FpError::Overflow(Sign::Positive)));
        }

        // Certified as a pair via `ziv_pair_irrational` (retry while either endpoint straddles a boundary);
        // the overflow sign is remapped per slot as in `sinh_cosh`.
        // `+ pow_chain_guard`: the closure's `exp_compute` runs the `Bⁿ` powering chain, whose
        // radius slack is charged by the target precision (the in-closure `n` keeps deriving from
        // the growing work precision, as before). Sized once, outside the loop.
        let initial_guard = self.base_guard_digits::<B>()
            + 10
            + pow_chain_guard::<B>(1usize << (self.precision.bit_len() / 2))
            + pi_argument_guard(x);
        let (sinh_r, cosh_r) = self.ziv_pair_irrational(initial_guard, |guard| {
            let work = Context::<mode::HalfEven>::new(self.precision + guard);
            let wp = work.precision;
            let t = crate::math::trig::pi_scaled_ball(&work, x, reborrow_cache(&mut cache))?;
            let one = Ball::exact_int(IBig::ONE, wp);
            let (sh, ch) = if repr_cmp_same_base::<B, true>(&t.mid, &one.mid, None).is_le() {
                (work.sinh_series(&t)?, work.cosh_series(&t)?)
            } else {
                // true exponentials — no `+1` (see `cosh_pi`)
                let ep = work.exp_ball::<B>(&t, wp, reborrow_cache(&mut cache))?;
                let em = work.exp_ball::<B>(&-t.clone(), wp, reborrow_cache(&mut cache))?;
                (
                    addsub_guarded(&ep, &em, true, wp)?.div_int(2, wp)?,
                    addsub_guarded(&ep, &em, false, wp)?.div_int(2, wp)?,
                )
            };
            let ctx = Context::<R>::new(wp);
            Ok((sh.to_value_radius::<R>(&ctx), ch.to_value_radius::<R>(&ctx)))
        });
        (
            sinh_r.map_err(|_| odd_range_error(x)),
            cosh_r.map_err(|_| FpError::Overflow(Sign::Positive)),
        )
    }

    /// Near-correct `sinh` series `S(t) = t + t³/3! + t⁵/5! + …` on `|t| ≤ 1`: all terms share
    /// the sign of t, and the ratio between consecutive terms is `t²/((2k)(2k+1)) ≤ 1/6`, so
    /// the omitted tail is bounded by the first omitted term (< 1 ulp, as for the sine series).
    fn sinh_series<const B: Word>(self, x: &Ball<B>) -> Result<Ball<B>, FpError> {
        let wp = self.precision;
        if square_negligible(x, wp) {
            return Ok(odd_negligible(x, wp));
        }
        let x2 = x.mul(x, wp)?;
        let mut sum = x.clone();
        let mut term = x.clone();
        let mut k = 1usize;
        loop {
            term = term.mul(&x2, wp)?.div_int((2 * k) * (2 * k + 1), wp)?;
            if term.mid_le_ulp_lb(&sum, wp) {
                break;
            }
            sum = sum.add(&term, wp)?;
            k += 1;
        }
        sum.add_error(ulps::<B>(&sum.mid, wp, 2));
        Ok(sum)
    }

    /// Near-correct `cosh` series `C(t) = 1 + t²/2! + t⁴/4! + …` on `|t| ≤ 1`
    /// (see [`sinh_series`](Self::sinh_series)).
    fn cosh_series<const B: Word>(self, x: &Ball<B>) -> Result<Ball<B>, FpError> {
        let wp = self.precision;
        if square_negligible(x, wp) {
            return Ok(even_negligible(wp));
        }
        let x2 = x.mul(x, wp)?;
        let one = Ball::exact_int(IBig::ONE, wp);
        let mut sum = one.clone();
        let mut term = one;
        let mut k = 1usize;
        loop {
            term = term.mul(&x2, wp)?.div_int((2 * k) * (2 * k - 1), wp)?;
            if term.mid_le_ulp_lb(&sum, wp) {
                break;
            }
            sum = sum.add(&term, wp)?;
            k += 1;
        }
        sum.add_error(ulps::<B>(&sum.mid, wp, 2));
        Ok(sum)
    }

    /// Hyperbolic tangent.
    pub fn tanh<const B: Word>(
        &self,
        x: &Repr<B>,
        mut cache: Option<&mut ConstCache>,
    ) -> FpResult<FBig<R, B>> {
        if x.is_infinite() {
            // tanh(±inf) = ±1
            let one = FBig::new(Repr::one(), *self);
            return Ok(Exact(one * x.sign()));
        }
        if x.significand.is_zero() {
            // tanh(±0) = ±0
            return Ok(Exact(FBig::new(signed_zero_repr(x), *self)));
        }
        assert_limited_precision(self.precision);
        // A tiny argument: the result is `x` displaced by less than `|x|³`, on a known side.
        if let Some(r) = self.tiny_odd(x, false) {
            return r;
        }

        // For sufficiently large |x|, tanh(x) = sign(x)·(1 − δ) with 0 < δ = 2/(e^{2|x|}+1) below
        // half an ulp of ±1, so its rounding is fully determined (Up/Zero just above −1 and
        // Down/Zero just below +1 step one ulp toward zero; the other modes stay at ±1) —
        // short-circuit to the mode-aware endpoint, mirroring `exp_m1`'s extreme-negative case.
        // The Ziv loop cannot certify that result: the working-precision mid collapses onto
        // exactly ±1, which sits on the boundary of a directed rounding preimage (one-sided), so
        // the containment test never resolves and the loop climbs to a working precision of
        // ~2|x|/ln 2 — millions of digits for a plain input like tanh(10⁵) — before the residual
        // becomes representable. The cutoff is δ < half-ulp(±1): ±1 sits on a power-of-B
        // boundary, so the spacing just inside it is B^-p, i.e. 2·e^{−2|x|} < B^{−p}/2 ⟺
        // |x| > (p·ln B + ln 4)/2. Compare the lower bound of log2|x| against an upper bound of
        // log2(threshold) so a borderline input still falls through to Ziv (which converges there
        // on the first attempt — its initial working precision already exceeds 2|x|/ln 2 < p + 2).
        let thresh = self.precision as f32 * B.log2_est() * core::f32::consts::LN_2 / 2.0
            + core::f32::consts::LN_2;
        if x.log2_bounds().0 > thresh.log2_bounds().1 {
            return Ok(self.near_one_endpoint::<B>(x.sign()));
        }

        // tanh(x) = exp_m1(2x) / (exp_m1(2x) + 2). `exp_m1(2x)` comes from the Ball-based
        // `exp_compute` on the *exact* `2x = x + x` (so `exp_compute` folds the input's own
        // rounding into the radius); the division's rounding is tracked mechanically. Inputs
        // saturating at ±1 were short-circuited above, so `exp_compute`'s reduction quotient can
        // no longer overflow `isize` on this path either.
        // `+ pow_chain_guard`: the closure's `exp_compute` runs the `Bⁿ` powering chain, whose
        // radius slack is charged by the target precision (the in-closure `n` keeps deriving from
        // the growing work precision, as before). Sized once, outside the loop.
        let initial_guard = self.base_guard_digits::<B>()
            + 10
            + pow_chain_guard::<B>(1usize << (self.precision.bit_len() / 2));
        self.ziv_irrational(initial_guard, |guard| {
            let work = Context::<mode::HalfEven>::new(self.precision + guard);
            let n = 1usize << (work.precision.bit_len() / 2);
            let two_x = x + x;
            match work.exp_compute::<B>(&two_x, work.precision, true, n, reborrow_cache(&mut cache))
            {
                Ok(e) => {
                    let wp = work.precision;
                    let two = Ball::exact_int(IBig::from(2), wp);
                    Ok(e.div(&e.add(&two, wp)?, wp)?
                        .to_value_radius::<R>(&Context::<R>::new(wp)))
                }
                Err(other) => unreachable!("exp_m1 on finite input: {other:?}"),
            }
        })
    }

    /// Inverse hyperbolic sine.
    pub fn asinh<const B: Word>(
        &self,
        x: &Repr<B>,
        mut cache: Option<&mut ConstCache>,
    ) -> FpResult<FBig<R, B>> {
        if x.is_infinite() {
            return Ok(Exact(FBig::new(Repr::infinity_with_sign(x.sign()), *self)));
        }
        if x.significand.is_zero() {
            // asinh(±0) = ±0
            return Ok(Exact(FBig::new(signed_zero_repr(x), *self)));
        }
        assert_limited_precision(self.precision);
        // A tiny argument: the result is `x` displaced by less than `|x|³`, on a known side.
        if let Some(r) = self.tiny_odd(x, false) {
            return r;
        }

        // asinh(x) = sign(x) · ln_1p(|x| + x²/(sqrt(x²+1)+1)) — the x²/(sqrt+1) form avoids the
        // `sqrt(x²+1) − 1` cancellation near 0. The composition is tracked as a [`Ball`] from the
        // rounded input up: the input's own rounding, the sqr, sqrt, division and the `ln_1p`
        // input error all propagate mechanically (a hand-picked per-op ulp count cannot see the
        // operand errors inherited through the chain). The `|x|` so large that `x²` overflows arm
        // falls back to the asymptotic `sign·ln(2|x|)` on the exact `2|x|` (whose input rounding
        // `ln_compute` folds itself).
        // `+ pow_chain_guard`: the closure's `exp_compute` runs the `Bⁿ` powering chain, whose
        // radius slack is charged by the target precision (the in-closure `n` keeps deriving from
        // the growing work precision, as before). Sized once, outside the loop.
        let initial_guard = self.base_guard_digits::<B>()
            + 10
            + pow_chain_guard::<B>(1usize << (self.precision.bit_len() / 2));
        self.ziv_irrational(initial_guard, |guard| {
            let work = Context::<mode::HalfEven>::new(self.precision + guard);
            let sign = x.sign();
            let wp = work.precision;
            if square_dominates(x, wp) {
                // asinh(x) = sign·(ln(2|x|) + δ), 0 < δ < 1/(4x²): below the last place
                let res = ln_2x_ball(&work, x, reborrow_cache(&mut cache))?;
                let result = if sign == Sign::Negative { -res } else { res };
                return Ok(result.to_value_radius::<R>(&Context::<R>::new(wp)));
            }
            let x_ball = Ball::from_rounded(work.repr_round_ref(x), wp);
            let abs_x_ball = if sign == Sign::Negative {
                -x_ball
            } else {
                x_ball
            };
            let one = Ball::exact_int(IBig::ONE, wp);
            let res = match abs_x_ball.sqr(wp) {
                Ok(x_sq_ball) => {
                    let sqrt_plus_one = x_sq_ball.add(&one, wp)?.sqrt(wp)?.add(&one, wp)?;
                    let arg = abs_x_ball.add(&x_sq_ball.div(&sqrt_plus_one, wp)?, wp)?;
                    work.ln_1p_ball::<B>(&arg, reborrow_cache(&mut cache))
                }
                // |x| so large that x² overflows (taken by the asymptotic branch above).
                Err(FpError::Overflow(_)) => ln_2x_ball(&work, x, reborrow_cache(&mut cache)),
                Err(other) => unreachable!("sqr: {other:?}"),
            }?;
            let result = if sign == Sign::Negative { -res } else { res };
            Ok(result.to_value_radius::<R>(&Context::<R>::new(wp)))
        })
    }

    /// Inverse hyperbolic cosine. Domain: `x ≥ 1`.
    pub fn acosh<const B: Word>(
        &self,
        x: &Repr<B>,
        mut cache: Option<&mut ConstCache>,
    ) -> FpResult<FBig<R, B>> {
        if x.is_infinite() {
            if x.sign() == Sign::Negative {
                return Err(FpError::OutOfDomain);
            }
            return Ok(Exact(FBig::new(Repr::infinity(), *self)));
        }
        // Domain x ≥ 1, compared *exactly* (no precision argument) because `1` is a vertical
        // tangent of `acosh`: `1 + 10⁻¹⁵⁵` at 100 digits rounds onto `1`, but its true value is
        // `√2·10⁻⁷⁸`, not `0`.
        if x.sign() == Sign::Negative {
            return Err(FpError::OutOfDomain);
        }
        match repr_cmp_same_base::<B, true>(x, &Repr::<B>::one(), None) {
            core::cmp::Ordering::Less => return Err(FpError::OutOfDomain),
            core::cmp::Ordering::Equal => return Ok(Exact(FBig::new(Repr::zero(), *self))),
            core::cmp::Ordering::Greater => {}
        }
        // after the exact `acosh(1) = 0` row, which needs no precision to round to
        assert_limited_precision(self.precision);

        // acosh(x) = ln_1p((x-1) + sqrt((x-1)(x+1))) — the (x-1)(x+1) form avoids the `x²−1`
        // cancellation near x = 1. The composition is tracked as a [`Ball`] from the rounded input
        // up: the input's own rounding flows into `x−1`/`x+1` and through the product, sqrt,
        // addition and the `ln_1p` input error mechanically. (The input rounding is what a
        // per-op ulp count on the *result* of `x−1` misses: near x = 1 the subtraction cancels
        // the value — and its ulp — down by |x−1|, while the inherited operand error stays at
        // ulp(x); an under-estimated radius then lets Ziv certify the wrong neighbour of a tie.)
        // The `(x-1)(x+1)` overflow arm falls back to the asymptotic `ln(2x)` on the exact `2x`
        // (whose input rounding `ln_compute` folds itself).
        // `+ pow_chain_guard`: the closure's `exp_compute` runs the `Bⁿ` powering chain, whose
        // radius slack is charged by the target precision (the in-closure `n` keeps deriving from
        // the growing work precision, as before). Sized once, outside the loop.
        let initial_guard = self.base_guard_digits::<B>()
            + 10
            + pow_chain_guard::<B>(1usize << (self.precision.bit_len() / 2));
        self.ziv_irrational(initial_guard, |guard| {
            let work = Context::<mode::HalfEven>::new(self.precision + guard);
            let wp = work.precision;
            if square_dominates(x, wp) {
                // acosh(x) = ln(2x) − δ, 0 < δ < 1/(2x²): below the last place
                let res = ln_2x_ball(&work, x, reborrow_cache(&mut cache))?;
                return Ok(res.to_value_radius::<R>(&Context::<R>::new(wp)));
            }
            let x_ball = Ball::from_rounded(work.repr_round_ref(x), wp);
            let one = Ball::exact_int(IBig::ONE, wp);
            let xm1_ball = x_ball.sub(&one, wp)?;
            let xp1_ball = x_ball.add(&one, wp)?;
            let res = match xm1_ball.mul(&xp1_ball, wp) {
                Ok(prod_ball) => {
                    let arg = xm1_ball.add(&prod_ball.sqrt(wp)?, wp)?;
                    work.ln_1p_ball::<B>(&arg, reborrow_cache(&mut cache))
                }
                // (x-1)(x+1) overflowed (taken by the asymptotic branch above).
                Err(FpError::Overflow(_)) => ln_2x_ball(&work, x, reborrow_cache(&mut cache)),
                Err(other) => unreachable!("mul: {other:?}"),
            }?;
            Ok(res.to_value_radius::<R>(&Context::<R>::new(wp)))
        })
    }

    /// Inverse hyperbolic tangent. Domain: `-1 < x < 1` (`x = ±1` → ±∞, `|x| > 1` is an error).
    pub fn atanh<const B: Word>(
        &self,
        x: &Repr<B>,
        mut cache: Option<&mut ConstCache>,
    ) -> FpResult<FBig<R, B>> {
        if x.is_infinite() {
            return Err(FpError::OutOfDomain);
        }
        if x.significand.is_zero() {
            // atanh(±0) = ±0
            return Ok(Exact(FBig::new(signed_zero_repr(x), *self)));
        }
        // Domain |x| < 1: |x| = 1 → ±∞ (value), |x| > 1 → error. The boundary is compared
        // *exactly* (no precision argument) because `±1` is a pole of `atanh`: `1 − 10⁻¹⁵⁵`
        // at 100 digits rounds onto `1` but is the finite `(p+155)·ln(10)/2`, not `∞`.
        match repr_cmp_same_base::<B, true>(x, &Repr::<B>::one(), None) {
            core::cmp::Ordering::Greater => return Err(FpError::OutOfDomain),
            core::cmp::Ordering::Equal => {
                return Ok(Exact(FBig::new(Repr::infinity_with_sign(x.sign()), *self)));
            }
            _ => {}
        }
        // after the exact `atanh(±1) = ±∞` row, which needs no precision to round to
        assert_limited_precision(self.precision);
        // A tiny argument: the result is `x` displaced by less than `|x|³`, on a known side.
        if let Some(r) = self.tiny_odd(x, true) {
            return r;
        }

        // atanh(x) = ln_1p(2x/(1-x)) / 2. The ratio and the `ln_1p` input error are tracked as a
        // [`Ball`]; near |x| = 1 the `2x/(1-x)` division amplifies, but the Ball tracks it (Ziv
        // retries there).
        // `+ pow_chain_guard`: the closure's `exp_compute` runs the `Bⁿ` powering chain, whose
        // radius slack is charged by the target precision (the in-closure `n` keeps deriving from
        // the growing work precision, as before). Sized once, outside the loop.
        let initial_guard = self.base_guard_digits::<B>()
            + 10
            + pow_chain_guard::<B>(1usize << (self.precision.bit_len() / 2));
        self.ziv_irrational(initial_guard, |guard| {
            let work = Context::<mode::HalfEven>::new(self.precision + guard);
            let wp = work.precision;
            let x_ball = Ball::from_rounded(work.repr_round_ref(x), wp);
            let one = Ball::exact_int(IBig::ONE, wp);
            let ratio = x_ball
                .scale_int(&IBig::from(2), wp)?
                .div(&one.sub(&x_ball, wp)?, wp)?;
            let res = work.ln_1p_ball::<B>(&ratio, reborrow_cache(&mut cache))?;
            Ok(res
                .div_int(2, wp)?
                .to_value_radius::<R>(&Context::<R>::new(wp)))
        })
    }
}

impl<R: ErrorBounds, const B: Word> FBig<R, B> {
    /// Calculate the hyperbolic sine of the floating point number.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// let a = DBig::from_str("0.5000000")?;
    /// assert_eq!(a.sinh(), DBig::from_str("0.52109531")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn sinh(&self) -> Self {
        self.context.unwrap_fp(self.context.sinh(&self.repr, None))
    }

    /// Calculate the hyperbolic cosine of the floating point number.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// let a = DBig::from_str("0.5000000")?;
    /// assert_eq!(a.cosh(), DBig::from_str("1.127626")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn cosh(&self) -> Self {
        self.context.unwrap_fp(self.context.cosh(&self.repr, None))
    }

    /// Simultaneously calculate the hyperbolic sine and cosine of the number.
    ///
    /// This is more efficient than calling [`sinh`](FBig::sinh) and [`cosh`](FBig::cosh)
    /// separately, since the two share the `exp_m1(±x)` sub-computations.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// let a = DBig::from_str("0.5000000")?;
    /// let (s, c) = a.sinh_cosh();
    /// assert_eq!(s, DBig::from_str("0.52109531")?);
    /// assert_eq!(c, DBig::from_str("1.127626")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn sinh_cosh(&self) -> (Self, Self) {
        let (s, c) = self.context.sinh_cosh(&self.repr, None);
        (self.context.unwrap_fp(s), self.context.unwrap_fp(c))
    }

    /// Calculate the hyperbolic sine of the floating point number multiplied by π, i.e.
    /// `sinh(self·π)`.
    ///
    /// Unlike [`sinh`](FBig::sinh), the ×π variant's argument ball is built from the shared π
    /// constant, so repeated calls at increasing precision reuse the cached Chudnovsky state.
    ///
    /// # Examples
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// // sinh(π/2) ≈ 2.30129890
    /// let a = DBig::from_str("0.50000000")?;
    /// assert_eq!(a.sinh_pi(), DBig::from_str("2.30129890")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn sinh_pi(&self) -> Self {
        self.context
            .unwrap_fp(self.context.sinh_pi(&self.repr, None))
    }

    /// Calculate the hyperbolic cosine of the floating point number multiplied by π, i.e.
    /// `cosh(self·π)`.
    ///
    /// # Examples
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// // cosh(π/2) ≈ 2.50917848
    /// let a = DBig::from_str("0.50000000")?;
    /// assert_eq!(a.cosh_pi(), DBig::from_str("2.50917848")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn cosh_pi(&self) -> Self {
        self.context
            .unwrap_fp(self.context.cosh_pi(&self.repr, None))
    }

    /// Simultaneously calculate the hyperbolic sine and cosine of the number multiplied by π.
    ///
    /// This is more efficient than calling [`sinh_pi`](FBig::sinh_pi) and
    /// [`cosh_pi`](FBig::cosh_pi) separately, since the two share the argument ball and the
    /// exponential composition.
    ///
    /// # Examples
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// let a = DBig::from_str("0.50000000")?;
    /// let (s, c) = a.sinh_cosh_pi();
    /// assert_eq!(s, DBig::from_str("2.30129890")?);
    /// assert_eq!(c, DBig::from_str("2.50917848")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn sinh_cosh_pi(&self) -> (Self, Self) {
        let (s, c) = self.context.sinh_cosh_pi(&self.repr, None);
        (self.context.unwrap_fp(s), self.context.unwrap_fp(c))
    }

    /// Calculate the hyperbolic tangent of the floating point number.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// let a = DBig::from_str("0.5000000")?;
    /// assert_eq!(a.tanh(), DBig::from_str("0.46211716")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn tanh(&self) -> Self {
        self.context.unwrap_fp(self.context.tanh(&self.repr, None))
    }

    /// Calculate the inverse hyperbolic sine of the floating point number.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// let a = DBig::from_str("0.5000000")?;
    /// assert_eq!(a.asinh(), DBig::from_str("0.48121183")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn asinh(&self) -> Self {
        self.context.unwrap_fp(self.context.asinh(&self.repr, None))
    }

    /// Calculate the inverse hyperbolic cosine of the floating point number.
    ///
    /// # Panics
    ///
    /// Panics if the number is less than 1 (out of domain).
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// let a = DBig::from_str("2.000000")?;
    /// assert_eq!(a.acosh(), DBig::from_str("1.316958")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn acosh(&self) -> Self {
        self.context.unwrap_fp(self.context.acosh(&self.repr, None))
    }

    /// Calculate the inverse hyperbolic tangent of the floating point number.
    ///
    /// # Panics
    ///
    /// Panics if the absolute value is greater than 1 (out of domain: not real). At
    /// `|x| = 1` the result is the signed infinity.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// let a = DBig::from_str("0.5000000")?;
    /// assert_eq!(a.atanh(), DBig::from_str("0.54930614")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn atanh(&self) -> Self {
        self.context.unwrap_fp(self.context.atanh(&self.repr, None))
    }
}

/// Is `e^|x|` (and so `sinh`, `cosh` and their ×π variants) certainly beyond the exponent
/// range? `|x| ≥ 2^(usize::BITS + 7)` is more than `2·isize::MAX·ln(B) + ln 2` for any word-sized
/// base, i.e. a result past `B^(2·isize::MAX)` — out of range at any precision. The functions
/// answer such an argument directly: their reduction would otherwise need `ln(B)` to as many
/// digits as the argument has integer digits.
fn exp_certainly_overflows<const B: Word>(x: &Repr<B>) -> bool {
    x.log2_bounds().0 > (usize::BITS + 7) as f32
}

/// The range error of `sinh(π·x)` when its loop fails: an overflow with the sign of `x` for
/// an `|x| ≥ 1` (whichever intermediate left the range — `e^(−|t|)` underflows on the way to
/// an overflowing `e^|t|`), an underflow with that sign for a fraction (`π·x` itself is below
/// the range). The intermediate's own error carries neither.
fn odd_range_error<const B: Word>(x: &Repr<B>) -> FpError {
    if top_exp(x) < 0 {
        FpError::Underflow(x.sign())
    } else {
        FpError::Overflow(x.sign())
    }
}

/// Extra guard digits for the ×π hyperbolics: the integer digits of the argument.
///
/// Their exponent `t = π·x` is formed at the working precision, so it carries a *relative*
/// error of a few work-ulps — an *absolute* error of `|x|` times that, which is what the
/// exponential turns into the relative error of the result. Without these digits a large
/// argument at a low precision leaves `t` uncertain by whole units (`x = 2^45` at 1 bit: by
/// `2^39`), and the first attempts carry a radius astronomically larger than the result.
///
/// Capped: an argument of more than a few hundred digits overflows the exponent range whatever
/// the base, which the exponential kernel reports before any radius matters.
fn pi_argument_guard<const B: Word>(x: &Repr<B>) -> usize {
    const CAP: isize = 4 * usize::BITS as isize;
    top_exp(x).clamp(0, CAP) as usize + 2
}

/// Is `|x| ≥ B^(wp/2 + 3)`, so that `x² ≥ B^(wp + 5)` lies wholly beyond the working precision?
/// Then `asinh(|x|)` and `acosh(|x|)` are `ln(2|x|)` to within `1/(2x²)`, less than one work-ulp
/// of a logarithm that is itself above 1 — and the textbook compositions should not be formed
/// at all: their `x² + 1`, `(x − 1)(x + 1)` and `1 + arg` align a unit against a magnitude of
/// `x²`, digit for digit, however astronomical the exponent.
fn square_dominates<const B: Word>(x: &Repr<B>, wp: usize) -> bool {
    bottom_exp(x) > (wp / 2 + 2) as isize
}

/// `ln(2|x|)` widened by one ulp: `asinh(|x|)` / `acosh(|x|)` when [`square_dominates`]. The
/// doubling is exact, and `ln_compute` folds the rounding of its argument itself.
fn ln_2x_ball<const B: Word>(
    work: &Context<mode::HalfEven>,
    x: &Repr<B>,
    cache: Option<&mut ConstCache>,
) -> Result<Ball<B>, FpError> {
    let two_abs = Repr::new((x.significand() * IBig::from(2)).abs(), x.exponent());
    let mut ball = work.ln_compute::<B>(&two_abs, work.precision, false, cache)?;
    let ulp = ulp_mag::<B>(&ball.mid, work.precision);
    ball.add_error(ulp);
    Ok(ball)
}

/// `±0` `Repr` carrying the sign of `x` (used by the odd hyperbolics at zero input).
fn signed_zero_repr<const B: Word>(x: &Repr<B>) -> Repr<B> {
    if x.is_neg_zero() {
        Repr::neg_zero()
    } else {
        Repr::zero()
    }
}

/// `a ± b` with a magnitude guard: when one operand sits more than `prec + 2` digits below the
/// other, it is dropped and the radius inflated by one ulp instead — a sound substitute (the
/// dropped term is < 1 ulp of the dominant one) for the plain ball add/sub, whose midpoint
/// alignment would try to materialize the astronomically large digit gap between the two
/// exponentials of `(exp(t) ± exp(−t))/2` (an out-of-memory panic for large |t|, e.g.
/// `sinh(1e14)`).
///
/// The guard is a caller-side shortcut, not the only defence — `repr_round_sum` also collapses
/// an astronomically low sticky — but it avoids the alignment entirely, which is the expensive
/// half of the operation.
fn addsub_guarded<const B: Word>(
    a: &Ball<B>,
    b: &Ball<B>,
    sub: bool,
    prec: usize,
) -> Result<Ball<B>, FpError> {
    let a_dominant = repr_cmp_same_base::<B, true>(&a.mid, &b.mid, None).is_ge();
    let (big, small) = if a_dominant { (a, b) } else { (b, a) };
    // `small ≤ big·B^−(prec+2)`, checked against an exponent-only shifted threshold (the log2
    // comparison inside `abs_cmp` short-circuits the astronomical gaps — no allocation).
    let threshold = Repr::<B>::new(
        big.mid.significand().clone(),
        big.mid
            .exponent()
            .saturating_sub(prec.saturating_add(2) as isize),
    );
    if repr_cmp_same_base::<B, true>(&small.mid, &threshold, None).is_le() {
        let mut r = if sub && !a_dominant {
            -big.clone()
        } else {
            big.clone()
        };
        // Drop the below-ulp term, replacing it with its bound: one ulp of the dominant value.
        r.add_error(ulp_mag::<B>(&r.mid, prec));
        Ok(r)
    } else if sub {
        a.sub(b, prec)
    } else {
        a.add(b, prec)
    }
}

#[cfg(all(test, feature = "std"))]
mod tests {
    use super::*;
    use crate::round::mode;

    // The closure's `exp_compute` runs the `Bⁿ` powering chain, whose radius slack used to cost
    // one systematic Ziv retry on non-power-of-two bases (`pow_chain_guard` now charges the chain
    // length to the initial guard). Pins a measured retrying point (DBig `sinh 10` @150 and
    // @600 both retried exactly once) to first-attempt certification.
    #[cfg(feature = "std")]
    #[test]
    fn sinh_certifies_first_attempt_base10() {
        let ctx = Context::<mode::HalfEven>::new(150);
        crate::ziv_retries_reset();
        let _ = ctx
            .sinh::<10>(&Repr::<10>::new(10.into(), 0), None)
            .unwrap();
        assert_eq!(
            crate::ziv_retries(),
            0,
            "DBig sinh(10) @150 should certify on the first attempt"
        );
    }
    // A result in `10^(0.301·isize::MAX)..10^isize::MAX` is representable as a `Repr` but lies
    // past the old `Mag` ceiling (`2^isize::MAX ≈ 10^(0.301·isize::MAX)`): the exported radius
    // saturated to `+∞`, which no Ziv attempt can certify, and the loop spun through its
    // exponential guard growth for hours before erroring. The `Mag` exponent field is now
    // `i128` — wide enough to bound any representable value — so the ×π hyperbolic family
    // certifies here in one retry. The input magnitude scales with the target's pointer width
    // (the 64-bit magnitude is a genuine overflow on a 32-bit `isize`).
    #[cfg(feature = "std")]
    #[test]
    fn sinh_pi_huge_magnitude_certifies() {
        let ctx = Context::<mode::HalfEven>::new(20);
        // aim `x` at `0.4·isize::MAX`: the result's decimal exponent is `π·x/ln10 ≈ 0.546·MAX`,
        // comfortably past the old ceiling (`0.301·MAX`) and short of the `Repr` range (`MAX`),
        // on every pointer width (the 64-bit magnitude would be a genuine overflow on a
        // 32-bit `isize`)
        let imax = isize::MAX as f64;
        let e = (0.4 * imax).log10().floor() as isize;
        let sig = (0.4 * imax / 10f64.powi(e as i32)).round() as i64;
        let x = Repr::<10>::new(IBig::from(sig), e);
        let past_old_ceiling = |r: &Repr<10>| r.exponent() > isize::MAX / 2;

        crate::ziv_retries_reset();
        let sh = ctx.sinh_pi::<10>(&x, None).unwrap().value();
        assert!(crate::ziv_retries() <= 1, "sinh_pi @20 should certify within one retry");
        assert!(!sh.repr().is_infinite() && past_old_ceiling(sh.repr()));

        crate::ziv_retries_reset();
        let ch = ctx.cosh_pi::<10>(&x, None).unwrap().value();
        assert!(crate::ziv_retries() <= 1);
        assert!(!ch.repr().is_infinite() && past_old_ceiling(ch.repr()));

        // the pair shares one evaluation and certifies both parts together
        crate::ziv_retries_reset();
        let (sh2, ch2) = ctx.sinh_cosh_pi::<10>(&x, None);
        assert!(crate::ziv_retries() <= 1);
        assert_eq!(sh2.unwrap().value(), sh);
        assert_eq!(ch2.unwrap().value(), ch);
    }
}
