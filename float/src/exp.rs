use core::cmp::Ordering;
use core::convert::TryInto;

use crate::{
    ball::{ulps, Ball},
    error::{assert_finite, assert_limited_precision, FpError, FpResult},
    fbig::FBig,
    math::cache::{reborrow_cache, ConstCache},
    repr::{Context, Repr, Word},
    round::{mode, ErrorBounds, Round, Rounded, Rounding::*},
};
use dashu_base::{Approximation::*, BitTest, DivRemEuclid, EstimatedLog2, Sign};
use dashu_int::{IBig, UBig};

// `|x|` (in log2) above which exp's reduction quotient `s = floor(x/ln B)` might overflow `isize`,
// so the hoisted overflow probe must run instead of the fast skip. `s` overflows when
// `|x| > isize::MAX · ln B`, i.e. `log2|x| > log2(isize::MAX) + log2(ln B)`; the minimum (over
// `B ≥ 2`) is `~isize::BITS − 1.5`, and the `−3` margin stays below it. The literal was `61` (the
// 64-bit value); on 32-bit `isize` it must be ~29 or `exp_compute`'s `s.try_into().expect()` panics
// for inputs like `exp(-2⁵⁰)` (whose `s ≈ -1.8e15` overflows 32-bit `isize`).
const EXP_OVERFLOW_PROBE_LOG2: f32 = (isize::BITS - 3) as f32;

// Maximum bit length of a `powi` exponent for which the binary squaring chain is feasible. The
// chain runs `n.bit_len() - 1` correctly-rounded squarings at a working precision that grows with
// `n.bit_len()`, and compounds relative error ~`2^nlen · ulp`; for `nlen` in the millions/billions
// (an `IBig` exponent far past `i64`) a single attempt exhausts memory. Exponents beyond `i64`
// (`nlen > 64`) only ever produce a finite result when `|base| ≈ 1` (otherwise the magnitude
// overflows the finite range), so they go to the `exp(y·ln x)` fallback instead of the chain.
const MAX_POWI_CHAIN_BITS: usize = 64;

// Guard charge for the `Bⁿ` powering chain inside `exp_compute` (the `sum.pow(Bⁿ)` binary
// exponentiation). The chain compounds the per-op radius slack, and on non-power-of-two bases
// every measured precision paid one systematic Ziv retry that base 2 never did (DBig
// `exp`/`sinh`/`powf` and base-3 `exp` across the sweep; worst case ~10 decimal digits short
// at 600 digits). A guard digit shrinks the series-entry radius
// one-to-one while the chain's amplification stays put, so the miss converts directly into
// guard digits: charging `n` (the reduction power whose bits are the chain length) leaves a
// ~3× margin over the measured miss. Base 2 is not charged: its chain squares an exact power
// with exact `Mag` base scaling (`Mag::from_base_pow::<2>` is `from_pow2`), and it measured
// zero retries at every precision. An undersized charge only costs the retry it meant to
// prevent — the loop's `max(guard, precision/2)` step still certifies on the second attempt.
pub(crate) const fn pow_chain_guard<const B: Word>(n: usize) -> usize {
    if B == 2 {
        0
    } else {
        n
    }
}

// Margin certifying a `powi` result is outside the finite range: the magnitude guard estimates the
// result's log2 as `e · log2(base)` in f64, where `e` is up to `i64::MAX` and `isize::MAX as f64`
// is itself rounded — together ~2^17 of f64 error near the boundary. A result whose log2 is within
// this margin of the threshold is deferred to the squaring chain (whose `checked_mul` catches a
// genuine overflow) rather than risk a false-positive overflow returning ±∞.
const POWI_RANGE_MARGIN: f64 = (1 << 20) as f64;

// `powi` (integer power), `powf`/`exp`/`exp_m1` route through Ziv-backed Context methods, which
// require `R: ErrorBounds` for their correctness guarantee.
impl<R: ErrorBounds, const B: Word> FBig<R, B> {
    /// Raise the floating point number to an integer power.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// # use core::str::FromStr;
    /// let a = DBig::from_str("-1.234")?;
    /// assert_eq!(a.powi(10.into()), DBig::from_str("8.188")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn powi(&self, exp: IBig) -> FBig<R, B> {
        self.context.unwrap_fp(self.context.powi(&self.repr, exp))
    }

    /// Raise the floating point number to an floating point power.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// # use core::str::FromStr;
    /// let x = DBig::from_str("1.23")?;
    /// let y = DBig::from_str("-4.56")?;
    /// assert_eq!(x.powf(&y), DBig::from_str("0.389")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn powf(&self, exp: &Self) -> Self {
        let context = Context::max(self.context, exp.context);
        context.unwrap_fp(context.powf(&self.repr, &exp.repr, None))
    }

    /// Calculate the exponential function (`eˣ`) on the floating point number.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// # use core::str::FromStr;
    /// let a = DBig::from_str("-1.234")?;
    /// assert_eq!(a.exp(), DBig::from_str("0.2911")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn exp(&self) -> FBig<R, B> {
        self.context.unwrap_fp(self.context.exp(&self.repr, None))
    }

    /// Calculate the exponential minus one function (`eˣ-1`) on the floating point number.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// # use core::str::FromStr;
    /// let a = DBig::from_str("-0.1234")?;
    /// assert_eq!(a.exp_m1(), DBig::from_str("-0.11609")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn exp_m1(&self) -> FBig<R, B> {
        self.context
            .unwrap_fp(self.context.exp_m1(&self.repr, None))
    }
}

impl<R: Round> Context<R> {
    /// Near-correct exp core: evaluate `exp(x)` (or `exp_m1(x)` when `minus_one`) at
    /// `work_precision`, returning a [`Ball`] whose radius is derived mechanically.
    ///
    /// Shared by the Ziv-backed `exp`/`exp_m1` (which retry it) and usable directly where only a
    /// near-correct value is needed. The caller must have pre-checked that the reduction quotient
    /// `s = floor(x/ln B)` fits `isize` (astronomical `|x|` overflows and is handled before the
    /// Ziv loop, since this closure can't return `Err`). `n` (the reduction power, `≈ √p`) is
    /// derived from the *target* precision and is constant across retries.
    pub(crate) fn exp_compute<const B: Word>(
        &self,
        x: &Repr<B>,
        work_precision: usize,
        minus_one: bool,
        n: usize,
        mut cache: Option<&mut ConstCache>,
    ) -> Result<Ball<B>, FpError> {
        // exp(x) = B^s · exp(r)^(Bⁿ), with r = x − s·ln(B) reduced so |r| < B⁻ⁿ.
        let context = Context::<mode::HalfEven>::new(work_precision);
        let x_ball = Ball::from_rounded(context.repr_round_ref(x), work_precision);

        // When minus_one is true and |x| < 1/B, evaluate the Maclaurin series without scaling
        // (no Bⁿ reduction, no powering — n_eff = 0).
        let no_scaling = minus_one && x_ball.mid.log2_est() < -B.log2_est();
        // `series_precision` mirrors the old FBig-op precision (max of the operands): the
        // reduction's `extra` digits ride along into the series, keeping the same guard
        // headroom the near-correct consumers (e.g. `with_base`) were tuned against.
        let (s, r_ball, n_eff, series_precision) = if no_scaling {
            (0isize, x_ball, 0usize, work_precision)
        } else {
            // The reduction quotient `s = floor(x / ln B)` amplifies ln(B)'s rounding error by
            // |x|: a 1-ulp error in ln(B) shifts `s` (and thus the result exponent) by ~|x|/ln B.
            // For large |x| the work precision is far too low to pin `s` — exp(5.7e14) at p=24 was
            // certified with the exponent off by ~1000 — so compute ln(B) with `⌈log_B|x|⌉ + 2`
            // extra digits, enough that the reduction contributes well under one work-ulp and the
            // series/powering radius bounds the total error. (The bounds, not the point estimate,
            // guard the inflation magnitude.)
            let x_log2_ub = x_ball.mid.log2_bounds().1;
            let extra = if x_log2_ub > 0.0 {
                (x_log2_ub / B.log2_est()) as usize + 2
            } else {
                2
            };
            // ln(B) as a ball: the cached bases (2, 10, powers of 2) are correctly rounded (the
            // fixed 8-ulp bound in `ln_base_ball` is sound there), while generic bases carry
            // `ln_compute`'s mechanical radius (their atanh series error can be far larger than 8).
            let logb_ball = Context::<mode::HalfEven>::new(work_precision + extra)
                .ln_base_ball::<B>(reborrow_cache(&mut cache))?;
            let x_sign = x_ball.mid.sign();
            // floor(x / ln B) on the midpoints — `div_rem_euclid` lives on FBig, so wrap the
            // bare mids (zero-cost) at their own working precisions (the old code's contexts).
            // LIMITED contexts: an unlimited-precision division would never terminate.
            let (s_big, _) = FBig::new(x_ball.mid.clone(), context).div_rem_euclid(FBig::new(
                logb_ball.mid.clone(),
                Context::new(work_precision + extra),
            ));
            let s: isize = match s_big.try_into() {
                Ok(s) => s,
                Err(_) => {
                    // |x| is astronomical — the reduction quotient overflows isize. The magnitude
                    // gate in `exp_internal` is meant to catch this first; reaching here is a
                    // gray-zone miss, so surface the range error it would have returned.
                    return Err(if x_sign == Sign::Positive {
                        FpError::Overflow(Sign::Positive)
                    } else {
                        FpError::Underflow(Sign::Positive)
                    });
                }
            };
            // r = x − s·ln(B), as a ball: the cancellation and ln(B)'s error are tracked by the
            // Ball propagation.
            let scaled = logb_ball.scale_int(&IBig::from(s), work_precision + extra)?;
            let r_ball = x_ball.sub(&scaled, work_precision + extra)?;
            (s, r_ball, n, work_precision + extra)
        };
        let r_ball = r_ball.shift(-(n_eff as isize));

        // Maclaurin series: exp(r) = 1 + Σ rⁱ/i! (exp_m1(x) = Σ xⁱ/i! when no_scaling).
        let one = Ball::exact_int(IBig::ONE, series_precision);
        let mut factorial = IBig::ONE;
        let mut pow = r_ball.clone();
        let mut sum = if no_scaling {
            r_ball.clone()
        } else {
            one.add(&r_ball, series_precision)?
        };
        let mut k = 2u32;
        loop {
            factorial *= k;
            pow = pow.mul(&r_ball, series_precision)?;

            let increase =
                pow.div(&Ball::exact(Repr::new(factorial.clone(), 0)), series_precision)?;
            if increase.mid_le_ulp_lb(&sum, series_precision) {
                break;
            }
            sum = sum.add(&increase, series_precision)?;
            k += 1;
        }

        // Omitted series tail: the exp terms shrink by r/(i+1) < 1/4 (|r| < B⁻ⁿ), so the tail is
        // < 2 ulps of sum.
        sum.add_error(ulps::<B>(&sum.mid, series_precision, 2));

        if no_scaling {
            // exp_m1(x) = sum directly.
            return Ok(sum);
        }
        // Powering: exp(r)^(Bⁿ) = sum^Bⁿ, via binary exponentiation (the compounding rounding is
        // tracked by the Ball multiplications). The chain is exact only when the series sum is
        // exact (impossible here — sum ≈ exp(r) with |r| < B⁻ⁿ), so the exact flag is ignored.
        let bn = Repr::<B>::BASE.pow(n);
        let v_ball = sum.pow(&bn, series_precision)?;

        // B^s is an exact power-of-base shift: `exp(x) = B^s · exp(r)^(Bⁿ)`.
        let v_shifted = v_ball.shift(s);

        if minus_one {
            // exp_m1(x) = exp(x) − 1; the subtraction folds one rounding ulp.
            let one = Ball::exact_int(IBig::ONE, series_precision);
            Ok(v_shifted.sub(&one, series_precision)?)
        } else {
            Ok(v_shifted)
        }
    }

    /// `exp` of a *ball* input. [`exp_compute`](Self::exp_compute) evaluates on `x.mid`;
    /// the input ball's own error `|θ| ≤ x.rad` then contributes `e^{x+rad_x}·rad_x` to the
    /// result (the exponential's derivative is itself, evaluated at the ball's *upper
    /// endpoint*): `|e^{x+θ} − e^x| ≤ e^x·(e^θ − 1) ≤ rad_x·e^{x+rad_x}`.
    ///
    /// The factor `e^{x+rad_x}` is bounded **without ever evaluating a negative-argument exp**:
    /// `e^{x+rad_x} = e^{x.mid}·e^{rad_x} ≤ ‖result‖·exp_upper(rad_x)`, where `‖result‖` is the
    /// ball's own magnitude [`Ball::mag`] — a proven upper bound on `e^{x.mid}` because the ball
    /// covers it. Both factors are essential: dropping `‖result‖` (e.g. clamping the factor to
    /// `Mag::ONE`, which is sound since `e^{x+rad_x} ≤ 1` for a nonpositive endpoint) throws away
    /// the entire `e^x` magnitude and inflates the radius by `e^{−x}` — for a large negative
    /// exponent (`powf` with a large `|y·ln x|` drives `x` to thousands) that is a relative
    /// over-estimate of hundreds of digits, and Ziv can only certify by growing the working
    /// precision past `|x|/log_B e`, turning a microsecond `powf` into seconds. `work_precision`
    /// is the precision `x` was built at.
    pub(crate) fn exp_ball<const B: Word>(
        &self,
        x: &Ball<B>,
        work_precision: usize,
        mut cache: Option<&mut ConstCache>,
    ) -> Result<Ball<B>, FpError> {
        let n = 1usize << (self.precision.bit_len() / 2);
        let mut result =
            self.exp_compute::<B>(&x.mid, work_precision, false, n, reborrow_cache(&mut cache))?;
        if !x.rad.is_zero() {
            let factor = result.mag().mul(&x.rad.exp_upper());
            result.add_error(factor.mul(&x.rad));
        }
        Ok(result)
    }

    /// Directed saturation endpoint for an FBig result that has underflowed below the smallest
    /// representable magnitude (its exponent would fall below `isize::MIN`). Outward modes round
    /// the magnitude up to the smallest `B^{isize::MIN}` of the result's sign; toward-zero, the
    /// opposite direction, and nearest round to signed zero. This mirrors the f32/f64 directed
    /// underflow and is the shared endpoint that resolves [`FpError::Underflow`] in
    /// [`Context::unwrap_fp`] — which `powi`/`powf` saturate through (their `exp` core reports the
    /// underflow) — so a directed `pow` (e.g. `pow(10, y)` ≈ `exp(y·ln 10)`) saturates to the same
    /// value `exp` does, keeping `Up ≥ Down` consistent across them. The endpoint carries the input
    /// context, so a downstream op keeps a limited precision.
    pub(crate) fn underflow_repr_endpoint<const B: Word>(&self, sign: Sign) -> Rounded<FBig<R, B>> {
        let adj = if sign == Sign::Positive {
            R::round_low_part(&IBig::ZERO, Sign::Positive, || Ordering::Less)
        } else {
            R::round_low_part(&IBig::ZERO, Sign::Negative, || Ordering::Less)
        };
        match adj {
            AddOne => Inexact(FBig::new(Repr::new(IBig::ONE, isize::MIN), *self), AddOne),
            SubOne => Inexact(
                FBig::new(
                    Repr::new(IBig::from_parts(Sign::Negative, UBig::ONE), isize::MIN),
                    *self,
                ),
                SubOne,
            ),
            _ => Inexact(FBig::new(Repr::<B>::zero_with_sign(sign), *self), NoOp),
        }
    }

    /// Directed saturation endpoint for an FBig result that has overflowed above the largest
    /// representable magnitude (its exponent would exceed `isize::MAX`). Outward modes (Up/Away for
    /// positive, Down/Away for negative) and nearest reach `±∞`; inward modes (toward-zero, and the
    /// opposite-infinity direction) saturate to the largest finite `(Bᵖ−1) × B^{isize::MAX}` — the
    /// all-`(B−1)` significand at the max exponent, mirroring MPFR's `mpfr_setmax` (which fills the
    /// significand with all 1-bits *at the output precision* — the significand is `p` digits, not
    /// the value's magnitude). The largest finite is ill-defined at unlimited precision, so the
    /// inward modes panic when `precision == 0` (the infinite endpoint needs no precision).
    pub(crate) fn overflow_repr_endpoint<const B: Word>(&self, sign: Sign) -> Rounded<FBig<R, B>> {
        let adj = if sign == Sign::Positive {
            R::round_low_part(&IBig::ONE, Sign::Positive, || Ordering::Greater)
        } else {
            R::round_low_part(&IBig::NEG_ONE, Sign::Negative, || Ordering::Greater)
        };
        match adj {
            AddOne => Inexact(FBig::new(Repr::infinity_with_sign(Sign::Positive), *self), AddOne),
            SubOne => Inexact(FBig::new(Repr::infinity_with_sign(Sign::Negative), *self), SubOne),
            _ => {
                // Largest finite at this precision: (B^p − 1) × B^{isize::MAX}.
                assert_limited_precision(self.precision);
                let max_mag = Repr::<B>::BASE.pow(self.precision) - UBig::ONE;
                Inexact(
                    FBig::new(Repr::new(IBig::from_parts(sign, max_mag), isize::MAX), *self),
                    NoOp,
                )
            }
        }
    }
}

// `powi` (integer power), `powf` (non-integer exponent), `exp`, and `exp_m1` are correctly rounded
// via the Ziv loop, so they require `R: ErrorBounds`. `powf` with an integer-valued exponent
// delegates to `powi`.
impl<R: ErrorBounds> Context<R> {
    /// Raise the floating point number to an integer power under this context, correctly rounded
    /// via a Ziv retry loop.
    ///
    /// `base^n` is computed by left-to-right binary exponentiation (repeated squaring); a negative
    /// exponent computes `(1/base)^|n|`, so the sign-dependent overflow/underflow falls out
    /// naturally. Each squaring compounds the relative error (it roughly doubles per step), so
    /// after `n.bit_len()` squarings the error is bounded by about `2^nlen · ulp` — the Ziv radius
    /// reflects that, and the loop retries with more guard digits until the working-precision
    /// interval unambiguously determines the target rounding.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// # use core::str::FromStr;
    /// use dashu_base::Approximation::*;
    /// use dashu_float::{Context, round::{mode::HalfAway, Rounding::*}};
    ///
    /// let context = Context::<HalfAway>::new(2);
    /// let a = DBig::from_str("-1.234")?;
    /// assert_eq!(context.powi(&a.repr(), 10.into()), Ok(Inexact(DBig::from_str("8.2")?, AddOne)));
    /// # Ok::<(), ParseError>(())
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if the precision is unlimited and the exponent is negative (the exact `1/base` is
    /// not finite in general).
    pub fn powi<const B: Word>(&self, base: &Repr<B>, exp: IBig) -> FpResult<FBig<R, B>> {
        if base.is_infinite() {
            return Err(FpError::InfiniteInput);
        }
        let (exp_sign, n) = exp.into_parts();
        let negative = exp_sign == Sign::Negative;
        if negative {
            // a negative exponent needs 1/base, which is not finite at unlimited precision
            assert_limited_precision(self.precision);
        }

        if n.is_zero() {
            // the exact one carries this context's precision, like every other result
            return Ok(Exact(FBig::new(Repr::one(), *self)));
        }
        if n.is_one() {
            if negative {
                // base^(-1) = 1/base: a single correctly-rounded division
                return self.div(&Repr::one(), base);
            }
            let repr = self.repr_round_ref(base);
            return self.finish_rounded(repr);
        }

        // Zero base (±0): a positive exponent gives ±0, a negative one ±inf; the sign follows |n|'s
        // parity. Short-circuit before the magnitude pre-check (whose log2 estimate is meaningless
        // for zero) and before the squaring chain (which can't start from zero).
        let odd = n.bit(0);
        if base.significand.is_zero() {
            let neg_sign = base.sign() == Sign::Negative && odd;
            if negative {
                let sign = Sign::from(neg_sign);
                return Ok(Exact(FBig::new(Repr::<B>::infinity_with_sign(sign), *self)));
            }
            let repr = if neg_sign {
                Repr::<B>::neg_zero()
            } else {
                Repr::<B>::zero()
            };
            return Ok(Exact(FBig::new(repr, *self)));
        }

        // Magnitude pre-check: the result's log2 is `signed_exp · log2|base|`; outside the finite
        // exponent range it short-circuits to overflow/underflow instead of letting the squaring
        // chain overflow mid-computation (the Ziv closure below can't return `Err`).
        //
        // Use the *bounds* of log2(base), never the point estimate `log2_est`: when base is very
        // close to 1 (a large significand with a large negative exponent), log2(base) is the
        // difference of two large terms and suffers catastrophic cancellation — `log2_est` returns
        // ~1e-4 of f32 noise rather than ~0. Scaled by a large exponent that noise crosses the
        // overflow threshold, which on 32-bit is only isize::MAX·log2(B) ≈ 7e9 (vs ≈3e19 on 64-bit),
        // so the guard fires spuriously and returns ±inf — see issue #95 (it crashed high-precision
        // `FBig::with_base` on wasm32/i686). The bounds are derived from the exact significand bit
        // length, so they don't cancel. Declare an extreme result only when a bound certifies it
        // (no false positives); anything ambiguous is computed.
        let (base_log2_lb, base_log2_ub) = base.log2_bounds();
        let base_log2_lb = base_log2_lb as f64;
        let base_log2_ub = base_log2_ub as f64;
        let threshold = (isize::MAX as f64) * (B.log2_est() as f64);
        let threshold_certain = threshold + POWI_RANGE_MARGIN;
        let exp_f64 = i64::try_from(&n).ok().map(|e| e as f64);
        // `lb_side` certifies |base| > 1 by a wide margin; `ub_side` certifies |base| < 1. (For the
        // None case |exp| is unbounded, so the bound's sign alone decides.) A negative exponent
        // swaps which side over- vs underflows.
        let lb_side = match exp_f64 {
            Some(e) => e * base_log2_lb > threshold_certain,
            None => base_log2_lb > 0.0,
        };
        let ub_side = match exp_f64 {
            Some(e) => e * base_log2_ub < -threshold_certain,
            None => base_log2_ub < 0.0,
        };
        if lb_side || ub_side {
            // |base|>1 (lb_side): positive exp → overflow, negative exp → underflow.
            // |base|<1 (ub_side): positive exp → underflow, negative exp → overflow.
            let overflow = (lb_side && !negative) || (ub_side && negative);
            let sign = Sign::from(base.sign() == Sign::Negative && odd);
            return Err(if overflow {
                FpError::Overflow(sign)
            } else {
                FpError::Underflow(sign)
            });
        }

        // |exp| doesn't fit i64 and the bounds straddle 0, so |base| is within the bounds of 1.
        // If it is *exactly* ±1 the result is ±1 for any exponent (short-circuit so the squaring
        // chain doesn't iterate over exp's enormous bit length); otherwise |base| ≈ 1 but ≠ 1, the
        // huge power is still finite, and we fall through to compute it.
        if exp_f64.is_none() && base.significand.is_one() && base.exponent == 0 {
            let repr = if base.sign() == Sign::Negative && odd {
                Repr::<B>::neg_one()
            } else {
                Repr::<B>::one()
            };
            return Ok(Exact(FBig::new(repr, *self)));
        }

        let nlen = n.bit_len();
        // Exponents past `i64` make the squaring chain infeasible (`nlen - 1` squarings at a
        // working precision that grows with `nlen`) and, when the magnitude also overflows the
        // finite range, can drive it to exhaust memory. The only finite results at that scale have
        // `|base| ≈ 1`, which the `exp(y·ln x)` fallback computes without scaling the working
        // precision with `nlen` — so it cannot allocate unboundedly.
        if nlen > MAX_POWI_CHAIN_BITS {
            let signed_exp = IBig::from_parts(exp_sign, n.clone());
            return self.powi_via_exp_log(base, &signed_exp);
        }
        // The chain runs on the magnitude `start` (base, or its reciprocal for a negative
        // exponent), whose range-error sign is the *intermediate* sign; remap any overflow/underflow
        // to the true result sign (base sign × exponent parity) so the directed endpoint is correct.
        let result_sign = Sign::from(base.sign() == Sign::Negative && odd);
        let initial_guard = nlen + self.base_guard_digits::<B>() + 2;
        self.ziv(initial_guard, |guard| {
            let pw = self.precision + guard;
            let work = Context::<mode::HalfEven>::new(pw);
            // start from base (positive exponent, always exact) or its working-precision reciprocal
            // (negative exponent, exact only when 1/base is exactly representable). A range error
            // here (e.g. 1/base underflows for an extreme base) is remapped to the result sign and
            // propagated — saturating would feed the chain an infinity or zero it can't recover from.
            let start_ball = if negative {
                match work.div(&Repr::<B>::one(), base) {
                    Ok(v) => Ball::from_rounded(v.map(FBig::into_repr), pw),
                    Err(FpError::Overflow(_)) => return Err(FpError::Overflow(result_sign)),
                    Err(FpError::Underflow(_)) => return Err(FpError::Underflow(result_sign)),
                    Err(e) => return Err(e),
                }
            } else {
                Ball::exact(base.clone())
            };
            // The squaring chain compounds the error mechanically; when the whole chain is exact
            // (exact start, no rounding anywhere) the radius stays 0 — the
            // exactly-representable directed-rounding case that no nonzero radius could certify.
            let res_ball = start_ball.pow(&n, pw).map_err(|e| match e {
                FpError::Overflow(_) => FpError::Overflow(result_sign),
                FpError::Underflow(_) => FpError::Underflow(result_sign),
                other => other,
            })?;
            Ok(res_ball.to_value_radius::<R>(&Context::<R>::new(pw)))
        })
    }

    /// Raise the floating point number to an floating point power under this context.
    ///
    /// A non-integer exponent is correctly rounded via a Ziv loop. An integer-valued exponent
    /// delegates to [`powi`](Context::powi) (binary exponentiation), which also accepts a negative
    /// base — its sign is fixed by the exponent's parity — so `pow(-x, n)` is in domain here for
    /// integer `n`. Both paths are correctly rounded.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// # use core::str::FromStr;
    /// use dashu_base::Approximation::*;
    /// use dashu_float::{Context, round::{mode::HalfAway, Rounding::*}};
    ///
    /// let context = Context::<HalfAway>::new(2);
    /// let x = DBig::from_str("1.23")?;
    /// let y = DBig::from_str("-4.56")?;
    /// assert_eq!(context.powf(&x.repr(), &y.repr(), None), Ok(Inexact(DBig::from_str("0.39")?, AddOne)));
    /// # Ok::<(), ParseError>(())
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if the precision is unlimited.
    pub fn powf<const B: Word>(
        &self,
        base: &Repr<B>,
        exp: &Repr<B>,
        cache: Option<&mut ConstCache>,
    ) -> FpResult<FBig<R, B>> {
        if base.is_infinite() || exp.is_infinite() {
            return Err(FpError::InfiniteInput);
        }
        assert_limited_precision(self.precision);

        // shortcuts: the exact results carry this context's precision, like every other result
        if exp.is_pos_zero() || exp.is_neg_zero() {
            // pow(x, ±0) = 1 for any base (IEEE 754 §9.2.1); `-0` is numerically zero, so it
            // must take the same shortcut as `+0` (otherwise a negative base falls through to
            // the OutOfDomain path below).
            return Ok(Exact(FBig::new(Repr::one(), *self)));
        } else if exp.is_one() {
            let repr = self.repr_round_ref(base);
            return self.finish_rounded(repr);
        } else if base.significand.is_zero() {
            // With a *float* exponent the result on a zero base is the positive one — this
            // matches the common float-pow convention (e.g. CPython: `(-0.0) ** y == 0.0`),
            // which doesn't track the parity of the exponent:
            //   pow(±0, y > 0) = +0,    pow(±0, y < 0) = +inf.
            // For the sign-correct result (e.g. `pow(-0, odd) = -0`), use the integer-exponent
            // [`powi`](Context::powi). Short-circuiting here also avoids the negative-base path.
            let repr = if exp.sign() == Sign::Negative {
                Repr::infinity()
            } else {
                Repr::zero()
            };
            return Ok(Exact(FBig::new(repr, *self)));
        }
        if base.is_one() {
            // pow(1, y) = 1 for any finite y (exp is finite here — infinities were rejected above).
            return Ok(Exact(FBig::new(Repr::one(), *self)));
        }

        // Integer-valued exponent: delegate to the integer-power kernel (binary exponentiation),
        // itself correctly rounded via its own Ziv loop. This sidesteps the `exp(y·ln x)`
        // amplification entirely, and lets a negative base through — `powi` fixes the sign from
        // the exponent's parity. Gated on `is_int` (a cheap exponent check) so the non-integer
        // common case skips `to_int`.
        if exp.is_int() {
            return self.powi(base, exp.to_int().value());
        }

        if base.sign() == Sign::Negative {
            // A non-integer exponent on a negative base has no real value.
            return Err(FpError::OutOfDomain);
        }

        // `base` is positive here (negative non-integer base returned OutOfDomain above).
        self.pow_exp_log(base, exp, cache)
    }

    /// `x^y = exp(y·ln x)` for `pos_base > 0`, correctly rounded via a Ziv loop — the shared core
    /// of [`powf`](Self::powf) (non-integer exponents) and the [`powi`](Self::powi) fallback for
    /// exponents past the squaring chain's feasible range.
    ///
    /// The radius is **derived mechanically**: `ln_compute`, the multiplication by the rounded
    /// exponent and [`exp_ball`](Self::exp_ball) are each [`Ball`] operations, so their errors
    /// compose through the ordinary rules. `exp` amplifies the absolute error of `y·ln x` by the
    /// result magnitude — that amplification is `exp_ball`'s input-error fold, which scales by
    /// `result.mag()` (see its doc: both factors there are load-bearing). Every radius involved
    /// is taken at the *working* precision, so it shrinks as `B^{-guard}` and the containment
    /// test converges. (A radius computed at unlimited precision would be constant across
    /// retries and never converge for a value near a rounding boundary.)
    ///
    /// Overflow/underflow of `exp(y·ln x)` is detected inside the Ziv closure by `exp` itself
    /// (which returns `Err(Overflow)` / `Err(Underflow)`) and propagated — the result is positive
    /// (argument to `exp`), so overflow is `+∞` and underflow carries `+` sign; callers that need a
    /// negative result (the `powi` fallback for a negative base) flip the sign of both the value
    /// and the error.
    fn pow_exp_log<const B: Word>(
        &self,
        pos_base: &Repr<B>,
        exp: &Repr<B>,
        mut cache: Option<&mut ConstCache>,
    ) -> FpResult<FBig<R, B>> {
        // The `exp_ball` powering chain amplifies the input radius by `Bⁿ` — the same compounding
        // [`pow_chain_guard`] charges for `exp` — but here it acts on `y·ln x`'s radius against a
        // thin `+10` guard, and *every* base measured the retry (base-2 `powf` included), so
        // the charge is unconditional. It is also the one site the
        // base-10 sweep showed `n` undersized (DBig `powf 10^0.5` @150 still retried), so the
        // chain length is charged twice.
        let initial_guard =
            self.base_guard_digits::<B>() + 10 + 2 * (1usize << (self.precision.bit_len() / 2));
        self.ziv(initial_guard, |guard| {
            let wp = self.precision + guard;
            // exp(y·ln x) as a Ball chain: the ln and the exponent rounding compose mechanically,
            // and the exp input error is folded in via `exp_ball`. The radius shrinks with guard
            // now that `ln_compute`'s s<0 reduction no longer inflates its error count.
            let ln_ball = self.ln_compute::<B>(pos_base, wp, false, reborrow_cache(&mut cache))?;
            let work = Context::<mode::HalfEven>::new(wp);
            let exp_input = Ball::from_rounded(work.repr_round_ref(exp), wp);
            let arg_ball = ln_ball.mul(&exp_input, wp)?;
            let result_ball = self.exp_ball::<B>(&arg_ball, wp, reborrow_cache(&mut cache))?;
            Ok(result_ball.to_value_radius::<R>(&Context::<R>::new(wp)))
        })
    }

    /// `powi` fallback for exponents past the squaring chain's feasible bit length: compute
    /// `base^signed_exp = exp(signed_exp · ln|base|)`. The integer exponent is an exact float
    /// (significand `|signed_exp|`, exponent `0`), so this delegates to [`pow_exp_log`](Self::pow_exp_log)
    /// — reusing its Ziv rounding — and then fixes the result sign from the
    /// exponent's parity for a negative base. The working precision never scales with
    /// `signed_exp.bit_length()`, so (unlike the squaring chain) this cannot allocate unboundedly.
    fn powi_via_exp_log<const B: Word>(
        &self,
        base: &Repr<B>,
        signed_exp: &IBig,
    ) -> FpResult<FBig<R, B>> {
        let neg_base = base.sign() == Sign::Negative;
        // `(-base)^n = (-1)^n · base^n`, so the magnitude is always `|base|^n` and only the sign
        // depends on parity. `pow_exp_log` returns the positive magnitude; flip it (and the
        // overflow/underflow sign) when the base is negative and the exponent is odd.
        let odd = signed_exp.clone().into_parts().1.bit(0);
        let result_sign = Sign::from(neg_base && odd);
        let base_mag = if neg_base {
            let (_, mag) = base.significand().clone().into_parts();
            Repr::<B>::new(IBig::from_parts(Sign::Positive, mag), base.exponent())
        } else {
            base.clone()
        };
        let exp_repr = Repr::new(signed_exp.clone(), 0);
        match self.pow_exp_log(&base_mag, &exp_repr, None) {
            Ok(rounded) => Ok(rounded.map(|v| v * result_sign)),
            Err(FpError::Overflow(_)) => Err(FpError::Overflow(result_sign)),
            Err(FpError::Underflow(_)) => Err(FpError::Underflow(result_sign)),
            Err(e) => Err(e),
        }
    }

    /// Calculate the exponential function (`eˣ`) on the floating point number under this context.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// # use core::str::FromStr;
    /// use dashu_base::Approximation::*;
    /// use dashu_float::{Context, round::{mode::HalfAway, Rounding::*}};
    ///
    /// let context = Context::<HalfAway>::new(2);
    /// let a = DBig::from_str("-1.234")?;
    /// assert_eq!(context.exp(&a.repr(), None), Ok(Inexact(DBig::from_str("0.29")?, NoOp)));
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn exp<const B: Word>(
        &self,
        x: &Repr<B>,
        cache: Option<&mut ConstCache>,
    ) -> FpResult<FBig<R, B>> {
        if x.is_infinite() {
            return Ok(Exact(FBig::new(
                match x.sign() {
                    Sign::Positive => Repr::infinity(),
                    Sign::Negative => Repr::zero(),
                },
                *self,
            )));
        }
        self.exp_internal(x, false, cache)
    }

    /// Calculate the exponential minus one function (`eˣ-1`) on the floating point number under this context.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// # use core::str::FromStr;
    /// use dashu_base::Approximation::*;
    /// use dashu_float::{Context, round::{mode::HalfAway, Rounding::*}};
    ///
    /// let context = Context::<HalfAway>::new(2);
    /// let a = DBig::from_str("-0.1234")?;
    /// assert_eq!(context.exp_m1(&a.repr(), None), Ok(Inexact(DBig::from_str("-0.12")?, SubOne)));
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn exp_m1<const B: Word>(
        &self,
        x: &Repr<B>,
        cache: Option<&mut ConstCache>,
    ) -> FpResult<FBig<R, B>> {
        if x.is_infinite() {
            return match x.sign() {
                Sign::Positive => Ok(Exact(FBig::new(Repr::infinity(), *self))),
                Sign::Negative => Ok(Exact(FBig::new(Repr::neg_one(), *self))), // exp_m1(−∞) = −1
            };
        }
        self.exp_internal(x, true, cache)
    }

    // The reduction stays in the *base-`B`* logarithm: `exp(x) = B^s · exp(r/Bⁿ)^(Bⁿ)` with
    // `r = x − s·ln B`. A base-2 form (`r = x − s·ln 2`, powering `2ⁿ`) is deliberately **not**
    // used: for a non-power-of-two base the `2^s` scaling is a multi-digit value (≈ s·log₂B⁻¹·log₁₀2
    // digits) that would have to be materialized to multiply in, where the base-`B` form is an
    // exact O(1) exponent shift; and for a power-of-two base the two forms coincide (`B = 2` ⇒
    // `ln B = ln 2`, `B^s = 2^s`, `Bⁿ = 2ⁿ`), so this formulation is already the optimal one.
    // `pow_exact(Bⁿ)` is binary exponentiation (~n·log₂B squarings), tracked exactly by the Ball.

    fn exp_internal<const B: Word>(
        &self,
        x: &Repr<B>,
        minus_one: bool,
        mut cache: Option<&mut ConstCache>,
    ) -> FpResult<FBig<R, B>> {
        assert_finite(x);
        let input_sign = x.sign();

        if x.significand.is_zero() {
            // exp(±0) = 1; exp_m1(±0) = ±0 (IEEE 754 §9.2.1 preserves the sign of zero).
            // These exact results need no rounding, so handle them before the
            // limited-precision assertion: a precision-0 (unlimited) FBig such as `FBig::ZERO`
            // must still compute exp/exp_m1 exactly. Like every result, they carry this
            // context's precision, so the next operation on them has a precision to round to.
            let repr = match minus_one {
                false => Repr::one(),
                true if input_sign == Sign::Negative => Repr::neg_zero(),
                true => Repr::zero(),
            };
            return Ok(Exact(FBig::new(repr, *self)));
        }

        assert_limited_precision(self.precision);

        // For sufficiently negative x, exp(x) is below half an ulp of -1, so exp_m1(x) is -1 plus a
        // sub-ulp residual and its rounding is fully determined (Up/Zero -> the next representable
        // above -1; the other modes -> -1). The Ziv loop cannot certify that result: the
        // working-precision value collapses to exactly -1, and a directed rounding preimage is
        // one-sided, so the containment test never resolves and the loop runs to its retry cap.
        // Short-circuit to the same mode-aware endpoint used for the underflowed case. The cutoff is
        // exp(x) < half-ulp(-1): -1 sits on a power-of-B boundary, so the spacing just below it is
        // B^-p and the cutoff is |x| > p·ln(B) + ln 2. Compare the lower bound of log2|x| against an
        // upper bound of log2(threshold) so a borderline input still falls through to Ziv (which
        // converges there) rather than being mis-rounded.
        if minus_one && input_sign == Sign::Negative {
            let thresh = self.precision as f32 * B.log2_est() * core::f32::consts::LN_2
                + core::f32::consts::LN_2;
            if x.log2_bounds().0 > thresh.log2_bounds().1 {
                return Ok(self.near_one_endpoint::<B>(Sign::Negative));
            }
        }

        // No-OOM magnitude gate: for an `x` whose exponent is near `isize::MAX`, the reduction
        // quotient `s = floor(x/ln B)` in `exp_compute` would allocate a GB-scale `IBig`, so reject
        // astronomical |x| here (via the cheap `log2_est` fast-skip) before the Ziv loop runs the
        // division. The probe inflates `ln B` with the same `⌈log_B|x|⌉ + 2` extra digits
        // `exp_compute` uses, so its `s` verdict matches the computation's. (`exp_compute` also
        // re-checks `s.try_into()` as a gray-zone backstop, propagating an error if the gate and
        // computation ever disagree — so a miss degrades to the directed endpoint, not a panic.)
        // `abs` via the [`Abs`] trait (the `f32` inherent method is std-only before 1.85, and
        // the MSRV workspace check compiles this crate without `std`); the explicit trait path
        // needs no `use`, whose import would read as unused in std builds (the inherent wins)
        if dashu_base::Abs::abs(x.log2_est()) > EXP_OVERFLOW_PROBE_LOG2 {
            let x_log2_ub = x.log2_bounds().1;
            let extra = if x_log2_ub > 0.0 {
                (x_log2_ub / B.log2_est()) as usize + 2
            } else {
                2
            };
            let probe = Context::<R>::new(self.precision + 64 + extra);
            let logb = probe.ln_base::<B>(reborrow_cache(&mut cache));
            let x_probe = FBig::new(probe.repr_round_ref(x).value(), probe);
            let s_probe = x_probe.div_rem_euclid(logb).0;
            if <isize as core::convert::TryFrom<IBig>>::try_from(s_probe).is_err() {
                // exp(huge +) overflows to +∞ (the directed endpoint handles every mode); exp(huge −)
                // is a positive value below the smallest representable, so it underflows (the directed
                // endpoint gives +0 / smallest-positive); exp_m1(huge −) ≈ −1 stays a finite value
                // just above −1 (the short-circuit above usually catches this first).
                return if input_sign == Sign::Positive {
                    Err(FpError::Overflow(Sign::Positive))
                } else if minus_one {
                    Ok(self.near_one_endpoint::<B>(Sign::Negative))
                } else {
                    Err(FpError::Underflow(Sign::Positive))
                };
            }
        }

        // Correct rounding via the Ziv loop. Guards: log_B(p) for the series summation/squaring
        // rounding, plus `n` for the Bⁿ powering amplification — halved from the pre-Ziv `2n`,
        // since Ziv (not the guard count) now certifies correctness — plus the powering chain's
        // radius charge ([`pow_chain_guard`]). `n ≈ √p` is derived from the target precision and
        // is constant across retries.
        let series_guard = self.base_guard_digits::<B>();
        let n = 1usize << (self.precision.bit_len() / 2);
        self.ziv(series_guard + n + pow_chain_guard::<B>(n), |guard| {
            Ok(self
                .exp_compute::<B>(
                    x,
                    self.precision + guard,
                    minus_one,
                    n,
                    reborrow_cache(&mut cache),
                )?
                .to_value_radius::<R>(&Context::<R>::new(self.precision + guard)))
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::round::mode;

    /// The `exp_ball` input-error fold must scale by the *result's* magnitude, not just by the
    /// input radius. For a large negative argument `exp(x)` is tiny, so an absolute fold
    /// (`rad_x`, i.e. a factor clamped to 1) over-estimates the error by `e^{−x}` — hundreds of
    /// digits. The radius then dwarfs the value and Ziv can only certify by growing the working
    /// precision past `|x|/log_B e`, which is what made `powf` with a large `|y·ln x|` take
    /// seconds per call.
    #[test]
    fn exp_ball_radius_scales_with_result_magnitude_for_negative_args() {
        type F = FBig<mode::HalfEven, 10>;
        let ctx = Context::<mode::HalfEven>::new(10);
        // mid = −6000 at precision 10 (ulp = 1e-6), rad = 10 ulps ⇒ true arg = −6000 ± 1e-5.
        let mid = F::from_parts(IBig::from(-6000000000i64), -6)
            .with_precision(10)
            .value();
        let rad = ulps::<10>(&mid.repr, 10, 10);
        let x = Ball::<10>::with_error(mid.into_repr(), rad);
        let r = ctx.exp_ball::<10>(&x, 10, None).unwrap();

        // True contribution: e^{−6000}·(e^{1e-5} − 1) ≈ 1e-2611 against a result e^{−6000} ≈
        // 1.7e-2606 — a ratio of ~1/10⁴. Asserting the radius stays under 1/100 of the result's
        // magnitude leaves ~170× margin, while the absolute fold this test pins down puts the
        // radius *above* the result by ~10^2582. (A ulp-count bound is avoided on purpose: `ulps`
        // takes its multiplier as a `Word`, which `force_bits="16"` narrows to 16 bits.)
        assert!(
            r.rad.mul(&crate::mag::Mag::from_word(100)) <= crate::mag::Mag::from_repr(&r.mid),
            "radius {:?} is not scaled by the result magnitude (result {:?})",
            r.rad,
            r.mid
        );
    }
    /// End-to-end pin for the same defect: `powf` whose exponentiation drives the `exp` argument
    /// far negative must certify on the first Ziv attempt. With an absolute input-error fold the
    /// radius never reaches the result's ulp scale and the loop burns ~9 retries at a working
    /// precision of thousands of digits (≈1.5 s at this precision, vs microseconds).
    // Retry-count assertions read the `thread_local` counter, which only exists under `std`.
    #[cfg(feature = "std")]
    #[test]
    fn powf_large_negative_exp_certifies_first_attempt() {
        type F = FBig<mode::HalfEven, 10>;
        let ctx = Context::<mode::HalfEven>::new(16);
        // base = 7.028…e71 (76 digits), exp = −84.91 ⇒ y·ln(base) ≈ −14035, result ≈ 1e-6096.
        let base = F::from_parts(
            IBig::from_str_radix(
                "7028223021191846562494387621240260047617927946605687951670131559429803281481",
                10,
            )
            .unwrap(),
            -4,
        );
        let exp = F::from_parts(IBig::from(-8491i64), -2); // −84.91
        crate::ziv_retries_reset();
        let _ = ctx.powf::<10>(base.repr(), exp.repr(), None).unwrap();
        assert_eq!(
            crate::ziv_retries(),
            0,
            "powf with a large |y·ln x| should certify on the first attempt"
        );
    }
    // The `Bⁿ` powering chain's radius slack used to cost one systematic Ziv retry on
    // non-power-of-two bases at *every* precision (`pow_chain_guard` now charges the chain
    // length to the initial guard). Pin two measured retrying points (DBig `exp 1` and base-3
    // `exp 2`/`1/3` across the sweep) to first-attempt certification.
    #[cfg(feature = "std")]
    #[test]
    fn exp_certifies_first_attempt_with_powering_chain() {
        // DBig exp(1) @ 6 digits — the smallest measured retrying precision.
        let ctx = Context::<mode::HalfEven>::new(6);
        crate::ziv_retries_reset();
        let _ = ctx.exp::<10>(&Repr::<10>::one(), None).unwrap();
        assert_eq!(crate::ziv_retries(), 0, "DBig exp(1) @6 should certify on the first attempt");

        // base-3 exp(2) @ 12 trits.
        let ctx = Context::<mode::HalfEven>::new(12);
        crate::ziv_retries_reset();
        let _ = ctx.exp::<3>(&Repr::<3>::new(2.into(), 0), None).unwrap();
        assert_eq!(
            crate::ziv_retries(),
            0,
            "base-3 exp(2) @12 should certify on the first attempt"
        );
    }
    // The powf path (`pow_exp_log`) folds `y·ln x`'s radius through the same powering chain
    // against a thin `+10` guard — the one base-2 case the charge covers unconditionally
    // (1.5^0.75 @500b and @2000b, 16^0.75 @2000b each retried once).
    #[cfg(feature = "std")]
    #[test]
    fn powf_certifies_first_attempt_base2() {
        let ctx = Context::<mode::HalfEven>::new(500);
        crate::ziv_retries_reset();
        let _ = ctx
            .powf::<2>(&Repr::<2>::new(3.into(), -1), &Repr::<2>::new(3.into(), -2), None)
            .unwrap();
        assert_eq!(
            crate::ziv_retries(),
            0,
            "powf(1.5, 0.75) @500b should certify on the first attempt"
        );
    }
    #[test]
    fn exp_ball_bounds_propagated_input_error() {
        use dashu_base::{Abs, AbsOrd};
        // The input ball's error must be amplified by e^{x+rad} in the result radius: rad has
        // to cover rad_x·e^{x+rad_x}. Regression for the missing magnitude factor in
        // `exp_ball`'s input-error fold (the old ulp-domain code dropped the significand
        // factor and let Ziv certify an interval that did not contain the true value).
        type F = FBig<mode::HalfEven, 10>;
        let ctx = Context::<mode::HalfEven>::new(10);
        // mid = 0.5 at precision 10 (ulp = 1e-10), rad = 10 ulps ⇒ true arg = 0.5000000010.
        let mid = F::from_parts(IBig::from(5000000000i64), -10)
            .with_precision(10)
            .value();
        let rad = ulps::<10>(&mid.repr, 10, 10);
        let x = Ball::<10>::with_error(mid.into_repr(), rad);
        let r = ctx.exp_ball::<10>(&x, 10, None).unwrap();
        let true_arg = F::from_parts(IBig::from(5000000010i64), -10)
            .with_precision(0)
            .value();
        let exp_true = true_arg
            .with_precision(60)
            .value()
            .exp()
            .with_precision(0)
            .value();
        let mid_f = F::new(r.mid.clone(), Context::<mode::HalfEven>::new(0));
        let diff = (mid_f - exp_true).abs();
        let bound = F::new(r.rad.to_repr::<10>(), Context::<mode::HalfEven>::new(0));
        assert!(diff.abs_cmp(&bound).is_le(), "exp_ball: |mid − true| = {diff} > rad = {bound}");
    }
}
