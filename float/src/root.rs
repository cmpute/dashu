use dashu_base::{
    ring::DivRem, Approximation, CubicRoot, EstimatedLog2, NthRoot, Sign, SquareRoot,
    SquareRootRem, UnsignedAbs,
};
use dashu_int::{IBig, UBig};

use crate::{
    ball::Ball,
    error::{assert_limited_precision, panic_root_zeroth, FpError, FpResult},
    fbig::FBig,
    mag::Mag,
    repr::{Context, Repr, Word},
    round::{mode, ErrorBounds, Round, Rounded, Rounding},
    utils::{digit_len, shl_digits, split_digits_ref},
};
use core::cmp::Ordering;

/// Binary-exponentiation power of a `Repr` at the working context precision,
/// ignoring rounding flags (the result is only a point approximation whose
/// error is bounded afterwards by the residual test).
fn repr_pow<const B: Word>(
    base: &Repr<B>,
    mut exp: usize,
    ctx: &Context<mode::HalfEven>,
) -> Result<Repr<B>, FpError> {
    let mut acc = Repr::<B>::one();
    let mut power = base.clone();
    while exp > 0 {
        if exp & 1 == 1 {
            acc = ctx.mul(&acc, &power)?.value().into_repr();
        }
        exp >>= 1;
        if exp > 0 {
            power = ctx.sqr(&power)?.value().into_repr();
        }
    }
    Ok(acc)
}

/// Lower bound on `base^exp` using downward `Mag` multiplication.
fn mag_lower_pow(mut base: Mag, mut exp: usize) -> Mag {
    let mut acc = Mag::ONE;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = acc.mul_down(&base);
        }
        exp >>= 1;
        if exp > 0 {
            base = base.mul_down(&base);
        }
    }
    acc
}

/// Conservative eligibility gate for the Newton/Ziv fast path.
///
/// The exact aligned integer root is very fast for small orders (especially
/// when `n` decomposes into square/cube roots) and small precisions, while the
/// fast path has a fixed per-call overhead and a slower base-10 kernel. Require
/// enough estimated work (`precision * n`, with a discount for orders that the
/// exact kernel decomposes into cheap small-factor stages) before taking it.
fn nth_root_fast_eligible<const B: Word>(precision: usize, n: usize) -> bool {
    if n < 5 {
        return false;
    }
    // Base 2 precision is in bits; base 10 precision is in decimal digits.
    // The decimal fast path has a higher kernel constant and needs a larger
    // minimum precision.
    let min_precision = if B == 2 { 128 } else { 100 };
    if precision < min_precision {
        return false;
    }
    // Small-factor decomposition in the exact kernel makes even orders,
    // multiples of 3, and multiples of 5 cheaper than the generic order.
    let (factor_num, factor_den) = if n % 2 == 0 {
        (1u128, 2u128)
    } else if n % 3 == 0 {
        (7u128, 10u128)
    } else if n % 5 == 0 {
        (4u128, 5u128)
    } else {
        (1u128, 1u128)
    };
    let work = (precision as u128)
        .saturating_mul(n as u128)
        .saturating_mul(factor_num);
    work >= 25_000u128.saturating_mul(factor_den)
}

impl<R: ErrorBounds, const B: Word> SquareRoot for FBig<R, B> {
    type Output = Self;
    #[inline]
    fn sqrt(&self) -> Self {
        self.context.unwrap_fp(self.context.sqrt(self.repr()))
    }
}

impl<R: Round, const B: Word> CubicRoot for FBig<R, B> {
    type Output = Self;
    #[inline]
    fn cbrt(&self) -> Self {
        self.context.unwrap_fp(self.context.cbrt(self.repr()))
    }
}

impl<R: Round, const B: Word> NthRoot for FBig<R, B> {
    type Output = Self;
    #[inline]
    fn nth_root(&self, n: usize) -> Self::Output {
        self.context
            .unwrap_fp(self.context.nth_root(n, self.repr()))
    }
}

impl<R: Round, const B: Word> FBig<R, B> {
    /// Calculate the nth root of the floating point number.
    ///
    /// For binary and decimal bases with a sufficiently large precision and
    /// order (`n >= 5`; small orders such as cube and fourth roots stay on the
    /// exact path, which is faster for them), the root is lifted by Newton
    /// iterations from a low-precision seed and its rounding is certified by an
    /// a-posteriori residual bound, retrying with a larger working precision
    /// near a rounding boundary. Other bases, small precisions/orders, and cases
    /// the certificate declines fall back to aligning the significand to up to
    /// `n · (precision + 1)` digits and computing the exact integer nth root,
    /// which is expensive for large `n`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// let a = DBig::from_str("16")?;
    /// assert_eq!(a.nth_root(4), DBig::from_str("2")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if `n` is zero, or if `n` is even and the number is negative.
    #[inline]
    pub fn nth_root(&self, n: usize) -> Self {
        self.context
            .unwrap_fp(self.context.nth_root(n, self.repr()))
    }
}

impl<R: Round> Context<R> {
    /// Calculate the cubic root of the floating point number.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// use dashu_base::Approximation::*;
    /// use dashu_float::{Context, round::{mode::HalfAway, Rounding::*}};
    ///
    /// let context = Context::<HalfAway>::new(2);
    /// let a = DBig::from_str("8")?;
    /// assert_eq!(context.cbrt(&a.repr()), Ok(Exact(DBig::from_str("2")?)));
    /// # Ok::<(), ParseError>(())
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if the precision is unlimited.
    #[inline]
    pub fn cbrt<const B: Word>(&self, x: &Repr<B>) -> FpResult<FBig<R, B>> {
        self.nth_root(3, x)
    }

    /// Calculate the nth root of the floating point number.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// use dashu_base::Approximation::*;
    /// use dashu_float::{Context, round::{mode::HalfAway, Rounding::*}};
    ///
    /// let context = Context::<HalfAway>::new(2);
    /// let a = DBig::from_str("27")?;
    /// assert_eq!(context.nth_root(3, &a.repr()), Ok(Exact(DBig::from_str("3")?)));
    /// # Ok::<(), ParseError>(())
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if `n` is zero, if the precision is unlimited, or if `n` is even and `x` is negative.
    pub fn nth_root<const B: Word>(&self, n: usize, x: &Repr<B>) -> FpResult<FBig<R, B>> {
        if x.is_infinite() {
            return Err(FpError::InfiniteInput);
        }
        assert_limited_precision(self.precision);
        if n == 0 {
            panic_root_zeroth()
        }
        debug_assert!(n < isize::MAX as usize);
        let sign = x.sign();
        if sign == Sign::Negative && n % 2 == 0 {
            return Err(FpError::OutOfDomain);
        }
        if n == 1 {
            return self.finish_rounded(self.repr_round_ref(x));
        }
        if x.significand.is_zero() {
            // An even root of -0 already errored above, so reaching here the sign is
            // preserved: odd root of ±0 is ±0.
            return Ok(Approximation::Exact(FBig::new(x.clone(), *self)));
        }

        if let Some(res) = self.nth_root_ziv::<B>(n, x) {
            return res;
        }
        self.nth_root_exact::<B>(n, x)
    }

    /// The exact integer-root path for [`Self::nth_root`].
    fn nth_root_exact<const B: Word>(&self, n: usize, x: &Repr<B>) -> FpResult<FBig<R, B>> {
        let sign = x.sign();
        // operate on the magnitude so that shifting/splitting keep a clean sign;
        // the original sign is re-applied to the result at the end.
        let xmag: IBig = x.significand.clone() * sign;

        // Adjust the significand so that the exponent is divisible by n and the root has
        // `work_precision` digits. The alignment allows two shifts that differ by n digits:
        // `+r` (padding the significand up) or `r − n` (truncating it, with the dropped
        // part kept as the sticky `low`). For an odd base `work_precision` is `precision`
        // and the padding choice (when r > 0) would produce a `precision + 1`-digit root
        // that has to be rounded in a second step — double rounding disagrees at coarse
        // midpoints. The truncating choice keeps the root at `precision` digits, so a
        // single rounding decides. An even base asks for `precision + 1` digits and drops
        // one digit in the single rounding step below instead.
        let digits = x.digits() as isize;
        let r = (x.exponent + digits).rem_euclid(n as isize);

        // An even base can round in one step from a root with one extra base-B
        // digit: the dropped digit and the exactness flag decide the rounding
        // against the half-digit midpoint without constructing a midpoint power.
        // For an odd base the half-way point is not an integer base-B digit, so
        // fall back to the exact midpoint comparison below.
        let use_extra_digit = B % 2 == 0;
        let work_precision = if use_extra_digit {
            self.precision + 1
        } else {
            self.precision
        };
        let shift =
            n as isize * work_precision as isize - digits + r - n as isize * (r > 0) as isize;
        let (signif, low, low_digits) = if shift > 0 {
            (shl_digits::<B>(&xmag, shift as usize), IBig::ZERO, 0)
        } else {
            let shift = (-shift) as usize;
            let (hi, lo) = split_digits_ref::<B>(&xmag, shift);
            (hi, lo, shift)
        };

        let mag: UBig = signif.unsigned_abs();
        let (root, exact_mag) = mag.nth_root(n);
        let exp = (x.exponent - shift) / n as isize;

        if use_extra_digit {
            debug_assert!(digit_len::<B>(root.as_ibig()) <= work_precision);
            let (top, digit) = root.div_rem(B);
            debug_assert!(digit_len::<B>(top.as_ibig()) <= self.precision);
            let signed_top: IBig = sign * top;
            let exact_root = exact_mag && low.is_zero();

            if exact_root && digit == 0 {
                let repr = Repr::new(signed_top, exp + 1);
                return Ok(Approximation::Exact(FBig::new(repr, *self)));
            }

            let adjust = R::round_low_part(&signed_top, sign, || {
                let cmp = (u128::from(digit) * 2).cmp(&u128::from(B));
                if exact_root {
                    cmp
                } else {
                    // A positive fractional remainder past the dropped digit makes
                    // an equal digit strictly greater than the midpoint.
                    match cmp {
                        Ordering::Equal => Ordering::Greater,
                        other => other,
                    }
                }
            });
            let res = Approximation::Inexact(signed_top + adjust, adjust)
                .map(|signif| Repr::new(signif, exp + 1))
                .map(|v| FBig::new(v, *self));
            return Ok(res);
        }

        // Odd-base path: root has exactly `precision` digits; compare the true
        // value against the half-ulp midpoint with an exact power comparison.
        debug_assert!(digit_len::<B>(root.as_ibig()) <= self.precision);
        let signed_root: IBig = sign * root.clone();
        let exact = exact_mag && low.is_zero();
        let res = if exact {
            Approximation::Exact(signed_root)
        } else {
            // The true value is (root + frac)·BASE^exp with frac ∈ (0, 1), where root =
            // floor(mag^(1/n)) and the fraction continues into the truncated input part
            // `low`. Comparing frac against 1/2:
            //   2·(root + frac) vs 2·root + 1
            //   ⟺ 2^n·full vs (2·root + 1)^n·BASE^low_digits
            // where full = mag·BASE^low_digits + low is the full aligned significand.
            let adjust = R::round_low_part(&signed_root, sign, || {
                let base_pow = Repr::<B>::BASE.pow(low_digits);
                let full = &mag * &base_pow + low.unsigned_abs();
                let lhs = full << n;
                let rhs = ((root.clone() << 1) + UBig::from_word(1)).pow(n) * base_pow;
                lhs.cmp(&rhs)
            });
            Approximation::Inexact(signed_root + adjust, adjust)
        };
        Ok(res
            .map(|signif| Repr::new(signif, exp))
            .map(|v| FBig::new(v, *self)))
    }

    /// Certify a rounded p-digit result from a positive-magnitude approximation
    /// `y` and an absolute error bound `error_ub` (the true magnitude is in
    /// `[y - error_ub, y + error_ub]`). Returns `None` if the interval crosses
    /// a p-digit cell boundary or a rounding midpoint, or touches a grid point
    /// (the caller retries with a larger guard).
    fn round_root_interval<const B: Word>(
        &self,
        y: &Repr<B>,
        error_ub: Mag,
        sign: Sign,
    ) -> Option<Rounded<Repr<B>>> {
        if error_ub.is_zero() || error_ub.is_infinite() {
            return None;
        }
        let p = self.precision;
        let digits = y.digits();
        if digits <= p {
            return None;
        }
        let shift = digits - p;
        let (q, rem) = split_digits_ref::<B>(y.significand(), shift);
        let rem = rem.unsigned_abs();
        if rem.is_zero() {
            return None;
        }
        let ey = y.exponent();
        let shift_isize = isize::try_from(shift).ok()?;
        let e_ulp = ey.checked_add(shift_isize)?;

        let rad_repr = error_ub.to_repr::<B>();
        if rad_repr.significand().is_zero() || rad_repr.is_infinite() {
            return None;
        }
        let lt_scaled = |coeff: &UBig| -> bool {
            if coeff.is_zero() {
                return false;
            }
            let rhs = Repr::<B>::new(IBig::from(coeff.clone()), ey);
            crate::cmp::repr_cmp_same_base::<B, true>(&rad_repr, &rhs, None).is_lt()
        };
        let base_pow = UBig::from_word(B).pow(shift);
        // The interval must stay strictly inside the grid cell q .. q+1.
        if !lt_scaled(&rem) {
            return None;
        }
        let upper_gap = base_pow.clone() - rem.clone();
        if !lt_scaled(&upper_gap) {
            return None;
        }
        // Classify against the midpoint q + 1/2.
        let half = &base_pow >> 1;
        let ordering = match rem.cmp(&half) {
            Ordering::Less => {
                let dist = half - rem;
                if !lt_scaled(&dist) {
                    return None;
                }
                Ordering::Less
            }
            Ordering::Greater => {
                let dist = rem - half;
                if !lt_scaled(&dist) {
                    return None;
                }
                Ordering::Greater
            }
            Ordering::Equal => return None,
        };

        let signed_q: IBig = sign * q;
        let adjust = R::round_low_part(&signed_q, sign, || ordering);
        let sig = signed_q + adjust;
        Some(Approximation::Inexact(Repr::new(sig, e_ulp), adjust))
    }

    /// Ziv-style fast path: lift a low-precision correctly-rounded root by Newton
    /// iterations at doubling precision, derive a rigorous a-posteriori error
    /// bound from the residual, and certify the final p-digit rounding from the
    /// resulting interval. Returns `None` to fall back to the exact integer-root
    /// path.
    fn nth_root_ziv<const B: Word>(&self, n: usize, x: &Repr<B>) -> Option<FpResult<FBig<R, B>>> {
        // Fast path supports the two normalized bases used by the public float types:
        // for base 2 and 10, an exact nth root requires the normalized exponent to be
        // divisible by n and the significand to be a perfect nth power.
        if n >= isize::MAX as usize || !(B == 2 || B == 10) {
            return None;
        }
        if !nth_root_fast_eligible::<B>(self.precision, n) {
            return None;
        }
        let bits_per_digit = if B.is_power_of_two() {
            B.trailing_zeros() as usize
        } else {
            4
        };
        let nbits = (usize::BITS - n.leading_zeros()) as usize;
        let seed_bits = 2 * nbits + 32;
        let seed_digits = (seed_bits + bits_per_digit - 1) / bits_per_digit;
        if seed_digits >= self.precision {
            return None;
        }

        let sign = x.sign();
        let x_pos = if sign == Sign::Negative {
            -x.clone()
        } else {
            x.clone()
        };

        // Exactness check. For base 2/10 (normalized significands not divisible by
        // the base), an exact root requires exponent % n == 0 and a perfect nth
        // power significand; only the rarely-taken divisible-exponent branch needs
        // an integer nth root (of the p-digit significand, not n·p aligned digits).
        if x.exponent.rem_euclid(n as isize) == 0 {
            let sig_mag: UBig = x.significand.clone().unsigned_abs();
            let (root_i, exact_i) = sig_mag.nth_root(n);
            if exact_i {
                let root_sig = IBig::from_parts(sign, root_i);
                if digit_len::<B>(&root_sig) <= self.precision {
                    let repr = Repr::<B>::new(root_sig, x.exponent / n as isize);
                    return Some(Ok(Approximation::Exact(FBig::new(repr, *self))));
                }
                // Exact value needs rounding at the target precision: let the
                // exact path handle its rounding mode and adjustment flag.
                return None;
            }
        }

        // Low-precision correctly-rounded seed: a point approximation whose error
        // the Newton lifting drives down quadratically. Each stage's rounding is
        // controlled by the working precision; the final result is certified with
        // an a-posteriori residual bound, not by interval-propagating the seed error
        // (naive interval Newton does not capture the y / y^{n-1} cancellation and
        // leaves the radius at the seed's error).
        let seed_prec = seed_digits;
        let seed_ctx = Context::<mode::HalfEven>::new(seed_prec);
        let seed_repr = match seed_ctx.nth_root_exact::<B>(n, &x_pos) {
            Ok(Approximation::Inexact(v, _)) => v.into_repr(),
            Ok(Approximation::Exact(_)) | Err(_) => return None,
        };

        let log_b_n_upper = if B.is_power_of_two() {
            let bbits = B.trailing_zeros() as usize;
            (nbits + bbits - 1) / bbits
        } else {
            (nbits + 2) / 3 + 1
        };
        let n_ubig = UBig::from(n);
        let n_ibig = IBig::from(n);
        let n_minus_1_ibig = IBig::from(n - 1);
        let x_ball = Ball::exact(x_pos.clone());
        let initial_guard = self.base_guard_digits::<B>() + log_b_n_upper + 8;
        let mut guard = initial_guard;

        // The retry loop mirrors the Ziv guard growth but cannot reuse the shared
        // `ziv` driver: `nth_root` keeps `R: Round` (not `R: ErrorBounds`), so the
        // custom `round_root_interval` classifier below decides containment with
        // `R::round_low_part`. It therefore intentionally does not update the Ziv
        // retry/trace hooks.
        for _ in 0..4 {
            let target = self.precision.saturating_add(guard);
            let computed = (|| -> Result<(Repr<B>, Mag), FpError> {
                let mut y = seed_repr.clone();
                let mut cur = seed_prec;
                while cur < target {
                    let next = (2 * cur)
                        .saturating_sub(log_b_n_upper + 8)
                        .max(cur + 1)
                        .min(target);
                    let ctx = Context::<mode::HalfEven>::new(next);
                    let y_pow = repr_pow(&y, n - 1, &ctx)?;
                    let quotient = ctx.div(&x_pos, &y_pow)?.value().into_repr();
                    let n1_repr = Repr::<B>::new(n_minus_1_ibig.clone(), 0);
                    let scaled = ctx.mul(&y, &n1_repr)?.value().into_repr();
                    let sum = ctx.add(&scaled, &quotient)?.value().into_repr();
                    let n_repr = Repr::<B>::new(n_ibig.clone(), 0);
                    y = ctx.div(&sum, &n_repr)?.value().into_repr();
                    cur = next;
                }

                // A-posteriori error bound: |y - root| <= |y^n - x| / (n * xi^{n-1})
                // for xi between y and root. Bound |y^n - x| with a Ball around the
                // exact point y, and lower-bound xi via x >= y_low^n - U.
                let y_pow_n = Ball::exact(y.clone()).pow(&n_ubig, target)?;
                let residual = y_pow_n.sub(&x_ball, target)?;
                let residual_ub = Mag::from_repr(&residual.mid).add(&residual.rad);
                let y_low = Mag::from_repr_lower(&y);
                let y_low_pow_nm1 = mag_lower_pow(y_low, n - 1);
                let y_low_pow_n = y_low_pow_nm1.mul_down(&y_low);
                if y_low_pow_n.is_zero() || residual_ub.is_infinite() {
                    return Err(FpError::ZivRetryLimitExceeded);
                }
                let delta = residual_ub.div(&y_low_pow_n);
                let one_minus_delta = Mag::ONE.sub_down(&delta);
                if one_minus_delta.is_zero() {
                    return Err(FpError::ZivRetryLimitExceeded);
                }
                let xi_low = y_low.mul_down(&one_minus_delta);
                let denom = mag_lower_pow(xi_low, n - 1).mul_down(&Mag::from_int(&IBig::from(n)));
                if denom.is_zero() {
                    return Err(FpError::ZivRetryLimitExceeded);
                }
                let error_ub = residual_ub.div(&denom);
                if error_ub.is_infinite() {
                    return Err(FpError::ZivRetryLimitExceeded);
                }
                Ok((y, error_ub))
            })();

            if let Ok((y, error_ub)) = computed {
                if let Some(rounded) = self.round_root_interval::<B>(&y, error_ub, sign) {
                    return Some(self.finish_rounded(rounded));
                }
            }
            let step = core::cmp::max(guard, self.precision / 2).max(1);
            guard = guard.saturating_add(step).min(usize::MAX - self.precision);
        }
        None
    }
}

impl<R: ErrorBounds> Context<R> {
    /// Calculate the square root of the floating point number (correctly rounded).
    ///
    /// The integer square root of the exponent-aligned significand (which carries ~2·p digits) is
    /// computed exactly, and its rounding to `p` digits is decided in a single step from the round
    /// digit and the `sqrtrem` remainder (the sticky bit) — the same principle as MPFR. When the
    /// root has `p + 1` digits it is rounded directly to `p` digits, avoiding the double rounding
    /// that a rem-vs-root + re-round path incurs. For a power-of-two base this fast path is already
    /// correctly rounded; for other bases the result is additionally certified by a Ziv loop (the
    /// base-`B` digit alignment of an integer square root is only clean when the base is a power of
    /// two).
    ///
    /// # Panics
    ///
    /// Panics if the precision is unlimited.
    pub fn sqrt<const B: Word>(&self, x: &Repr<B>) -> FpResult<FBig<R, B>> {
        if x.is_infinite() {
            return Err(FpError::InfiniteInput);
        }
        if x.significand.is_zero() {
            // sqrt(+0) = +0, sqrt(-0) = -0 (preserve the sign of zero). Exact, so handle
            // it before the limited-precision assertion: a precision-0 (unlimited) value
            // such as the one from `try_from(0.0)` must still compute sqrt(0) exactly.
            return Ok(Approximation::Exact(FBig::new(x.clone(), *self)));
        }
        assert_limited_precision(self.precision);
        if x.sign() == Sign::Negative {
            return Err(FpError::OutOfDomain);
        }

        // One-step correctly-rounded sqrt of the (finite, positive, limited) input at a working
        // precision, used directly by the power-of-two fast path and by the Ziv loop otherwise.
        let sqrt_rounded = |guard: usize| -> FpResult<FBig<R, B>> {
            let gctx = Context::<R>::new(self.precision + guard);
            let p = gctx.precision;

            // Adjust the significand so the exponent is even, with ~2p significant digits.
            let digits = x.digits() as isize;
            let shift = p as isize * 2 - (digits & 1) + (x.exponent & 1) - digits;
            let (signif, low, low_digits) = if shift > 0 {
                (shl_digits::<B>(&x.significand, shift as usize), IBig::ZERO, 0)
            } else {
                let shift = (-shift) as usize;
                let (hi, lo) = split_digits_ref::<B>(&x.significand, shift);
                (hi, lo, shift)
            };

            let (root, rem) = signif.unsigned_abs().sqrt_rem();
            let exp = (x.exponent - shift) / 2;
            let exact = rem.is_zero() && low.is_zero();
            // The root has `p` or `p+1` base-B digits, decided exactly in O(1) from the shifted
            // significand's digit count: `signif` carries `2p − (digits&1) + (exp&1)` digits, so it
            // has 2p+1 digits (root has p+1) exactly when the significand's digit count is even and
            // the input exponent is odd.
            let root_is_p1 = (digits & 1) == 0 && (x.exponent & 1) == 1;

            // The result's exponent. A p+1-digit root is rounded to p digits by dropping the lowest
            // base-B digit (`r = root / B`), which shifts the value by one base-B digit: `exp + 1`.
            // The arithmetic works on the unsigned `root`; it is converted to `IBig` only where
            // `round_low_part` (signed) and the result's `+ Rounding` need it.
            let (sig, adjust, result_exp) = if !root_is_p1 {
                // p-digit root: the remainder (and any truncated input) decide the rounding. An
                // integer sqrt has no exact half-tie (`sqrt(n) = root + 1/2` would require
                // `4·rem = 2·root + 1`, impossible), so the rem-vs-root comparison is the exact
                // single rounding.
                let adjust = if exact {
                    Rounding::NoOp
                } else {
                    R::round_low_part(root.as_ibig(), Sign::Positive, || {
                        rem.cmp(&root)
                            .then_with(|| (low << 2).cmp(&Repr::<B>::BASE.pow(low_digits).into()))
                    })
                };
                (IBig::from(root), adjust, exp)
            } else {
                // p+1-digit root: round to p digits in one step. `r` = top p digits, `d` = round
                // digit (a Word, from the single `div_rem`).
                let (r, d) = root.div_rem(B);
                let adjust = if exact {
                    // The exact p+1-digit root: a clean rounding of `2·d` vs `B`, ties per the mode
                    // (`2·d = B` is the real half-tie; `d vs ⌊B/2⌋` would mis-round odd bases).
                    R::round_low_part(r.as_ibig(), Sign::Positive, || (d * 2).cmp(&B))
                } else {
                    // The true value is strictly above `root` (sticky remainder / truncated input),
                    // so a round digit at the real half (2·d = B) is strictly past the half — report
                    // Greater so every mode (including the directed ones) rounds from the correct
                    // side. Delegating to `round_low_part` is what makes directed modes work: they
                    // ignore the comparison and truncate/extend per their own direction.
                    R::round_low_part(r.as_ibig(), Sign::Positive, || match (d * 2).cmp(&B) {
                        Ordering::Equal => Ordering::Greater,
                        other => other,
                    })
                };
                (IBig::from(r), adjust, exp + 1)
            };

            let res = if exact && !root_is_p1 {
                Approximation::Exact(sig)
            } else {
                Approximation::Inexact(sig + adjust, adjust)
            };
            Ok(res
                .map(|signif| Repr::new(signif, result_exp))
                .and_then(|v| gctx.repr_round(v))
                .map(|v| FBig::new(v, gctx)))
        };

        if B.is_power_of_two() {
            sqrt_rounded(0)
        } else {
            // Near-correct kernel, mechanical radius: the base-`B` digit alignment of the integer
            // square root is only clean when the base is a power of two, so for other bases the
            // single rounding step is bounded by one ulp at the working precision — the same
            // assumption every other [`Ball`] operator makes of its kernel.
            //
            // Routing it through `Ball::from_rounded` also gives an *exact* root `rad == 0`, and
            // that is load-bearing: a zero radius is the only one Ziv can certify against a
            // one-sided directed preimage (`Down`'s `[y, y+ulp)` cannot contain `[y−r, y+r]` for
            // any `r > 0`). With a blanket `value.ulp()` the loop never converged on a perfect
            // square — `sqrt(4)` in base 10 under `Down`/`Up`/`Zero` doubled its working precision
            // to ~10^8 digits instead of returning `2`.
            let initial_guard = crate::utils::ceil_usize(self.precision.log2_est()) + 10;
            self.ziv(initial_guard, |guard| {
                let wp = self.precision + guard;
                let rounded = sqrt_rounded(guard)?;
                Ok(Ball::from_rounded(rounded.map(FBig::into_repr), wp)
                    .to_value_radius::<R>(&Context::<R>::new(wp)))
            })
        }
    }

    /// Compute `sqrt(a² + b²)` without spurious overflow/underflow.
    ///
    /// This is the overflow-safe scaled sum-of-squares: the larger-magnitude operand is never
    /// squared. Writing `m = max(|a|, |b|)` and `r = min(|a|,|b|) / m` (so `|r| ≤ 1`), the result is
    /// `m · sqrt(1 + r²)`, where `1 + r² ∈ [1, 2]` cannot overflow. The result is correctly rounded
    /// via a Ziv retry loop (`hypot(±inf, ·) = +inf`, `hypot(0, 0) = +0`).
    ///
    /// This is a field-arithmetic-class op (no constant cache), like `sqrt`/`atan2`.
    ///
    /// # Panics
    ///
    /// Panics if the precision is unlimited.
    pub fn hypot<const B: Word>(&self, a: &Repr<B>, b: &Repr<B>) -> FpResult<FBig<R, B>> {
        if a.is_infinite() || b.is_infinite() {
            return Ok(Approximation::Exact(FBig::new(Repr::infinity(), *self)));
        }
        assert_limited_precision(self.precision);
        if a.significand.is_zero() && b.significand.is_zero() {
            return Ok(Approximation::Exact(FBig::new(Repr::zero(), *self)));
        }

        // magnitudes, ordered large >= small (both finite, not both zero here)
        let a_mag = if a.sign() == Sign::Negative {
            -a.clone()
        } else {
            a.clone()
        };
        let b_mag = if b.sign() == Sign::Negative {
            -b.clone()
        } else {
            b.clone()
        };
        let (large, small) = if a_mag.cmp(&b_mag).is_ge() {
            (a_mag, b_mag)
        } else {
            (b_mag, a_mag)
        };

        if small.significand.is_zero() {
            // hypot(x, 0) = |x|; `large` is already a magnitude.
            return self.finish_rounded(self.repr_round_ref(&large));
        }

        // The result is `sqrt(large² + small²)`, i.e. ∈ [large, large·√2]. It overflows only when
        // `large` is so large that the result reaches the infinity sentinel exponent — unreachable
        // for real inputs, but pre-checked here so the Ziv closure can use infallible `FBig`
        // arithmetic.
        if large.exponent >= isize::MAX - 1 {
            return Err(FpError::Overflow(Sign::Positive));
        }

        let initial_guard = crate::utils::ceil_usize(self.precision.log2_est()) + 10;
        self.ziv(initial_guard, |guard| {
            let gctx = Context::<mode::HalfEven>::new(self.precision + guard);
            // result = sqrt(large² + small²), with both operands scaled down by `k` base-B digits
            // before squaring (so `large²` can't overflow the exponent) and the root scaled back:
            // sqrt(L² + S²) · B^k = sqrt(large² + small²) for L = large·B⁻ᵏ, S = small·B⁻ᵏ. No
            // division — so for integer inputs every step is exact (MPFR's `exact` flag), and an
            // all-exact chain yields the exact true value. The tracking variants report radius 0
            // then, which `ziv` accepts without the containment test (it can't certify an
            // exactly-representable result under directed rounding — e.g. hypot(3,4)=5,
            // hypot(5,12)=13 — which sits on a one-sided preimage boundary).
            // Scale down by the largest raw exponent of the *two* operands: base-B
            // normalization can leave the smaller value with the larger raw exponent
            // (e.g. `4·2^e` normalizes to `1·2^(e+2)`), and it is small's square that
            // would then collide with the infinity sentinel.
            let k = (large.exponent.max(small.exponent) as i128 - (isize::MAX as i128 - 2) / 2)
                .max(0) as isize;
            let wp = gctx.precision;
            // The input roundings' exactness folds through `from_rounded`: an exact input keeps
            // `rad = 0`, so an all-exact chain (integer inputs, no rounding anywhere) carries a
            // zero radius — the exactly-representable directed-rounding case that no nonzero
            // radius could certify (e.g. hypot(3,4)=5, hypot(5,12)=13).
            let large_ball = Ball::from_rounded(gctx.repr_round_ref(&large), wp);
            let small_ball = Ball::from_rounded(gctx.repr_round_ref(&small), wp);
            // The shifted balls are used twice (the square), so bind them once — a shift is a full
            // O(p) clone otherwise.
            let l = large_ball.shift(-k);
            let s = small_ball.shift(-k);
            let l_sq = l.mul(&l, wp)?;
            let s_sq = s.mul(&s, wp)?;
            let sum = l_sq.add(&s_sq, wp)?;
            let root = sum.sqrt(wp)?;
            let result = root.shift(k); // exact exponent shift — scales back, radius unchanged
            Ok(result.to_value_radius::<R>(&Context::<R>::new(wp)))
        })
    }
}

impl<R: ErrorBounds, const B: Word> FBig<R, B> {
    /// Calculate the square root of the floating point number (correctly rounded).
    ///
    /// # Panics
    ///
    /// Panics if the precision is unlimited.
    #[inline]
    pub fn sqrt(&self) -> Self {
        self.context.unwrap_fp(self.context.sqrt(&self.repr))
    }

    /// Compute `sqrt(self² + other²)` without spurious overflow/underflow.
    ///
    /// The result precision is `max(self.precision(), other.precision())`. See
    /// [`Context::hypot`] for the overflow-safety strategy.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// let a = DBig::from_str("3")?;
    /// let b = DBig::from_str("4")?;
    /// assert_eq!(a.hypot(&b), DBig::from_str("5")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if the precision is unlimited.
    #[inline]
    pub fn hypot(&self, other: &Self) -> Self {
        let context = Context::max(self.context, other.context);
        context.unwrap_fp(context.hypot(&self.repr, &other.repr))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::round::mode;

    #[test]
    fn nth_root_fast_path_gates() {
        let x = Repr::<2>::new(IBig::from(3), 0);
        let ctx = Context::<mode::HalfEven>::new(1000);
        assert!(ctx.nth_root_ziv(60, &x).is_some());
        // Low precision, small orders, and non-{2,10} bases stay on the exact path.
        assert!(Context::<mode::HalfEven>::new(100)
            .nth_root_ziv(60, &x)
            .is_none());
        assert!(ctx.nth_root_ziv(4, &x).is_none());
        let x3 = Repr::<3>::new(IBig::from(2), 0);
        assert!(Context::<mode::HalfEven>::new(2000)
            .nth_root_ziv(60, &x3)
            .is_none());
    }
}
