use dashu_base::{
    ring::DivRem, Approximation, CubicRoot, Sign, SquareRoot, SquareRootRem, UnsignedAbs,
};
use dashu_int::{IBig, UBig};

use crate::{
    error::{assert_limited_precision, panic_root_zeroth, FpError, FpResult},
    fbig::FBig,
    repr::{Context, Repr, Word},
    round::{ErrorBounds, Round},
    utils::{digit_len, shl_digits, split_digits_ref},
};
use core::cmp::Ordering;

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

impl<R: Round, const B: Word> FBig<R, B> {
    /// Calculate the nth root of the floating point number.
    ///
    /// When `n` is large the computation can be expensive — the significand is
    /// aligned to up to `n · precision` digits before the integer root is taken, and
    /// the integer Newton iteration works with numbers of that size. For large
    /// `n` consider [`powf`][`FBig::powf`] with a rational exponent `1 / n`
    /// as a faster approximate alternative.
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
    /// Panics if the precision is unlimited (unless `x` is zero).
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
    /// Panics if `n` is zero, or if the precision is unlimited (unless the root is trivially
    /// exact: `x` is zero, or `n` is one).
    pub fn nth_root<const B: Word>(&self, n: usize, x: &Repr<B>) -> FpResult<FBig<R, B>> {
        if x.is_infinite() {
            return Err(FpError::InfiniteInput);
        }
        if n == 0 {
            panic_root_zeroth()
        }
        debug_assert!(n < isize::MAX as usize);
        if x.significand.is_zero() {
            // The root of a zero is an exact zero for every `n`, resolved before the domain
            // check below (`-0` is a zero, not a negative number). An odd root keeps the sign
            // of the zero; an even root is `+0`, as IEEE 754 defines rootn(±0, n) for even
            // `n > 0`. (`sqrt(-0)` is `-0`, also as IEEE 754 defines it, so `nth_root(2, -0)`
            // and `sqrt(-0)` differ in the sign of the zero.) The zero also must not reach the
            // integer root: UBig::ZERO.nth_root(n) erroneously returns ONE.
            let zero = if n % 2 == 0 { Repr::zero() } else { x.clone() };
            return Ok(Approximation::Exact(FBig::new(zero, *self)));
        }
        let sign = x.sign();
        if sign == Sign::Negative && n % 2 == 0 {
            return Err(FpError::OutOfDomain);
        }
        if n == 1 {
            return self.finish_rounded(self.repr_round_ref(x));
        }
        // (after the exact shortcuts: a precision-0 zero such as `FBig::try_from(0.0)` or
        // `DBig::ZERO` has an exact root, as it does for `sqrt`)
        assert_limited_precision(self.precision);

        // operate on the magnitude so that shifting/splitting keep a clean sign;
        // the original sign is re-applied to the result at the end.
        let xmag: IBig = x.significand.clone() * sign;

        // Adjust the significand so that the exponent is divisible by n and the root of the
        // aligned significand carries exactly `precision` digits. The alignment allows two
        // shifts that differ by n digits: `+r` (padding the significand up) or `r − n`
        // (truncating it, with the dropped part kept as the sticky `low`). When r > 0 the
        // padding choice yields n·precision + r aligned digits whose root carries
        // `precision + 1` digits, which would then have to be rounded to the precision in a
        // second step — and the two roundings disagree exactly at midpoints of the coarse
        // grid (round-to-integer-then-re-round is a double rounding). The truncating choice
        // keeps the root at exactly `precision` digits, so a single rounding decides.
        //
        // The exponent arithmetic is done in `i128`: the exponent can sit anywhere in the `isize`
        // range, and neither `exponent + digits` nor `exponent − shift` need fit it (the result
        // exponent, about `exponent / n`, always does).
        let wide_n = n as i128;
        let digits = x.digits() as i128;
        let r = (x.exponent as i128 + digits).rem_euclid(wide_n);
        let shift = wide_n * self.precision as i128 - digits + r - wide_n * (r > 0) as i128;
        let (signif, low, low_digits) = if shift > 0 {
            (shl_digits::<B>(&xmag, shift as usize), IBig::ZERO, 0)
        } else {
            let shift = (-shift) as usize;
            let (hi, lo) = split_digits_ref::<B>(&xmag, shift);
            (hi, lo, shift)
        };

        let mag: UBig = signif.unsigned_abs();
        let root: UBig = mag.nth_root(n);
        let rem: UBig = &mag - root.clone().pow(n);
        let exp = ((x.exponent as i128 - shift) / wide_n) as isize;

        let signed_root: IBig = sign * root.clone();
        debug_assert!(digit_len::<B>(root.as_ibig()) <= self.precision);

        let res = if rem.is_zero() && low.is_zero() {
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
            Approximation::Inexact(signed_root.clone() + adjust, adjust)
        };
        Ok(res
            .map(|signif| Repr::new(signif, exp))
            .map(|v| FBig::new(v, *self)))
    }
}

impl<R: ErrorBounds> Context<R> {
    /// Calculate the square root of the floating point number (correctly rounded).
    ///
    /// The integer square root of the exponent-aligned significand (which carries ~2·p digits) is
    /// computed exactly, and its rounding to `p` digits is decided in a single step from the round
    /// digit and the `sqrtrem` remainder (the sticky part) — the same principle as MPFR. When the
    /// root has `p + 1` digits it is rounded directly to `p` digits, avoiding the double rounding
    /// that a rem-vs-root + re-round path incurs. The decision is exact in every base, so the
    /// result (and its `Exact`/`Inexact` flag) needs no further certification.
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
        let p = self.precision;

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
        // `exponent − shift` is even by construction, but can leave the `isize` range for an
        // exponent next to its limits (the halved value always fits).
        let exp = ((x.exponent as i128 - shift as i128) / 2) as isize;
        let exact = rem.is_zero() && low.is_zero();
        // The root has `p` or `p+1` base-B digits, decided exactly in O(1) from the shifted
        // significand's digit count: `signif` carries `2p − (digits&1) + (exp&1)` digits, so it
        // has 2p+1 digits (root has p+1) exactly when the significand's digit count is even and
        // the input exponent is odd.
        let root_is_p1 = (digits & 1) == 0 && (x.exponent & 1) == 1;

        // For an inexact root the true value is `root + frac` with `frac ∈ (0, 1)`. Comparing
        // `frac` against 1/2: `(root + 1/2)² = root² + root + 1/4`, so it is `rem` against `root`,
        // then the truncated input fraction `low / B^low_digits` against 1/4.
        let frac_half_test = || {
            rem.cmp(&root)
                .then_with(|| (&low << 2).cmp(&Repr::<B>::BASE.pow(low_digits).into()))
        };

        // The result's exponent. A p+1-digit root is rounded to p digits by dropping the lowest
        // base-B digit (`r = root / B`), which shifts the value by one base-B digit: `exp + 1`.
        // The arithmetic works on the unsigned `root`; it is converted to `IBig` only where
        // `round_low_part` (signed) and the result's `+ Rounding` need it.
        let (res, result_exp) = if !root_is_p1 {
            // p-digit root: the remainder (and any truncated input) decide the rounding.
            let res = if exact {
                Approximation::Exact(IBig::from(root))
            } else {
                let adjust = R::round_low_part(root.as_ibig(), Sign::Positive, frac_half_test);
                Approximation::Inexact(IBig::from(root.clone()) + adjust, adjust)
            };
            (res, exp)
        } else {
            // p+1-digit root: round to p digits in one step. `r` = top p digits, `d` = round
            // digit (a Word, from the single `div_rem`).
            let (r, d) = root.clone().div_rem(B);
            let res = if exact && d == 0 {
                // the dropped digit is zero: the root fits the precision as it is
                Approximation::Exact(IBig::from(r))
            } else {
                // The dropped part is `d + frac` (in units of the round digit), compared against
                // half the base. An exact root (`frac = 0`) is a clean `2·d` vs `B`, ties per the
                // mode. Otherwise the value is strictly above `d`: `2·d ≥ B` is past the half,
                // `2·d + 2 ≤ B` is below it, and the one remaining case (`2·d + 1 = B`, odd bases
                // only) is decided by `frac` against 1/2.
                let (d2, b) = (2 * d as u128, B as u128);
                let adjust = R::round_low_part(r.as_ibig(), Sign::Positive, || {
                    if exact {
                        d2.cmp(&b)
                    } else if d2 >= b {
                        Ordering::Greater
                    } else if d2 + 2 <= b {
                        Ordering::Less
                    } else {
                        frac_half_test()
                    }
                });
                Approximation::Inexact(IBig::from(r) + adjust, adjust)
            };
            (res, exp + 1)
        };

        Ok(res.map(|signif| FBig::new(Repr::new(signif, result_exp), *self)))
    }

    /// Compute `sqrt(a² + b²)` without spurious overflow/underflow.
    ///
    /// Both operands are scaled by the same power of the base (an exact exponent shift) so that
    /// the larger one is just below 1; the sum of the scaled squares is then computed exactly and
    /// its correctly rounded square root is scaled back. The squares therefore cannot leave the
    /// exponent range, wherever the operands sit in it, and a range error is reported only when
    /// the result itself is out of range. An operand too small to affect the other beyond a
    /// sticky part is not squared at all. The result is correctly rounded
    /// (`hypot(±inf, ·) = +inf`, `hypot(0, 0) = +0`).
    ///
    /// This is a field-arithmetic-class op (no constant cache), like `sqrt`/`atan2`.
    ///
    /// # Panics
    ///
    /// Panics if the precision is unlimited (unless both operands are zero).
    pub fn hypot<const B: Word>(&self, a: &Repr<B>, b: &Repr<B>) -> FpResult<FBig<R, B>> {
        if a.is_infinite() || b.is_infinite() {
            return Ok(Approximation::Exact(FBig::new(Repr::infinity(), *self)));
        }
        if a.significand.is_zero() && b.significand.is_zero() {
            // exact, so resolved before the limited-precision assertion (like `sqrt(0)`): a
            // precision-0 zero such as `FBig::try_from(0.0)` or `DBig::ZERO` is a valid operand
            return Ok(Approximation::Exact(FBig::new(Repr::zero(), *self)));
        }
        assert_limited_precision(self.precision);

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

        // Exponent arithmetic below is done in `i128`: the operands can sit anywhere in the
        // `isize` exponent range, and the result must not depend on where.
        let p = self.precision as i128;
        let (large_exp, small_exp) = (large.exponent as i128, small.exponent as i128);

        // A negligible smaller operand: `hypot = large + δ` with `0 < δ < small²/(2·large)`.
        // Once `δ` is below the last digit that can influence the rounding of `large`, the result
        // is `large` rounded with a positive sticky part — no need for the `2·gap` digits the
        // exact sum of squares would take (`hypot(1, 10^10000000)` is a single rounding).
        // With `small < B^hi_s` and `large ≥ B^lo_l`, `δ < B^(2·hi_s − lo_l)`.
        let hi_s = small_exp + small.digits_ub() as i128;
        let digits_lb_l = large.digits_lb() as i128;
        let lo_l = large_exp + digits_lb_l - 1;
        let pad = (p + 1 - digits_lb_l).max(0);
        if 2 * hi_s - lo_l <= large_exp - pad - 2 {
            return self.round_sticky(&large, Sign::Positive);
        }

        // Otherwise the exponent gap is bounded by the operands' sizes and the precision, so the
        // sum of squares is computed *exactly* and handed to the (single-step, correctly rounded)
        // square root: the result and its `Exact`/`Inexact` flag need no certification. Both
        // operands are first scaled by `B⁻ᵏ` — an exact exponent shift that puts the larger one
        // just below 1 — so that the squares cannot leave the exponent range, wherever the
        // operands sit in it; the root is scaled back at the end.
        let k = large_exp + large.digits_ub() as i128;
        let scaled = |v: &Repr<B>| Repr::<B> {
            significand: v.significand.clone(),
            exponent: (v.exponent as i128 - k) as isize,
        };
        let (l, s) = (scaled(&large), scaled(&small));
        let sum = &(&l * &l) + &(&s * &s);
        let root = self.sqrt(&sum)?;
        let exponent = root.value_ref().repr.exponent as i128 + k;
        if exponent >= isize::MAX as i128 {
            return Err(FpError::Overflow(Sign::Positive));
        }
        if exponent <= isize::MIN as i128 {
            // (the *value* is at least `large`, but its normalized significand has too many
            // digits to keep the exponent above the sentinel)
            return Err(FpError::Underflow(Sign::Positive));
        }
        Ok(root.map(|mut v| {
            v.repr.exponent = exponent as isize;
            v
        }))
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
