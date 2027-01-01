use crate::{
    error::{
        assert_finite_operands, assert_limited_precision, panic_divide_by_0, FpError, FpResult,
    },
    fbig::FBig,
    helper_macros::{self, impl_binop_assign_by_taking},
    repr::{rounded_to_repr, Context, Repr, Word},
    round::{Round, Rounded, Rounding},
    utils::{
        ceil_usize, digit_len, shl_digits, shl_digits_in_place, short_window_words, split_digits,
        split_digits_ref,
    },
};
use core::cmp::Ordering;
use core::ops::{Div, DivAssign, Rem, RemAssign};
use dashu_base::{
    Approximation, BitTest, DivEuclid, DivRem, DivRemEuclid, EstimatedLog2, Inverse, RemEuclid,
    Sign, Signed, UnsignedAbs,
};
use dashu_int::{fast_div::ConstDivisor, high, modular::IntoRing, IBig, UBig};

/// Attach the dividend/divisor XOR sign to a zero quotient: the raw quotient significand is
/// `+0`, so the sign of a zero result (`0/finite`, or a finite/finite that rounds to zero) is
/// `sign(lhs) XOR sign(rhs)`.
fn make_div_repr<const B: Word>(
    sign_negative: bool,
    significand: IBig,
    exponent: isize,
) -> Repr<B> {
    if significand.is_zero() {
        if sign_negative {
            Repr::neg_zero()
        } else {
            Repr::zero()
        }
    } else {
        Repr::new(significand, exponent)
    }
}

macro_rules! impl_div_for_fbig {
    (impl $op:ident, $method:ident, $repr_method:ident) => {
        impl<R: Round, const B: Word> $op<FBig<R, B>> for FBig<R, B> {
            type Output = FBig<R, B>;
            fn $method(self, rhs: FBig<R, B>) -> Self::Output {
                let context = Context::max(self.context, rhs.context);
                // Route through `unwrap_fp` (not the Repr-level unwrap) so an exponent
                // overflow/underflow saturates to the directed endpoint, mode-aware.
                let result = context
                    .$repr_method(self.repr, rhs.repr)
                    .map(|r| r.map(|repr| FBig::new(repr, context)));
                context.unwrap_fp(result)
            }
        }

        impl<'l, R: Round, const B: Word> $op<FBig<R, B>> for &'l FBig<R, B> {
            type Output = FBig<R, B>;
            fn $method(self, rhs: FBig<R, B>) -> Self::Output {
                let context = Context::max(self.context, rhs.context);
                let result = context
                    .$repr_method(self.repr.clone(), rhs.repr)
                    .map(|r| r.map(|repr| FBig::new(repr, context)));
                context.unwrap_fp(result)
            }
        }

        impl<'r, R: Round, const B: Word> $op<&'r FBig<R, B>> for FBig<R, B> {
            type Output = FBig<R, B>;
            fn $method(self, rhs: &FBig<R, B>) -> Self::Output {
                let context = Context::max(self.context, rhs.context);
                let result = context
                    .$repr_method(self.repr, rhs.repr.clone())
                    .map(|r| r.map(|repr| FBig::new(repr, context)));
                context.unwrap_fp(result)
            }
        }

        impl<'l, 'r, R: Round, const B: Word> $op<&'r FBig<R, B>> for &'l FBig<R, B> {
            type Output = FBig<R, B>;
            fn $method(self, rhs: &FBig<R, B>) -> Self::Output {
                let context = Context::max(self.context, rhs.context);
                let result = context
                    .$repr_method(self.repr.clone(), rhs.repr.clone())
                    .map(|r| r.map(|repr| FBig::new(repr, context)));
                context.unwrap_fp(result)
            }
        }
    };
}

macro_rules! impl_rem_for_fbig {
    (impl $op:ident, $method:ident, $repr_method:ident) => {
        impl<R: Round, const B: Word> $op<FBig<R, B>> for FBig<R, B> {
            type Output = FBig<R, B>;
            /// Calculates the remainder of division: if `n` is the quotient `self / rhs`
            /// rounded to an integer under the rounding mode attached to the type, then
            /// the result is `self - n * rhs`.
            ///
            /// The attached mode therefore selects the remainder's convention: with
            /// [Zero](crate::round::mode::Zero) (the `FBig` default) the quotient is
            /// truncated and the remainder keeps the dividend's sign, like `%` on Rust's
            /// primitives; with `Down`/`Up` the quotient rounds floor/ceil-style (Python's
            /// `%` is the `Down` convention); with `HalfEven`/`HalfAway` the remainder is
            /// bounded by `|rhs|/2`, with ties to even or away from zero as in
            /// [`FBig::round`]. Independently of the quotient rule, the mode also rounds
            /// the remainder value itself down to the context precision. For a
            /// non-negative (Euclidean) remainder regardless of the mode, use
            /// [`RemEuclid`].
            ///
            /// # Examples
            ///
            /// ```
            /// # use core::str::FromStr;
            /// # use dashu_base::ParseError;
            /// # use dashu_float::{FBig, DBig, round::mode};
            /// // the binary default type truncates the quotient: 15 = 1×10 + 5
            /// let a = FBig::<mode::Zero, 10>::from_str("15")?;
            /// let b = FBig::<mode::Zero, 10>::from_str("10")?;
            /// assert_eq!(a % b, FBig::<mode::Zero, 10>::from_str("5")?);
            ///
            /// // the decimal type rounds the quotient half away from zero: 15 = 2×10 − 5
            /// assert_eq!(
            ///     DBig::from_str("15")? % DBig::from_str("10")?,
            ///     DBig::from_str("-5")?
            /// );
            /// # Ok::<(), ParseError>(())
            /// ```
            ///
            /// # Panics
            ///
            /// Panics if either operand is infinite, or if `rhs` is zero.
            fn $method(self, rhs: FBig<R, B>) -> Self::Output {
                let context = Context::max(self.context, rhs.context);
                FBig::new(context.$repr_method(self.repr, rhs.repr).value(), context)
            }
        }

        impl<'l, R: Round, const B: Word> $op<FBig<R, B>> for &'l FBig<R, B> {
            type Output = FBig<R, B>;
            /// Calculates the remainder of division, rounding the quotient to an integer
            /// under the rounding mode attached to the type. See the [`Rem`] implementation
            /// on [`FBig`] for details.
            fn $method(self, rhs: FBig<R, B>) -> Self::Output {
                let context = Context::max(self.context, rhs.context);
                FBig::new(context.$repr_method(self.repr.clone(), rhs.repr).value(), context)
            }
        }

        impl<'r, R: Round, const B: Word> $op<&'r FBig<R, B>> for FBig<R, B> {
            type Output = FBig<R, B>;
            /// Calculates the remainder of division, rounding the quotient to an integer
            /// under the rounding mode attached to the type. See the [`Rem`] implementation
            /// on [`FBig`] for details.
            fn $method(self, rhs: &FBig<R, B>) -> Self::Output {
                let context = Context::max(self.context, rhs.context);
                FBig::new(context.$repr_method(self.repr, rhs.repr.clone()).value(), context)
            }
        }

        impl<'l, 'r, R: Round, const B: Word> $op<&'r FBig<R, B>> for &'l FBig<R, B> {
            type Output = FBig<R, B>;
            /// Calculates the remainder of division, rounding the quotient to an integer
            /// under the rounding mode attached to the type. See the [`Rem`] implementation
            /// on [`FBig`] for details.
            fn $method(self, rhs: &FBig<R, B>) -> Self::Output {
                let context = Context::max(self.context, rhs.context);
                FBig::new(
                    context
                        .$repr_method(self.repr.clone(), rhs.repr.clone())
                        .value(),
                    context,
                )
            }
        }
    };
}
impl_div_for_fbig!(impl Div, div, repr_div);
impl_rem_for_fbig!(impl Rem, rem, repr_rem);
impl_binop_assign_by_taking!(impl DivAssign<Self>, div_assign, div);
impl_binop_assign_by_taking!(impl RemAssign<Self>, rem_assign, rem);

impl<R: Round, const B: Word> DivEuclid<FBig<R, B>> for FBig<R, B> {
    type Output = IBig;
    #[inline]
    fn div_euclid(self, rhs: FBig<R, B>) -> Self::Output {
        assert_finite_operands(&self.repr, &rhs.repr);
        if rhs.repr.significand.is_zero() {
            panic_divide_by_0()
        }
        if self.repr.significand.is_zero() {
            // nothing to align: the exponent of a zero is not a scale
            return IBig::ZERO;
        }
        // |self| < |rhs| whenever the divisor's lowest digit sits above the dividend's
        // highest one; the quotient is then 0 or -1 and the aligned divisor (as wide as
        // the exponent gap) is never needed.
        let top = self.repr.exponent as i128 + self.repr.digits() as i128;
        if top <= rhs.repr.exponent as i128 {
            return match self.repr.sign() {
                Sign::Positive => IBig::ZERO,
                Sign::Negative => IBig::from_parts(-rhs.repr.sign(), UBig::ONE),
            };
        }
        let (num, den) = align_as_int(self, rhs);
        num.div_euclid(den)
    }
}

impl<R: Round, const B: Word> DivEuclid<FBig<R, B>> for &FBig<R, B> {
    type Output = IBig;
    #[inline]
    fn div_euclid(self, rhs: FBig<R, B>) -> Self::Output {
        self.clone().div_euclid(rhs)
    }
}

impl<R: Round, const B: Word> DivEuclid<&FBig<R, B>> for FBig<R, B> {
    type Output = IBig;
    #[inline]
    fn div_euclid(self, rhs: &FBig<R, B>) -> Self::Output {
        self.div_euclid(rhs.clone())
    }
}

impl<R: Round, const B: Word> DivEuclid<&FBig<R, B>> for &FBig<R, B> {
    type Output = IBig;
    #[inline]
    fn div_euclid(self, rhs: &FBig<R, B>) -> Self::Output {
        self.clone().div_euclid(rhs.clone())
    }
}

impl<R: Round, const B: Word> RemEuclid<FBig<R, B>> for FBig<R, B> {
    type Output = FBig<R, B>;

    /// Calculates the Euclidean remainder: the exact remainder `self - n * rhs` (with `n`
    /// the integer returned by [`DivEuclid`]) lies in `[0, |rhs|)` whatever the rounding
    /// mode attached to the type is.
    ///
    /// Like every other operation the result is then rounded to the precision of the
    /// operands (the larger of the two). When the exact remainder needs more digits than
    /// that — it can, when `rhs` has a higher exponent than `self` — the rounded value can
    /// reach `|rhs|` itself, exactly as [`f64::rem_euclid`] can: `-1` modulo `1e2` at one
    /// digit of precision is `99` rounded to one digit. Give the operands enough precision
    /// (see [`FBig::with_precision`]) when the exact remainder is required.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::{ParseError, RemEuclid};
    /// # use dashu_float::DBig;
    /// let a = DBig::from_str("-7.5")?;
    /// let b = DBig::from_str("2.0")?;
    /// assert_eq!(a.rem_euclid(b), DBig::from_str("0.5")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if either operand is infinite, or if `rhs` is zero.
    #[inline]
    fn rem_euclid(self, rhs: FBig<R, B>) -> Self::Output {
        let context = Context::max(self.context, rhs.context);
        FBig::new(context.repr_rem_euclid(self.repr, rhs.repr).value(), context)
    }
}

impl<R: Round, const B: Word> RemEuclid<FBig<R, B>> for &FBig<R, B> {
    type Output = FBig<R, B>;
    #[inline]
    fn rem_euclid(self, rhs: FBig<R, B>) -> Self::Output {
        self.clone().rem_euclid(rhs)
    }
}

impl<R: Round, const B: Word> RemEuclid<&FBig<R, B>> for FBig<R, B> {
    type Output = FBig<R, B>;
    #[inline]
    fn rem_euclid(self, rhs: &FBig<R, B>) -> Self::Output {
        self.rem_euclid(rhs.clone())
    }
}

impl<R: Round, const B: Word> RemEuclid<&FBig<R, B>> for &FBig<R, B> {
    type Output = FBig<R, B>;
    #[inline]
    fn rem_euclid(self, rhs: &FBig<R, B>) -> Self::Output {
        self.clone().rem_euclid(rhs.clone())
    }
}

impl<R: Round, const B: Word> DivRemEuclid<FBig<R, B>> for FBig<R, B> {
    type OutputDiv = IBig;
    type OutputRem = FBig<R, B>;
    #[inline]
    fn div_rem_euclid(self, rhs: FBig<R, B>) -> (IBig, FBig<R, B>) {
        // The remainder comes from the gap-independent kernel (and so always agrees with
        // `rem_euclid`); the integer quotient is inherently as wide as the exponent gap.
        let r = (&self).rem_euclid(&rhs);
        let q = self.div_euclid(rhs);
        (q, r)
    }
}

impl<R: Round, const B: Word> DivRemEuclid<FBig<R, B>> for &FBig<R, B> {
    type OutputDiv = IBig;
    type OutputRem = FBig<R, B>;
    #[inline]
    fn div_rem_euclid(self, rhs: FBig<R, B>) -> (IBig, FBig<R, B>) {
        self.clone().div_rem_euclid(rhs)
    }
}

impl<R: Round, const B: Word> DivRemEuclid<&FBig<R, B>> for FBig<R, B> {
    type OutputDiv = IBig;
    type OutputRem = FBig<R, B>;
    #[inline]
    fn div_rem_euclid(self, rhs: &FBig<R, B>) -> (IBig, FBig<R, B>) {
        self.div_rem_euclid(rhs.clone())
    }
}

impl<R: Round, const B: Word> DivRemEuclid<&FBig<R, B>> for &FBig<R, B> {
    type OutputDiv = IBig;
    type OutputRem = FBig<R, B>;
    #[inline]
    fn div_rem_euclid(self, rhs: &FBig<R, B>) -> (IBig, FBig<R, B>) {
        self.clone().div_rem_euclid(rhs.clone())
    }
}

macro_rules! impl_div_primitive_with_fbig {
    ($($t:ty)*) => {$(
        helper_macros::impl_binop_with_primitive!(impl Div<$t>, div);
        helper_macros::impl_binop_assign_with_primitive!(impl DivAssign<$t>, div_assign);
    )*};
}
impl_div_primitive_with_fbig!(u8 u16 u32 u64 u128 usize UBig i8 i16 i32 i64 i128 isize IBig);
// TODO: we should specialize FBig / UBig or FBig / IBig for better efficiency

impl<R: Round, const B: Word> Inverse for FBig<R, B> {
    type Output = FBig<R, B>;

    #[inline]
    fn inv(self) -> Self::Output {
        self.context.unwrap_fp(self.context.inv(&self.repr))
    }
}

impl<R: Round, const B: Word> Inverse for &FBig<R, B> {
    type Output = FBig<R, B>;

    #[inline]
    fn inv(self) -> Self::Output {
        self.context.unwrap_fp(self.context.inv(&self.repr))
    }
}

impl<R: Round, const B: Word> FBig<R, B> {
    /// Calculate the multiplicative inverse (`1 / self`) of the floating point number.
    ///
    /// # Panics
    ///
    /// Panics if the precision is unlimited.
    #[inline]
    pub fn inv(&self) -> Self {
        self.context.unwrap_fp(self.context.inv(&self.repr))
    }
}

// Align two float by exponent such that they are both turned into integers
fn align_as_int<R: Round, const B: Word>(lhs: FBig<R, B>, rhs: FBig<R, B>) -> (IBig, IBig) {
    let ediff = lhs.repr.exponent - rhs.repr.exponent;
    let (mut num, mut den) = (lhs.repr.significand, rhs.repr.significand);
    if ediff >= 0 {
        shl_digits_in_place::<B>(&mut num, ediff as _);
    } else {
        shl_digits_in_place::<B>(&mut den, (-ediff) as _);
    }
    (num, den)
}

// Decide, under the rounding mode `R`, which of the two exact remainder candidates a
// division leaves: `r1` — the magnitude of `lhs mod rhs`, carrying the dividend's sign,
// meaning the truncated quotient is kept — or its complement `r2 = |rhs| − r1`, carrying
// the opposite sign, meaning the quotient is stepped away from zero. Returns true for
// the complement; `r1_zero` marks an exact multiple (every mode then keeps the quotient,
// regardless of `r1_vs_r2` being `Less`).
//
// This is `R::round_low_part` applied to the quotient `k + f`, where `k` is the truncated
// quotient, `f = ±r1/|rhs|` carries the quotient's sign, and the half test is `r1_vs_r2`.
// The shipped modes never inspect the integer beyond its sign (and, on an exact tie, its
// parity via `bit(0)`), so a small stand-in carrying those bits is passed instead of `k` —
// the Greater branch never has the quotient, and the other branches get its parity for
// free from the division that produces the remainder.
fn rem_rounds_away<R: Round>(
    quotient_sign: Sign,
    r1_zero: bool,
    r1_vs_r2: Ordering,
    quotient_odd: bool,
) -> bool {
    if r1_zero {
        return false;
    }
    let quotient_hint = if r1_vs_r2 == Ordering::Equal {
        // exact half-integer quotient: only HalfEven consults the parity
        match (quotient_sign, quotient_odd) {
            (Sign::Positive, false) => IBig::from(2),
            (Sign::Positive, true) => IBig::from(1),
            (Sign::Negative, false) => IBig::from(-2),
            (Sign::Negative, true) => IBig::from(-1),
        }
    } else {
        // off-tie: only the sign of the quotient can influence the rounding
        match quotient_sign {
            Sign::Positive => IBig::from(1),
            Sign::Negative => IBig::from(-1),
        }
    };
    !matches!(
        R::round_low_part::<_>(&quotient_hint, quotient_sign, || r1_vs_r2),
        Rounding::NoOp
    )
}

// ---------------------------------------------------------------------------
// Short-quotient fast path
//
// When the quotient needs far fewer digits than a full division would compute,
// decide the rounding from a certified high window of the quotient (the `high`
// kernels of dashu-int) instead. The window arrives with a TWO-SIDED error
// bound and — unlike a product window — no exactness flag, so every boundary
// case is declined: an exact division, a midpoint tie, a possible carry into
// the kept digits all fall back to the exact path, which resolves them with
// full information. The declined band is narrow (the error is a few ulps of
// the window's last word, kept far below the rounding midpoint by the sizing).
// ---------------------------------------------------------------------------

/// Engagement floors for the short-quotient path, in words.
///
/// * the divisor must reach the divide-and-conquer band (`MIN_DIVISOR_WORDS`,
///   matching the integer division's simple-case threshold) — a narrow divisor
///   has a schoolbook exact path that is linear in the dividend and always
///   cheaper;
/// * the window must be large enough for the short division's recursion to
///   pay for its rescaling overhead (`MIN_WINDOW_WORDS`);
/// * the window must not exceed twice the divisor (checked at the call) — the
///   exact division's cost grows with the quotient length, so a window much
///   wider than the divisor means the exact path's per-chunk work is already
///   smaller than one short division.
const MIN_DIVISOR_WORDS: usize = 32;
const MIN_WINDOW_WORDS: usize = 28;

/// Decide the correctly-rounded result from a certified high window of a
/// quotient: the true significand lies in `signif ± err_abs` (and is known to
/// be inexact). Returns `None` when the error band straddles a rounding
/// boundary; the caller then falls back to the exact quotient.
fn round_short_quotient<R: Round, const B: Word>(
    context: &Context<R>,
    signif: IBig,
    sign: Sign,
    exponent: isize,
    err_abs: &UBig,
) -> Option<Rounded<Repr<B>>> {
    let precision = context.precision();

    let digits = digit_len::<B>(&signif);
    if digits <= precision {
        // The window sizing guarantees a spare digit; bail out defensively.
        return None;
    }
    let shift = digits - precision;
    let exponent = exponent.checked_add(shift as isize)?;

    let (hi, lo) = split_digits_ref::<B>(&signif, shift);
    if lo.is_zero() {
        // The window's dropped digits are zero, so the error band reaches the
        // exact value (and a carry into the kept digits from below).
        return None;
    }
    // The radix power at the split, B^shift.
    let base_pow = shl_digits::<B>(&IBig::ONE, shift);

    // The true fraction is `lo + delta` with `delta ∈ [−err_abs, err_abs]`.
    // Decide only when the whole band lies strictly inside (0, B^shift) — no
    // carry into the kept digits, no exact zero — and strictly on one side of
    // the rounding midpoint.
    let err = IBig::from(err_abs.clone());
    let band_hi = &lo + &err;
    if band_hi >= base_pow {
        return None;
    }
    let band_lo = &lo - &err;
    if !band_lo.is_positive() {
        return None;
    }
    let ordering = if (&band_hi << 1) < base_pow {
        Ordering::Less
    } else if (&band_lo << 1) > base_pow {
        Ordering::Greater
    } else {
        // The band straddles the midpoint (an exact tie lies inside it).
        return None;
    };

    let hi_signed = sign * hi;
    let adjust = R::round_low_part(&hi_signed, sign, || ordering);
    let signif = hi_signed + adjust;
    // The fraction is certified strictly positive: the result is inexact.
    Some(Approximation::Inexact(
        rounded_to_repr(signif, exponent, sign == Sign::Negative),
        adjust,
    ))
}

impl<R: Round> Context<R> {
    /// Division kernel for finite operands of any width (see [`Self::repr_div_int`] for how the
    /// dividend is bounded), behind the certified short-quotient fast path (see `div_short`).
    ///
    /// A zero divisor is an error only for callers that can report it ([`Self::div`]); here a
    /// nonzero dividend yields the infinity as a value and `0 / 0` panics like a division by zero.
    pub(crate) fn repr_div<const B: Word>(&self, lhs: Repr<B>, rhs: Repr<B>) -> FpResult<Repr<B>> {
        assert_finite_operands(&lhs, &rhs);
        assert_limited_precision(self.precision);

        // the XOR sign of the operands labels the quotient, a zero quotient included (−0 / 5 = −0)
        let sign_negative = lhs.sign() != rhs.sign();
        let sign = Sign::from(sign_negative);

        if rhs.significand.is_zero() {
            if lhs.significand.is_zero() {
                // 0/0 is indeterminate; callers that can signal it (Context::div) check first.
                panic!("divisor must not be 0");
            }
            // finite / 0 = ±inf (sign = XOR), returned as a value
            return Ok(Approximation::Exact(Repr::infinity_with_sign(sign)));
        }
        if lhs.significand.is_zero() {
            // (a canonical zero has exponent 0 or −1, so the quotient's exponent stays in range)
            return Ok(Approximation::Exact(make_div_repr(sign_negative, IBig::ZERO, 0)));
        }

        // Fast path: decide the rounding from a certified high window of the
        // quotient (see `div_short`); the exact quotient is the fallback.
        if let Some(rounded) = self.div_short(&lhs, &rhs) {
            return self.finish_rounded_repr(rounded);
        }

        self.repr_div_int::<B>(
            sign,
            &lhs.significand,
            &rhs.significand.unsigned_abs(),
            lhs.exponent as i128 - rhs.exponent as i128,
        )
    }

    /// Correctly rounded `sign · numerator / denominator · B^exponent` for a nonzero `numerator`
    /// (of which only the magnitude counts) and a positive `denominator`: the exact quotient of
    /// the division, shared by the float division and [`Self::div_int`].
    ///
    /// The dividend is bounded *before* it is divided: it is scaled so that the truncated quotient
    /// has exactly `precision` or `precision + 1` digits, which a single division produces and
    /// which leaves at most one digit to drop. A narrow dividend is padded with zero digits; the
    /// excess low digits of a wide one are split off and kept as *sticky* digits through the
    /// rounding, so that no information is rounded away before the final (single) rounding step.
    /// (Rounding the dividend instead perturbs ties, direction and the exactness flag: the
    /// quotient of a *rounded* dividend can divide exactly where the true one doesn't, land on a
    /// false midpoint, or round the wrong way under directed modes.)
    fn repr_div_int<const B: Word>(
        &self,
        sign: Sign,
        numerator: &IBig,
        denominator: &UBig,
        exponent: i128,
    ) -> FpResult<Repr<B>> {
        assert_limited_precision(self.precision);
        let precision = self.precision;

        // The value becomes (hi + lo / B^k) / denominator · B^exponent, where `hi` spans exactly
        // `precision` digits more than the denominator. The truncated quotient q = hi / denominator
        // then has `precision` or `precision + 1` digits, so at most one digit is left to drop
        // when rounding.
        let num_digits = digit_len::<B>(numerator);
        let den_digits = digit_len::<B>(denominator.as_ibig());
        let bound = precision.saturating_add(den_digits);
        let k = num_digits.saturating_sub(bound); // sticky digits split off a wide numerator
        let shift = bound.saturating_sub(num_digits); // zero digits padding a narrow one
        let mut exponent = exponent + k as i128 - shift as i128;

        // The exponent is tracked beyond the `isize` range: as the exponent of a *padded* quotient
        // it can lie outside the range near the limits although the result fits (see the end of
        // this function). Fail before any work is done when the result certainly cannot fit — its
        // final exponent can only be larger, by one for the digit that may be dropped and by at
        // most `precision` when the trailing zero digits of the significand are folded into it.
        if exponent >= isize::MAX as i128 {
            return Err(FpError::Overflow(sign));
        }
        if exponent + precision as i128 <= isize::MIN as i128 {
            return Err(FpError::Underflow(sign));
        }

        let (q, rem, lo) = if k > 0 {
            let (hi, lo) = split_digits_ref::<B>(numerator, k);
            let (q, rem) = hi.unsigned_abs().div_rem(denominator);
            (q, rem, lo.unsigned_abs())
        } else {
            let hi = shl_digits::<B>(numerator, shift);
            let (q, rem) = hi.unsigned_abs().div_rem(denominator);
            (q, rem, UBig::ZERO)
        };

        // A quotient one digit too wide drops that digit here, together with the fraction below
        // it, in a single step: with q = truncated·B + digit,
        //     q + N / D = truncated + (digit·D + N) / (B·D).
        // (Rounding the digit on its own first would double-round the value.)
        let dropped = digit_len::<B>(q.as_ibig()) > precision;
        let (truncated, digit) = if dropped {
            exponent += 1;
            q.div_rem(B)
        } else {
            (q, 0)
        };

        // The part below the last kept digit is (digit·D + N) / (unit·D), where D = denominator·B^k,
        // N = rem·B^k + lo and `unit` is B if a digit was dropped, else 1. Against half a unit:
        //     2·N  vs  factor·D,   factor = unit − 2·digit
        //     2·N − factor·D = B^k·(2·rem − factor·denominator) + 2·lo
        // factor = 0: a tie iff N = 0. Any other factor but 1: below the half (rem < denominator,
        // 2·lo < 2·B^k). Factor 1: the bracket decides; 2·lo settles a deficit of one unit.
        // Evaluated lazily: the directed modes never need it.
        let half_test = || {
            let unit = if dropped { B } else { 1 };
            if dropped && digit > B - digit {
                // past the half by itself, regardless of the remainder
                return Ordering::Greater;
            }
            // in 0..=B here, since 2·digit <= unit
            let factor = unit - digit * 2;
            match factor {
                0 => {
                    if rem.is_zero() && lo.is_zero() {
                        Ordering::Equal
                    } else {
                        Ordering::Greater
                    }
                }
                1 => {
                    let twice_rem = &rem << 1;
                    match twice_rem.cmp(denominator) {
                        Ordering::Greater => Ordering::Greater,
                        // an exact tie unless the sticky digits are nonzero
                        Ordering::Equal => {
                            if lo.is_zero() {
                                Ordering::Equal
                            } else {
                                Ordering::Greater
                            }
                        }
                        Ordering::Less => {
                            if &twice_rem + UBig::ONE == *denominator {
                                // one unit short: the sticky digits decide
                                (&lo << 1).cmp(&UBig::from_word(B).pow(k))
                            } else {
                                Ordering::Less
                            }
                        }
                    }
                }
                // at least two units short of the half
                _ => Ordering::Less,
            }
        };

        let mut significand = IBig::from_parts(sign, truncated);
        let rounded = if rem.is_zero() && lo.is_zero() && digit == 0 {
            // nothing is left below the significand: the value is represented exactly
            None
        } else {
            Some(R::round_low_part(&significand, sign, half_test))
        };
        if let Some(adjust) = rounded {
            significand += adjust;
        }

        // The result is representable iff the exponent of its normalized form lies strictly
        // inside the range: `Repr::new` folds the trailing zero digits into the exponent and
        // `check_finite_exponent` rejects the sentinels. Below the range the folding has to be
        // done by hand, since the padded exponent does not fit an `isize` any more (an exact
        // quotient narrower than the precision, e.g. an integer divided by a huge power of the
        // base, is padded down past the bottom of the range and folds back into it).
        let repr = if exponent < isize::MIN as i128 {
            // (the temporary's exponent counts the folded digits)
            let folded = Repr::<B>::new(significand, 0);
            let canonical = exponent + folded.exponent as i128;
            if canonical <= isize::MIN as i128 {
                return Err(FpError::Underflow(sign));
            }
            let exponent = isize::try_from(canonical).map_err(|_| FpError::Overflow(sign))?;
            Repr {
                significand: folded.significand,
                exponent,
            }
        } else {
            Repr::<B>::new(significand, exponent as isize)
        };
        repr.check_finite_exponent()?;
        Ok(match rounded {
            None => Approximation::Exact(repr),
            Some(adjust) => Approximation::Inexact(repr, adjust),
        })
    }

    /// Certified short-quotient fast path for division (and `inv`). Returns
    /// `None` to decline — unlimited precision, operands too small for the
    /// kernel, a divisor wider than the window, an over-wide dividend, or an
    /// undecided rounding — in which case the caller computes the exact
    /// quotient.
    fn div_short<const B: Word>(&self, lhs: &Repr<B>, rhs: &Repr<B>) -> Option<Rounded<Repr<B>>> {
        if self.precision() == 0 {
            return None; // unlimited precision: every digit is significant
        }
        if lhs.significand.is_zero() || rhs.significand.is_zero() {
            return None; // signed zeros and /0 belong to the exact path
        }
        let ls = lhs.significand.sign();
        let (rs, rw) = rhs.significand.as_sign_words();
        // The word slices of an IBig are normalized (no trailing zero words,
        // by dashu-int's representation invariant).
        let wb = rw.len();

        // Window for the composed two-sided bound: 2n + 2 kernel ulps plus
        // slack for the <=2-bit significand rescale below. The window is never
        // clamped to the divisor: the kernel normalizes the denominator up to
        // the window with an exact power-of-two shift, so a narrower divisor
        // only means a wider shift. A divisor wider than the window (its
        // precision far exceeds the target's) is declined.
        let n0 = short_window_words::<B>(self.precision(), 1 << 12);
        let n = short_window_words::<B>(self.precision(), 2 * n0 + 8);
        if wb > n || wb < MIN_DIVISOR_WORDS || n < MIN_WINDOW_WORDS || n > 2 * wb {
            return None;
        }

        // An over-wide dividend (its precision far exceeds the divisor's plus
        // the target's) is declined before any operand is materialized: the
        // exact path splits it exactly.
        let (bl_a, bl_d) = (lhs.significand.bit_len(), rhs.significand.bit_len());
        if bl_a > bl_d + n * Word::BITS as usize + 2 {
            return None;
        }

        let b = UBig::from_words(rw);

        // Pad the dividend with base-B digits so the quotient is sized for the
        // window (bit length of numer − bit length of denom ≈ n·WORD_BITS);
        // the kernel verifies the exact band. One digit of adjustment absorbs
        // the float slack of the estimate; a second round should never be
        // needed but keeps the loop total.
        let (_, lb_ub) = B.log2_bounds();
        let target = (n * Word::BITS as usize) as f32 + (bl_d as f32 - bl_a as f32);
        // ceil of a possibly negative ratio (ceil_usize clamps negatives to 0)
        let mut t = ceil_usize(target / lb_ub);
        let mut numer = None;
        for _ in 0..3 {
            let mut candidate = lhs.significand.clone();
            shl_digits_in_place::<B>(&mut candidate, t);
            let mag = candidate.unsigned_abs();
            let gap = mag.bit_len() as isize - bl_d as isize;
            if gap > (n * Word::BITS as usize + 2) as isize {
                if t == 0 {
                    break; // over-wide dividend: declined
                }
                t -= 1;
            } else if gap < (n * Word::BITS as usize - 2) as isize {
                t += 1;
            } else {
                numer = Some(mag);
                break;
            }
        }
        let numer = numer?;

        let q = high::div_high(&numer, &b, n)?;
        let sigma = (n * Word::BITS as usize + bl_d) as isize - numer.bit_len() as isize;
        debug_assert!((-2..=2).contains(&sigma));
        // The window approximates (numer/denom)·2^sigma; rescale it by
        // 2^-sigma so the value keeps the exponent `lhs.exp − rhs.exp − t`.
        // The kernel's ulp error is rescaled by the same shift: a left shift
        // (sigma < 0) amplifies it to `(2n + 2)·2^|sigma|`, and a right shift
        // (sigma > 0) truncates the window by at most one ulp, which the
        // constant `+2` slack covers.
        let (signif, err_up) = if sigma <= 0 {
            (IBig::from(&q << (-sigma) as usize), (-sigma) as usize)
        } else {
            (IBig::from(&q >> sigma as usize), 0)
        };
        let err_abs = UBig::from(2 * n as u64 + 4) << err_up;

        let exponent = lhs
            .exponent
            .checked_sub(rhs.exponent)?
            .checked_sub(t as isize)?;
        round_short_quotient::<R, B>(self, signif, ls * rs, exponent, &err_abs)
    }

    /// The remainder of `lhs / rhs` with the quotient rounded to an integer under this
    /// context's rounding mode (the kernel of `%` and [`Context::rem`]).
    pub(crate) fn repr_rem<const B: Word>(&self, lhs: Repr<B>, rhs: Repr<B>) -> Rounded<Repr<B>> {
        self.repr_rem_with(lhs, rhs, false)
    }

    /// The Euclidean remainder of `lhs / rhs`: the quotient is chosen so that the exact
    /// remainder lies in `[0, |rhs|)`, independently of the rounding mode (the kernel of
    /// [`RemEuclid`]). The remainder is then rounded to the context precision.
    pub(crate) fn repr_rem_euclid<const B: Word>(
        &self,
        lhs: Repr<B>,
        rhs: Repr<B>,
    ) -> Rounded<Repr<B>> {
        self.repr_rem_with(lhs, rhs, true)
    }

    /// Shared remainder kernel. The exact remainder is one of two candidates: `r1` — the
    /// magnitude of `lhs mod rhs`, carrying the dividend's sign (the truncated quotient is
    /// kept) — or its complement `r2 = |rhs| − r1` with the opposite sign (the quotient is
    /// stepped away from zero). `euclid` selects the candidate that is non-negative; otherwise
    /// the rounding mode decides (see [`rem_rounds_away`]).
    ///
    /// No branch materializes the aligned operands when the exponent gap is large: neither
    /// the time nor the memory depends on the gap.
    fn repr_rem_with<const B: Word>(
        &self,
        lhs: Repr<B>,
        rhs: Repr<B>,
        euclid: bool,
    ) -> Rounded<Repr<B>> {
        assert_finite_operands(&lhs, &rhs);
        if rhs.significand.is_zero() {
            panic_divide_by_0()
        }

        // The sign of a zero remainder follows the dividend (IEEE 754 §5.3.1: "if the
        // remainder is zero, its sign shall be that of x"); a Euclidean remainder is
        // non-negative, so its zero is `+0`.
        let zero_sign = if euclid { Sign::Positive } else { lhs.sign() };
        if lhs.significand.is_zero() {
            // A zero dividend is its own remainder. Its exponent only encodes the sign of
            // the zero: it must not be aligned with the divisor's (the gap would be as
            // wide as the divisor's exponent).
            return Approximation::Exact(Repr::zero_with_sign(zero_sign));
        }
        let (lhs_exponent, rhs_exponent) = (lhs.exponent, rhs.exponent);
        let (lhs_sign, lhs_signif) = lhs.significand.into_parts();
        let (rhs_sign, rhs_signif) = rhs.significand.into_parts();
        let quotient_sign = lhs_sign * rhs_sign;

        // true when the quotient is stepped away from zero (the remainder is `∓r2`)
        let rounds_away = |r1_zero: bool, r1_vs_r2: Ordering, quotient_odd: bool| {
            if euclid {
                !r1_zero && lhs_sign == Sign::Negative
            } else {
                rem_rounds_away::<R>(quotient_sign, r1_zero, r1_vs_r2, quotient_odd)
            }
        };

        let significand = match lhs_exponent.cmp(&rhs_exponent) {
            Ordering::Equal => {
                // one division yields both the truncated quotient and remainder;
                // the quotient's parity breaks exact ties under HalfEven
                let (quotient, r1) = lhs_signif.div_rem(&rhs_signif);
                let r2 = rhs_signif - &r1;
                if rounds_away(r1.is_zero(), r1.cmp(&r2), quotient.bit(0)) {
                    IBig::from_parts(-lhs_sign, r2)
                } else {
                    IBig::from_parts(lhs_sign, r1)
                }
            }
            Ordering::Greater => {
                // if the least significant digit of lhs is higher than rhs, then we can
                // align lhs to rhs and do simple modulo operations. Reduce modulo
                // 2|rhs| rather than |rhs|: a single residue then yields the remainder
                // candidates *and* the parity of the truncated quotient, without
                // materializing the B^shift-aligned dividend (the exponent gap can be
                // too large for that).
                let modulo = ConstDivisor::new(&rhs_signif << 1);
                let shift = lhs_exponent.abs_diff(rhs_exponent);
                // B^shift is a modular power in every base: a plain `1 << shift` for base 2
                // would materialize the aligned dividend after all (only a gap within a few
                // words is cheaper as a shift).
                let scaling = if B == 2 && shift <= 4 * Word::BITS as usize {
                    (UBig::ONE << shift).into_ring(&modulo)
                } else {
                    UBig::from_word(B).into_ring(&modulo).pow(&shift.into())
                };
                let r_full = (lhs_signif.into_ring(&modulo) * scaling).residue(); // |lhs| mod 2|rhs|
                let quotient_odd = r_full >= rhs_signif;
                let r1 = if quotient_odd {
                    r_full - &rhs_signif
                } else {
                    r_full
                };
                let r2 = rhs_signif - &r1;
                if rounds_away(r1.is_zero(), r1.cmp(&r2), quotient_odd) {
                    IBig::from_parts(-lhs_sign, r2)
                } else {
                    IBig::from_parts(lhs_sign, r1)
                }
            }
            Ordering::Less => {
                let shift = rhs_exponent.abs_diff(lhs_exponent);
                let lhs_signif = IBig::from(lhs_signif);
                let ldigits = digit_len::<B>(&lhs_signif);

                if shift >= ldigits {
                    // |lhs| < B^shift <= |rhs| (in units of B^lhs.exponent): the truncated
                    // quotient is zero and `r1` is the dividend itself. `r2 = |rhs|·B^shift
                    // − |lhs|` spans the whole exponent gap, so it is only formed on demand —
                    // and through the sticky rounding below when the gap is too wide for that.
                    let r1_vs_r2 = if shift > ldigits + 1 {
                        // 2·|lhs| < B^(ldigits + 1) < B^shift <= |rhs|·B^shift
                        Ordering::Less
                    } else {
                        (&lhs_signif << 1)
                            .cmp(&shl_digits::<B>(&IBig::from(rhs_signif.clone()), shift))
                    };
                    let lhs = Repr {
                        significand: lhs_sign * lhs_signif,
                        exponent: lhs_exponent,
                    };
                    if !rounds_away(false, r1_vs_r2, false) {
                        return self.repr_round(lhs);
                    }
                    // the quotient is ±1 (with the quotient's sign): r = lhs − (±1)·rhs
                    let stepped = Repr {
                        significand: IBig::from_parts(-quotient_sign * rhs_sign, rhs_signif),
                        exponent: rhs_exponent,
                    };
                    return self.repr_round_sum_exact(stepped, lhs);
                }

                // otherwise we have to split lhs into two parts
                let (hi, lo) = split_digits::<B>(lhs_signif, shift);

                // the truncated quotient is hi div |rhs| and the high part of the
                // truncated remainder is hi mod |rhs| — both from one division
                let (quotient, mut r1) = hi.div_rem(&rhs_signif);
                let mut r2 = rhs_signif - &r1;

                shl_digits_in_place::<B>(&mut r1, shift);
                r1 += &lo;

                shl_digits_in_place::<B>(&mut r2, shift);
                r2 -= lo;

                if rounds_away(r1.is_zero(), r1.cmp(&r2), quotient.bit(0)) {
                    (-lhs_sign) * r2
                } else {
                    lhs_sign * r1
                }
            }
        };

        let exponent = lhs_exponent.min(rhs_exponent);
        if significand.is_zero() {
            Approximation::Exact(Repr::zero_with_sign(zero_sign))
        } else {
            let repr = Repr::new(significand, exponent);
            match repr.check_finite_exponent() {
                Ok(()) => self.repr_round(repr),
                Err(e) => match e {
                    FpError::Overflow(sign) => {
                        Approximation::Inexact(Repr::infinity_with_sign(sign), Rounding::NoOp)
                    }
                    FpError::Underflow(sign) => {
                        Approximation::Inexact(Repr::zero_with_sign(sign), Rounding::NoOp)
                    }
                    _ => unreachable!(),
                },
            }
        }
    }

    /// Divide two floating point numbers under this context.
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
    /// let a = DBig::from_str("-1.234")?;
    /// let b = DBig::from_str("6.789")?;
    /// assert_eq!(context.div(&a.repr(), &b.repr()), Ok(Inexact(DBig::from_str("-0.18")?, NoOp)));
    ///
    /// // a finite value over a signed zero is the exact signed infinity
    /// assert_eq!(context.div(&a.repr(), &DBig::ZERO.repr()), Ok(Exact(DBig::NEG_INFINITY)));
    /// # Ok::<(), ParseError>(())
    /// ```
    ///
    /// # Division by Zero
    ///
    /// A finite value over a signed zero yields the signed infinity (the XOR of their signs) as an
    /// [`Exact`](dashu_base::Approximation::Exact) value, not an error: the result is genuinely
    /// infinite, unlike the infinity an overflow saturates to. `0 / 0` is `Err(FpError::Indeterminate)`.
    ///
    /// # Euclidean Division
    ///
    /// To do euclidean division on the float numbers (get an integer quotient and remainder, equivalent to C99's
    /// `fmod` and `remquo`), please use the methods provided by traits [DivEuclid], [RemEuclid] and [DivRemEuclid].
    ///
    pub fn div<const B: Word>(&self, lhs: &Repr<B>, rhs: &Repr<B>) -> FpResult<FBig<R, B>> {
        if lhs.is_infinite() || rhs.is_infinite() {
            return Err(FpError::InfiniteInput);
        }
        if lhs.significand.is_zero() && rhs.significand.is_zero() {
            return Err(FpError::Indeterminate); // 0/0
        }

        // No operand pre-shrinking here: the kernel bounds an over-wide dividend by an
        // exact split, keeping the dropped digits as rounding information. Rounding the
        // dividend *before* dividing — as this used to do — corrupts the result: the rounded
        // dividend can divide exactly where the true one doesn't (a false `Exact` flag),
        // land the quotient on a false midpoint, or invert the direction under directed
        // modes.
        Ok(self
            .repr_div(lhs.clone(), rhs.clone())?
            .map(|v| FBig::new(v, *self)))
    }

    /// Divide an integer by a positive integer, with correct rounding to this context's
    /// precision.
    ///
    /// The operands are integers, so the result is exact iff the quotient terminates within
    /// the precision; every other case is rounded once, by the context's rounding mode.
    /// This is the integer-ratio counterpart of [`Self::div`]: it neither rounds the operands
    /// nor converts them first.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// use dashu_base::Approximation::*;
    /// use dashu_float::{Context, round::{mode::HalfAway, Rounding::*}};
    /// use dashu_int::{IBig, UBig};
    ///
    /// let context = Context::<HalfAway>::new(4);
    /// // 1000/6 = 166.666… rounds half away from zero
    /// assert_eq!(
    ///     context.div_int::<10>(&1000.into(), &6u8.into()),
    ///     Ok(Inexact(DBig::from_parts(1667.into(), -1), AddOne))
    /// );
    /// // 1/4 terminates in base 10
    /// assert_eq!(
    ///     context.div_int::<10>(&1.into(), &4u8.into()),
    ///     Ok(Exact(DBig::from_str("0.25")?))
    /// );
    /// # Ok::<(), ParseError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Like [`Self::div`], a zero numerator over a zero denominator is `Indeterminate`, a
    /// nonzero numerator over zero yields the signed infinity as a value, and a result whose
    /// exponent leaves the representable range is an error. The latter needs an astronomically
    /// wide operand or precision.
    ///
    /// # Panics
    ///
    /// Panics if the precision is unlimited, as the quotient of two integers need not terminate.
    pub fn div_int<const B: Word>(
        &self,
        numerator: &IBig,
        denominator: &UBig,
    ) -> FpResult<FBig<R, B>> {
        let sign = numerator.sign();
        if denominator.is_zero() {
            if numerator.is_zero() {
                return Err(FpError::Indeterminate); // 0/0
            }
            // nonzero / 0 = ±inf, returned as a value
            return Ok(Approximation::Exact(FBig::new(Repr::infinity_with_sign(sign), *self)));
        }
        if numerator.is_zero() {
            return Ok(Approximation::Exact(FBig::new(Repr::zero(), *self)));
        }

        Ok(self
            .repr_div_int::<B>(sign, numerator, denominator, 0)?
            .map(|repr| FBig::new(repr, *self)))
    }

    /// Calculate the remainder of `lhs / rhs`, with the quotient rounded to an integer
    /// by this context's rounding mode.
    ///
    /// The remainder is `r = lhs - n * rhs`, where `n` is the quotient rounded under
    /// the mode (e.g. `Zero` truncates `n`, so `r` keeps the dividend's sign; the half
    /// modes bound `|r|` by `|rhs|/2`). The remainder value is exact; the returned flag
    /// only reports whether it had to be rounded down to the context precision.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::{DBig, FBig};
    /// use dashu_base::Approximation::*;
    /// use dashu_float::{Context, round::{mode::{HalfAway, Zero}, Rounding::*}};
    ///
    /// let a = DBig::from_str("6.789")?;
    /// let b = DBig::from_str("-1.234")?;
    ///
    /// // the quotient −5.503… rounds to −6 half away from zero
    /// let context = Context::<HalfAway>::new(3);
    /// assert_eq!(context.rem(&a.repr(), &b.repr()), Ok(Exact(DBig::from_str("-0.615")?)));
    ///
    /// // truncating the quotient instead: 6.789 = (−5)·(−1.234) + 0.619
    /// let context = Context::<Zero>::new(3);
    /// assert_eq!(
    ///     context.rem(&a.repr(), &b.repr()),
    ///     Ok(Exact(FBig::<Zero, 10>::from_str("0.619")?))
    /// );
    /// # Ok::<(), ParseError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`FpError::InfiniteInput`] if either operand is infinite, and
    /// [`FpError::Indeterminate`] if `rhs` is zero (the remainder of a division by zero is
    /// not a number, whatever the dividend is).
    pub fn rem<const B: Word>(&self, lhs: &Repr<B>, rhs: &Repr<B>) -> FpResult<FBig<R, B>> {
        if lhs.is_infinite() || rhs.is_infinite() {
            return Err(FpError::InfiniteInput);
        }
        if rhs.significand.is_zero() {
            return Err(FpError::Indeterminate);
        }
        Ok(self
            .repr_rem(lhs.clone(), rhs.clone())
            .map(|v| FBig::new(v, *self)))
    }

    /// Compute the multiplicative inverse of an `FBig`
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// use dashu_base::Approximation::*;
    /// use dashu_float::{Context, round::{mode::HalfAway, Rounding::*}};
    ///
    /// let context = Context::<HalfAway>::new(2);
    /// let a = DBig::from_str("-1.234")?;
    /// assert_eq!(context.inv(&a.repr()), Ok(Inexact(DBig::from_str("-0.81")?, NoOp)));
    ///
    /// // the inverse of a signed zero is the exact signed infinity
    /// assert_eq!(context.inv(&DBig::ZERO.repr()), Ok(Exact(DBig::INFINITY)));
    /// # Ok::<(), ParseError>(())
    /// ```
    ///
    /// Like [`Self::div`], an infinite operand is an error and `0 / 0` is `Indeterminate`.
    #[inline]
    pub fn inv<const B: Word>(&self, f: &Repr<B>) -> FpResult<FBig<R, B>> {
        if f.is_infinite() {
            return Err(FpError::InfiniteInput);
        }
        // inv(±0) = ±inf (produced as a value by repr_div)
        Ok(self
            .repr_div(Repr::one(), f.clone())?
            .map(|v| FBig::new(v, *self)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::round::mode;
    use dashu_base::Approximation::Inexact;

    fn r2(sig: i32, exp: isize) -> Repr<2> {
        Repr::new(sig.into(), exp)
    }

    #[test]
    fn test_short_div_and_inv_engage() {
        let a = Repr::<2>::new((IBig::ONE << 2600) / 3 + 17, 3);
        let b = Repr::<2>::new((IBig::ONE << 2400) / 37 + (IBig::ONE << 2380) / 11 + 19, -7);
        let ctx = Context::<mode::HalfEven>::new(2400);
        assert!(ctx.div_short(&a, &b).is_some());
        assert!(ctx.div_short(&Repr::one(), &b).is_some());
        let a10 = Repr::<10>::new(a.significand.clone(), 3);
        let b10 = Repr::<10>::new(b.significand.clone(), -7);
        let ctx10 = Context::<mode::HalfAway>::new(750);
        assert!(ctx10.div_short(&a10, &b10).is_some());
        assert!(ctx10.div_short(&Repr::one(), &b10).is_some());
        assert!(Context::<mode::HalfEven>::new(20)
            .div_short(&r2(7, 0), &r2(3, 0))
            .is_none());
    }
    #[test]
    fn test_round_short_quotient_boundaries() {
        let ctx = Context::<mode::HalfEven>::new(2);
        // Six-bit windows drop four bits: zero tail, midpoint, carry boundary.
        for value in [32, 40, 63] {
            assert!(round_short_quotient::<mode::HalfEven, 2>(
                &ctx,
                IBig::from(value),
                Sign::Positive,
                0,
                &UBig::from(2u8)
            )
            .is_none());
        }
        // The entire error band for 37 lies below the midpoint 40.
        assert_eq!(
            round_short_quotient::<mode::HalfEven, 2>(
                &ctx,
                IBig::from(37),
                Sign::Positive,
                0,
                &UBig::ONE
            ),
            Some(Inexact(r2(1, 5), Rounding::NoOp))
        );
    }
    #[test]
    fn test_short_div_exact_and_midpoint_decline() {
        let p = 2400;
        let divisor: IBig = (IBig::ONE << 2400) / 37 + 19;
        let b = Repr::<2>::new(divisor.clone(), 0);
        let ctx = Context::<mode::HalfEven>::new(p);
        assert!(ctx.div_short(&b, &b).is_none());
        let a = Repr::<2>::new(divisor * ((IBig::ONE << p) + 1), -(p as isize));
        assert!(ctx.div_short(&a, &b).is_none());
    }
    #[test]
    fn test_short_div_exponent_overflow_declines() {
        let significand: IBig = (IBig::ONE << 2400) / 37 + 19;
        let a = Repr::<2>::new(significand.clone(), isize::MAX - 5);
        let b = Repr::<2>::new(significand, -10);
        let ctx = Context::<mode::HalfEven>::new(2400);
        assert!(ctx.div_short(&a, &b).is_none());
    }
}
