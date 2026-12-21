use core::{
    convert::{TryFrom, TryInto},
    num::FpCategory,
};

use dashu_base::{
    AbsOrd, Approximation::*, BitTest, ConversionError, DivExact, DivRemEuclid, EstimatedLog2,
    FloatEncoding, PowerOfTwo, Sign, Signed, UnsignedAbs,
};
use dashu_int::{IBig, UBig, Word};

use crate::{
    error::{assert_finite, panic_unlimited_precision, FpError, FpResult},
    fbig::FBig,
    repr::{Context, Repr},
    round::{
        mode::{Down, HalfAway, HalfEven, Up, Zero},
        ErrorBounds, Round, Rounded, Rounding,
        Rounding::*,
    },
    utils::{
        common_root, factor_base, ilog_exact, log2_base, shl_digits, shl_digits_in_place,
        shr_digits, split_digits,
    },
};

/// The precision [`FBig::with_base`] gives its result: the largest `p` such that
/// `NewB^p <= B^precision`, but at least one digit (a limited precision must stay limited —
/// zero digits would mean *unlimited*). An unlimited precision (0) stays unlimited.
#[allow(non_upper_case_globals)]
fn converted_precision<const B: Word, const NewB: Word>(precision: usize) -> usize {
    if precision == 0 || NewB == B {
        return precision;
    }

    let root = common_root(B, NewB);
    let digits = if root != 0 {
        // B = root^i and NewB = root^j: the bound is exactly floor(precision * i / j)
        let (i, j) = (ilog_exact(B, root), ilog_exact(NewB, root));
        UBig::from(precision) * i / j
    } else {
        // log2(B) / log2(NewB) is irrational, so precision * log2(B) / log2(NewB) is never an
        // integer and its floor is decided by fixed-point brackets of the two logarithms.
        // Should the brackets disagree (only possible at astronomical precisions), the lower
        // one is kept: it still satisfies the bound.
        let (log_b, frac_b) = log2_base::<B>();
        let (log_newb, frac_newb) = log2_base::<NewB>();
        ((UBig::from(precision) * log_b) << frac_newb as usize)
            / ((UBig::from(log_newb + 1)) << frac_b as usize)
    };
    usize::try_from(digits).unwrap_or(usize::MAX).max(1)
}

impl<R: Round> Context<R> {
    /// Convert an [IBig] instance to a [FBig] instance with precision
    /// and rounding given by the context.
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
    /// assert_eq!(context.convert_int::<10>((-12).into()), Exact(DBig::from_str("-12")?));
    /// assert_eq!(
    ///     context.convert_int::<10>(5678.into()),
    ///     Inexact(DBig::from_str("5.7e3")?, AddOne)
    /// );
    /// # Ok::<(), ParseError>(())
    /// ```
    pub fn convert_int<const B: Word>(&self, n: IBig) -> Rounded<FBig<R, B>> {
        let repr = Repr::<B>::new(n, 0);
        self.repr_round(repr).map(|v| FBig::new(v, *self))
    }
}

macro_rules! impl_from_float_for_fbig {
    ($t:ty) => {
        impl TryFrom<$t> for Repr<2> {
            type Error = ConversionError;

            fn try_from(f: $t) -> Result<Self, Self::Error> {
                match f.decode() {
                    Ok((man, exp)) => Ok(if man == 0 && f.is_sign_negative() {
                        Self::neg_zero()
                    } else {
                        Repr::new(man.into(), exp as _)
                    }),
                    Err(FpCategory::Infinite) => match f.sign() {
                        Sign::Positive => Ok(Self::infinity()),
                        Sign::Negative => Ok(Self::neg_infinity()),
                    },
                    _ => Err(ConversionError::OutOfBounds), // NaN
                }
            }
        }

        impl<R: Round> TryFrom<$t> for FBig<R, 2> {
            type Error = ConversionError;

            fn try_from(f: $t) -> Result<Self, Self::Error> {
                match f.decode() {
                    Ok((man, exp)) => {
                        // preserve the sign of a signed zero (-0.0 -> Repr::neg_zero())
                        let repr = if man == 0 && f.is_sign_negative() {
                            Repr::neg_zero()
                        } else {
                            Repr::new(man.into(), exp as _)
                        };

                        // The precision is inferenced from the mantissa, because the mantissa of
                        // normal float is always normalized. This will produce correct precision
                        // for subnormal floats. A zero has no mantissa bits: it counts as the
                        // single digit `0`, like a zero from an integer.
                        let bits = man.unsigned_abs().bit_len().max(1);
                        let context = Context::new(bits);
                        Ok(Self::new(repr, context))
                    }
                    Err(FpCategory::Infinite) => match f.sign() {
                        Sign::Positive => Ok(Self::INFINITY),
                        Sign::Negative => Ok(Self::NEG_INFINITY),
                    },
                    _ => Err(ConversionError::OutOfBounds), // NaN
                }
            }
        }
    };
}

impl_from_float_for_fbig!(f32);
impl_from_float_for_fbig!(f64);

impl<R: Round, const B: Word> FBig<R, B> {
    /// Convert the float number to base 10 (with decimal exponents) rounding to even
    /// and tying away from zero.
    ///
    /// It's equivalent to `self.with_rounding::<HalfAway>().with_base::<10>()`.
    /// The output is directly of type [DBig][crate::DBig].
    ///
    /// See [with_base()][Self::with_base] for the precision behavior.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::{FBig, DBig};
    /// use dashu_base::Approximation::*;
    /// use dashu_float::round::Rounding::*;
    ///
    /// type Real = FBig;
    ///
    /// assert_eq!(
    ///     Real::from_str("0x1234")?.to_decimal(),
    ///     Exact(DBig::from_str("4660")?)
    /// );
    /// assert_eq!(
    ///     Real::from_str("0x12.34")?.to_decimal(),
    ///     Inexact(DBig::from_str("18.20")?, NoOp)
    /// );
    /// assert_eq!(
    ///     Real::from_str("0x1.234p-4")?.to_decimal(),
    ///     Inexact(DBig::from_str("0.07111")?, AddOne)
    /// );
    /// # Ok::<(), ParseError>(())
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if the associated context has unlimited precision and the conversion
    /// cannot be performed losslessly.
    #[inline]
    pub fn to_decimal(&self) -> Rounded<FBig<HalfAway, 10>> {
        self.clone().with_rounding().with_base::<10>()
    }

    /// Convert the float number to base 2 (with binary exponents) rounding towards zero.
    ///
    /// It's equivalent to `self.with_rounding::<Zero>().with_base::<2>()`.
    ///
    /// See [with_base()][Self::with_base] for the precision and rounding behavior.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::{FBig, DBig};
    /// use dashu_base::Approximation::*;
    /// use dashu_float::round::{mode::HalfAway, Rounding::*};
    ///
    /// type Real = FBig;
    ///
    /// assert_eq!(
    ///     DBig::from_str("1234")?.to_binary(),
    ///     Exact(Real::from_str("0x4d2")?)
    /// );
    /// assert_eq!(
    ///     DBig::from_str("12.34")?.to_binary(),
    ///     Inexact(Real::from_str("0xc.57")?, NoOp)
    /// );
    /// assert_eq!(
    ///     DBig::from_str("1.234e-1")?.to_binary(),
    ///     Inexact(Real::from_str("0x1.f97p-4")?, NoOp)
    /// );
    /// # Ok::<(), ParseError>(())
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if the associated context has unlimited precision and the conversion
    /// cannot be performed losslessly.
    #[inline]
    pub fn to_binary(&self) -> Rounded<FBig<Zero, 2>> {
        self.clone().with_rounding().with_base::<2>()
    }

    /// Explicitly change the precision of the float number.
    ///
    /// If the given precision is less than the current value in the context,
    /// it will be rounded with the rounding mode specified by the generic parameter.
    ///
    /// Rounding a number next to the largest exponent can overflow. The result then saturates
    /// the way an overflowing operation does under the rounding mode: to an infinity under the
    /// modes that round to nearest or away from zero, and to a finite number that is not
    /// beyond the input under the modes that round toward zero there.
    ///
    /// # Examples
    ///
    /// ```rust
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::{FBig, DBig};
    /// use dashu_base::Approximation::*;
    /// use dashu_float::round::{mode::HalfAway, Rounding::*};
    ///
    /// let a = DBig::from_str("2.345")?;
    /// assert_eq!(a.precision(), 4);
    /// assert_eq!(
    ///     a.clone().with_precision(3),
    ///     Inexact(DBig::from_str("2.35")?, AddOne)
    /// );
    /// assert_eq!(
    ///     a.clone().with_precision(5),
    ///     Exact(DBig::from_str("2.345")?)
    /// );
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn with_precision(self, precision: usize) -> Rounded<Self> {
        let new_context = Context::new(precision);

        // round if the source is unlimited or the precision shrinks; infinities stay as-is
        let repr = if self.repr.is_infinite() {
            Exact(self.repr)
        } else if !self.context.is_limited() || self.context.precision > precision {
            new_context.repr_round_in_range(self.repr)
        } else {
            Exact(self.repr)
        };

        repr.map(|v| Self::new(v, new_context))
    }

    /// Explicitly change the rounding mode of the number.
    ///
    /// This operation doesn't modify the underlying representation, it only changes
    /// the rounding mode in the context.
    ///
    /// # Examples
    ///
    /// ```rust
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::{FBig, DBig};
    /// use dashu_base::Approximation::*;
    /// use dashu_float::round::{mode::{HalfAway, Zero}, Rounding::*};
    ///
    /// type DBigHalfAway = DBig;
    /// type DBigZero = FBig::<Zero, 10>;
    ///
    /// let a = DBigHalfAway::from_str("2.345")?;
    /// let b = DBigZero::from_str("2.345")?;
    /// assert_eq!(a.with_rounding::<Zero>(), b);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn with_rounding<NewR: Round>(self) -> FBig<NewR, B> {
        FBig {
            repr: self.repr,
            context: Context::new(self.context.precision),
        }
    }

    /// Explicitly change the base of the float number.
    ///
    /// This function internally calls [with_base_and_precision][Self::with_base_and_precision].
    /// The precision of the result number will be calculated in such a way that the new
    /// limit of the significand is less than or equal to before. That is, the new precision
    /// will be the max integer such that
    ///
    /// `NewB ^ new_precision <= B ^ old_precision`
    ///
    /// It is never less than 1: three bits are worth less than one decimal digit, and a number
    /// with three bits of precision still gets one digit in base 10. So a number with a finite
    /// precision keeps a finite precision.
    /// If any rounding happens during the conversion, it follows the rounding mode specified
    /// by the generic parameter.
    ///
    /// # Examples
    ///
    /// ```rust
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::{FBig, DBig};
    /// use dashu_base::Approximation::*;
    /// use dashu_float::round::{mode::Zero, Rounding::*};
    ///
    /// type FBin = FBig;
    /// type FDec = FBig<Zero, 10>;
    /// type FHex = FBig<Zero, 16>;
    ///
    /// let a = FBin::from_str("0x1.234")?; // 0x1234 * 2^-12
    /// assert_eq!(
    ///     a.clone().with_base::<10>(),
    ///     // 1.1376953125 rounded towards zero
    ///     Inexact(FDec::from_str("1.137")?, NoOp)
    /// );
    /// assert_eq!(
    ///     a.clone().with_base::<16>(),
    ///     // conversion is exact when the new base is a power of the old base
    ///     Exact(FHex::from_str("1.234")?)
    /// );
    ///
    /// let b = FBin::from_str("1.10")?; // 1.5, with three bits of precision
    /// assert_eq!(
    ///     b.with_base::<10>(),
    ///     // less than one decimal digit: one digit is kept, and 1.5 rounds towards zero
    ///     Inexact(FDec::from_str("1")?, NoOp)
    /// );
    /// # Ok::<(), ParseError>(())
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if the associated context has unlimited precision and the conversion
    /// cannot be performed losslessly.
    #[inline]
    #[allow(non_upper_case_globals)]
    pub fn with_base<const NewB: Word>(self) -> Rounded<FBig<R, NewB>> {
        let precision = converted_precision::<B, NewB>(self.context.precision);
        self.with_base_and_precision(precision)
    }

    /// Explicitly change the base of the float number with given precision (under the new base).
    ///
    /// Infinities are mapped to infinities inexactly, the error will be [Rounding::NoOp].
    /// Zeros are mapped to zeros exactly, keeping their sign. When the new base is the same as
    /// the old one, this is the same as [with_precision][Self::with_precision].
    ///
    /// Conversion for float numbers with unlimited precision is only allowed in following cases:
    /// - The number is infinite or zero
    /// - The new base NewB is a power of B
    /// - B is a power of the new base NewB
    /// - B and NewB are both powers of some other integer
    /// - The number is an integer (its exponent is not negative)
    ///
    /// # Examples
    ///
    /// ```rust
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::{FBig, DBig};
    /// use dashu_base::Approximation::*;
    /// use dashu_float::round::{mode::Zero, Rounding::*};
    ///
    /// type FBin = FBig;
    /// type FDec = FBig<Zero, 10>;
    /// type FHex = FBig<Zero, 16>;
    ///
    /// let a = FBin::from_str("0x1.234")?; // 0x1234 * 2^-12
    /// assert_eq!(
    ///     a.clone().with_base_and_precision::<10>(8),
    ///     // 1.1376953125 rounded towards zero
    ///     Inexact(FDec::from_str("1.1376953")?, NoOp)
    /// );
    /// assert_eq!(
    ///     a.clone().with_base_and_precision::<16>(8),
    ///     // conversion can be exact when the new base is a power of the old base
    ///     Exact(FHex::from_str("1.234")?)
    /// );
    /// assert_eq!(
    ///     a.clone().with_base_and_precision::<16>(2),
    ///     // but the conversion is still inexact if the target precision is smaller
    ///     Inexact(FHex::from_str("1.2")?, NoOp)
    /// );
    /// # Ok::<(), ParseError>(())
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if the associated context has unlimited precision and the conversion
    /// cannot be performed losslessly.
    #[allow(non_upper_case_globals)]
    #[inline]
    pub fn with_base_and_precision<const NewB: Word>(
        self,
        precision: usize,
    ) -> Rounded<FBig<R, NewB>> {
        let context = Context::<R>::new(precision);
        context
            .convert_base(self.repr)
            .map(|repr| FBig::new(repr, context))
    }

    /// Convert the float number to integer, rounding with the mode attached to the type.
    ///
    /// Unlike [`FBig::round`], which always rounds half away from zero regardless of
    /// the type's rounding mode, this method rounds the fractional part with the type's
    /// own mode. The result is exact if and only if the float is an integer itself.
    ///
    /// # Warning
    ///
    /// If the float number has a very large exponent, it will be evaluated and result
    /// in allocating an huge integer and it might eat up all your memory.
    ///
    /// To get a rough idea of how big the number is, it's recommended to use [EstimatedLog2].
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::{FBig, DBig};
    /// use dashu_base::Approximation::*;
    /// use dashu_float::round::mode::HalfEven;
    /// use dashu_float::round::Rounding::*;
    ///
    /// assert_eq!(
    ///     DBig::from_str("1234")?.to_int(),
    ///     Exact(1234.into())
    /// );
    /// assert_eq!(
    ///     DBig::from_str("1.234e6")?.to_int(),
    ///     Exact(1234000.into())
    /// );
    /// assert_eq!(
    ///     DBig::from_str("1.234")?.to_int(),
    ///     Inexact(1.into(), NoOp)
    /// );
    ///
    /// // the mode attached to the type is honored: on a HalfEven type, the tie 2.5
    /// // rounds to its even neighbor — whereas round() would return 3
    /// let b = FBig::<HalfEven, 10>::from_str("2.5")?;
    /// assert_eq!(b.to_int(), Inexact(2.into(), NoOp));
    /// assert_eq!(b.round(), FBig::<HalfEven, 10>::from_str("3")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if the number is infinte
    pub fn to_int(&self) -> Rounded<IBig> {
        assert_finite(&self.repr);

        // A zero of either sign is the integer 0. (The sign of `-0` lives in a `-1` exponent
        // sentinel, which must not be read as "has a fractional part".)
        if self.repr.significand.is_zero() {
            return Exact(IBig::ZERO);
        }

        // shortcut when the number is already an integer
        if self.repr.exponent >= 0 {
            return Exact(shl_digits::<B>(&self.repr.significand, self.repr.exponent as usize));
        }

        let (hi, lo, precision) = self.split_at_point_internal();
        let adjust = R::round_fract::<B>(&hi, lo, precision);
        Inexact(hi + adjust, adjust)
    }

    /// Convert the float number to [f32] with the rounding mode associated with the type.
    ///
    /// Note that the conversion is inexact even if the number is infinite.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// assert_eq!(DBig::from_str("1.234")?.to_f32().value(), 1.234);
    /// assert_eq!(DBig::INFINITY.to_f32().value(), f32::INFINITY);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn to_f32(&self) -> Rounded<f32> {
        match Context::<R>::convert_to_f32(self.repr.clone(), false) {
            Ok(rounded) => rounded,
            Err(err) => f32_directed_endpoint::<R>(err),
        }
    }

    /// Convert the float number to [f64] with the rounding mode associated with the type.
    ///
    /// Note that the conversion is inexact even if the number is infinite.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// assert_eq!(DBig::from_str("1.234")?.to_f64().value(), 1.234);
    /// assert_eq!(DBig::INFINITY.to_f64().value(), f64::INFINITY);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn to_f64(&self) -> Rounded<f64> {
        match Context::<R>::convert_to_f64(self.repr.clone(), false) {
            Ok(rounded) => rounded,
            Err(err) => f64_directed_endpoint::<R>(err),
        }
    }
}

/// `isize` exponent arithmetic overflowed during base conversion: the value's magnitude
/// falls outside the representable exponent range, so the result is ±infinity (`large`) or
/// ±0 (`!large`). Mirrors the convention `convert_base` already uses in its division path,
/// keeping the conversion overflow-safe (no panic) at the value level.
#[allow(non_upper_case_globals)]
fn converted_overflow_repr<const NewB: Word>(large: bool, sign: Sign) -> Rounded<Repr<NewB>> {
    Inexact(
        if large {
            Repr::<NewB>::infinity_with_sign(sign)
        } else {
            Repr::<NewB>::zero_with_sign(sign)
        },
        Rounding::NoOp,
    )
}

/// Build a normalized `Repr` for a nonzero integer significand times a power of the base with
/// an exponent that can exceed the `isize` range (the product of an operand exponent with the
/// root power of an exact base-conversion shortcut). Trailing zero digits are folded into the
/// exponent before the range check, so a value whose normalized exponent fits is not rejected
/// just because the unnormalized one left the range.
fn converted_repr_wide<const B: Word>(
    significand: IBig,
    exponent: i128,
) -> Result<Repr<B>, FpError> {
    debug_assert!(!significand.is_zero());
    let sign = significand.sign();
    let Repr {
        significand,
        exponent: folded,
    } = Repr::<B>::new(significand, 0);
    let exponent = exponent + folded as i128;
    if exponent >= isize::MAX as i128 {
        Err(FpError::Overflow(sign))
    } else if exponent <= isize::MIN as i128 {
        Err(FpError::Underflow(sign))
    } else {
        Ok(Repr {
            significand,
            exponent: exponent as isize,
        })
    }
}

/// Number of significant bits a binary float format keeps for a value whose most-significant bit
/// sits at position `msb`: `max_bits` across the normal range, but fewer for subnormals, whose
/// spacing is fixed at `2^subnormal_exp` (e.g. `2^-1074` for f64, `2^-149` for f32). Rounding the
/// source straight to this width lets the bit-encoding step avoid a second rounding, which would
/// otherwise double-round subnormals.
fn significand_bits(v: &Repr<2>, max_bits: usize, subnormal_exp: isize) -> usize {
    if v.significand.is_zero() {
        return max_bits;
    }
    let msb = v.exponent + v.digits() as isize - 1;
    (msb - subnormal_exp + 1).clamp(1, max_bits as isize) as usize
}

/// Round a nonzero value lying strictly inside `(0, 2^subnormal_exp)` in magnitude — below the
/// smallest subnormal — to either a signed zero or the smallest subnormal of its sign.
///
/// Such a value keeps no significand bit of the target format, so it cannot go through the
/// "round the significand, then encode" pipeline: rounding it to one bit first and letting the
/// encoder round again double-rounds (`1.25·2^-150` would become `2^-150`, a tie, then `0`). The
/// decision is instead made once, on the exact magnitude relative to half the smallest subnormal.
/// `v` is the round-to-odd image of the source, which compares against that power of two exactly
/// like the source does.
fn round_below_subnormal<R: Round>(v: &Repr<2>, subnormal_exp: isize) -> Rounding {
    let msb = v.exponent + v.digits() as isize - 1;
    debug_assert!(msb < subnormal_exp);
    R::round_low_part(&IBig::ZERO, v.sign(), || {
        if msb < subnormal_exp - 1 {
            core::cmp::Ordering::Less
        } else if v.significand.clone().unsigned_abs().is_power_of_two() {
            // exactly 2^(subnormal_exp - 1): the tie
            core::cmp::Ordering::Equal
        } else {
            core::cmp::Ordering::Greater
        }
    })
}

/// Convert `repr` to base 2 and reduce to a `width`-bit round-to-odd value: the top `width` bits
/// with the lowest kept bit forced to 1 whenever the conversion was inexact. Rounding this to any
/// width up to `width - 2` reproduces the correctly-rounded value for every rounding mode, so the
/// two-step "convert, then round to the final width" cannot double-round.
///
/// The conversion is first evaluated at `width + GUARD` bits (work precision `2·(width + GUARD)`)
/// and only then round-to-odd'd down to `width`. The extra guard is required for wide source
/// significands (e.g. a decimal `FBig` with hundreds of bits): the base-conversion logarithm is
/// *near-correct* — its ln/exp series carry a few-ulp error at the work precision — so converting
/// straight at `width` can land a value whose true result sits within ~`2^{-2·width}` of a
/// `width`-bit midpoint on the wrong side of that midpoint, and the subsequent round picks the
/// wrong neighbor (a decimal→f32 subnormal off by 1 ULP). The guard pushes that residual error
/// well below one `width`-bit ulp.
#[allow(non_upper_case_globals)]
fn convert_base_odd<const B: Word>(repr: Repr<B>, width: usize) -> Repr<2> {
    const GUARD: usize = 24;
    match Context::<Zero>::new(width + GUARD).convert_base::<B, 2>(repr) {
        Exact(v) => v,
        Inexact(v, _) if v.significand.is_zero() => v,
        Inexact(v, _) => {
            let digits = v.digits();
            let (sign, mut mag) = v.significand.into_parts();
            // collapse onto exactly `width` significant bits (drop or pad), then force the lowest
            // kept bit to 1 to mark the inexact conversion (round-to-odd).
            let exp = if digits >= width {
                let shift = digits - width;
                if shift > 0 {
                    mag >>= shift;
                }
                v.exponent + shift as isize
            } else {
                let shift = width - digits;
                mag <<= shift;
                v.exponent - shift as isize
            };
            mag.set_bit(0);
            Repr::new(IBig::from_parts(sign, mag), exp)
        }
    }
}

impl<R: Round> Context<R> {
    /// Round a finite `repr` to this context's precision, for the conversions that change
    /// nothing but the precision ([`FBig::with_precision`] and a base change to the same base).
    ///
    /// Dropping digits raises the exponent, so the rounded value can reach the reserved
    /// exponent `isize::MAX` or leave the exponent range when the input lies at its upper
    /// edge. That is an overflow, as it is for an arithmetic result, and it saturates the way
    /// [`Self::overflow_repr_endpoint`] says for the rounding mode: to the infinity under the
    /// modes that round to nearest or away from zero on that side, but never under a mode
    /// that rounds toward zero there. Such a mode gets the rounded value itself while it
    /// still has an exponent (it is not beyond the input, which the largest finite number
    /// could be), and the largest finite number of this precision otherwise.
    ///
    /// ([`Self::repr_round`], which serves the arithmetic kernels, marks every such result as
    /// an infinity for them to report as an overflow.)
    fn repr_round_in_range<const B: Word>(&self, repr: Repr<B>) -> Rounded<Repr<B>> {
        assert_finite(&repr);
        let digits = repr.digits();
        if !self.is_limited() || digits <= self.precision {
            return Exact(repr);
        }

        let shift = digits - self.precision;
        let sign = repr.sign();
        let (signif_hi, signif_lo) = split_digits::<B>(repr.significand, shift);
        let adjust = R::round_fract::<B>(&signif_hi, signif_lo, shift);
        let rounded = signif_hi + adjust;
        if rounded.is_zero() {
            return Inexact(Repr::zero_with_sign(sign), adjust);
        }
        // fold the trailing zeros (of a carry) into an exponent that cannot overflow yet
        let Repr {
            significand,
            exponent: folded,
        } = Repr::<B>::new(rounded, 0);
        let exponent = repr.exponent as i128 + shift as i128 + folded as i128;
        if exponent < isize::MAX as i128 {
            return Inexact(
                Repr {
                    significand,
                    exponent: exponent as isize,
                },
                adjust,
            );
        }
        let endpoint = self.overflow_repr_endpoint::<B>(sign).map(FBig::into_repr);
        if exponent == isize::MAX as i128 && endpoint.value_ref().is_finite() {
            Inexact(
                Repr {
                    significand,
                    exponent: isize::MAX,
                },
                adjust,
            )
        } else {
            endpoint
        }
    }

    // Convert `repr` (base B) to the nearest f64 under this context's rounding mode. A generous
    // round-to-odd base conversion is rounded once to the target's precision at its own magnitude
    // (fewer than 53 bits for subnormals), so `into_f64_internal` re-rounds nothing — which would
    // otherwise double-round subnormals. Handles a source significand of any size.
    //
    // Returns `Err(FpError::Overflow/Underflow)` when the value is outside the finite f64 range;
    // the caller decides whether to saturate that to the directed endpoint (`to_f64`) or report it
    // as a conversion error (`TryFrom`). This makes `into_f64_internal` the single source of truth
    // for "is this value in range", shared by both APIs.
    //
    // `strict_range` selects what "outside the finite range" means just above `f64::MAX`. With it
    // set (the `TryFrom` contract) every value beyond MAX is `Err(Overflow)`, whatever the mode.
    // Without it (`to_f64`) only `|x| ≥ 2^1024` is rejected up front: a value in `(MAX, 2^1024)`
    // is rounded by the mode like any other, so it lands on MAX when the mode rounds it down
    // (including round-to-nearest below `MAX + ½ulp`) and overflows only when it rounds up.
    fn convert_to_f64<const B: Word>(repr: Repr<B>, strict_range: bool) -> FpResult<f64> {
        if repr.is_infinite() {
            return Ok(Inexact(repr.sign() * f64::INFINITY, Rounding::NoOp));
        }
        // Underflow short-circuit on the *source* value (before base conversion). For a value far
        // below half the smallest subnormal (`|x| < 2^-1075`), the result is `±0` under nearest and
        // the smallest subnormal under outward modes — independent of base conversion. Checking the
        // source matters because converting a catastrophically tiny value (e.g. a wide-significand
        // decimal at a hugely negative exponent) drives the conversion's internal `exp` to underflow,
        // yielding an `odd` with a wildly wrong (too large) magnitude that `encode` then fails to
        // flag. `log2_bounds` on the source is exact (derived from the significand bit length), so
        // it sees the true magnitude; `ub < -1075` certifies `|x| < 2^-1075 = ½·MIN_SUBNORMAL`.
        // (Zero is excluded — it is exactly `0`, not an underflow.)
        if !repr.significand().is_zero() && repr.log2_bounds().1 < -1075.0 {
            return Err(FpError::Underflow(repr.sign()));
        }
        let odd = convert_base_odd::<B>(repr, 60);
        // The base conversion itself can leave the exponent range of the binary float (a huge
        // decimal exponent times log2(10) does not fit an `isize`); it then reports an infinity.
        if odd.is_infinite() {
            return Err(FpError::Overflow(odd.sign()));
        }
        // Unified range check (shared by `to_f64` and `TryFrom`): a value beyond f64::MAX is out
        // of range regardless of rounding mode (the mode only picks the saturation endpoint).
        // Checked on the base-2 `odd`, BEFORE the significand rounding that could collapse a
        // beyond-MAX value onto MAX (which `encode` would then miss, breaking mode-independence).
        // `log2_bounds` fast-rejects the common case; the exact `abs_cmp` runs only near MAX.
        let (lb, ub) = odd.log2_bounds();
        if lb > 1024.0
            || (ub >= 1024.0
                && if strict_range {
                    odd.abs_cmp(&(UBig::from(0x1FFFFFFFFFFFFFu64) << 971))
                        .is_gt()
                } else {
                    odd.abs_cmp(&(UBig::ONE << 1024)).is_ge()
                })
        {
            return Err(FpError::Overflow(odd.sign()));
        }
        if !odd.significand.is_zero() && odd.exponent + (odd.digits() as isize) - 1 < -1074 {
            let adj = round_below_subnormal::<R>(&odd, -1074);
            let v = match adj {
                Rounding::NoOp => odd.sign() * 0f64,
                _ => odd.sign() * f64::from_bits(1),
            };
            return Ok(Inexact(v, adj));
        }
        let bits = significand_bits(&odd, 53, -1074);
        // The base conversion's rounding flag must propagate: `1e20 → f64` is inexact at the
        // round-to-odd step even though the already-rounded significand then `encode`s exactly.
        // This mirrors `Approximation::and_then` — an inexact input lifts an exact `encode` to
        // inexact with the input's flag, while an inexact `encode` keeps its own flag.
        let rounded = Context::<R>::new(bits).repr_round(odd);
        match rounded {
            Exact(v) => v.into_f64_internal(),
            Inexact(v, e) => match v.into_f64_internal()? {
                Exact(f) => Ok(Inexact(f, e)),
                Inexact(f, e2) => Ok(Inexact(f, e2)),
            },
        }
    }

    // [convert_to_f64] for f32.
    fn convert_to_f32<const B: Word>(repr: Repr<B>, strict_range: bool) -> FpResult<f32> {
        if repr.is_infinite() {
            return Ok(Inexact(repr.sign() * f32::INFINITY, Rounding::NoOp));
        }
        // See `convert_to_f64`: underflow short-circuit on the source value. f32's smallest
        // subnormal is `2^-149`, so `|x| < 2^-150 = ½·MIN_SUBNORMAL` rounds to `±0` (nearest) or
        // the smallest subnormal (outward). The source `log2_bounds` avoids the base-conversion
        // magnitude corruption that would otherwise hide a catastrophic underflow from `encode`.
        // (Zero is excluded — it is exactly `0`, not an underflow.)
        if !repr.significand().is_zero() && repr.log2_bounds().1 < -150.0 {
            return Err(FpError::Underflow(repr.sign()));
        }
        let odd = convert_base_odd::<B>(repr, 32);
        // see `convert_to_f64`: the base conversion overflowed the binary exponent range
        if odd.is_infinite() {
            return Err(FpError::Overflow(odd.sign()));
        }
        // See `convert_to_f64`: unified range check on the base-2 `odd`, before the significand
        // rounding. f32::MAX = (2^24 − 1) × 2^104 ≈ 2^128.
        let (lb, ub) = odd.log2_bounds();
        if lb > 128.0
            || (ub >= 128.0
                && if strict_range {
                    odd.abs_cmp(&(UBig::from(0xFFFFFFu64) << 104)).is_gt()
                } else {
                    odd.abs_cmp(&(UBig::ONE << 128)).is_ge()
                })
        {
            return Err(FpError::Overflow(odd.sign()));
        }
        if !odd.significand.is_zero() && odd.exponent + (odd.digits() as isize) - 1 < -149 {
            let adj = round_below_subnormal::<R>(&odd, -149);
            let v = match adj {
                Rounding::NoOp => odd.sign() * 0f32,
                _ => odd.sign() * f32::from_bits(1),
            };
            return Ok(Inexact(v, adj));
        }
        let bits = significand_bits(&odd, 24, -149);
        let rounded = Context::<R>::new(bits).repr_round(odd);
        match rounded {
            Exact(v) => v.into_f32_internal(),
            Inexact(v, e) => match v.into_f32_internal()? {
                Exact(f) => Ok(Inexact(f, e)),
                Inexact(f, e2) => Ok(Inexact(f, e2)),
            },
        }
    }

    // Convert the [Repr] from base B to base NewB, with the precision under the target base from this context.
    #[allow(non_upper_case_globals)]
    fn convert_base<const B: Word, const NewB: Word>(&self, repr: Repr<B>) -> Rounded<Repr<NewB>> {
        // shortcut if NewB is the same as B: only the precision changes
        if NewB == B {
            let repr = Repr {
                significand: repr.significand,
                exponent: repr.exponent,
            };
            return if repr.is_infinite() {
                Exact(repr)
            } else {
                self.repr_round_in_range(repr)
            };
        }

        // shortcut for infinities, no rounding happens but the result is inexact
        if repr.is_infinite() {
            return Inexact(
                Repr {
                    significand: repr.significand,
                    exponent: repr.exponent,
                },
                Rounding::NoOp,
            );
        }

        // A zero is a zero in every base, and keeps its sign. (This must come before the
        // exponent arithmetic below: the sign of `-0` lives in a `-1` exponent sentinel.)
        if repr.significand.is_zero() {
            return Exact(Repr::<NewB>::zero_with_sign(repr.sign()));
        }

        if NewB > B {
            // shortcut if NewB is a power of B
            let n = ilog_exact(NewB, B);
            if n > 1 {
                let (exp, rem) = repr.exponent.div_rem_euclid(n as isize);
                let signif = repr.significand * B.pow(rem as u32);
                let repr = Repr::new(signif, exp);
                return self.repr_round(repr);
            }
        } else {
            // shortcut if B is a power of NewB
            let n = ilog_exact(B, NewB);
            if n > 1 {
                let sign = repr.sign();
                let exp = repr.exponent as i128 * n as i128;
                let repr = match converted_repr_wide::<NewB>(repr.significand, exp) {
                    Ok(repr) => repr,
                    Err(FpError::Overflow(_)) => {
                        return converted_overflow_repr::<NewB>(true, sign)
                    }
                    Err(_) => return converted_overflow_repr::<NewB>(false, sign),
                };
                // The value is exactly representable in the new base, but its significand can
                // still be wider than the target precision (e.g. the single base-4 digit 3 is
                // the two-digit binary 0b11) — round it like every other path does.
                return self.repr_round(repr);
            }
        }

        // shortcut if B and NewB are both powers of a common root (e.g. 4 and 8): with
        // B = root^i and NewB = root^j, B^exp = root^(i*exp) = root^rem * NewB^quot exactly
        let root = common_root(B, NewB);
        if root != 0 {
            let (i, j) = (ilog_exact(B, root) as i128, ilog_exact(NewB, root) as i128);
            let wide = repr.exponent as i128 * i;
            let exp = wide.div_euclid(j);
            let rem = wide.rem_euclid(j) as usize;
            let sign = repr.sign();
            let signif = repr.significand * UBig::from_word(root).pow(rem);
            let repr = match converted_repr_wide::<NewB>(signif, exp) {
                Ok(repr) => repr,
                Err(FpError::Overflow(_)) => return converted_overflow_repr::<NewB>(true, sign),
                Err(_) => return converted_overflow_repr::<NewB>(false, sign),
            };
            return self.repr_round(repr);
        }

        // The exponent magnitude up to which a power of the base surely fits in a double word
        // (word bits * 2 / log2(10) for base 10); a floor for the exact-evaluation range.
        const THRESHOLD_SMALL_EXP: usize = (Word::BITS as f32 * 0.60206) as usize;

        // From here on the bases are multiplicatively independent, so a number that is exactly
        // representable in the new base needs a significand that grows exponentially with the
        // magnitude of its exponent in the old base. Write the value as m * NewB^k with m not
        // divisible by NewB: for some prime q of the bases, m carries at least
        // |exponent| / log2(NewB) - log2|significand| factors of q. So an exponent beyond
        // `exact_limit` rules out a result that fits in `precision + 1` digits, which covers
        // both the exact results and the exact ties, and the conversion is then decided by
        // interval evaluation without ever building B^|exponent|. Up to the limit, the value
        // is evaluated exactly (the cost is proportional to the precision and the input size).
        // With unlimited precision only an exact conversion can succeed, so it is always tried.
        let far = self.precision != 0 && {
            let newb_bits = (Word::BITS - NewB.leading_zeros()) as usize;
            let exact_limit = self
                .precision
                .saturating_add(2)
                .saturating_mul(newb_bits)
                .saturating_add(repr.significand.bit_len())
                .saturating_mul(newb_bits)
                .max(THRESHOLD_SMALL_EXP);
            repr.exponent.unsigned_abs() > exact_limit
        };
        if far {
            return self.convert_base_far(repr);
        }

        // Shortcut: when B and NewB share common factors, factor out the common part.
        // B = NewB^a * r where gcd(r, NewB) = 1, so B^exp = NewB^(a*exp) * r^exp.
        // For positive exponents the result is always exact (integer multiplication).
        // For negative exponents, exact only when r^|exp| divides the significand.
        let (a, r) = factor_base(B, NewB);
        if a > 0 && r > 1 {
            if repr.exponent >= 0 {
                let sign = repr.sign();
                let r_exp = UBig::from_word(r).pow(repr.exponent as usize);
                let significand = repr.significand * r_exp;
                let exp = a as i128 * repr.exponent as i128;
                let new_repr = match converted_repr_wide::<NewB>(significand, exp) {
                    Ok(repr) => repr,
                    Err(_) => return converted_overflow_repr::<NewB>(true, sign),
                };
                return self.repr_round(new_repr);
            } else {
                let r_exp: IBig = UBig::from_word(r).pow((-repr.exponent) as usize).into();
                if let Some(quot) = (&repr.significand).div_exact(r_exp, &()) {
                    // the quotient's sign is the dividend's (r_exp > 0)
                    let sign = quot.sign();
                    let exp = a as i128 * repr.exponent as i128;
                    let new_repr = match converted_repr_wide::<NewB>(quot, exp) {
                        Ok(repr) => repr,
                        Err(_) => return converted_overflow_repr::<NewB>(false, sign),
                    };
                    return self.repr_round(new_repr);
                }
            }
        }

        // When NewB is a multiple of B: compute significand * B^exp directly
        // as an integer, then express in base NewB.
        if NewB % B == 0 && repr.exponent >= 0 {
            let signif = repr.significand * Repr::<B>::BASE.pow(repr.exponent as usize);
            let new_repr = Repr::<NewB>::new(signif, 0);
            return self.repr_round(new_repr);
        }

        // If the value cannot be converted losslessly, the precision must be set. (An integer
        // is an integer in every base, so a non-negative exponent is always lossless.)
        if self.precision == 0 && repr.exponent < 0 {
            panic_unlimited_precision();
        }

        // Evaluate the value exactly: an integer for a non-negative exponent, a correctly
        // rounded division by the integer B^|exponent| otherwise.
        if repr.exponent >= 0 {
            let signif = repr.significand * Repr::<B>::BASE.pow(repr.exponent as usize);
            // The exact integer may carry more digits than the target precision allows
            // (e.g. 2·2³ = 16 is the three-digit base-3 number 121), so it still goes
            // through the rounding step.
            self.repr_round(Repr::new(signif, 0))
        } else {
            let den: Repr<NewB> = Repr::new(Repr::<B>::BASE.pow(-repr.exponent as usize).into(), 0);
            // `repr_div` bounds an over-wide dividend itself (exactly — the
            // dropped low digits are kept as rounding information), so no pre-shrinking
            // here: rounding the dividend before the division would lie about exactness
            // and could break tie decisions.
            let num: Repr<NewB> = Repr::new(repr.significand, 0);
            match self.repr_div(num, den) {
                Ok(v) => v.map(|r: Repr<NewB>| Repr {
                    significand: r.significand,
                    exponent: r.exponent,
                }),
                Err(FpError::Overflow(sign)) => {
                    Inexact(Repr::<NewB>::infinity_with_sign(sign), Rounding::NoOp)
                }
                Err(FpError::Underflow(sign)) => {
                    Inexact(Repr::<NewB>::zero_with_sign(sign), Rounding::NoOp)
                }
                Err(_) => unreachable!(),
            }
        }
    }

    // Convert a nonzero finite `repr` whose exponent is too large in magnitude for the value to
    // be exactly representable (or an exact tie) at this context's precision in base NewB; see
    // the `far` test in `convert_base`. The magnitude `|significand| · B^exponent` is bracketed
    // from below and above by correctly rounded directed operations at a working precision, and
    // the bracket is tightened until both ends round to the same result with the same rounding
    // flag: rounding is monotone, so the true value then rounds that way as well.
    #[allow(non_upper_case_globals)]
    fn convert_base_far<const B: Word, const NewB: Word>(
        &self,
        repr: Repr<B>,
    ) -> Rounded<Repr<NewB>> {
        debug_assert!(self.precision != 0 && repr.is_finite() && !repr.significand.is_zero());
        let sign = repr.sign();
        let large = repr.exponent > 0;
        let exponent = repr.exponent;
        let (_, magnitude) = repr.significand.into_parts();
        let magnitude: Repr<NewB> = Repr::new(magnitude.into(), 0);
        let base: Repr<NewB> = Repr::new(Repr::<B>::BASE.into(), 0);

        // one end of the bracket, with the result's sign applied
        fn end<R: ErrorBounds, const NewB: Word>(
            context: Context<R>,
            magnitude: &Repr<NewB>,
            base: &Repr<NewB>,
            exponent: isize,
            sign: Sign,
        ) -> Result<Repr<NewB>, FpError> {
            // Split the exponent in half before powering: `base^q` is closer to 1 than
            // `base^exponent` and its exponent always fits whenever the product does. This
            // avoids the `powi` magnitude guard rejecting `B^isize::MIN` for a base-word
            // power such as `2^isize::MIN` in decimal, whose exponent is in range after
            // scaling by log_NewB(B).
            let q = exponent.div_euclid(2);
            let r = exponent.rem_euclid(2);
            let half = context.powi(base, IBig::from(q))?.value().into_repr();
            let mut power = context.mul(&half, &half)?.value().into_repr();
            if r != 0 {
                power = context.mul(&power, base)?.value().into_repr();
            }
            let product = context.mul(magnitude, &power)?.value().into_repr();
            Ok(match sign {
                Sign::Positive => product,
                Sign::Negative => -product,
            })
        }

        // about 32 bits beyond the target precision to start with
        let mut guard = 32 / (Word::BITS - 1 - NewB.leading_zeros()) as usize + 2;
        loop {
            let work = self.precision.saturating_add(guard);
            let low = end(Context::<Down>::new(work), &magnitude, &base, exponent, sign);
            let high = end(Context::<Up>::new(work), &magnitude, &base, exponent, sign);
            let (low, high) = match (low, high) {
                (Ok(low), Ok(high)) => (low, high),
                // B^exponent left the exponent range of the new base
                _ => return converted_overflow_repr::<NewB>(large, sign),
            };
            let (low, high) = (self.repr_round(low), self.repr_round(high));
            if low == high || work == usize::MAX {
                return low;
            }
            guard = guard.saturating_mul(2);
        }
    }
}

impl<const B: Word> Repr<B> {
    // this method requires that the representation is already rounded to 24 binary bits
    fn into_f32_internal(self) -> FpResult<f32> {
        assert!(B == 2);
        debug_assert!(self.is_finite());
        debug_assert!(self.significand.bit_len() <= 24);

        let sign = self.sign();
        if self.is_neg_zero() {
            // encode() would drop the sign of -0; preserve it exactly
            return Ok(Exact(sign * 0f32));
        }
        let man24: i32 = self.significand.try_into().unwrap();
        match f32::encode(man24, self.exponent as i16) {
            Exact(v) => Ok(Exact(v)),
            Inexact(v, _) if v.is_infinite() => Err(FpError::Overflow(sign)),
            Inexact(0.0, _) => Err(FpError::Underflow(sign)),
            Inexact(v, _) => Ok(Inexact(v, Rounding::NoOp)),
        }
    }

    /// Convert the float number representation to a [f32] with the default IEEE 754 rounding mode.
    ///
    /// The default IEEE 754 rounding mode is [HalfEven] (rounding to nearest, ties to even). To convert
    /// the float number with a specific rounding mode, please use [FBig::to_f32].
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::Approximation::*;
    /// # use dashu_float::{Repr, round::Rounding::*};
    /// assert_eq!(Repr::<2>::one().to_f32(), Exact(1.0));
    /// assert_eq!(Repr::<10>::infinity().to_f32(), Inexact(f32::INFINITY, NoOp));
    /// ```
    #[inline]
    pub fn to_f32(&self) -> Rounded<f32> {
        match Context::<HalfEven>::convert_to_f32(self.clone(), false) {
            Ok(rounded) => rounded,
            Err(err) => f32_directed_endpoint::<HalfEven>(err),
        }
    }

    // this method requires that the representation is already rounded to 53 binary bits
    fn into_f64_internal(self) -> FpResult<f64> {
        assert!(B == 2);
        debug_assert!(self.is_finite());
        debug_assert!(self.significand.bit_len() <= 53);

        let sign = self.sign();
        if self.is_neg_zero() {
            // encode() would drop the sign of -0; preserve it exactly
            return Ok(Exact(sign * 0f64));
        }
        let man53: i64 = self.significand.try_into().unwrap();
        match f64::encode(man53, self.exponent as i16) {
            Exact(v) => Ok(Exact(v)),
            Inexact(v, _) if v.is_infinite() => Err(FpError::Overflow(sign)),
            Inexact(0.0, _) => Err(FpError::Underflow(sign)),
            Inexact(v, _) => Ok(Inexact(v, Rounding::NoOp)),
        }
    }

    /// Convert the float number representation to a [f64] with the default IEEE 754 rounding mode.
    ///
    /// The default IEEE 754 rounding mode is [HalfEven] (rounding to nearest, ties to even). To convert
    /// the float number with a specific rounding mode, please use [FBig::to_f64].
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::Approximation::*;
    /// # use dashu_float::{Repr, round::Rounding::*};
    /// assert_eq!(Repr::<2>::one().to_f64(), Exact(1.0));
    /// assert_eq!(Repr::<10>::infinity().to_f64(), Inexact(f64::INFINITY, NoOp));
    /// ```
    #[inline]
    pub fn to_f64(&self) -> Rounded<f64> {
        match Context::<HalfEven>::convert_to_f64(self.clone(), false) {
            Ok(rounded) => rounded,
            Err(err) => f64_directed_endpoint::<HalfEven>(err),
        }
    }

    /// Convert the float number representation to a [IBig].
    ///
    /// The fractional part is always rounded to zero. To convert with other rounding modes,
    /// please use [FBig::to_int()].
    ///
    /// # Warning
    ///
    /// If the float number has a very large exponent, it will be evaluated and result
    /// in allocating an huge integer and it might eat up all your memory.
    ///
    /// To get a rough idea of how big the number is, it's recommended to use [EstimatedLog2].
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::Approximation::*;
    /// # use dashu_int::IBig;
    /// # use dashu_float::{Repr, round::Rounding::*};
    /// assert_eq!(Repr::<2>::neg_one().to_int(), Exact(IBig::NEG_ONE));
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if the number is infinte.
    pub fn to_int(&self) -> Rounded<IBig> {
        assert_finite(self);

        if self.significand.is_zero() {
            // a zero of either sign is the integer 0 (`-0` has a `-1` exponent sentinel)
            Exact(IBig::ZERO)
        } else if self.exponent >= 0 {
            // the number is already an integer
            Exact(shl_digits::<B>(&self.significand, self.exponent as usize))
        } else if self.smaller_than_one() {
            // the number is definitely smaller than
            Inexact(IBig::ZERO, Rounding::NoOp)
        } else {
            let int = shr_digits::<B>(&self.significand, (-self.exponent) as usize);
            Inexact(int, Rounding::NoOp)
        }
    }
}

impl<const B: Word> From<UBig> for Repr<B> {
    #[inline]
    fn from(n: UBig) -> Self {
        Self::new(n.into(), 0)
    }
}
impl<R: Round, const B: Word> From<UBig> for FBig<R, B> {
    #[inline]
    fn from(n: UBig) -> Self {
        Self::from_parts(n.into(), 0)
    }
}

impl<const B: Word> From<IBig> for Repr<B> {
    #[inline]
    fn from(n: IBig) -> Self {
        Self::new(n, 0)
    }
}
impl<R: Round, const B: Word> From<IBig> for FBig<R, B> {
    #[inline]
    fn from(n: IBig) -> Self {
        Self::from_parts(n, 0)
    }
}

impl<R: Round, const B: Word> TryFrom<FBig<R, B>> for IBig {
    type Error = ConversionError;

    #[inline]
    fn try_from(value: FBig<R, B>) -> Result<Self, Self::Error> {
        if value.repr.is_infinite() {
            Err(ConversionError::OutOfBounds)
        } else if value.repr.significand.is_zero() {
            // A zero significand is integer zero regardless of exponent. This also
            // accepts IEEE-754 signed zero, whose sign is carried by a -1 exponent
            // sentinel (not the significand); it is treated as plain 0. The zero
            // must be handled here rather than in the `else` branch below, which
            // shifts by `exponent as usize` and would underflow on the -1 sentinel.
            Ok(value.repr.significand)
        } else if value.repr.exponent < 0 {
            Err(ConversionError::LossOfPrecision)
        } else {
            let mut int = value.repr.significand;
            shl_digits_in_place::<B>(&mut int, value.repr.exponent as usize);
            Ok(int)
        }
    }
}

impl<R: Round, const B: Word> TryFrom<FBig<R, B>> for UBig {
    type Error = ConversionError;

    #[inline]
    fn try_from(value: FBig<R, B>) -> Result<Self, Self::Error> {
        let int: IBig = value.try_into()?;
        int.try_into()
    }
}

macro_rules! fbig_unsigned_conversions {
    ($($t:ty)*) => {$(
        impl<const B: Word> From<$t> for Repr<B> {
            #[inline]
            fn from(value: $t) -> Repr<B> {
                UBig::from(value).into()
            }
        }
        impl<R: Round, const B: Word> From<$t> for FBig<R, B> {
            #[inline]
            fn from(value: $t) -> FBig<R, B> {
                UBig::from(value).into()
            }
        }

        impl<const B: Word> TryFrom<Repr<B>> for $t {
            type Error = ConversionError;

            fn try_from(value: Repr<B>) -> Result<Self, Self::Error> {
                if value.is_infinite() {
                    Err(ConversionError::OutOfBounds)
                } else if value.significand.is_zero() {
                    // a zero of either sign is the integer 0
                    Ok(0)
                } else if value.sign() == Sign::Negative {
                    Err(ConversionError::OutOfBounds)
                } else {
                    let (log2_lb, _) = value.log2_bounds();
                    if log2_lb >= <$t>::BITS as f32 {
                        Err(ConversionError::OutOfBounds)
                    } else if value.exponent < 0 {
                        Err(ConversionError::LossOfPrecision)
                    } else {
                        shl_digits::<B>(&value.significand, value.exponent as usize).try_into()
                    }
                }
            }
        }
        impl<R: Round, const B: Word> TryFrom<FBig<R, B>> for $t {
            type Error = ConversionError;

            #[inline]
            fn try_from(value: FBig<R, B>) -> Result<Self, Self::Error> {
                value.repr.try_into()
            }
        }
    )*};
}
fbig_unsigned_conversions!(u8 u16 u32 u64 u128 usize);

macro_rules! fbig_signed_conversions {
    ($($t:ty)*) => {$(
        impl<R: Round, const B: Word> From<$t> for FBig<R, B> {
            #[inline]
            fn from(value: $t) -> FBig<R, B> {
                IBig::from(value).into()
            }
        }

        impl<R: Round, const B: Word> TryFrom<FBig<R, B>> for $t {
            type Error = ConversionError;

            fn try_from(value: FBig<R, B>) -> Result<Self, Self::Error> {
                if value.repr.is_infinite() {
                    Err(ConversionError::OutOfBounds)
                } else if value.repr.significand.is_zero() {
                    // a zero of either sign is the integer 0
                    Ok(0)
                } else {
                    let (log2_lb, _) = value.repr.log2_bounds();
                    if log2_lb >= <$t>::BITS as f32 {
                        Err(ConversionError::OutOfBounds)
                    } else if value.repr.exponent < 0 {
                        Err(ConversionError::LossOfPrecision)
                    } else {
                        shl_digits::<B>(&value.repr.significand, value.repr.exponent as usize).try_into()
                    }
                }
            }
        }
    )*};
}
fbig_signed_conversions!(i8 i16 i32 i64 i128 isize);

// The directed saturation endpoint for an out-of-range f32/f64 result, chosen from the `FpError`
// returned by `into_f*_internal`. Overflow saturates to ±MAX or ±∞ per the mode (outward modes
// reach ±∞; toward-zero/opposite/nearest saturate to the largest finite); underflow saturates to
// ±0 or the smallest subnormal of that sign. `round_low_part`'s AddOne/SubOne verdict on a
// same-sign residual is exactly the outward-vs-inward decision; only its directional verdict is
// used. This is the single place that picks the endpoint, shared by `to_f32`/`to_f64` (Repr uses
// HalfEven, FBig uses its own mode).
macro_rules! impl_float_directed_endpoint {
    (
        $fn:ident, $t:ty, $max:expr, $min:expr, $inf:expr, $neg_inf:expr,
        $smallest_sub:expr, $neg_smallest_sub:expr
    ) => {
        fn $fn<R: Round>(err: FpError) -> Rounded<$t> {
            match err {
                FpError::Overflow(sign) => {
                    let adj = if sign == Sign::Positive {
                        R::round_low_part(&IBig::ONE, Sign::Positive, || {
                            core::cmp::Ordering::Greater
                        })
                    } else {
                        R::round_low_part(&IBig::NEG_ONE, Sign::Negative, || {
                            core::cmp::Ordering::Greater
                        })
                    };
                    Inexact(
                        match (sign, adj) {
                            (Sign::Positive, AddOne) => $inf,
                            (Sign::Positive, _) => $max,
                            (Sign::Negative, SubOne) => $neg_inf,
                            (Sign::Negative, _) => $min,
                        },
                        adj,
                    )
                }
                FpError::Underflow(sign) => {
                    let adj = if sign == Sign::Positive {
                        R::round_low_part(&IBig::ZERO, Sign::Positive, || core::cmp::Ordering::Less)
                    } else {
                        R::round_low_part(&IBig::ZERO, Sign::Negative, || core::cmp::Ordering::Less)
                    };
                    Inexact(
                        match (sign, adj) {
                            (Sign::Positive, AddOne) => $smallest_sub, // smallest positive subnormal
                            (Sign::Positive, _) => 0.0,
                            (Sign::Negative, SubOne) => $neg_smallest_sub,
                            (Sign::Negative, _) => -0.0,
                        },
                        adj,
                    )
                }
                // `into_f*_internal` only returns Overflow/Underflow; the infinite-input case is
                // handled by `convert_to_f*` (returning `Ok`) before this is reached.
                _ => unreachable!("convert_to_f* only returns Overflow/Underflow here"),
            }
        }
    };
}
impl_float_directed_endpoint!(
    f32_directed_endpoint,
    f32,
    f32::MAX,
    f32::MIN,
    f32::INFINITY,
    f32::NEG_INFINITY,
    f32::from_bits(1),
    f32::from_bits(0x8000_0001)
);
impl_float_directed_endpoint!(
    f64_directed_endpoint,
    f64,
    f64::MAX,
    f64::MIN,
    f64::INFINITY,
    f64::NEG_INFINITY,
    f64::from_bits(1),
    f64::from_bits(0x8000_0000_0000_0001)
);

macro_rules! impl_from_fbig_for_float {
    ($t:ty, $convert:ident) => {
        impl TryFrom<Repr<2>> for $t {
            type Error = ConversionError;

            #[inline]
            fn try_from(value: Repr<2>) -> Result<Self, Self::Error> {
                if value.is_infinite() {
                    return Err(ConversionError::LossOfPrecision);
                }
                // Range detection is shared with `to_f32`/`to_f64` via `convert_to_f*`: it returns
                // `Err(Overflow)` for a value beyond the largest finite `$t`, so `OutOfBounds` is
                // reported the same way under every rounding mode (Repr uses HalfEven here).
                match Context::<HalfEven>::$convert(value, true) {
                    Ok(Exact(v)) => Ok(v),
                    Ok(Inexact(_, _)) => Err(ConversionError::LossOfPrecision),
                    Err(FpError::Overflow(_)) => Err(ConversionError::OutOfBounds),
                    Err(FpError::Underflow(_)) => Err(ConversionError::LossOfPrecision),
                    Err(_) => unreachable!(),
                }
            }
        }

        impl<R: Round> TryFrom<FBig<R, 2>> for $t {
            type Error = ConversionError;

            #[inline]
            fn try_from(value: FBig<R, 2>) -> Result<Self, Self::Error> {
                if value.repr.is_infinite() {
                    return Err(ConversionError::LossOfPrecision);
                }
                // A value beyond the largest finite `$t` is out of range whatever the rounding mode:
                // the mode only selects the saturation endpoint (±MAX vs ±∞), and `convert_to_f*`
                // reports that range condition as `Err(Overflow)` regardless of mode — so
                // `Err(OutOfBounds)` reliably means "beyond the finite range", unlike the old
                // result-infiniteness check (which flipped LossOfPrecision/OutOfBounds with the mode).
                match Context::<R>::$convert(value.repr, true) {
                    Ok(Exact(v)) => Ok(v),
                    Ok(Inexact(_, _)) => Err(ConversionError::LossOfPrecision),
                    Err(FpError::Overflow(_)) => Err(ConversionError::OutOfBounds),
                    Err(FpError::Underflow(_)) => Err(ConversionError::LossOfPrecision),
                    Err(_) => unreachable!(),
                }
            }
        }
    };
}
impl_from_fbig_for_float!(f32, convert_to_f32);
impl_from_fbig_for_float!(f64, convert_to_f64);
