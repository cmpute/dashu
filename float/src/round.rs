//! Traits and implementations for rounding during operations.

use core::cmp::Ordering;
use core::ops::{Add, AddAssign};
use dashu_base::{AbsOrd, Approximation, BitTest, EstimatedLog2, Sign, Signed};
use dashu_int::{IBig, UBig, Word};

use crate::FBig;

/// Built-in rounding modes of the floating numbers.
///
/// # Rounding Error
///
/// For different rounding modes, the [Rounding] error
/// in the output of operations tells the error range, as described in
/// the table below.
///
/// | Mode     | Rounding | Error (truth - estimation) Range |
/// |----------|----------|----------------------------------|
/// | Zero     | NoOp     | `(-1 ulp 0)` or `(0, 1 ulp)`*    |
/// | Away     | AddOne   | `(-1 ulp, 0)`                    |
/// | Away     | SubOne   | `(0, 1 ulp)`                     |
/// | Down     | SubOne   | `(0, 1 ulp)`                     |
/// | Up       | AddOne   | `(-1 ulp, 0)`                    |
/// | HalfAway | AddOne   | `[-1/2 ulp, 0)`                  |
/// | HalfAway | NoOp     | `(-1/2 ulp, 1/2 ulp)`            |
/// | HalfAway | SubOne   | `(0, 1/2 ulp]`                   |
/// | HalfEven | AddOne   | `[-1/2 ulp, 0)`                  |
/// | HalfEven | NoOp     | `[-1/2 ulp, 1/2 ulp]`            |
/// | HalfEven | SubOne   | `(0, 1/2 ulp]`                   |
///
/// *: Dependends on the sign of the result
///
pub mod mode {
    /// Round toward 0 (default mode for binary float)
    #[derive(Clone, Copy)]
    pub struct Zero;

    /// Round away from 0
    #[derive(Clone, Copy)]
    pub struct Away;

    /// Round toward +∞
    #[derive(Clone, Copy)]
    pub struct Up;

    /// Round toward -∞
    #[derive(Clone, Copy)]
    pub struct Down;

    /// Round to the nearest value, ties are rounded to an even value.
    #[derive(Clone, Copy)]
    pub struct HalfEven;

    /// Round to the nearest value, ties away from zero (default mode for decimal float)
    #[derive(Clone, Copy)]
    pub struct HalfAway;
}

/// The adjustment of a rounding operation
///
/// This enum represents the adjustment applied to the truncated significand
/// (`NoOp = 0`, `AddOne = +1`, `SubOne = -1`), **not** the direction of the error
/// relative to the true value.
///
/// See [the `mode` module][mode] for the corresponding error bounds.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Rounding {
    /// No adjustment
    NoOp,

    /// Add one
    AddOne,

    /// Subtract one
    SubOne,
}

/// A type representing float operation result
///
/// If the operation result is inexact, the adjustment from the final rounding
/// will be returned along with the result.
pub type Rounded<T> = Approximation<T, Rounding>;

/// A trait describing the rounding strategy
pub trait Round: Copy {
    /// The rounding operation that rounds to an opposite direction
    type Reverse: Round;

    /// Whether this mode rounds toward negative infinity (IEEE roundTowardNegative).
    /// Used to determine the sign of a zero produced by exact cancellation: per IEEE 754,
    /// `x + (-x)` yields `-0` only under roundTowardNegative, `+0` otherwise.
    const IS_ROUND_TOWARD_NEGATIVE: bool;

    /// Calculate the rounding of the number (integer + rem), assuming rem != 0 and |rem| < 1.
    /// `low_half_test` should tell |rem|.cmp(0.5)
    ///
    /// Implementations must decide from the sign of `integer` alone (plus, when
    /// `low_half_test` returns `Equal`, its parity via `bit(0)`) — some callers
    /// (e.g. the remainder kernel) pass a small stand-in carrying only those bits
    /// of a much larger integer.
    fn round_low_part<F: FnOnce() -> Ordering>(
        integer: &IBig,
        low_sign: Sign,
        low_half_test: F,
    ) -> Rounding;

    /// Calculate the rounding of the number (integer + fract / X^precision),
    /// assuming |fract| / X^precision < 1. Return the adjustment.
    #[inline]
    fn round_fract<const B: Word>(integer: &IBig, fract: IBig, precision: usize) -> Rounding {
        // this assertion is costly, so only check in debug mode.
        // Verify the precondition |fract| < B^precision *without* materializing B^precision:
        // for a sparse sticky tail produced by aligned subtraction, `precision` is the
        // exponent gap and can be astronomically large, so building B^precision (the old
        // check) exhausts memory in debug builds. Use log2 bounds instead, and only flag a
        // *proven* violation so a valid input never trips the assertion.
        debug_assert!({
            let (lb, _ub) = fract.log2_bounds(); // bounds on log2|fract| (−inf when fract == 0)
            let (_b_lb, b_ub) = B.log2_bounds();
            // certain violation (|fract| >= B^precision) only when lb >= precision * b_ub
            lb < b_ub * precision as f32
        });

        if fract.is_zero() {
            return Rounding::NoOp;
        }
        let (fsign, fmag) = fract.into_parts();

        let test = || {
            // first use the estimated log2 to do coarse comparison, then do the exact comparison
            let (lb, ub) = fmag.log2_bounds();
            let (b_lb, b_ub) = B.log2_bounds();

            // 0.999 and 1.001 are used here to prevent the influence of the precision loss of the multiplcations
            if lb + 0.999 > b_ub * precision as f32 {
                Ordering::Greater
            } else if ub + 1.001 < b_lb * precision as f32 {
                Ordering::Less
            } else {
                (fmag << 1).cmp(&UBig::from_word(B).pow(precision))
            }
        };
        Self::round_low_part::<_>(integer, fsign, test)
    }

    /// Calculate the rounding of the number (integer + numerator / denominator),
    /// assuming |numerator / denominator| < 1. Return the adjustment.
    #[inline]
    fn round_ratio(integer: &IBig, num: IBig, den: &IBig) -> Rounding {
        assert!(!den.is_zero() && num.abs_cmp(den).is_le());

        if num.is_zero() {
            return Rounding::NoOp;
        }
        let (nsign, nmag) = num.into_parts();
        Self::round_low_part::<_>(integer, nsign * den.sign(), || {
            if den.is_positive() {
                IBig::from(nmag << 1).cmp(den)
            } else {
                den.cmp(&-(nmag << 1))
            }
        })
    }
}

/// A trait providing the function to retrieve the error bounds of the rounded value.
pub trait ErrorBounds: Round {
    /// Given a floating point number `f`, the output (L, R, incl_L, incl_R) represents the relative
    /// error range with left bound `f - L` and right bound `f + R`. The two boolean values `incl_L`
    /// and `incl_R` represents whether the bounds `f - L` and `f + R` are inclusive respectively.
    ///
    /// The interval is the preimage of `f`: every real in it rounds to `f` under the mode, and it
    /// reaches as far as the rounding boundaries next to `f`. A directed mode takes the whole gap
    /// to the neighbor it rounds away from and a nearest mode half of each gap — which is why the
    /// gap toward zero is one power of the base shorter at a power of the base.
    ///
    /// When the input number has unlimited precision, the output must be (ZERO, ZERO, true, true).
    fn error_bounds<const B: Word>(f: &FBig<Self, B>)
        -> (FBig<Self, B>, FBig<Self, B>, bool, bool);
}

impl Round for mode::Zero {
    type Reverse = mode::Away;
    const IS_ROUND_TOWARD_NEGATIVE: bool = false;

    #[inline]
    fn round_low_part<F: FnOnce() -> Ordering>(
        integer: &IBig,
        low_sign: Sign,
        _low_half_test: F,
    ) -> Rounding {
        if integer.is_zero() {
            return Rounding::NoOp;
        }
        match (integer.sign(), low_sign) {
            (Sign::Positive, Sign::Positive) | (Sign::Negative, Sign::Negative) => Rounding::NoOp,
            (Sign::Positive, Sign::Negative) => Rounding::SubOne,
            (Sign::Negative, Sign::Positive) => Rounding::AddOne,
        }
    }
}

/// The gaps from a nonzero `f` of limited precision to its two neighbors, `(f − pred f, succ f − f)`.
///
/// Both are `ulp(f)` for an ordinary value. They differ at a power of the base — the value whose
/// normalized significand is `1`: the numbers just below `B^e` carry one more digit at a lower
/// exponent, so the gap crossing that boundary — the one toward zero, for either sign — is
/// `ulp(f)/B`. (At unlimited precision there is no neighbor; the callers answer before consulting
/// this.)
fn neighbor_gaps<M: Round, const B: Word>(f: &FBig<M, B>) -> (FBig<M, B>, FBig<M, B>) {
    let ulp = f.ulp();
    let inward = if f.repr.significand.abs_cmp(&UBig::ONE).is_eq() {
        let mut repr = ulp.repr.clone();
        repr.exponent = repr.exponent.saturating_sub(1);
        FBig::new(repr, f.context)
    } else {
        ulp.clone()
    };
    if f.repr().sign() == Sign::Positive {
        (inward, ulp)
    } else {
        (ulp, inward)
    }
}

/// Half of a gap from [`neighbor_gaps`]: the rounding boundary in the middle of it, with the base
/// halved together with the exponent. The halving rounds up: for an odd base the boundary
/// `B^e/2` is not representable, and rounding it down would leave out the representable values
/// just below it, which do round to `f`.
fn half_gap<M: Round, const B: Word>(gap: &FBig<M, B>) -> FBig<M, B> {
    let mut half = gap.clone();
    half.repr.exponent = half.repr.exponent.saturating_sub(1);
    half.repr.significand = UBig::from_word((B + 1) / 2).into(); // ceil division
    half
}

impl ErrorBounds for mode::Zero {
    #[inline]
    fn error_bounds<const B: Word>(
        f: &FBig<Self, B>,
    ) -> (FBig<Self, B>, FBig<Self, B>, bool, bool) {
        if f.precision() == 0 {
            (FBig::ZERO, FBig::ZERO, true, true)
        } else if f.repr().is_pos_zero() {
            // `+0` is the canonical zero: its error interval is the full symmetric "rounds to
            // zero" range (−ulp, +ulp). `-0` deliberately does NOT match here — it carries a
            // sign (a distinct rounding target, produced by roundTowardNegative cancellation,
            // `sqrt(−0)`, `1/−inf`, …), so it falls through to the sign arm for its one-sided
            // preimage. (`+0` and `-0` are the same value; this split is about which values
            // round *to* each signed-zero target under this directed mode.)
            (f.ulp(), f.ulp(), false, false)
        } else {
            // toward zero: the values that round to `f` reach from the neighbor beyond it in the
            // direction of zero, up to `f` itself
            let (below, above) = neighbor_gaps(f);
            match f.repr().sign() {
                Sign::Positive => (FBig::ZERO, above, true, false),
                Sign::Negative => (below, FBig::ZERO, false, true),
            }
        }
    }
}

impl Round for mode::Away {
    type Reverse = mode::Zero;
    const IS_ROUND_TOWARD_NEGATIVE: bool = false;

    #[inline]
    fn round_low_part<F: FnOnce() -> Ordering>(
        integer: &IBig,
        low_sign: Sign,
        _low_half_test: F,
    ) -> Rounding {
        if integer.is_zero() {
            match low_sign {
                Sign::Positive => Rounding::AddOne,
                Sign::Negative => Rounding::SubOne,
            }
        } else {
            match (integer.sign(), low_sign) {
                (Sign::Positive, Sign::Positive) => Rounding::AddOne,
                (Sign::Negative, Sign::Negative) => Rounding::SubOne,
                (Sign::Positive, Sign::Negative) | (Sign::Negative, Sign::Positive) => {
                    Rounding::NoOp
                }
            }
        }
    }
}

impl ErrorBounds for mode::Away {
    #[inline]
    fn error_bounds<const B: Word>(
        f: &FBig<Self, B>,
    ) -> (FBig<Self, B>, FBig<Self, B>, bool, bool) {
        if f.precision() == 0 {
            // Unlimited precision → exact value, so the error range is zero (ErrorBounds contract).
            // This must be tested before the sign arms, which would otherwise return a nonzero ulp
            // for `-0` (and any other precision-0 value).
            (FBig::ZERO, FBig::ZERO, true, true)
        } else {
            // away from zero: from `f` up to (not including) the neighbor beyond it
            let (below, above) = neighbor_gaps(f);
            match f.repr().sign() {
                Sign::Positive => (below, FBig::ZERO, false, true),
                Sign::Negative => (FBig::ZERO, above, true, false),
            }
        }
    }
}

impl Round for mode::Down {
    type Reverse = mode::Up;
    const IS_ROUND_TOWARD_NEGATIVE: bool = true;

    #[inline]
    fn round_low_part<F: FnOnce() -> Ordering>(
        _integer: &IBig,
        low_sign: Sign,
        _low_half_test: F,
    ) -> Rounding {
        // -1 if fract < 0, otherwise 0
        if low_sign == Sign::Negative {
            Rounding::SubOne
        } else {
            Rounding::NoOp
        }
    }
}

impl ErrorBounds for mode::Down {
    #[inline]
    fn error_bounds<const B: Word>(
        f: &FBig<Self, B>,
    ) -> (FBig<Self, B>, FBig<Self, B>, bool, bool) {
        let (_, above) = neighbor_gaps(f);
        (FBig::ZERO, above, true, false)
    }
}

impl Round for mode::Up {
    type Reverse = mode::Down;
    const IS_ROUND_TOWARD_NEGATIVE: bool = false;

    #[inline]
    fn round_low_part<F: FnOnce() -> Ordering>(
        _integer: &IBig,
        low_sign: Sign,
        _low_half_test: F,
    ) -> Rounding {
        // +1 if fract > 0, otherwise 0
        if low_sign == Sign::Positive {
            Rounding::AddOne
        } else {
            Rounding::NoOp
        }
    }
}

impl ErrorBounds for mode::Up {
    #[inline]
    fn error_bounds<const B: Word>(
        f: &FBig<Self, B>,
    ) -> (FBig<Self, B>, FBig<Self, B>, bool, bool) {
        let (below, _) = neighbor_gaps(f);
        (below, FBig::ZERO, false, true)
    }
}

impl Round for mode::HalfAway {
    type Reverse = Self;
    const IS_ROUND_TOWARD_NEGATIVE: bool = false;

    #[inline]
    fn round_low_part<F: FnOnce() -> Ordering>(
        integer: &IBig,
        low_sign: Sign,
        low_half_test: F,
    ) -> Rounding {
        match low_half_test() {
            // |rem| < 1/2
            Ordering::Less => Rounding::NoOp,
            // |rem| = 1/2
            Ordering::Equal => {
                // +1 if integer and rem >= 0, -1 if integer and rem <= 0
                if integer >= &IBig::ZERO && low_sign == Sign::Positive {
                    Rounding::AddOne
                } else if integer <= &IBig::ZERO && low_sign == Sign::Negative {
                    Rounding::SubOne
                } else {
                    Rounding::NoOp
                }
            }
            // |rem| > 1/2
            Ordering::Greater => {
                // +1 if rem > 0, -1 if rem < 0
                match low_sign {
                    Sign::Positive => Rounding::AddOne,
                    Sign::Negative => Rounding::SubOne,
                }
            }
        }
    }
}

impl ErrorBounds for mode::HalfAway {
    #[inline]
    fn error_bounds<const B: Word>(
        f: &FBig<Self, B>,
    ) -> (FBig<Self, B>, FBig<Self, B>, bool, bool) {
        if f.precision() == 0 {
            return (FBig::ZERO, FBig::ZERO, true, true);
        }

        let (below, above) = neighbor_gaps(f);
        let (half_below, half_above) = (half_gap(&below), half_gap(&above));

        let (incl_l, incl_r) = if f.repr.is_pos_zero() {
            // `+0` is the canonical zero with the symmetric half-ulp interval on both sides.
            // `-0` intentionally falls through: it carries a sign (a distinct rounding target),
            // so it takes the sign-specific one-sided interval from the arms below. See
            // `mode::Zero::error_bounds` for the same `+0`/`-0` split.
            (false, false)
        } else if f.repr.sign() == Sign::Negative {
            (false, true)
        } else {
            (true, false)
        };
        (half_below, half_above, incl_l, incl_r)
    }
}

impl Round for mode::HalfEven {
    type Reverse = Self;
    const IS_ROUND_TOWARD_NEGATIVE: bool = false;

    #[inline]
    fn round_low_part<F: FnOnce() -> Ordering>(
        integer: &IBig,
        low_sign: Sign,
        low_half_test: F,
    ) -> Rounding {
        match low_half_test() {
            // |rem| < 1/2
            Ordering::Less => Rounding::NoOp,
            // |rem| = 1/2
            Ordering::Equal => {
                // if integer is odd, +1 if rem > 0, -1 if rem < 0
                if integer.bit(0) {
                    match low_sign {
                        Sign::Positive => Rounding::AddOne,
                        Sign::Negative => Rounding::SubOne,
                    }
                } else {
                    Rounding::NoOp
                }
            }
            // |rem| > 1/2
            Ordering::Greater => {
                // +1 if rem > 0, -1 if rem < 0
                match low_sign {
                    Sign::Positive => Rounding::AddOne,
                    Sign::Negative => Rounding::SubOne,
                }
            }
        }
    }
}

impl ErrorBounds for mode::HalfEven {
    #[inline]
    fn error_bounds<const B: Word>(
        f: &FBig<Self, B>,
    ) -> (FBig<Self, B>, FBig<Self, B>, bool, bool) {
        if f.precision() == 0 {
            return (FBig::ZERO, FBig::ZERO, true, true);
        }

        let (below, above) = neighbor_gaps(f);
        let (half_below, half_above) = (half_gap(&below), half_gap(&above));

        // `-0` carries a sign (a distinct rounding target), so it takes the one-sided (Negative)
        // interval and `+0` the symmetric open one, matching `mode::HalfAway::error_bounds`. The
        // nonzero values follow the round-to-even rule: a tie goes to the even `precision`-digit
        // significand, which is the stored one padded with zeros to the precision — even as soon
        // as the base is even and there is padding.
        let (incl_l, incl_r) = if f.repr.is_neg_zero() {
            (false, true)
        } else if f.repr.is_pos_zero() {
            (false, false)
        } else {
            let padded_even = B % 2 == 0 && f.repr.digits() < f.precision();
            let incl = padded_even || !f.repr.significand.bit(0);
            (incl, incl)
        };
        (half_below, half_above, incl_l, incl_r)
    }
}

impl Add<Rounding> for IBig {
    type Output = IBig;
    #[inline]
    fn add(self, rhs: Rounding) -> Self::Output {
        match rhs {
            Rounding::NoOp => self,
            Rounding::AddOne => self + IBig::ONE,
            Rounding::SubOne => self - IBig::ONE,
        }
    }
}

impl Add<Rounding> for &IBig {
    type Output = IBig;
    #[inline]
    fn add(self, rhs: Rounding) -> Self::Output {
        match rhs {
            Rounding::NoOp => self.clone(),
            Rounding::AddOne => self + IBig::ONE,
            Rounding::SubOne => self - IBig::ONE,
        }
    }
}

impl AddAssign<Rounding> for IBig {
    #[inline]
    fn add_assign(&mut self, rhs: Rounding) {
        match rhs {
            Rounding::NoOp => {}
            Rounding::AddOne => *self += IBig::ONE,
            Rounding::SubOne => *self -= IBig::ONE,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use super::{mode::*, Rounding::*};

    #[test]
    fn test_from_fract() {
        #[rustfmt::skip]
        fn test_all_rounding<const B: Word, const D: usize>(
            input: &(i32, i32, Rounding, Rounding, Rounding, Rounding, Rounding, Rounding),
        ) {
            let (value, fract, rnd_zero, rnd_away, rnd_up, rnd_down, rnd_halfeven, rnd_halfaway) = *input;
            let (value, fract) = (IBig::from(value), IBig::from(fract));
            assert_eq!(Zero::round_fract::<B>(&value, fract.clone(), D), rnd_zero);
            assert_eq!(Away::round_fract::<B>(&value, fract.clone(), D), rnd_away);
            assert_eq!(Up::round_fract::<B>(&value, fract.clone(), D), rnd_up);
            assert_eq!(Down::round_fract::<B>(&value, fract.clone(), D), rnd_down);
            assert_eq!(HalfEven::round_fract::<B>(&value, fract.clone(), D), rnd_halfeven);
            assert_eq!(HalfAway::round_fract::<B>(&value, fract, D), rnd_halfaway);
        }

        // cases for radix = 2, 2 digit fraction
        #[rustfmt::skip]
        let binary_cases = [
            // (integer value, fraction part, roundings...)
            // Mode: Zero  , Away  , Up    , Down  , HEven,  HAway
            ( 0,  3, NoOp  , AddOne, AddOne, NoOp  , AddOne, AddOne),
            ( 0,  2, NoOp  , AddOne, AddOne, NoOp  , NoOp  , AddOne),
            ( 0,  1, NoOp  , AddOne, AddOne, NoOp  , NoOp  , NoOp  ),
            ( 0,  0, NoOp  , NoOp  , NoOp  , NoOp  , NoOp  , NoOp  ),
            ( 0, -1, NoOp  , SubOne, NoOp  , SubOne, NoOp  , NoOp  ),
            ( 0, -2, NoOp  , SubOne, NoOp  , SubOne, NoOp  , SubOne),
            ( 0, -3, NoOp  , SubOne, NoOp  , SubOne, SubOne, SubOne),
            ( 1,  3, NoOp  , AddOne, AddOne, NoOp  , AddOne, AddOne),
            ( 1,  2, NoOp  , AddOne, AddOne, NoOp  , AddOne, AddOne),
            ( 1,  1, NoOp  , AddOne, AddOne, NoOp  , NoOp  , NoOp  ),
            ( 1,  0, NoOp  , NoOp  , NoOp  , NoOp  , NoOp  , NoOp  ),
            ( 1, -1, SubOne, NoOp  , NoOp  , SubOne, NoOp  , NoOp  ),
            ( 1, -2, SubOne, NoOp  , NoOp  , SubOne, SubOne, NoOp  ),
            ( 1, -3, SubOne, NoOp  , NoOp  , SubOne, SubOne, SubOne),
            (-1,  3, AddOne, NoOp  , AddOne, NoOp  , AddOne, AddOne),
            (-1,  2, AddOne, NoOp  , AddOne, NoOp  , AddOne, NoOp  ),
            (-1,  1, AddOne, NoOp  , AddOne, NoOp  , NoOp  , NoOp  ),
            (-1,  0, NoOp  , NoOp  , NoOp  , NoOp  , NoOp  , NoOp  ),
            (-1, -1, NoOp  , SubOne, NoOp  , SubOne, NoOp  , NoOp  ),
            (-1, -2, NoOp  , SubOne, NoOp  , SubOne, SubOne, SubOne),
            (-1, -3, NoOp  , SubOne, NoOp  , SubOne, SubOne, SubOne),
        ];
        binary_cases.iter().for_each(test_all_rounding::<2, 2>);

        // cases for radix = 3, 1 digit fraction
        #[rustfmt::skip]
        let tenary_cases = [
            // (integer value, fraction part, roundings...)
            // Mode: Zero,   Away  , Up    , Down  , HEven , HAway
            ( 0,  2, NoOp,   AddOne, AddOne, NoOp  , AddOne, AddOne),
            ( 0,  1, NoOp,   AddOne, AddOne, NoOp  , NoOp  , NoOp  ),
            ( 0,  0, NoOp,   NoOp  , NoOp  , NoOp  , NoOp  , NoOp  ),
            ( 0, -1, NoOp,   SubOne, NoOp  , SubOne, NoOp  , NoOp  ),
            ( 0, -2, NoOp,   SubOne, NoOp  , SubOne, SubOne, SubOne),
            ( 1,  2, NoOp,   AddOne, AddOne, NoOp  , AddOne, AddOne),
            ( 1,  1, NoOp,   AddOne, AddOne, NoOp  , NoOp  , NoOp  ),
            ( 1,  0, NoOp,   NoOp  , NoOp  , NoOp  , NoOp  , NoOp  ),
            ( 1, -1, SubOne, NoOp  , NoOp  , SubOne, NoOp  , NoOp  ),
            ( 1, -2, SubOne, NoOp  , NoOp  , SubOne, SubOne, SubOne),
            (-1,  2, AddOne, NoOp  , AddOne, NoOp  , AddOne, AddOne),
            (-1,  1, AddOne, NoOp  , AddOne, NoOp  , NoOp  , NoOp  ),
            (-1,  0, NoOp,   NoOp  , NoOp  , NoOp  , NoOp  , NoOp  ),
            (-1, -1, NoOp,   SubOne, NoOp  , SubOne, NoOp  , NoOp  ),
            (-1, -2, NoOp,   SubOne, NoOp  , SubOne, SubOne, SubOne),
        ];
        tenary_cases.iter().for_each(test_all_rounding::<3, 1>);

        // cases for radix = 10, 1 digit fraction
        #[rustfmt::skip]
        let decimal_cases = [
            // (integer value, fraction part, roundings...)
            // Mode: Zero  , Away  , Up    , Down  , HEven , HAway
            ( 0,  7, NoOp  , AddOne, AddOne, NoOp  , AddOne, AddOne),
            ( 0,  5, NoOp  , AddOne, AddOne, NoOp  , NoOp  , AddOne),
            ( 0,  2, NoOp  , AddOne, AddOne, NoOp  , NoOp  , NoOp  ),
            ( 0,  0, NoOp  , NoOp  , NoOp  , NoOp  , NoOp  , NoOp  ),
            ( 0, -2, NoOp  , SubOne, NoOp  , SubOne, NoOp  , NoOp  ),
            ( 0, -5, NoOp  , SubOne, NoOp  , SubOne, NoOp  , SubOne),
            ( 0, -7, NoOp  , SubOne, NoOp  , SubOne, SubOne, SubOne),
            ( 1,  7, NoOp  , AddOne, AddOne, NoOp  , AddOne, AddOne),
            ( 1,  5, NoOp  , AddOne, AddOne, NoOp  , AddOne, AddOne),
            ( 1,  2, NoOp  , AddOne, AddOne, NoOp  , NoOp  , NoOp  ),
            ( 1,  0, NoOp  , NoOp  , NoOp  , NoOp  , NoOp  , NoOp  ),
            ( 1, -2, SubOne, NoOp  , NoOp  , SubOne, NoOp  , NoOp  ),
            ( 1, -5, SubOne, NoOp  , NoOp  , SubOne, SubOne, NoOp  ),
            ( 1, -7, SubOne, NoOp  , NoOp  , SubOne, SubOne, SubOne),
            (-1,  7, AddOne, NoOp  , AddOne, NoOp  , AddOne, AddOne),
            (-1,  5, AddOne, NoOp  , AddOne, NoOp  , AddOne, NoOp  ),
            (-1,  2, AddOne, NoOp  , AddOne, NoOp  , NoOp  , NoOp  ),
            (-1,  0, NoOp  , NoOp  , NoOp  , NoOp  , NoOp  , NoOp  ),
            (-1, -2, NoOp  , SubOne, NoOp  , SubOne, NoOp  , NoOp  ),
            (-1, -5, NoOp  , SubOne, NoOp  , SubOne, SubOne, SubOne),
            (-1, -7, NoOp  , SubOne, NoOp  , SubOne, SubOne, SubOne),
        ];
        decimal_cases.iter().for_each(test_all_rounding::<10, 1>);
    }

    #[test]
    fn test_from_ratio() {
        #[rustfmt::skip]
        fn test_all_rounding(
            input: &(i32, i32, i32, Rounding, Rounding, Rounding, Rounding, Rounding, Rounding),
        ) {
            let (value, num, den, rnd_zero, rnd_away, rnd_up, rnd_down, rnd_halfeven, rnd_halfaway) = *input;
            let (value, num, den) = (IBig::from(value), IBig::from(num), IBig::from(den));
            assert_eq!(Zero::round_ratio(&value, num.clone(), &den), rnd_zero);
            assert_eq!(Away::round_ratio(&value, num.clone(), &den), rnd_away);
            assert_eq!(Up::round_ratio(&value, num.clone(), &den), rnd_up);
            assert_eq!(Down::round_ratio(&value, num.clone(), &den), rnd_down);
            assert_eq!(HalfEven::round_ratio(&value, num.clone(), &den), rnd_halfeven);
            assert_eq!(HalfAway::round_ratio(&value, num, &den), rnd_halfaway);
        }

        // cases for radix = 2, 2 digit fraction
        #[rustfmt::skip]
        let test_cases = [
            // (integer value, mumerator, denominator, roundings...)
            // Mode:     Zero  , Away  , Up    , Down  , HEven , HAway
            ( 0,  0,  2, NoOp  , NoOp  , NoOp  , NoOp  , NoOp  , NoOp  ),
            ( 0,  1,  2, NoOp  , AddOne, AddOne, NoOp  , NoOp  , AddOne),
            ( 0, -1,  2, NoOp  , SubOne, NoOp  , SubOne, NoOp  , SubOne),
            ( 0,  0, -2, NoOp  , NoOp  , NoOp  , NoOp  , NoOp  , NoOp  ),
            ( 0,  1, -2, NoOp  , SubOne, NoOp  , SubOne, NoOp  , SubOne),
            ( 0, -1, -2, NoOp  , AddOne, AddOne, NoOp  , NoOp  , AddOne),
            ( 1,  0,  2, NoOp  , NoOp  , NoOp  , NoOp  , NoOp  , NoOp  ),
            ( 1,  1,  2, NoOp  , AddOne, AddOne, NoOp  , AddOne, AddOne),
            ( 1, -1,  2, SubOne, NoOp  , NoOp  , SubOne, SubOne, NoOp  ),
            ( 1,  0, -2, NoOp  , NoOp  , NoOp  , NoOp  , NoOp  , NoOp  ),
            ( 1,  1, -2, SubOne, NoOp  , NoOp  , SubOne, SubOne, NoOp  ),
            ( 1, -1, -2, NoOp  , AddOne, AddOne, NoOp  , AddOne, AddOne),
            (-1,  0,  2, NoOp  , NoOp  , NoOp  , NoOp  , NoOp  , NoOp  ),
            (-1,  1,  2, AddOne, NoOp  , AddOne, NoOp  , AddOne, NoOp  ),
            (-1, -1,  2, NoOp  , SubOne, NoOp  , SubOne, SubOne, SubOne),
            (-1,  0, -2, NoOp  , NoOp  , NoOp  , NoOp  , NoOp  , NoOp  ),
            (-1,  1, -2, NoOp  , SubOne, NoOp  , SubOne, SubOne, SubOne),
            (-1, -1, -2, AddOne, NoOp  , AddOne, NoOp  , AddOne, NoOp  ),

            ( 0, -2,  3, NoOp  , SubOne, NoOp  , SubOne, SubOne, SubOne),
            ( 0, -1,  3, NoOp  , SubOne, NoOp  , SubOne, NoOp  , NoOp  ),
            ( 0,  0,  3, NoOp  , NoOp  , NoOp  , NoOp  , NoOp  , NoOp  ),
            ( 0,  1,  3, NoOp  , AddOne, AddOne, NoOp  , NoOp  , NoOp  ),
            ( 0,  2,  3, NoOp  , AddOne, AddOne, NoOp  , AddOne, AddOne),
            ( 0, -2, -3, NoOp  , AddOne, AddOne, NoOp  , AddOne, AddOne),
            ( 0, -1, -3, NoOp  , AddOne, AddOne, NoOp  , NoOp  , NoOp  ),
            ( 0,  0, -3, NoOp  , NoOp  , NoOp  , NoOp  , NoOp  , NoOp  ),
            ( 0,  1, -3, NoOp  , SubOne, NoOp  , SubOne, NoOp  , NoOp  ),
            ( 0,  2, -3, NoOp  , SubOne, NoOp  , SubOne, SubOne, SubOne),
            ( 1, -2,  3, SubOne, NoOp  , NoOp  , SubOne, SubOne, SubOne),
            ( 1, -1,  3, SubOne, NoOp  , NoOp  , SubOne, NoOp  , NoOp  ),
            ( 1,  0,  3, NoOp  , NoOp  , NoOp  , NoOp  , NoOp  , NoOp  ),
            ( 1,  1,  3, NoOp  , AddOne, AddOne, NoOp  , NoOp  , NoOp  ),
            ( 1,  2,  3, NoOp  , AddOne, AddOne, NoOp  , AddOne, AddOne),
            ( 1, -2, -3, NoOp  , AddOne, AddOne, NoOp  , AddOne, AddOne),
            ( 1, -1, -3, NoOp  , AddOne, AddOne, NoOp  , NoOp  , NoOp  ),
            ( 1,  0, -3, NoOp  , NoOp  , NoOp  , NoOp  , NoOp  , NoOp  ),
            ( 1,  1, -3, SubOne, NoOp  , NoOp  , SubOne, NoOp  , NoOp  ),
            ( 1,  2, -3, SubOne, NoOp  , NoOp  , SubOne, SubOne, SubOne),
            (-1, -2,  3, NoOp  , SubOne, NoOp  , SubOne, SubOne, SubOne),
            (-1, -1,  3, NoOp  , SubOne, NoOp  , SubOne, NoOp  , NoOp  ),
            (-1,  0,  3, NoOp  , NoOp  , NoOp  , NoOp  , NoOp  , NoOp  ),
            (-1,  1,  3, AddOne, NoOp  , AddOne, NoOp  , NoOp  , NoOp  ),
            (-1,  2,  3, AddOne, NoOp  , AddOne, NoOp  , AddOne, AddOne),
            (-1, -2, -3, AddOne, NoOp  , AddOne, NoOp  , AddOne, AddOne),
            (-1, -1, -3, AddOne, NoOp  , AddOne, NoOp  , NoOp  , NoOp  ),
            (-1,  0, -3, NoOp  , NoOp  , NoOp  , NoOp  , NoOp  , NoOp  ),
            (-1,  1, -3, NoOp  , SubOne, NoOp  , SubOne, NoOp  , NoOp  ),
            (-1,  2, -3, NoOp  , SubOne, NoOp  , SubOne, SubOne, SubOne),
        ];
        test_cases.iter().for_each(test_all_rounding);
    }

    // The preimage of a power of the base stops one narrow gap short toward zero — the values
    // below `B^e` are spaced `ulp/B` apart — and half a narrow gap short for the nearest modes.
    #[test]
    fn test_error_bounds_at_a_power_of_the_base() {
        // (L, R, incl_L, incl_R) of the three-digit value `sig × 10^exp`, the bounds as
        // `(significand, exponent)`
        fn check<R: ErrorBounds>(
            sig: i32,
            exp: isize,
            expected: [(i32, isize); 2],
            incl: (bool, bool),
        ) {
            let f = FBig::<R, 10>::new(crate::Repr::new(sig.into(), exp), crate::Context::new(3));
            let (l, r, incl_l, incl_r) = R::error_bounds::<10>(&f);
            let parts = |x: &FBig<R, 10>| {
                let repr = x.repr();
                (i32::try_from(repr.significand.clone()).unwrap(), repr.exponent)
            };
            assert_eq!([parts(&l), parts(&r)], expected);
            assert_eq!((incl_l, incl_r), incl);
        }

        // 1.00: the gaps are 0.001 below and 0.01 above
        check::<mode::Zero>(100, -2, [(0, 0), (1, -2)], (true, false));
        check::<mode::Down>(100, -2, [(0, 0), (1, -2)], (true, false));
        check::<mode::Up>(100, -2, [(1, -3), (0, 0)], (false, true));
        check::<mode::Away>(100, -2, [(1, -3), (0, 0)], (false, true));
        check::<mode::HalfEven>(100, -2, [(5, -4), (5, -3)], (true, true));
        check::<mode::HalfAway>(100, -2, [(5, -4), (5, -3)], (true, false));
        // −1.00: 0.01 below and 0.001 above
        check::<mode::Zero>(-100, -2, [(1, -2), (0, 0)], (false, true));
        check::<mode::Down>(-100, -2, [(0, 0), (1, -3)], (true, false));
        check::<mode::Up>(-100, -2, [(1, -2), (0, 0)], (false, true));
        check::<mode::Away>(-100, -2, [(0, 0), (1, -3)], (true, false));
        check::<mode::HalfEven>(-100, -2, [(5, -3), (5, -4)], (true, true));
        check::<mode::HalfAway>(-100, -2, [(5, -3), (5, -4)], (false, true));
        // 1.01: the gaps are 0.01 on both sides, and a tie moves on from the odd significand
        check::<mode::Up>(101, -2, [(1, -2), (0, 0)], (false, true));
        check::<mode::HalfEven>(101, -2, [(5, -3), (5, -3)], (false, false));
        check::<mode::HalfAway>(101, -2, [(5, -3), (5, -3)], (true, false));
        // a short significand that is no power of the base keeps the ordinary gaps: 2.00 and
        // 1.02 have 0.01 on both sides
        check::<mode::Up>(2, 0, [(1, -2), (0, 0)], (false, true));
        check::<mode::Up>(102, -2, [(1, -2), (0, 0)], (false, true));

        // 1.52 keeps both ties, and so does 1.50, whose stored `15` is padded with an even digit
        check::<mode::HalfEven>(152, -2, [(5, -3), (5, -3)], (true, true));
        check::<mode::HalfEven>(15, -1, [(5, -3), (5, -3)], (true, true));
        check::<mode::HalfAway>(15, -1, [(5, -3), (5, -3)], (true, false));
    }
}
