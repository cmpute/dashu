use crate::{
    error::{assert_finite_operands, FpError, FpResult},
    fbig::FBig,
    helper_macros,
    repr::{rounded_to_repr, Context, Repr, Word},
    round::{Round, Rounded},
    utils::{digit_len, shl_digits, shl_digits_in_place, split_digits, split_digits_ref},
};
use core::{
    cmp::Ordering,
    ops::{Add, AddAssign, Sub, SubAssign},
};

use dashu_base::Sign::{self, *};
use dashu_base::{AbsOrd, BitTest, EstimatedLog2, UnsignedAbs};
use dashu_int::{IBig, UBig};

/// Whether `|value| == B^(precision - 1)` — the smallest magnitude that still carries
/// `precision` digits in base `B`.
///
/// The caller invokes this only on an aligned `precision`-digit significand with an
/// opposite-sign nonzero low tail. Fast O(1) bit checks decide power-of-two bases outright
/// and reject almost every non-power value for even bases (like base 10, where `10^k` has
/// exact binary trailing-zero count `k`) without allocating `B^(precision - 1)`.
fn is_min_base_power<const B: Word>(value: &IBig, precision: usize) -> bool {
    if value.is_zero() || precision == 0 {
        return false;
    }
    let exp = precision - 1;
    if exp == 0 {
        return value.abs_cmp(&IBig::ONE).is_eq();
    }
    if B.is_power_of_two() {
        // B^exp = 2^(exp * bits_per_digit): a single set bit at position `bits`.
        let bits_per_digit = B.trailing_zeros() as usize;
        match exp.checked_mul(bits_per_digit) {
            Some(bits) => {
                value.trailing_zeros() == Some(bits) && bits.checked_add(1) == Some(value.bit_len())
            }
            None => false,
        }
    } else if B == 10 {
        // 10^exp has exact binary trailing-zero count `exp`, rejecting almost every value
        // before the power is computed; survivors compare against `shl_digits(1, exp)`,
        // whose base-10 path multiplies by a single precomputed double-word for the small
        // exponents that are practically reachable.
        if value.trailing_zeros() != Some(exp) {
            return false;
        }
        value.abs_cmp(&shl_digits::<10>(&IBig::ONE, exp)).is_eq()
    } else {
        // For any even base B = 2^tz * odd, B^exp has exact trailing-zero count `exp * tz`.
        let tz = B.trailing_zeros() as usize;
        if tz > 0 {
            if exp.checked_mul(tz) != value.trailing_zeros() {
                return false;
            }
        } else if value.trailing_zeros() != Some(0) {
            // Odd base: B^exp is odd.
            return false;
        }
        let (lb, ub) = B.log2_bounds();
        let est = exp as f32;
        let slack = ((exp >> 21) + 2) as f32;
        let bl = (value.bit_len() - 1) as f32; // floor(log2|value|)
        if bl < est * lb - slack || bl > est * ub + slack {
            return false;
        }
        if value.unsigned_abs() % B != 0 {
            return false;
        }
        value.abs_cmp(&shl_digits::<B>(&IBig::ONE, exp)).is_eq()
    }
}

/// Order of `ediff + digits` against `bound`, without forming the sum.
///
/// In a sum of floats the two exponents can be up to `usize::MAX` apart, and the digit position
/// of the larger operand's top — the gap plus the operand's digit count — overflows `usize`.
/// The sum is compared through its parts: `digits` alone are past a bound they exceed, and
/// otherwise the bound is lowered by `digits` and the gap alone is compared.
#[inline]
fn cmp_sum(ediff: usize, digits: usize, bound: usize) -> Ordering {
    if digits > bound {
        Ordering::Greater
    } else {
        ediff.cmp(&(bound - digits))
    }
}

/// Build a `Repr` from a cancellation result, producing `-0` (instead of `+0`) when the
/// significand is zero and the rounding mode is roundTowardNegative (IEEE 754 §6.3).
pub(crate) fn cancel_zero<R: Round, const B: Word>(sig: IBig, exp: isize) -> Repr<B> {
    if sig.is_zero() && R::IS_ROUND_TOWARD_NEGATIVE {
        Repr::neg_zero()
    } else {
        Repr::new(sig, exp)
    }
}

/// The signed zero resulting from a sum (or difference) of two *zero* operands, per
/// IEEE 754 §6.3: `x + x = x − (−x)` retains `x`'s sign, so `(−0) + (−0)` is `−0`; a sum of
/// zeros of *mixed* sign takes the sign of zero under roundTowardNegative and `+0` otherwise.
///
/// `lhs_neg` / `rhs_eff_neg` are the two operand signs, the second already carrying the
/// operation's sign (`−(−0)` is `+0`). Cancellation of *nonzero* operands goes through
/// [`cancel_zero`] instead, which needs neither sign — the operands being equal and opposite
/// already decides it.
fn zero_sum<R: Round, const B: Word>(lhs_neg: bool, rhs_eff_neg: bool) -> Repr<B> {
    let neg = match (lhs_neg, rhs_eff_neg) {
        (true, true) => true, // x + x retains x's sign
        (false, false) => false,
        _ => R::IS_ROUND_TOWARD_NEGATIVE, // mixed signs
    };
    if neg {
        Repr::neg_zero()
    } else {
        Repr::zero()
    }
}

impl<R: Round, const B: Word> Add for FBig<R, B> {
    type Output = Self;

    #[inline]
    fn add(self, rhs: Self) -> Self::Output {
        let context = Context::max(self.context, rhs.context);
        let sum = context.addsub_vv(self.repr, rhs.repr, Positive);
        FBig::new(sum.value(), context)
    }
}

impl<R: Round, const B: Word> Add<&FBig<R, B>> for FBig<R, B> {
    type Output = Self;

    #[inline]
    fn add(self, rhs: &FBig<R, B>) -> Self::Output {
        let context = Context::max(self.context, rhs.context);
        let sum = context.addsub_vr(self.repr, &rhs.repr, Positive);
        FBig::new(sum.value(), context)
    }
}

impl<R: Round, const B: Word> Add<FBig<R, B>> for &FBig<R, B> {
    type Output = FBig<R, B>;

    #[inline]
    fn add(self, rhs: FBig<R, B>) -> Self::Output {
        let context = Context::max(self.context, rhs.context);
        let sum = context.addsub_rv(&self.repr, rhs.repr, Positive);
        FBig::new(sum.value(), context)
    }
}

impl<R: Round, const B: Word> Add<&FBig<R, B>> for &FBig<R, B> {
    type Output = FBig<R, B>;

    #[inline]
    fn add(self, rhs: &FBig<R, B>) -> Self::Output {
        let context = Context::max(self.context, rhs.context);
        let sum = context.addsub_rr(&self.repr, &rhs.repr, Positive);
        FBig::new(sum.value(), context)
    }
}

impl<R: Round, const B: Word> Sub for FBig<R, B> {
    type Output = Self;

    #[inline]
    fn sub(self, rhs: Self) -> Self::Output {
        let context = Context::max(self.context, rhs.context);
        let sum = context.addsub_vv(self.repr, rhs.repr, Negative);
        FBig::new(sum.value(), context)
    }
}

impl<R: Round, const B: Word> Sub<&FBig<R, B>> for FBig<R, B> {
    type Output = Self;

    #[inline]
    fn sub(self, rhs: &FBig<R, B>) -> Self::Output {
        let context = Context::max(self.context, rhs.context);
        let sum = context.addsub_vr(self.repr, &rhs.repr, Negative);
        FBig::new(sum.value(), context)
    }
}

impl<R: Round, const B: Word> Sub<FBig<R, B>> for &FBig<R, B> {
    type Output = FBig<R, B>;

    #[inline]
    fn sub(self, rhs: FBig<R, B>) -> Self::Output {
        let context = Context::max(self.context, rhs.context);
        let sum = context.addsub_rv(&self.repr, rhs.repr, Negative);
        FBig::new(sum.value(), context)
    }
}

impl<R: Round, const B: Word> Sub<&FBig<R, B>> for &FBig<R, B> {
    type Output = FBig<R, B>;

    #[inline]
    fn sub(self, rhs: &FBig<R, B>) -> Self::Output {
        let context = Context::max(self.context, rhs.context);
        let sum = context.addsub_rr(&self.repr, &rhs.repr, Negative);
        FBig::new(sum.value(), context)
    }
}

helper_macros::impl_binop_assign_by_taking!(impl AddAssign<Self>, add_assign, add);
helper_macros::impl_binop_assign_by_taking!(impl SubAssign<Self>, sub_assign, sub);

macro_rules! impl_add_sub_primitive_with_fbig {
    ($($t:ty)*) => {$(
        helper_macros::impl_binop_with_primitive!(impl Add<$t>, add);
        helper_macros::impl_binop_assign_with_primitive!(impl AddAssign<$t>, add_assign);
        helper_macros::impl_binop_with_primitive!(impl Sub<$t>, sub);
        helper_macros::impl_binop_assign_with_primitive!(impl SubAssign<$t>, sub_assign);
    )*};
}
impl_add_sub_primitive_with_fbig!(u8 u16 u32 u64 u128 usize UBig i8 i16 i32 i64 i128 isize IBig);

impl<R: Round> Context<R> {
    /// Round sum = `significand * B ^ exponent` with the low part (value, precision).
    /// If the sum is actually from a subtraction and the low part is not zero, `is_sub` should be true.
    pub(crate) fn repr_round_sum<const B: Word>(
        &self,
        mut significand: IBig,
        mut exponent: isize,
        mut low: (IBig, usize),
        is_sub: bool,
    ) -> Rounded<Repr<B>> {
        // A zero produced by exact cancellation is -0 only under roundTowardNegative (Down),
        // +0 otherwise (IEEE 754 §6.3). A result whose exponent leaves the finite range —
        // the split exponent saturating, or the rounded significand's trailing digits
        // folding across the sentinel in `normalize` — is canonicalized to the infinity
        // (see `rounded_to_repr` for the error-mapping story).
        let neg_cancel = is_sub && R::IS_ROUND_TOWARD_NEGATIVE;
        let make_repr = |sig, exp| rounded_to_repr(sig, exp, neg_cancel);

        if !self.is_limited() {
            // short cut for unlimited precision
            return Rounded::Exact(make_repr(significand, exponent));
        }

        let rnd_precision = self.precision;

        // An astronomically-low low part — one that sits entirely below the rounding window
        // (its value under-estimates B^(low.1 − window), so no digit of it reaches the window,
        // only its sticky sign matters) — is collapsed to a unit at a bounded position. The
        // digit alignment below shifts by `low.1`, which for exponent gaps of ~10⁹+ would
        // otherwise materialize B^(low.1) digits and die on an out-of-memory allocation
        // (e.g. the two exponentials of `sinh(1e11)` sit ~5·10¹¹ digits apart). The collapse
        // is sound: both the original fraction and the unit replacement lie strictly between
        // 0 and ½ ulp (window ≥ rnd_precision + 2 ≥ 2), so every rounding mode decides
        // identically on either.
        let window = rnd_precision + 2;
        if !low.0.is_zero() && low.1 > window {
            // Sound side: proving `|low.0| < B^(low.1 − window)` from bounds needs the
            // *lower* bound of log₂B on the right — an upper bound would let a low part that
            // still reaches the window collapse. The margin absorbs the f32 slack of both
            // bound products (relative 2⁻²³ of a ~`low.1·log₂B`-sized value, i.e. up to
            // ~`low.1/2²¹` digit positions; the +64 floors it for small gaps).
            let (b_lb, _) = B.log2_bounds();
            let margin = (low.1 >> 21) + 64;
            let gap = (low.1 - window).saturating_sub(margin);
            if low.0.log2_bounds().1 < gap as f32 * b_lb {
                low = (low.0.signum(), window);
            }
        }

        // align to precision again
        let digits = digit_len::<B>(&significand);
        match digits.cmp(&rnd_precision) {
            Ordering::Equal => {}
            Ordering::Greater => {
                // Shrink if the result has more digits than desired precision
                /*
                 * lhs:         |=========0000|
                 * rhs:              |========|xxxxx|
                 * sum:        |==============|xxxxx|
                 * precision:  |<----->|
                 * shrink:     |=======|xxxxxxxxxxxx|
                 */
                let shift = digits - rnd_precision;
                let (signif_hi, mut signif_lo) = split_digits::<B>(significand, shift);
                significand = signif_hi;
                // The split exponent can leave the finite range for inputs
                // with extreme exponents; saturate — the rounding layer
                // canonicalizes the sentinel result.
                exponent = exponent.saturating_add(shift as isize);
                shl_digits_in_place::<B>(&mut signif_lo, low.1);
                low.0 += signif_lo;
                low.1 += shift;
            }
            Ordering::Less => {
                // Expand to low parts if the result has less digits than desired precision.
                /*
                 * A possible case when lhs and rhs have different sign:
                 * lhs:  |=========0000|
                 * rhs:  |=============|xxxxx|
                 * sum:          |=====|xxxxx|
                 * precision:    |<---->|
                 * shift:              |<>|
                 * expanded:     |========|xx|
                 */
                if !low.0.is_zero() {
                    let (low_val, low_prec) = low;
                    let shift = low_prec.min(rnd_precision - digits);
                    let (pad, low_val) = split_digits::<B>(low_val, low_prec - shift);
                    shl_digits_in_place::<B>(&mut significand, shift);
                    exponent = exponent.saturating_sub(shift as isize);
                    significand += pad;
                    low = (low_val, low_prec - shift);
                }
            }
        };

        // perform rounding
        if low.0.is_zero() {
            Rounded::Exact(make_repr(significand, exponent))
        } else {
            // Base-power step: when `|significand| == B^(precision - 1)` and `low` pulls
            // *below* it (opposite sign), the value crosses into `[B^(precision - 2),
            // B^(precision - 1))`, where the `precision`-digit grid is one digit finer
            // (spacing `B^(exponent - 1)` instead of `B^exponent`). Without shifting down
            // to that finer grid, `round_fract` would compare against the coarse half-ULP
            // and jump to the coarse neighbor (`100 - 0.06` at precision 3 would stay `100`
            // instead of `99.9`; `100 - 1e-10` under `Zero` would jump to `99` instead of
            // `99.9`).
            //
            // Because effective subtractions whose smaller operand reaches the precision
            // window take the full-width exact path (`low == 0`), every opposite-sign `low`
            // reaching here satisfies `|low.0| < B^(low.1 - 1)` (so `low.1 >= 2`). Scaling
            // `significand` up by one digit to `±B^precision` and decrementing `low.1` by 1
            // preserves `|low_new| < 1` with no digit splitting; rounding then lands on
            // either `±B^precision` (which normalizes to `±1 * B^(exponent + precision - 1)`,
            // 1 digit) or `±(B^precision - 1)` (exact `precision` digits).
            if is_sub
                && significand.sign() != low.0.sign()
                && is_min_base_power::<B>(&significand, self.precision)
            {
                debug_assert!(low.1 >= 2);
                shl_digits_in_place::<B>(&mut significand, 1);
                exponent = exponent.saturating_sub(1);
                low.1 -= 1;
            }
            let adjust = R::round_fract::<B>(&significand, low.0, low.1);
            Rounded::Inexact(make_repr(significand + adjust, exponent), adjust)
        }
    }

    // lhs + rhs_sign * rhs, assuming lhs.exponent >= rhs.exponent
    pub(crate) fn repr_add_large_small<const B: Word>(
        &self,
        mut lhs: Repr<B>,
        rhs: &Repr<B>,
        rhs_sign: Sign,
    ) -> Rounded<Repr<B>> {
        debug_assert!(lhs.exponent >= rhs.exponent);

        let is_sub = lhs.significand.sign() != rhs_sign * rhs.significand.sign();
        let rnd_precision = self.precision;

        // Both exponents are valid on their own, but they can be up to `usize::MAX` apart (the
        // two ends of the range), which does not fit in `isize`: the gap is a `usize` difference.
        let ediff = lhs.exponent.abs_diff(rhs.exponent);
        let ldigits = lhs.digits();
        let rdigits_est = rhs.digits_ub(); // overestimate

        // The branches below place the top digit of the larger operand — the gap plus `ldigits`
        // digits above the smaller operand's bottom — against the bounds of the rounding window.
        // That position overflows `usize` for operands at the opposite ends of the exponent
        // range, so it is never formed; see `cmp_sum`.
        let exact_upto = rdigits_est.saturating_add(self.precision);
        let sticky_above = rdigits_est.saturating_add(1).saturating_add(rnd_precision);

        // align the exponent
        let low: (IBig, usize); // (value of low part, precision of the low part)
        let (significand, exponent) =
            if self.is_limited() && is_sub && cmp_sum(ediff, ldigits, exact_upto).is_le() {
                // The smaller operand (`rhs`, lower exponent) reaches the larger
                // operand's `precision`-digit window — its top digit is at or above the
                // window edge (`rdigits + precision >= ldigits + ediff`, i.e. `rhs`'s top
                // position `rdigits - ediff` is `>= ldigits - precision`). An effective
                // subtraction can then cancel and lose leading digits, which the trimmed
                // path cannot recover (its single re-expand in `repr_round_sum` collapses
                // a genuinely small difference to the wrong value — e.g. `1.00 -
                // 0.99999999` at precision 3 to `0` instead of `1e-8`, or `0.5 - 0.4375`
                // at precision 1 to `0` instead of `0.0625`). So form the exact difference
                // at full operand width and let the shared `repr_round_sum` round it once
                // (no low tail is needed). The complement (`<`) is the trimmed/negligible
                // region where
                // `rhs` stays strictly below the window and no cancellation is possible.
                shl_digits_in_place::<B>(&mut lhs.significand, ediff);
                low = (IBig::ZERO, 0);
                match rhs_sign {
                    Positive => (lhs.significand + &rhs.significand, rhs.exponent),
                    Negative => (lhs.significand - &rhs.significand, rhs.exponent),
                }
            } else if self.is_limited()
                && rdigits_est.saturating_add(1) < ediff
                && cmp_sum(ediff, ldigits, sticky_above).is_gt()
            {
                // rhs is entirely below lhs's rounding window, so only its sign
                // contributes to the rounding; replace it with a unit sticky tail
                // (`|low| = 1`).
                //
                // The sticky must be positioned at rhs's *real* magnitude, i.e. `ediff`
                // digits below lhs's exponent — NOT at `precision - ldigits`. Positioning
                // by `ediff` keeps the sticky genuinely sub-ULP (|1| << B^ediff, and the
                // branch guard guarantees ediff >= 3), so it can never land on a rounding
                // tie. Positioning by `precision - ldigits` instead let the re-expand drag
                // the sticky up to the LSB, where for base 2 + round-to-nearest it equals
                // exactly half (1 == B^0 == ½·B^1) and injected a spurious ULP — e.g.
                // `1 + 2^-100` at precision 10 returned `513·2^-9` instead of `1`.
                low = (rhs_sign * rhs.significand.signum(), ediff);
                (lhs.significand, lhs.exponent)
            } else if self.is_limited() && ldigits >= self.precision {
                // if the lhs already exceeds the desired precision, just align rhs
                /* Before:
                 * lhs: |==============|
                 * rhs:      |==============|
                 *              ediff  |<-->|
                 *    precision  |<--->|
                 *
                 * After:
                 * lhs: |==============|
                 * rhs:      |=========|xxxx|
                 */
                let (rhs_signif, r) = split_digits_ref::<B>(&rhs.significand, ediff);
                low = (rhs_sign * r, ediff);
                (lhs.significand + rhs_sign * rhs_signif, lhs.exponent)
            } else if self.is_limited() && cmp_sum(ediff, ldigits, self.precision).is_gt() {
                // if the shifted lhs exceeds the desired precision, align lhs and rhs to precision
                /* Before:
                 * lhs: |=========|
                 * rhs:      |==============|
                 *                |< ediff >|
                 *      |< precision >|
                 *
                 * After:
                 * lhs: |=========0000|
                 * rhs:      |========|xxxxx|
                 *        lshift  |<->|
                 *            rshift  |<--->|
                 */
                let lshift = self.precision - ldigits;
                let rshift = ediff - lshift;
                let (rhs_signif, r) = split_digits_ref::<B>(&rhs.significand, rshift);
                shl_digits_in_place::<B>(&mut lhs.significand, lshift);

                low = (rhs_sign * r, rshift);
                (lhs.significand + rhs_sign * rhs_signif, lhs.exponent - lshift as isize)
            } else {
                // otherwise directly shift lhs to required position
                /* Before:
                 * lhs: |==========|
                 * rhs:       |==============|
                 *                 |< ediff >|
                 *      |<------ precision ------>|
                 *
                 * After:
                 * lhs: |==========0000000000|
                 * rhs:       |==============|
                 */
                shl_digits_in_place::<B>(&mut lhs.significand, ediff);
                low = (IBig::ZERO, 0);
                match rhs_sign {
                    Positive => (lhs.significand + &rhs.significand, rhs.exponent),
                    Negative => (lhs.significand - &rhs.significand, rhs.exponent),
                }
            };

        self.repr_round_sum(significand, exponent, low, is_sub)
    }

    // lhs + rhs_sign * rhs, assuming lhs.exponent <= rhs.exponent
    pub(crate) fn repr_add_small_large<const B: Word>(
        &self,
        lhs: Repr<B>,
        rhs: &Repr<B>,
        rhs_sign: Sign,
    ) -> Rounded<Repr<B>> {
        debug_assert!(lhs.exponent <= rhs.exponent);

        // the following implementation should be exactly the same as `repr_add_large_small`
        // other than lhs and rhs are swapped. See `repr_add_large_small` for full documentation
        let is_sub = lhs.significand.sign() != rhs_sign * rhs.significand.sign();
        let rnd_precision = self.precision;

        let ediff = rhs.exponent.abs_diff(lhs.exponent);
        let rdigits = rhs.digits();
        let ldigits_est = lhs.digits_ub();

        // see `repr_add_large_small` for the position bounds
        let exact_upto = ldigits_est.saturating_add(self.precision);
        let sticky_above = ldigits_est.saturating_add(1).saturating_add(rnd_precision);

        // align the exponent
        let low: (IBig, usize);
        let (significand, exponent) =
            if self.is_limited() && is_sub && cmp_sum(ediff, rdigits, exact_upto).is_le() {
                // Symmetric counterpart of the guard in `repr_add_large_small` (see there
                // for the rationale); here the lower-exponent operand is `lhs`. Form the
                // exact difference at full operand width and let the shared
                // `repr_round_sum` round it once.
                let rhs_signif = shl_digits::<B>(&rhs.significand, ediff);
                low = (IBig::ZERO, 0);
                (rhs_sign * rhs_signif + lhs.significand, lhs.exponent)
            } else if self.is_limited()
                && ldigits_est.saturating_add(1) < ediff
                && cmp_sum(ediff, rdigits, sticky_above).is_gt()
            {
                // lhs is entirely below rhs's rounding window, so only its sign
                // contributes; replace it with a unit sticky tail positioned at lhs's
                // real magnitude (`ediff` digits below rhs's exponent). See
                // `repr_add_large_small` for why the position must be `ediff` and not
                // `precision - rdigits`.
                low = (lhs.significand.signum(), ediff);
                (rhs_sign * rhs.significand.clone(), rhs.exponent)
            } else if self.is_limited() && rdigits >= self.precision {
                // if the rhs already exceeds the desired precision, just align lhs
                let (lhs_signif, r) = split_digits::<B>(lhs.significand, ediff);
                low = (r, ediff);
                match rhs_sign {
                    Positive => (lhs_signif + &rhs.significand, rhs.exponent),
                    Negative => (lhs_signif - &rhs.significand, rhs.exponent),
                }
            } else if self.is_limited() && cmp_sum(ediff, rdigits, self.precision).is_gt() {
                // if the shifted rhs exceeds the desired precision, align lhs and rhs to precision
                let lshift = self.precision - rdigits;
                let rshift = ediff - lshift;
                let (lhs_signif, r) = split_digits::<B>(lhs.significand, rshift);
                let rhs_signif = shl_digits::<B>(&rhs.significand, lshift);

                low = (r, rshift);
                (rhs_sign * rhs_signif + lhs_signif, rhs.exponent - lshift as isize)
            } else {
                // otherwise directly shift rhs to required position
                let rhs_signif = shl_digits::<B>(&rhs.significand, ediff);
                low = (IBig::ZERO, 0);
                (rhs_sign * rhs_signif + lhs.significand, lhs.exponent)
            };

        self.repr_round_sum(significand, exponent, low, is_sub)
    }

    /// Add or subtract two finite floats, consuming both operands.
    ///
    /// Computes `lhs + rhs_sign · rhs`: [`Sign::Positive`] adds, [`Sign::Negative`]
    /// subtracts. This is the low-level ownership-aware kernel shared by the
    /// `+`/`-` operators and [`add`](Self::add)/[`sub`](Self::sub); unlike those it
    /// returns the raw rounded [`Repr`] (no [`FBig`] wrapping, no [`Result`]) and
    /// reuses the owned significand buffer of `lhs`. The `_vr`/`_rv`/`_rr`
    /// siblings cover the other ownership combinations and share this contract.
    ///
    /// # Panics
    ///
    /// Panics if either operand is infinite (matching the other `repr_*` kernels).
    ///
    /// # Examples
    ///
    /// ```
    /// use dashu_base::Sign::*;
    /// use dashu_float::{Context, Repr, round::mode::HalfEven};
    /// use dashu_int::IBig;
    ///
    /// let ctx = Context::<HalfEven>::new(4);
    /// let a = Repr::<10>::new(IBig::from(1234), -3); // 1.234
    /// let b = Repr::<10>::new(IBig::from(5678), -4); // 0.5678
    /// // 1.234 + 0.5678 = 1.8018, rounds (HalfEven, prec 4) to 1.802
    /// assert_eq!(ctx.addsub_vv(a.clone(), b.clone(), Positive).value(),
    ///            Repr::<10>::new(IBig::from(1802), -3));
    /// // 1.234 - 0.5678 = 0.6662 (exact at prec 4)
    /// assert_eq!(ctx.addsub_vv(a, b, Negative).value(),
    ///            Repr::<10>::new(IBig::from(6662), -4));
    /// ```
    pub fn addsub_vv<const B: Word>(
        &self,
        lhs: Repr<B>,
        rhs: Repr<B>,
        rhs_sign: Sign,
    ) -> Rounded<Repr<B>> {
        assert_finite_operands(&lhs, &rhs);
        // The zero tests are on the *significand*: `-0` reaches this kernel too (as a value, an
        // addend, a difference, a cancellation), and treating only `+0` as zero sent `-0` down
        // the alignment path below — where the sentinel exponent `-1` makes it look like the
        // *larger* operand, so the other addend's significand is shifted past its end and
        // dropped (`1e-16 + (-0)` returned `0`).
        if lhs.significand.is_zero() {
            if rhs.significand.is_zero() {
                self.repr_round(zero_sum::<R, B>(
                    lhs.is_neg_zero(),
                    rhs.is_neg_zero() ^ (rhs_sign == Negative),
                ))
            } else {
                // With rhs_sign = Negative, round `-rhs` directly rather than negating
                // *after* rounding. For the asymmetric modes (Up = toward +∞, Down =
                // toward −∞), `round(-x) != -round(x)`: rounding `rhs` toward +∞ then
                // negating rounds in the wrong direction, so `0 - rhs` would land one
                // ULP off (truncated instead of rounded away from the result). This
                // applies to every `addsub_*` variant's lhs-zero path.
                self.repr_round(match rhs_sign {
                    Positive => rhs,
                    Negative => Repr::new(-rhs.significand, rhs.exponent),
                })
            }
        } else if rhs.significand.is_zero() {
            self.repr_round(lhs)
        } else {
            match lhs.exponent.cmp(&rhs.exponent) {
                Ordering::Equal => {
                    let sig = match rhs_sign {
                        Positive => lhs.significand + &rhs.significand,
                        Negative => lhs.significand - &rhs.significand,
                    };
                    self.repr_round(cancel_zero::<R, B>(sig, lhs.exponent))
                }
                Ordering::Greater => self.repr_add_large_small(lhs, &rhs, rhs_sign),
                Ordering::Less => self.repr_add_small_large(lhs, &rhs, rhs_sign),
            }
        }
    }

    /// Like [`addsub_vv`](Self::addsub_vv) but with the right operand borrowed
    /// (the left operand is consumed). See `addsub_vv` for the full contract.
    pub fn addsub_vr<const B: Word>(
        &self,
        lhs: Repr<B>,
        rhs: &Repr<B>,
        rhs_sign: Sign,
    ) -> Rounded<Repr<B>> {
        assert_finite_operands(&lhs, rhs);
        // Significand-based zero tests — see `addsub_vv`.
        if lhs.significand.is_zero() {
            if rhs.significand.is_zero() {
                self.repr_round(zero_sum::<R, B>(
                    lhs.is_neg_zero(),
                    rhs.is_neg_zero() ^ (rhs_sign == Negative),
                ))
            } else {
                self.repr_round(match rhs_sign {
                    Positive => rhs.clone(),
                    Negative => Repr::new(-&rhs.significand, rhs.exponent),
                })
            }
        } else if rhs.significand.is_zero() {
            self.repr_round(lhs)
        } else {
            match lhs.exponent.cmp(&rhs.exponent) {
                Ordering::Equal => {
                    let sig = match rhs_sign {
                        Positive => lhs.significand + &rhs.significand,
                        Negative => lhs.significand - &rhs.significand,
                    };
                    self.repr_round(cancel_zero::<R, B>(sig, lhs.exponent))
                }
                Ordering::Greater => self.repr_add_large_small(lhs, rhs, rhs_sign),
                Ordering::Less => self.repr_add_small_large(lhs, rhs, rhs_sign),
            }
        }
    }

    /// Like [`addsub_vv`](Self::addsub_vv) but with the left operand borrowed and
    /// the right operand consumed. See `addsub_vv` for the full contract.
    pub fn addsub_rv<const B: Word>(
        &self,
        lhs: &Repr<B>,
        mut rhs: Repr<B>,
        rhs_sign: Sign,
    ) -> Rounded<Repr<B>> {
        assert_finite_operands(lhs, &rhs);
        // Bake the sign into the owned rhs so the kernel — which takes its first
        // operand by value — can move `rhs` into that slot with `Positive`. This
        // is the mirror of `addsub_vv`'s owned-lhs path; the value is identical.
        // (The zero-sign test below is taken first: negating a zero significand leaves the
        // `-0` sentinel exponent untouched, so `rhs.is_neg_zero()` would lie after the bake.)
        let rhs_eff_neg = rhs.is_neg_zero() ^ (rhs_sign == Negative);
        rhs.significand *= rhs_sign;
        // Significand-based zero tests — see `addsub_vv`.
        if lhs.significand.is_zero() {
            if rhs.significand.is_zero() {
                self.repr_round(zero_sum::<R, B>(lhs.is_neg_zero(), rhs_eff_neg))
            } else {
                self.repr_round(rhs)
            }
        } else if rhs.significand.is_zero() {
            self.repr_round_ref(lhs)
        } else {
            match lhs.exponent.cmp(&rhs.exponent) {
                Ordering::Equal => self.repr_round(cancel_zero::<R, B>(
                    &lhs.significand + rhs.significand,
                    lhs.exponent,
                )),
                Ordering::Greater => self.repr_add_small_large(rhs, lhs, Positive),
                Ordering::Less => self.repr_add_large_small(rhs, lhs, Positive),
            }
        }
    }

    /// Like [`addsub_vv`](Self::addsub_vv) but with both operands borrowed (the
    /// larger-exponent operand is cloned once for in-place alignment). See
    /// `addsub_vv` for the full contract.
    pub fn addsub_rr<const B: Word>(
        &self,
        lhs: &Repr<B>,
        rhs: &Repr<B>,
        rhs_sign: Sign,
    ) -> Rounded<Repr<B>> {
        assert_finite_operands(lhs, rhs);
        // Significand-based zero tests — see `addsub_vv`.
        if lhs.significand.is_zero() {
            if rhs.significand.is_zero() {
                self.repr_round(zero_sum::<R, B>(
                    lhs.is_neg_zero(),
                    rhs.is_neg_zero() ^ (rhs_sign == Negative),
                ))
            } else {
                match rhs_sign {
                    Positive => self.repr_round_ref(rhs),
                    Negative => self.repr_round_ref(&Repr::new(-&rhs.significand, rhs.exponent)),
                }
            }
        } else if rhs.significand.is_zero() {
            self.repr_round_ref(lhs)
        } else {
            match lhs.exponent.cmp(&rhs.exponent) {
                Ordering::Equal => {
                    let sig = match rhs_sign {
                        Positive => &lhs.significand + &rhs.significand,
                        Negative => &lhs.significand - &rhs.significand,
                    };
                    self.repr_round(cancel_zero::<R, B>(sig, lhs.exponent))
                }
                Ordering::Greater => self.repr_add_large_small(lhs.clone(), rhs, rhs_sign),
                Ordering::Less => self.repr_add_small_large(lhs.clone(), rhs, rhs_sign),
            }
        }
    }

    /// Add two floating point numbers under this context.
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
    /// let a = DBig::from_str("1.234")?;
    /// let b = DBig::from_str("6.789")?;
    /// assert_eq!(context.add(&a.repr(), &b.repr()), Ok(Inexact(DBig::from_str("8.0")?, NoOp)));
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn add<const B: Word>(&self, lhs: &Repr<B>, rhs: &Repr<B>) -> FpResult<FBig<R, B>> {
        if lhs.is_infinite() || rhs.is_infinite() {
            return Err(FpError::InfiniteInput);
        }
        self.finish_rounded(self.addsub_rr(lhs, rhs, Positive))
    }

    /// Subtract two floating point numbers under this context.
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
    /// let a = DBig::from_str("1.234")?;
    /// let b = DBig::from_str("6.789")?;
    /// assert_eq!(
    ///     context.sub(&a.repr(), &b.repr()),
    ///     Ok(Inexact(DBig::from_str("-5.6")?, SubOne))
    /// );
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn sub<const B: Word>(&self, lhs: &Repr<B>, rhs: &Repr<B>) -> FpResult<FBig<R, B>> {
        if lhs.is_infinite() || rhs.is_infinite() {
            return Err(FpError::InfiniteInput);
        }
        self.finish_rounded(self.addsub_rr(lhs, rhs, Negative))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::round::mode::{self, HalfAway, HalfEven};
    use crate::round::Rounding;

    // Build a normalized Repr from a small integer significand and an exponent.
    fn r<const B: Word>(sig: i128, exp: isize) -> Repr<B> {
        Repr::new(IBig::from(sig), exp)
    }

    // Severe cancellation must not collapse a genuinely small difference to 0.
    // Pristine returned `0` for the first two rows: the trimmed alignment path
    // keeps only a bounded low tail and its single re-expand can't recover the
    // lost leading digits.
    #[test]
    fn sub_severe_cancellation_decimal() {
        let ctx = Context::<HalfAway>::new(3);
        // 1.00 - 0.99999999 = 1e-8 (exactly representable at precision 3)
        assert_eq!(
            ctx.sub(&r::<10>(100, -2), &r::<10>(99999999, -8))
                .unwrap()
                .value()
                .repr(),
            &r::<10>(1, -8)
        );
        // 1.00 - 0.99950001 = 4.9999e-4, rounds to 5.00e-4 (HalfAway)
        assert_eq!(
            ctx.sub(&r::<10>(100, -2), &r::<10>(99950001, -8))
                .unwrap()
                .value()
                .repr(),
            &r::<10>(500, -6)
        );
    }

    #[test]
    fn sub_severe_cancellation_binary() {
        let ctx = Context::<HalfEven>::new(10);
        // 2^20 - (2^20 - 1) = 1, with the operands 20 exponent positions apart
        assert_eq!(
            ctx.sub(&r::<2>(1, 20), &r::<2>((1i128 << 20) - 1, 0))
                .unwrap()
                .value()
                .repr(),
            &r::<2>(1, 0)
        );
        // same magnitude gap but the smaller-exponent operand is on the left
        assert_eq!(
            ctx.sub(&r::<2>((1i128 << 20) - 1, 0), &r::<2>(1, 20))
                .unwrap()
                .value()
                .repr(),
            &r::<2>(-1, 0)
        );
        // 2^30 - (2^30 - 1) = 1
        assert_eq!(
            ctx.sub(&r::<2>(1, 30), &r::<2>((1i128 << 30) - 1, 0))
                .unwrap()
                .value()
                .repr(),
            &r::<2>(1, 0)
        );
    }

    // Effective subtraction reached through `Context::add` (opposite signs) must
    // be fixed as well.
    #[test]
    fn add_effective_severe_cancellation() {
        let ctx = Context::<HalfEven>::new(10);
        // 2^20 + (-(2^20 - 1)) = 1
        assert_eq!(
            ctx.add(&r::<2>(1, 20), &r::<2>(-((1i128 << 20) - 1), 0))
                .unwrap()
                .value()
                .repr(),
            &r::<2>(1, 0)
        );
    }

    // The public operator path (`a - b`) routes through the same kernel.
    #[test]
    fn sub_operator_severe_cancellation() {
        let a = FBig::<HalfEven, 2>::from_parts(IBig::from(1), 20);
        let b = FBig::<HalfEven, 2>::from_parts(IBig::from((1i128 << 20) - 1), 0);
        assert_eq!((a - b).repr(), &r::<2>(1, 0));
    }

    // Mild subtractions — the smaller operand stays below the larger's precision
    // window — must keep their existing behavior and not be diverted to the
    // full-width path. The result is rounded to the context precision (no guard
    // digit): 101 - 0.2 = 100.8 rounds (HalfAway) to 101.
    #[test]
    fn sub_mild_rounds_to_precision() {
        let ctx = Context::<HalfAway>::new(3);
        let sum = ctx.sub(&r::<10>(101, 0), &r::<10>(2, -1)).unwrap();
        assert!(matches!(sum, Rounded::Inexact(_, Rounding::AddOne)));
        assert_eq!(sum.value().repr(), &r::<10>(101, 0));
        // exact differences still report Exact: 101 - 1.2 = 99.8 is representable
        let sum = ctx.sub(&r::<10>(101, 0), &r::<10>(12, -1)).unwrap();
        assert!(matches!(sum, Rounded::Exact(_)));
        assert_eq!(sum.value().repr(), &r::<10>(998, -1));
    }

    // The base-power step: the truncated significand sits exactly on B^(precision-1)
    // and the low part pulls below it, where the precision-digit grid is one digit
    // finer. A plain coarse-grid rounding would keep 100 for `100 - 0.06` (its
    // frac 0.06 < 1/2) although 99.94 is past the true midpoint 99.95. Every
    // rounding mode must decide on the finer grid.
    #[test]
    fn sub_base_power_step_all_modes() {
        // 99.94 lies between 99.9 and 100 with midpoint 99.95 → rounds DOWN to 99.9
        // under the nearest modes (past the midpoint) and stays below 100 under the
        // directed ones that round down here.
        assert_eq!(
            Context::<HalfEven>::new(3)
                .sub(&r::<10>(100, 0), &r::<10>(6, -2))
                .unwrap()
                .value()
                .repr(),
            &r::<10>(999, -1)
        );
        assert_eq!(
            Context::<HalfAway>::new(3)
                .sub(&r::<10>(100, 0), &r::<10>(6, -2))
                .unwrap()
                .value()
                .repr(),
            &r::<10>(999, -1)
        );
        // the exact tie 100 - 0.05 = 99.95: nearest modes round to 100 (the finer-grid
        // significand 1000 is even; HalfAway rounds away from zero), toward-zero modes
        // keep 99.9
        assert_eq!(
            Context::<HalfEven>::new(3)
                .sub(&r::<10>(100, 0), &r::<10>(5, -2))
                .unwrap()
                .value()
                .repr(),
            &r::<10>(100, 0)
        );
        assert_eq!(
            Context::<HalfAway>::new(3)
                .sub(&r::<10>(100, 0), &r::<10>(5, -2))
                .unwrap()
                .value()
                .repr(),
            &r::<10>(100, 0)
        );
        assert_eq!(
            Context::<mode::Zero>::new(3)
                .sub(&r::<10>(100, 0), &r::<10>(5, -2))
                .unwrap()
                .value()
                .repr(),
            &r::<10>(999, -1)
        );
        // 100 - 0.04 = 99.96: past the midpoint under nearest modes, still below 100
        assert_eq!(
            Context::<HalfEven>::new(3)
                .sub(&r::<10>(100, 0), &r::<10>(4, -2))
                .unwrap()
                .value()
                .repr(),
            &r::<10>(100, 0)
        );
        assert_eq!(
            Context::<mode::Away>::new(3)
                .sub(&r::<10>(100, 0), &r::<10>(6, -2))
                .unwrap()
                .value()
                .repr(),
            &r::<10>(100, 0)
        );
        // the low part arrives through the sticky path (astronomical gap): the sign
        // still must pull below the step — 1e10 - 6e-31 at precision 2 rounds to
        // 1.0e10 under nearest modes (the true value is above the midpoint)…
        assert_eq!(
            Context::<HalfEven>::new(2)
                .sub(&r::<10>(1, 10), &r::<10>(6, -31))
                .unwrap()
                .value()
                .repr(),
            &r::<10>(1, 10)
        );
        // …and to the below-step neighbor 9.9e9 under Zero (toward zero), where the
        // sticky alone decides the direction.
        assert_eq!(
            Context::<mode::Zero>::new(2)
                .sub(&r::<10>(1, 10), &r::<10>(6, -31))
                .unwrap()
                .value()
                .repr(),
            &r::<10>(99, 8)
        );
    }

    // At precision 1 every neighbor of a base power is again a base power, so the
    // step recurs one level down after each fold; the handler must resolve the
    // staircase correctly (and exactly-representable results stay Exact).
    #[test]
    fn sub_precision_one_staircase() {
        // 1 - 0.75 = 0.25, exactly representable at precision 1
        let ctx = Context::<HalfEven>::new(1);
        let sum = ctx.sub(&r::<2>(1, 0), &r::<2>(3, -2)).unwrap();
        assert!(matches!(sum, Rounded::Exact(_)));
        assert_eq!(sum.value().repr(), &r::<2>(1, -2));
        // 1 - 0.25 = 0.75, the exact tie between 0.5 and 1.0: ties-to-even keeps 1.0
        // (the finer-grid unit is 2^-1 and the kept significand 2 is even), toward-zero
        // rounds down to 0.5
        assert_eq!(
            Context::<HalfEven>::new(1)
                .sub(&r::<2>(1, 0), &r::<2>(1, -2))
                .unwrap()
                .value()
                .repr(),
            &r::<2>(1, 0)
        );
        assert_eq!(
            Context::<mode::Zero>::new(1)
                .sub(&r::<2>(1, 0), &r::<2>(1, -2))
                .unwrap()
                .value()
                .repr(),
            &r::<2>(1, -1)
        );
        // 1 - 0.5 = 0.5 exactly
        let ctx = Context::<HalfEven>::new(1);
        let sum = ctx.sub(&r::<2>(1, 0), &r::<2>(1, -1)).unwrap();
        assert!(matches!(sum, Rounded::Exact(_)));
        assert_eq!(sum.value().repr(), &r::<2>(1, -1));
        // decimal: 1 - 0.95 = 0.05 is representable at precision 1 (1 * 10^-2)
        let sum = Context::<HalfEven>::new(1)
            .sub(&r::<10>(1, 0), &r::<10>(95, -2))
            .unwrap();
        assert!(matches!(sum, Rounded::Exact(_)));
        assert_eq!(sum.value().repr(), &r::<10>(5, -2));
        // 1 - 0.05 = 0.95, the tie between 0.9 and 1.0: ties-to-even → 1.0, Zero → 0.9
        assert_eq!(
            Context::<HalfEven>::new(1)
                .sub(&r::<10>(1, 0), &r::<10>(5, -2))
                .unwrap()
                .value()
                .repr(),
            &r::<10>(1, 0)
        );
        assert_eq!(
            Context::<mode::Zero>::new(1)
                .sub(&r::<10>(1, 0), &r::<10>(5, -2))
                .unwrap()
                .value()
                .repr(),
            &r::<10>(9, -1)
        );
    }

    // Exact differences across the step keep reporting Exact: the fold consumes the
    // whole low part and returns without a rounding adjustment.
    #[test]
    fn sub_base_power_step_exact() {
        // 100 - 0.2 = 99.8 exactly representable at precision 3
        let ctx = Context::<HalfAway>::new(3);
        let sum = ctx.sub(&r::<10>(100, 0), &r::<10>(2, -1)).unwrap();
        assert!(matches!(sum, Rounded::Exact(_)));
        assert_eq!(sum.value().repr(), &r::<10>(998, -1));
        // binary: 256 - 0.5 = 255.5 exactly representable at precision 9
        let ctx = Context::<HalfEven>::new(9);
        let sum = ctx.sub(&r::<2>(1, 8), &r::<2>(1, -1)).unwrap();
        assert!(matches!(sum, Rounded::Exact(_)));
        assert_eq!(sum.value().repr(), &r::<2>(511, -1));
    }

    // Regression for the branch-1 signum-proxy bug (SUM-BUG.md §2c): when the larger
    // operand has fewer digits than the precision and a negligible operand is added,
    // the sticky proxy must be positioned at the operand's *real* magnitude (`ediff`),
    // not at `precision - ldigits`. The old positioning let the re-expand drag the
    // sticky up to the LSB, where for base 2 + round-to-nearest it equals exactly half
    // and injected a spurious ULP: `1 + 2^-100` at precision 10 gave `513*2^-9` (=
    // 1.00195…) instead of `1`.
    #[test]
    fn add_negligible_short_operand_no_spurious_ulp() {
        // base 2 + HalfAway: the exact tie case
        let ctx = Context::<HalfAway>::new(10);
        assert_eq!(
            ctx.add(&r::<2>(1, 0), &r::<2>(1, -100))
                .unwrap()
                .value()
                .repr(),
            &r::<2>(1, 0)
        );
        assert_eq!(
            ctx.sub(&r::<2>(1, 0), &r::<2>(1, -100))
                .unwrap()
                .value()
                .repr(),
            &r::<2>(1, 0)
        );
        // larger short operand (digits < precision), negligible addend
        let ctx = Context::<HalfAway>::new(50);
        assert_eq!(
            ctx.add(&r::<2>(0x12345, 0), &r::<2>(1, -200))
                .unwrap()
                .value()
                .repr(),
            &r::<2>(0x12345, 0)
        );
        // base 10 was never affected (1 < ½·10), but check it stays correct
        let ctx = Context::<HalfAway>::new(10);
        assert_eq!(
            ctx.add(&r::<10>(1, 0), &r::<10>(1, -100))
                .unwrap()
                .value()
                .repr(),
            &r::<10>(1, 0)
        );
    }

    // The four ownership-aware `addsub_*` variants must produce the same value as
    // each other (and therefore as `Context::add`/`sub`, which delegate to
    // `addsub_rr`) across every input shape. The absolute correctness of
    // `addsub_rr` is covered by the `ctx.add`/`ctx.sub` tests above; this guards
    // that consuming vs borrowing an operand never changes the result.
    fn assert_addsub_variants_agree<R: Round, const B: Word>(
        ctx: &Context<R>,
        a: &Repr<B>,
        b: &Repr<B>,
    ) {
        let add = ctx.addsub_rr(a, b, Positive).value();
        let sub = ctx.addsub_rr(a, b, Negative).value();
        assert_eq!(&ctx.addsub_vv(a.clone(), b.clone(), Positive).value(), &add);
        assert_eq!(&ctx.addsub_vr(a.clone(), b, Positive).value(), &add);
        assert_eq!(&ctx.addsub_rv(a, b.clone(), Positive).value(), &add);
        assert_eq!(&ctx.addsub_vv(a.clone(), b.clone(), Negative).value(), &sub);
        assert_eq!(&ctx.addsub_vr(a.clone(), b, Negative).value(), &sub);
        assert_eq!(&ctx.addsub_rv(a, b.clone(), Negative).value(), &sub);
    }

    #[test]
    fn addsub_variants_agree() {
        let ctx = Context::<HalfAway>::new(3);
        // lhs has the larger exponent
        assert_addsub_variants_agree(&ctx, &r::<10>(1234, -2), &r::<10>(567, -5));
        // rhs has the larger exponent
        assert_addsub_variants_agree(&ctx, &r::<10>(567, -5), &r::<10>(1234, -2));
        // equal exponents
        assert_addsub_variants_agree(&ctx, &r::<10>(123, -2), &r::<10>(456, -2));
        // lhs is +0 (exercises the lhs-zero short-circuit in every variant)
        assert_addsub_variants_agree(&ctx, &r::<10>(0, 0), &r::<10>(123, -2));
        // rhs is +0
        assert_addsub_variants_agree(&ctx, &r::<10>(123, -2), &r::<10>(0, 0));
        // a negative operand (effective subtraction reached through `add`)
        assert_addsub_variants_agree(&ctx, &r::<10>(-123, -2), &r::<10>(456, -2));
    }

    // Severe cancellation must recover through every ownership path — especially
    // `addsub_rv`, which bakes the sign into the owned rhs and routes it as the
    // kernel's by-value (first) operand, a structurally different path from
    // vv/vr/rr.
    #[test]
    fn addsub_severe_cancellation_all_variants() {
        let ctx = Context::<HalfEven>::new(10);
        let big = r::<2>(1, 20); // 2^20
        let near = r::<2>((1i128 << 20) - 1, 0); // 2^20 - 1
                                                 // 2^20 - (2^20 - 1) = 1
        assert_eq!(&ctx.addsub_vv(big.clone(), near.clone(), Negative).value(), &r::<2>(1, 0));
        assert_eq!(&ctx.addsub_vr(big.clone(), &near, Negative).value(), &r::<2>(1, 0));
        assert_eq!(&ctx.addsub_rr(&big, &near, Negative).value(), &r::<2>(1, 0));
        // reversed: (2^20 - 1) - 2^20 = -1, through both rhs-owned and lhs-owned paths
        assert_eq!(&ctx.addsub_rv(&near, big.clone(), Negative).value(), &r::<2>(-1, 0));
        assert_eq!(&ctx.addsub_vv(near, big, Negative).value(), &r::<2>(-1, 0));
    }

    /// `x + (-0) == x` (and the same through `sub`), for a magnitude small enough that the
    /// exponent gap to `-0`'s sentinel exponent reaches past the end of `x`'s significand.
    ///
    /// Regression: the kernels tested only `is_pos_zero()` for their zero short-circuit, so
    /// `-0` fell into the alignment path — where its sentinel exponent `-1` makes it look like
    /// the *larger* operand, shifting `x`'s significand out entirely. `1e-16 + (-0)` returned
    /// `0`, and the same for every `|x|` whose significand is shorter than the gap.
    #[test]
    fn addsub_neg_zero_is_identity_for_tiny_operands() {
        fn check<R: Round>(name: &str) {
            let ctx = Context::<R>::new(12);
            for (sig, exp) in [(1i128, -16), (1, -30), (12345, -40), (7, -3), (5, -2)] {
                let x = r::<10>(sig, exp);
                let neg_zero = Repr::<10>::neg_zero();
                let expected = r::<10>(sig, exp);
                assert_eq!(
                    ctx.addsub_rr(&x, &neg_zero, Positive).value(),
                    expected,
                    "{name}: {sig}e{exp} + (-0)"
                );
                assert_eq!(
                    ctx.addsub_rr(&neg_zero, &x, Positive).value(),
                    expected,
                    "{name}: (-0) + {sig}e{exp}"
                );
                // `x - (+0)` and `x - (-0)` are the same identity
                assert_eq!(
                    ctx.addsub_rr(&x, &Repr::<10>::zero(), Negative).value(),
                    expected,
                    "{name}: {sig}e{exp} - (+0)"
                );
                assert_eq!(
                    ctx.addsub_rr(&x, &neg_zero, Negative).value(),
                    expected,
                    "{name}: {sig}e{exp} - (-0)"
                );
                assert_addsub_variants_agree(&ctx, &x, &neg_zero);
            }
        }
        check::<HalfAway>("HalfAway");
        check::<HalfEven>("HalfEven");
        check::<mode::Down>("Down");
        check::<mode::Up>("Up");
        check::<mode::Zero>("Zero");
    }

    /// IEEE 754 §6.3 conformance for a sum/difference whose *both* operands are zero: the sign
    /// of the exact zero. `x + x` (and `x − (−x)`) retains `x`'s sign even when `x` is zero;
    /// an exact zero of mixed signs is `+0`, except under roundTowardNegative where it is `-0`.
    ///
    /// Written as the explicit table rather than re-deriving the rule, so the test is an
    /// independent restatement of the standard.
    #[test]
    fn addsub_signed_zero_results_match_ieee754() {
        // (lhs is -0, rhs is -0, sign of `lhs + rhs`, sign of `lhs - rhs`) under the ordinary
        // rounding modes, and the same under roundTowardNegative.
        let cases: [(bool, bool, bool, bool, bool, bool); 4] = [
            //  lhs-0  rhs-0 | add/normal  sub/normal | add/rtn  sub/rtn
            (true, true, true, false, true, true),
            (true, false, false, true, true, true),
            // `(+0) − (−0)` is `(+0) + (+0)`: the like-sign clause keeps it `+0` under *every*
            // mode, roundTowardNegative included.
            (false, true, false, false, true, false),
            (false, false, false, false, false, true),
        ];

        fn check<R: Round, const B: Word>(
            name: &str,
            cases: &[(bool, bool, bool, bool, bool, bool)],
        ) {
            let ctx = Context::<R>::new(5);
            for &(lhs_neg, rhs_neg, add_neg, sub_neg, add_rtn, sub_rtn) in cases {
                let z = |neg: bool| {
                    if neg {
                        Repr::<B>::neg_zero()
                    } else {
                        Repr::<B>::zero()
                    }
                };
                let (lhs, rhs) = (z(lhs_neg), z(rhs_neg));

                let add = ctx.addsub_rr(&lhs, &rhs, Positive).value();
                let neg = R::IS_ROUND_TOWARD_NEGATIVE;
                let want_add_neg = if neg { add_rtn } else { add_neg };
                assert_eq!(
                    add.is_neg_zero(),
                    want_add_neg,
                    "{name}: (-0={lhs_neg}) + (-0={rhs_neg})"
                );
                assert!(add.significand.is_zero());

                let sub = ctx.addsub_rr(&lhs, &rhs, Negative).value();
                let want_sub_neg = if neg { sub_rtn } else { sub_neg };
                assert_eq!(
                    sub.is_neg_zero(),
                    want_sub_neg,
                    "{name}: (-0={lhs_neg}) - (-0={rhs_neg})"
                );
                assert!(sub.significand.is_zero());

                // every ownership path agrees on the signed zero
                assert_addsub_variants_agree(&ctx, &lhs, &rhs);
            }
        }

        check::<HalfAway, 10>("HalfAway", &cases);
        check::<HalfEven, 10>("HalfEven", &cases);
        check::<mode::Up, 10>("Up", &cases);
        check::<mode::Zero, 10>("Zero", &cases);
        check::<mode::Down, 10>("Down", &cases); // roundTowardNegative
        check::<HalfEven, 2>("HalfEven base 2", &cases);
    }

    // An astronomically large exponent gap (here ~10⁹ digits) must not try to materialize the
    // digit alignment: the smaller operand is a pure sticky below the rounding window, and the
    // result is just the larger operand (rounded to nearest). Before the sticky collapse in
    // `repr_round_sum`, base-10 inputs here died on an out-of-memory allocation (e.g. via
    // `sinh(1e14)`, whose two exponentials sit ~10¹⁵ digits apart).
    #[test]
    fn addsub_astronomical_exponent_gap() {
        let ctx = Context::<HalfEven>::new(20);
        let big = r::<10>(12345, 1_000_000_000);
        let tiny = r::<10>(54321, -1_000_000_000);
        // big + tiny ≈ big (the tiny term is far below the window, but keeps the sum inexact:
        // both round-to-nearest and the directed modes round back to big itself)
        let sum = ctx.add(&big, &tiny).unwrap().value();
        assert_eq!(sum.repr().exponent(), big.exponent);
        // big - tiny likewise
        let diff = ctx.sub(&big, &tiny).unwrap().value();
        assert_eq!(diff.repr().exponent(), big.exponent);
        // tiny - big ≈ -big
        let neg = ctx.sub(&tiny, &big).unwrap().value();
        assert_eq!(neg.repr().sign(), dashu_base::Sign::Negative);
        assert_eq!(neg.repr().exponent(), big.exponent);
    }

    // Padding a short significand up to the context precision shifts the
    // aligned exponent down; when the sum lands exactly on the underflow
    // sentinel exponent with a nonzero significand, the operation must
    // report `Underflow` instead of returning a repr that collides with the
    // `-inf` sentinel encoding.
    #[test]
    fn addsub_exponent_underflow_saturation() {
        let ctx = Context::<HalfEven>::new(500);
        let tiny = r::<2>(0x1234_5678_9abc_def0u64 as i128, isize::MIN + 1);
        let tinier = r::<2>(3, isize::MIN);
        assert_eq!(ctx.add(&tiny, &tinier), Err(FpError::Underflow(Positive)));
        assert_eq!(ctx.sub(&tiny, &tinier), Err(FpError::Underflow(Positive)));
    }

    // `cmp_sum` orders the position of the larger operand's top digit (`ediff + digits`) against
    // a bound without forming the sum. For operands at the opposite ends of the exponent range
    // the position overflows `usize`, and a wrapped sum lands on the wrong side of every bound.
    #[test]
    fn cmp_sum_orders_without_wrapping() {
        // (gap, digits, bound, order of `gap + digits` against `bound`)
        let cases = [
            (0, 0, 0, Ordering::Equal),
            // a bound met by `digits` alone
            (0, 5, 5, Ordering::Equal),
            (1, 5, 5, Ordering::Greater),
            // a bound `digits` already exceed
            (0, 5, 2, Ordering::Greater),
            (3, 4, 6, Ordering::Greater),
            (3, 4, 7, Ordering::Equal),
            (3, 4, 8, Ordering::Less),
            // the position overflows `usize` (a wrapped sum is 0) or sits right below its top
            (usize::MAX - 1, 2, usize::MAX, Ordering::Greater),
            (usize::MAX, 1, usize::MAX, Ordering::Greater),
            (usize::MAX - 1, 1, usize::MAX, Ordering::Equal),
            (usize::MAX - 2, 1, usize::MAX, Ordering::Less),
        ];
        for (ediff, digits, bound, expected) in cases {
            assert_eq!(
                cmp_sum(ediff, digits, bound),
                expected,
                "{ediff} + {digits} against {bound}"
            );
        }
    }
}
