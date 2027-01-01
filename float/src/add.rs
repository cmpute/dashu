use crate::{
    error::{assert_finite_operands, FpError, FpResult},
    fbig::FBig,
    helper_macros,
    repr::{rounded_to_repr, Context, Repr, Word},
    round::{Round, Rounded, Rounding},
    utils::{digit_len, shl_digits, shl_digits_in_place, split_digits, split_digits_ref},
};
use core::{
    cmp::Ordering,
    ops::{Add, AddAssign, Sub, SubAssign},
};

use dashu_base::Sign::{self, *};
use dashu_base::{AbsOrd, EstimatedLog2, UnsignedAbs};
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

/// Branch selected by the exponent-alignment step of the add/sub kernel.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum AddSumRoute {
    /// Form the exact full-width difference (effective subtraction that can cancel).
    FullDiff,
    /// The smaller operand lies entirely below the rounding window: sticky tail only.
    Sticky,
    /// The larger operand already exceeds the precision: align the smaller one.
    AlignLarge,
    /// The shifted larger operand exceeds the precision: pad the window.
    PadWindow,
    /// Direct shift without trimming.
    Direct,
}

impl<R: Round> Context<R> {
    /// Select the alignment route for operands whose exponent gap is `ediff`, with
    /// `big_digits` digits in the larger-exponent operand and `small_digits_ub` (an upper
    /// bound on) the smaller-exponent operand's digits. Shared by `repr_add_large_small`
    /// and `repr_add_small_large` (with the two operands swapped).
    #[inline]
    fn add_sum_route(
        &self,
        is_sub: bool,
        ediff: usize,
        big_digits: usize,
        small_digits_ub: usize,
    ) -> AddSumRoute {
        let rnd_precision = self.precision;
        let exact_upto = small_digits_ub.saturating_add(self.precision);
        let sticky_above = small_digits_ub
            .saturating_add(1)
            .saturating_add(rnd_precision);
        if self.is_limited() && is_sub && cmp_sum(ediff, big_digits, exact_upto).is_le() {
            AddSumRoute::FullDiff
        } else if self.is_limited()
            && small_digits_ub.saturating_add(1) < ediff
            && cmp_sum(ediff, big_digits, sticky_above).is_gt()
        {
            AddSumRoute::Sticky
        } else if self.is_limited() && big_digits >= self.precision {
            AddSumRoute::AlignLarge
        } else if self.is_limited() && cmp_sum(ediff, big_digits, self.precision).is_gt() {
            AddSumRoute::PadWindow
        } else {
            AddSumRoute::Direct
        }
    }
}

/// Build a `Repr` from a cancellation result, producing `-0` (instead of `+0`) when the
/// significand is zero and the rounding mode is roundTowardNegative (IEEE 754 §6.3).
///
/// The zero is built explicitly rather than through `Repr::new(sig, exp)`: the operands'
/// shared exponent can coincide with a special-value sentinel (`-1` for `-0`, `isize::MAX` /
/// `isize::MIN` for the infinities), and a zero significand at such an exponent would be read
/// back as that special value (`0.5 - 0.5` came out as `-0`).
pub(crate) fn cancel_zero<R: Round, const B: Word>(sig: IBig, exp: isize) -> Repr<B> {
    if sig.is_zero() {
        if R::IS_ROUND_TOWARD_NEGATIVE {
            Repr::neg_zero()
        } else {
            Repr::zero()
        }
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
pub(crate) fn zero_sum<R: Round, const B: Word>(lhs_neg: bool, rhs_eff_neg: bool) -> Repr<B> {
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
        context.unwrap_fp(context.finish_rounded(sum))
    }
}

impl<R: Round, const B: Word> Add<&FBig<R, B>> for FBig<R, B> {
    type Output = Self;

    #[inline]
    fn add(self, rhs: &FBig<R, B>) -> Self::Output {
        let context = Context::max(self.context, rhs.context);
        let sum = context.addsub_vr(self.repr, &rhs.repr, Positive);
        context.unwrap_fp(context.finish_rounded(sum))
    }
}

impl<R: Round, const B: Word> Add<FBig<R, B>> for &FBig<R, B> {
    type Output = FBig<R, B>;

    #[inline]
    fn add(self, rhs: FBig<R, B>) -> Self::Output {
        let context = Context::max(self.context, rhs.context);
        let sum = context.addsub_rv(&self.repr, rhs.repr, Positive);
        context.unwrap_fp(context.finish_rounded(sum))
    }
}

impl<R: Round, const B: Word> Add<&FBig<R, B>> for &FBig<R, B> {
    type Output = FBig<R, B>;

    #[inline]
    fn add(self, rhs: &FBig<R, B>) -> Self::Output {
        let context = Context::max(self.context, rhs.context);
        let sum = context.addsub_rr(&self.repr, &rhs.repr, Positive);
        context.unwrap_fp(context.finish_rounded(sum))
    }
}

impl<R: Round, const B: Word> Sub for FBig<R, B> {
    type Output = Self;

    #[inline]
    fn sub(self, rhs: Self) -> Self::Output {
        let context = Context::max(self.context, rhs.context);
        let sum = context.addsub_vv(self.repr, rhs.repr, Negative);
        context.unwrap_fp(context.finish_rounded(sum))
    }
}

impl<R: Round, const B: Word> Sub<&FBig<R, B>> for FBig<R, B> {
    type Output = Self;

    #[inline]
    fn sub(self, rhs: &FBig<R, B>) -> Self::Output {
        let context = Context::max(self.context, rhs.context);
        let sum = context.addsub_vr(self.repr, &rhs.repr, Negative);
        context.unwrap_fp(context.finish_rounded(sum))
    }
}

impl<R: Round, const B: Word> Sub<FBig<R, B>> for &FBig<R, B> {
    type Output = FBig<R, B>;

    #[inline]
    fn sub(self, rhs: FBig<R, B>) -> Self::Output {
        let context = Context::max(self.context, rhs.context);
        let sum = context.addsub_rv(&self.repr, rhs.repr, Negative);
        context.unwrap_fp(context.finish_rounded(sum))
    }
}

impl<R: Round, const B: Word> Sub<&FBig<R, B>> for &FBig<R, B> {
    type Output = FBig<R, B>;

    #[inline]
    fn sub(self, rhs: &FBig<R, B>) -> Self::Output {
        let context = Context::max(self.context, rhs.context);
        let sum = context.addsub_rr(&self.repr, &rhs.repr, Negative);
        context.unwrap_fp(context.finish_rounded(sum))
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
        let window = rnd_precision.saturating_add(2);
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
            // After an effective subtraction the low part can carry the sign opposite to the
            // significand's: the exact value then lies between `significand ∓ 1` and
            // `significand`, and `round_fract` returns its adjustment relative to
            // `significand`. The reported `Rounding` is the adjustment to the *truncated*
            // result — the convention of every other operation, and what the error table in
            // `round::mode` describes — so it is shifted by the one unit that truncation
            // toward zero removes.
            let borrowed =
                !significand.is_zero() && !low.0.is_zero() && significand.sign() != low.0.sign();
            let towards = significand.sign();
            let adjust = R::round_fract::<B>(&significand, low.0, low.1);
            let reported = if borrowed {
                match (towards, adjust) {
                    // positive result: truncation is `significand − 1`
                    (Positive, Rounding::SubOne) => Rounding::NoOp,
                    (Positive, _) => Rounding::AddOne,
                    // negative result: truncation is `significand + 1`
                    (Negative, Rounding::AddOne) => Rounding::NoOp,
                    (Negative, _) => Rounding::SubOne,
                }
            } else {
                adjust
            };
            Rounded::Inexact(make_repr(significand + adjust, exponent), reported)
        }
    }

    /// The sticky threshold of `x` (finite, nonzero) under this context: an exponent `t` such
    /// that every value `x + δ` with `0 < |δ| <= B^t` and a fixed sign of `δ` rounds to the
    /// same result (with the same rounding flag) at this context's precision.
    ///
    /// With `e` the exponent of `x` and `top = e + digits(x)`, take `g = min(e, top − p − 2)`.
    /// `x` is a multiple of `B^g`, and so is every `p`-digit float near `x` (the floats in
    /// `[B^(k−1), B^k)` are the multiples of `B^(k−p)`, and `x ± B^g` stays within
    /// `(B^(top−2), B^(top+1))`). The rounding boundaries are those floats and, for the
    /// nearest modes, the midpoints between them: multiples of `B^g` again for an even base,
    /// and half-way between two multiples of `B^g` for an odd one. Either way no boundary
    /// lies within `B^(g−1)` of `x` on either side, hence `t = g − 1`.
    ///
    /// Returns `None` at unlimited precision (every digit of `δ` is significant) or when the
    /// threshold falls out of the exponent range.
    pub(crate) fn sticky_threshold<const B: Word>(&self, x: &Repr<B>) -> Option<isize> {
        debug_assert!(x.is_finite() && !x.significand.is_zero());
        if !self.is_limited() {
            return None;
        }
        let top = x.exponent as i128 + x.digits() as i128;
        let g = (x.exponent as i128).min(top - self.precision as i128 - 2);
        isize::try_from(g - 1)
            .ok()
            .filter(|&t| t > isize::MIN && t < isize::MAX)
    }

    /// Round `x + δ` for an unknown nonzero `δ` of sign `sign` with `|δ| <= B^t`, where `t`
    /// comes from [`Self::sticky_threshold`]: `δ` is replaced by `±B^t`, which rounds the
    /// same way and keeps the significand within a few digits of the precision.
    pub(crate) fn repr_round_sticky<const B: Word>(
        &self,
        x: &Repr<B>,
        t: isize,
        sign: Sign,
    ) -> Rounded<Repr<B>> {
        let stand_in = Repr {
            significand: IBig::from_parts(sign, UBig::ONE),
            exponent: t,
        };
        self.repr_round(x + &stand_in)
    }

    /// Round the exact sum `big + small` once to this context's precision (no guard digit),
    /// for nonzero operands with `|small| < |big|`. The sum is formed exactly, unless `small`
    /// lies entirely below the sticky threshold of `big` — then only its sign matters and
    /// the aligned sum (as wide as the exponent gap) is never materialized.
    pub(crate) fn repr_round_sum_exact<const B: Word>(
        &self,
        big: Repr<B>,
        small: Repr<B>,
    ) -> Rounded<Repr<B>> {
        if let Some(t) = self.sticky_threshold(&big) {
            let small_top = small.exponent as i128 + small.digits() as i128;
            if small_top <= t as i128 {
                return self.repr_round_sticky(&big, t, small.sign());
            }
        }
        self.repr_round(big + small)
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

        // Both exponents are valid on their own, but they can be up to `usize::MAX` apart (the
        // two ends of the range), which does not fit in `isize`: the gap is a `usize` difference.
        let ediff = lhs.exponent.abs_diff(rhs.exponent);
        let ldigits = lhs.digits();
        let rdigits_est = rhs.digits_ub(); // overestimate

        // The branches below place the top digit of the larger operand — the gap plus `ldigits`
        // digits above the smaller operand's bottom — against the bounds of the rounding window.
        // That position overflows `usize` for operands at the opposite ends of the exponent
        // range, so it is never formed; see `cmp_sum`.
        let route = self.add_sum_route(is_sub, ediff, ldigits, rdigits_est);

        // align the exponent
        let low: (IBig, usize); // (value of low part, precision of the low part)
        let (significand, exponent) = if route == AddSumRoute::FullDiff {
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
            // region where `rhs` stays strictly below the window and no cancellation
            // is possible.
            shl_digits_in_place::<B>(&mut lhs.significand, ediff);
            low = (IBig::ZERO, 0);
            match rhs_sign {
                Positive => (lhs.significand + &rhs.significand, rhs.exponent),
                Negative => (lhs.significand - &rhs.significand, rhs.exponent),
            }
        } else if route == AddSumRoute::Sticky {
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
        } else if route == AddSumRoute::AlignLarge {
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
        } else if route == AddSumRoute::PadWindow {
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
            (
                lhs.significand + rhs_sign * rhs_signif,
                lhs.exponent.saturating_sub(lshift as isize),
            )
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

        let ediff = rhs.exponent.abs_diff(lhs.exponent);
        let rdigits = rhs.digits();
        let ldigits_est = lhs.digits_ub();

        // see `repr_add_large_small` for the position bounds
        let route = self.add_sum_route(is_sub, ediff, rdigits, ldigits_est);

        // align the exponent
        let low: (IBig, usize);
        let (significand, exponent) = if route == AddSumRoute::FullDiff {
            // Symmetric counterpart of the guard in `repr_add_large_small` (see there
            // for the rationale); here the lower-exponent operand is `lhs`. Form the
            // exact difference at full operand width and let the shared
            // `repr_round_sum` round it once.
            let rhs_signif = shl_digits::<B>(&rhs.significand, ediff);
            low = (IBig::ZERO, 0);
            (rhs_sign * rhs_signif + lhs.significand, lhs.exponent)
        } else if route == AddSumRoute::Sticky {
            // lhs is entirely below rhs's rounding window, so only its sign
            // contributes; replace it with a unit sticky tail positioned at lhs's
            // real magnitude (`ediff` digits below rhs's exponent). See
            // `repr_add_large_small` for why the position must be `ediff` and not
            // `precision - rdigits`.
            low = (lhs.significand.signum(), ediff);
            (rhs_sign * rhs.significand.clone(), rhs.exponent)
        } else if route == AddSumRoute::AlignLarge {
            // if the rhs already exceeds the desired precision, just align lhs
            let (lhs_signif, r) = split_digits::<B>(lhs.significand, ediff);
            low = (r, ediff);
            match rhs_sign {
                Positive => (lhs_signif + &rhs.significand, rhs.exponent),
                Negative => (lhs_signif - &rhs.significand, rhs.exponent),
            }
        } else if route == AddSumRoute::PadWindow {
            // if the shifted rhs exceeds the desired precision, align lhs and rhs to precision
            let lshift = self.precision - rdigits;
            let rshift = ediff - lshift;
            let (lhs_signif, r) = split_digits::<B>(lhs.significand, rshift);
            let rhs_signif = shl_digits::<B>(&rhs.significand, lshift);

            low = (r, rshift);
            (rhs_sign * rhs_signif + lhs_signif, rhs.exponent.saturating_sub(lshift as isize))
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
    use crate::round::mode::{HalfAway, HalfEven};

    // Build a normalized Repr from a small integer significand and an exponent.
    fn r<const B: Word>(sig: i128, exp: isize) -> Repr<B> {
        Repr::new(IBig::from(sig), exp)
    }

    fn large_small_route<R: Round, const B: Word>(
        ctx: &Context<R>,
        lhs: &Repr<B>,
        rhs: &Repr<B>,
        rhs_sign: Sign,
    ) -> AddSumRoute {
        assert!(lhs.exponent >= rhs.exponent);
        let is_sub = lhs.significand.sign() != rhs_sign * rhs.significand.sign();
        ctx.add_sum_route(
            is_sub,
            lhs.exponent.abs_diff(rhs.exponent),
            lhs.digits(),
            rhs.digits_ub(),
        )
    }

    fn small_large_route<R: Round, const B: Word>(
        ctx: &Context<R>,
        lhs: &Repr<B>,
        rhs: &Repr<B>,
        rhs_sign: Sign,
    ) -> AddSumRoute {
        assert!(lhs.exponent <= rhs.exponent);
        let is_sub = lhs.significand.sign() != rhs_sign * rhs.significand.sign();
        ctx.add_sum_route(
            is_sub,
            rhs.exponent.abs_diff(lhs.exponent),
            rhs.digits(),
            lhs.digits_ub(),
        )
    }

    // Zero and signed-zero operands take the short-circuit routes before alignment.
    #[test]
    fn addsub_zero_operands_short_circuit() {
        let ctx = Context::<HalfEven>::new(5);
        let x = r::<10>(123, -2);
        assert_eq!(ctx.addsub_rr(&Repr::<10>::zero(), &x, Positive).value(), x);
        assert_eq!(ctx.addsub_rr(&x, &Repr::<10>::neg_zero(), Negative).value(), x);
        assert_eq!(
            ctx.addsub_vv(Repr::<10>::neg_zero(), Repr::<10>::zero(), Positive)
                .value(),
            Repr::<10>::zero()
        );
        assert_eq!(ctx.addsub_rv(&x, Repr::<10>::neg_zero(), Positive).value(), x);
        assert!(ctx
            .addsub_vr(Repr::<10>::zero(), &Repr::<10>::zero(), Negative)
            .value()
            .is_pos_zero());
    }

    // Effective subtraction whose smaller operand reaches the precision window forms the
    // exact full-width difference (and declines in the addition / far-gap cases).
    #[test]
    fn addsub_full_diff_branch_engages() {
        let ctx = Context::<HalfAway>::new(3);
        let one = r::<10>(100, -2); // normalizes to 1
        let below = r::<10>(99999999, -8); // 0.99999999
        assert_eq!(large_small_route(&ctx, &one, &below, Negative), AddSumRoute::FullDiff);
        assert_eq!(ctx.sub(&one, &below).unwrap().value().repr(), &r::<10>(1, -8));
        assert_eq!(small_large_route(&ctx, &below, &one, Negative), AddSumRoute::FullDiff);
        assert_eq!(ctx.sub(&below, &one).unwrap().value().repr(), &r::<10>(-1, -8));
        // addition and a far-gap subtraction decline the full-difference branch
        assert_ne!(large_small_route(&ctx, &one, &below, Positive), AddSumRoute::FullDiff);
        let far = r::<10>(500000, -12);
        assert_ne!(large_small_route(&ctx, &one, &far, Negative), AddSumRoute::FullDiff);
    }

    // An operand entirely below the rounding window collapses to a sticky tail; one gap
    // narrower (ediff = 11 for p = 10) crosses the bound and takes another route.
    #[test]
    fn addsub_sticky_branch_engages() {
        let ctx = Context::<HalfAway>::new(10);
        let one = r::<2>(1, 0);
        let tiny = r::<2>(1, -100);
        assert_eq!(large_small_route(&ctx, &one, &tiny, Positive), AddSumRoute::Sticky);
        assert_eq!(ctx.add(&one, &tiny).unwrap().value().repr(), &r::<2>(1, 0));
        assert_eq!(ctx.sub(&one, &tiny).unwrap().value().repr(), &r::<2>(1, 0));
        let boundary = r::<2>(1, -11);
        assert_eq!(large_small_route(&ctx, &one, &boundary, Positive), AddSumRoute::PadWindow);
    }

    // A larger operand already exceeding the precision aligns the smaller one; dropping
    // below the precision declines that branch.
    #[test]
    fn addsub_align_large_branch_engages() {
        let ctx = Context::<HalfAway>::new(3);
        let lhs = r::<10>(1234, -3); // 1.234, 4 digits > precision 3
        let rhs = r::<10>(5, -4); // 0.0005
        assert_eq!(large_small_route(&ctx, &lhs, &rhs, Positive), AddSumRoute::AlignLarge);
        assert_eq!(ctx.add(&lhs, &rhs).unwrap().value().repr(), &r::<10>(123, -2));
        let short = r::<10>(12, -1); // 1.2, 2 digits
        let low = r::<10>(5, -3); // 0.005
        assert_eq!(large_small_route(&ctx, &short, &low, Positive), AddSumRoute::PadWindow);
    }

    // A larger operand inside the precision window pads the window instead of shifting
    // directly; one exponent closer stays in the direct-shift branch.
    #[test]
    fn addsub_pad_window_branch_engages() {
        let ctx = Context::<HalfAway>::new(5);
        let lhs = r::<10>(1, 0);
        let rhs = r::<10>(12345, -5); // 0.12345
        assert_eq!(large_small_route(&ctx, &lhs, &rhs, Positive), AddSumRoute::PadWindow);
        assert_eq!(ctx.add(&lhs, &rhs).unwrap().value().repr(), &r::<10>(11235, -4));
        let near = r::<10>(12345, -2); // 123.45, ediff = 2
        assert_eq!(large_small_route(&ctx, &lhs, &near, Positive), AddSumRoute::Direct);
    }

    // Same-exponent-range inputs that fit the precision window take the direct shift.
    #[test]
    fn addsub_direct_shift_branch_engages() {
        let ctx = Context::<HalfAway>::new(10);
        let lhs = r::<2>(3, 2); // 12
        let rhs = r::<2>(5, 0); // 5
        assert_eq!(large_small_route(&ctx, &lhs, &rhs, Positive), AddSumRoute::Direct);
        assert_eq!(ctx.add(&lhs, &rhs).unwrap().value().repr(), &r::<2>(17, 0));
        assert_eq!(small_large_route(&ctx, &rhs, &lhs, Positive), AddSumRoute::Direct);
        assert_eq!(ctx.add(&rhs, &lhs).unwrap().value().repr(), &r::<2>(17, 0));
    }

    // Unlimited precision returns the raw sum without rounding; a limited context rounds it.
    #[test]
    fn repr_round_sum_unlimited_shortcut() {
        use crate::round::Rounded;
        let out = Context::<HalfEven>::new(0).repr_round_sum::<10>(
            IBig::from(123),
            -2,
            (IBig::from(45), 3),
            true,
        );
        assert!(matches!(out, Rounded::Exact(v) if v == r::<10>(123, -2)));
        let limited = Context::<HalfEven>::new(3).repr_round_sum::<10>(
            IBig::from(123),
            -2,
            (IBig::from(45), 3),
            true,
        );
        assert!(matches!(limited, Rounded::Inexact(..)));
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
