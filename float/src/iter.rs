//! Implementation of core::iter traits

use crate::{
    error::assert_finite,
    fbig::FBig,
    repr::{Context, Repr, Word},
    round::Round,
};
use core::iter::{Product, Sum};

/// Correctly-rounded summation of finite floats.
///
/// Every addend is accumulated exactly at the [`Repr`] level (no per-step rounding); the exact total
/// is then rounded a single time to the target context. The target context is `Context::max` over all
/// addend contexts (matching chained `+`), and the final round reuses [`Context::repr_round`] — this
/// yields the same result as rounding the mathematically exact sum (MPFR `mpfr_sum` semantics).
///
/// Because the accumulator is exact, summing addends with widely differing exponents can grow the
/// intermediate significand to span the full exponent range of the inputs.
fn precise_sum<R: Round, const B: Word>(
    mut iter: impl Iterator<Item = (Repr<B>, Context<R>)>,
) -> FBig<R, B> {
    let (mut acc, mut context, mut all_neg_zero) = match iter.next() {
        Some((repr, ctx)) => {
            assert_finite(&repr);
            let all_neg_zero = repr.is_neg_zero();
            (repr, ctx, all_neg_zero)
        }
        None => return FBig::ZERO, // empty iterator → additive identity
    };
    for (repr, ctx) in iter {
        assert_finite(&repr);
        all_neg_zero &= repr.is_neg_zero();
        acc = acc + &repr;
        context = Context::max(context, ctx);
    }
    // Exact cancellation can leave `acc` with a zero significand whose exponent coincides with the
    // `-0` sentinel (-1) — `Repr::new` then mislabels it `-0`. Canonicalize the sign per IEEE 754
    // §6.3 folded left, as the chained `+` does: the exact zero sum is `-0` under
    // roundTowardNegative or when *every* addend is `-0` (a sum of like-signed zeros keeps the
    // sign), and `+0` otherwise (cancellation of nonzero addends, mixed-sign zeros).
    if acc.significand.is_zero() {
        acc = if R::IS_ROUND_TOWARD_NEGATIVE || all_neg_zero {
            Repr::neg_zero()
        } else {
            Repr::zero()
        };
    }
    FBig::new(context.repr_round(acc).value(), context)
}

impl<R: Round, const B: Word> Sum for FBig<R, B> {
    fn sum<I: Iterator<Item = Self>>(iter: I) -> Self {
        precise_sum(iter.map(|v| (v.repr, v.context)))
    }
}

impl<'a, R: Round, const B: Word> Sum<&'a FBig<R, B>> for FBig<R, B> {
    fn sum<I: Iterator<Item = &'a FBig<R, B>>>(iter: I) -> Self {
        precise_sum(iter.map(|v| (v.repr.clone(), v.context)))
    }
}

impl<R: Round, const B: Word> Product for FBig<R, B> {
    fn product<I: Iterator<Item = Self>>(iter: I) -> Self {
        iter.fold(FBig::ONE, |acc, x| acc * x)
    }
}

impl<'a, R: Round, const B: Word> Product<&'a FBig<R, B>> for FBig<R, B> {
    fn product<I: Iterator<Item = &'a FBig<R, B>>>(iter: I) -> Self {
        iter.fold(FBig::ONE, |acc, x| acc * x)
    }
}
