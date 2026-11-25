//! Implementation of core::iter traits

use crate::{
    error::assert_finite,
    fbig::FBig,
    repr::{Context, Repr, Word},
    round::Round,
    utils::{digit_len, shl_digits},
};
use alloc::vec::Vec;
use core::iter::{Product, Sum};
use dashu_base::Sign;
use dashu_int::{IBig, UBig};

/// An upper bound on the position just above the top digit of a nonzero `repr`:
/// `|repr| < B^top_bound(repr)`.
fn top_bound<const B: Word>(repr: &Repr<B>) -> i128 {
    repr.exponent as i128 + repr.digits_ub() as i128
}

/// An upper bound on the magnitude of the sum of `addends` (nonzero, sorted by decreasing
/// [`top_bound`]), as an exponent: `|Σ addends| < B^tail_bound(addends)`.
fn tail_bound<const B: Word>(addends: &[Repr<B>]) -> i128 {
    // each of the n addends is below B^top, and n < 2^bits(n) <= B^bits(n)
    let bits = usize::BITS - addends.len().leading_zeros();
    top_bound(&addends[0]) + bits as i128
}

/// The sign of the exact sum of `addends` (nonzero, sorted by decreasing [`top_bound`]), or
/// `None` when they cancel exactly. The addends are accumulated exactly from the largest
/// down, but only until the rest can no longer change the sign.
fn tail_sign<const B: Word>(addends: &[Repr<B>]) -> Option<Sign> {
    let mut acc = Repr::<B>::zero();
    for (i, addend) in addends.iter().enumerate() {
        if !acc.significand.is_zero() {
            // |acc| >= B^(exponent + digits − 1) > |rest|
            let floor = acc.exponent as i128 + acc.digits() as i128 - 1;
            if tail_bound(&addends[i..]) <= floor {
                break;
            }
        }
        acc = &acc + addend;
    }
    if acc.significand.is_zero() {
        None
    } else {
        Some(acc.sign())
    }
}

/// Correctly-rounded summation of finite floats.
///
/// The result is the mathematically exact sum rounded a single time to the target context
/// (MPFR `mpfr_sum` semantics): there is no per-step rounding. The target context is
/// `Context::max` over all addend contexts (matching chained `+`). A sum beyond the exponent
/// range saturates like `+` does (see [`Context::unwrap_fp`]); the range is judged on the
/// rounded sum, so partial sums may leave it.
///
/// The addends are accumulated exactly at the [`Repr`] level from the largest magnitude down.
/// Once the partial sum is settled far enough above everything that is left — the rest lies
/// entirely below its sticky threshold, see [`Context::sticky_threshold`] — the rest can only
/// influence the rounding through its sign, so it is never aligned with the partial sum: the
/// cost of a sum does not grow with the exponent gaps between its addends (only an
/// unlimited-precision sum has to materialize the whole span, as its result does).
fn precise_sum<R: Round, const B: Word>(
    iter: impl Iterator<Item = (Repr<B>, Context<R>)>,
) -> FBig<R, B> {
    let mut context: Option<Context<R>> = None;
    let mut addends: Vec<Repr<B>> = Vec::new();
    let (mut all_pos_zero, mut all_neg_zero) = (true, true);
    for (repr, ctx) in iter {
        assert_finite(&repr);
        context = Some(match context {
            Some(context) => Context::max(context, ctx),
            None => ctx,
        });
        all_pos_zero &= repr.is_pos_zero();
        all_neg_zero &= repr.is_neg_zero();
        if !repr.significand.is_zero() {
            addends.push(repr);
        }
    }
    let context = match context {
        Some(context) => context,
        None => return FBig::ZERO, // empty iterator → additive identity
    };

    addends.sort_unstable_by_key(|repr| core::cmp::Reverse(top_bound(repr)));

    // The partial sum is `signif · B^exponent`, with the exponent kept wide: a partial sum
    // can leave the exponent range although the whole sum does not (addends at the largest
    // exponent that cancel later), and the range is judged on the rounded result only.
    let (mut signif, mut exponent) = (IBig::ZERO, 0i128);
    for (i, addend) in addends.iter().enumerate() {
        if !signif.is_zero() && context.is_limited() {
            // the sticky threshold of the partial sum, see `Context::sticky_threshold`
            let top = exponent + digit_len::<B>(&signif) as i128;
            let threshold = exponent.min(top - context.precision as i128 - 2) - 1;
            if tail_bound(&addends[i..]) <= threshold {
                // The rest is either a nonzero amount below the sticky threshold, which
                // rounds like one unit of its sign at the threshold, or it cancels exactly
                // and the partial sum is the exact sum.
                if let Some(sign) = tail_sign(&addends[i..]) {
                    signif = shl_digits::<B>(&signif, (exponent - threshold) as usize)
                        + IBig::from_parts(sign, UBig::ONE);
                    exponent = threshold;
                }
                break;
            }
        }

        let addend_exponent = addend.exponent as i128;
        if signif.is_zero() {
            signif = addend.significand.clone();
            exponent = addend_exponent;
        } else if addend_exponent >= exponent {
            let shift = (addend_exponent - exponent) as usize;
            signif += shl_digits::<B>(&addend.significand, shift);
        } else {
            let shift = (exponent - addend_exponent) as usize;
            signif = shl_digits::<B>(&signif, shift) + &addend.significand;
            exponent = addend_exponent;
        }
        // keep the partial sum normalized (and a cancelled one at `+0`)
        let normalized = Repr::<B>::new(signif, 0);
        exponent += normalized.exponent as i128;
        signif = normalized.significand;
    }

    // The sign of an exact zero sum follows IEEE 754 §6.3 folded left, as the chained `+`
    // does: a sum of like-signed zeros keeps their sign, while mixed-sign zeros and an exact
    // cancellation of nonzero addends give `-0` under roundTowardNegative and `+0` otherwise.
    if signif.is_zero() {
        let negative = all_neg_zero || (R::IS_ROUND_TOWARD_NEGATIVE && !all_pos_zero);
        return FBig::new(Repr::zero_with_sign(Sign::from(negative)), context);
    }
    // A sum beyond the exponent range saturates like the chained `+` does.
    let rounded = context.repr_round_wide(signif, exponent);
    context.unwrap_fp(rounded.map(|r| r.map(|v| FBig::new(v, context))))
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
