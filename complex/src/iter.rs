//! Implementation of core::iter traits for [`CBig`].
//!
//! `Sum` is exact-accumulating: since complex addition is componentwise, the real and imaginary
//! parts are summed independently via `FBig`'s exact-accumulating `Sum` (each axis accumulates its
//! `Repr`s losslessly and rounds once), so the result is the correctly-rounded complex sum. `Product`
//! folds with the binary `*` operator (componentwise near-correct). The impls are concrete
//! (`Sum`/`Sum<&CBig>`, `Product`/`Product<&CBig>`) rather than generic over `Add`/`Mul`, matching
//! the narrowed iter surface used for `FBig`.

use crate::cbig::CBig;
use alloc::vec::Vec;
use core::iter::{Product, Sum};
use dashu_float::round::Round;
use dashu_float::FBig;
use dashu_int::Word;

/// Exact-accumulating complex sum: split into real/imaginary [`FBig`] streams and sum each via
/// `FBig`'s `Sum` (which accumulates `Repr`s exactly and rounds once at the target context). An
/// empty stream sums to `CBig::ZERO` (both axes are `FBig::ZERO`).
fn precise_sum<R: Round, const B: Word>(
    parts: impl Iterator<Item = (FBig<R, B>, FBig<R, B>)>,
) -> CBig<R, B> {
    let (re_parts, im_parts): (Vec<FBig<R, B>>, Vec<FBig<R, B>>) = parts.unzip();
    CBig::from_parts(re_parts.into_iter().sum(), im_parts.into_iter().sum())
}

impl<R: Round, const B: Word> Sum for CBig<R, B> {
    fn sum<I: Iterator<Item = Self>>(iter: I) -> Self {
        precise_sum(iter.map(CBig::into_parts))
    }
}

impl<'a, R: Round, const B: Word> Sum<&'a CBig<R, B>> for CBig<R, B> {
    fn sum<I: Iterator<Item = &'a Self>>(iter: I) -> Self {
        precise_sum(iter.map(|c| c.clone().into_parts()))
    }
}

impl<R: Round, const B: Word> Product for CBig<R, B> {
    fn product<I: Iterator<Item = Self>>(iter: I) -> Self {
        iter.fold(CBig::ONE, |acc, x| acc * x)
    }
}

impl<'a, R: Round, const B: Word> Product<&'a CBig<R, B>> for CBig<R, B> {
    fn product<I: Iterator<Item = &'a Self>>(iter: I) -> Self {
        iter.fold(CBig::ONE, |acc, x| acc * x)
    }
}
