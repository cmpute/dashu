//! Fixed tests for the `Sum` and `Product` iterator impls.

mod helpers;
use dashu_cmplx::CBig;
use dashu_float::round::mode::HalfAway;
use dashu_float::FBig;
use dashu_int::IBig;

type C = CBig<HalfAway, 10>;
type F = FBig<HalfAway, 10>;

#[test]
fn sum_owned_and_ref() {
    let z = C::from_parts(F::from(3), F::from(4)); // 3 + 4i
    let w = C::from_parts(F::from(1), F::from(2)); // 1 + 2i
    let expected = C::from_parts(F::from(4), F::from(6));

    let owned: C = [z.clone(), w.clone()].into_iter().sum();
    assert_eq!(owned, expected);

    let by_ref: C = [z, w].iter().sum();
    assert_eq!(by_ref, expected);
}

#[test]
fn product_owned_and_ref() {
    // (3+4i)(1+2i) = (3-8) + (6+4)i = -5 + 10i
    let z = C::from_parts(F::from(3), F::from(4));
    let w = C::from_parts(F::from(1), F::from(2));
    let expected = C::from_parts(F::from(-5), F::from(10));

    let owned: C = [z.clone(), w.clone()].into_iter().product();
    assert_eq!(owned, expected);

    let by_ref: C = [z, w].iter().product();
    assert_eq!(by_ref, expected);
}

#[test]
fn sum_and_product_empty() {
    let s: C = core::iter::empty::<C>().sum();
    assert_eq!(s, C::ZERO);
    let p: C = core::iter::empty::<C>().product();
    assert_eq!(p, C::ONE);
}

#[test]
fn sum_exact_cancellation() {
    // z + (-z) = +0 on both axes (canonical +0, not -0, under HalfAway).
    let z = C::from_parts(F::from(3), F::from(4));
    let s: C = [z, -C::from_parts(F::from(3), F::from(4))]
        .into_iter()
        .sum();
    assert_eq!(s, C::ZERO);
}

#[test]
fn sum_exact_accumulates_wide_magnitudes() {
    // At precision 4, (1e20 + 1 - 1e20) folds to 0 (the +1 is lost when added to 1e20), but
    // exact accumulation preserves it: the sum is 1 on each axis. This distinguishes the
    // exact-accumulating `Sum` from a naive fold.
    let mk = |sig: i32, exp: isize| {
        F::from_parts(IBig::from(sig), exp)
            .with_precision(4)
            .value()
    };
    let big = C::from_parts(mk(1, 20), mk(1, 20));
    let one = C::from_parts(mk(1, 0), mk(1, 0));
    let neg_big = C::from_parts(mk(-1, 20), mk(-1, 20));
    let s: C = [big, one, neg_big].into_iter().sum();
    assert_eq!(s, C::from_parts(mk(1, 0), mk(1, 0)));
}
