//! Fixed tests for `Zeroize` on `FBig`, `Repr`, and `Context` (behind the `zeroize` feature).

mod helpers;

use dashu_float::round::mode::{HalfEven, Zero};
use dashu_float::{Context, DBig, FBig, Repr};
use zeroize::Zeroize;

type FBin = FBig<Zero, 2>;

#[test]
fn zeroize_repr_clears_value_and_special_exponent() {
    let mut binary = fbig!(0x5p3).into_repr();
    binary.zeroize();
    assert_eq!(binary, Repr::<2>::zero());
    assert!(binary.significand().is_zero());

    let mut decimal = dbig!(-123.45).into_repr();
    decimal.zeroize();
    assert_eq!(decimal, Repr::<10>::zero());
    assert!(decimal.significand().is_zero());

    let mut neg_zero = Repr::<2>::neg_zero();
    neg_zero.zeroize();
    assert_eq!(neg_zero, Repr::<2>::zero());

    let mut infinity = Repr::<10>::infinity();
    infinity.zeroize();
    assert_eq!(infinity, Repr::<10>::zero());
}

#[test]
fn zeroize_clears_context_precision() {
    let mut ctx = Context::<HalfEven>::new(53);
    ctx.zeroize();
    assert_eq!(ctx.precision(), 0);

    let mut binary_ctx = Context::<Zero>::new(20);
    binary_ctx.zeroize();
    assert_eq!(binary_ctx.precision(), 0);
}

#[test]
fn zeroize_clears_fbig() {
    let mut binary_values: [FBin; 3] = [
        fbig!(0x5p3).with_precision(20).value(),
        fbig!(-0x5p3).with_precision(20).value(),
        FBin::INFINITY,
    ];
    for value in binary_values.iter_mut() {
        value.zeroize();
        assert_eq!(*value, FBin::ZERO);
        assert_eq!(value.precision(), 0);
        assert!(value.repr().is_pos_zero());
    }

    let mut decimal_values = [
        dbig!(123.45).with_precision(50).value(),
        dbig!(-0.0005).with_precision(50).value(),
        DBig::NEG_INFINITY,
    ];
    for value in decimal_values.iter_mut() {
        value.zeroize();
        assert_eq!(*value, DBig::ZERO);
        assert_eq!(value.precision(), 0);
        assert!(value.repr().is_pos_zero());
    }
}
