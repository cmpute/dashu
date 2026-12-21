//! Fixed tests for `CBig` constants, construction, predicates and context delegation.

mod helpers;
use dashu_cmplx::{CBig, Context, FBig, Repr};
use dashu_float::round::mode;

type C = CBig<mode::HalfAway, 10>;

#[test]
fn constants() {
    assert!(C::ZERO.is_zero());
    assert!(!C::ONE.is_zero());
    assert!(!C::NEG_ONE.is_zero());
    assert!(C::NEG_ONE != C::ONE);
    assert!(!C::I.is_zero());
    let (re, im) = C::I.into_parts();
    assert!(re.repr().is_pos_zero());
    assert!(im.repr().is_one());
}

#[test]
fn from_parts_reconciles_precision() {
    type F = FBig<mode::HalfAway, 10>;
    let re = F::from_parts(3.into(), 0); // precision 1 (one decimal digit)
    let im = F::from_parts(4.into(), 0); // precision 1
    let z = CBig::from_parts(re, im);
    assert_eq!(z.precision(), 1);
    assert_eq!(z.re().significand(), &3.into());
    assert_eq!(z.im().significand(), &4.into());
}

#[test]
fn predicates() {
    let inf = C::new(Repr::infinity(), Repr::zero(), Context::new(0));
    assert!(inf.is_infinite());
    assert!(!inf.is_finite());
    assert!(!inf.is_zero());

    // a finite, nonzero number
    let z = cbig!(3, 0);
    assert!(!z.is_infinite());
    assert!(z.is_finite());
    assert!(!z.is_zero());

    // both parts zero (incl. -0)
    let neg_zero = C::new(Repr::neg_zero(), Repr::zero(), Context::new(0));
    assert!(neg_zero.is_zero());
}

#[test]
fn context_delegates_to_float() {
    let ctx: Context<mode::HalfEven> = Context::new(53);
    assert_eq!(ctx.precision(), 53);
    let bigger = Context::max(ctx, Context::new(10));
    assert_eq!(bigger.precision(), 53);
    // unlimited (0) is treated as the minimum precision, so a limited operand wins
    let limited_wins = Context::max(ctx, Context::new(0));
    assert_eq!(limited_wins.precision(), 53);
    let both_unlimited = Context::max(Context::<mode::HalfEven>::new(0), Context::new(0));
    assert_eq!(both_unlimited.precision(), 0);
}

#[test]
fn cbig_macro_forms() {
    assert_eq!(cbig!(3 + 4i), cbig!(3, 4));
    assert_eq!(cbig!(3 - 4i), cbig!(3, -4));
    assert_eq!(cbig!(7), cbig!(7, 0));
    assert_eq!(cbig!(2i), cbig!(0, 2));
    assert_eq!(cbig!(i), cbig!(0, 1));
    assert_eq!(cbig!(-i), cbig!(0, -1));
    assert_eq!(cbig!(-3 - 4i), cbig!(-3, -4));
    assert_eq!(cbig!(1e2), cbig!(100));
    assert_eq!(cbig!(1.5e2, 2e-3), cbig!(150, 0.002));
    assert_eq!(cbig!(200 - 300i), cbig!(200, -300));
}
