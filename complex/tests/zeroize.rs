//! Fixed tests for `Zeroize` on `CBig` and `Context` (behind the `zeroize` feature).

mod helpers;
use dashu_cmplx::{CBig, Context};
use dashu_float::round::mode::HalfEven;
use zeroize::Zeroize;

#[test]
fn zeroize_clears_cbig() {
    type F = dashu_float::FBig<HalfEven, 10>;
    let mut z = CBig::<HalfEven, 10>::from_parts(F::from(3u8), F::from(4u8));
    z.zeroize();
    let re_zero = z.re().is_pos_zero() || z.re().is_neg_zero();
    let im_zero = z.im().is_pos_zero() || z.im().is_neg_zero();
    assert!(re_zero && im_zero, "parts zeroed: {z:?}");
    assert_eq!(z.precision(), 0);
    assert!(z == CBig::<HalfEven, 10>::ZERO);
}

#[test]
fn zeroize_clears_context() {
    let mut ctx = Context::<HalfEven>::new(53);
    ctx.zeroize();
    assert_eq!(ctx.precision(), 0);
}
