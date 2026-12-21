//! Fixed tests for `num-complex` conversions between `CBig` and
//! `Complex<f32>`/`Complex<f64>` (behind the `num-complex` feature).

mod helpers;
use dashu_base::ConversionError;
use dashu_cmplx::CBig;
use dashu_float::round::mode;
use dashu_float::FBig;
use num_complex_v04::{Complex32, Complex64};

type C2 = CBig<mode::Zero, 2>;

#[test]
fn f64_roundtrip() {
    for (re, im) in [
        (3.0_f64, 4.0),
        (1.0, 0.0),
        (0.0, 1.0),
        (-2.0, 0.5),
        (0.0, 0.0),
        (1.5, -2.25),
    ] {
        let c = Complex64::new(re, im);
        let z = C2::try_from(c).unwrap();
        let back: Complex64 = z.try_into().unwrap();
        assert_eq!(back, c, "roundtrip failed for {re}+{im}i");
    }
}

#[test]
fn f32_roundtrip() {
    for (re, im) in [(3.0_f32, 4.0), (-1.5_f32, 0.25)] {
        let c = Complex32::new(re, im);
        let z = C2::try_from(c).unwrap();
        let back: Complex32 = z.try_into().unwrap();
        assert_eq!(back, c);
    }
}

#[test]
fn nan_is_out_of_bounds() {
    assert_eq!(C2::try_from(Complex64::new(f64::NAN, 0.0)), Err(ConversionError::OutOfBounds));
    assert_eq!(C2::try_from(Complex64::new(0.0, f64::NAN)), Err(ConversionError::OutOfBounds));
}

#[test]
fn infinities_preserved_on_lift() {
    let z = C2::try_from(Complex64::new(f64::INFINITY, f64::NEG_INFINITY)).unwrap();
    assert!(z.re().is_infinite());
    assert!(z.im().is_infinite());
    // an infinite part can't round-trip back to f64 (mirrors FBig)
    assert_eq!(Complex64::try_from(z), Err(ConversionError::LossOfPrecision));
}

#[test]
fn signed_zero_preserved() {
    let z = C2::try_from(Complex64::new(-0.0, 0.0)).unwrap();
    assert!(z.re().is_neg_zero());
    assert!(z.im().is_pos_zero());
}

#[test]
fn signed_zero_roundtrip() {
    for (re, im) in [(-0.0f64, 0.0), (0.0, -0.0), (-0.0, -0.0)] {
        let z = C2::try_from(Complex64::new(re, im)).unwrap();
        assert_eq!(z.re().is_neg_zero(), re.is_sign_negative());
        assert_eq!(z.im().is_neg_zero(), im.is_sign_negative());
        let back: Complex64 = z.try_into().unwrap();
        assert!(back.re == 0.0 && back.im == 0.0);
        assert_eq!(back.re.is_sign_negative(), re.is_sign_negative());
        assert_eq!(back.im.is_sign_negative(), im.is_sign_negative());
    }
}

#[test]
fn high_precision_rounds_inexactly() {
    // 2^53 + 1 needs 54 mantissa bits, so it can't convert back to f64 exactly
    let big = FBig::<mode::Zero, 2>::from_parts(((1u64 << 53) + 1).into(), 0);
    let z = C2::from_parts(big, FBig::from(0));
    assert_eq!(Complex64::try_from(z), Err(ConversionError::LossOfPrecision));
}
