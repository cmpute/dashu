//! Fixed tests for conversions between `CBig`, `FBig`, integers and primitive floats.

mod helpers;
use dashu_base::ConversionError;
use dashu_cmplx::CBig;
use dashu_float::round::mode;
use dashu_float::FBig;
use dashu_int::{IBig, UBig};

type C = CBig<mode::HalfAway, 10>;
type F = FBig<mode::HalfAway, 10>;

#[test]
fn from_fbig_is_purely_real() {
    let z = C::from(F::from(7));
    assert!(z.im().is_pos_zero() || z.im().is_neg_zero());
    assert_eq!(z.re().significand(), &7.into());
}

#[test]
fn from_integers() {
    let z: C = UBig::from(5u32).into();
    assert_eq!(z.re().significand(), &5.into());
    let z: C = IBig::from(-3).into();
    assert_eq!(z.re().significand(), &(-3i32).into());
}

#[test]
fn try_from_fbig_ok_iff_purely_real() {
    let z = C::from_parts(7.into(), 0.into());
    let re: F = F::try_from(z).unwrap();
    assert_eq!(re.repr().significand(), &7.into());

    let z = C::from_parts(3.into(), 4.into());
    assert_eq!(F::try_from(z), Err(ConversionError::LossOfPrecision));
}

#[test]
fn try_from_fbig_accepts_signed_zero_imag() {
    use dashu_float::Repr;
    let fctx = dashu_float::Context::<mode::HalfAway>::new(53);
    for im in [
        F::from_repr(Repr::zero(), fctx),
        F::from_repr(Repr::neg_zero(), fctx),
    ] {
        let z = C::from_parts(F::from(3).with_precision(53).value(), im);
        let re: F = F::try_from(z.clone()).unwrap();
        assert_eq!(re, F::from(3).with_precision(53).value());
        assert_eq!(u8::try_from(z), Ok(3u8));
    }
}

#[test]
fn try_from_ibig_composes() {
    let z: C = IBig::from(9).into();
    let i: IBig = IBig::try_from(z).unwrap();
    assert_eq!(i, 9.into());

    // fractional real part → LossOfPrecision
    let z = C::from(F::from_parts(123.into(), -2)); // 1.23
    assert_eq!(IBig::try_from(z), Err(ConversionError::LossOfPrecision));

    // nonzero imaginary → LossOfPrecision
    let z = C::from_parts(9.into(), 1.into());
    assert_eq!(IBig::try_from(z), Err(ConversionError::LossOfPrecision));
}

#[test]
fn try_from_ubig_composes() {
    let z: C = IBig::from(9).into();
    let u: UBig = UBig::try_from(z).unwrap();
    assert_eq!(u, UBig::from(9u8));

    // negative real part → OutOfBounds
    let z: C = IBig::from(-9).into();
    assert_eq!(UBig::try_from(z), Err(ConversionError::OutOfBounds));

    // fractional real part → LossOfPrecision
    let z = C::from(F::from_parts(123.into(), -2)); // 1.23
    assert_eq!(UBig::try_from(z), Err(ConversionError::LossOfPrecision));

    // nonzero imaginary → LossOfPrecision
    let z = C::from_parts(9.into(), 1.into());
    assert_eq!(UBig::try_from(z), Err(ConversionError::LossOfPrecision));
}

#[test]
fn primitive_conversions() {
    // integers embed as purely-real complex numbers (any base)
    let z: C = 7u8.into();
    assert_eq!(z.re().significand(), &7.into());
    let z: C = (-3i8).into();
    assert_eq!(z.re().significand(), &(-3i32).into());

    // floats embed into a base-2 CBig; NaN is rejected
    let z = CBig::<mode::HalfAway, 2>::try_from(2.5f64).unwrap();
    assert_eq!(z.re().significand(), &5.into()); // 2.5 = 5 * 2^-1
    assert!(CBig::<mode::HalfAway, 2>::try_from(f32::NAN).is_err());

    // CBig -> integer primitive (fails on negative / out-of-range / fractional / nonzero-imag)
    assert_eq!(u8::try_from(C::from(9u8)), Ok(9u8));
    assert_eq!(u8::try_from(C::from(-9i8)), Err(ConversionError::OutOfBounds));
    assert_eq!(u8::try_from(C::from(300u16)), Err(ConversionError::OutOfBounds));
    assert_eq!(i8::try_from(C::from(-9i8)), Ok(-9i8));
    assert_eq!(
        i8::try_from(C::from(F::from_parts(123.into(), -2))), // 1.23
        Err(ConversionError::LossOfPrecision)
    );

    // CBig -> float primitive (base-2 only)
    let z = CBig::<mode::HalfAway, 2>::try_from(2.5f64).unwrap();
    assert_eq!(f64::try_from(z), Ok(2.5));
}

#[test]
fn float_conversion_errors() {
    type C2 = CBig<mode::HalfAway, 2>;
    type F2 = FBig<mode::HalfAway, 2>;

    // non-real and infinite values cannot convert to a real float
    let z = C2::from_parts(F2::try_from(1.5f64).unwrap(), F2::try_from(0.25f64).unwrap());
    assert_eq!(f64::try_from(z), Err(ConversionError::LossOfPrecision));
    assert_eq!(f64::try_from(C2::from(F2::INFINITY)), Err(ConversionError::LossOfPrecision));

    // beyond the finite primitive range
    let huge = C2::from(F2::from_parts(IBig::from(3), 1024));
    assert_eq!(f64::try_from(huge), Err(ConversionError::OutOfBounds));

    // negative zero survives both directions
    let nz = f64::try_from(C2::try_from(-0.0f64).unwrap()).unwrap();
    assert!(nz == 0.0 && nz.is_sign_negative());
}
