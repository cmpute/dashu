use dashu_base::Sign;
use dashu_int::{IBig, UBig};
use zeroize::Zeroize;

mod helpers;

#[test]
fn test_zeroize_gives_zero() {
    let mut values = [
        UBig::ZERO,
        UBig::ONE,
        UBig::from(123456789u64),
        (UBig::ONE << 200) + UBig::from(7u8),
    ];
    for v in values.iter_mut() {
        v.zeroize();
        assert_eq!(*v, UBig::ZERO);
        assert!(v.is_zero());
        assert_eq!(v.clone() + 1u8, UBig::ONE);
        assert_eq!(v.clone() * 7u8, UBig::ZERO);
        assert_eq!(v.to_string(), "0");
    }

    let mut values = [
        IBig::ZERO,
        IBig::ONE,
        IBig::NEG_ONE,
        IBig::from(-123456789i64),
        IBig::from(-1) << 200,
    ];
    for v in values.iter_mut() {
        v.zeroize();
        assert_eq!(*v, IBig::ZERO);
        assert_eq!(v.sign(), Sign::Positive);
        assert!(v.is_zero());
        assert_eq!(v.clone() + 1u8, IBig::ONE);
        assert_eq!(v.clone() * 7u8, IBig::ZERO);
        assert_eq!(v.to_string(), "0");
    }
}
