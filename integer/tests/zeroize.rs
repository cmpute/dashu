use dashu_base::Sign;
use dashu_int::{IBig, UBig};
use zeroize::Zeroize;

mod helpers;

#[test]
fn test_zeroize_gives_zero() {
    let mut values = [
        UBig::ZERO,
        UBig::ONE,
        ubig!(123456789),
        (UBig::ONE << 200) + ubig!(7),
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
        ibig!(-123456789),
        ibig!(-1) << 200,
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
