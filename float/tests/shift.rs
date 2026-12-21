use dashu_float::DBig;

mod helpers;

#[test]
#[rustfmt::skip::macros(fbig)]
fn test_shift() {
    assert_eq!(fbig!(0x0) << 1, fbig!(0x0));
    assert_eq!(fbig!(0x0) >> 1, fbig!(0x0));
    assert_eq!(fbig!(0x1) << 1, fbig!(0x1p1));
    assert_eq!(fbig!(0x1) >> 1, fbig!(0x1p-1));
    assert_eq!(fbig!(-0x1) << 1, fbig!(-0x1p1));
    assert_eq!(fbig!(-0x1) >> 1, fbig!(-0x1p-1));

    assert_eq!(dbig!(0) << 1, dbig!(0));
    assert_eq!(dbig!(0) >> 1, dbig!(0));
    assert_eq!(dbig!(1) << 1, dbig!(1e1));
    assert_eq!(dbig!(1) >> 1, dbig!(1e-1));
    assert_eq!(dbig!(-1) << 1, dbig!(-1e1));
    assert_eq!(dbig!(-1) >> 1, dbig!(-1e-1));
}

#[test]
#[should_panic]
fn test_shift_inf() {
    let _ = DBig::INFINITY >> 1;
}

#[test]
fn test_shr_assign_shifts_once() {
    // Regression: shr_assign previously subtracted rhs twice.
    use dashu_float::{round::mode::HalfEven, FBig};
    let mut x = FBig::<HalfEven>::try_from(8.0f64).unwrap(); // 2^3
    x >>= 1; // 2^2 = 4
    let y = FBig::<HalfEven>::try_from(4.0f64).unwrap();
    assert_eq!(x, y);
}
