// Fixed boundary tests for the primitive root-and-remainder traits.

use dashu_base::{CubicRootRem, SquareRootRem};

#[test]
fn test_sqrt() {
    assert_eq!(2u8.sqrt_rem(), (1, 1));
    assert_eq!(2u16.sqrt_rem(), (1, 1));
    assert_eq!(2u32.sqrt_rem(), (1, 1));
    assert_eq!(2u64.sqrt_rem(), (1, 1));
    assert_eq!(2u128.sqrt_rem(), (1, 1));

    assert_eq!(u8::MAX.sqrt_rem(), (15, 30));
    assert_eq!(u16::MAX.sqrt_rem(), (u8::MAX, (u8::MAX as u16) * 2));
    assert_eq!(u32::MAX.sqrt_rem(), (u16::MAX, (u16::MAX as u32) * 2));
    assert_eq!(u64::MAX.sqrt_rem(), (u32::MAX, (u32::MAX as u64) * 2));
    assert_eq!(u128::MAX.sqrt_rem(), (u64::MAX, (u64::MAX as u128) * 2));

    assert_eq!((u8::MAX / 2).sqrt_rem(), (11, 6));
    assert_eq!((u16::MAX / 2).sqrt_rem(), (181, 6));
    assert_eq!((u32::MAX / 2).sqrt_rem(), (46340, 88047));
    assert_eq!((u64::MAX / 2).sqrt_rem(), (3037000499, 5928526806));
    assert_eq!((u128::MAX / 2).sqrt_rem(), (13043817825332782212, 9119501915260492783));

    // some cases from previous bugs
    assert_eq!(65533u32.sqrt_rem(), (255, 508));
}

#[test]
fn test_cbrt() {
    assert_eq!(2u8.cbrt_rem(), (1, 1));
    assert_eq!(2u16.cbrt_rem(), (1, 1));
    assert_eq!(2u32.cbrt_rem(), (1, 1));
    assert_eq!(2u64.cbrt_rem(), (1, 1));
    assert_eq!(2u128.cbrt_rem(), (1, 1));

    assert_eq!((u8::MAX / 2).cbrt_rem(), (5, 2));
    assert_eq!((u16::MAX / 2).cbrt_rem(), (31, 2976));
    assert_eq!((u32::MAX / 2).cbrt_rem(), (1290, 794647));
    assert_eq!((u64::MAX / 2).cbrt_rem(), (2097151, 13194133241856));
    assert_eq!((u128::MAX / 2).cbrt_rem(), (5541191377756, 58550521324026917344808511));
    assert_eq!((u8::MAX / 4).cbrt_rem(), (3, 36));
    assert_eq!((u16::MAX / 4).cbrt_rem(), (25, 758));
    assert_eq!((u32::MAX / 4).cbrt_rem(), (1023, 3142656));
    assert_eq!((u64::MAX / 4).cbrt_rem(), (1664510, 5364995536903));
    assert_eq!((u128::MAX / 4).cbrt_rem(), (4398046511103, 58028439341489006246363136));
}
