use dashu_base::{Approximation::*, ConversionError::*, Sign::*};
use dashu_int::{IBig, UBig, Word};
use std::convert::TryFrom;

mod helpers;

#[test]
fn test_from_to_le_bytes() {
    let empty: [u8; 0] = [];
    assert_eq!(*UBig::from_le_bytes(&[]).to_le_bytes(), empty);
    assert_eq!(*UBig::ONE.to_le_bytes(), [1]);
    assert_eq!(*UBig::from_le_bytes(&[0; 100]).to_le_bytes(), empty);
    assert_eq!(*UBig::from_le_bytes(&[1, 2, 3, 0]).to_le_bytes(), [1, 2, 3]);
    let bytes = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17];
    assert_eq!(*UBig::from_le_bytes(&bytes).to_le_bytes(), bytes);

    assert_eq!(*IBig::ONE.to_le_bytes(), [1]);
    assert_eq!(*IBig::ZERO.to_le_bytes(), empty);
    assert_eq!(*IBig::NEG_ONE.to_le_bytes(), [255]);
    assert_eq!(IBig::from_le_bytes(&[255]), IBig::NEG_ONE);
    assert_eq!(IBig::from_le_bytes(&[255; 100]), IBig::NEG_ONE);
    let bytes = [
        0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 217,
    ];
    assert_eq!(*IBig::from_le_bytes(&bytes).to_le_bytes(), bytes);
}

#[test]
fn test_from_to_be_bytes() {
    let empty: [u8; 0] = [];
    assert_eq!(*UBig::from_be_bytes(&[]).to_be_bytes(), empty);
    assert_eq!(*UBig::ONE.to_be_bytes(), [1]);
    assert_eq!(*UBig::from_be_bytes(&[0; 100]).to_be_bytes(), empty);
    assert_eq!(*UBig::from_be_bytes(&[0, 1, 2, 3]).to_be_bytes(), [1, 2, 3]);
    let bytes = [
        100, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17,
    ];
    assert_eq!(*UBig::from_be_bytes(&bytes).to_be_bytes(), bytes);

    assert_eq!(*IBig::ONE.to_be_bytes(), [1]);
    assert_eq!(*IBig::ZERO.to_be_bytes(), empty);
    assert_eq!(*IBig::NEG_ONE.to_be_bytes(), [255]);
    assert_eq!(IBig::from_be_bytes(&[255]), IBig::NEG_ONE);
    assert_eq!(IBig::from_be_bytes(&[255; 100]), IBig::NEG_ONE);
    let bytes = [
        200, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17,
    ];
    assert_eq!(*IBig::from_be_bytes(&bytes).to_be_bytes(), bytes);
}

#[test]
fn test_be_le_bytes_roundtrip_negative_power_of_two() {
    for v in [
        IBig::from(i64::MIN),
        IBig::from(i128::MIN),
        -(IBig::ONE << 128),
        -(IBig::ONE << 192),
        -(IBig::ONE << 256),
        -(IBig::ONE << 1000),
    ] {
        assert_eq!(IBig::from_be_bytes(&v.to_be_bytes()), v, "be round-trip for {v}");
        assert_eq!(IBig::from_le_bytes(&v.to_le_bytes()), v, "le round-trip for {v}");
    }
}

#[test]
fn test_from_to_chunks() {
    let empty: [UBig; 0] = [];
    assert_eq!(*UBig::ZERO.to_chunks(1), empty);
    assert_eq!(*UBig::ONE.to_chunks(1), [UBig::ONE]);
    assert_eq!(*UBig::ONE.to_chunks(10), [UBig::ONE]);
    assert_eq!(*ubig!(0xabcd).to_chunks(4), [ubig!(0xd), ubig!(0xc), ubig!(0xb), ubig!(0xa)]);
    assert_eq!(*ubig!(0xabcd).to_chunks(8), [ubig!(0xcd), ubig!(0xab)]);
    assert_eq!(*ubig!(0xabcd).to_chunks(12), [ubig!(0xbcd), ubig!(0xa)]);
    assert_eq!(*ubig!(0xabcd).to_chunks(16), [ubig!(0xabcd)]);
    assert_eq!(
        *ubig!(0x123456789abcdef).to_chunks(17),
        [ubig!(0x1cdef), ubig!(0x1c4d5), ubig!(0xd159), ubig!(0x24)]
    );
    assert_eq!(
        *ubig!(0x123456789abcdef0123456789abcdef0123456789abcdef).to_chunks(29),
        [
            ubig!(0x9abcdef),
            ubig!(0x91a2b3c),
            ubig!(0xaf37bc0),
            ubig!(0x68acf13),
            ubig!(0x1cdef012),
            ubig!(0x2b3c4d5),
            ubig!(0x48d)
        ]
    );
    assert_eq!(
        *ubig!(0x123456789abcdef0123456789abcdef0123456789abcdef).to_chunks(64),
        [
            ubig!(0x123456789abcdef),
            ubig!(0x123456789abcdef),
            ubig!(0x123456789abcdef)
        ]
    );

    assert_eq!(UBig::from_chunks(empty.iter(), 1), UBig::ZERO);
    assert_eq!(UBig::from_chunks([ubig!(1)].iter(), 1), UBig::ONE);
    assert_eq!(UBig::from_chunks([ubig!(1)].iter(), 10), UBig::ONE);

    let test_cases = [
        (ubig!(0xffff), vec![1, 3]),
        (ubig!(0xfefefefe), vec![3, 4]),
        (ubig!(0xffffffff000000001), vec![16, 32, 64, 65, 66]),
        (
            ubig!(0xffffffff00000000ffffffff00000000ffffffff00000000ffffffff00000000),
            vec![13, 32, 64],
        ),
    ];
    for (n, chunk_bits) in test_cases {
        for bits in chunk_bits {
            assert_eq!(UBig::from_chunks(n.to_chunks(bits).iter(), bits), n);
        }
    }
}

#[test]
#[should_panic]
fn test_from_to_chunks_error() {
    let _ = UBig::ONE.to_chunks(0);
    let _ = UBig::from_chunks([].iter(), 0);
}

#[test]
fn test_ubig_from_unsigned() {
    assert_eq!(UBig::from(0xf1u8), UBig::from_be_bytes(&[0xf1]));
    assert_eq!(UBig::from(0xf123u16), UBig::from_be_bytes(&[0xf1, 0x23]));
    assert_eq!(UBig::from(0xf1234567u32), UBig::from_be_bytes(&[0xf1, 0x23, 0x45, 0x67]));
    assert_eq!(
        UBig::from(0xf123456701234567u64),
        UBig::from_be_bytes(&[0xf1, 0x23, 0x45, 0x67, 0x01, 0x23, 0x45, 0x67])
    );
    assert_eq!(
        UBig::from(0xf1234567012345670123456701234567u128),
        UBig::from_be_bytes(&[
            0xf1, 0x23, 0x45, 0x67, 0x01, 0x23, 0x45, 0x67, 0x01, 0x23, 0x45, 0x67, 0x01, 0x23,
            0x45, 0x67
        ])
    );

    assert_eq!(UBig::from(5u128), UBig::from_be_bytes(&[5]));
    assert_eq!(UBig::from(5usize), UBig::from_be_bytes(&[5]));
}

#[test]
fn test_ubig_from_bool() {
    assert_eq!(UBig::from(false), UBig::from(0u8));
    assert_eq!(UBig::from(true), UBig::from(1u8));
}

#[test]
fn test_ubig_from_signed() {
    assert!(UBig::try_from(-5i32).is_err());
    assert_eq!(UBig::try_from(5i32), Ok(UBig::from(5u32)));
    assert_eq!(UBig::try_from(5i128 << 120), Ok(UBig::from(5u128 << 120)));
}

#[test]
fn test_ubig_to_unsigned() {
    assert_eq!(u8::try_from(UBig::from(0xeeu8)), Ok(0xeeu8));
    assert!(u8::try_from(UBig::from(0x123u16)).is_err());

    assert_eq!(u16::try_from(UBig::from(0x1234u16)), Ok(0x1234u16));
    assert!(u16::try_from(UBig::from(0x12345u32)).is_err());

    assert_eq!(u32::try_from(UBig::from(0xf1234567u32)), Ok(0xf1234567u32));
    assert!(u32::try_from(UBig::from(0x101234567u64)).is_err());

    assert_eq!(u64::try_from(UBig::from(0xf123456789abcdefu64)), Ok(0xf123456789abcdefu64));
    assert!(u64::try_from(UBig::from(0x10123456789abcdefu128)).is_err());

    assert_eq!(
        u128::try_from(UBig::from(0xf123456789abcdef0123456789abcdefu128)),
        Ok(0xf123456789abcdef0123456789abcdefu128)
    );

    let big = UBig::from_be_bytes(&[1, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15]);
    assert!(u8::try_from(&big).is_err());
    assert!(u128::try_from(&big).is_err());

    assert_eq!(usize::try_from(UBig::from(5u8)), Ok(5usize));
}

#[test]
fn test_ubig_to_signed() {
    assert_eq!(i8::try_from(UBig::from(0x7eu8)), Ok(0x7ei8));
    assert!(i8::try_from(UBig::from(0xeeu8)).is_err());
    assert!(i8::try_from(UBig::from(0x100u16)).is_err());

    assert_eq!(i16::try_from(&UBig::from(0x1234u16)), Ok(0x1234i16));
    assert!(i16::try_from(UBig::from(0x8234u32)).is_err());

    assert_eq!(i32::try_from(UBig::from(0x61234567u32)), Ok(0x61234567i32));
    assert!(i32::try_from(UBig::from(0x91234567u32)).is_err());

    assert_eq!(i64::try_from(UBig::from(0x3123456789abcdefu64)), Ok(0x3123456789abcdefi64));
    assert!(i64::try_from(UBig::from(0xf123456789abcdefu64)).is_err());

    assert_eq!(
        i128::try_from(UBig::from(0x6123456789abcdef0123456789abcdefu128)),
        Ok(0x6123456789abcdef0123456789abcdefi128)
    );
    assert!(i128::try_from(UBig::from(0xf123456789abcdef0123456789abcdefu128)).is_err());

    let big = UBig::from_be_bytes(&[1, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15]);
    assert!(i8::try_from(&big).is_err());
    assert!(i128::try_from(&big).is_err());

    assert_eq!(isize::try_from(UBig::from(5u8)), Ok(5isize));
}

#[test]
fn test_ibig_from_unsigned() {
    assert_eq!(IBig::ZERO, IBig::from(UBig::ZERO));
    assert_eq!(IBig::from(100u32), IBig::from(UBig::from(100u32)));
}

#[test]
fn test_ibig_from_bool() {
    assert_eq!(IBig::from(false), IBig::from(0u8));
    assert_eq!(IBig::from(true), IBig::from(1u8));
}

#[test]
fn test_ibig_from_signed() {
    assert_eq!(IBig::ZERO, IBig::from(UBig::ZERO));
    assert_eq!(IBig::from(100i32), IBig::from(UBig::from(100u32)));
    assert_eq!(IBig::from(-0xeei32).in_radix(16).to_string(), "-ee");
}

#[test]
fn test_ibig_to_unsigned() {
    assert_eq!(u8::try_from(IBig::ZERO), Ok(0u8));
    assert_eq!(u8::try_from(IBig::from(0x7fi32)), Ok(0x7fu8));
    assert_eq!(u8::try_from(&IBig::from(0xffi32)), Ok(0xffu8));
    assert!(u8::try_from(IBig::from(0x100i32)).is_err());
    assert!(u8::try_from(IBig::from(-1i32)).is_err());
    assert!(u8::try_from(IBig::from(-0x7fi32)).is_err());
    assert!(u8::try_from(IBig::from(-0x80i32)).is_err());
}

#[test]
fn test_ibig_to_signed() {
    assert_eq!(i8::try_from(IBig::ZERO), Ok(0i8));
    assert_eq!(i8::try_from(&IBig::from(0x7fi32)), Ok(0x7fi8));
    assert!(i8::try_from(IBig::from(0x80i32)).is_err());
    assert!(i8::try_from(IBig::from(0xffi32)).is_err());
    assert!(i8::try_from(IBig::from(0x100i32)).is_err());
    assert_eq!(i8::try_from(IBig::from(-1i32)), Ok(-1i8));
    assert_eq!(i8::try_from(IBig::from(-0x7fi32)), Ok(-0x7fi8));
    assert_eq!(i8::try_from(IBig::from(-0x80i32)), Ok(-0x80i8));
    assert!(i8::try_from(IBig::from(-0x81i32)).is_err());
    assert!(i8::try_from(IBig::from(-0x100i32)).is_err());
}

#[test]
fn test_ubig_to_ibig() {
    assert_eq!(IBig::from(UBig::ZERO), IBig::ZERO);
    assert_eq!(IBig::from(UBig::from(100u32)), IBig::from(100i32));
}

#[test]
fn test_ibig_to_ubig() {
    assert_eq!(UBig::try_from(IBig::ZERO), Ok(UBig::ZERO));
    assert_eq!(UBig::try_from(IBig::from(1000i32)), Ok(UBig::from(1000u32)));
    assert!(UBig::try_from(IBig::from(-1000i32)).is_err());
}

#[test]
#[allow(clippy::float_cmp)]
fn test_to_f32() {
    assert_eq!(ubig!(0).to_f32(), Exact(0.0f32));
    assert_eq!(f32::try_from(ubig!(0)).unwrap(), 0.0f32);
    assert_eq!(ubig!(7).to_f32(), Exact(7.0f32));
    assert_eq!(f32::try_from(ubig!(7)).unwrap(), 7.0f32);
    // 2^24 - 1 is still exactly representable
    assert_eq!(ubig!(0xffffff).to_f32(), Exact(16777215.0f32));
    assert_eq!(f32::try_from(ubig!(0xffffff)).unwrap(), 16777215.0f32);
    assert_eq!(ubig!(0x1000000).to_f32(), Exact(16777216.0f32));
    assert_eq!(f32::try_from(ubig!(0x1000000)).unwrap(), 16777216.0f32);
    // Now round to even should begin.
    assert_eq!(ubig!(0x1000001).to_f32(), Inexact(16777216.0f32, Negative));
    assert_eq!(f32::try_from(ubig!(0x1000001)), Err(LossOfPrecision));
    assert_eq!(ubig!(0x1000002).to_f32(), Exact(16777218.0f32));
    assert_eq!(f32::try_from(ubig!(0x1000002)), Err(LossOfPrecision));
    assert_eq!(ubig!(0x1000003).to_f32(), Inexact(16777220.0f32, Positive));
    assert_eq!(ubig!(0x1000004).to_f32(), Exact(16777220.0f32));
    assert_eq!(ubig!(0x1000005).to_f32(), Inexact(16777220.0f32, Negative));

    let check_shift = |i: usize| {
        let scale = ((i as u32) as f32).exp2();
        let lo = (0xfff3330 as f32) * scale;
        let hi = (0xfff3340 as f32) * scale;
        let hi2 = (0xfff3350 as f32) * scale;
        let cases = [
            (ubig!(0xfff3330) << i, Exact(lo)),
            (ubig!(0xfff3331) << i, Inexact(lo, Negative)),
            (ubig!(0xfff3337) << i, Inexact(lo, Negative)),
            (ubig!(0xfff3338) << i, Inexact(hi, Positive)),
            ((ubig!(0xfff3338) << i) + ubig!(1), Inexact(hi, Positive)),
            (ubig!(0xfff3339) << i, Inexact(hi, Positive)),
            (ubig!(0xfff3347) << i, Inexact(hi, Negative)),
            (ubig!(0xfff3348) << i, Inexact(hi, Negative)),
            ((ubig!(0xfff3348) << i) + ubig!(1), Inexact(hi2, Positive)),
            (ubig!(0xfff3349) << i, Inexact(hi2, Positive)),
        ];
        for (value, want) in cases {
            assert_eq!(value.to_f32(), want, "f32 shift {i}");
        }
    };
    for &i in &[10usize, 16, 23, 24, 25, 30, 53, 79, 100] {
        check_shift(i);
    }

    assert!((ubig!(0xffffff7) << 100).to_f32().value() < f32::INFINITY);
    assert_eq!((ubig!(0xffffff8) << 100).to_f32(), Inexact(f32::INFINITY, Positive));
    assert_eq!((ubig!(1) << 1000).to_f32(), Inexact(f32::INFINITY, Positive));

    assert_eq!(ibig!(0).to_f32(), Exact(0.0f32));
    assert_eq!(f32::try_from(ibig!(0)).unwrap(), 0.0f32);
    assert_eq!(ibig!(7).to_f32(), Exact(7.0f32));
    assert_eq!(f32::try_from(ibig!(7)).unwrap(), 7.0f32);
    assert_eq!(ibig!(-7).to_f32(), Exact(-7.0f32));
    assert_eq!(f32::try_from(ibig!(-7)).unwrap(), -7.0f32);
    assert_eq!(ibig!(-0x1000000).to_f32(), Exact(-16777216.0f32));
    assert_eq!(f32::try_from(ibig!(-0x1000000)).unwrap(), -16777216.0f32);
    assert_eq!(ibig!(-0x1000001).to_f32(), Inexact(-16777216.0f32, Positive));
    assert_eq!(f32::try_from(ibig!(-0x1000001)), Err(LossOfPrecision));
    assert!((ibig!(-0xffffff7) << 100).to_f32().value() > -f32::INFINITY);
    assert_eq!((ibig!(-0xffffff8) << 100).to_f32(), Inexact(f32::NEG_INFINITY, Negative));
}

#[test]
#[allow(clippy::float_cmp)]
fn test_to_f64() {
    assert_eq!(ubig!(0).to_f64(), Exact(0.0f64));
    assert_eq!(f64::try_from(ubig!(0)).unwrap(), 0.0f64);
    assert_eq!(ubig!(7).to_f64(), Exact(7.0f64));
    assert_eq!(f64::try_from(ubig!(7)).unwrap(), 7.0f64);
    // 2^53 - 1 is still exactly representable
    assert_eq!(ubig!(0x1fffffffffffff).to_f64(), Exact(9007199254740991.0f64));
    assert_eq!(f64::try_from(ubig!(0x1fffffffffffff)).unwrap(), 9007199254740991.0f64);
    assert_eq!(ubig!(0x20000000000000).to_f64(), Exact(9007199254740992.0f64));
    assert_eq!(f64::try_from(ubig!(0x20000000000000)).unwrap(), 9007199254740992.0f64);
    // Now round to even should begin.
    assert_eq!(ubig!(0x20000000000001).to_f64(), Inexact(9007199254740992.0f64, Negative));
    assert_eq!(f64::try_from(ubig!(0x20000000000001)), Err(LossOfPrecision));
    assert_eq!(ubig!(0x20000000000002).to_f64(), Exact(9007199254740994.0f64));
    assert_eq!(f64::try_from(ubig!(0x20000000000002)), Err(LossOfPrecision));
    assert_eq!(ubig!(0x20000000000003).to_f64(), Inexact(9007199254740996.0f64, Positive));
    assert_eq!(ubig!(0x20000000000004).to_f64(), Exact(9007199254740996.0f64));
    assert_eq!(ubig!(0x20000000000005).to_f64(), Inexact(9007199254740996.0f64, Negative));

    let check_shift = |i: usize| {
        let scale = ((i as u32) as f64).exp2();
        let lo = (0x1ffffffffff3330u64 as f64) * scale;
        let hi = (0x1ffffffffff3340u64 as f64) * scale;
        let hi2 = (0x1ffffffffff3350u64 as f64) * scale;
        let cases = [
            (ubig!(0x1ffffffffff3330) << i, Exact(lo)),
            (ubig!(0x1ffffffffff3331) << i, Inexact(lo, Negative)),
            (ubig!(0x1ffffffffff3337) << i, Inexact(lo, Negative)),
            (ubig!(0x1ffffffffff3338) << i, Inexact(hi, Positive)),
            ((ubig!(0x1ffffffffff3338) << i) + ubig!(1), Inexact(hi, Positive)),
            (ubig!(0x1ffffffffff3339) << i, Inexact(hi, Positive)),
            (ubig!(0x1ffffffffff3347) << i, Inexact(hi, Negative)),
            (ubig!(0x1ffffffffff3348) << i, Inexact(hi, Negative)),
            ((ubig!(0x1ffffffffff3348) << i) + ubig!(1), Inexact(hi2, Positive)),
            (ubig!(0x1ffffffffff3349) << i, Inexact(hi2, Positive)),
        ];
        for (value, want) in cases {
            assert_eq!(value.to_f64(), want, "f64 shift {i}");
        }
    };
    for &i in &[10usize, 32, 52, 53, 54, 64, 100, 255, 500] {
        check_shift(i);
    }

    assert!((ubig!(0x1fffffffffffff7) << 967).to_f64().value() < f64::INFINITY);
    assert_eq!((ubig!(0x1fffffffffffff8) << 967).to_f64(), Inexact(f64::INFINITY, Positive));
    assert_eq!((ubig!(1) << 10000).to_f64(), Inexact(f64::INFINITY, Positive));

    assert_eq!(ibig!(0).to_f64(), Exact(0.0f64));
    assert_eq!(f64::try_from(ibig!(0)).unwrap(), 0.0f64);
    assert_eq!(ibig!(7).to_f64(), Exact(7.0f64));
    assert_eq!(f64::try_from(ibig!(7)).unwrap(), 7.0f64);
    assert_eq!(ibig!(-7).to_f64(), Exact(-7.0f64));
    assert_eq!(f64::try_from(ibig!(-7)).unwrap(), -7.0f64);
    assert_eq!(ibig!(-0x20000000000000).to_f64(), Exact(-9007199254740992.0f64));
    assert_eq!(f64::try_from(ibig!(-0x20000000000000)).unwrap(), -9007199254740992.0f64);
    assert_eq!(ibig!(-0x20000000000001).to_f64(), Inexact(-9007199254740992.0f64, Positive));
    assert_eq!(f64::try_from(ibig!(-0x20000000000001)), Err(LossOfPrecision));
    assert!((ibig!(-0x1fffffffffffff7) << 967).to_f64().value() > -f64::INFINITY);
    assert_eq!(
        (ibig!(-0x1fffffffffffff8) << 967).to_f64(),
        Inexact(f64::NEG_INFINITY, Negative)
    );
}

/// Regression test: a magnitude at `DoubleWord::MAX` rounds up to the next power
/// of two as f64, and the saturating `f as DoubleWord` round-trip used to clamp
/// back to `DoubleWord::MAX` and report that inexact conversion as `Exact`.
#[cfg(target_pointer_width = "64")]
#[test]
fn test_to_f64_dword_max_boundary() {
    // 2^128 - 1 == DoubleWord::MAX on 64-bit Word targets; it fits a single DoubleWord,
    // so this exercises the `to_f64_small` fast path.
    let two_pow_128: f64 = 2f64.powi(128);
    let max = ubig!(340282366920938463463374607431768211455);
    assert_eq!(max.to_f64(), Inexact(two_pow_128, Positive));
    let neg_max = -ibig!(340282366920938463463374607431768211455);
    assert_eq!(neg_max.to_f64(), Inexact(-two_pow_128, Negative));

    // One below the boundary still rounds up to 2^128; the guard must report it Inexact.
    assert_eq!((max - ubig!(1)).to_f64(), Inexact(two_pow_128, Positive));

    // A clearly representable value below the saturation zone is still Exact — the
    // guard must not be over-eager.
    assert_eq!((ubig!(1) << 127).to_f64(), Exact(2f64.powi(127)));
}

#[cfg(not(any(target_pointer_width = "16", force_bits = "16")))]
#[test]
fn test_from_u64_i64_const() {
    const U64_ZERO: UBig = UBig::from_u64(0);
    const U64_SMALL: UBig = UBig::from_u64(42);
    const U64_MAX: UBig = UBig::from_u64(u64::MAX);
    const U64_LARGE: UBig = UBig::from_u64(10_939_058_860_032_000);

    assert_eq!(U64_ZERO, UBig::ZERO);
    assert_eq!(U64_SMALL, UBig::from(42u64));
    assert_eq!(U64_MAX, UBig::from(u64::MAX));
    assert_eq!(U64_LARGE, UBig::from(10_939_058_860_032_000u64));

    const I64_ZERO: IBig = IBig::from_i64(0);
    const I64_POSITIVE: IBig = IBig::from_i64(42);
    const I64_NEGATIVE: IBig = IBig::from_i64(-42);
    const I64_MAX: IBig = IBig::from_i64(i64::MAX);
    const I64_MIN: IBig = IBig::from_i64(i64::MIN);

    assert_eq!(I64_ZERO, IBig::ZERO);
    assert_eq!(I64_POSITIVE, IBig::from(42i64));
    assert_eq!(I64_NEGATIVE, IBig::from(-42i64));
    assert_eq!(I64_MAX, IBig::from(i64::MAX));
    assert_eq!(I64_MIN, IBig::from(i64::MIN));
}

#[test]
fn test_from_f32() {
    assert_eq!(UBig::try_from(0f32), Ok(ubig!(0)));
    assert_eq!(UBig::try_from(1f32), Ok(ubig!(1)));
    assert_eq!(UBig::try_from(-1f32), Err(OutOfBounds));
    assert_eq!(UBig::try_from(f32::INFINITY), Err(OutOfBounds));
    assert_eq!(UBig::try_from(f32::NEG_INFINITY), Err(OutOfBounds));
    assert_eq!(UBig::try_from(f32::NAN), Err(OutOfBounds));

    assert_eq!(UBig::try_from(1e10f32), Ok(ubig!(10000000000)));
    assert_eq!(UBig::try_from(1e20f32), Ok(ubig!(100000002004087734272)));
}

#[test]
fn test_from_f64() {
    assert_eq!(UBig::try_from(0f64), Ok(ubig!(0)));
    assert_eq!(UBig::try_from(1f64), Ok(ubig!(1)));
    assert_eq!(UBig::try_from(-1f64), Err(OutOfBounds));
    assert_eq!(UBig::try_from(f64::INFINITY), Err(OutOfBounds));
    assert_eq!(UBig::try_from(f64::NEG_INFINITY), Err(OutOfBounds));
    assert_eq!(UBig::try_from(f64::NAN), Err(OutOfBounds));

    assert_eq!(UBig::try_from(1e10f64), Ok(ubig!(10000000000)));
    assert_eq!(UBig::try_from(1e20f64), Ok(ubig!(100000000000000000000)));
    assert_eq!(UBig::try_from(1e30f64), Ok(ubig!(1000000000000000019884624838656)));
    assert_eq!(UBig::try_from(1e40f64), Ok(ubig!(10000000000000000303786028427003666890752)));
}

// The wide-mantissa sticky bit participates in the rounding decision: every low bit
// below the round bit counts.

#[test]
fn test_to_float_sticky_bit_below_round_bit() {
    let p = |k: usize| UBig::ONE << k;

    // f64: the mantissa covers bits 199..=147 and the round bit is bit 146
    let up = 2f64.powi(199) + 2f64.powi(147);
    let down = 2f64.powi(199);
    assert_eq!((p(199) + p(146) + p(145)).to_f64(), Inexact(up, Positive));
    assert_eq!((p(199) + p(146) + p(144)).to_f64(), Inexact(up, Positive));
    assert_eq!((p(199) + p(146) + p(0)).to_f64(), Inexact(up, Positive));
    assert_eq!((p(199) + p(146)).to_f64(), Inexact(down, Negative));
    assert_eq!((p(199) + p(147) + p(146)).to_f64(), Inexact(down + 2f64.powi(148), Positive));
    assert_eq!((p(199) + p(145)).to_f64(), Inexact(down, Negative));
    assert_eq!((p(199) + p(144)).to_f64(), Inexact(down, Negative));
    assert_eq!(IBig::from(p(199) + p(145)).to_f64(), Inexact(down, Negative));
    assert_eq!((-IBig::from(p(199) + p(146) + p(145))).to_f64(), Inexact(-up, Negative));

    // f32: the mantissa covers bits 99..=76 and the round bit is bit 75
    let up = 2f32.powi(99) + 2f32.powi(76);
    let down = 2f32.powi(99);
    for k in [74, 73, 72, 70, 64, 1, 0] {
        assert_eq!((p(99) + p(75) + p(k)).to_f32(), Inexact(up, Positive), "k = {}", k);
        assert_eq!((p(99) + p(k)).to_f32(), Inexact(down, Negative), "k = {}", k);
    }
    assert_eq!((p(99) + p(75)).to_f32(), Inexact(down, Negative));
    assert_eq!((p(99) + p(76)).to_f32(), Exact(up));

    // a single low bit at every position, for several sizes
    for n in [65usize, 100, 129, 200, 566, 1000] {
        let top = p(n - 1);
        for k in 0..n - 1 {
            let x = &top + p(k);
            let exact64 = k + 53 >= n;
            let f = x.to_f64();
            assert_eq!(matches!(f, Exact(_)), exact64, "n = {}, k = {}", n, k);
            let expected = if exact64 {
                2f64.powi(n as i32 - 1) + 2f64.powi(k as i32)
            } else {
                2f64.powi(n as i32 - 1)
            };
            assert_eq!(f.value(), expected, "n = {}, k = {}", n, k);

            if n <= 128 {
                let exact32 = k + 24 >= n;
                let f = x.to_f32();
                assert_eq!(matches!(f, Exact(_)), exact32, "n = {}, k = {}", n, k);
            }
        }
    }
}
#[test]
fn test_ibig_from_float_truncates() {
    // the fractional part is dropped (rounding towards zero) regardless of the sign
    assert_eq!(IBig::try_from(0.5f64), Ok(ibig!(0)));
    assert_eq!(IBig::try_from(-0.5f64), Ok(ibig!(0)));
    assert_eq!(IBig::try_from(-0.25f64), Ok(ibig!(0)));
    assert_eq!(IBig::try_from(-1e-300f64), Ok(ibig!(0)));
    assert_eq!(IBig::try_from(1.5f64), Ok(ibig!(1)));
    assert_eq!(IBig::try_from(-1.5f64), Ok(ibig!(-1)));
    assert_eq!(IBig::try_from(-2.5f64), Ok(ibig!(-2)));
    assert_eq!(IBig::try_from(-2.75f64), Ok(ibig!(-2)));
    assert_eq!(IBig::try_from(-2.0f64), Ok(ibig!(-2)));
    assert_eq!(IBig::try_from(-3.0f64), Ok(ibig!(-3)));
    assert_eq!(IBig::try_from(-0.5f32), Ok(ibig!(0)));
    assert_eq!(IBig::try_from(-1.5f32), Ok(ibig!(-1)));
    assert_eq!(IBig::try_from(-2.5f32), Ok(ibig!(-2)));
    assert_eq!(IBig::try_from(-f32::from_bits(1)), Ok(ibig!(0)));
    assert_eq!(IBig::try_from(-f64::from_bits(1)), Ok(ibig!(0)));
    assert_eq!(IBig::try_from(-1e30f64), Ok(-IBig::try_from(1e30f64).unwrap()));

    for f in [
        0.25f64,
        0.5,
        0.99,
        1.0,
        1.5,
        2.5,
        1e10 + 0.5,
        4503599627370495.5,
        1e300,
    ] {
        let pos = IBig::try_from(f).unwrap();
        assert_eq!(IBig::try_from(-f).unwrap(), -&pos, "f = {}", f);
        assert_eq!(IBig::from(UBig::try_from(f).unwrap()), pos, "f = {}", f);
        if f < 1e18 {
            assert_eq!(pos, IBig::from(f.trunc() as i64));
        }
    }
    assert!(IBig::try_from(f64::NAN).is_err());
    assert!(IBig::try_from(f64::NEG_INFINITY).is_err());
}

#[test]
fn test_from_chunks_overlapping() {
    let chunk_bits = 1usize << 16;
    let chunks = [UBig::ONE, UBig::ONE];
    assert_eq!(
        UBig::from_chunks(chunks.iter(), chunk_bits),
        (UBig::ONE << chunk_bits) + UBig::ONE
    );

    // a single chunk is returned as is whatever the size of the chunks
    let chunks = [UBig::from(5u8)];
    assert_eq!(UBig::from_chunks(chunks.iter(), usize::MAX), UBig::from(5u8));
    let chunks = [UBig::ones(200)];
    assert_eq!(UBig::from_chunks(chunks.iter(), 1), UBig::ones(200));

    // chunks larger than chunk_bits are summed, carries included
    let ones = UBig::ones(200);
    for chunk_bits in [1, 3, 63, 64, 65, 127, 128, 129, 200, 1000] {
        let chunks = [ones.clone(), ones.clone(), UBig::ONE, ones.clone()];
        let expected = &ones
            + (&ones << chunk_bits)
            + (UBig::ONE << (2 * chunk_bits))
            + (&ones << (3 * chunk_bits));
        assert_eq!(UBig::from_chunks(chunks.iter(), chunk_bits), expected, "{}", chunk_bits);

        let chunks = [UBig::ZERO, UBig::ZERO, ones.clone(), UBig::ZERO];
        assert_eq!(UBig::from_chunks(chunks.iter(), chunk_bits), &ones << (2 * chunk_bits));
    }
}

#[test]
#[should_panic]
fn test_from_chunks_zero_bits_empty() {
    let _ = UBig::from_chunks([].iter(), 0);
}

#[test]
#[should_panic]
fn test_from_chunks_zero_bits_nonempty() {
    let _ = UBig::from_chunks([UBig::from(1u8), UBig::from(2u8)].iter(), 0);
}

// The top chunk of these sits at the bit 2 * (usize::MAX / 2 + 1), a position that does not
// fit in a `usize`.

#[test]
#[should_panic(expected = "the result is too large to be represented")]
fn test_from_chunks_result_too_large() {
    let _ = UBig::from_chunks([UBig::ONE, UBig::ONE, UBig::ONE].iter(), usize::MAX / 2 + 1);
}

#[test]
#[should_panic]
fn test_to_chunks_zero_bits() {
    let _ = UBig::ONE.to_chunks(0);
}

#[test]
fn test_to_f32_rounding_up_to_power_of_two() {
    // 2^64 - 1 rounds up to 2^64 (it must not be reported as exact, on any word size)
    let two_pow_64 = 18446744073709551616.0f32;
    assert_eq!(UBig::from(u64::MAX).to_f32(), Inexact(two_pow_64, Positive));
    assert_eq!(IBig::from(u64::MAX).to_f32(), Inexact(two_pow_64, Positive));
    assert_eq!((-IBig::from(u64::MAX)).to_f32(), Inexact(-two_pow_64, Negative));
    assert_eq!((UBig::from(u64::MAX) + 1u8).to_f32(), Exact(two_pow_64));
    assert_eq!(UBig::from(u32::MAX).to_f32(), Inexact(4294967296.0f32, Positive));
    assert_eq!((UBig::from(u32::MAX) + 1u8).to_f32(), Exact(4294967296.0f32));
    assert_eq!(UBig::from(u16::MAX).to_f32(), Exact(65535.0f32));
    assert_eq!(UBig::from(u128::MAX).to_f32(), Inexact(f32::INFINITY, Positive));
    assert_eq!(UBig::from(u64::MAX).to_f64(), Inexact(18446744073709551616.0f64, Positive));
    assert_eq!(
        UBig::from(u128::MAX).to_f64(),
        Inexact(340282366920938463463374607431768211456.0f64, Positive)
    );
}

#[test]
fn test_ubig_from_float_truncates() {
    // the fractional part is dropped (rounding towards zero) before the sign is
    // checked, so a negative value in (-1, 0) converts to zero, as in IBig and
    // in the primitive unsigned integers
    for f in [-0.0f64, -0.5, -0.25, -0.999, -1e-300, -f64::from_bits(1)] {
        assert_eq!(UBig::try_from(f), Ok(ubig!(0)), "f = {}", f);
        assert_eq!(IBig::try_from(f), Ok(ibig!(0)), "f = {}", f);
    }
    for f in [-0.0f32, -0.5, -0.999, -f32::from_bits(1)] {
        assert_eq!(UBig::try_from(f), Ok(ubig!(0)), "f = {}", f);
    }
    assert_eq!(UBig::try_from(0.999f64), Ok(ubig!(0)));
    assert_eq!(UBig::try_from(1.5f32), Ok(ubig!(1)));

    // values at or below -1 stay out of bounds
    for f in [-1.0f64, -1.5, -2.0, -1e30, f64::MIN] {
        assert_eq!(UBig::try_from(f), Err(OutOfBounds), "f = {}", f);
    }
    for f in [-1.0f32, -1.5, f32::MIN] {
        assert_eq!(UBig::try_from(f), Err(OutOfBounds), "f = {}", f);
    }
    assert!(UBig::try_from(f64::NAN).is_err());
    assert!(UBig::try_from(f64::NEG_INFINITY).is_err());
    assert!(UBig::try_from(f64::INFINITY).is_err());
}

#[test]
fn test_to_digits_zero() {
    assert_eq!(UBig::ZERO.to_digits(2), vec![0]);
    assert_eq!(UBig::ZERO.to_digits(10), vec![0]);
    assert_eq!(UBig::ZERO.to_digits(256), vec![0]);
}

#[test]
fn test_to_digits_small() {
    // 83 = 1*81 + 0*27 + 0*9 + 0*3 + 2*1 in base 3
    assert_eq!(UBig::from(83u8).to_digits(3), vec![1, 0, 0, 0, 2]);
    // 255 = ff in base 16
    assert_eq!(UBig::from(255u8).to_digits(16), vec![15, 15]);
    // 256 = 1,0 in base 256
    assert_eq!(UBig::from(256u16).to_digits(256), vec![1, 0]);
    // a single digit stays a single digit
    assert_eq!(UBig::from(5u8).to_digits(10), vec![5]);
}

#[test]
fn test_to_digits_large_base() {
    // a multi-word value, encoded/decoded at a large base (beyond in_radix's 36)
    let n = UBig::from(u128::MAX);
    let digits = n.to_digits(10_000);
    assert!(digits.iter().all(|&d| d < 10_000));
    assert_eq!(UBig::from_digits(10_000, &digits).unwrap(), n);

    // base at Word::MAX exercises the full supported base range
    let digits = n.to_digits(Word::MAX);
    assert!(digits.iter().all(|&d| d < Word::MAX));
    assert_eq!(UBig::from_digits(Word::MAX, &digits).unwrap(), n);
}

#[test]
fn test_from_digits_errors() {
    // empty digit slice
    assert!(UBig::from_digits(10, &[]).is_err());
    // base < 2
    assert!(UBig::from_digits(0, &[0]).is_err());
    assert!(UBig::from_digits(1, &[0]).is_err());
    // digit out of range
    assert!(UBig::from_digits(10, &[9, 10]).is_err());
    assert!(UBig::from_digits(2, &[2]).is_err());
}

#[test]
fn test_to_from_digits_round_trip() {
    let values = [
        UBig::ZERO,
        UBig::ONE,
        UBig::from(123u32),
        UBig::from(u128::MAX),
        UBig::from_str_radix("1234567890abcdef1234567890abcdef", 16).unwrap(),
    ];
    // bases valid on every word width (2..=Word::MAX)
    let bases: &[Word] = &[2, 3, 10, 16, 36, 256, 10_000, Word::MAX];

    for v in &values {
        for &base in bases {
            let digits = v.to_digits(base);
            assert!(digits.iter().all(|&d| d < base), "digit >= base");
            let reconstructed = UBig::from_digits(base, &digits).unwrap();
            assert_eq!(&reconstructed, v, "round trip failed for base {base:?}");
        }
    }
}

#[test]
fn test_from_sign_words_normalize() {
    use dashu_base::Sign;

    assert_eq!(IBig::from_sign_words(Sign::Positive, &[]), IBig::ZERO);
    assert_eq!(IBig::from_sign_words(Sign::Negative, &[]), IBig::ZERO);
    assert_eq!(IBig::from_sign_words(Sign::Negative, &[0]), IBig::ZERO);
    assert_eq!(IBig::from_sign_words(Sign::Negative, &[1, 0]), IBig::NEG_ONE);
    assert_eq!(IBig::from_sign_words(Sign::Negative, &[1]), IBig::NEG_ONE);
    assert_eq!(IBig::from_sign_words(Sign::Positive, &[1]), IBig::ONE);
    assert_eq!(IBig::from_sign_words(Sign::Negative, &[1, 2]).sign(), Sign::Negative);
}

#[test]
fn test_sign_words_roundtrip() {
    // values covering the repr boundaries: zero, small, double word, multi-word
    let values = [
        IBig::ZERO,
        IBig::ONE,
        IBig::NEG_ONE,
        IBig::from(u128::MAX),
        -IBig::from(u128::MAX),
        IBig::from(u128::MAX) * IBig::from(0xdead_beef_cafe_babe_u128),
        -(IBig::from(u128::MAX) * IBig::from(0xdead_beef_cafe_babe_u128)),
    ];
    for v in values {
        let (sign, words) = v.as_sign_words();
        assert_eq!(IBig::from_sign_words(sign, words), v, "value: {v:?}");
    }
}
