use core::str::FromStr;
use dashu_base::{ParseError, Sign};
use dashu_float::{round::mode, DBig, FBig};
use dashu_int::{DoubleWord, IBig, Word};

mod helpers;
type FBin = FBig;
type FOct = FBig<mode::Zero, 8>;
type FHex = FBig<mode::Zero, 16>;

macro_rules! check_fmt {
    ($fmt:literal, $($v:expr => $e:expr),+ $(,)?) => {{ $( assert_eq!(format!($fmt, $v), $e); )+ }};
}
macro_rules! assert_parse_err {
    ($ty:ty, $($s:expr => $e:ident),+ $(,)?) => {{
        $( assert_eq!(<$ty>::from_str($s), Err(ParseError::$e)); )+
    }};
}
macro_rules! check_str_cases {
    ($ty:ty, $cases:expr) => {{
        for (text, man, exp, prec) in $cases {
            let val = <$ty>::from_str(text).unwrap();
            assert_eq!(val, <$ty>::from_parts(IBig::from(man), exp));
            assert_eq!(val.precision(), prec);
        }
    }};
}

#[test]
fn test_default() {
    assert_eq!(FBin::default(), fbig!(0));
    assert_eq!(DBig::default(), dbig!(0));
}

// radix independent cases: (text, mantissa, exponent, precision)
#[rustfmt::skip]
const FROM_STR_COMMON_CASES: [(&str, i64, isize, usize); 28] = [
    ("0.0", 0, 0, 2), (".0", 0, 0, 1), ("1", 1, 0, 1), ("1.", 1, 0, 1), ("010", 1, 1, 3),
    ("010.", 1, 1, 3), (".1", 1, -1, 1), (".010", 1, -2, 3), ("1.0000", 1, 0, 5),
    ("1000.0000", 1, 3, 8), ("0000.0001", 1, -4, 8), ("10_00_.00_00", 1, 3, 8),
    ("00_00._00_01", 1, -4, 8), ("-0.0", 0, 0, 2), ("-.0", 0, 0, 1), ("-1", -1, 0, 1),
    ("-1.", -1, 0, 1), ("-010", -1, 1, 3), ("-010.", -1, 1, 3), ("-.1", -1, -1, 1),
    ("-.010", -1, -2, 3), ("-1.0000", -1, 0, 5), ("+1000.0000", 1, 3, 8),
    ("-1000.0000", -1, 3, 8), ("0000.0001", 1, -4, 8), ("-0000.0001", -1, -4, 8),
    ("-10_00_.00_00", -1, 3, 8), ("-_00_00_._00_01", -1, -4, 8),
];

#[test]
#[rustfmt::skip]
fn test_from_str_decimal() {
    let test_cases = [
        ("2e0", 2, 0, 1), ("10e5", 1, 6, 2), ("-2E-7", -2, -7, 1),
        ("3.e4", 3, 4, 1), ("-.6e-1", -6, -2, 1), ("-12_34_.56_78e9", -12345678, 5, 8),
    ];
    check_str_cases!(DBig, FROM_STR_COMMON_CASES.iter().copied().chain(test_cases));
    assert_parse_err!(DBig,
        "f" => InvalidDigit, "e" => NoDigits, "." => NoDigits, ".e" => NoDigits,
        "-." => NoDigits, "-.e" => NoDigits, "-abc.def" => InvalidDigit,
        "0b1.1" => InvalidDigit, "0o2.2" => InvalidDigit, "0x2.2" => InvalidDigit,
        "一.二" => InvalidDigit, "一.二E三" => InvalidDigit,
    );
}

#[test]
#[rustfmt::skip]
fn test_from_str_binary() {
    let test_cases = [
        ("10b0", 1, 1, 2), ("0110b5", 3, 6, 4), ("-10B-7", -1, -6, 2), ("11.b4", 3, 4, 2),
        ("-.11b4", -3, 2, 2), ("-.0110B-1", -3, -4, 4), ("-1100_0100_.0101_1010b3", -25133, -4, 16),
        ("0x2", 2, 0, 4), ("-0x02", -2, 0, 8), ("0x.2", 1, -3, 4), ("0x2.2", 17, -3, 8),
        ("0xa", 5, 1, 4), ("0xb", 11, 0, 4), ("-0x0_f.2_0", -121, -3, 16), ("0x00100", 1, 8, 20),
        ("-0x010.00", -1, 4, 20), ("0x2p0", 1, 1, 4), ("0x6p5", 3, 6, 4), ("-0x2P-7", -1, -6, 4),
        ("0x3.p4", 3, 4, 4), ("-0x0.6p-1", -3, -4, 8), ("-0x.1p0", -1, -4, 4),
        ("-0xc4.5ap3", -25133, -4, 16), ("0x00001p2", 1, 2, 20), ("-0x001.00p2", -1, 2, 20),
    ];
    check_str_cases!(FBin, FROM_STR_COMMON_CASES.iter().copied().chain(test_cases));
    assert_parse_err!(FBin,
        "p" => InvalidDigit, "." => NoDigits, "1.0e8" => InvalidDigit,
        "0o2.2" => InvalidDigit, "一.二" => InvalidDigit, "一.二p三" => InvalidDigit,
        // prefix `0x` is required in following cases
        "1p8" => InvalidDigit, ".1p8" => InvalidDigit, "1.0p8" => InvalidDigit,
    );
}

#[test]
#[rustfmt::skip]
fn test_from_str_oct_hex() {
    let oct_cases = [
        ("10o0", 1, 1, 2), ("0770o5", 63, 6, 4), ("-30O-7", -3, -6, 2),
        ("11.o4", 9, 4, 2), ("-.11o4", -9, 2, 2), ("-.0700O-1", -7, -3, 4),
        ("-06_25_.13_30o3", -207451, 0, 8),
    ];
    check_str_cases!(FOct, FROM_STR_COMMON_CASES.iter().copied().chain(oct_cases));
    assert_parse_err!(FOct,
        "f" => InvalidDigit, "O" => NoDigits, "." => NoDigits,
        "1.0e8" => InvalidDigit, "0b1.1" => InvalidDigit, "0o2.2" => InvalidDigit,
        "0x3O0" => InvalidDigit, "-0x.1o0" => InvalidDigit,
        "一.二" => InvalidDigit, "一.二o三" => InvalidDigit,
    );
    let hex_cases = [
        ("10h0", 1, 1, 2), ("0bb0h5", 187, 6, 4), ("-d0H-7", -13, -6, 2),
        ("11.h4", 17, 4, 2), ("-.11h4", -17, 2, 2), ("-.0f00H-1", -15, -3, 4),
        ("-0a_db_.74h-3", -711540, -5, 6),
    ];
    check_str_cases!(FHex, FROM_STR_COMMON_CASES.iter().copied().chain(hex_cases));
    assert_parse_err!(FHex,
        "H" => NoDigits, "." => NoDigits, "0o2.2" => InvalidDigit,
        "0x3H0" => InvalidDigit, "-0x.1h0" => InvalidDigit,
        "一.二" => InvalidDigit, "一.二h三" => InvalidDigit,
    );
}

#[test]
#[rustfmt::skip]
fn test_from_str_other_bases() {
    assert_eq!(FBig::<mode::Zero, 3>::from_str("12.21").unwrap(), FBig::<mode::Zero, 3>::from_parts(ibig!(52), -2));
    assert_eq!(FBig::<mode::Zero, 20>::from_str("gg.hh@12").unwrap(), FBig::<mode::Zero, 20>::from_parts(ibig!(134757), 10));
    assert_eq!(FBig::<mode::Zero, 30>::from_str("gg.hh@-12").unwrap(), FBig::<mode::Zero, 30>::from_parts(ibig!(446927), -14));
}

// A zero significand has no digits to infer a precision from, but a requested minimum precision
// still applies to it; without one it counts as the single digit `0`.
#[test]
fn test_from_parts_const_zero_precision() {
    const D: DBig = DBig::from_parts_const(Sign::Positive, 0, -3, Some(4));
    const F: FBin = FBin::from_parts_const(Sign::Negative, 0, 7, Some(20));
    assert!(D.repr().is_pos_zero() && F.repr().is_pos_zero());
    assert_eq!((D.precision(), F.precision()), (4, 20));
    for precision in [1usize, 20, 50, 100, 500] {
        let zero = FBin::from_parts_const(Sign::Positive, 0, 0, Some(precision));
        assert_eq!(zero, FBin::ZERO);
        assert_eq!(zero.precision(), precision);
        let one = FBin::from_parts_const(Sign::Positive, 1, 0, Some(precision));
        assert_eq!(one.precision(), precision);
    }
    assert_eq!(DBig::from_parts_const(Sign::Positive, 0, 0, None).precision(), 1);
    assert_eq!(FBin::from_parts_const(Sign::Negative, 0, 2, None).precision(), 1);
    assert_eq!(DBig::from_parts_const(Sign::Positive, 0, 0, Some(0)).precision(), 1);
}

#[test]
#[rustfmt::skip]
fn test_from_parts() {
    assert_eq!(FBin::from_parts(ibig!(0), 2), FBin::ZERO); assert_eq!(FBin::from_parts(ibig!(-4), -2), FBin::NEG_ONE);
    assert_eq!(FBin::from_parts(ibig!(4), 0), FBin::from_parts(ibig!(1), 2)); assert_eq!(FBin::from_parts(ibig!(-4), 0), FBin::from_parts(ibig!(-1), 2));
    assert_eq!(FBin::from_parts(ibig!(1) << 200, 0), FBin::from_parts(ibig!(1), 200)); assert_eq!(FBin::from_parts_const(Sign::Negative, 0, 2, None), FBin::ZERO);
    assert_eq!(FBin::from_parts_const(Sign::Negative, 1, 0, None), FBin::NEG_ONE); assert_eq!(FBin::from_parts_const(Sign::Positive, 4, 0, None), FBin::from_parts(ibig!(1), 2));
    assert_eq!(FBin::from_parts_const(Sign::Positive, 1 << (Word::BITS - 1), 0, None), FBin::from_parts(ibig!(1), (Word::BITS - 1) as isize));
    assert_eq!(FBin::from_parts_const(Sign::Positive, 1 << (DoubleWord::BITS - 1), 0, None), FBin::from_parts(ibig!(1), (DoubleWord::BITS - 1) as isize));
    assert_eq!(DBig::from_parts(ibig!(0), 2), DBig::ZERO); assert_eq!(DBig::from_parts(ibig!(-100), -2), DBig::NEG_ONE);
    assert_eq!(DBig::from_parts(ibig!(200), 0), DBig::from_parts(ibig!(2), 2)); assert_eq!(DBig::from_parts(ibig!(-400), 0), DBig::from_parts(ibig!(-4), 2));
    assert_eq!(DBig::from_parts(ibig!(10).pow(200), 0), DBig::from_parts(ibig!(1), 200)); assert_eq!(DBig::from_parts_const(Sign::Negative, 0, 2, None), DBig::ZERO);
    assert_eq!(DBig::from_parts_const(Sign::Negative, 100, -2, None), DBig::NEG_ONE);
    assert_eq!(DBig::from_parts_const(Sign::Positive, 200, 0, None), DBig::from_parts(ibig!(2), 2));
    assert_eq!(DBig::from_parts_const(Sign::Negative, 100200, 0, None), DBig::from_parts_const(Sign::Negative, 1002, 2, None));
}
// The const constructors agree with their heap counterparts on the value, the inferred precision
// (trailing zeros included) and exponent saturation.
#[test]
#[rustfmt::skip]
fn test_from_parts_const_matches_from_parts() {
    use dashu_float::Repr;

    fn check<const B: Word>(sig: DoubleWord, exp: isize) {
        for sign in [Sign::Positive, Sign::Negative] {
            let c = FBig::<mode::Zero, B>::from_parts_const(sign, sig, exp, None);
            let h = FBig::<mode::Zero, B>::from_parts(IBig::from_parts(sign, sig.into()), exp);
            assert_eq!(c.repr(), h.repr(), "base {B}: {sig} * B^{exp}");
            assert_eq!(c.precision(), h.precision(), "base {B}: {sig} * B^{exp}");
            assert!(c.repr().digits() <= c.precision());
            let m = FBig::<mode::Zero, B>::from_parts_const(sign, sig, exp, Some(7));
            assert_eq!(m.precision(), h.precision().max(7));
            assert_eq!(&Repr::<B>::new_const(sign, sig, exp), h.repr());
        }
    }
    fn sweep<const B: Word>() {
        let b = B as DoubleWord;
        let mut sigs = vec![1, 2, b - 1, b, b + 1, b * b, 1230, 1200, 1234, DoubleWord::MAX / 2 + 1];
        sigs.extend([DoubleWord::MAX, DoubleWord::MAX - 1]);
        let mut top: DoubleWord = 1;
        while let Some(next) = top.checked_mul(b) { top = next; }
        sigs.extend([top - 1, top, top + 1, top / b, top / b * (b - 1)]);
        if let Some(twice) = top.checked_mul(2) { sigs.extend([twice, twice + 1]); }
        for sig in sigs {
            for exp in [0isize, -2, 5, isize::MIN + 1, isize::MAX - 200] { check::<B>(sig, exp); }
        }
    }
    sweep::<2>();
    sweep::<3>();
    sweep::<10>();
    sweep::<16>();

    // the reported cases; `10^38 + 1` only fits a `DoubleWord` where the word is 64 bits wide
    if DoubleWord::BITS >= 127 {
        let sig = 10u128.pow(38) + 1;
        let c = DBig::from_parts_const(Sign::Positive, sig as DoubleWord, 0, None);
        assert_eq!(c.precision(), 39);
        assert_eq!(&c + DBig::ZERO, DBig::from_parts(IBig::from(sig), 0));
    }
    assert_eq!(DBig::from_parts_const(Sign::Positive, 1230, 0, None).precision(), 4);
    assert_eq!(DBig::from_parts_const(Sign::Positive, 1200, 0, None).precision(), 4);
    assert_eq!(DBig::from_parts_const(Sign::Positive, 10, 0, None).precision(), 2);
    assert_eq!(FBin::from_parts_const(Sign::Positive, 2, 0, None).precision(), 2);
    assert_eq!(DBig::from_parts_const(Sign::Positive, 1230, 0, None) + DBig::ONE, DBig::from_parts(ibig!(1231), 0));
    // folding trailing zeros next to `isize::MAX` saturates like `Repr::new`
    let max_exp = isize::MAX - (DoubleWord::BITS as isize - 2);
    for (sig, exp) in [((1 as DoubleWord) << (DoubleWord::BITS - 2), max_exp), ((1 as DoubleWord) << (DoubleWord::BITS - 1), max_exp), (4, isize::MAX)] {
        let c = Repr::<2>::new_const(Sign::Positive, sig, exp);
        assert_eq!(c, Repr::<2>::new(IBig::from(sig), exp));
        assert_eq!((c.significand(), c.exponent()), (&IBig::ONE, isize::MAX));
    }
    for (sig, exp) in [(100, isize::MAX - 1), (10, isize::MAX), (1000, isize::MAX - 3)] {
        let c = Repr::<10>::new_const(Sign::Negative, sig, exp);
        assert_eq!(c, Repr::<10>::new(-IBig::from(sig), exp));
        assert_eq!(c.exponent(), isize::MAX);
    }
}

#[test]
#[rustfmt::skip]
fn test_format_binary() {
    check_fmt!("{}", fbig!(0x0) => "0", fbig!(0x1) => "1", fbig!(-0x1) => "-1",
        fbig!(0x1p4) => "10000", fbig!(-0x1p-4) => "-0.0001", FBin::INFINITY => "inf",
        FBin::NEG_INFINITY => "-inf", FBin::from_parts(i8::MAX.into(), -4) => "111.1111",
        FBin::from_parts(i16::MIN.into(), -8) => "-10000000");
    check_fmt!("{:.0}", fbig!(0x0) => "0", fbig!(0x1) => "1", fbig!(-0x1) => "-1",
        fbig!(0x1p-1) => "0", fbig!(-0x1p-1) => "-0", fbig!(-0x1p-4) => "-0");
    check_fmt!("{:+.0}", fbig!(-0x1p-1) => "-0");
    check_fmt!("{:.8}", fbig!(0x0) => "0.00000000", fbig!(0x1) => "1.00000000",
        fbig!(-0x1) => "-1.00000000", fbig!(-0x1p-1) => "-0.10000000");
    check_fmt!("{:8.0}", fbig!(0x0) => "       0", fbig!(-0x1) => "      -1", fbig!(-0x1p-1) => "      -0");
    check_fmt!("{:08.0}", fbig!(0x0) => "00000000", fbig!(0x1) => "00000001",
        fbig!(-0x1) => "-0000001", fbig!(-0x1p-1) => "-0000000");
    // width / alignment / fill / sign representatives on one fixed value
    check_fmt!("{:16}", fbig!(0x123p-4) => "      10010.0011", fbig!(-0x123p-4) => "     -10010.0011");
    check_fmt!("{:+16}", fbig!(0x123p-4) => "     +10010.0011");
    check_fmt!("{:016}", fbig!(0x123p-4) => "00000010010.0011", fbig!(-0x123p-4) => "-0000010010.0011");
    check_fmt!("{:=>16}", fbig!(-0x123p-4) => "=====-10010.0011");
    check_fmt!("{:=<+16}", fbig!(0x123p-4) => "+10010.0011=====");
    check_fmt!("{:016.0}", fbig!(-0x123p-4) => "-000000000010010");
    check_fmt!("{:016.8}", fbig!(-0x123p-4) => "-010010.00110000");
    check_fmt!("{:=^16.8}", fbig!(-0x123p-4) => "-10010.00110000=");
}

#[test]
#[rustfmt::skip]
fn test_scientific_format_binary() {
    check_fmt!("{:b}", fbig!(0x0) => "0b0", fbig!(0x1) => "1b0", fbig!(-0x1) => "-1b0",
        fbig!(0x1p4) => "1b4", fbig!(-0x1p-4) => "-1b-4", FBin::INFINITY => "inf",
        FBin::NEG_INFINITY => "-inf", FBin::from_parts(i8::MAX.into(), -4) => "1.111111b2");
    check_fmt!("{:e}", fbig!(0x0) => "0@0", fbig!(0x1) => "1@0", fbig!(-0x1) => "-1@0",
        fbig!(0x1p4) => "1@4", fbig!(-0x1p-4) => "-1@-4", FBin::INFINITY => "inf",
        FBin::from_parts(i16::MIN.into(), -8) => "-1@7");
    check_fmt!("{:x}", fbig!(0x0) => "0x0p0", fbig!(0x1) => "0x1p0", fbig!(-0x1) => "-0x1p0",
        fbig!(0x1p4) => "0x1p4", fbig!(-0x1p-4) => "-0x1p-4", FBin::INFINITY => "inf",
        FBin::from_parts(i8::MAX.into(), -4) => "0x7.fp0");
    check_fmt!("{:X}", fbig!(0x0) => "0x0p0", fbig!(0x1) => "0x1p0", fbig!(-0x1) => "-0x1p0",
        FBin::from_parts(i8::MAX.into(), -4) => "0x7.Fp0");
    check_fmt!("{:.0x}", fbig!(0x0) => "0x0p0", fbig!(0x1) => "0x1p0", fbig!(-0x1) => "-0x1p0",
        fbig!(0x1p-1) => "0x1p-1", fbig!(-0x1p-1) => "-0x1p-1");
    check_fmt!("{:8.0x}", fbig!(0x0) => "   0x0p0", fbig!(-0x1) => "  -0x1p0", fbig!(0x1p-1) => "  0x1p-1");
    check_fmt!("{:08.0x}", fbig!(0x0) => "0x0000p0", fbig!(-0x1) => "-0x001p0", fbig!(0x1p-1) => "0x001p-1");
    check_fmt!("{:.8x}", fbig!(0x0) => "0x0.00000000p0", fbig!(0x1) => "0x1.00000000p0",
        fbig!(-0x1p-1) => "-0x1.00000000p-1");
    check_fmt!("{:12.4x}", fbig!(0x0) => "  0x0.0000p0", fbig!(-0x1) => " -0x1.0000p0",
        fbig!(0x1p-1) => " 0x1.0000p-1");
    check_fmt!("{:012.4x}", fbig!(0x1) => "0x001.0000p0", fbig!(-0x1) => "-0x01.0000p0");
}

#[test]
#[rustfmt::skip]
fn test_format_decimal() {
    check_fmt!("{}", dbig!(0) => "0", dbig!(1) => "1", dbig!(-1) => "-1",
        dbig!(1e4) => "10000", dbig!(-1e-4) => "-0.0001", DBig::INFINITY => "inf",
        DBig::NEG_INFINITY => "-inf", DBig::from_parts(i8::MAX.into(), -1) => "12.7",
        DBig::from_parts(i16::MIN.into(), -2) => "-327.68");
    check_fmt!("{:.0}", dbig!(0) => "0", dbig!(1) => "1", dbig!(-1) => "-1",
        dbig!(1e-1) => "0", dbig!(-1e-1) => "-0", dbig!(9e-1) => "1", dbig!(-99e-1) => "-10");
    check_fmt!("{:.8}", dbig!(0) => "0.00000000", dbig!(1) => "1.00000000",
        dbig!(-1e-1) => "-0.10000000", dbig!(1e-4) => "0.00010000");
    check_fmt!("{:8.0}", dbig!(0) => "       0", dbig!(-1) => "      -1", dbig!(9e-1) => "       1");
    check_fmt!("{:08.0}", dbig!(0) => "00000000", dbig!(-1) => "-0000001", dbig!(99e-1) => "00000010");
    // width / alignment / fill / sign representatives on one fixed value (1.23)
    check_fmt!("{:8}", dbig!(123e-2) => "    1.23", dbig!(-123e-2) => "   -1.23");
    check_fmt!("{:+8}", dbig!(123e-2) => "   +1.23");
    check_fmt!("{:08}", dbig!(123e-2) => "00001.23", dbig!(-123e-2) => "-0001.23");
    check_fmt!("{:=>8}", dbig!(-123e-2) => "===-1.23");
    check_fmt!("{:=<+8}", dbig!(123e-2) => "+1.23===");
    check_fmt!("{:08.0}", dbig!(-123e-2) => "-0000001");
    check_fmt!("{:08.4}", dbig!(-123e-2) => "-01.2300");
    check_fmt!("{:=^8.4}", dbig!(-123e-2) => "-1.2300=");
}

#[test]
#[rustfmt::skip]
fn test_scientific_format_decimal() {
    check_fmt!("{:e}", dbig!(0) => "0e0", dbig!(1) => "1e0", dbig!(-1) => "-1e0",
        dbig!(1e4) => "1e4", dbig!(-1e-4) => "-1e-4", DBig::INFINITY => "inf",
        DBig::NEG_INFINITY => "-inf", DBig::from_parts(i8::MAX.into(), -1) => "1.27e1",
        DBig::from_parts(i16::MIN.into(), -2) => "-3.2768e2");
    check_fmt!("{:E}", dbig!(0) => "0E0", dbig!(1) => "1E0", dbig!(-1) => "-1E0",
        dbig!(1e4) => "1E4", dbig!(-1e-4) => "-1E-4", DBig::from_parts(i16::MAX.into(), -2) => "3.2767E2");
    check_fmt!("{:.0e}", dbig!(0) => "0e0", dbig!(1) => "1e0", dbig!(-1) => "-1e0",
        dbig!(1e-1) => "1e-1", dbig!(-1e-4) => "-1e-4");
    check_fmt!("{:08.0e}", dbig!(0) => "000000e0", dbig!(-1) => "-00001e0", dbig!(1e-1) => "00001e-1");
    check_fmt!("{:.8e}", dbig!(0) => "0.00000000e0", dbig!(1) => "1.00000000e0",
        dbig!(-1e-1) => "-1.00000000e-1");
    check_fmt!("{:10.4e}", dbig!(0) => "  0.0000e0", dbig!(-1) => " -1.0000e0", dbig!(1e-1) => " 1.0000e-1");
    check_fmt!("{:010.4e}", dbig!(0) => "000.0000e0", dbig!(-1) => "-01.0000e0", dbig!(1e-1) => "01.0000e-1");
}

#[test]
#[rustfmt::skip]
fn test_format_other_bases() {
    assert_eq!(format!("{}", FBig::<mode::Zero, 3>::from_parts(ibig!(52), -2)), "12.21");
    assert_eq!(format!("{:o}", FBig::<mode::Zero, 8>::from_parts(ibig!(100), -2)), "1.44o0");
    assert_eq!(format!("{:e}", FBig::<mode::Zero, 20>::from_parts(ibig!(134757), 10)), "g.ghh@13");
    assert_eq!(format!("{:e}", FBig::<mode::Zero, 30>::from_parts(ibig!(446927), -14)), "g.ghh@-11");
}

#[test]
#[rustfmt::skip]
fn test_format_debug() {
    check_fmt!("{:?}", DBig::INFINITY => "inf", DBig::NEG_INFINITY => "-inf");
    check_fmt!("{:#?}", DBig::INFINITY => "inf", DBig::NEG_INFINITY => "-inf");
    check_fmt!("{:?}", fbig!(0x1234p-4).repr() => "1165 * 2 ^ -2",
        fbig!(0x1234p-4).context() => "Context { precision: 16, rounding: Zero }",
        fbig!(0x1234p-4) => "1165 * 2 ^ -2 (prec: 16)", dbig!(1234e-2).repr() => "1234 * 10 ^ -2",
        dbig!(1234e-2).context() => "Context { precision: 4, rounding: HalfAway }",
        dbig!(1234e-2) => "1234 * 10 ^ -2 (prec: 4)");
    check_fmt!("{:#?}", fbig!(0x1234p-4).repr() => "Repr {\n    significand: 1165 (11 bits),\n    exponent: 2 ^ -2,\n}",
        fbig!(0x1234p-4).context() => "Context {\n    precision: 16,\n    rounding: Zero,\n}",
        fbig!(0x1234p-4) => "FBig {\n    significand: 1165 (11 bits),\n    exponent: 2 ^ -2,\n    precision: 16,\n    rounding: Zero,\n}",
        dbig!(1234e-2).repr() => "Repr {\n    significand: 1234 (digits: 4, bits: 11),\n    exponent: 10 ^ -2,\n}",
        dbig!(1234e-2).context() => "Context {\n    precision: 4,\n    rounding: HalfAway,\n}",
        dbig!(1234e-2) => "FBig {\n    significand: 1234 (digits: 4, bits: 11),\n    exponent: 10 ^ -2,\n    precision: 4,\n    rounding: HalfAway,\n}");
}

#[test]
#[rustfmt::skip]
fn test_string_roundtrip() {
    let fbig_cases = [
        fbig!(0x12345p - 67),
        fbig!(-0x123456789abcdef0123p45),
        FBin::try_from(f32::MAX).unwrap(),
        FBin::try_from(f32::MIN).unwrap(),
        FBin::try_from(f32::EPSILON).unwrap(),
        FBin::try_from(f64::MAX).unwrap(),
        FBin::try_from(f64::MIN).unwrap(),
        FBin::try_from(f64::EPSILON).unwrap(),
    ];
    for case in fbig_cases {
        assert_eq!(FBin::from_str(case.to_string().as_str()).unwrap(), case);
        assert_eq!(FBin::from_str(format!("{:b}", case).as_str()).unwrap(), case);
        assert_eq!(FBin::from_str(format!("{:010x}", case).as_str()).unwrap(), case);
        assert_eq!(FBin::from_str(format!("{:+010X}", case).as_str()).unwrap(), case);
    }
    let dbig_cases = [dbig!(0.00012345), dbig!(-1234567890.12345678901234567890123456789)];
    for case in dbig_cases {
        assert_eq!(DBig::from_str(case.to_string().as_str()).unwrap(), case);
        assert_eq!(DBig::from_str(format!("{:e}", case).as_str()).unwrap(), case);
        assert_eq!(DBig::from_str(format!("{:+010E}", case).as_str()).unwrap(), case);
    }
}
