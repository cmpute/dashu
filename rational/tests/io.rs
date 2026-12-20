use core::str::FromStr;

use dashu_base::ParseError;
use dashu_int::UBig;
use dashu_ratio::{RBig, Relaxed};

mod helpers;

#[test]
fn test_rbig_format() {
    assert_eq!(format!("{}", rbig!(0)), "0");
    assert_eq!(format!("{}", rbig!(1)), "1");
    assert_eq!(format!("{}", rbig!(-1)), "-1");
    assert_eq!(format!("{}", rbig!(-3)), "-3");
    assert_eq!(format!("{}", rbig!(1 / 3)), "1/3");
    assert_eq!(format!("{}", rbig!(-1 / 3)), "-1/3");
    assert_eq!(format!("{}", rbig!(12 / 15)), "4/5");
    assert_eq!(format!("{}", RBig::from_parts(ibig!(-1) << 200, (ubig!(1) << 200) - ubig!(1))),
        "-1606938044258990275541962092341162602522202993782792835301376/1606938044258990275541962092341162602522202993782792835301375");
}

#[test]
fn test_relaxed_format() {
    assert_eq!(format!("{}", rbig!(~0)), "0");
    assert_eq!(format!("{}", rbig!(~1)), "1");
    assert_eq!(format!("{}", rbig!(~-1)), "-1");
    assert_eq!(format!("{}", rbig!(~-3)), "-3");
    assert_eq!(format!("{}", rbig!(~1/3)), "1/3");
    assert_eq!(format!("{}", rbig!(~-1/3)), "-1/3");
    assert_eq!(format!("{}", rbig!(~12/15)), "12/15");
    assert_eq!(format!("{}", Relaxed::from_parts(ibig!(-1) << 200, (ubig!(1) << 200) - ubig!(1))),
        "-1606938044258990275541962092341162602522202993782792835301376/1606938044258990275541962092341162602522202993782792835301375");
}

#[test]
fn test_rbig_from_str_radix() {
    assert_eq!(RBig::from_str_radix("", 2).unwrap_err(), ParseError::NoDigits);
    assert_eq!(RBig::from_str_radix("+", 2).unwrap_err(), ParseError::NoDigits);
    assert_eq!(RBig::from_str_radix("/", 2).unwrap_err(), ParseError::NoDigits);
    assert_eq!(RBig::from_str_radix("2/", 10).unwrap_err(), ParseError::NoDigits);
    assert_eq!(RBig::from_str_radix("/2", 10).unwrap_err(), ParseError::NoDigits);
    assert_eq!(RBig::from_str_radix("1//2", 10).unwrap_err(), ParseError::InvalidSyntax);
    assert_eq!(RBig::from_str_radix("0", 2).unwrap(), rbig!(0));
    assert_eq!(RBig::from_str_radix("1", 2).unwrap(), rbig!(1));
    assert_eq!(RBig::from_str_radix("-1", 2).unwrap(), rbig!(-1));
    assert_eq!(RBig::from_str_radix("1/2", 10).unwrap(), rbig!(1 / 2));
    assert_eq!(RBig::from_str_radix("-1/2", 10).unwrap(), rbig!(-1 / 2));
    assert_eq!(RBig::from_str_radix("+1/-2", 10).unwrap(), rbig!(-1 / 2));
    assert_eq!(RBig::from_str_radix("-1/-2", 10).unwrap(), rbig!(1 / 2));
}

#[test]
fn test_rbig_radix_fmt() {
    // Binary
    assert_eq!(format!("{:b}", rbig!(0)), "0");
    assert_eq!(format!("{:b}", rbig!(5)), "101");
    assert_eq!(format!("{:b}", rbig!(-5)), "-101");
    assert_eq!(format!("{:b}", rbig!(5 / 3)), "101/11");
    assert_eq!(format!("{:b}", rbig!(-5 / 3)), "-101/11");
    assert_eq!(format!("{:#b}", rbig!(5)), "0b101");
    assert_eq!(format!("{:#b}", rbig!(5 / 3)), "0b101/0b11");

    // Octal
    assert_eq!(format!("{:o}", rbig!(0)), "0");
    assert_eq!(format!("{:o}", rbig!(83)), "123");
    assert_eq!(format!("{:o}", rbig!(83 / 8)), "123/10");
    assert_eq!(format!("{:#o}", rbig!(83 / 8)), "0o123/0o10");

    // LowerHex
    assert_eq!(format!("{:x}", rbig!(0)), "0");
    assert_eq!(format!("{:x}", rbig!(255)), "ff");
    assert_eq!(format!("{:x}", rbig!(-255)), "-ff");
    assert_eq!(format!("{:x}", rbig!(255 / 16)), "ff/10");
    assert_eq!(format!("{:#x}", rbig!(255 / 16)), "0xff/0x10");

    // UpperHex
    assert_eq!(format!("{:X}", rbig!(255)), "FF");
    assert_eq!(format!("{:X}", rbig!(255 / 16)), "FF/10");
    assert_eq!(format!("{:#X}", rbig!(255 / 16)), "0xFF/0x10");
}

#[test]
fn test_relaxed_radix_fmt() {
    assert_eq!(format!("{:b}", rbig!(~5 / 3)), "101/11");
    assert_eq!(format!("{:o}", rbig!(~83 / 8)), "123/10");
    assert_eq!(format!("{:x}", rbig!(~255 / 16)), "ff/10");
    assert_eq!(format!("{:X}", rbig!(~255 / 16)), "FF/10");
    assert_eq!(format!("{:#x}", rbig!(~255 / 16)), "0xff/0x10");
}

#[test]
fn test_rbig_in_radix() {
    // Base 2
    assert_eq!(format!("{}", rbig!(5 / 3).in_radix(2)), "101/11");
    // Base 8
    assert_eq!(format!("{}", rbig!(83 / 8).in_radix(8)), "123/10");
    // Base 10 — same as Display
    assert_eq!(format!("{}", rbig!(42 / 13).in_radix(10)), "42/13");
    // Base 16
    assert_eq!(format!("{}", rbig!(255 / 16).in_radix(16)), "ff/10");
    // Alternate flag (uppercase for radices > 10)
    assert_eq!(format!("{:#}", rbig!(255 / 16).in_radix(16)), "FF/10");
    // Base 36
    assert_eq!(format!("{}", rbig!(35 / 1).in_radix(36)), "z");
    assert_eq!(format!("{:#}", rbig!(35 / 1).in_radix(36)), "Z");
    // Integer (denom=1)
    assert_eq!(format!("{}", rbig!(42).in_radix(16)), "2a");
    assert_eq!(format!("{}", rbig!(-42).in_radix(16)), "-2a");
    // Base 3 (non-power-of-two, non-decimal)
    assert_eq!(format!("{}", rbig!(10 / 3).in_radix(3)), "101/10");
}

#[test]
fn test_relaxed_in_radix() {
    assert_eq!(format!("{}", rbig!(~5 / 3).in_radix(2)), "101/11");
    assert_eq!(format!("{}", rbig!(~83 / 8).in_radix(8)), "123/10");
    assert_eq!(format!("{:#}", rbig!(~255 / 16).in_radix(16)), "FF/10");
}

#[test]
fn test_rbig_in_expanded_terminating() {
    // Terminating fractions
    assert_eq!(format!("{:.4}", rbig!(1 / 2).in_expanded(10)), "0.5000");
    assert_eq!(format!("{:.4}", rbig!(1 / 4).in_expanded(10)), "0.2500");
    assert_eq!(format!("{:.4}", rbig!(1 / 5).in_expanded(10)), "0.2000");
    assert_eq!(format!("{:.4}", rbig!(1 / 8).in_expanded(10)), "0.1250");
    assert_eq!(format!("{:.10}", rbig!(1 / 8).in_expanded(10)), "0.1250000000");
    assert_eq!(format!("{:.3}", rbig!(1 / 4).in_expanded(10)), "0.250");
    assert_eq!(format!("{:.4}", rbig!(3 / 2).in_expanded(10)), "1.5000");

    // Integers
    assert_eq!(format!("{:.2}", rbig!(0).in_expanded(10)), "0.00");
    assert_eq!(format!("{:.2}", rbig!(1).in_expanded(10)), "1.00");
    assert_eq!(format!("{:.2}", rbig!(-1).in_expanded(10)), "-1.00");
    assert_eq!(format!("{:.2}", rbig!(42).in_expanded(10)), "42.00");

    // Precision = 0
    assert_eq!(format!("{:.0}", rbig!(1 / 2).in_expanded(10)), "1"); // rounds 0.5 -> 1
    assert_eq!(format!("{:.0}", rbig!(1 / 4).in_expanded(10)), "0");
}

#[test]
fn test_rbig_in_expanded_repetend() {
    // Pure repetend
    assert_eq!(format!("{:#}", rbig!(1 / 3).in_expanded(10)), "0.(3)");
    assert_eq!(format!("{:#}", rbig!(1 / 7).in_expanded(10)), "0.(142857)");
    assert_eq!(format!("{:#}", rbig!(1 / 9).in_expanded(10)), "0.(1)");

    // Mixed repetend
    assert_eq!(format!("{:#}", rbig!(1 / 6).in_expanded(10)), "0.1(6)");
    assert_eq!(format!("{:#}", rbig!(5 / 12).in_expanded(10)), "0.41(6)");

    // With precision limiting the repetend display
    assert_eq!(format!("{:#.4}", rbig!(1 / 3).in_expanded(10)), "0.(3)");
    assert_eq!(format!("{:#.4}", rbig!(1 / 6).in_expanded(10)), "0.1(6)");

    // Without alternate flag: no parentheses, just digits
    assert_eq!(format!("{:.6}", rbig!(1 / 3).in_expanded(10)), "0.333333");
    let out = format!("{:.8}", rbig!(1 / 3).in_expanded(10));
    assert!(out.starts_with("0.33333333"));

    // Negative
    assert_eq!(format!("{:#}", rbig!(-1 / 3).in_expanded(10)), "-0.(3)");
}

#[test]
fn test_rbig_in_expanded_precision_and_rounding() {
    // Custom precision
    assert_eq!(format!("{:.4}", rbig!(1 / 3).in_expanded(10)), "0.3333");
    assert_eq!(format!("{:.10}", rbig!(1 / 7).in_expanded(10)), "0.1428571429"); // rounds up

    // Rounding up at last digit
    assert_eq!(format!("{:.2}", rbig!(2 / 3).in_expanded(10)), "0.67"); // 0.666... -> 0.67
    assert_eq!(format!("{:.3}", rbig!(1 / 6).in_expanded(10)), "0.167"); // 0.1666... -> 0.167

    // Rounding propagates to integer part
    assert_eq!(format!("{:.2}", rbig!(9999 / 10000).in_expanded(10)), "1.00"); // 0.9999 -> rounds to 1.00
}

#[test]
fn test_rbig_in_expanded_scientific() {
    // Basic scientific notation
    assert_eq!(format!("{:.4e}", rbig!(1 / 3).in_expanded(10)), "3.3333e-1");
    assert_eq!(format!("{:.4E}", rbig!(1 / 3).in_expanded(10)), "3.3333E-1");
    assert_eq!(format!("{:.4e}", rbig!(123 / 1).in_expanded(10)), "1.2300e2");
    assert_eq!(format!("{:.4e}", rbig!(-1 / 3).in_expanded(10)), "-3.3333e-1");

    // Zero
    assert_eq!(format!("{:.4e}", rbig!(0).in_expanded(10)), "0.0000e0");
    assert_eq!(format!("{:e}", rbig!(0).in_expanded(10)), "0e0");

    // Small numbers with negative exponent
    assert_eq!(format!("{:.4e}", rbig!(1 / 1000).in_expanded(10)), "1.0000e-3");
    assert_eq!(format!("{:.2e}", rbig!(1 / 8).in_expanded(10)), "1.25e-1");

    // No precision specifier (uses default)
    let out = format!("{:e}", rbig!(1 / 3).in_expanded(10));
    assert!(out.starts_with("3.333") && out.ends_with("e-1"));
}

#[test]
fn test_rbig_in_expanded_sign_and_flags() {
    // Sign plus
    let out = format!("{:+}", rbig!(1 / 3).in_expanded(10));
    assert!(out.starts_with("+0.333"));
    // Should repeat '3' many times (default precision)
    assert!(out.len() > 5);

    let out = format!("{:+}", rbig!(-1 / 3).in_expanded(10));
    assert!(out.starts_with("-0.333"));

    // Zero with sign plus
    assert_eq!(format!("{:+}", rbig!(0).in_expanded(10)), "+0");
}

#[test]
fn test_rbig_in_expanded_non_decimal() {
    // Base 2 expansion
    assert_eq!(format!("{:.4}", rbig!(1 / 3).in_expanded(2)), "0.0101");
    assert_eq!(format!("{:.5}", rbig!(1 / 8).in_expanded(2)), "0.00100");
    // Base 8 expansion
    assert_eq!(format!("{:.4}", rbig!(1 / 3).in_expanded(8)), "0.2525");

    // Base 2 with repetend
    assert_eq!(format!("{:#}", rbig!(1 / 3).in_expanded(2)), "0.(01)");
    assert_eq!(format!("{:#.8}", rbig!(1 / 3).in_expanded(2)), "0.(01)");

    // Scientific in non-decimal base (uses '@' marker)
    assert_eq!(format!("{:.4e}", rbig!(1 / 3).in_expanded(2)), "1.0101@-2");
}

#[test]
fn test_rbig_in_expanded_scientific_underflow() {
    // Bug fix: when int_part has more digits than prec+2, saturating_sub
    // prevents arithmetic underflow.
    assert_eq!(format!("{:.0e}", rbig!(12345).in_expanded(10)), "1e4");
    assert_eq!(format!("{:.1e}", rbig!(99999 / 10).in_expanded(10)), "1.0e4");
}

#[test]
fn test_rbig_in_expanded_scientific_rollover() {
    // Bug fix: rounding 9.99 with prec=2 should roll over from 9.99e0 to 1.00e1.
    assert_eq!(format!("{:.2e}", rbig!(9999 / 1000).in_expanded(10)), "1.00e1");
    // Non-rollover rounding still works correctly.
    assert_eq!(format!("{:.2e}", rbig!(999 / 1000).in_expanded(10)), "9.99e-1");
}

#[test]
fn test_rbig_in_expanded_repetend_low_precision() {
    // Bug fix: with low precision and # flag, cycle detection needs extra digits.
    assert_eq!(format!("{:#.2}", rbig!(5 / 12).in_expanded(10)), "0.41(6)");
    assert_eq!(format!("{:#.3}", rbig!(1 / 7).in_expanded(10)), "0.(142857)");
    assert_eq!(format!("{:#.0}", rbig!(1 / 3).in_expanded(10)), "0.(3)");
}

#[test]
#[should_panic(expected = "radix must be between 2 and 36")]
fn test_rbig_in_expanded_radix_0_panics() {
    let _s = format!("{}", RBig::ONE.in_expanded(0));
}

#[test]
#[should_panic(expected = "radix must be between 2 and 36")]
fn test_rbig_in_expanded_radix_1_panics() {
    let _s = format!("{}", RBig::ONE.in_expanded(1));
}

#[test]
fn test_rbig_in_expanded_scientific_zero_leading() {
    // Bug fix: very small numbers beyond precision should not produce
    // a zero leading significand digit.
    // 1/10^6 with prec=2 — should produce zero, not "0.00e-6".
    let r = RBig::from_parts(1.into(), UBig::from(10u32).pow(6));
    assert_eq!(format!("{:.2e}", r.in_expanded(10)), "1.00e-6");
}

#[test]
fn test_format_flags_apply_to_whole_fraction() {
    // sign flag: one sign in front of the fraction
    assert_eq!(format!("{:+}", rbig!(1 / 2)), "+1/2");
    assert_eq!(format!("{:+}", rbig!(-1 / 2)), "-1/2");
    assert_eq!(format!("{:+}", rbig!(~3/9)), "+3/9");
    assert_eq!(format!("{:+}", rbig!(2)), "+2");
    assert_eq!(format!("{:+}", rbig!(0)), "+0");
    assert_eq!(format!("{:+b}", rbig!(5 / 3)), "+101/11");
    assert_eq!(format!("{:+#x}", rbig!(-255 / 16)), "-0xff/0x10");
    assert_eq!(format!("{:+#X}", rbig!(~255/16)), "+0xFF/0x10");
    assert_eq!(format!("{:+}", rbig!(83 / 16).in_radix(16)), "+53/10");
    assert_eq!(format!("{:+}", rbig!(83).in_radix(16)), "+53");

    // width, fill and alignment: the fraction is padded as one item
    assert_eq!(format!("{:>6}", rbig!(1 / 2)), "   1/2");
    assert_eq!(format!("{:<6}|", rbig!(1 / 2)), "1/2   |");
    assert_eq!(format!("{:^7}", rbig!(-1 / 2)), " -1/2  ");
    assert_eq!(format!("{:*>+7}", rbig!(~1/2)), "***+1/2");
    assert_eq!(format!("{:>2}", rbig!(1 / 2)), "1/2");
    assert_eq!(format!("{:6}", rbig!(1 / 2)), "   1/2"); // numbers are right-aligned by default
    assert_eq!(format!("{:>3}", rbig!(2)), "  2");
    assert_eq!(format!("{:>8b}", rbig!(5 / 3)), "  101/11");
    assert_eq!(format!("{:>12o}", rbig!(-9 / 8)), "      -11/10");
    assert_eq!(format!("{:<8x}|", rbig!(255 / 16)), "ff/10   |");
    assert_eq!(format!("{:>12}", rbig!(-83 / 16).in_radix(16)), "      -53/10");
    assert_eq!(format!("{:>6}", rbig!(83).in_radix(16)), "    53");
    assert_eq!(format!("{:>#8}", rbig!(~171/16).in_radix(16)), "   AB/10");
}

#[test]
fn test_format_zero_padding_after_radix_prefix() {
    // With `#` and `0` the zeros go between the radix prefix and the digits of the
    // numerator, as for an integer, so that the output reads back.
    assert_eq!(format!("{:#012x}", rbig!(1 / 2)), "0x000001/0x2");
    assert_eq!(format!("{:#012X}", rbig!(255 / 16)), "0x000FF/0x10");
    assert_eq!(format!("{:#012b}", rbig!(1 / 2)), "0b00001/0b10");
    assert_eq!(format!("{:#012o}", rbig!(1 / 2)), "0o000001/0o2");
    assert_eq!(format!("{:#012x}", rbig!(-3 / 4)), "-0x00003/0x4");
    assert_eq!(format!("{:+#012x}", rbig!(3 / 4)), "+0x00003/0x4");
    assert_eq!(format!("{:#012x}", rbig!(~3/9)), "0x000003/0x9");
    assert_eq!(format!("{:#010x}", rbig!(3)), "0x00000003");
    assert_eq!(format!("{:#06x}", rbig!(1 / 2)), "0x1/0x2"); // narrower than the text

    // unchanged: no prefix without `#`, and the fill of an explicit alignment goes outside
    assert_eq!(format!("{:010x}", rbig!(1 / 2)), "00000001/2");
    assert_eq!(format!("{:010}", rbig!(-1 / 2)), "-0000001/2");
    assert_eq!(format!("{:#010}", rbig!(1 / 2)), "00000001/2");
    assert_eq!(format!("{:>#10x}", rbig!(1 / 2)), "   0x1/0x2");
    assert_eq!(format!("{:*<#10x}", rbig!(-1 / 2)), "-0x1/0x2**");
    assert_eq!(format!("{:#010}", rbig!(~171/16).in_radix(16)), "00000AB/10");

    for x in [rbig!(1 / 2), rbig!(-3 / 4), rbig!(255 / 16), rbig!(-7)] {
        for (text, radix) in [
            (format!("{:#012x}", x), 16),
            (format!("{:#012X}", x), 16),
            (format!("{:#012b}", x), 2),
            (format!("{:#012o}", x), 8),
            (format!("{:+#012x}", x), 16),
        ] {
            assert_eq!(RBig::from_str_with_radix_prefix(&text), Ok((x.clone(), radix)), "{}", text);
        }
    }
    let relaxed = rbig!(~1/2);
    let text = format!("{:#012x}", relaxed);
    assert_eq!(Relaxed::from_str_with_radix_prefix(&text), Ok((relaxed, 16)));
}

#[test]
fn test_rbig_in_expanded_width_fill_alignment() {
    let half = rbig!(1 / 2);
    // the flags apply to the whole number, as for the primitive floats
    assert_eq!(format!("{:>10.2}", half.in_expanded(10)), "      0.50");
    assert_eq!(format!("{:>10.2}", half.in_expanded(10)), format!("{:>10.2}", 0.5f64));
    assert_eq!(format!("{:10.2}", half.in_expanded(10)), "      0.50"); // right-aligned by default
    assert_eq!(format!("{:*<10.2}", half.in_expanded(10)), "0.50******");
    assert_eq!(format!("{:^10.2}", half.in_expanded(10)), "   0.50   ");
    assert_eq!(format!("{:>10.2e}", half.in_expanded(10)), "   5.00e-1");
    assert_eq!(format!("{:_<10.2E}", half.in_expanded(10)), "5.00E-1___");
    assert_eq!(format!("{:>8.3}", rbig!(-1 / 8).in_expanded(10)), "  -0.125");
    assert_eq!(format!("{:>+8.1}", half.in_expanded(10)), "    +0.5");
    assert_eq!(format!("{:>8}", rbig!(0).in_expanded(10)), "       0");
    assert_eq!(format!("{:>8.1e}", rbig!(0).in_expanded(16)), "   0.0@0");
    assert_eq!(format!("{:>8.3}", rbig!(~5/16).in_expanded(2)), "   0.011");

    // the exact (`#`) form is padded as well; a precision that cuts the digits of a
    // finite expansion rounds like without `#`
    assert_eq!(format!("{:>#8}", rbig!(1 / 3).in_expanded(10)), "   0.(3)");
    assert_eq!(format!("{:<#8}|", rbig!(-1 / 6).in_expanded(10)), "-0.1(6) |");
    assert_eq!(format!("{:>#8.3}", rbig!(1 / 8).in_expanded(10)), "   0.125");
    assert_eq!(format!("{:>#8.1}", rbig!(1 / 8).in_expanded(10)), "     0.1");

    // sign-aware zero padding
    assert_eq!(format!("{:010.2}", half.in_expanded(10)), "0000000.50");
    assert_eq!(format!("{:010.2}", half.in_expanded(10)), format!("{:010.2}", 0.5f64));
    assert_eq!(format!("{:08.2}", rbig!(-1 / 2).in_expanded(10)), "-0000.50");
    assert_eq!(format!("{:+08.2}", half.in_expanded(10)), "+0000.50");
    assert_eq!(format!("{:010.2e}", half.in_expanded(10)), "0005.00e-1");

    // a width that the text already fills changes nothing
    assert_eq!(format!("{:>3.2}", half.in_expanded(10)), "0.50");
    assert_eq!(format!("{:1.0}", rbig!(-7).in_expanded(10)), "-7");
}

#[test]
fn test_rbig_in_expanded_rounding_odd_radix() {
    // In an odd radix the half-way point has no finite expansion, so a single guard digit
    // cannot decide the rounding: (radix-1)/2 followed by anything larger is above half.
    assert_eq!(format!("{:.4}", rbig!(1 / 7).in_expanded(3)), "0.0110"); // 0.0102|12..
    assert_eq!(format!("{:.0}", rbig!(5 / 9).in_expanded(3)), "1"); // 0.|12
    assert_eq!(format!("{:.0}", rbig!(4 / 9).in_expanded(3)), "0"); // 0.|11
    assert_eq!(format!("{:.1}", rbig!(1 / 5).in_expanded(3)), "0.1"); // 0.0|121..
    assert_eq!(format!("{:.0e}", rbig!(14 / 9).in_expanded(3)), "2@0"); // 1.|12
    assert_eq!(format!("{:.1e}", rbig!(26 / 27).in_expanded(3)), "1.0@0"); // 2.2|2@-1
    assert_eq!(format!("{:.2}", rbig!(~13/25).in_expanded(5)), "0.23"); // exact: 0.23
    assert_eq!(format!("{:.1}", rbig!(~13/25).in_expanded(5)), "0.3"); // 0.2|3

    // exact ties still round away from zero
    assert_eq!(format!("{:.0}", rbig!(1 / 2).in_expanded(3)), "1");
    assert_eq!(format!("{:.1}", rbig!(1 / 6).in_expanded(3)), "0.1");
    assert_eq!(format!("{:.0}", rbig!(-1 / 2).in_expanded(3)), "-1");

    // The bounded rounding sweep over radices, denominators and precisions lives in
    // `io_prop.rs` (`expanded_rounding_error`).
}

#[test]
fn test_rbig_in_expanded_alternate_long_terminating() {
    // `{:#}` without a precision is exact: a finite expansion is printed in full however
    // long it is, longer than the default precision or the repetend detection budget.
    for radix in [2u8, 3, 10, 16] {
        for k in [63usize, 64, 65, 127, 300] {
            let x = RBig::from_parts(1.into(), UBig::from(radix).pow(k));
            let printed = format!("{:#}", x.in_expanded(radix));
            assert_eq!(printed.len(), 2 + k, "radix {radix}, k {k}: {printed}");
            assert_eq!(RBig::from_str_expanded(&printed, radix).unwrap(), x, "{printed}");

            let relaxed = Relaxed::from_parts(3.into(), UBig::from(radix).pow(k) * 3u8);
            assert_eq!(format!("{:#}", relaxed.in_expanded(radix)), printed);
        }
    }
    // 3/2^200 has 200 decimal digits after the point
    let x = RBig::from_parts(3.into(), UBig::ONE << 200);
    let printed = format!("{:#}", x.in_expanded(10));
    assert_eq!(printed.len(), 202);
    assert_eq!(RBig::from_str_decimal(&printed).unwrap(), x);
    // without a precision the finite expansion is printed in full
    assert_eq!(format!("{:#}", rbig!(1 / 8).in_expanded(10)), "0.125");
    // a precision pads exact output, and rounds a finite expansion it would cut
    assert_eq!(format!("{:#.5}", rbig!(1 / 8).in_expanded(10)), "0.12500");
    assert_eq!(format!("{:#.2}", rbig!(1 / 8).in_expanded(10)), "0.13");
    assert_eq!(format!("{:#.0}", rbig!(7).in_expanded(10)), "7");
    assert_eq!(format!("{:#.2}", rbig!(7).in_expanded(10)), "7.00");
    // without the alternate flag the output is rounded as before
    assert_eq!(format!("{:.2}", rbig!(1 / 8).in_expanded(10)), "0.13");
    // (the default precision is one digit per bit of a `Word`)
    let default_precision = dashu_int::Word::BITS as usize;
    let x = RBig::from_parts(1.into(), UBig::from(10u8).pow(default_precision + 1));
    assert_eq!(format!("{}", x.in_expanded(10)), format!("0.{}", "0".repeat(default_precision)));
}

#[test]
fn test_rbig_in_expanded_repetend_filling_budget() {
    // prefix + period == 128, exactly the default detection budget
    for (x, radix) in [(rbig!(1 / 512), 3u8), (rbig!(1 / 5000), 6u8)] {
        let printed = format!("{:#}", x.in_expanded(radix));
        assert!(printed.contains('('), "{x} in radix {radix}: {printed}");
        assert_eq!(RBig::from_str_expanded(&printed, radix).unwrap(), x);
    }
    // 1/256 in radix 3 has period 64
    let printed = format!("{:#}", rbig!(1 / 256).in_expanded(3));
    assert!(printed.contains('('));
    assert_eq!(RBig::from_str_expanded(&printed, 3).unwrap(), rbig!(1 / 256));

    // 1/149 has period 148: {:#.147} gives a budget of exactly 148 digits
    let x = rbig!(1 / 149);
    for prec in [147usize, 148, 200] {
        let printed = format!("{:#.*}", prec, x.in_expanded(10));
        assert!(printed.contains('('), "{printed}");
        assert_eq!(RBig::from_str_decimal(&printed).unwrap(), x);
    }
    // beyond the budget the output falls back to the rounded form
    assert_eq!(format!("{:#}", x.in_expanded(10)), format!("{}", x.in_expanded(10)));
    assert_eq!(format!("{:#.146}", x.in_expanded(10)), format!("{:.146}", x.in_expanded(10)));
}

#[test]
fn test_rbig_in_expanded_alternate_roundtrip() {
    // representative fixed cases; the broad radix/denominator sweep is bounded in
    // `io_prop.rs` (`expanded_alternate_roundtrip`)
    let cases: &[(u8, u32, u32)] = &[
        (2, 0, 1),
        (2, 1, 2),
        (2, 3, 2),
        (3, 1, 3),
        (3, 5, 3),
        (6, 1, 6),
        (7, 22, 7),
        (10, 1, 3),
        (10, 7, 10),
        (12, 11, 12),
        (16, 1, 16),
        (16, 35, 16),
        (36, 1, 36),
        (36, 43, 40),
    ];
    for &(radix, num, den) in cases {
        let x = RBig::from_parts(num.into(), den.into());
        let printed = format!("{:#}", x.in_expanded(radix));
        let back = RBig::from_str_expanded(&printed, radix).unwrap();
        assert_eq!(back, x, "{x} in radix {radix} printed as {printed}");
    }
}

#[test]
fn test_rbig_in_expanded_scientific_zero_marker() {
    // `e` is only the exponent marker in radix 10 (it is a digit from radix 15 on)
    assert_eq!(format!("{:e}", rbig!(0).in_expanded(10)), "0e0");
    assert_eq!(format!("{:E}", rbig!(0).in_expanded(10)), "0E0");
    for radix in [2u8, 8, 16, 36] {
        assert_eq!(format!("{:e}", rbig!(0).in_expanded(radix)), "0@0");
        assert_eq!(format!("{:E}", rbig!(0).in_expanded(radix)), "0@0");
        assert_eq!(format!("{:.3e}", rbig!(0).in_expanded(radix)), "0.000@0");
        assert_eq!(format!("{:+.1E}", rbig!(~0).in_expanded(radix)), "+0.0@0");
        for x in [rbig!(0), rbig!(1), rbig!(-5 / 8)] {
            for printed in [
                format!("{:e}", x.in_expanded(radix)),
                format!("{:E}", x.in_expanded(radix)),
                format!("{:.3e}", x.in_expanded(radix)),
            ] {
                assert_eq!(RBig::from_str_expanded(&printed, radix).unwrap(), x, "{printed}");
            }
        }
    }
}

#[test]
fn test_relaxed_from_str_radix() {
    assert_eq!(Relaxed::from_str_radix("", 2).unwrap_err(), ParseError::NoDigits);
    assert_eq!(Relaxed::from_str_radix("+", 2).unwrap_err(), ParseError::NoDigits);
    assert_eq!(Relaxed::from_str_radix("/", 2).unwrap_err(), ParseError::NoDigits);
    assert_eq!(Relaxed::from_str_radix("2/", 10).unwrap_err(), ParseError::NoDigits);
    assert_eq!(Relaxed::from_str_radix("/2", 10).unwrap_err(), ParseError::NoDigits);
    assert_eq!(Relaxed::from_str_radix("1//2", 10).unwrap_err(), ParseError::InvalidSyntax);
    assert_eq!(Relaxed::from_str_radix("0", 2).unwrap(), rbig!(~0));
    assert_eq!(Relaxed::from_str_radix("1", 2).unwrap(), rbig!(~1));
    assert_eq!(Relaxed::from_str_radix("-1", 2).unwrap(), rbig!(~-1));
    assert_eq!(Relaxed::from_str_radix("1/2", 10).unwrap(), rbig!(~1/2));
    assert_eq!(Relaxed::from_str_radix("-1/2", 10).unwrap(), rbig!(~-1/2));
    assert_eq!(Relaxed::from_str_radix("+1/-2", 10).unwrap(), rbig!(~-1/2));
    assert_eq!(Relaxed::from_str_radix("-1/-2", 10).unwrap(), rbig!(~1/2));
}

#[test]
fn test_from_str_expanded_large_exponent() {
    // The value is exact, so its size grows with the exponent. (An exponent such as
    // 999999999999 needs more memory than there is and panics; that is documented and not
    // tested here, since some systems only fail after handing out the memory.)
    let x = RBig::from_str_expanded("1.5e3000", 10).unwrap();
    assert_eq!(x, RBig::from(UBig::from(15u8) * UBig::from(10u8).pow(2999)));
    let x = RBig::from_str_expanded("-1@-1000", 16).unwrap();
    assert_eq!(x, RBig::from_parts((-1).into(), UBig::ONE << 4000));
    let x = Relaxed::from_str_expanded("0.(3)e-2000", 10).unwrap();
    assert_eq!(x, Relaxed::from_parts(1.into(), UBig::from(3u8) * UBig::from(10u8).pow(2000)));
}

// The power-of-two part of `16^(usize::MAX / 4 + 1)` has more bits than a `usize` can count.
// The count used to wrap around to zero in release builds, and the literal was read as 1.

#[test]
#[should_panic(expected = "the result is too large to be represented")]
fn test_from_str_expanded_unrepresentable_exponent() {
    let _ = RBig::from_str_expanded(&format!("1@{}", isize::MAX / 2 + 1), 16);
}

#[test]
#[should_panic(expected = "the result is too large to be represented")]
fn test_from_str_expanded_unrepresentable_negative_exponent() {
    let _ = Relaxed::from_str_expanded(&format!("1@-{}", isize::MAX / 2 + 1), 16);
}

#[test]
fn test_from_str_zero_denominator() {
    // A zero denominator is an error rather than an `Ok` value violating the type's
    // invariant (RBig) or a panic (Relaxed).
    for s in ["1/0", "0/0", "-7/0", "5/-0", "-3/-0", "1/+0", "1/00"] {
        assert_eq!(RBig::from_str_radix(s, 10).unwrap_err(), ParseError::InvalidSyntax, "{s}");
        assert_eq!(s.parse::<RBig>().unwrap_err(), ParseError::InvalidSyntax, "{s}");
        assert_eq!(Relaxed::from_str_radix(s, 10).unwrap_err(), ParseError::InvalidSyntax, "{s}");
        assert_eq!(s.parse::<Relaxed>().unwrap_err(), ParseError::InvalidSyntax, "{s}");
        assert_eq!(RBig::from_str_radix(s, 16).unwrap_err(), ParseError::InvalidSyntax, "{s}");
        assert_eq!(Relaxed::from_str_radix(s, 16).unwrap_err(), ParseError::InvalidSyntax, "{s}");
    }
    for s in ["1/0", "0x1/0x0", "0b1/0", "-0o7/-0o0", "0/0"] {
        assert_eq!(
            RBig::from_str_with_radix_prefix(s).unwrap_err(),
            ParseError::InvalidSyntax,
            "{s}"
        );
        assert_eq!(
            Relaxed::from_str_with_radix_prefix(s).unwrap_err(),
            ParseError::InvalidSyntax,
            "{s}"
        );
    }
    // a zero numerator is of course fine
    assert_eq!("0/5".parse::<RBig>().unwrap(), rbig!(0));
    assert_eq!("0/5".parse::<Relaxed>().unwrap(), rbig!(~0));
}

#[test]
fn test_from_str_expanded_sign_inside_literal() {
    // a sign is only accepted in front of the literal (and in the exponent)
    for (s, radix) in [
        (".+1", 10u8),
        ("0.+1", 10),
        ("0.(+3)", 10),
        ("1.+1", 2),
        ("0.-1", 10),
        ("0.(-3)", 10),
        ("++1", 10),
        ("-+1", 10),
        ("+-1", 10),
        ("--1.5", 10),
    ] {
        assert_eq!(RBig::from_str_expanded(s, radix).unwrap_err(), ParseError::InvalidDigit, "{s}");
        assert_eq!(
            Relaxed::from_str_expanded(s, radix).unwrap_err(),
            ParseError::InvalidDigit,
            "{s}"
        );
    }
    assert_eq!(RBig::from_str_expanded("+.1", 10).unwrap(), rbig!(1 / 10));
    assert_eq!(RBig::from_str_expanded("-1.5e+1", 10).unwrap(), rbig!(-15));
}

#[test]
fn test_from_str_expanded_separator_only_repetend() {
    // a repetend that holds only separators has no digits, just like `()`
    for (s, radix) in [
        ("0.1()", 2u8),
        ("0.1(_)", 2),
        ("12.5(__)", 10),
        ("0.(_)", 10),
    ] {
        assert_eq!(
            RBig::from_str_expanded(s, radix).unwrap_err(),
            ParseError::InvalidSyntax,
            "{s}"
        );
        assert_eq!(
            Relaxed::from_str_expanded(s, radix).unwrap_err(),
            ParseError::InvalidSyntax,
            "{s}"
        );
    }
    assert_eq!(RBig::from_str_expanded("0.1(0)", 2).unwrap(), rbig!(1 / 2));
    assert_eq!(RBig::from_str_expanded("0.(1_6)", 10).unwrap(), rbig!(16 / 99));
}

#[test]
fn test_from_str_expanded_zero_with_large_exponent() {
    // zero scaled by any power of the radix is zero; the scale factor must not be built.
    // (The largest exponents are spelled from `isize`, so that they fit any target's width.)
    let (max, min) = (isize::MAX.to_string(), isize::MIN.to_string());
    for (s, radix) in [
        ("0e-1000".to_string(), 10u8),
        (format!("0e-{max}"), 10),
        (format!("0@-{max}"), 6),
        (format!("0e{max}"), 10),
        (format!("-0.000e{min}"), 10),
        (format!("0.(0)@{max}"), 16),
    ] {
        assert_eq!(RBig::from_str_expanded(&s, radix).unwrap(), rbig!(0), "{s}");
        assert_eq!(Relaxed::from_str_expanded(&s, radix).unwrap(), rbig!(~0), "{s}");
    }
    assert_eq!(RBig::from_str_decimal(&format!("0e-{max}")).unwrap(), rbig!(0));
}

#[test]
fn test_from_str_decimal() {
    let cases: &[(&str, RBig)] = &[
        ("0", rbig!(0)),
        ("42", rbig!(42)),
        ("-42", rbig!(-42)),
        ("+42", rbig!(42)),
        ("1.5", rbig!(3 / 2)),
        ("-0.125", rbig!(-1 / 8)),
        (".25", rbig!(1 / 4)),
        ("3.", rbig!(3)),
        ("1_000.5", rbig!(2001 / 2)),
        ("1.234e2", rbig!(617 / 5)),
        ("3.3333e-1", rbig!(33333 / 100000)),
        ("1.234E2", rbig!(617 / 5)),
        ("1.234@2", rbig!(617 / 5)),
        ("1.5@-1", rbig!(3 / 20)),
        ("-12_34.56_78e9", rbig!(-1234567800000)),
        ("0.(3)", rbig!(1 / 3)),
        ("0.1(6)", rbig!(1 / 6)),
        ("1.1(6)", rbig!(7 / 6)),
        ("0.(142857)", rbig!(1 / 7)),
        ("-3.(6)", rbig!(-11 / 3)),
        ("3.(6)", rbig!(11 / 3)),
        ("1.1(6)e1", rbig!(35 / 3)),
    ];
    for &(src, ref expected) in cases {
        assert_eq!(RBig::from_str_decimal(src).unwrap(), *expected, "{src}");
    }
}

#[test]
fn test_from_str_decimal_roundtrip() {
    // terminating decimals round-trip through {:.N} for large enough N
    let cases = [
        rbig!(0),
        rbig!(1),
        rbig!(1 / 2),
        rbig!(1 / 4),
        rbig!(1 / 5),
        rbig!(1 / 8),
        rbig!(3 / 8),
        rbig!(7 / 8),
        rbig!(1 / 40),
        rbig!(1 / 250),
        rbig!(314159265358979323 / 1000000000000000000),
    ];
    for x in cases {
        let printed = format!("{:.20}", x.in_expanded(10));
        assert_eq!(RBig::from_str_decimal(&printed).unwrap(), x, "round-trip via '{printed}'");
    }

    let eighth = rbig!(1 / 8);
    assert_eq!(
        RBig::from_str_decimal(&format!("{:.6e}", eighth.in_expanded(10))).unwrap(),
        eighth
    );
    assert_eq!(
        RBig::from_str_decimal(&format!("{:.6E}", eighth.in_expanded(10))).unwrap(),
        eighth
    );

    // short periods: default {:#} detects them and round-trips exactly
    for x in [
        rbig!(1 / 3),
        rbig!(1 / 6),
        rbig!(1 / 7),
        rbig!(7 / 6),
        rbig!(22 / 7),
    ] {
        let printed = format!("{:#}", x.in_expanded(10));
        assert!(printed.contains('('), "expected a repetend, got '{printed}'");
        assert_eq!(RBig::from_str_decimal(&printed).unwrap(), x, "repetend via '{printed}'");
    }
    // a long-period fraction: raise the printer's detection budget with {:#.N}
    let x = rbig!(1 / 149);
    let printed = format!("{:#.256}", x.in_expanded(10));
    assert!(printed.contains('('), "expected a repetend for 1/149, got '{printed}'");
    assert_eq!(RBig::from_str_decimal(&printed).unwrap(), x);
}

#[test]
fn test_from_str_decimal_relaxed_and_errors() {
    // Relaxed only strips powers of 2, so 0.5 stays 5/10 — compare by value
    let r = Relaxed::from_str_decimal("0.5").unwrap();
    assert_eq!(r, Relaxed::from_parts(1.into(), 2u8.into()));
    assert_eq!(r, Relaxed::from_parts(5.into(), 10u8.into()));
    assert_eq!(
        Relaxed::from_str_decimal("0.1(6)").unwrap(),
        Relaxed::from_parts(1.into(), 6u8.into())
    );

    for s in ["", ".", ".e", "-", "-.", "e", "+", "1e"] {
        assert!(matches!(RBig::from_str_decimal(s), Err(ParseError::NoDigits)), "{s:?}");
    }
    for s in ["(6)", "1(6)", "1.(6", "1.()"] {
        assert!(matches!(RBig::from_str_decimal(s), Err(ParseError::InvalidSyntax)), "{s:?}");
    }
    for s in ["abc", "0x1", "1.2.3", "1e2(6)", "1ee2"] {
        assert!(matches!(RBig::from_str_decimal(s), Err(ParseError::InvalidDigit)), "{s:?}");
    }
}

#[test]
fn test_from_str_radix_multiple_separators() {
    // multiple `/` separators are structurally malformed
    assert!(matches!(RBig::from_str_radix("1/2/3", 10), Err(ParseError::InvalidSyntax)));
    assert!(matches!(RBig::from_str("1/2/3"), Err(ParseError::InvalidSyntax)));
    assert!(matches!(
        RBig::from_str_with_radix_prefix("0x1/2/3"),
        Err(ParseError::InvalidSyntax)
    ));
}

#[test]
fn test_from_str_expanded() {
    let cases: &[(&str, u8, RBig)] = &[
        // base 10 still works through the generalized entry point
        ("1.5", 10, rbig!(3 / 2)),
        // base 2
        ("0.1", 2, rbig!(1 / 2)),
        ("0.01", 2, rbig!(1 / 4)),
        ("101", 2, rbig!(5)),
        ("0.101", 2, rbig!(5 / 8)),
        ("0.(01)", 2, rbig!(1 / 3)),
        ("0.(1)", 2, rbig!(1)),
        ("0.0(01)", 2, rbig!(1 / 6)),
        ("0.1(01)", 2, rbig!(2 / 3)),
        // base 8
        ("0.1", 8, rbig!(1 / 8)),
        ("10", 8, rbig!(8)),
        ("0.(1)", 8, rbig!(1 / 7)),
        ("0.(3)", 8, rbig!(3 / 7)),
        // base 16 (case-insensitive digits)
        ("ff", 16, rbig!(255)),
        ("FF", 16, rbig!(255)),
        ("0.8", 16, rbig!(1 / 2)),
        ("-a", 16, rbig!(-10)),
        ("0.(3)", 16, rbig!(1 / 5)),
        // base 36 and underscore separators
        ("z", 36, rbig!(35)),
        ("1_0", 2, rbig!(2)),
        // `@` is the marker for non-decimal radices
        ("1.0@2", 2, rbig!(4)),
        ("1.0@-2", 2, rbig!(1 / 4)),
        ("1.0@2", 16, rbig!(256)),
        ("0.1@1", 16, RBig::ONE), // 1/16 x 16
        // `@` is also accepted for radix 10 (alias path)
        ("1.5@2", 10, rbig!(150)),
    ];
    for &(src, radix, ref expected) in cases {
        assert_eq!(RBig::from_str_expanded(src, radix).unwrap(), *expected, "{src} base {radix}");
    }
}

#[test]
fn test_from_str_expanded_e_is_digit_above_14() {
    // For radix >= 15, `e`/`E` are valid digits and must NOT be read as an exponent
    // marker — only `@` is. 0.e (base 16) = 14/16 = 7/8.
    let cases: &[(&str, u8, RBig)] = &[
        ("0.e", 16, rbig!(7 / 8)),
        ("0.E", 16, rbig!(7 / 8)),
        ("e", 16, rbig!(14)),
        ("ee", 16, rbig!(238)),
        // 1.0e2 in base 16 is fixed-point (fract = "0e2" = 226), not scientific:
        // value = (1*16^3 + 226)/16^3 = 4322/4096 = 2161/2048.
        ("1.0e2", 16, rbig!(2161 / 2048)),
    ];
    for &(src, radix, ref expected) in cases {
        assert_eq!(RBig::from_str_expanded(src, radix).unwrap(), *expected, "{src}");
    }
}

#[test]
fn test_from_str_expanded_roundtrip() {
    // terminating expansions round-trip through {:.N} in any radix
    let terminating: &[(u8, RBig)] = &[
        (2, rbig!(1 / 2)),
        (2, rbig!(5 / 8)),
        (8, rbig!(1 / 8)),
        (8, rbig!(3 / 4)),
        (16, rbig!(1 / 4)),
        (16, rbig!(3 / 16)),
        (36, rbig!(1 / 36)),
    ];
    for &(radix, ref x) in terminating {
        let printed = format!("{:.12}", x.in_expanded(radix));
        assert_eq!(
            RBig::from_str_expanded(&printed, radix).unwrap(),
            *x,
            "terminating round-trip failed for {x} base {radix} via '{printed}'"
        );
    }

    // repeating expansions round-trip exactly through {:#}
    let repeating: &[(u8, RBig)] = &[
        (2, rbig!(1 / 3)),
        (2, rbig!(1 / 6)),
        (8, rbig!(1 / 7)),
        (16, rbig!(1 / 5)),
        (16, rbig!(1 / 3)),
    ];
    for &(radix, ref x) in repeating {
        let printed = format!("{:#}", x.in_expanded(radix));
        assert!(
            printed.contains('('),
            "expected a repetend for {x} base {radix}, got '{printed}'"
        );
        assert_eq!(
            RBig::from_str_expanded(&printed, radix).unwrap(),
            *x,
            "repetend round-trip failed for {x} base {radix} via '{printed}'"
        );
    }

    // long-period fraction in base 16: raise the printer's detection budget with {:#.N}
    let x = rbig!(1 / 17);
    let printed = format!("{:#.128}", x.in_expanded(16));
    assert!(printed.contains('('), "expected a repetend for 1/17 base 16, got '{printed}'");
    assert_eq!(RBig::from_str_expanded(&printed, 16).unwrap(), x);
}

#[test]
fn test_from_str_expanded_relaxed_and_errors() {
    // Relaxed only strips powers of 2: 0.5 (base 10) holds 5/10 (the factor 5 is
    // retained), which compares equal to 1/2.
    let r = Relaxed::from_str_expanded("0.5", 10).unwrap();
    assert_eq!(r, Relaxed::from_parts(1.into(), 2u8.into()));
    assert_eq!(r, Relaxed::from_parts(5.into(), 10u8.into()));
    // base-2 repeating
    assert_eq!(
        Relaxed::from_str_expanded("0.(01)", 2).unwrap(),
        Relaxed::from_parts(1.into(), 3u8.into())
    );

    for (s, radix) in [("", 16u8), (".", 16), ("-", 16), ("0.@", 16)] {
        assert!(
            matches!(RBig::from_str_expanded(s, radix), Err(ParseError::NoDigits)),
            "expected NoDigits for {s:?} base {radix}"
        );
    }
    for (s, radix) in [("1.(6", 16u8), ("1.()", 16), ("(6)", 16), ("1(6)", 16)] {
        assert!(
            matches!(RBig::from_str_expanded(s, radix), Err(ParseError::InvalidSyntax)),
            "expected InvalidSyntax for {s:?} base {radix}"
        );
    }
    for (s, radix) in [("2", 2u8), ("0.2", 2), ("0.g", 16)] {
        assert!(
            matches!(RBig::from_str_expanded(s, radix), Err(ParseError::InvalidDigit)),
            "expected InvalidDigit for {s:?} base {radix}"
        );
    }
    assert!(
        matches!(RBig::from_str_expanded("1.0@", 16), Err(ParseError::NoDigits)),
        "empty exponent after marker"
    );
}

#[test]
#[should_panic(expected = "radix must be between 2 and 36")]
fn test_from_str_expanded_radix_0_panics() {
    let _r = RBig::from_str_expanded("0", 0);
}

#[test]
#[should_panic(expected = "radix must be between 2 and 36")]
fn test_from_str_expanded_radix_37_panics() {
    let _r = RBig::from_str_expanded("0", 37);
}
