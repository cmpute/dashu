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

#[test]
fn test_nth_root_approx_accuracy() {
    use dashu_base::nth_root_approx;

    // Every table entry, both extremes of the discarded mantissa bits, a spread
    // of root orders (including large ones) and signed exponents.
    for idx in 0..256u64 {
        for low in [0u64, (1 << 55) - 1] {
            let m = (1u64 << 63) | (idx << 55) | low;
            let x = (m as f64) / ((1u64 << 63) as f64);
            let log2_m = x.log2();
            for &n in &[1usize, 2, 3, 5, 7, 16, 70, 128, 1009, 1_000_000] {
                for &e in &[-100_000i128, -100, -1, 0, 1, 62, 30_656, 1_000_000] {
                    let (rm, re) = nth_root_approx(m, e, n);
                    assert!(rm >> 63 == 1, "result mantissa must be normalized");
                    let approx_log =
                        re as f64 + 63.0 + ((rm as f64) / ((1u64 << 63) as f64)).log2();
                    let exact_log = (e as f64 + 63.0 + log2_m) / n as f64;
                    let rel_err = (2f64.powf(approx_log - exact_log) - 1.0).abs();
                    assert!(
                        rel_err < 0.008,
                        "idx={idx} low={low:#x} n={n} e={e}: rel_err={rel_err}"
                    );
                }
            }
        }
    }
}

#[test]
fn test_nth_root_approx_exact_powers() {
    use dashu_base::nth_root_approx;

    // 4 = 2^63 * 2^-61, sqrt = 2.
    assert_eq!(nth_root_approx(1 << 63, -61, 2), (1 << 63, -62));
    // 1 = 2^63 * 2^-63, any root is 1.
    for n in [1usize, 2, 3, 70, 100_000] {
        assert_eq!(nth_root_approx(1 << 63, -63, n), (1 << 63, -63));
    }
    // 2^300 = 2^63 * 2^237, cube root = 2^100.
    assert_eq!(nth_root_approx(1 << 63, 237, 3), (1 << 63, 37));
}

#[test]
#[should_panic]
fn test_nth_root_approx_unnormalized_panics() {
    let _ = dashu_base::nth_root_approx(1u64 << 62, 0, 2);
}

#[test]
#[should_panic]
fn test_nth_root_approx_zeroth_order_panics() {
    let _ = dashu_base::nth_root_approx(1u64 << 63, 0, 0);
}

#[test]
fn test_nth_root() {
    use dashu_base::{CubicRoot, NthRoot, NthRootRem, SquareRoot};

    assert_eq!(0u32.nth_root(1), 0);
    assert_eq!(0u32.nth_root(5), 0);
    assert_eq!(1u32.nth_root(5), 1);
    assert_eq!(2u32.nth_root(5), 1);
    assert_eq!(31u32.nth_root(5), 1);
    assert_eq!(32u32.nth_root(5), 2);
    assert_eq!(1024u32.nth_root(5), 4);
    assert_eq!(1025u32.nth_root(5), 4);
    assert_eq!(u32::MAX.nth_root(2), u32::from(u32::MAX.sqrt()));
    assert_eq!(u64::MAX.nth_root(3), u64::from(u64::MAX.cbrt()));
    assert_eq!(u128::MAX.nth_root(2), u128::from(u128::MAX.sqrt()));
    assert_eq!(u128::MAX.nth_root(4), u128::from(u128::MAX.sqrt().sqrt()));
    assert_eq!(u128::MAX.nth_root(7), 319557);

    assert_eq!(100u32.nth_root_rem(3), (4, 36));
    assert_eq!(1024u32.nth_root_rem(5), (4, 0));
    assert_eq!(1025u32.nth_root_rem(5), (4, 1));
    assert_eq!(2u8.nth_root_rem(2), (1, 1));
    assert_eq!(8u8.nth_root_rem(3), (2, 0));
    let r4 = u128::from(u32::MAX);
    assert_eq!(u128::MAX.nth_root_rem(4), (r4, u128::MAX - r4.pow(4)));
    for n in 2usize..=20 {
        let (root, rem) = u64::MAX.nth_root_rem(n);
        assert_eq!(root, u64::MAX.nth_root(n), "n={n}");
        assert_eq!(root.pow(n as u32) + rem, u64::MAX, "n={n}");
        assert_eq!(root.pow(n as u32), root.checked_pow(n as u32).unwrap());
    }
}

#[test]
#[should_panic]
fn test_zeroth_root_panic() {
    use dashu_base::NthRoot;
    let _ = 2u32.nth_root(0);
}

#[test]
#[should_panic]
fn test_zeroth_root_rem_panic() {
    use dashu_base::NthRootRem;
    let _ = 2u32.nth_root_rem(0);
}
