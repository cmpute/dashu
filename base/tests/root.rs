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

#[test]
fn test_nth_root_approx_accuracy() {
    use dashu_base::__private::nth_root_approx;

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
fn test_nth_root_rem_primitive_edges() {
    use dashu_base::{NthRoot, NthRootRem};

    macro_rules! check {
        ($T:ty, $v:expr, $n:expr) => {{
            let v: $T = $v;
            let n: usize = $n;
            let (root, rem) = v.nth_root_rem(n);
            assert_eq!(root, v.nth_root(n), "n={n}, v={v}");
            let power = root.checked_pow(n as u32).expect("root^n must fit");
            assert_eq!(power.checked_add(rem), Some(v), "n={n}, v={v}");
            if let Some(next) = root.checked_add(1) {
                if let Some(next_power) = next.checked_pow(n as u32) {
                    assert!(rem < next_power - power, "n={n}, v={v}");
                }
            }
        }};
    }

    // Exhaust the smallest type over its orders.
    for v in 0u8..=u8::MAX {
        for n in 1usize..=10 {
            check!(u8, v, n);
        }
    }

    // Edge magnitudes around the word boundaries and maximum across the
    // larger types, including orders above 64 and the `n >= bit_len` shortcut.
    let orders = [
        1usize, 2, 3, 4, 5, 6, 7, 8, 9, 15, 16, 17, 31, 32, 33, 63, 64, 65, 100, 127, 128, 129,
        1000,
    ];
    for &n in &orders {
        for v in [
            0u128,
            1,
            2,
            15,
            16,
            17,
            255,
            256,
            65535,
            65536,
            u64::MAX as u128,
            (u64::MAX as u128) + 1,
            1u128 << 127,
            (1u128 << 127) - 1,
            (1u128 << 127) + 1,
            u128::MAX - 1,
            u128::MAX,
        ] {
            check!(u128, v, n);
        }
        for v in [
            0u64,
            1,
            2,
            15,
            16,
            17,
            255,
            256,
            u32::MAX as u64,
            1u64 << 63,
            u64::MAX,
        ] {
            check!(u64, v, n);
        }
        for v in [0u32, 1, 2, 15, 16, 17, 255, 256, 1u32 << 31, u32::MAX] {
            check!(u32, v, n);
        }
    }

    // Exact powers and their neighbours over the Newton-driven orders.
    for base in [2u128, 3, 5, 10, 255, 65537] {
        for n in 4usize..=80 {
            if let Some(power) = base.checked_pow(n as u32) {
                check!(u128, power, n);
                if let Some(prev) = power.checked_sub(1) {
                    check!(u128, prev, n);
                }
                if let Some(next) = power.checked_add(1) {
                    check!(u128, next, n);
                }
            }
        }
    }
}
