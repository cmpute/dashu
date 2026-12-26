//! End-to-end tests of the FMA-NTT backend through the public API.
//!
//! Compare tuned and default dispatch with exact closed-form products.
//! Environment variables are process-global, so this file contains a
//! single test. The private selection tests check individual routes.

#![cfg(all(
    feature = "fma-ntt",
    feature = "tuning",
    any(
        target_feature = "fma",
        all(target_arch = "aarch64", target_feature = "neon")
    )
))]

mod helpers;

use dashu_int::UBig;
use helpers::{operands, product, square, with_env, WORD_BITS};

/// Lower the two-prime thresholds. The balanced and square thresholds
/// clamp to their defaults, while the band threshold takes the override.
fn forced_on() -> Vec<(&'static str, &'static str)> {
    vec![
        ("DASHU_THRESHOLD_FMA_NTT_MUL", "10"),
        ("DASHU_THRESHOLD_FMA_NTT_BALANCED", "10"),
        ("DASHU_THRESHOLD_FMA_NTT_SQR", "10"),
    ]
}

#[test]
fn test_fma_ntt_end_to_end() {
    // Include the eight-prime window below the two-prime thresholds
    // and both sides of the 3:1 chunking boundary.
    let shapes = [
        (1000, 1000),
        (1001, 999),
        (999, 1001),
        (2999, 1000),
        (3000, 1000),
        (3001, 1000),
        (1000, 3001),
        (1500, 700),
        (1400, 1400),
        (1400, 4197),
        (4197, 1400),
    ];
    with_env(&forced_on(), || {
        for &(p, q) in &shapes {
            let (a, b) = operands(p, q);
            assert_eq!(&a * &b, product(p, q), "{p} x {q} words");
            assert_eq!(&b * &a, product(p, q), "{q} x {p} words");
        }
        // Squares: with the squaring threshold clamped to 1340, 1000 words
        // sits below it and 1448 (69% of its mixed len 6144) under the 7/10
        // utilization floor — the two-prime squaring window declines both,
        // and each takes a multi-prime square pipeline instead (issue
        // #199); 1400 (99%-full pure len 4096) and 2800 (99%-full pure len
        // 8192) keep the two-prime square pipeline the window admits.
        for &p in &[1000usize, 1400, 1448, 2800] {
            let (a, _) = operands(p, 1);
            assert_eq!(a.sqr(), square(p), "{p} words squared");
            assert_eq!(&a * &a, square(p), "{p} words squared via mul");
        }
    });

    // Downstream consumers of multiplication and squaring run through the
    // same dispatch; exercise the sqrt and modular chains with the backend
    // forced on. The identities are self-verifying and use only
    // comparisons and shifts besides the operations under test.
    with_env(&forced_on(), || {
        let x = (UBig::ONE << (WORD_BITS * 1100)) - ubig!(12345);
        let s = dashu_base::NthRoot::nth_root(&x, 2);
        assert!(s.sqr() <= x);
        assert!((s + UBig::ONE).sqr() > x);

        let m = (UBig::ONE << (WORD_BITS * 1030)) - ubig!(77777);
        let (a, b) = operands(1105, 940);
        assert_eq!((&a * &b) % &m, (&a % &m) * (&b % &m) % &m);
    });

    // With no overrides (the default thresholds) the same shapes must
    // produce identical results through whichever route each takes.
    for &(p, q) in &shapes {
        let (a, b) = operands(p, q);
        assert_eq!(&a * &b, product(p, q), "default route {p} x {q}");
        assert_eq!(&b * &a, product(p, q), "default route {q} x {p}");
    }
    for &p in &[1000usize, 1400, 2800] {
        let (a, _) = operands(p, 1);
        assert_eq!(a.sqr(), square(p), "default route {p} words squared");
    }
    // The bands of issue #199 at the default thresholds: the two-prime
    // squaring window declines each of these squares (1024 under the
    // 1340 threshold; 2827 and 5590/5700 with their two-prime square
    // plans at 67% of the mixed len 12288/24576, under the 7/10 floor;
    // 11_008 and 11_243 at 68-70% of the pure len 49152) and a
    // multi-prime square pipeline takes the shape — before the
    // multi-prime squaring windows these squares took the Toom-4 ladder
    // at 1.4-3.8x the product's time. The oracle is exact.
    for &p in &[1024usize, 2827, 5590, 5700, 11_008, 11_243, 11_300, 12_000] {
        let (a, _) = operands(p, 1);
        assert_eq!(a.sqr(), square(p), "band square {p} words");
        assert_eq!(&a * &a, square(p), "band square {p} words via mul");
    }
}
