//! End-to-end tests of the FMA-NTT backend through the public API.
//!
//! The default dispatch thresholds are disabled (they are written in only
//! after the benchmarked crossover ranges are measured), so these tests
//! force the backend on through the `tuning` feature's environment
//! overrides. Environment variables are process-global: this file must
//! contain exactly one `#[test]` function.

#![cfg(all(feature = "fma-ntt", feature = "tuning"))]

use dashu_int::{UBig, Word};

const WORD_BITS: usize = Word::BITS as usize;

fn with_env<T>(vars: &[(&str, &str)], f: impl FnOnce() -> T) -> T {
    for (name, value) in vars {
        std::env::set_var(name, value);
    }
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(f));
    for (name, _) in vars {
        std::env::remove_var(name);
    }
    match result {
        Ok(v) => v,
        Err(e) => {
            let message = e
                .downcast_ref::<String>()
                .map(String::as_str)
                .or_else(|| e.downcast_ref::<&str>().copied())
                .unwrap_or_default();
            panic!("panicked with {:?}: {}", vars, message)
        }
    }
}

/// Force both FMA-NTT thresholds below the Toom-4 clamp, so the backend
/// takes every product/square from `toom4()` words up (where plans exist).
fn forced_on() -> Vec<(&'static str, &'static str)> {
    vec![
        ("DASHU_THRESHOLD_FMA_NTT_MUL", "10"),
        ("DASHU_THRESHOLD_FMA_NTT_SQR", "10"),
    ]
}

/// `2^(p words) - 1` and `2^(q words) - 3`
fn operands(p: usize, q: usize) -> (UBig, UBig) {
    (
        (UBig::ONE << (WORD_BITS * p)) - UBig::ONE,
        (UBig::ONE << (WORD_BITS * q)) - UBig::from(3u8),
    )
}

/// `(2^P - 1)(2^Q - 3) = 2^(P+Q) - 3*2^P - 2^Q + 3`, with no big
/// multiplication involved (an independent oracle).
fn product(p: usize, q: usize) -> UBig {
    (UBig::ONE << (WORD_BITS * (p + q)))
        - (UBig::from(3u8) << (WORD_BITS * p))
        - (UBig::ONE << (WORD_BITS * q))
        + UBig::from(3u8)
}

/// `(2^P - 1)^2 = 2^(2P) - 2^(P+1) + 1`
fn square(p: usize) -> UBig {
    (UBig::ONE << (2 * WORD_BITS * p)) - (UBig::ONE << (WORD_BITS * p + 1)) + UBig::ONE
}

#[test]
fn test_fma_ntt_end_to_end() {
    // Closed-form oracles with the backend forced on: the clamp boundary
    // (1000 words), the 3:1 chunking boundary on both sides, and both
    // operand orders. Everything below the Toom-4 threshold still goes
    // through the untouched ladder, so this also covers the transition.
    let shapes = [
        (1000, 1000),
        (1001, 999),
        (999, 1001),
        (2999, 1000),
        (3001, 1000),
        (1000, 3001),
        (1500, 700),
    ];
    with_env(&forced_on(), || {
        for &(p, q) in &shapes {
            let (a, b) = operands(p, q);
            assert_eq!(&a * &b, product(p, q), "{p} x {q} words");
            assert_eq!(&b * &a, product(p, q), "{q} x {p} words");
        }
        for &p in &[1000usize, 1001, 1448] {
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
        let x = (UBig::ONE << (WORD_BITS * 1100)) - UBig::from(12345u32);
        let s = x.nth_root(2);
        assert!(s.sqr() <= x);
        assert!((s + UBig::ONE).sqr() > x);

        let m = (UBig::ONE << (WORD_BITS * 1030)) - UBig::from(77777u32);
        let (a, b) = operands(1105, 940);
        assert_eq!((&a * &b) % &m, (&a % &m) * (&b % &m) % &m);
    });

    // With no overrides (the default, disabled thresholds) the same shapes
    // go through the original ladder and must produce identical results.
    for &(p, q) in &shapes {
        let (a, b) = operands(p, q);
        assert_eq!(&a * &b, product(p, q), "default route {p} x {q}");
        assert_eq!(&b * &a, product(p, q), "default route {q} x {p}");
    }
    for &p in &[1000usize, 1448] {
        let (a, _) = operands(p, 1);
        assert_eq!(a.sqr(), square(p), "default route {p} words squared");
    }
}
