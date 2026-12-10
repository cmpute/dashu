//! End-to-end tests of the FMA-NTT backend through the public API.
//!
//! The default dispatch windows only open from their measured thresholds
//! (band 700, balanced 1300, squaring 1340, chunked 1000 words) up, so
//! these tests force the backend on across the whole measured range
//! through the `tuning` feature's environment overrides. Environment
//! variables are process-global: this file must contain exactly one
//! `#[test]` function.

#![cfg(all(
    feature = "fma-ntt",
    feature = "tuning",
    any(
        target_feature = "fma",
        all(target_arch = "aarch64", target_feature = "neon")
    )
))]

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

/// Force the FMA-NTT thresholds low so the shape windows open across the
/// whole measured range. The balanced and squaring values clamp to their
/// Toom-recursion floors (`ntt()/3 + 2`: 1335 and 1340 words at the
/// default transform threshold, so the Toom ladders never meet an FMA
/// child); the band threshold is taken verbatim, and the chunked window
/// keeps its default of 1000 words.
fn forced_on() -> Vec<(&'static str, &'static str)> {
    vec![
        ("DASHU_THRESHOLD_FMA_NTT_MUL", "10"),
        ("DASHU_THRESHOLD_FMA_NTT_BALANCED", "10"),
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
    // Closed-form oracles with the backend forced on: shapes inside both
    // dispatch windows (above the Toom-4x2 band with a moderately-filled
    // transform; balanced near-full-transform products), the 3:1 chunking
    // boundary on both sides, and shapes that stay on the ladder. The
    // forced balanced/squaring values clamp to 1335/1340 words, the band
    // value does not clamp, and the chunked window keeps its default
    // (1000 words of short side).
    let shapes = [
        (1000, 1000), // ladder: below the balanced clamp (1335)
        (1001, 999),  // ladder: same
        (999, 1001),  // ladder: same
        (2999, 1000), // fma balanced: above the band, from the unclamped band threshold
        (3001, 1000), // fma chunked: ratio >= 3 at the default short-side threshold
        (1000, 3001), // fma chunked: same, operands swapped
        (1500, 700),  // ladder: inside the Toom-4x2 band
        (1400, 1400), // fma balanced: at the clamp, near-full transform
        (1400, 4197), // fma balanced: above the band
        (4197, 1400), // fma balanced: above the band
    ];
    with_env(&forced_on(), || {
        for &(p, q) in &shapes {
            let (a, b) = operands(p, q);
            assert_eq!(&a * &b, product(p, q), "{p} x {q} words");
            assert_eq!(&b * &a, product(p, q), "{q} x {p} words");
        }
        // Squares: 1000 words sits below the clamp (1340) and 1448 (69%
        // of its mixed len 6144) stays below the 7/10 utilization floor,
        // both on the ladder; 1400 (99%-full pure len 4096) and 2800
        // (99%-full pure len 8192) route to the backend.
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
        let x = (UBig::ONE << (WORD_BITS * 1100)) - UBig::from(12345u32);
        let s = x.nth_root(2);
        assert!(s.sqr() <= x);
        assert!((s + UBig::ONE).sqr() > x);

        let m = (UBig::ONE << (WORD_BITS * 1030)) - UBig::from(77777u32);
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
}
