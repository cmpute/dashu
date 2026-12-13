//! End-to-end tests of the IFMA-NTT backend through the public API.
//!
//! The default dispatch windows only open from their initial thresholds
//! (band/asymmetry 1000, balanced 2048, squaring 2048 words) up, so these
//! tests force
//! the backend on across the whole covered range through the `tuning`
//! feature's environment overrides. Environment variables are
//! process-global: this file must contain exactly one `#[test]` function.
//!
//! Unlike the FMA-NTT, whose backend compiles only for targets with a
//! fused `f64` multiply-add, the IFMA-NTT is runtime-detected: this file
//! compiles on every x86-64 (64-bit words), and on machines without an
//! IFMA path the forced thresholds simply have no reader — every shape
//! keeps its normal route, and the closed-form assertions still hold.

#![cfg(all(feature = "ifma-ntt", feature = "tuning", target_arch = "x86_64"))]

mod helpers;

use dashu_int::UBig;
use helpers::{operands, product, square, with_env, WORD_BITS};

/// Force the IFMA-NTT thresholds low so the shape windows open across the
/// whole covered range. The balanced and squaring values clamp to their
/// Toom-recursion floor (`ntt()/3 + 2`: 1335 words at the default
/// transform threshold, so the Toom ladders never meet an IFMA child);
/// the band threshold is taken verbatim (it also gates the
/// chunked-territory arm, which carries no clamp and no floor besides
/// the plan utilization).
fn forced_on() -> Vec<(&'static str, &'static str)> {
    vec![
        ("DASHU_THRESHOLD_IFMA_NTT_MUL", "10"),
        ("DASHU_THRESHOLD_IFMA_NTT_BALANCED", "10"),
        ("DASHU_THRESHOLD_IFMA_NTT_SQR", "10"),
    ]
}

#[test]
fn test_ifma_ntt_end_to_end() {
    // Closed-form oracles with the backend forced on: shapes inside both
    // dispatch windows (balanced near-full-transform products; above the
    // Toom-4x2 band with a moderately-filled transform), shapes the
    // power-of-two-only planner or the utilization floors reject (the
    // mixed-radix lengths and the chunked pipeline stay with the other
    // engines), and shapes that stay on the ladder. The forced
    // balanced/squaring values clamp to 1335 words, the band value does
    // not clamp.
    let shapes = [
        (1000, 1000), // ladder: below the balanced clamp (1335)
        (1001, 999),  // ladder: same
        (999, 1001),  // ladder: same
        (1400, 1400), // ifma balanced: at the clamp, 97%-full len-4096 transform
        (2048, 2048), // ifma balanced: 71%-full len-8192 transform
        (2800, 2800), // ifma balanced: 97%-full len-8192 transform
        (1400, 4197), // ifma balanced: above the band, 97%-full len-8192
        (4197, 1400), // ifma balanced: same, operands swapped
        (1500, 700),  // ladder: inside the Toom-4x2 band
        (2896, 2896), // not ifma: 50% of the pure len-16384 transform is
        // under the 5/8 floor (the FMA planner's mixed
        // len-12288 keeps its own floor), ladder or FMA
        (3001, 1000), // ifma asym: ratio >= 3 inside the measured
        // chunked-territory window (3:1 up to 20:1)
        (1000, 3001), // same, operands swapped
        (1000, 4000), // ifma asym: 4:1, measured +28% over the chunked
        // FMA-NTT engine
        (2000, 8000), // ifma asym: 4:1, measured +38-42%
        (1000, 6000), // ifma chunked: 6:1 cliff, 61% of len 16384 is
        // under the 5/8 floor — the single-shot arm rejects it and the
        // chunked pipeline (adaptive chunk size) takes over
        (4000, 16000), // ifma asym: 4:1, measured +40%
        (2000, 100000), // ifma chunked: 50:1, beyond the single-shot
                       // 20:1 bound (the chunked FMA-NTT measured +26% over the raw
                       // single-shot engine here; the chunked IFMA is its counterpart)
    ];
    with_env(&forced_on(), || {
        for &(p, q) in &shapes {
            let (a, b) = operands(p, q);
            assert_eq!(&a * &b, product(p, q), "{p} x {q} words");
            assert_eq!(&b * &a, product(p, q), "{q} x {p} words");
        }
        // Squares: 1000 words sits below the clamp (1335); 1448 (50% of
        // its pure len-8192) and 1900 (66%) stay under the 7/10
        // utilization floor, on the ladder; 1400 (99%-full len-4096) and
        // 2800 (97%-full len-8192) route to the backend.
        for &p in &[1000usize, 1400, 1448, 1900, 2800] {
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
    for &p in &[1000usize, 1400, 1900, 2800] {
        let (a, _) = operands(p, 1);
        assert_eq!(a.sqr(), square(p), "default route {p} words squared");
    }
}
