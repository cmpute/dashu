//! The runtime threshold overrides of the `tuning` feature select between algorithms;
//! no value may make an operation fail or change its result.
//!
//! The tests set process-wide environment variables, so this file must contain
//! exactly one `#[test]` function.

#![cfg(feature = "tuning")]

mod helpers;

use dashu_int::{
    high::{mul_high, mul_low, sqr_high},
    monty::MontgomeryRepr,
    UBig,
};
use helpers::{operands, product, square, with_env, WORD_BITS};

/// Every threshold variable read by the multiplication, squaring, short product and
/// Montgomery reduction kernels.
/// The FMA-NTT variables are only read with the `fma-ntt` feature; setting them
/// is harmless (they go unread) when it is off. The IFMA-NTT variables are
/// only read with the `ifma-ntt` feature on x86-64 64-bit-word machines **with
/// an IFMA path** (the backend is runtime-detected); elsewhere they go
/// unread, which is equally harmless.
const VARS: [&str; 22] = [
    "DASHU_THRESHOLD_SIMPLE_MUL",
    "DASHU_THRESHOLD_KARATSUBA_MUL",
    "DASHU_THRESHOLD_TOOM42_MIN",
    "DASHU_THRESHOLD_TOOM4_MUL",
    "DASHU_THRESHOLD_NTT_MUL",
    "DASHU_THRESHOLD_NTT_ASYM_MIN",
    "DASHU_THRESHOLD_NTT_ASYM_RATIO",
    "DASHU_THRESHOLD_FMA_NTT_MUL",
    "DASHU_THRESHOLD_FMA_NTT_CHUNKED",
    "DASHU_THRESHOLD_FMA_NTT_BALANCED",
    "DASHU_THRESHOLD_IFMA_NTT_MUL",
    "DASHU_THRESHOLD_IFMA_NTT_BALANCED",
    "DASHU_THRESHOLD_SIMPLE_SQR",
    "DASHU_THRESHOLD_KARATSUBA_SQR",
    "DASHU_THRESHOLD_TOOM4_SQR",
    "DASHU_THRESHOLD_NTT_SQR",
    "DASHU_THRESHOLD_FMA_NTT_SQR",
    "DASHU_THRESHOLD_IFMA_NTT_SQR",
    "DASHU_THRESHOLD_MULHIGH_SIMPLE",
    "DASHU_THRESHOLD_SQRHIGH_SIMPLE",
    "DASHU_THRESHOLD_MUL_LOW_SIMPLE",
    "DASHU_THRESHOLD_REDC_MUL_LOW",
];

fn check_products(shapes: &[(usize, usize)]) {
    for &(p, q) in shapes {
        let (a, b) = operands(p, q);
        assert_eq!(&a * &b, product(p, q), "{} x {} words", p, q);
        assert_eq!(&b * &a, product(p, q), "{} x {} words", q, p);
    }
}

// The second assertion of `check_squares` compares `&a * &a`, which dispatches to the
// general multiplication kernel, against the dedicated `sqr()` kernel; the
// `prefer_sqr_cubic` lint cannot see the intent, so it is allowed for this function.
// the lint exists only under the house-lint driver, hence the unknown_lints allow
// for the plain rustc and clippy builds
#[allow(unknown_lints)]
#[allow(prefer_sqr_cubic)]
fn check_squares(lens: &[usize]) {
    for &p in lens {
        let (a, _) = operands(p, 1);
        assert_eq!(a.sqr(), square(p), "{} words squared", p);
        assert_eq!(&a * &a, square(p), "{} words squared", p);
    }
}

/// The documented contract of the short products: the value under-estimates the
/// window by less than `n + 2` units, and the flag tells whether anything was dropped.
fn check_high_products(lens: &[usize]) {
    for &len in lens {
        let a = (UBig::ONE << (WORD_BITS * len)) - UBig::ONE;
        let b = (UBig::ONE << (WORD_BITS * len - 1)) + UBig::from(12345u32);
        for n in (1..=len).filter(|&n| n <= 3 || n + 2 >= len || n == len / 2) {
            for (x, y, (v, sticky)) in [
                (&a, &b, mul_high(&a, &b, n)),
                (&a, &a, mul_high(&a, &a, n)),
                (&a, &a, sqr_high(&a, n)),
                (&b, &b, sqr_high(&b, n)),
            ] {
                let full = x * y;
                let s = (2 * len - n) * WORD_BITS;
                let top = &full >> s;
                assert!(v <= top && top < &v + (n + 2), "len = {}, n = {}", len, n);
                assert_eq!(sticky, full != (&top << s), "len = {}, n = {}", len, n);
            }
        }
    }
}

/// The documented contract of `mul_low`: the low window of the product, exactly,
/// with the sticky flag reporting anything above it. Exercises both of its
/// kernels (the windowed sweep and the full-product fallback).
fn check_mul_low_products(lens: &[usize]) {
    for &len in lens {
        let a = (UBig::ONE << (WORD_BITS * len)) - UBig::ONE;
        let b = (UBig::ONE << (WORD_BITS * len - 1)) + UBig::from(12345u32);
        for n in (1..=len).filter(|&n| n <= 3 || n + 2 >= len || n == len / 2) {
            let mask = (UBig::ONE << (WORD_BITS * n)) - UBig::ONE;
            for (x, y) in [(&a, &b), (&a, &a), (&b, &b)] {
                let full = x * y;
                let (v, sticky) = mul_low(x, y, n);
                assert_eq!(v, &full & &mask, "len = {}, n = {}", len, n);
                assert_eq!(sticky, full > mask, "len = {}, n = {}", len, n);
            }
        }
    }
}

/// Montgomery rings around the mul_low-REDC threshold: with the override at `0` (clamped
/// to the minimum) the two-product reduction runs everywhere, with the maximum the fused
/// per-limb loop does; both must agree with plain arithmetic.
fn check_monty_rings(words_list: &[usize]) {
    for &words in words_list {
        let m = (UBig::ONE << (WORD_BITS * words)) - UBig::from(9u8);
        let ring = MontgomeryRepr::new_with_spectra(m.clone());
        let a = &m - UBig::from(7u8);
        let b = &m - UBig::from(3u8);
        let (ma, mb) = (ring.reduce(a.clone()), ring.reduce(b.clone()));
        assert_eq!((&ma * &mb).residue(), (&a * &b) % &m, "{} words", words);
        assert_eq!(ma.sqr().residue(), a.sqr() % &m, "{} words", words);
        assert_eq!(ma.residue(), &a % &m, "{} words", words);
        // a³ is assembled from the square so the house lint's dedicated operations
        // stay applicable (the operands here are deliberately distinct values).
        let a2 = a.sqr();
        assert_eq!(ma.pow(&UBig::from(3u8)).residue(), (&a2 * &a) % &m, "{} words", words);
    }
}

#[test]
fn test_threshold_overrides_never_fail() {
    // the Toom-4x2 kernel entered below its minimum length
    with_env(&[("DASHU_THRESHOLD_TOOM42_MIN", "10")], || {
        check_products(&[(40, 20), (25, 12)])
    });
    // the Toom-3 kernel entered below its minimum length
    with_env(
        &[
            ("DASHU_THRESHOLD_SIMPLE_MUL", "4"),
            ("DASHU_THRESHOLD_KARATSUBA_MUL", "8"),
        ],
        || check_products(&[(12, 12), (9, 9), (15, 15), (30, 9)]),
    );
    // the Karatsuba kernels entered below their minimum length
    with_env(&[("DASHU_THRESHOLD_SIMPLE_MUL", "0")], || {
        check_products(&[(3, 3), (5, 2), (7, 1)])
    });
    for value in ["0", "1", "2"] {
        with_env(&[("DASHU_THRESHOLD_SIMPLE_SQR", value)], || {
            check_squares(&[2, 3, 4, 5, 6, 7, 9, 16])
        });
    }
    // the schoolbook kernel re-dispatches the tail of a long operand, which needs
    // scratch space once the simple threshold is above the Toom-4x2 minimum length
    with_env(&[("DASHU_THRESHOLD_SIMPLE_MUL", "100000")], || {
        check_products(&[(1924, 500), (1100, 1100), (1500, 300)])
    });
    // the transform kernel below the Toom-4 threshold
    with_env(&[("DASHU_THRESHOLD_NTT_MUL", "100")], || {
        check_products(&[(300, 200), (150, 150)])
    });
    with_env(&[("DASHU_THRESHOLD_NTT_ASYM_RATIO", "18446744073709551615")], || {
        check_products(&[(2600, 2600)])
    });
    // the FMA-NTT backend entered at its Toom-recursion clamps (the
    // balanced and squaring values clamp to `ntt()/3 + 2`: 1335 and 1340
    // words; the band value is taken verbatim): products above the Toom-4x2
    // band (2.5:1 to 3:1) with a moderately-filled transform, and balanced
    // near-full-transform products. The ladder below and the band stay
    // untouched. (Without a fused-`mul_add` target the backend compiles
    // out and these overrides have no reader, so the gate mirrors the
    // engine's.)
    #[cfg(all(
        feature = "fma-ntt",
        any(
            target_feature = "fma",
            all(target_arch = "aarch64", target_feature = "neon")
        )
    ))]
    with_env(
        &[
            ("DASHU_THRESHOLD_FMA_NTT_MUL", "10"),
            ("DASHU_THRESHOLD_FMA_NTT_BALANCED", "10"),
            ("DASHU_THRESHOLD_FMA_NTT_SQR", "10"),
        ],
        || {
            check_products(&[
                (1400, 1400),
                (2999, 1000),
                (4197, 1400),
                (5399, 1800),
                (1500, 700),
                (3001, 1000),
            ]);
            check_squares(&[1400, 2800]);
        },
    );

    // the IFMA-NTT backend entered at its Toom-recursion clamp (the
    // balanced and squaring values clamp to `ntt()/3 + 2`: 1335 words;
    // the band value is taken verbatim): balanced near-full-
    // transform products, products above the Toom-4x2 band, the
    // chunked-territory shapes inside the measured 3:1-20:1 window (the
    // band threshold gates them; the utilization floor routes the
    // 1000x6000 cliff to the chunked pipeline), and the squares over
    // their tighter 7/10
    // floor. The power-of-two-only planner keeps the mixed-radix-friendly
    // shapes (2896) away. (The gate mirrors the engine's compile gate;
    // on machines without an IFMA path the overrides have no reader and
    // every shape keeps its normal route.)
    #[cfg(all(feature = "ifma-ntt", target_arch = "x86_64"))]
    with_env(
        &[
            ("DASHU_THRESHOLD_IFMA_NTT_MUL", "10"),
            ("DASHU_THRESHOLD_IFMA_NTT_BALANCED", "10"),
            ("DASHU_THRESHOLD_IFMA_NTT_SQR", "10"),
        ],
        || {
            check_products(&[
                (1400, 1400),
                (2048, 2048),
                (2800, 2800),
                (4197, 1400),
                (1500, 700),
                (2896, 2896),
                (3001, 1000),
                (1000, 4000),
                (1000, 6000),
                (8000, 2000),
                (16000, 4000),
                (48000, 8000),
                (100000, 2000),
            ]);
            check_squares(&[1400, 1448, 2800]);
        },
    );

    // the short products split windows that are too short
    for value in ["0", "1", "2", "3", "5"] {
        with_env(
            &[
                ("DASHU_THRESHOLD_MULHIGH_SIMPLE", value),
                ("DASHU_THRESHOLD_SQRHIGH_SIMPLE", value),
            ],
            || check_high_products(&[1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 17, 33, 40]),
        );
    }

    // the mul_low low windows switch between sweep and full product
    for value in ["0", "4", "5", "10000000"] {
        with_env(&[("DASHU_THRESHOLD_MUL_LOW_SIMPLE", value)], || {
            check_mul_low_products(&[3, 5, 9, 17, 40])
        });
    }

    // the Montgomery reduction switches between the fused per-limb loop and the
    // mul_low-based two-product reduction
    for value in ["0", "3", "4", "5", "41", "10000000"] {
        with_env(&[("DASHU_THRESHOLD_REDC_MUL_LOW", value)], || {
            check_monty_rings(&[3, 4, 5, 12, 40, 130])
        });
    }

    // every threshold at once, over shapes around the minimum lengths of the kernels
    let lens = [
        1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 31, 32, 33, 40, 63, 64, 65, 80, 130,
    ];
    let mut shapes = Vec::new();
    for (i, &p) in lens.iter().enumerate() {
        for &q in &lens[..=i] {
            shapes.push((p, q));
        }
    }
    for value in [
        "0",
        "1",
        "2",
        "3",
        "8",
        "15",
        "31",
        "32",
        "64",
        "18446744073709551615",
    ] {
        let vars: Vec<(&str, &str)> = VARS.iter().map(|&name| (name, value)).collect();
        with_env(&vars, || {
            check_products(&shapes);
            check_squares(&lens);
            check_high_products(&[3, 9, 17, 40]);
            check_monty_rings(&[3, 4, 12, 40]);
        });
    }
}
