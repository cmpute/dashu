//! The runtime threshold overrides of the `tuning` feature select between algorithms;
//! no value may make an operation fail or change its result.
//!
//! The tests set process-wide environment variables, so this file must contain
//! exactly one `#[test]` function.

#![cfg(feature = "tuning")]

mod helpers;

use dashu_base::NthRootRem;
use dashu_int::ops::{ExtendedGcd, Gcd, PartialEuclid};
use dashu_int::{
    fast_div::ConstDivisor,
    high::{mul_high, mul_low, sqr_high},
    monty::MontgomeryRepr,
    IBig, UBig,
};
use helpers::{
    euclid_sequence, fib_pair, operands, pattern_number, product, square, with_env, WORD_BITS,
};

/// Every threshold variable read by the multiplication, squaring, short product,
/// Montgomery reduction, constant-divisor preparation and half-reduction kernels
/// (the leaf cutoff and the entry size of the recursion).
/// The FMA-NTT variables are only read with the `fma-ntt` feature on a target with a
/// fused `mul_add`, and `DASHU_THRESHOLD_SS_NTT` only where the SS engine is the transform
/// tier's; setting a variable is harmless (it goes unread) when its engine is not built.
const VARS: [&str; 28] = [
    "DASHU_THRESHOLD_SIMPLE_MUL",
    "DASHU_THRESHOLD_KARATSUBA_MUL",
    "DASHU_THRESHOLD_TOOM42_MIN",
    "DASHU_THRESHOLD_TOOM4_MUL",
    "DASHU_THRESHOLD_SS_NTT",
    "DASHU_THRESHOLD_FMA_NTT_MUL",
    "DASHU_THRESHOLD_FMA_NTT_CHUNKED",
    "DASHU_THRESHOLD_FMA_NTT_BALANCED",
    "DASHU_THRESHOLD_FMA_NTT_THREE_PRIME",
    "DASHU_THRESHOLD_FMA_NTT_FOUR_PRIME",
    "DASHU_THRESHOLD_FMA_NTT_EIGHT_PRIME",
    "DASHU_THRESHOLD_FMA_NTT_EIGHT_PRIME_BAND",
    "DASHU_THRESHOLD_SIMPLE_SQR",
    "DASHU_THRESHOLD_KARATSUBA_SQR",
    "DASHU_THRESHOLD_TOOM4_SQR",
    "DASHU_THRESHOLD_FMA_NTT_SQR",
    "DASHU_THRESHOLD_FMA_NTT_THREE_PRIME_SQR",
    "DASHU_THRESHOLD_FMA_NTT_EIGHT_PRIME_SQR",
    "DASHU_THRESHOLD_MULHIGH_SIMPLE",
    "DASHU_THRESHOLD_SQRHIGH_SIMPLE",
    "DASHU_THRESHOLD_MUL_LOW_SIMPLE",
    "DASHU_THRESHOLD_REDC_MUL_LOW",
    "DASHU_THRESHOLD_BARRETT_PREPARE",
    "DASHU_THRESHOLD_NTH_ROOT_DECOMPOSE_5_7",
    "DASHU_THRESHOLD_NTH_ROOT_PROFILE_NUM",
    "DASHU_THRESHOLD_NTH_ROOT_PROFILE_DEN",
    "DASHU_THRESHOLD_HALF_GCD",
    "DASHU_THRESHOLD_HALF_GCD_ENTRY",
];

/// Operand pairs of `words` words for the GCD family: two independent
/// patterns, and a pair with a planted gcd of three words (the smaller
/// operand an eighth of the larger, so the first quotient is huge).
fn gcd_pairs(words: usize) -> Vec<(UBig, UBig)> {
    let mut pairs = Vec::new();
    let (a, b) = (pattern_number(words, 0x1234_5678), pattern_number(words, 0x9abc_def0));
    pairs.push(if a > b { (a, b) } else { (b, a) });
    let g = pattern_number(3, 0x0f1e_2d3c);
    let (a, b) = (
        &g * &pattern_number(words, 0x55aa_66bb),
        &g * &pattern_number(words / 8 + 1, 0x77cc_88dd),
    );
    pairs.push((a, b));
    let (fa, fb) = fib_pair(words * WORD_BITS * 10_000 / 6942);
    pairs.push((fa, fb));
    pairs
}

/// Operand pairs of 4 to 12 words for the GCD family, with the bounds their
/// sequences cross: operands of every balance from equal sizes down to a
/// single word, near-equal operands (long runs of unit quotients), the first
/// consecutive Fibonacci pairs of three and more words (the slowest descent),
/// and exact multiples (the sequence ends after one huge quotient). The bounds
/// sit at the middle remainder of the sequence, one unit either side, at the
/// last two remainders and at zero.
fn small_gcd_cases() -> Vec<(UBig, UBig, Vec<UBig>)> {
    let mut cases = Vec::new();
    for x_len in 4..=12usize {
        let x = pattern_number(x_len, (x_len as u64) << 48 | 0x1234_5678_9abc);
        for y_len in [1, x_len / 3, x_len / 2, x_len - 2, x_len - 1] {
            let y = pattern_number(y_len, (y_len as u64) << 32 | 0x0f1e_2d3c_4b5a) % &x;
            cases.push((x.clone(), y, Vec::new()));
        }
        let y = &x - UBig::ONE;
        cases.push((x.clone(), y, Vec::new()));
        let y = pattern_number(1 + x_len % 3, 0x55aa_66bb_77cc) % &x;
        let q = pattern_number(1 + x_len % 2, 0x9abc_def0_1357) % &x;
        cases.push((&q * &y, y, Vec::new()));
    }
    let (mut fa, mut fb) = (UBig::ONE, ubig!(2));
    for _ in 0..90 {
        if fa.as_words().len() >= 3 {
            cases.push((fb.clone(), fa.clone(), Vec::new()));
        }
        let next = &fa + &fb;
        fa = fb;
        fb = next;
    }
    // Regression: an exchanging Lehmer round of the half reduction swapped the
    // lengths of the Bézout coefficients twice, so the next division step
    // truncated the longer coefficient (`gcd_ext` then failed its identity).
    // With 16-bit words the pair has four by three words and the first quotient
    // and the round's matrix make the two coefficients grow by a different
    // number of words, at the minimum leaf cutoff of the recursion.
    cases.push((
        UBig::from_words(&[0x1988, 0xc3bb, 0x10fc, 0xc7dd]),
        UBig::from_words(&[0xa512, 0xfed8, 0xe125]),
        Vec::new(),
    ));
    // the bounds around the remainders of every sequence
    for (a, b, bounds) in &mut cases {
        // the sequence lists every remainder from `b` down to the final zero
        let seq = euclid_sequence(a, b);
        let last = seq.len() - 2; // the index of the last nonzero remainder
        let picks = [last / 2, last, last.saturating_sub(1)];
        for i in picks {
            let r = &seq[i];
            bounds.push(r.clone());
            bounds.push(if i > 0 || r > &UBig::ONE {
                r - UBig::ONE
            } else {
                UBig::ZERO
            });
            bounds.push(r + UBig::ONE);
        }
        bounds.push(UBig::ZERO);
        // the partial Euclid algorithm requires the larger operand above the bound
        bounds.retain(|bound| bound < a);
    }
    cases
}

/// The results of the GCD family on one operand pair: the gcd, the extended
/// gcd in both operand orders, and the first crossing pair of every bound.
#[derive(Debug, PartialEq, Eq)]
struct FamilyResults {
    gcd: UBig,
    ext: [(UBig, IBig, IBig); 2],
    partial: Vec<(UBig, UBig)>,
}

/// The results of the GCD family on the small cases.
fn small_gcd_results(cases: &[(UBig, UBig, Vec<UBig>)]) -> Vec<FamilyResults> {
    cases
        .iter()
        .map(|(a, b, bounds)| FamilyResults {
            gcd: a.gcd(b),
            ext: [a.gcd_ext(b), b.gcd_ext(a)],
            partial: bounds
                .iter()
                .map(|bound| a.partial_euclid(b, bound))
                .collect(),
        })
        .collect()
}

/// The small cases against their exact sequences: the gcd is the last
/// nonzero remainder, the first crossing pair is the one the sequence
/// crosses the bound at.
fn check_small_gcd_cases() {
    for (a, b, bounds) in small_gcd_cases() {
        let seq = euclid_sequence(&a, &b);
        let g = (&a).gcd(&b);
        assert_eq!(g, seq[seq.len() - 2], "({a:?}, {b:?})"); // the last nonzero remainder
        for bound in &bounds {
            let (prev, curr) = (&a).partial_euclid(&b, bound);
            let i = seq.iter().position(|r| r <= bound).unwrap();
            assert_eq!(
                (&prev, &curr),
                (if i == 0 { &a } else { &seq[i - 1] }, &seq[i]),
                "bound {bound:?}"
            );
        }
    }
}

/// The results of the GCD family on the pairs of the listed sizes, with the
/// bounds of `partial_euclid` at an eighth, a half and two thirds of the way
/// down, and one above the last remainder.
fn gcd_family_results(words_list: &[usize]) -> Vec<FamilyResults> {
    let mut out = Vec::new();
    for &words in words_list {
        for (a, b) in gcd_pairs(words) {
            let bits = a.bit_len();
            let bounds: Vec<UBig> = [bits / 8, bits / 2, bits * 2 / 3, bits - 1]
                .iter()
                .map(|&shift| &a >> shift)
                .collect();
            // the receivers borrow: the pair serves every operation
            out.push(FamilyResults {
                gcd: (&a).gcd(&b),
                ext: [(&a).gcd_ext(&b), (&b).gcd_ext(&a)],
                partial: bounds
                    .iter()
                    .map(|bound| (&a).partial_euclid(&b, bound))
                    .collect(),
            });
        }
    }
    out
}

/// The documented contracts of the GCD family on the pairs of the listed
/// sizes: the result divides both operands and `gcd_ext` reconstructs it,
/// while `partial_euclid` stops at a pair around the bound whose gcd is the
/// gcd of the operands.
fn check_gcd_family(words_list: &[usize]) {
    for &words in words_list {
        for (a, b) in gcd_pairs(words) {
            let g = (&a).gcd(&b);
            assert_eq!(&a % &g, UBig::ZERO);
            assert_eq!(&b % &g, UBig::ZERO);
            let (g_ext, x, y) = (&a).gcd_ext(&b);
            assert_eq!(g_ext, g);
            assert_eq!(x * &a + y * &b, IBig::from(g.clone()));
            let bits = a.bit_len();
            for shift in [bits / 8, bits / 2, bits * 2 / 3, bits - 1] {
                let bound = &a >> shift;
                let (prev, curr) = (&a).partial_euclid(&b, &bound);
                assert!(prev > bound && curr <= bound, "{words} words, shift {shift}");
                assert_eq!((&prev).gcd(&curr), g, "{words} words, shift {shift}");
            }
        }
    }
}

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
        let b = (UBig::ONE << (WORD_BITS * len - 1)) + ubig!(12345);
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

/// The radix formatter's reciprocal splits under any override: the numbers
/// must still format exactly as their parse reads them back.
fn check_radix_round_trips(words_list: &[usize]) {
    for &words in words_list {
        let (a, b) = operands(words, words / 2);
        for x in [&a + &b, (&a << WORD_BITS) - &b] {
            assert_eq!(x.to_string().parse::<UBig>().unwrap(), x, "{words} words");
            let text = x.in_radix(36).to_string();
            assert_eq!(UBig::from_str_radix(&text, 36).unwrap(), x);
        }
        for seed in 1..=4u64 {
            let x = pattern_number(words, seed.wrapping_mul(0x9e37_79b9_7f4a_7c15));
            assert_eq!(x.to_string().parse::<UBig>().unwrap(), x, "{words} words");
        }
    }
}

/// The documented contract of `mul_low`: the low window of the product, exactly,
/// with the sticky flag reporting anything above it. Exercises both of its
/// kernels (the windowed sweep and the full-product fallback).
fn check_mul_low_products(lens: &[usize]) {
    for &len in lens {
        let a = (UBig::ONE << (WORD_BITS * len)) - UBig::ONE;
        let b = (UBig::ONE << (WORD_BITS * len - 1)) + ubig!(12345);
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
        let m = (UBig::ONE << (WORD_BITS * words)) - ubig!(9);
        let ring = MontgomeryRepr::new_with_spectra(m.clone());
        let a = &m - ubig!(7);
        let b = &m - ubig!(3);
        let (ma, mb) = (ring.reduce(a.clone()), ring.reduce(b.clone()));
        assert_eq!((&ma * &mb).residue(), (&a * &b) % &m, "{} words", words);
        assert_eq!(ma.sqr().residue(), a.sqr() % &m, "{} words", words);
        assert_eq!(ma.residue(), &a % &m, "{} words", words);
        // a³ is assembled from the square so the house lint's dedicated operations
        // stay applicable (the operands here are deliberately distinct values).
        let a2 = a.sqr();
        assert_eq!(ma.pow(&ubig!(3)).residue(), (&a2 * &a) % &m, "{} words", words);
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
    with_env(&[("DASHU_THRESHOLD_SS_NTT", "100")], || {
        check_products(&[(300, 200), (150, 150)])
    });
    // the FMA-NTT backend entered with tuned-down thresholds (the balanced
    // and squaring values clamp to the defaults): products above the
    // Toom-4x2 band (2.5:1 to 3:1) with a moderately-filled transform, and
    // balanced near-full-transform products. The ladder below and the band
    // stay untouched. (Without a fused-`mul_add` target the backend compiles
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
    // The three-prime window: with the floor at zero its shapes route to
    // the whole-word pipeline (where the window predicate admits them),
    // with it at the maximum they return to the Toom ladder — both must
    // produce the exact products. 12300^2 sits inside the measured window
    // (the two-prime planner declines it); 11000^2 keeps the two-prime
    // engine either way.
    #[cfg(all(
        feature = "fma-ntt",
        any(
            target_feature = "fma",
            all(target_arch = "aarch64", target_feature = "neon")
        )
    ))]
    {
        for value in ["0", "18446744073709551615"] {
            with_env(&[("DASHU_THRESHOLD_FMA_NTT_THREE_PRIME", value)], || {
                check_products(&[(13000, 13000), (12300, 12300), (11000, 11000)]);
            });
        }
    }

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

    // the formatter's reciprocal splits: off, at the engine's minimum (clamped up
    // from below it), the default, and past every power of the radix
    for value in ["0", "1", "9", "18446744073709551615"] {
        with_env(&[("DASHU_THRESHOLD_BARRETT_SPLIT", value)], || {
            check_radix_round_trips(&[70, 130, 300]);
        });
    }
    // the floor at the engine's minimum over sizes from one power of the
    // radix up: every power the chunks are divided by, the top one of a
    // single chunk included, gets a reciprocal from the 16-word one up
    with_env(&[("DASHU_THRESHOLD_BARRETT_SPLIT", "1")], || {
        check_radix_round_trips(&[70, 100, 130, 260, 300, 520, 1030, 8300]);
    });

    // the const divisor's prepared reciprocal switches engines by divisor
    // length: the override pins every prepared divisor to the quotient-sized
    // engine (`1`), to the plain kernels (`0` or past every length), or
    // leaves the calibrated split — all must agree with plain division
    for value in ["0", "1", "760", "18446744073709551615"] {
        with_env(&[("DASHU_THRESHOLD_BARRETT_PREPARE", value)], || {
            let small = ConstDivisor::new_with_reciprocal(pattern_number(300, 0x1a2b));
            let large = ConstDivisor::new_with_reciprocal(pattern_number(2000, 0x3c4d));
            for ring in [&small, &large] {
                let d = ring.value();
                for words in [305usize, 600, 4001, 9000] {
                    let x = pattern_number(words, 0x5e7f_0001 ^ words as u64);
                    assert_eq!(&x % ring, &x % &d, "{words} words, {value}");
                    assert_eq!(&x / ring, &x / &d, "{words} words, {value}");
                }
            }
        });
    }

    // The SS ring used to fold the dividend must match the one used for
    // the product, even if the preferred transform changes after preparation.
    if WORD_BITS == 64 {
        use dashu_int::ops::DivRem;
        let d = (UBig::ONE << (760 * WORD_BITS - 1)) + 1u8;
        let shift = 300 * WORD_BITS + 1;
        let x = &d << shift;
        // K = 128 gives 768 words, K = 512 would round up to 1024.
        // The wide fixed setting also leaves more than a ring of padding.
        for (prepare, execute) in [("7,1", "9,1"), ("7,401", "7,401")] {
            let divisor = with_env(&[("DASHU_SS_FORCE", prepare)], || {
                ConstDivisor::new_with_reciprocal(d.clone())
            });
            with_env(&[("DASHU_SS_FORCE", execute)], || {
                let (q, r) = (&x).div_rem(&divisor);
                assert_eq!(q, UBig::ONE << shift);
                assert_eq!(r, UBig::ZERO);
            });
        }
    }

    // the nth-root decomposition thresholds: forcing the 5/7 stages on or off at
    // a small size must preserve the floor root and remainder for composite orders
    for value in ["0", "18446744073709551615"] {
        with_env(
            &[
                ("DASHU_THRESHOLD_NTH_ROOT_DECOMPOSE_5_7", value),
                ("DASHU_THRESHOLD_NTH_ROOT_PROFILE_NUM", "9"),
                ("DASHU_THRESHOLD_NTH_ROOT_PROFILE_DEN", "20"),
            ],
            || {
                let x = (UBig::ONE << 300) - UBig::ONE;
                for n in [35usize, 70, 105] {
                    let root = helpers::check_nth_root(&x, n);
                    let (r, rem) = NthRootRem::nth_root_rem(&x, n);
                    let rn = r.pow(n);
                    assert_eq!(r, root);
                    assert_eq!(&rn + &rem, x);
                    assert!(rem < (&r + UBig::ONE).pow(n) - rn.clone());
                    let (exact_root, exact) = x.nth_root(n);
                    assert_eq!(exact_root, root);
                    assert_eq!(exact, rn == x);
                }
            },
        );
    }

    // the thresholds of the half reduction: with the recursion off (the
    // Lehmer rounds alone), at the default leaf cutoff, at the minimum (the
    // recursion on operands of four words), and at 200 words (whose levels of
    // 300 to 400 words run the double-word Lehmer rounds under a certified
    // margin), the entry size at its minimum so that the recursion starts
    // wherever the leaf cutoff lets it, the three drivers of the GCD family
    // must agree bit for bit: around the recursion boundary of the default
    // (twice 64 words) and above, and on the small cases of every balance and
    // quotient pattern, where the minimum setting drives the recursion down
    // to pairs of four words
    // (parsing the baseline as `usize` fails on 32-bit targets, where it would
    // silently fall back to the default: the value is spelled for the target)
    let disabled = usize::MAX.to_string();
    let small_cases = small_gcd_cases();
    let small_lehmer_only = with_env(&[("DASHU_THRESHOLD_HALF_GCD", disabled.as_str())], || {
        small_gcd_results(&small_cases)
    });
    check_small_gcd_cases();
    let sizes = [40usize, 127, 128, 129, 200, 255, 256, 257, 400, 600, 1000];
    let lehmer_only = with_env(&[("DASHU_THRESHOLD_HALF_GCD", disabled.as_str())], || {
        gcd_family_results(&sizes)
    });
    for value in ["64", "2", "200"] {
        let recursive = with_env(
            &[
                ("DASHU_THRESHOLD_HALF_GCD", value),
                ("DASHU_THRESHOLD_HALF_GCD_ENTRY", "0"),
            ],
            || gcd_family_results(&sizes),
        );
        assert_eq!(
            recursive, lehmer_only,
            "the GCD family differs from the Lehmer rounds at DASHU_THRESHOLD_HALF_GCD={value}"
        );
        let small_recursive = with_env(
            &[
                ("DASHU_THRESHOLD_HALF_GCD", value),
                ("DASHU_THRESHOLD_HALF_GCD_ENTRY", "0"),
            ],
            || small_gcd_results(&small_cases),
        );
        assert_eq!(
            small_recursive, small_lehmer_only,
            "the GCD family differs from the Lehmer rounds on the small cases at DASHU_THRESHOLD_HALF_GCD={value}"
        );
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
            check_gcd_family(&[3, 5, 17, 40, 130]);
        });
    }
}
