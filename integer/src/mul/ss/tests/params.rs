use super::super::testing::{W, WORD_BITS};
use super::super::*;

#[test]
fn test_params_constraints() {
    // a spread of operand sizes: check the structural invariants
    for &l in &[
        100u64,
        1 << 10,
        (1 << 10) + 1,
        1 << 11,
        1 << 14,
        1 << 16,
        (1 << 20) + 123,
        1 << 21,
    ] {
        let p = Params::select(l as usize, l as usize);
        let w = WORD_BITS;
        assert_eq!((2 * p.s * w) % p.k, 0usize, "K | 2N for l={l}");
        assert!(p.s > 2 * p.m, "s bound for l={l}");
        assert!(p.k * p.m >= l as usize, "covers l for l={l}");
        assert!(p.k_log >= MIN_LOG_K && p.k_log <= MAX_LOG_K);
    }
}

#[test]
#[cfg(not(all(
    feature = "fma-ntt",
    any(
        target_feature = "fma",
        all(target_arch = "aarch64", target_feature = "neon")
    )
)))]
fn test_candidate_constraints() {
    // every candidate must cover the product and keep the signed
    // coefficients inside the residue; and the shortest transform is
    // always available
    for &total in &[81usize, 1000, 34001, 136001, 545001, 1 << 20, 1 << 24] {
        let mut count = 0;
        for k_log in MIN_LOG_K..=MAX_LOG_K {
            let p = match Params::candidate(k_log, total) {
                Some(p) => p,
                None => continue,
            };
            count += 1;
            assert_eq!((2 * p.s * WORD_BITS) % p.k, 0, "K | 2N (total={total}, k_log={k_log})");
            assert_eq!(
                (p.s * WORD_BITS) % 4,
                0,
                "4 | N for the sqrt(2) root (total={total}, k_log={k_log})"
            );
            assert!(p.k * p.m >= total, "coverage (total={total}, k_log={k_log})");
            assert!(
                2 * p.m * WORD_BITS + k_log < p.s * WORD_BITS,
                "coefficient bound (total={total}, k_log={k_log})"
            );
            assert!(
                p.s as u64 <= MAX_RESIDUE_SLACK * (2 * p.m as u64 + 1),
                "residue slack (total={total}, k_log={k_log})"
            );
            // narrowest: one alignment step less must break the bound
            let step = p.k / (p.k as u64).gcd(2 * W) as usize;
            if p.s > step {
                assert!(
                    2 * p.m * WORD_BITS + k_log + 1 > (p.s - step) * WORD_BITS,
                    "narrower would do (total={total}, k_log={k_log})"
                );
            }
        }
        assert!(count >= 1, "candidates at total={total}");
    }
    // wide enough products only take blocks of at least MIN_BLOCK_WORDS
    for &words in &[2_048usize, 34_000, 545_000] {
        let p = Params::select(words, words);
        assert!(p.m as u64 >= MIN_BLOCK_WORDS, "block floor at {words}: m={}", p.m);
    }
    // the scratch bounds cover the planner's choice, tightly
    for &words in &[16_400usize, 68_000, 545_000] {
        let total = 2 * words + 1;
        let need = memory_requirement_exact(words, words).size();
        let bound = memory_requirement_up_to(total, Op::Mul).size();
        assert!(bound >= need, "bound {bound} < need {need} at {words}");
        assert!(bound <= 4 * need, "bound {bound} is loose at {words} (need {need})");
        let need = memory_requirement_sqr(words).size();
        let bound = memory_requirement_up_to(total, Op::Sqr).size();
        assert!(bound >= need, "square bound {bound} < need {need} at {words}");
        assert!(bound <= 4 * need, "square bound {bound} is loose at {words} (need {need})");
    }
}

#[test]
fn test_planner_choices() {
    if W != 64 {
        // pinned for 64-bit words only
        return;
    }
    // the planner's choices at the forced-parameter sweep sizes, calibrated on
    // the 64-bit calibration machine; pin them so that a change to the model
    // or the kernel ladder shows up as a diff
    let pick = |words: usize| {
        let p = Params::select(words, words);
        (p.k, p.s)
    };
    let expected: &[(usize, usize, usize)] = &[
        (4_500, 512, 40),
        (6_000, 256, 96),
        (8_000, 512, 68),
        (10_000, 1024, 48),
        (20_000, 2048, 48),
        (17_000, 1024, 72),
        (34_000, 1024, 136),
        (68_000, 2048, 144),
        (136_000, 2048, 272),
        (272_000, 4096, 288),
        (545_000, 8192, 320),
    ];
    for &(words, k, s) in expected {
        assert_eq!(pick(words), (k, s), "planner choice at {words} words");
    }
}

#[test]
fn test_half_aligned_twist_is_selected() {
    // The fixed 333-word runtime tests must exercise the sqrt(2) twist path:
    // the selected modulus is half-aligned (K | 2N but not K | N).
    let p = Params::select(333, 333);
    assert_eq!((2 * p.s * WORD_BITS) % p.k, 0);
    assert_ne!((p.s * WORD_BITS) % p.k, 0, "K | N at 333 words");
    assert!(p.twist_step() % 2 == 1, "odd twist exponent at 333 words");
}
