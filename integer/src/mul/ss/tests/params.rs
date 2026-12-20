use super::super::testing::{W, WORD_BITS};
use super::super::*;

#[test]
fn test_params_constraints() {
    for &l in &[100usize, 1 << 10, 1 << 20] {
        let p = Params::select(l, l);
        let w = WORD_BITS;
        assert_eq!((p.s * w) % p.k, 0);
        assert!(p.s > 2 * p.m);
        assert!(p.k * p.m >= l);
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
    for &total in &[1000usize, 1 << 20] {
        let mut count = 0;
        for k_log in MIN_LOG_K..=MAX_LOG_K {
            let p = match Params::candidate(k_log, total) {
                Some(p) => p,
                None => continue,
            };
            count += 1;
            assert_eq!((p.s * WORD_BITS) % p.k, 0);
            assert!(p.k * p.m >= total);
            assert!(2 * p.m * WORD_BITS + k_log < p.s * WORD_BITS);
            assert!(p.s as u64 <= MAX_RESIDUE_SLACK * (2 * p.m as u64 + 1));
            let step = p.k / (p.k as u64).gcd(W) as usize;
            if p.s > step {
                assert!(2 * p.m * WORD_BITS + k_log + 1 > (p.s - step) * WORD_BITS);
            }
        }
        assert!(count >= 1);
    }
    let p = Params::select(34_000, 34_000);
    assert!(p.m as u64 >= MIN_BLOCK_WORDS);
    let total = 2 * 16_400 + 1;
    let need = memory_requirement_exact(16_400, 16_400).size();
    let bound = memory_requirement_up_to(total, Op::Mul).size();
    assert!(bound >= need && bound <= 4 * need);
    let need = memory_requirement_sqr(16_400).size();
    let bound = memory_requirement_up_to(total, Op::Sqr).size();
    assert!(bound >= need && bound <= 4 * need);
}

#[test]
fn test_planner_choices() {
    if W != 64 {
        return;
    }
    let pick = |words: usize| {
        let p = Params::select(words, words);
        (p.k, p.s)
    };
    let expected = [
        (8_000usize, 512usize, 72usize),
        (34_000, 1024, 144),
        (136_000, 2048, 288),
        (545_000, 4096, 576),
    ];
    for &(words, k, s) in &expected {
        assert_eq!(pick(words), (k, s));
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
fn test_envelope_covers_exact() {
    for &(a, b) in &[(20_000usize, 20_000usize), (32_769, 16_385)] {
        let bound = memory_requirement_up_to(a + b, Op::Mul).size();
        let need = memory_requirement_exact(a, b).size();
        assert!(bound >= need && bound <= 2 * need);
        let envelope = mul::memory_chain_budget_envelope(a + b, b).size();
        assert!(envelope >= need);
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
fn test_squaring_budget_covers_shorter_operands() {
    let ss = threshold::ss();
    let mut widest = sqr::memory_requirement_exact(ss - 1).size();
    for len in [ss - 1, ss, ss + 1000, ss + 60_000] {
        let need = memory_requirement_sqr(len).size();
        widest = widest.max(need);
        let up_to = sqr::memory_requirement_envelope(len).size();
        assert!(up_to >= need);
        assert!(up_to >= widest);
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
fn test_pointwise_budget_below_backend() {
    let ss = threshold::ss();
    for s in [ss - 1, ss, 2 * ss] {
        let budget = pointwise_budget(s).size();
        let product = mul::memory_requirement_exact_below_fft(2 * s, s).size();
        let square = sqr::memory_requirement_exact_below_fft(s).size();
        assert_eq!(budget, product.max(square));
    }
}

#[test]
fn test_single_spectrum_budgets_fixed() {
    let word = core::mem::size_of::<Word>();
    for &n in &[333usize, 8000] {
        let spectrum = {
            let p = Params::select(n, n);
            p.k * (p.s + 1) * word
        };
        let product = memory_requirement_exact(n, n).size();
        assert_eq!(product - memory_requirement_sqr(n).size(), spectrum);
        assert_eq!(product - memory_requirement_prepared(n, n).size(), spectrum);
        assert!(memory_requirement_prepared(n + 1, n).size() < product);
    }
}
