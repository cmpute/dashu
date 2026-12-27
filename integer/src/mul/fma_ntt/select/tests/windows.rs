use super::super::*;
use crate::mul::fma_ntt::layout::memory_requirement_chunked_plan;

#[test]
fn test_chunked_envelope_requires_reachable_short_side() {
    // At total 2000, any 3:1 product has short side <= 500,
    // below both chunking floors.
    assert_eq!(envelope(2000, 1000), memory_requirement_envelope(2000));
    let plan = chunked_candidate(2400, 800).unwrap();
    let exact = memory_requirement_chunked_plan(&plan, 2400, 800);
    assert!(envelope(3200, 1600).size() >= exact.size());
    assert!(!matches!(candidate(2400, 800, Op::Sqr), Some(FmaPlan::Chunked(_))));
}

/// The shape windows of the FMA-NTT engine predicates at the default
/// thresholds. Each case mirrors a row of the M1 benchmark tables.
#[test]
fn test_fma_ntt_candidate_windows() {
    let check = |cases: &[(usize, usize, Op, bool)]| {
        for &(a, b, op, want) in cases {
            assert_eq!(
                two_prime_window(a, b, op).is_some(),
                want,
                "two_prime_window({a}, {b}, {op:?})"
            );
        }
    };
    check(&[
        // balanced: threshold, utilization floor and length-doubling cliffs
        (2800, 2800, Op::Mul, true),
        (2048, 2048, Op::Mul, true),
        (1400, 1400, Op::Mul, true),
        (1024, 1024, Op::Mul, false),
        (512, 512, Op::Mul, false),
        (2, 2, Op::Mul, false),
        (1700, 1700, Op::Mul, false),
        (2896, 2896, Op::Mul, false),
        // band shapes above the Toom-4x2 band
        (2099, 700, Op::Mul, true),
        (2999, 1000, Op::Mul, true),
        (4197, 1400, Op::Mul, true),
        (5399, 1800, Op::Mul, true),
        (4799, 1600, Op::Mul, true),
        (5249, 1750, Op::Mul, true),
        (2549, 850, Op::Mul, false),
        // chunked shapes and the band floor
        (6000, 1000, Op::Mul, false),
        (1500, 700, Op::Mul, false),
        (3000, 1500, Op::Mul, true),
        (2016, 1008, Op::Mul, false),
        // squaring window
        (1400, 1400, Op::Sqr, true),
        (1300, 1300, Op::Sqr, false),
        (1900, 1900, Op::Sqr, true),
        (2048, 2048, Op::Sqr, true),
    ]);
    assert!(plan(2, 2, Op::Mul).is_some());
    assert!(plan(2896, 2896, Op::Mul).is_some());

    let chunked = [
        (3000usize, 1000usize, true),
        (6000, 2000, true),
        (12000, 4000, true),
        (24000, 8000, true),
        (4000, 1000, true),
        (16000, 4000, true),
        (48000, 8000, true),
        (160000, 8000, true),
        (32000, 8000, true),
        (44000, 8000, true),
        (999, 300, false),
    ];
    for (a, b, want) in chunked {
        assert_eq!(chunked_candidate(a, b).is_some(), want, "chunked_candidate({a}, {b})");
    }
    assert!(plan_chunked(1000, 300).is_some());
    assert!(plan_chunked(20_000, 2000).is_some());

    let three_true = [
        (11_500usize, 11_500usize),
        (12_000, 12_000),
        (12_288, 12_288),
        (12_300, 12_300),
        (13_000, 13_000),
        (22_000, 22_000),
        (24_600, 24_600),
        (26_000, 26_000),
        (45_000, 45_000),
        (49_200, 49_200),
        (11_000, 11_000),
        (13_700, 13_700),
        (16_000, 16_000),
        (16_384, 16_384),
        (30_000, 30_000),
        (32_000, 32_000),
        (32_768, 32_768),
        (56_000, 56_000),
        (64_000, 64_000),
        (65_536, 65_536),
        (32_800, 32_800),
        (65_600, 65_600),
    ];
    for (a, b) in three_true {
        assert!(three_prime_window(a, b, Op::Mul).is_some(), "three_prime_window({a}, {b})");
    }
    for (a, b) in [
        (10_700usize, 10_700usize),
        (52_000, 13_000),
        (24_000, 11_000),
    ] {
        assert!(three_prime_window(a, b, Op::Mul).is_none(), "three_prime_window({a}, {b})");
    }

    for (a, b) in [
        (16_000usize, 16_000usize),
        (32_000, 32_000),
        (36_000, 36_000),
        (40_000, 40_000),
        (45_000, 45_000),
        (47_000, 47_000),
        (49_200, 49_200),
        (94_200, 94_200),
        (100_000, 100_000),
        (1_000_000, 1_000_000),
    ] {
        assert!(four_prime_window(a, b, Op::Mul).is_some(), "four_prime_window({a}, {b})");
    }
    for (a, b) in [(1_000usize, 1_000usize), (24_000, 11_000)] {
        assert!(four_prime_window(a, b, Op::Mul).is_none(), "four_prime_window({a}, {b})");
    }
    assert!(plan_three_prime(13_000, 13_000, Op::Sqr).is_some());
    assert!(candidate(13_000, 13_000, Op::Sqr).is_some());
    // The square floors sit at 500 words, where the three-prime square
    // first clears the Toom-3 ladder by 23-25% and the eight-prime by
    // 13-17% (`crossover_fma_ntt_sqr_pipelines`, AMD Ryzen 5 7535U);
    // the four-prime window keeps the multiplication floor for squares
    // (it stayed a ranked runner-up through 22627 words).
    assert!(three_prime_window(500, 500, Op::Sqr).is_some());
    assert!(three_prime_window(499, 499, Op::Sqr).is_none());
    assert!(three_prime_window(500, 500, Op::Mul).is_none()); // product floor is 11000
    assert!(four_prime_window(500, 500, Op::Sqr).is_none());

    for (a, b, k) in [
        (11_000usize, 11_000usize, 2usize),
        (13_700, 13_700, 3),
        (16_000, 16_000, 3),
        (16_384, 16_384, 3),
        (30_000, 30_000, 3),
        (32_000, 32_000, 3),
        (32_768, 32_768, 3),
        (32_800, 32_800, 4),
        (56_000, 56_000, 3),
        (64_000, 64_000, 3),
        (65_536, 65_536, 3),
        (65_600, 65_600, 4),
    ] {
        assert!(
            matches!(balanced_candidate(a, b, Op::Mul), Some(ref p) if p.packing.primes() == k),
            "balanced_candidate({a}, {b})"
        );
    }
}
