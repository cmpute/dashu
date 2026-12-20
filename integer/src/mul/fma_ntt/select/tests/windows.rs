use super::super::*;
use crate::mul::fma_ntt::layout::memory_requirement_chunked_plan;

#[test]
fn test_chunked_envelope_requires_reachable_short_side() {
    assert_eq!(envelope(2000, 1000), memory_requirement_envelope(2000));
    let plan = chunked_candidate(2400, 800).unwrap();
    let exact = memory_requirement_chunked_plan(&plan, 2400, 800);
    assert!(envelope(3200, 1600).size() >= exact.size());
    assert!(!matches!(candidate(2400, 800, Op::Sqr), Some(FmaPlan::Chunked(_))));
}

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
        (2800, 2800, Op::Mul, true),
        (1400, 1400, Op::Mul, true),
        (1024, 1024, Op::Mul, false),
        (1700, 1700, Op::Mul, false),
        (2896, 2896, Op::Mul, false),
        (2099, 700, Op::Mul, true),
        (4799, 1600, Op::Mul, true),
        (2549, 850, Op::Mul, false),
        (6000, 1000, Op::Mul, false),
        (3000, 1500, Op::Mul, true),
        (1400, 1400, Op::Sqr, true),
        (1300, 1300, Op::Sqr, false),
        (2048, 2048, Op::Sqr, true),
    ]);
    assert!(plan(2, 2, Op::Mul).is_some());
    assert!(plan(2896, 2896, Op::Mul).is_some());

    for (a, b, want) in [
        (3000usize, 1000usize, true),
        (6000, 2000, true),
        (160000, 8000, true),
        (999, 300, false),
    ] {
        assert_eq!(chunked_candidate(a, b).is_some(), want, "chunked_candidate({a}, {b})");
    }
    assert!(plan_chunked(1000, 300).is_some());
    assert!(plan_chunked(20_000, 2000).is_some());

    for (a, b) in [
        (11_500usize, 11_500usize),
        (12_288, 12_288),
        (24_600, 24_600),
        (32_768, 32_768),
        (65_536, 65_536),
        (65_600, 65_600),
    ] {
        assert!(three_prime_window(a, b).is_some(), "three_prime_window({a}, {b})");
    }
    for (a, b) in [(10_700usize, 10_700usize), (52_000, 13_000)] {
        assert!(three_prime_window(a, b).is_none(), "three_prime_window({a}, {b})");
    }
    for (a, b) in [
        (16_000usize, 16_000usize),
        (47_000, 47_000),
        (49_200, 49_200),
        (100_000, 100_000),
    ] {
        assert!(four_prime_window(a, b).is_some(), "four_prime_window({a}, {b})");
    }
    for (a, b) in [(1_000usize, 1_000usize), (24_000, 11_000)] {
        assert!(four_prime_window(a, b).is_none(), "four_prime_window({a}, {b})");
    }
    assert!(plan_three_prime(13_000, 13_000, Op::Sqr).is_some());
    assert!(candidate(13_000, 13_000, Op::Sqr).is_some());

    for (a, b, k) in [
        (11_000usize, 11_000usize, 2usize),
        (13_700, 13_700, 3),
        (32_800, 32_800, 4),
        (65_600, 65_600, 4),
    ] {
        assert!(
            matches!(balanced_candidate(a, b, Op::Mul), Some(ref p) if p.packing.primes() == k),
            "balanced_candidate({a}, {b})"
        );
    }
}
