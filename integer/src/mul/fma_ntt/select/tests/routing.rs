use super::super::*;
use crate::mul::transform::{candidate as tier_candidate, TransformPlan};

#[test]
fn test_eight_prime_routing() {
    let p = eight_prime_window(800, 800).unwrap();
    assert_eq!(
        (p.packing.primes(), p.packing.bits(), p.m, p.n, p.t, p.len),
        (8, 192, 267, 267, 533, 768)
    );
    assert!(eight_prime_window(799, 799).is_none());
    assert!(eight_prime_window(10_000, 1_000).is_none());
    assert!(plan_eight_prime(10_000, 1_000, Op::Mul).is_some());
    assert_eq!(eight_prime_window(1537, 1537).map(|p| (p.t, p.len)), Some((1025, 1536)));
    assert!(eight_prime_window(1200, 600).is_some());
    assert!(eight_prime_window(1200, 599).is_none());
    assert!(eight_prime_window(1500, 600).is_none());
    assert!(eight_prime_window(8000, 3000).is_some());
    for (a, b) in [(800, 800), (6000, 6000), (1600, 800), (1200, 600)] {
        assert!(balanced_candidate(a, b, Op::Mul).is_none());
        assert!(matches!(
            candidate(a, b, Op::Mul),
            Some(FmaPlan::Balanced(ref p)) if p.packing.primes() == 8
        ));
    }
    assert!(two_prime_window(3200, 1600, Op::Mul).is_some());
    assert!(matches!(
        candidate(3200, 1600, Op::Mul),
        Some(FmaPlan::Balanced(ref p)) if p.packing.primes() == 8
    ));
    for (a, b) in [
        (11_000, 11_000),
        (5000, 4000),
        (18_000, 18_000),
        (32_800, 32_800),
    ] {
        assert!(balanced_candidate(a, b, Op::Mul).unwrap().packing.primes() < 8);
        assert!(matches!(
            candidate(a, b, Op::Mul),
            Some(FmaPlan::Balanced(ref p)) if p.packing.primes() == 8
        ));
    }
    for (a, b) in [(13_700, 13_700), (16_000, 16_000), (24_577, 24_577)] {
        assert!(eight_prime_window(a, b).is_some());
        assert!(matches!(
            candidate(a, b, Op::Mul),
            Some(FmaPlan::Balanced(ref p)) if p.packing.primes() == 3
        ));
    }
    assert!(plan_eight_prime(8000, 8000, Op::Sqr).is_none());
    assert!(!matches!(
        candidate(6000, 6000, Op::Sqr),
        Some(FmaPlan::Balanced(ref p)) if p.packing.primes() == 8
    ));
    for (a, b) in [
        (4000, 1000),
        (48_000, 12_000),
        (30_000, 10_000),
        (2400, 800),
    ] {
        assert!(matches!(
            candidate(a, b, Op::Mul),
            Some(FmaPlan::Chunked(ref p)) if p.packing == Packing::Eight192
        ));
    }
    let two = plan_chunked(96_000, 32_000).unwrap();
    let eight = plan_chunked_8(96_000, 32_000).unwrap();
    assert!(
        20 * u128::from(chunked_cost(96_000, 32_000, &eight))
            > 19 * u128::from(chunked_cost(96_000, 32_000, &two))
    );
    assert!(matches!(
        candidate(96_000, 32_000, Op::Mul),
        Some(FmaPlan::Chunked(ref p)) if p.packing.primes() == 2
    ));
    assert!(candidate(2000, 500, Op::Mul).is_none());
    assert!(candidate(799, 799, Op::Mul).is_none());
}

#[test]
fn test_tier_routing() {
    assert!(matches!(
        tier_candidate(48000, 8000, Op::Mul),
        Some(TransformPlan::Fma(FmaPlan::Chunked(_)))
    ));
    assert!(matches!(
        tier_candidate(2800, 2800, Op::Mul),
        Some(TransformPlan::Fma(FmaPlan::Balanced(_)))
    ));
    assert!(matches!(
        tier_candidate(6000, 6000, Op::Mul),
        Some(TransformPlan::Fma(FmaPlan::Balanced(plan))) if plan.packing.primes() == 8
    ));
    for (a, b) in [(1400, 1400), (6000, 6000), (2048, 2048), (1900, 1900)] {
        assert!(matches!(
            tier_candidate(a, b, Op::Sqr),
            Some(TransformPlan::Fma(FmaPlan::Balanced(_)))
        ));
    }
    assert!(matches!(
        tier_candidate(12_300, 12_300, Op::Mul),
        Some(TransformPlan::Fma(FmaPlan::Balanced(plan))) if plan.packing.primes() == 3
    ));
    assert!(tier_candidate(2000, 500, Op::Mul).is_none());
    assert!(matches!(
        tier_candidate(3000, 800, Op::Mul),
        Some(TransformPlan::Fma(FmaPlan::Chunked(ref p))) if p.packing == Packing::Eight192
    ));
    assert!(matches!(
        tier_candidate(524_288, 262_144, Op::Mul),
        Some(TransformPlan::Fma(FmaPlan::Balanced(plan))) if plan.packing.primes() == 3
    ));
    assert!(tier_candidate(2, 2, Op::Mul).is_none());
    assert!(tier_candidate(2000, 500, Op::Sqr).is_none());
}
