use super::super::*;

#[test]
fn test_band_fill_in() {
    for (a, b, len) in [
        (524_288usize, 262_144usize, 786_432usize),
        (1_000_000, 500_000, 1_572_864),
    ] {
        assert!(balanced_candidate(a, b, Op::Mul).is_none());
        assert!(eight_prime_window(a, b).is_none());
        assert!(matches!(
            candidate(a, b, Op::Mul),
            Some(FmaPlan::Balanced(ref p)) if p.packing == Packing::Three64 && p.len == len
        ));
    }
    let FmaPlan::Balanced(plan) = candidate(524_288, 262_144, Op::Mul).unwrap() else {
        panic!("the fill-in takes the shape")
    };
    assert_eq!(
        (plan.packing.primes(), plan.packing.bits(), plan.m, plan.n, plan.t, plan.len),
        (3, 64, 524_288, 262_144, 786_431, 786_432)
    );

    assert!(band_fill_in(8000, 4000).is_none());
    assert!(band_fill_in(10_000, 4000).is_none());
    assert!(band_fill_in(100_000, 66_667).is_none());
    assert!(band_fill_in(100_000, 66_666).is_some());
    assert!(band_fill_in(8001, 4001).is_none());
    assert!(matches!(
        band_fill_in(24_001, 15_999),
        Some(ref p) if p.packing.primes() == 3 && p.len == 49_152
    ));
    assert!(matches!(
        band_fill_in(24_002, 16_000),
        Some(ref p) if p.packing == Packing::Four92 && p.len == 32_768
    ));
    assert!(matches!(
        band_fill_in(100_000, 66_666),
        Some(ref p) if p.packing == Packing::Four92 && p.len == 131_072
    ));
    assert!(matches!(
        band_fill_in(9_000_000, 4_500_000),
        Some(ref p) if p.packing == Packing::Four64 && p.len == 16_777_216
    ));
    for (a, b) in [(4_000, 2_000), (16_384, 8_192), (262_144, 131_072)] {
        assert!(matches!(
            candidate(a, b, Op::Mul),
            Some(FmaPlan::Balanced(ref p)) if p.packing.primes() == 8
        ));
    }
    assert!(band_fill_in(600_000, 300_000).is_some());
    for (a, b, len) in [
        (393_216usize, 196_608usize, 1_048_576usize),
        (600_000, 300_000, 1_572_864),
    ] {
        assert!(matches!(
            candidate(a, b, Op::Mul),
            Some(FmaPlan::Balanced(ref p)) if p.packing == Packing::Two(40) && p.len == len
        ));
    }
}
