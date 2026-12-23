use super::super::*;

/// A band shape past the band kernel's edge that no window admits
/// takes a transform pipeline instead of the Toom-4 ladder, and no
/// other shape changes route. The hole shapes are measured on
/// Ryzen 5 7535U (AVX2, native codegen, same-source builds with and
/// without the fill-in, best of 3): 8.7-15.8x faster — 524288x262144
/// 812 -> 80 ms, 450000x225000 671 -> 75, 1000000x500000 1979 ->
/// 166, 1048576x524288 2167 -> 170, 1500000x750000 3604 -> 329,
/// 2000000x1000000 5549 -> 352 — and the admitted shapes below
/// measured level.
#[test]
fn test_band_fill_in() {
    // The hole: in the band and past the kernel's edge, the
    // two-prime planner's widest feasible width under its fill
    // floors, the eight-prime pipeline past its capacity and the
    // three- and four-prime windows exempting the band. The
    // fill-in supplies the three-prime whole-word plan.
    for (a, b, len) in [
        (524_288, 262_144, 786_432),
        (450_000, 225_000, 786_432),
        (1_000_000, 500_000, 1_572_864),
        (1_048_576, 524_288, 1_572_864),
        (1_500_000, 750_000, 3_145_728),
        (2_000_000, 1_000_000, 3_145_728),
    ] {
        assert!(balanced_candidate(a, b, Op::Mul).is_none(), "({a}, {b})");
        assert!(eight_prime_window(a, b, Op::Mul).is_none(), "({a}, {b})");
        assert!(
            matches!(
                candidate(a, b, Op::Mul),
                Some(FmaPlan::Balanced(ref p)) if p.packing == Packing::Three64 && p.len == len
            ),
            "({a}, {b})"
        );
    }
    let FmaPlan::Balanced(plan) = candidate(524_288, 262_144, Op::Mul).unwrap() else {
        panic!("the fill-in takes the shape")
    };
    assert_eq!(
        (plan.packing.primes(), plan.packing.bits(), plan.m, plan.n, plan.t, plan.len),
        (3, 64, 524_288, 262_144, 786_431, 786_432)
    );

    // The guards: the band kernel's reach (its edge is on the
    // smaller side) and the shapes outside the band — 2.5:1, and
    // under 1.5:1.
    assert!(band_fill_in(8000, 4000).is_none()); // at the edge
    assert!(band_fill_in(10_000, 4000).is_none());
    assert!(band_fill_in(100_000, 66_667).is_none());
    assert!(band_fill_in(100_000, 66_666).is_some()); // from 1.5:1

    // Each pipeline behind its own window's floor: past the band
    // kernel's edge the ladder keeps the shape until the three-prime
    // floor, and the four-prime pipeline joins from its own — where
    // its 92-bit width shortens the length, it takes over at once.
    assert!(band_fill_in(8001, 4001).is_none());
    assert!(matches!(
        band_fill_in(24_001, 15_999),
        Some(ref p) if p.packing.primes() == 3 && p.len == 49_152
    ));
    assert!(matches!(
        band_fill_in(24_002, 16_000),
        Some(ref p) if p.packing == Packing::Four92 && p.len == 32_768
    ));

    // The cheaper of the two pipelines by the cost model: the
    // four-prime 92-bit width where it shortens the length against
    // the whole-word plan (the smaller shapes — there the
    // eight-prime pipeline takes the shape anyway), the three-prime
    // whole-word plan where the two share the length.
    assert!(matches!(
        band_fill_in(100_000, 66_666),
        Some(ref p) if p.packing == Packing::Four92 && p.len == 131_072
    ));
    assert!(matches!(
        band_fill_in(524_288, 262_144),
        Some(ref p) if p.packing == Packing::Three64
    ));
    // Past the three-prime capacity the four-prime whole-word width
    // stands in, and the fill-in stays total over the band.
    assert!(plan_three_prime(9_000_000, 4_500_000, Op::Mul).is_none());
    assert!(matches!(
        band_fill_in(9_000_000, 4_500_000),
        Some(ref p) if p.packing == Packing::Four64 && p.len == 16_777_216
    ));

    // Only where nothing else admits. A band shape a window claims
    // keeps its pipeline: the eight-prime one within its capacity,
    // from the kernel's edge up.
    for (a, b) in [(4_000, 2_000), (16_384, 8_192), (262_144, 131_072)] {
        assert!(
            matches!(
                candidate(a, b, Op::Mul),
                Some(FmaPlan::Balanced(ref p)) if p.packing.primes() == 8
            ),
            "({a}, {b})"
        );
    }
    // The two-prime one where its fill clears its floors. At
    // 600000x300000 the fill-in's plan scores 12% cheaper on
    // `pipeline_cost` and still stands down: re-ranking admitted
    // pipelines is a measurement's to make, not the fill-in's.
    assert!(band_fill_in(600_000, 300_000).is_some());
    for (a, b, len) in [
        (393_216, 196_608, 1_048_576),
        (600_000, 300_000, 1_572_864),
        (1_090_000, 545_000, 3_145_728),
    ] {
        assert!(
            matches!(
                candidate(a, b, Op::Mul),
                Some(FmaPlan::Balanced(ref p)) if p.packing == Packing::Two(40) && p.len == len
            ),
            "({a}, {b})"
        );
    }
}
