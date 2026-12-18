use super::super::layout::memory_requirement_chunked_plan;
use super::*;
use crate::mul::transform::{candidate as tier_candidate, TransformPlan};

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

/// The shape windows of the two FMA-NTT engine predicates, at the
/// default thresholds. Each case mirrors a row of the M1 benchmark
/// tables (see `crossover_fma_ntt`): routed shapes measured faster
/// than the default dispatch, rejected shapes slower. Env-var forcing
/// is exercised in `tests/tuning.rs` (env vars are process-global).
#[test]
fn test_fma_ntt_candidate_windows() {
    // Balanced shapes with a moderately-filled transform, from the
    // balanced threshold up.
    assert!(two_prime_window(2800, 2800, Op::Mul).is_some());
    assert!(two_prime_window(2048, 2048, Op::Mul).is_some());
    assert!(two_prime_window(1400, 1400, Op::Mul).is_some());
    // Balanced below the balanced threshold or below the utilization
    // floor: the ladder is faster there.
    assert!(two_prime_window(1024, 1024, Op::Mul).is_none());
    assert!(two_prime_window(512, 512, Op::Mul).is_none());
    assert!(two_prime_window(2, 2, Op::Mul).is_none());
    // The len-doubling cliffs persist for mixed lengths at lower
    // utilization (the radix-3 stage costs two multiplies per triad,
    // so mixed lens need 13/16): 1700 words (80% at len 6144) and
    // 2896 words (70% at len 12288) stay below it, on the ladder.
    assert!(two_prime_window(1700, 1700, Op::Mul).is_none());
    assert!(two_prime_window(2896, 2896, Op::Mul).is_none());
    // Above the Toom-4x2 band: moderately-filled transforms from the
    // band threshold up, and low-utilization transforms from the
    // balanced threshold up (the chunked Toom-4 fallback grows with the
    // long operand while the FMA cost stays flat between cliffs).
    assert!(two_prime_window(2099, 700, Op::Mul).is_some());
    assert!(two_prime_window(2999, 1000, Op::Mul).is_some());
    assert!(two_prime_window(4197, 1400, Op::Mul).is_some());
    assert!(two_prime_window(5399, 1800, Op::Mul).is_some());
    assert!(two_prime_window(4799, 1600, Op::Mul).is_some());
    assert!(two_prime_window(5249, 1750, Op::Mul).is_some());
    // 2549x850 (just under 3:1): 80% mixed utilization sits under
    // the 13/16 mixed floor — the chunked Toom-4 tier keeps it.
    assert!(two_prime_window(2549, 850, Op::Mul).is_none());
    // The chunked shapes never route to the balanced predicate. The
    // Toom-4x2 band does, from the balanced floor and inside the fill
    // floors (measured 22-62% faster than the band's kernel):
    // 3000x1500 (2:1) fills 82% of a pure length; 1500x700 sits below
    // the floor and 2016x1008 (73% mixed) under it.
    assert!(two_prime_window(6000, 1000, Op::Mul).is_none()); // 6:1, chunked
    assert!(two_prime_window(1500, 700, Op::Mul).is_none()); // 2.14:1, in band
    assert!(two_prime_window(3000, 1500, Op::Mul).is_some()); // 2:1, in band
    assert!(two_prime_window(2016, 1008, Op::Mul).is_none()); // 2:1, 73% mixed

    // The squaring window: from its dedicated threshold up, with the
    // tighter 7/10 utilization floor (see the Op::Sqr arm above).
    // 1400 words: 99%-full pure len-4096 transform; 1300 words sits
    // below the threshold; 1900 words fills 90% of the mixed len 6144
    // and 2048 words 97% of the same length (pre mixed radix they were
    // 67% and 73% of the pure 8192-point window, and 1900 stayed below
    // the floor).
    assert!(two_prime_window(1400, 1400, Op::Sqr).is_some());
    assert!(two_prime_window(1300, 1300, Op::Sqr).is_none());
    assert!(two_prime_window(1900, 1900, Op::Sqr).is_some());
    assert!(two_prime_window(2048, 2048, Op::Sqr).is_some());
    // Plans exist for all of these; only the windows gate the routing.
    assert!(plan(2, 2, Op::Mul).is_some());
    assert!(plan(2896, 2896, Op::Mul).is_some());

    // The chunked window: measured rows of the chunked benchmark
    // (adaptive plans, best of 5 vs the default dispatch) from the
    // short-side threshold up.
    assert!(chunked_candidate(3000, 1000).is_some()); // -29%
    assert!(chunked_candidate(6000, 2000).is_some()); // -51%
    assert!(chunked_candidate(12000, 4000).is_some()); // -57%
    assert!(chunked_candidate(24000, 8000).is_some()); // -31% (3:1 kept)
    assert!(chunked_candidate(4000, 1000).is_some()); // 4:1, -30%
    assert!(chunked_candidate(16000, 4000).is_some()); // 4:1, -50%
    assert!(chunked_candidate(48000, 8000).is_some()); // 6:1, -9%
    assert!(chunked_candidate(160000, 8000).is_some()); // 20:1, -25%
    assert!(chunked_candidate(32000, 8000).is_some()); // 4:1
    assert!(chunked_candidate(44000, 8000).is_some()); // 5.5:1
    assert!(chunked_candidate(999, 300).is_none()); // below the threshold
    assert!(plan_chunked(1000, 300).is_some());
    assert!(plan_chunked(20_000, 2000).is_some());

    // The three-prime window: every product from the window floor up
    // whose transform fills at least 5/8 (bench rows of
    // `crossover_fma_ntt_three_prime`: -56% .. -75% where the
    // two-prime pipeline loses).
    assert!(three_prime_window(11_500, 11_500).is_some()); // -56%
    assert!(three_prime_window(12_000, 12_000).is_some()); // -57%
    assert!(three_prime_window(12_288, 12_288).is_some()); // -58%
    assert!(three_prime_window(12_300, 12_300).is_some()); // -58%
    assert!(three_prime_window(13_000, 13_000).is_some()); // -60%
    assert!(three_prime_window(22_000, 22_000).is_some()); // -63%
    assert!(three_prime_window(24_600, 24_600).is_some()); // -67%
    assert!(three_prime_window(26_000, 26_000).is_some()); // -69%
    assert!(three_prime_window(45_000, 45_000).is_some()); // -73%
    assert!(three_prime_window(49_200, 49_200).is_some()); // -75%
                                                           // Shapes the two-prime window admits as well — the window now
                                                           // co-admits them and the cost model decides (see below).
    assert!(three_prime_window(11_000, 11_000).is_some());
    assert!(three_prime_window(13_700, 13_700).is_some());
    assert!(three_prime_window(16_000, 16_000).is_some());
    assert!(three_prime_window(16_384, 16_384).is_some());
    assert!(three_prime_window(30_000, 30_000).is_some());
    assert!(three_prime_window(32_000, 32_000).is_some());
    assert!(three_prime_window(32_768, 32_768).is_some());
    assert!(three_prime_window(56_000, 56_000).is_some());
    assert!(three_prime_window(64_000, 64_000).is_some());
    assert!(three_prime_window(65_536, 65_536).is_some());
    // Past a power-of-two length boundary the mixed length
    // 3 * 2^j takes over and keeps the fill at 2/3 — the window
    // stays in (the all-four-primes omega3 support is what makes
    // these mixed lengths available here).
    assert!(three_prime_window(32_800, 32_800).is_some());
    assert!(three_prime_window(65_600, 65_600).is_some());
    // Below the window floor, whatever the two-prime planner says.
    assert!(three_prime_window(10_700, 10_700).is_none());

    // The four-prime window: from its floor up, wherever the
    // 92-bit packing fills at least 5/8 of its length — the win
    // bands past the other pipelines' length doublings (validated
    // end to end in `crossover_fma_ntt_window`). The cost model
    // keeps it out of the co-admitted shapes where its length does
    // not halve.
    assert!(four_prime_window(16_000, 16_000).is_some()); // at the floor
    assert!(four_prime_window(32_000, 32_000).is_some());
    assert!(four_prime_window(36_000, 36_000).is_some());
    assert!(four_prime_window(40_000, 40_000).is_some());
    assert!(four_prime_window(45_000, 45_000).is_some());
    assert!(four_prime_window(47_000, 47_000).is_some());
    assert!(four_prime_window(49_200, 49_200).is_some()); // mixed L=98304, util 70%
                                                          // Past the 92-bit capacity (94090 words) the width falls back
                                                          // to whole 64-bit words and the window admits without the
                                                          // fill floor: the alternative is the Toom-4 ladder, hopeless
                                                          // at these sizes.
    assert!(four_prime_window(94_200, 94_200).is_some());
    assert!(four_prime_window(100_000, 100_000).is_some());
    assert!(four_prime_window(1_000_000, 1_000_000).is_some());
    assert!(four_prime_window(1_000, 1_000).is_none()); // below the floor
    assert!(four_prime_window(24_000, 11_000).is_none()); // in band
                                                          // The chunked shapes and the Toom-4x2 band never route to the
                                                          // balanced pipelines.
    assert!(three_prime_window(52_000, 13_000).is_none()); // 4:1, the chunked hole
    assert!(three_prime_window(24_000, 11_000).is_none()); // 2.18:1, in band
                                                           // Squares never take this window (its sqr table is not calibrated);
                                                           // the 13000^2 square passes the two-prime squaring window instead
                                                           // (its 7/10 floor is per-operation and admits what multiplication's
                                                           // 13/16 mixed floor declines).
    assert!(plan_three_prime(13_000, 13_000, Op::Sqr).is_some());
    assert!(candidate(13_000, 13_000, Op::Sqr).is_some());

    // Where several of those windows admit, the cost model
    // `k * (L/2) * log2(L) * (1.1 if L mixed)` picks the pipeline,
    // matching the same-binary crossover probes (Ryzen 5 7535U,
    // best of 6): the three-prime pipeline wins wherever a pure
    // length holds while the two-prime one doubles or goes mixed
    // (16384^2, 32768^2, 64000^2, 65536^2: -27%; 56000^2: -3%),
    // the four-prime pipeline wins wherever its 92-bit digits halve
    // the length the others cannot (16385^2, 32800^2, 65600^2:
    // -25%), and the second prime keeps the equally-filled
    // small shape 11000^2 against those two. (The eight-prime
    // pipeline is priced apart, on the whole pipeline, and takes
    // several of these shapes — `test_eight_prime_routing` pins
    // which; `balanced_candidate` is the pick without it.)
    assert!(matches!(
        balanced_candidate(11_000, 11_000, Op::Mul),
        Some(ref p) if p.packing.primes() == 2
    ));
    assert!(matches!(
        balanced_candidate(13_700, 13_700, Op::Mul),
        Some(ref p) if p.packing.primes() == 3
    ));
    assert!(matches!(
        balanced_candidate(16_000, 16_000, Op::Mul),
        Some(ref p) if p.packing.primes() == 3
    ));
    assert!(matches!(
        balanced_candidate(16_384, 16_384, Op::Mul),
        Some(ref p) if p.packing.primes() == 3
    ));
    assert!(matches!(
        balanced_candidate(30_000, 30_000, Op::Mul),
        Some(ref p) if p.packing.primes() == 3
    ));
    assert!(matches!(
        balanced_candidate(32_000, 32_000, Op::Mul),
        Some(ref p) if p.packing.primes() == 3
    ));
    assert!(matches!(
        balanced_candidate(32_768, 32_768, Op::Mul),
        Some(ref p) if p.packing.primes() == 3
    ));
    assert!(matches!(
        balanced_candidate(32_800, 32_800, Op::Mul),
        Some(ref p) if p.packing.primes() == 4
    ));
    assert!(matches!(
        balanced_candidate(56_000, 56_000, Op::Mul),
        Some(ref p) if p.packing.primes() == 3
    ));
    assert!(matches!(
        balanced_candidate(64_000, 64_000, Op::Mul),
        Some(ref p) if p.packing.primes() == 3
    ));
    assert!(matches!(
        balanced_candidate(65_536, 65_536, Op::Mul),
        Some(ref p) if p.packing.primes() == 3
    ));
    assert!(matches!(
        balanced_candidate(65_600, 65_600, Op::Mul),
        Some(ref p) if p.packing.primes() == 4
    ));
}

/// The eight-prime window, and the whole-pipeline cost rule that
/// lets it take a shape from the other pipelines, at the default
/// thresholds. Every routing case is a measured shape of
/// `crossover_fma_ntt_8x192_dispatch` (Ryzen 5 7535U, AVX2, native
/// codegen, end to end against the dispatch without the pipeline):
/// the routed ones won by the quoted margin, the declined ones
/// measured level.
#[test]
fn test_eight_prime_routing() {
    // Admission: multiplication only, not chunked, from the floor
    // up, with no fill floor of its own (`plan_len` never fills a
    // transform below 2/3, and the minimum-fill lengths measured
    // winning: 1537^2, 31% ahead of the ladder).
    let p = eight_prime_window(800, 800).unwrap();
    assert_eq!(
        (p.packing.primes(), p.packing.bits(), p.m, p.n, p.t, p.len),
        (8, 192, 267, 267, 533, 768)
    );
    assert!(eight_prime_window(799, 799).is_none()); // below the floor
    assert!(eight_prime_window(10_000, 1_000).is_none()); // 10:1, chunked
    assert!(plan_eight_prime(10_000, 1_000, Op::Mul).is_some());
    assert_eq!(eight_prime_window(1537, 1537).map(|p| (p.t, p.len)), Some((1025, 1536)));
    // The Toom-4x2 band is admitted, unlike from the three- and
    // four-prime windows, from a floor of its own (600 words: the
    // kernel those shapes otherwise get is the Toom-4x2 kernel —
    // 1200x600 and 1800x750 measured 26% and 43% faster). Outside
    // the band the general floor stands: a 600-word square is a tie
    // against the ladder, and 1500x600 at exactly 2.5:1 is out of the
    // band; 8000x3000 at 2.67:1 likewise.
    assert!(eight_prime_window(1200, 600).is_some());
    assert!(eight_prime_window(1200, 599).is_none()); // in band, below its floor
    assert!(eight_prime_window(599, 599).is_none());
    assert!(eight_prime_window(1500, 600).is_none());
    assert!(eight_prime_window(8000, 3000).is_some());
    // Facing the kernel the shape otherwise gets — the Toom-4
    // ladder, or the band's Toom-4x2 — no other window admits and
    // the window alone routes. 800^2: -9.5%; 6000^2 (69% mixed,
    // under the two-prime floor): -71%; 1600x800 (band): -39%;
    // 1200x600 (band, at its own floor): -26%.
    for (a, b) in [(800, 800), (6000, 6000), (1600, 800), (1200, 600)] {
        assert!(balanced_candidate(a, b, Op::Mul).is_none(), "({a}, {b})");
        assert!(
            matches!(candidate(a, b, Op::Mul), Some(FmaPlan::Balanced(ref p)) if p.packing.primes() == 8),
            "({a}, {b})"
        );
    }
    // Where the two-prime window does admit a band shape, the cost
    // model still picks this pipeline (3200x1600 measured 14%
    // faster than the two-prime plan).
    assert!(two_prime_window(3200, 1600, Op::Mul).is_some());
    assert!(matches!(
        candidate(3200, 1600, Op::Mul),
        Some(FmaPlan::Balanced(ref p)) if p.packing.primes() == 8
    ));
    // Against an admitted pipeline, the whole-pipeline time must
    // come out 5% below. Routed: the two-prime pipeline's shapes
    // (11000^2: -8%; 5000x4000: -26%) and the three-/four-prime
    // ones at their length doublings (12000^2: -15%, 18000^2:
    // -29%, 45000x30000: -18%, 32800^2: -21%).
    for (a, b) in [
        (11_000, 11_000),
        (5000, 4000),
        (12_000, 12_000),
        (18_000, 18_000),
        (45_000, 30_000),
        (32_800, 32_800),
    ] {
        let other = balanced_candidate(a, b, Op::Mul).unwrap();
        assert!(other.packing.primes() < 8, "({a}, {b}) is another pipeline's shape");
        assert!(
            matches!(candidate(a, b, Op::Mul), Some(FmaPlan::Balanced(ref p)) if p.packing.primes() == 8),
            "({a}, {b})"
        );
    }
    // Declined (level within 5%: the three-prime pipeline's full
    // power-of-two lengths): 13700^2, 16000^2, 24577^2, 56000^2,
    // 64000^2 keep their pipeline.
    for (a, b, k) in [
        (13_700, 13_700, 3),
        (16_000, 16_000, 3),
        (24_577, 24_577, 3),
        (56_000, 56_000, 3),
        (64_000, 64_000, 3),
    ] {
        assert!(eight_prime_window(a, b).is_some(), "({a}, {b}) is admitted");
        assert!(
            matches!(candidate(a, b, Op::Mul), Some(FmaPlan::Balanced(ref p)) if p.packing.primes() == k),
            "({a}, {b})"
        );
    }
    // Squares never take the pipeline.
    assert!(plan_eight_prime(8000, 8000, Op::Sqr).is_none());
    assert!(!matches!(
        candidate(6000, 6000, Op::Sqr),
        Some(FmaPlan::Balanced(ref p)) if p.packing.primes() == 8
    ));

    // Chunked shapes: the two plans score on the planner's one
    // scale and the eight-prime plan must come out 5% below.
    // Routed: 4000x1000 (-35% against the two-prime plan),
    // 48000x12000 (-35%), 30000x10000 (-20%); and from its own
    // floor up below the two-prime window's (2400x800: -46%).
    for (a, b) in [(4000, 1000), (48000, 12000), (30000, 10000), (2400, 800)] {
        assert!(
            matches!(candidate(a, b, Op::Mul), Some(FmaPlan::Chunked(ref p)) if p.packing == Packing::Eight192),
            "({a}, {b})"
        );
    }
    assert!(plan_chunked(2400, 800).is_some());
    // The same scale, where it comes out level or against: the
    // two-prime plan stays. 96000x32000 (one 96k-word chunk against
    // a six-chunk eight-prime plan) measured within 6%.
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
    // Below every window: the ladder keeps the shape.
    assert!(candidate(2000, 500, Op::Mul).is_none());
    assert!(candidate(799, 799, Op::Mul).is_none());
}

/// The full tier routes each shape to the engine its windows claim:
/// the FMA-NTT inside its measured windows, and nothing outside
/// them (the ladder keeps the rejected shapes — the engines are
/// substitutes, so there is no second transform engine to fall
/// back to).
#[test]
fn test_tier_routing() {
    // Measured FMA chunked win.
    assert!(
        matches!(
            tier_candidate(48000, 8000, Op::Mul),
            Some(TransformPlan::Fma(FmaPlan::Chunked(_)))
        ),
        "the chunked pipeline claims the shape"
    );
    // Measured FMA balanced win.
    assert!(
        matches!(
            tier_candidate(2800, 2800, Op::Mul),
            Some(TransformPlan::Fma(FmaPlan::Balanced(_)))
        ),
        "the balanced window claims the shape"
    );
    // 6000 words: 69% mixed utilization, under the two-prime
    // window's 13/16 mixed floor — the eight-prime window takes the
    // shape instead (71% faster than the ladder that kept it).
    assert!(matches!(
        tier_candidate(6000, 6000, Op::Mul),
        Some(TransformPlan::Fma(FmaPlan::Balanced(plan))) if plan.packing.primes() == 8
    ));
    // Squares route through the same two balanced arms: the FMA
    // engine inside its measured window (1400 words, 99%-full pure
    // len-4096 transform; 6000 words fills 73% of the mixed
    // len 24576 and the sqr crossover measured it ahead of its
    // ladder replacement).
    assert!(matches!(
        tier_candidate(1400, 1400, Op::Sqr),
        Some(TransformPlan::Fma(FmaPlan::Balanced(_)))
    ));
    assert!(matches!(
        tier_candidate(6000, 6000, Op::Sqr),
        Some(TransformPlan::Fma(FmaPlan::Balanced(_)))
    ));
    assert!(matches!(
        tier_candidate(2048, 2048, Op::Sqr),
        Some(TransformPlan::Fma(FmaPlan::Balanced(_)))
    ));
    // 1900 words: 90% mixed utilization, above the sqr threshold —
    // routes to the FMA engine now (the Toom ladder kept it at 67%
    // before mixed radix raised the utilization over the 7/10 floor).
    assert!(matches!(
        tier_candidate(1900, 1900, Op::Sqr),
        Some(TransformPlan::Fma(FmaPlan::Balanced(_)))
    ));
    // A product the two-prime window declines, from the three-prime
    // window's floor up: the engine's three-prime plan (the ladder
    // would take it without that window).
    assert!(matches!(
        tier_candidate(12_300, 12_300, Op::Mul),
        Some(TransformPlan::Fma(FmaPlan::Balanced(plan))) if plan.packing.primes() == 3
    ));
    // Below every window: the ladder keeps the shape. (3000x800,
    // at 800 words on the short side, is the eight-prime chunked
    // plan's from its floor up — below the two-prime window's own
    // floor; its neighbors 2400x800 and 2700x800 measured 46-55%
    // faster than the chunked Toom-4 tier.)
    assert!(tier_candidate(2000, 500, Op::Mul).is_none());
    assert!(matches!(
        tier_candidate(3000, 800, Op::Mul),
        Some(TransformPlan::Fma(FmaPlan::Chunked(ref p))) if p.packing == Packing::Eight192
    ));
    // 524288x262144: in the Toom-4x2 band past the kernel's edge and
    // admitted by no window — the three-prime pipeline fills in
    // (`test_band_fill_in`).
    assert!(matches!(
        tier_candidate(524_288, 262_144, Op::Mul),
        Some(TransformPlan::Fma(FmaPlan::Balanced(plan))) if plan.packing.primes() == 3
    ));
    assert!(tier_candidate(2, 2, Op::Mul).is_none());
    assert!(tier_candidate(2000, 500, Op::Sqr).is_none());
}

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
        assert!(eight_prime_window(a, b).is_none(), "({a}, {b})");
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
