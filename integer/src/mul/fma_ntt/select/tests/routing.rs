use super::super::*;

/// The eight-prime window, and the whole-pipeline cost rule that
/// lets it take a shape from the other pipelines, at the default
/// thresholds. Every routing case is a measured shape of
/// `crossover_fma_ntt_8x192_dispatch` (Ryzen 5 7535U, AVX2, native
/// codegen, end to end against the dispatch without the pipeline):
/// the routed ones won by the quoted margin, the declined ones
/// measured level.
#[test]
fn test_eight_prime_routing() {
    // Admission: both operations (squares take the window behind their
    // own floor), not chunked, from the floor up, with no fill floor of
    // its own (`plan_len` never fills a transform below 2/3, and the
    // minimum-fill lengths measured winning: 1537^2, 31% ahead of the
    // ladder).
    let p = eight_prime_window(800, 800, Op::Mul).unwrap();
    assert_eq!(
        (p.packing.primes(), p.packing.bits(), p.m, p.n, p.t, p.len),
        (8, 192, 267, 267, 533, 768)
    );
    assert!(eight_prime_window(799, 799, Op::Mul).is_none()); // below the floor
    assert!(eight_prime_window(10_000, 1_000, Op::Mul).is_none()); // 10:1, chunked
    assert!(plan_eight_prime(10_000, 1_000, Op::Mul).is_some());
    assert_eq!(
        eight_prime_window(1537, 1537, Op::Mul).map(|p| (p.t, p.len)),
        Some((1025, 1536))
    );
    // The Toom-4x2 band is admitted, unlike from the three- and
    // four-prime windows, from a floor of its own (600 words: the
    // kernel those shapes otherwise get is the Toom-4x2 kernel —
    // 1200x600 and 1800x750 measured 26% and 43% faster). Outside
    // the band the general floor stands: a 600-word square is a tie
    // against the ladder, and 1500x600 at exactly 2.5:1 is out of the
    // band; 8000x3000 at 2.67:1 likewise.
    assert!(eight_prime_window(1200, 600, Op::Mul).is_some());
    assert!(eight_prime_window(1200, 599, Op::Mul).is_none()); // in band, below its floor
    assert!(eight_prime_window(599, 599, Op::Mul).is_none());
    assert!(eight_prime_window(1500, 600, Op::Mul).is_none());
    assert!(eight_prime_window(8000, 3000, Op::Mul).is_some());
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
        assert!(eight_prime_window(a, b, Op::Mul).is_some(), "({a}, {b}) is admitted");
        assert!(
            matches!(candidate(a, b, Op::Mul), Some(FmaPlan::Balanced(ref p)) if p.packing.primes() == k),
            "({a}, {b})"
        );
    }
    // Squares take the multi-prime pipelines from their own floors
    // (`crossover_fma_ntt_sqr_pipelines`, same machine): 500^2 is the
    // floor itself (the three-prime square -23% against the Toom-3
    // ladder, the eight-prime -15%; the model ranks the three-prime
    // pipeline first and keeps it), 2827^2 sits in an issue-#199 band
    // the two-prime squaring window declines (the eight-prime margin
    // takes it from the three-prime plan: -12%), and 499^2 stays below
    // every squaring floor.
    assert!(plan_eight_prime(8000, 8000, Op::Sqr).is_some());
    // At the floor the three-prime window is the only balanced
    // candidate and keeps the shape.
    assert!(matches!(
        balanced_candidate(500, 500, Op::Sqr),
        Some(ref p) if p.packing.primes() == 3
    ));
    assert!(matches!(
        candidate(500, 500, Op::Sqr),
        Some(FmaPlan::Balanced(ref p)) if p.packing.primes() == 3
    ));
    assert!(matches!(
        candidate(2827, 2827, Op::Sqr),
        Some(FmaPlan::Balanced(ref p)) if p.packing.primes() == 8
    ));
    assert!(candidate(499, 499, Op::Sqr).is_none());
    // The bands of issue #199: the two-prime squaring window declines
    // each shape (under its threshold at 1024, under its 7/10 floor at
    // 2827/5590/5700 and 11008/11243 — 67-70% of the len 12288/24576
    // and the pure len 49152) and the tier claims it through a
    // multi-prime square pipeline instead.
    for &n in &[1024usize, 2827, 5590, 5700, 11_008, 11_243] {
        assert!(
            two_prime_window(n, n, Op::Sqr).is_none(),
            "two-prime sqr window claims {n} words"
        );
        assert!(candidate(n, n, Op::Sqr).is_some(), "no square pipeline at {n} words");
    }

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
