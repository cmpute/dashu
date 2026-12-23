use super::super::*;
use crate::mul::transform::{candidate as tier_candidate, TransformPlan};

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
    // Squares route through the same balanced arms, plus the multi-prime
    // windows from their square floors (issue #199): the FMA engine
    // inside its measured window (1400 words, 99%-full pure len-4096
    // two-prime transform — the cost model may still re-rank the shape
    // onto a multi-prime pipeline), and 6000/2048/1900 the two-prime
    // squaring window admits directly.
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
