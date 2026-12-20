use super::*;

#[test]
fn test_envelope_covers_exact_budget() {
    // The envelope must dominate the exact budget of every shape within
    // its cap (dispatch may route any of them to this backend).
    for &cap in &[2usize, 3, 8, 64, 1000, 4096] {
        let envelope = memory_requirement_envelope(cap);
        for &la in &[1usize, 2, cap / 2, cap] {
            let lb = cap - la;
            if lb == 0 {
                continue;
            }
            if let Some(exact) = memory_requirement(la, lb, Op::Mul) {
                assert!(
                    exact.size() <= envelope.size(),
                    "exact {exact:?} > envelope {envelope:?} at cap {cap}"
                );
            }
        }
    }
}

#[test]
fn test_chunked_envelope_covers_exact_budget() {
    // The chunked envelope must dominate the exact budget of every
    // shape within its caps — division and GCD recursions route through
    // envelopes without knowing the operand lengths. The sweep covers
    // every candidate class the planner can pick (capacity chunks with
    // large tails, aligned no-tail chunkings, near-boundary shapes).
    for &(lb, la) in &[
        (100usize, 300),
        (100, 600),
        (100, 1_001),
        (100, 5_000),
        (200, 2_000),
        (333, 3_999),
        (1_000, 3_000),
        (1_000, 4_000),
        (8_000, 48_000),
        (8_000, 80_000),
    ] {
        let plan = plan_chunked(la, lb).expect("chunked plan feasible");
        let exact = memory_requirement_chunked_plan(&plan, la, lb);
        let env = memory_requirement_chunked_envelope(lb);
        assert!(
            exact.size() <= env.size(),
            "exact {exact:?} > chunked envelope {env:?} at {la}x{lb} (chunk {})",
            plan.chunk_words
        );
    }
}

/// The two envelopes must dominate the eight-prime plans' exact budgets
/// as they do the two-prime ones: a routed shape is budgeted through
/// `candidate` at the top level, but division and GCD recursions reach
/// the same shapes through envelopes. Fixed shapes around the short
/// side's length cliffs, where the eight-prime plan's chunk capacity
/// (`3 * len` words) exceeds the two-prime bound the envelope was
/// originally sized for.
#[test]
fn test_eight_prime_envelope_covers_exact_budget() {
    for &lb in &[
        1usize, 2, 3, 5, 7, 13, 50, 100, 266, 267, 300, 410, 411, 512, 683, 684, 800, 1_000, 1_365,
        1_366, 2_000, 4_096, 5_000, 8_192, 10_000, 16_384, 20_000,
    ] {
        for &la in &[lb, lb + 1, 2 * lb, 3 * lb - 1] {
            if let Some(plan) = plan_eight_prime(la, lb, Op::Mul) {
                let exact = memory_requirement_plan(&plan, la + lb);
                let env = memory_requirement_envelope(la + lb);
                assert!(
                    exact.size() <= env.size(),
                    "balanced: exact {exact:?} > envelope {env:?} at {la}x{lb} (L {})",
                    plan.len
                );
            }
        }
        for &la in &[
            3 * lb,
            3 * lb + 1,
            4 * lb,
            5 * lb,
            6 * lb + 7,
            7 * lb,
            9 * lb + 3,
            12 * lb,
            17 * lb + 1,
            25 * lb,
            40 * lb + 13,
        ] {
            if let Some(plan) = plan_chunked_8(la, lb) {
                let exact = memory_requirement_chunked_plan(&plan, la, lb);
                let env = memory_requirement_chunked_envelope(lb);
                assert!(
                    exact.size() <= env.size(),
                    "chunked: exact {exact:?} > envelope {env:?} at {la}x{lb} (W {}, L {})",
                    plan.chunk_words,
                    plan.len
                );
            }
        }
    }
    // The sweep reached both planners' whole-divisor plans and the
    // eight-prime plans at the tiny caps the tuning feature can route.
    assert!(plan_chunked_8(120, 40).is_some());
    assert!(plan_chunked_8(3 * 410, 410).is_some());
    assert!(plan_eight_prime(2, 1, Op::Mul).is_some());
}
