use super::*;
use crate::memory::MemoryAllocation;
use alloc::vec;

#[test]
fn test_plan_reference_shapes_and_rejections() {
    let p = plan(2, 2, Op::Mul).unwrap();
    assert_eq!((p.packing.bits(), p.m, p.n, p.t, p.len), (45, 3, 3, 5, 6));
    let p = plan(1024, 1024, Op::Mul).unwrap();
    assert_eq!((p.packing.bits(), p.m, p.n, p.t, p.len), (44, 1490, 1490, 2979, 3072));
    let p = plan(2800, 2800, Op::Mul).unwrap();
    assert_eq!((p.packing.bits(), p.m, p.n, p.t, p.len), (44, 4073, 4073, 8145, 8192));
    let ps = plan(1024, 1024, Op::Sqr).unwrap();
    assert_eq!((ps.packing.bits(), ps.m, ps.n, ps.t, ps.len), (44, 1490, 1490, 2979, 3072));
    let p = plan(300, 120, Op::Mul).unwrap();
    assert_eq!(p.m, (300 * 64 + 44) / 45);
    assert_eq!(p.n, (120 * 64 + 44) / 45);
    assert_eq!(p.t, p.m + p.n - 1);

    assert!(plan(0, 5, Op::Mul).is_none());
    assert!(plan(5, 0, Op::Mul).is_none());
    assert!(plan(2_000_000_000, 2_000_000_000, Op::Mul).is_none());
}

#[test]
fn test_chunked_plan_shapes() {
    let p = plan_chunked(600, 100).unwrap();
    assert_eq!(
        (p.packing.bits(), p.m, p.n, p.t, p.len, p.chunk_words),
        (45, 242, 143, 384, 384, 170)
    );
    let p2 = plan_chunked(10_000, 100).unwrap();
    assert_eq!(p2.chunk_words, p.chunk_words);
    assert_eq!(p2.len, p.len);
    assert!(plan_chunked(201, 100).is_some());
    assert!(plan_chunked(0, 100).is_none());
    assert!(plan_chunked(100, 0).is_none());
}

#[test]
fn test_whole_word_fallback_envelope() {
    let n = 1usize << 31;
    let plan = plan_four_prime(n, n, Op::Mul).unwrap();
    assert_eq!((plan.packing.primes(), plan.packing.bits()), (4, 64));
    assert!(
        memory_requirement_plan(&plan, 2 * n).size() <= memory_requirement_envelope(2 * n).size()
    );
}

#[test]
fn test_exact_budget_allocation_fixed() {
    let plan = plan(8, 8, Op::Mul).unwrap();
    let layout = memory_requirement(8, 8, Op::Mul).unwrap();
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let a = [1 as Word; 8];
    let mut c = vec![0 as Word; 16];
    assert_eq!(add_signed_product(&mut c, Sign::Positive, &a, &a, &plan, &mut memory), 0);
}
