//! Memory usage of `MontgomeryRepr::lucas_uv`.
//!
//! This test installs a global allocator, so it lives in its own test binary.

use dashu_int::{monty::MontgomeryRepr, UBig, Word};
use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicUsize, Ordering::SeqCst};

struct Counter;
static COUNT: AtomicUsize = AtomicUsize::new(0);

unsafe impl GlobalAlloc for Counter {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        COUNT.fetch_add(1, SeqCst);
        System.alloc(layout)
    }
    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        System.dealloc(ptr, layout)
    }
    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        COUNT.fetch_add(1, SeqCst);
        System.realloc(ptr, layout, new_size)
    }
}

#[global_allocator]
static GLOBAL: Counter = Counter;

fn allocations<T>(mut f: impl FnMut() -> T) -> (T, usize) {
    COUNT.store(0, SeqCst);
    let out = f();
    (out, COUNT.load(SeqCst))
}

/// The minimum allocation count of `f` over `reps` calls.
///
/// Shared-tenant CI runners occasionally land a stray allocation from the
/// harness or the runtime between the counter reset and the read (observed
/// once as a false +4 on a shared runner). External allocations can only
/// inflate the count, so the minimum over repetitions is the faithful
/// measurement: any real growth in the implementation's own allocations
/// still fails the comparison.
fn min_allocations<T>(mut f: impl FnMut() -> T, reps: usize) -> (T, usize) {
    let (first, mut min) = allocations(&mut f);
    for _ in 1..reps {
        let (_, n) = allocations(&mut f);
        min = min.min(n);
    }
    (first, min)
}

// A single test in this binary so that no other thread allocates concurrently.
#[test]
fn test_lucas_uv_allocations_do_not_grow_with_index() {
    let word_bits = Word::BITS as usize;
    let small_k = UBig::from(100u8);
    // Dense index with many 0- and 1-bits to exercise every branch of the loop.
    let huge_k = (UBig::ONE << (8 * word_bits)) - UBig::from(0x1234_5679u32);

    // Single-word and double-word rings perform zero heap allocations on both routes.
    let single_coprime = MontgomeryRepr::new(UBig::from(101u8));
    let single_div5 = MontgomeryRepr::new(UBig::from(105u8));
    let double_base = (UBig::ONE << (2 * word_bits - 1)) | UBig::ONE;
    let double_coprime = MontgomeryRepr::new(if &double_base % 5u8 == 0 {
        &double_base + UBig::from(2u8)
    } else {
        double_base.clone()
    });
    let double_div5 =
        MontgomeryRepr::new(((UBig::ONE << (2 * word_bits - 3)) | UBig::ONE) * UBig::from(5u8));

    for ring in [&single_coprime, &single_div5, &double_coprime, &double_div5] {
        for &(p, q) in &[(1, -1), (1, 2), (1, -6), (7, -11)] {
            for k in [&UBig::ZERO, &UBig::ONE, &small_k, &huge_k] {
                let (_, n) = min_allocations(|| ring.lucas_uv(p, q, k), 3);
                assert_eq!(
                    n, 0,
                    "primitive ring allocated {n} times for p = {p}, q = {q}, k = {k:?}"
                );
            }
        }
    }

    // Multi-word ring: three returned Montgomery values plus one scratch buffer.
    // Allow a 2x envelope for allocator/Vec growth; the logical unit count is
    // independent of Word::BITS and of the index k.
    let logical_allocations = 3 + 1;
    let large_coprime = MontgomeryRepr::new((UBig::ONE << (10 * word_bits)) + UBig::from(21u8));
    let large_div5 = MontgomeryRepr::new(((UBig::ONE << (10 * word_bits)) | UBig::ONE) * 5u8);

    for ring in [&large_coprime, &large_div5] {
        for &(p, q) in &[(1, -1), (1, 2), (1, -6), (7, -11)] {
            for k in [&UBig::ZERO, &UBig::ONE] {
                let (_, n) = min_allocations(|| ring.lucas_uv(p, q, k), 3);
                assert!(
                    n <= 2 * logical_allocations,
                    "unexpected allocation count {n} for p = {p}, q = {q}, k = {k:?}"
                );
            }
            let (_, n_small) = min_allocations(|| ring.lucas_uv(p, q, &small_k), 3);
            let (_, n_huge) = min_allocations(|| ring.lucas_uv(p, q, &huge_k), 3);
            assert_eq!(
                n_huge, n_small,
                "allocations grew with index for p = {p}, q = {q}: small={n_small}, huge={n_huge}"
            );
            assert!(
                n_small <= 2 * logical_allocations,
                "unexpected allocation count {n_small} for p = {p}, q = {q}"
            );
        }
    }
}
