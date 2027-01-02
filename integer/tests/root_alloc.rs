//! Memory usage of `UBig::nth_root`.
//!
//! This test installs a global allocator, so it lives in its own test binary.

use dashu_base::{CubicRoot, CubicRootRem, NthRoot, NthRootRem};
use dashu_int::{UBig, Word};
use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicUsize, Ordering::SeqCst};

/// An allocator counting the allocations made.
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

/// The calls of every measurement: enough for the minimum to see past a stray
/// allocation, few enough to keep the sweep over the inline numbers short.
const REPS: usize = 3;

fn allocations<T>(mut f: impl FnMut() -> T) -> (T, usize) {
    COUNT.store(0, SeqCst);
    let out = f();
    (out, COUNT.load(SeqCst))
}

/// The minimum allocation count of `f` over `REPS` calls.
///
/// Shared-tenant CI runners occasionally land a stray allocation from the
/// harness or the runtime between the counter reset and the read (observed
/// as a false +4 on a shared runner). External allocations can only inflate
/// the count, so the minimum over repetitions is the faithful measurement:
/// an allocation of the implementation itself repeats in every call and
/// still fails the check of exact zero.
fn min_allocations<T>(mut f: impl FnMut() -> T) -> (T, usize) {
    let (first, mut min) = allocations(&mut f);
    for _ in 1..REPS {
        let (_, n) = allocations(&mut f);
        min = min.min(n);
    }
    (first, min)
}

/// Take the nth root of an inline number, checking that it is tight and that
/// nothing is allocated for it.
fn check_root_alloc(x: &UBig, n: usize) {
    let (root, count) = min_allocations(|| NthRoot::nth_root(x, n));
    assert!(root.pow(n) <= *x, "root too large: n = {n}, x = {x:?}");
    assert!((&root + UBig::ONE).pow(n) > *x, "root too small: n = {n}, x = {x:?}");
    assert_eq!(count, 0, "allocations for n = {n}, x = {x:?}");
}

/// Like `check_root_alloc`, for `nth_root_rem`: the root and remainder of an
/// inline number must both be computed without allocating.
fn check_root_rem_alloc(x: &UBig, n: usize) {
    let ((root, rem), count) = min_allocations(|| NthRootRem::nth_root_rem(x, n));
    assert_eq!(&root.pow(n) + &rem, *x, "remainder mismatch: n = {n}, x = {x:?}");
    assert!(rem < (&root + UBig::ONE).pow(n) - root.pow(n));
    assert_eq!(count, 0, "allocations for nth_root_rem({n}) of {x:?}");
}

/// The exactness-only variant must not allocate for inline numbers either.
fn check_root_exact_alloc(x: &UBig, n: usize) {
    let ((root, exact), count) = min_allocations(|| x.nth_root(n));
    assert_eq!(root.pow(n) == *x, exact);
    assert_eq!(count, 0, "allocations for nth_root({n}) of {x:?}");
}

// a single test in this binary, so that no other thread allocates concurrently
#[test]
fn test_nth_root_of_inline_number_does_not_allocate() {
    // A number that fits in a double word has its root taken on machine words: by the
    // shortcuts, bit by bit, or by Newton's iteration, none of which allocates.
    let word_bits = Word::BITS as usize;

    let mut numbers: Vec<UBig> = (0usize..=1 << 10).map(UBig::from).collect();
    // at word edges and at the top of the double word
    for bits in [
        1,
        2,
        13,
        word_bits - 1,
        word_bits,
        word_bits + 1,
        2 * word_bits - 2,
        2 * word_bits - 1,
    ] {
        let top = UBig::ONE << bits;
        numbers.push(&top - &UBig::ONE);
        numbers.push(top.clone());
        numbers.push(&top + &UBig::ONE);
    }
    // exact powers and their neighbours
    for base in [2u8, 3, 5, 10] {
        for n in 3..=19 {
            let power = UBig::from(base).pow(n);
            if power.bit_len() < 2 * word_bits {
                numbers.push(&power - &UBig::ONE);
                numbers.push(power.clone());
                numbers.push(&power + &UBig::ONE);
            }
        }
    }

    for x in &numbers {
        let (root, count) = min_allocations(|| x.cbrt());
        assert_eq!(count, 0, "allocations for cbrt of {x:?}");
        let ((r, rem), count) = min_allocations(|| x.cbrt_rem());
        assert_eq!(count, 0, "allocations for cbrt_rem of {x:?}");
        assert_eq!(root, r);
        assert_eq!(r.cubic() + rem, *x);
    }

    for n in (1..=24).chain([32, 63, 64, 101, 210, 211, 1009]) {
        for x in &numbers {
            check_root_alloc(x, n);
            check_root_rem_alloc(x, n);
            check_root_exact_alloc(x, n);
        }
    }
    // an odd root of a negative number takes the same path
    for n in [3usize, 5, 7, 11, 13, 101] {
        for x in &numbers {
            let negative = -x;
            let (root, count) = min_allocations(|| NthRoot::nth_root(&negative, n));
            assert_eq!(count, 0, "allocations for n = {n}, x = {negative:?}");
            assert_eq!(root, -NthRoot::nth_root(x, n));
        }
    }
}
