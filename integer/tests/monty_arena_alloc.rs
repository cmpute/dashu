//! Memory usage of the Montgomery arena.
//!
//! This test installs a global allocator, so it lives in its own test binary.

use dashu_int::{
    monty::{MontgomeryArena, MontgomeryRepr},
    UBig, Word,
};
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

/// Run `f` and report the number of allocations it made.
fn allocations<T>(f: impl FnOnce() -> T) -> (T, usize) {
    COUNT.store(0, SeqCst);
    let out = f();
    (out, COUNT.load(SeqCst))
}

/// Count the allocations of `f`, which updates the values through the arena.
fn operation_allocations(f: impl FnOnce()) -> usize {
    allocations(f).1
}

// a single test in this binary, so that no other thread allocates concurrently
#[test]
fn test_arena_operations_do_not_allocate() {
    let word_bits = Word::BITS as usize;
    // A single-word ring, a double-word ring and a multi-word ring. Only the last one keeps
    // its values and its scratch space on the heap.
    for (m, heap) in [
        (UBig::from(101u8), 0),
        ((&UBig::ONE << (2 * word_bits - 1)) + UBig::ONE, 0),
        ((&UBig::ONE << (10 * word_bits)) + UBig::ONE, 1),
    ] {
        let ring = MontgomeryRepr::new(m.clone());

        // The arena reserves the scratch space once, and a value owns its storage.
        let (mut arena, n) = allocations(|| ring.arena());
        assert_eq!(n, heap, "arena");
        let (_, n) = allocations(|| arena.new_value());
        assert_eq!(n, heap, "new_value");

        // Every operation writes into its destination: nothing is allocated whatever the
        // operation, and running the whole cycle repeatedly doesn't change that.
        let (a, b, c) = (arena.value(7u8), arena.value(11u8), arena.value(13u8));
        let (mut x, mut y) = (arena.value(12345u32), arena.new_value());
        let mut cycle = |arena: &mut MontgomeryArena<'_>| {
            for _ in 0..3 {
                arena.sqr_into(&mut x, &a);
                arena.sqr_in_place(&mut x);
                arena.mul_into(&mut x, &a, &b);
                arena.mul_in_place(&mut x, &b);
                arena.mul_sub_into(&mut x, &a, &b, &c);
                arena.mul_sub_in_place(&mut x, &b, &c);
                arena.sqr_sub_in_place(&mut x, &c);
                arena.sqr_sub_dbl_into(&mut x, &a, &c);
                arena.sqr_sub_dbl_in_place(&mut x, &c);
                arena.add_into(&mut x, &a, &b);
                arena.add_in_place(&mut x, &b);
                arena.sub_into(&mut x, &a, &b);
                arena.sub_in_place(&mut x, &b);
                arena.neg_in_place(&mut x);
                arena.dbl_in_place(&mut x);
                x.clone_from(&a);
                let _ = x.is_zero();
                let _ = x == a;
            }
        };
        let three_cycles = operation_allocations(|| cycle(&mut arena));
        assert_eq!(three_cycles, 0, "operations");

        // A value of the ring enters without allocation: the storage of the destination is
        // reused, whichever side of the API the value comes from.
        let montgomery = ring.reduce(&m - UBig::ONE);
        let n = operation_allocations(|| arena.set(&mut y, montgomery.clone()));
        let (_, clone) = allocations(|| montgomery.clone());
        assert_eq!(n, clone, "set from a value of the ring");

        // Copying a value allocates its storage, once; copying into an existing one does not.
        let (_, n) = allocations(|| x.clone());
        assert_eq!(n, heap, "clone");
        let (_, n) = allocations(|| x.to_montgomery());
        assert_eq!(n, heap, "to_montgomery");
        let n = operation_allocations(|| y.clone_from(&x));
        assert_eq!(n, 0, "clone_from");

        // The Lucas sequences allocate for the values they create and not per step: the
        // count does not depend on the index, on either route of the discriminant.
        let (small, huge) = (UBig::from(100u8), UBig::from(1u8) << (8 * word_bits));
        let (_, n) = allocations(|| arena.lucas_uv(1, -1, &small));
        assert_eq!(
            allocations(|| arena.lucas_uv(1, -1, &huge)).1,
            n,
            "V-chain: allocations grow with the index"
        );

        // D = 25 shares the factor 5 with this modulus, so the `(U, V)` ladder runs instead.
        let composite = MontgomeryRepr::new((&UBig::ONE << (10 * word_bits)) * 5u8 + 5u8);
        let mut arena = composite.arena();
        let (_, n) = allocations(|| arena.lucas_uv(1, -6, &small));
        assert_eq!(
            allocations(|| arena.lucas_uv(1, -6, &huge)).1,
            n,
            "ladder: allocations grow with the index"
        );
    }
}
