//! Memory usage of the integer GCD family: `gcd`, `gcd_ext` and the
//! bound-stopping `partial_euclid`, from operands that fit in a double word up
//! to sizes where the recursive half reduction runs.
//!
//! This test installs a global allocator, so it lives in its own test binary.

mod helpers;

use dashu_int::ops::{ExtendedGcd, Gcd, PartialEuclid};

use dashu_int::{UBig, Word};
use helpers::pattern_number;
use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicUsize, Ordering::SeqCst};

struct Tracker;
static COUNT: AtomicUsize = AtomicUsize::new(0);
static LIVE: AtomicUsize = AtomicUsize::new(0);
static PEAK: AtomicUsize = AtomicUsize::new(0);

// The live byte count is tracked continuously (resetting it would underflow
// as soon as memory obtained before the measurement is released inside it);
// a measurement records the peak relative to the live count at its start.
unsafe impl GlobalAlloc for Tracker {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        COUNT.fetch_add(1, SeqCst);
        PEAK.fetch_max(LIVE.fetch_add(layout.size(), SeqCst) + layout.size(), SeqCst);
        System.alloc(layout)
    }
    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        LIVE.fetch_sub(layout.size(), SeqCst);
        System.dealloc(ptr, layout)
    }
    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        COUNT.fetch_add(1, SeqCst);
        let live = LIVE.fetch_add(new_size, SeqCst) + new_size;
        LIVE.fetch_sub(layout.size(), SeqCst);
        PEAK.fetch_max(live, SeqCst);
        System.realloc(ptr, layout, new_size)
    }
}

#[global_allocator]
static GLOBAL: Tracker = Tracker;

fn measure<T>(mut f: impl FnMut() -> T) -> (T, usize, usize) {
    COUNT.store(0, SeqCst);
    let live = LIVE.load(SeqCst);
    PEAK.store(live, SeqCst);
    let out = f();
    (out, COUNT.load(SeqCst), PEAK.load(SeqCst) - live)
}

/// The allocation count and the peak of `f` over `reps` calls.
///
/// Shared-tenant CI runners occasionally land a stray allocation from the
/// harness or the runtime between the counter reset and the read. External
/// allocations can only inflate both measurements, so the minimum over
/// repetitions is the faithful one: any real growth in the implementation's
/// own allocations still fails the comparison.
fn min_measure<T>(mut f: impl FnMut() -> T, reps: usize) -> (usize, usize) {
    let (_, mut count, mut peak) = measure(&mut f);
    for _ in 1..reps {
        let (_, c, p) = measure(&mut f);
        count = count.min(c);
        peak = peak.min(p);
    }
    (count, peak)
}

/// An ordered pair `(a, b)` of `words` words each.
fn operands(words: usize) -> (UBig, UBig) {
    let (a, b) = (pattern_number(words, 0x1234_5678), pattern_number(words, 0x9abc_def0));
    if a > b {
        (a, b)
    } else {
        (b, a)
    }
}

// A single test in this binary so that no other thread allocates concurrently.
#[test]
fn test_gcd_family_allocations() {
    // Operands that fit in a double word take the primitive paths, which
    // never touch the heap.
    let bits = Word::BITS as usize;
    let single = (UBig::ONE << (bits - 1)) | UBig::ONE;
    let base = (UBig::ONE << (2 * bits - 1)) | UBig::ONE;
    for (a, b) in [
        (&single, ubig!(1)),
        (&base, (UBig::ONE << bits) + ubig!(0x3b9a)),
        (&base, single.clone()),
        (&(&base + ubig!(2)), &base - ubig!(2)),
    ] {
        let (g, n, peak) = measure(|| a.gcd(&b));
        assert_eq!((n, peak), (0, 0), "gcd allocated for {a:?} and {b:?}: {g:?}");
        let (ext, n, peak) = measure(|| a.gcd_ext(&b));
        assert_eq!((n, peak), (0, 0), "gcd_ext allocated for {a:?} and {b:?}: {ext:?}");
        let bound = &b >> (bits / 2);
        let (pair, n, peak) = measure(|| a.partial_euclid(&b, &bound));
        assert_eq!((n, peak), (0, 0), "partial_euclid allocated for {a:?} and {b:?}: {pair:?}");
    }

    // Multi-word operands: the family allocates its result buffers and one
    // scratch block, whatever the size. At the default thresholds the
    // recursion enters at 8,192 words (512k bits), too slow for this debug
    // suite on every driver, so `mid`, `large` and `huge` (up to 2,500 words)
    // all stay on the Lehmer rounds here; the block still has to hold the
    // budget of every division the loop can meet, so the counts do not grow
    // with the size.
    let unit = 100usize;
    let (mid_a, mid_b) = operands(unit);
    let (large_a, large_b) = operands(10 * unit);
    let (huge_a, huge_b) = operands(25 * unit);

    let mut counts = Vec::new();
    for (a, b) in [(&mid_a, &mid_b), (&large_a, &large_b), (&huge_a, &huge_b)] {
        let words = a.as_words().len();
        let (n_gcd, _) = min_measure(|| a.gcd(b), 3);
        let (n_ext, _) = min_measure(|| a.gcd_ext(b), 3);
        let bound = a >> (Word::BITS as usize * words / 2);
        let (n_partial, _) = min_measure(|| a.partial_euclid(b, &bound), 3);
        counts.push((n_gcd, n_ext, n_partial));
    }
    let base = counts[0];
    for (label, (gcd, ext, partial)) in [("large", counts[1]), ("huge", counts[2])] {
        assert!(
            gcd <= base.0 && ext <= base.1 && partial <= base.2,
            "{label} operands allocated more than small ones: {gcd}/{ext}/{partial} vs {base:?}"
        );
    }

    // The working space is proportional to the operands: on `huge`, the peak
    // stays within a generous multiple of the two operands and the result
    // buffers of the extended gcd.
    let bytes_per_word = core::mem::size_of::<Word>();
    let words = huge_a.as_words().len();
    let operand_bytes = 2 * words * bytes_per_word;
    let bound = &huge_a >> (Word::BITS as usize * words / 2);
    let (_, peak_gcd) = min_measure(|| (&huge_a).gcd(&huge_b), 3);
    let (_, peak_partial) = min_measure(|| (&huge_a).partial_euclid(&huge_b, &bound), 3);
    let (_, peak_ext) = min_measure(|| (&huge_a).gcd_ext(&huge_b), 3);
    // two operand clones plus one scratch block
    assert!(
        peak_gcd <= 64 * operand_bytes,
        "gcd peaked at {peak_gcd} bytes for {words} words"
    );
    assert!(
        peak_partial <= 64 * operand_bytes,
        "partial_euclid peaked at {peak_partial} bytes for {words} words"
    );
    // the extended gcd also keeps the two coefficient buffers and the post
    // processing space
    assert!(
        peak_ext <= 128 * operand_bytes,
        "gcd_ext peaked at {peak_ext} bytes for {words} words"
    );

    // A highly unbalanced pair never reaches the recursion: the smaller
    // operand only shrinks, and the recursion needs it above the low half of
    // the larger one. Such a pair must not reserve the scratch of the
    // recursion either: the peak of a 16,384-word operand by a 3-word one is
    // the two operands (and, for the extended gcd, the coefficient envelope
    // it reserves whatever the balance), not the megabytes the recursion
    // would ask for.
    let (wide_a, wide_b) = (operands(16_384).0, pattern_number(3, 0x0f1e_2d3c));
    let words = wide_a.as_words().len();
    let operand_bytes = (words + 3) * bytes_per_word;
    let bound = &wide_a >> (Word::BITS as usize * words / 2);
    let (n_gcd, peak_gcd) = min_measure(|| (&wide_a).gcd(&wide_b), 3);
    let (n_partial, peak_partial) = min_measure(|| (&wide_a).partial_euclid(&wide_b, &bound), 3);
    let (n_ext, peak_ext) = min_measure(|| (&wide_a).gcd_ext(&wide_b), 3);
    assert!(n_gcd <= base.0 && n_partial <= base.2 && n_ext <= base.1);
    assert!(
        peak_gcd <= 4 * operand_bytes,
        "gcd peaked at {peak_gcd} bytes for {words} words by 3"
    );
    assert!(
        peak_partial <= 4 * operand_bytes,
        "partial_euclid peaked at {peak_partial} bytes for {words} words by 3"
    );
    assert!(
        peak_ext <= 32 * operand_bytes,
        "gcd_ext peaked at {peak_ext} bytes for {words} words by 3"
    );

    // With the recursion entered on `huge` (the entry size lowered through the
    // `tuning` feature), its working space still comes from the one scratch
    // block: on the same operands it allocates no more often than the Lehmer
    // rounds, and its peak stays within a multiple of the operands. The
    // baseline is taken with the variable set too, because the `tuning` build
    // reads it (and allocates for its value) on every call.
    #[cfg(feature = "tuning")]
    {
        let huge_words = huge_a.as_words().len();
        let operand_bytes = 2 * huge_words * bytes_per_word;
        let huge_bound = &huge_a >> (Word::BITS as usize * huge_words / 2);
        let run = || {
            let gcd = min_measure(|| (&huge_a).gcd(&huge_b), 3);
            let ext = min_measure(|| (&huge_a).gcd_ext(&huge_b), 3);
            let partial = min_measure(|| (&huge_a).partial_euclid(&huge_b, &huge_bound), 3);
            (gcd, ext, partial)
        };
        std::env::set_var("DASHU_THRESHOLD_HALF_GCD_ENTRY", usize::MAX.to_string());
        let lehmer = run();
        std::env::set_var("DASHU_THRESHOLD_HALF_GCD_ENTRY", "512");
        let recursion = run();
        std::env::remove_var("DASHU_THRESHOLD_HALF_GCD_ENTRY");
        for (op, (lehmer, recursion)) in [
            ("gcd", (lehmer.0, recursion.0)),
            ("gcd_ext", (lehmer.1, recursion.1)),
            ("partial_euclid", (lehmer.2, recursion.2)),
        ] {
            assert!(
                recursion.0 <= lehmer.0,
                "{op} allocated {} times under the recursion vs {} on the Lehmer rounds",
                recursion.0,
                lehmer.0
            );
        }
        // the scratch of the recursion is about thirteen times the operands
        // at this size
        assert!(
            recursion.0 .1 <= 32 * operand_bytes,
            "gcd peaked at {} bytes for {huge_words} words under the recursion",
            recursion.0 .1
        );
        assert!(
            recursion.2 .1 <= 32 * operand_bytes,
            "partial_euclid peaked at {} bytes for {huge_words} words under the recursion",
            recursion.2 .1
        );
        assert!(
            recursion.1 .1 <= 32 * operand_bytes,
            "gcd_ext peaked at {} bytes for {huge_words} words under the recursion",
            recursion.1 .1
        );
    }
}
