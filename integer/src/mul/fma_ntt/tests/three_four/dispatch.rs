use super::super::common::*;
use super::super::*;
use super::runtime::run_mul_3p;
use alloc::vec;

#[test]
fn test_three_prime_matches_default_dispatch() {
    // Shapes past the two-prime capacity (short side over ~10.7K words):
    // the forced three-prime path must agree bitwise with whatever the
    // default dispatch runs there. Balanced and chunked-band shapes
    // both covered.
    let shapes: &[(usize, usize)] = &[
        (12_000, 12_000),
        (13_001, 13_001), // t = 26001, len 32768
        (16_384, 16_384), // t = 32767, len 32768 (full transform)
        (16_385, 16_385), // t = 32769, len 65536
        (49_152, 16_384), // 3:1 band past 2-prime reach (a >= b)
        (37_500, 12_500), // 3:1, chunked on the default side
    ];
    for (i, &(la, lb)) in shapes.iter().enumerate() {
        debug_assert!(la >= lb);
        let a = pattern_words(la, 0xfeed_beef_face_c0dfu64.wrapping_add(i as u64 * 2));
        let b = pattern_words(lb, 0xface_c0de_feed_beefu64.wrapping_add(i as u64 * 2));
        let got = run_mul_3p(&a, &b);
        let mut alloc = MemoryAllocation::new(crate::mul::memory_chain_budget(la, lb));
        let mut mem = alloc.memory();
        let mut expected = vec![0 as Word; la + lb];
        let carry = crate::mul::add_signed_mul(&mut expected, Sign::Positive, &a, &b, &mut mem);
        assert_eq!(carry, 0);
        assert_eq!(got, expected, "3p vs default {la}x{lb}");
    }
}
