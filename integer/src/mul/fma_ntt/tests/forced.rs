use super::common::*;
use super::*;
use crate::memory::MemoryAllocation;
use alloc::vec;

#[test]
fn test_forced_mul_matches_schoolbook() {
    let sizes: &[(usize, usize)] = &[
        (1, 1),
        (1, 2),
        (2, 2),
        (2, 3),
        (3, 3),
        (1, 5),
        (5, 1),
        (2, 5),
        (5, 5),
        (3, 8),
        (8, 8),
        (5, 12),
        (12, 12),
    ];
    for (i, &(la, lb)) in sizes.iter().enumerate() {
        let a = pattern_words(la, 0x0f1e_2d3c_4b5a_6979u64.wrapping_add(i as u64 * 2));
        let b = pattern_words(lb, 0x6978_4b5a_2d3c_0f1eu64.wrapping_add(i as u64 * 2));
        let got = run_mul(&a, &b);
        let expected = schoolbook_mul(&a, &b);
        assert_eq!(got, words_from_digits(&expected), "mul {la}x{lb}");
    }
}

#[test]
fn test_forced_sqr_matches_schoolbook() {
    for (i, &len) in [1usize, 2, 3, 4, 5, 8, 11, 16].iter().enumerate() {
        let a = pattern_words(len, 0x0102_0304_0506_0709u64.wrapping_add(i as u64 * 2));
        let got = run_sqr(&a);
        let expected = schoolbook_sqr(&a);
        assert_eq!(got, words_from_digits(&expected), "sqr {len}");
    }
}

#[test]
fn test_forced_all_ones_and_zero_operands() {
    // all-ones words stress the coefficient carry chains
    for &len in &[2usize, 3, 5] {
        let a = vec![Word::MAX; len];
        let got = run_mul(&a, &a);
        assert_eq!(got, words_from_digits(&schoolbook_mul(&a, &a)));
        let got = run_sqr(&a);
        assert_eq!(got, words_from_digits(&schoolbook_sqr(&a)));
    }

    // zero operand: c keeps its value, carry is zero
    let plan = plan(2, 2, Op::Mul).unwrap();
    let layout = memory_requirement(2, 2, Op::Mul).unwrap();
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut c = vec![1 as Word, 2, 3, 4];
    let carry = add_signed_product(&mut c, Sign::Positive, &[0, 0], &[7, 9], &plan, &mut memory);
    assert_eq!(carry, 0);
    assert_eq!(c, vec![1 as Word, 2, 3, 4]);

    // negative sign: c -= a * b from a zeroed buffer wraps, and the
    // borrow out of the 4-word buffer is returned as -1
    let a = [0x0123_4567_89ab_cdef as Word, 0xfedc_ba98_7654_3211 as Word];
    let b = [0x5a5a_5a5a_5a5a_5a5a as Word, 0xa5a5_a5a5_a5a5_a5a5 as Word];
    let mut c = vec![0 as Word; 4];
    let borrow = add_signed_product(&mut c, Sign::Negative, &a, &b, &plan, &mut memory);
    assert_eq!(borrow, -1);
    let prod = schoolbook_mul(&a, &b);
    let mut expected = [0u64; 4];
    let mut out_borrow = 0u64;
    for k in 0..4 {
        let (w1, b1) = 0u64.overflowing_sub(prod[k] as u64);
        let (w2, b2) = w1.overflowing_sub(out_borrow);
        expected[k] = w2;
        out_borrow = u64::from(b1 | b2);
    }
    assert_eq!(c, expected);
}

#[test]
fn test_budget_is_exact_for_sweep() {
    // Allocating exactly the budgeted scratch must succeed for every
    // swept shape: `allocate_slice_fill` panics on any under-budget.
    for (i, &len) in [1usize, 2, 3, 4, 7, 8, 15, 16, 32, 64].iter().enumerate() {
        let a = pattern_words(len, 0x7654_3210_fedc_ba99u64.wrapping_add(i as u64 * 2));
        for op in [Op::Mul, Op::Sqr] {
            let plan = plan(len, len, op).unwrap();
            let layout = memory_requirement(len, len, op).unwrap();
            let mut alloc = MemoryAllocation::new(layout);
            let mut memory = alloc.memory();
            let mut c = vec![0 as Word; 2 * len];
            match op {
                Op::Mul => {
                    let carry =
                        add_signed_product(&mut c, Sign::Positive, &a, &a, &plan, &mut memory);
                    assert_eq!(carry, 0);
                }
                Op::Sqr => {
                    let carry = square_into_zeroed(&mut c, &a, &plan, &mut memory);
                    assert_eq!(carry, 0);
                }
            }
            assert_eq!(c, words_from_digits(&schoolbook_mul(&a, &a)));
        }
    }
    // a couple of unbalanced shapes too
    for (i, &(la, lb)) in [(1usize, 3usize), (3, 1), (2, 6)].iter().enumerate() {
        let a = pattern_words(la, 0x7654_3210_fedc_baa1u64.wrapping_add(i as u64 * 2));
        let b = pattern_words(lb, 0x7654_3210_fedc_baa2u64.wrapping_add(i as u64 * 2));
        let plan = plan(la, lb, Op::Mul).unwrap();
        let layout = memory_requirement(la, lb, Op::Mul).unwrap();
        let mut alloc = MemoryAllocation::new(layout);
        let mut memory = alloc.memory();
        let mut c = vec![0 as Word; la + lb];
        let carry = add_signed_product(&mut c, Sign::Positive, &a, &b, &plan, &mut memory);
        assert_eq!(carry, 0);
        assert_eq!(c, words_from_digits(&schoolbook_mul(&a, &b)));
    }
}
