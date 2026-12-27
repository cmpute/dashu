use alloc::vec;
use alloc::vec::Vec;

use super::super::common::*;
use super::super::*;

pub(super) fn run_mul_3p(a: &[Word], b: &[Word]) -> Vec<Word> {
    let plan = plan_three_prime(a.len(), b.len(), Op::Mul).expect("3-prime plan feasible");
    let layout = memory_requirement_plan(&plan, a.len() + b.len());
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut c = vec![0 as Word; a.len() + b.len()];
    let carry = add_signed_product(&mut c, Sign::Positive, a, b, &plan, &mut memory);
    assert_eq!(carry, 0);
    c
}

fn run_sqr_3p(a: &[Word]) -> Vec<Word> {
    let plan = plan_three_prime(a.len(), a.len(), Op::Sqr).expect("3-prime plan feasible");
    let layout = memory_requirement_plan(&plan, 2 * a.len());
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut out = vec![0 as Word; 2 * a.len()];
    let carry = square_into_zeroed(&mut out, a, &plan, &mut memory);
    assert_eq!(carry, 0);
    out
}

fn run_mul_4p(a: &[Word], b: &[Word]) -> Vec<Word> {
    let plan = plan_four_prime(a.len(), b.len(), Op::Mul).expect("4-prime plan feasible");
    let layout = memory_requirement_plan(&plan, a.len() + b.len());
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut c = vec![0 as Word; a.len() + b.len()];
    let carry = add_signed_product(&mut c, Sign::Positive, a, b, &plan, &mut memory);
    assert_eq!(carry, 0);
    c
}

#[test]
fn test_four_prime_fallback_width_pipeline_fixed() {
    for &(la, lb) in &[(8usize, 8usize), (23, 17), (40, 40)] {
        let plan = Plan {
            packing: Packing::Four64,
            m: la,
            n: lb,
            t: la + lb - 1,
            len: (la + lb - 1).max(2).next_power_of_two(),
            op: Op::Mul,
        };
        let a = pattern_words(la, 0x4b1d_5eaf_0000_0001);
        let b = pattern_words(lb, 0x4b1d_5eaf_0000_0002);
        let layout = memory_requirement_plan(&plan, la + lb);
        let mut alloc = MemoryAllocation::new(layout);
        let mut memory = alloc.memory();
        let mut got = vec![0 as Word; la + lb];
        let carry = add_signed_product(&mut got, Sign::Positive, &a, &b, &plan, &mut memory);
        assert_eq!(carry, 0);
        assert_eq!(got, words_from_digits(&schoolbook_mul(&a, &b)));
    }
}

#[test]
fn test_four_prime_matches_schoolbook() {
    // Length-boundary shapes, unbalanced shapes, and the lane-batch
    // boundary; all far below the 92-bit capacity.
    let shapes: &[(usize, usize)] = &[
        (1, 1),
        (2, 2),
        (3, 5),
        (16, 16),   // t = 21, len 32
        (17, 17),   // t = 22, len 32
        (64, 64),   // t = 91, len 128
        (100, 37),  // unbalanced within one transform
        (256, 129), // t = 268, len 512
        (300, 300),
        (1000, 700),
    ];
    for (i, &(la, lb)) in shapes.iter().enumerate() {
        let a = pattern_words(la, 0x5678_9abc_def0_1235u64.wrapping_add(i as u64 * 2));
        let b = pattern_words(lb, 0x1234_5678_9abc_def1u64.wrapping_add(i as u64 * 2));
        let got = run_mul_4p(&a, &b);
        let expected = schoolbook_mul(&a, &b);
        assert_eq!(got, words_from_digits(&expected), "4p mul {la}x{lb}");
        // leading-zero high words must not matter
        let mut a_padded = a.clone();
        a_padded[la - 1] = 0;
        let got = run_mul_4p(&a_padded, &b);
        let expected = schoolbook_mul(&a_padded, &b);
        assert_eq!(got, words_from_digits(&expected), "4p mul {la}x{lb} padded");
    }
}

#[test]
fn test_three_prime_matches_schoolbook() {
    // Length-boundary shapes (t just under/over several powers of two),
    // unbalanced shapes, and sizes where the lane count forces batches.
    let shapes: &[(usize, usize)] = &[
        (1, 1),
        (2, 2),
        (3, 5),
        (16, 16),   // t = 31, len 32
        (17, 17),   // t = 33, len 64
        (64, 64),   // t = 127, len 128
        (100, 37),  // unbalanced within one transform
        (256, 129), // t = 384, len 512
        (300, 300),
        (1000, 700),
    ];
    for (i, &(la, lb)) in shapes.iter().enumerate() {
        let a = pattern_words(la, 0x1234_5678_9abc_def1u64.wrapping_add(i as u64 * 2));
        let b = pattern_words(lb, 0x9abc_def0_1234_5679u64.wrapping_add(i as u64 * 2));
        let got = run_mul_3p(&a, &b);
        let expected = schoolbook_mul(&a, &b);
        assert_eq!(got, words_from_digits(&expected), "3p mul {la}x{lb}");
        // leading-zero high words must not matter
        let mut a_padded = a.clone();
        a_padded[la - 1] = 0;
        let got = run_mul_3p(&a_padded, &b);
        let expected = schoolbook_mul(&a_padded, &b);
        assert_eq!(got, words_from_digits(&expected), "3p mul {la}x{lb} padded");
    }
    // all-ones operands stress the coefficient carry chains (the top
    // convolution coefficient stays a single product, the middle ones
    // overflow 128 bits into the three-limb write-back)
    for &(la, lb) in &[(64usize, 64usize), (100, 35), (130, 130)] {
        let a = vec![Word::MAX; la];
        let b = vec![Word::MAX; lb];
        let got = run_mul_3p(&a, &b);
        assert_eq!(got, words_from_digits(&schoolbook_mul(&a, &b)));
    }
    // squaring
    for (i, &n) in [1usize, 16, 17, 100, 257].iter().enumerate() {
        let a = pattern_words(n, 0x1234_5678_9abc_def3u64.wrapping_add(i as u64 * 2));
        let got = run_sqr_3p(&a);
        assert_eq!(got, words_from_digits(&schoolbook_sqr(&a)), "3p sqr {n}");
    }
    let ones = vec![Word::MAX; 70];
    assert_eq!(run_sqr_3p(&ones), words_from_digits(&schoolbook_sqr(&ones)));
}

fn run_sqr_4p(a: &[Word]) -> Vec<Word> {
    let plan = plan_four_prime(a.len(), a.len(), Op::Sqr).expect("4-prime plan feasible");
    let layout = memory_requirement_plan(&plan, 2 * a.len());
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut out = vec![0 as Word; 2 * a.len()];
    let carry = square_into_zeroed(&mut out, a, &plan, &mut memory);
    assert_eq!(carry, 0);
    out
}

/// Forced four-prime squaring against schoolbook: small shapes at the
/// 92-bit digit boundaries, the all-ones carry chains, and a
/// mixed-radix length past the windows' reach (issue #199 opened this
/// path to the squaring dispatch).
#[test]
fn test_four_prime_sqr_matches_schoolbook() {
    for (i, &n) in [1usize, 2, 16, 17, 23, 100, 257].iter().enumerate() {
        let a = pattern_words(n, 0x5678_9abc_def0_1234u64.wrapping_add(i as u64 * 2));
        let got = run_sqr_4p(&a);
        assert_eq!(got, words_from_digits(&schoolbook_sqr(&a)), "4p sqr {n}");
    }
    let ones = vec![Word::MAX; 70];
    assert_eq!(run_sqr_4p(&ones), words_from_digits(&schoolbook_sqr(&ones)));
}
