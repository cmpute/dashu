use super::common::*;
use super::*;
use crate::memory::MemoryAllocation;
use alloc::vec;
use alloc::vec::Vec;

fn run_chunked(a: &[Word], b: &[Word]) -> Vec<Word> {
    let plan = plan_chunked(a.len(), b.len()).expect("chunked plan feasible");
    let layout = memory_requirement_chunked_plan(&plan, a.len(), b.len());
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut c = vec![0 as Word; a.len() + b.len()];
    let carry = add_signed_product_chunked(&mut c, Sign::Positive, a, b, &plan, &mut memory);
    assert_eq!(carry, 0);
    c
}

#[test]
fn test_chunked_matches_schoolbook() {
    let shapes: &[(usize, usize)] = &[
        (200, 100),   // exactly one chunk, no tail
        (201, 100),   // one chunk + 1-word tail
        (300, 100),   // one chunk + full-length tail
        (400, 100),   // two chunks, no tail
        (401, 100),   // two chunks + 1-word tail
        (599, 100),   // two chunks + tail just below the short operand
        (600, 100),   // three chunks, no tail
        (601, 100),   // three chunks + tiny tail
        (999, 100),   // tail re-dispatch swaps operands (tail < b)
        (1000, 100),  // ten chunks
        (2000, 100),  // twenty chunks
        (1600, 400),  // two chunks of 800
        (3999, 1333), // ratio ~3:1 near the chunking boundary
    ];
    for (i, &(la, lb)) in shapes.iter().enumerate() {
        let a = pattern_words(la, 0x1234_5678_9abc_def1u64.wrapping_add(i as u64 * 2));
        let b = pattern_words(lb, 0x9abc_def0_1234_5679u64.wrapping_add(i as u64 * 2));
        let got = run_chunked(&a, &b);
        let expected = schoolbook_mul(&a, &b);
        assert_eq!(got, words_from_digits(&expected), "chunked {la}x{lb}");
        // leading-zero high words in the long operand must not matter
        let mut a_padded = a.clone();
        a_padded[la - 1] = 0;
        let got = run_chunked(&a_padded, &b);
        let expected = schoolbook_mul(&a_padded, &b);
        assert_eq!(got, words_from_digits(&expected), "chunked {la}x{lb} padded");
    }
    // all-ones operands stress the coefficient carry chains
    for &(la, lb) in &[(400usize, 100usize), (800, 200)] {
        let a = vec![Word::MAX; la];
        let b = vec![Word::MAX; lb];
        let got = run_chunked(&a, &b);
        assert_eq!(got, words_from_digits(&schoolbook_mul(&a, &b)));
    }
}

#[test]
fn test_chunked_tail_reuses_scratch() {
    // Three full chunks and a 90-word tail. Start at -1 and add
    // (B^600 - 1)(B^100 - 1), then subtract the same product.
    let plan = plan_chunked(600, 100).unwrap();
    assert_eq!(600 % plan.chunk_words, 90);
    let layout = memory_requirement_chunked_plan(&plan, 600, 100);
    assert_eq!(layout, memory_requirement_chunked_plan(&plan, 510, 100));
    let mut alloc = MemoryAllocation::new(layout);
    let a = [Word::MAX; 600];
    let b = [Word::MAX; 100];
    let mut c = [Word::MAX; 700];
    let carry =
        add_signed_product_chunked(&mut c, Sign::Positive, &a, &b, &plan, &mut alloc.memory());
    assert_eq!(carry, 1);
    assert!(c[..100].iter().all(|&w| w == 0));
    assert!(c[100..600].iter().all(|&w| w == Word::MAX));
    assert_eq!(c[600], Word::MAX - 1);
    assert!(c[601..].iter().all(|&w| w == Word::MAX));
    let borrow =
        add_signed_product_chunked(&mut c, Sign::Negative, &a, &b, &plan, &mut alloc.memory());
    assert_eq!(borrow, -1);
    assert_eq!(c, [Word::MAX; 700]);
}

#[test]
fn test_chunked_budget_is_exact() {
    // Allocating exactly the budgeted scratch must succeed for every
    // swept shape, including non-zero tails of every size class.
    for (i, &lb) in [100usize, 200].iter().enumerate() {
        let b = pattern_words(lb, 0x0ff1_cee2_3d4c_5b6b_u64.wrapping_add(i as u64));
        let chunk_words = 2 * lb;
        // tails at chunk boundary -1/0/+1 and at the full length
        for &extra in &[
            0usize,
            chunk_words - 1,
            chunk_words,
            chunk_words + 1,
            lb - 1,
            lb,
        ] {
            let la = 2 * chunk_words + extra;
            let a = pattern_words(
                la,
                0x0ff1_cee2_3d4c_5b6bu64.wrapping_add((i * 16 + (extra % 16)) as u64 * 2),
            );
            let plan = plan_chunked(la, lb).unwrap();
            let layout = memory_requirement_chunked_plan(&plan, la, lb);
            let mut alloc = MemoryAllocation::new(layout);
            let mut memory = alloc.memory();
            let mut c = vec![0 as Word; la + lb];
            let carry =
                add_signed_product_chunked(&mut c, Sign::Positive, &a, &b, &plan, &mut memory);
            assert_eq!(carry, 0);
            assert_eq!(c, words_from_digits(&schoolbook_mul(&a, &b)));
        }
    }
}
