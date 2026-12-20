use super::common::*;
use super::*;
use crate::memory::MemoryAllocation;
use alloc::vec;

fn run_mul(a: &[Word], b: &[Word]) -> Vec<Word> {
    let plan = plan(a.len(), b.len(), Op::Mul).expect("plan expected feasible");
    let layout = memory_requirement(a.len(), b.len(), Op::Mul).expect("budget");
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut c = vec![0 as Word; a.len() + b.len()];
    let carry = add_signed_product(&mut c, Sign::Positive, a, b, &plan, &mut memory);
    assert_eq!(carry, 0);
    c
}

fn run_sqr(a: &[Word]) -> Vec<Word> {
    let plan = plan(a.len(), a.len(), Op::Sqr).expect("plan expected feasible");
    let layout = memory_requirement(a.len(), a.len(), Op::Sqr).expect("budget");
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut out = vec![0 as Word; 2 * a.len()];
    let carry = square_into_zeroed(&mut out, a, &plan, &mut memory);
    assert_eq!(carry, 0);
    out
}

#[test]
fn test_garner_lane_matches_scalar_fixed() {
    let t = 4usize;
    let b = 45u32;
    let residues = [P0 - 1, P1, 0, P1 - 1, P1 - 1, 0, 1, 12_345];
    let words = t * b as usize / 64 + 2;
    let mut via_simd = vec![0 as Word; words];
    let mut via_scalar = vec![0 as Word; words];
    write_back(&residues, t, Packing::Two(b), &mut via_simd);
    for k in 0..t {
        let ck = garner_two(residues[k], residues[t + k]);
        let limbs = [ck as u64, (ck >> 64) as u64];
        crate::arch::shift_add::add_shifted_bits(&mut via_scalar, &limbs, k as u64 * b as u64);
    }
    assert_eq!(via_simd, via_scalar);
}

#[test]
fn test_garner_three_congruences_fixed() {
    let reduce = |limbs: &[u64; 3], m: u64| -> u64 {
        let t1 = ((1u128 << 64) % u128::from(m)) as u64;
        let t2 = ((u128::from(t1) * u128::from(t1)) % u128::from(m)) as u64;
        let v = u128::from(limbs[0])
            + u128::from(limbs[1]) * u128::from(t1)
            + u128::from(limbs[2]) * u128::from(t2);
        (v % u128::from(m)) as u64
    };
    for (r0, r1, r2) in [(0, 0, 0), (P0 - 1, P1 - 1, P2 - 1), (1, 2, 3)] {
        let limbs = garner_three(r0, r1, r2);
        assert!(limbs[2] < 1 << 30);
        assert_eq!(reduce(&limbs, P0), r0);
        assert_eq!(reduce(&limbs, P1), r1);
        assert_eq!(reduce(&limbs, P2), r2);
    }
}

#[test]
fn test_forced_runtime_fixed_vectors() {
    let a = [Word::MAX, Word::MAX];
    let expected: Vec<Word> = [1u128, 0, 0xffff_ffff_ffff_fffe, 0xffff_ffff_ffff_ffff]
        .iter()
        .map(|&d| d as u64)
        .collect();
    assert_eq!(run_mul(&a, &a), expected);
    assert_eq!(run_sqr(&a), expected);

    // zero operand keeps the accumulator and reports zero carry
    let plan = plan(2, 2, Op::Mul).unwrap();
    let layout = memory_requirement(2, 2, Op::Mul).unwrap();
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut c = vec![1 as Word, 2, 3, 4];
    let carry = add_signed_product(&mut c, Sign::Positive, &[0, 0], &[7, 9], &plan, &mut memory);
    assert_eq!(carry, 0);
    assert_eq!(c, vec![1 as Word, 2, 3, 4]);

    // subtracting from zero returns the borrow of the top word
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
fn test_chunked_tail_reuses_scratch() {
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
fn test_forced_budget_is_exact_fixed() {
    for &len in &[2usize, 3, 8] {
        let a = pattern_words(len, 0x7654_3210_fedc_ba99);
        for op in [Op::Mul, Op::Sqr] {
            let plan = plan(len, len, op).unwrap();
            let layout = memory_requirement(len, len, op).unwrap();
            let mut alloc = MemoryAllocation::new(layout);
            let mut memory = alloc.memory();
            let mut c = vec![0 as Word; 2 * len];
            let carry = match op {
                Op::Mul => add_signed_product(&mut c, Sign::Positive, &a, &a, &plan, &mut memory),
                Op::Sqr => square_into_zeroed(&mut c, &a, &plan, &mut memory),
            };
            assert_eq!(carry, 0);
        }
    }
}
