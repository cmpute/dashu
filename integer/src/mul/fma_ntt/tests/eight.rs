use alloc::vec;
use alloc::vec::Vec;

use super::common::*;
use super::*;

mod crt;
mod pack;

fn run_mul_8p(a: &[Word], b: &[Word]) -> Vec<Word> {
    let plan = plan_eight_prime(a.len(), b.len(), Op::Mul).expect("8-prime plan feasible");
    let layout = memory_requirement_plan(&plan, a.len() + b.len());
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut c = vec![0 as Word; a.len() + b.len()];
    let carry = add_signed_product(&mut c, Sign::Positive, a, b, &plan, &mut memory);
    assert_eq!(carry, 0);
    c
}

/// Forced eight-prime multiplication against schoolbook: small and
/// boundary shapes (every `t % 8` remainder rides the scalar CRT
/// tail), unbalanced shapes, all-ones operands, and leading-zero
/// high words.
#[test]
fn test_eight_prime_matches_schoolbook() {
    // Boundary shapes covering every `t % 8` CRT lane tail, `len % 3`
    // partial top digit, `len % 24` pack group, unbalanced pairs and
    // all-ones carry chains.
    let shapes: &[(usize, usize)] = &[
        (1, 1),
        (1, 2),
        (2, 2),
        (2, 3),
        (3, 3),
        (3, 5),
        (4, 5),
        (5, 3),
        (6, 6),
        (7, 7),
        (8, 8),
        (9, 8),
        (16, 16),
        (16, 17),
        (17, 16),
        (23, 17),
        (24, 24),
        (25, 25),
        (31, 17),
        (32, 33),
        (33, 32),
        (47, 48),
        (48, 49),
        (64, 64),
        (100, 37),
        (125, 125),
        (191, 500),
        (256, 129),
        (300, 300),
        (600, 300),
    ];
    for (i, &(la, lb)) in shapes.iter().enumerate() {
        let a = pattern_words(la, 0x8bad_f00d_5eed_c0dfu64.wrapping_add(i as u64 * 2));
        let b = pattern_words(lb, 0x5eed_c0de_8bad_f00du64.wrapping_add(i as u64 * 2));
        let got = run_mul_8p(&a, &b);
        let expected = schoolbook_mul(&a, &b);
        assert_eq!(got, words_from_digits(&expected), "8p mul {la}x{lb}");
        // leading-zero high words must not matter
        let mut a_padded = a;
        a_padded[la - 1] = 0;
        let got = run_mul_8p(&a_padded, &b);
        let expected = schoolbook_mul(&a_padded, &b);
        assert_eq!(got, words_from_digits(&expected), "8p mul {la}x{lb} padded");
    }
    // all-ones operands stress the coefficient carry chains
    for &(la, lb) in &[(6usize, 6usize), (16, 16), (70, 35)] {
        let a = vec![Word::MAX; la];
        let b = vec![Word::MAX; lb];
        let got = run_mul_8p(&a, &b);
        assert_eq!(got, words_from_digits(&schoolbook_mul(&a, &b)), "8p ones {la}x{lb}");
    }
}

#[test]
fn test_plan_eight_prime_shapes() {
    let p = plan_eight_prime(3, 3, Op::Mul).unwrap();
    assert_eq!((p.packing.bits(), p.packing.primes(), p.m, p.n, p.t), (192, 8, 1, 1, 1));
    let p = plan_eight_prime(1000, 1000, Op::Mul).unwrap();
    assert_eq!((p.packing.bits(), p.packing.primes(), p.m, p.n), (192, 8, 334, 334));
    assert_eq!((p.t, p.len), (667, 768));
    let p = plan_eight_prime(100_000, 100_000, Op::Mul).unwrap();
    assert_eq!((p.m, p.n, p.t, p.len), (33_334, 33_334, 66_667, 98_304));
    let p = plan_eight_prime(100, 100, Op::Sqr).unwrap();
    assert_eq!((p.packing.bits(), p.packing.primes(), p.m, p.n, p.t), (192, 8, 34, 34, 67));
    let words_max = (EIGHT_PRIME_COEFF_BOUND * 192 / 64) as usize;
    assert_eq!(words_max, 195_498);
    assert!(plan_eight_prime(words_max, words_max, Op::Mul).is_some());
    assert!(plan_eight_prime(words_max + 1, words_max + 1, Op::Mul).is_none());
}

fn run_mul_8p_chunked(a: &[Word], b: &[Word]) -> Vec<Word> {
    let plan = plan_chunked_8(a.len(), b.len()).expect("8-prime chunked plan feasible");
    assert_eq!(plan.packing.bits(), 192);
    assert_eq!(a.len() % plan.chunk_words, 0, "whole-divisor chunks only");
    let layout = memory_requirement_chunked_plan(&plan, a.len(), b.len());
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut c = vec![0 as Word; a.len() + b.len()];
    let carry = add_signed_product_chunked_8(&mut c, Sign::Positive, a, b, &plan, &mut memory);
    assert_eq!(carry, 0);
    c
}

/// Forced eight-prime chunked multiplication against schoolbook:
/// whole-divisor shapes across the candidate chunkings (the `2 * lb`
/// scheme, the length's full capacity, and aligned splits), including
/// all-ones operands (coefficient carry chains).
#[test]
fn test_eight_prime_chunked_matches_schoolbook() {
    let shapes: &[(usize, usize)] = &[
        (12, 3),
        (24, 6),
        (48, 12),
        (96, 24),
        (1200, 300),
        (4000, 1000),  // 4:1, two chunks at L = 1024
        (12000, 4000), // the doc's 3-chunk sample (W = 4000, L = 3072)
        (16000, 4000), // 4:1, two chunks at L = 4096
        (48000, 8000), // 6:1, three chunks, no tail
    ];
    for (i, &(la, lb)) in shapes.iter().enumerate() {
        let a = pattern_words(la, 0x0dd_ba11_5d1e_d1e7u64.wrapping_add(i as u64 * 2));
        let b = pattern_words(lb, 0xd1e5_5d1e_0ddb_a111u64.wrapping_add(i as u64 * 2));
        let got = run_mul_8p_chunked(&a, &b);
        let expected = schoolbook_mul(&a, &b);
        assert_eq!(got, words_from_digits(&expected), "8p chunked {la}x{lb}");
    }
    let ones = vec![Word::MAX; 4000];
    let small_ones = vec![Word::MAX; 1000];
    let got = run_mul_8p_chunked(&ones, &small_ones);
    assert_eq!(
        got,
        words_from_digits(&schoolbook_mul(&ones, &small_ones)),
        "8p chunked all-ones"
    );
}

#[test]
fn test_plan_chunked_8_shapes() {
    let plan = plan_chunked_8(16_000, 4_000).unwrap();
    assert_eq!((plan.packing.primes(), plan.packing.bits()), (8, 192));
    assert_eq!(plan.chunk_words, 8_000);
    assert_eq!(plan_chunked_8(48_000, 8_000).unwrap().chunk_words, 16_000);
    assert!(plan_chunked_8(100, 40).is_none());
    assert!(plan_chunked_8(600_000, 200_000).is_none());
    let plan = plan_chunked_8(7000, 1000).unwrap();
    assert_eq!(plan.chunk_words, 1750);
}

#[test]
fn test_eight_prime_coeff_bound() {
    let primes = [P0, P1, P2, P3, P4, P5, P6, P7];
    let mut c = [0u64; 7];
    c[0] = 1;
    for &prime in &primes {
        let mut carry: u128 = 0;
        for limb in c.iter_mut() {
            let cur = u128::from(*limb) * u128::from(prime) + carry;
            *limb = cur as u64;
            carry = cur >> 64;
        }
        assert_eq!(carry, 0);
    }
    assert_eq!(c[6], EIGHT_PRIME_COEFF_BOUND);
    assert_eq!(c[6] * 192 / 64, 195_498);
}

fn run_sqr_8p(a: &[Word]) -> Vec<Word> {
    let plan = plan_eight_prime(a.len(), a.len(), Op::Sqr).expect("8-prime plan feasible");
    let layout = memory_requirement_plan(&plan, 2 * a.len());
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut out = vec![0 as Word; 2 * a.len()];
    let carry = square_into_zeroed(&mut out, a, &plan, &mut memory);
    assert_eq!(carry, 0);
    out
}

/// Forced eight-prime squaring against schoolbook: small shapes at the
/// 192-bit digit and CRT-lane boundaries, the all-ones carry chains,
/// and the square's single packed operand (issue #199 opened this path
/// to the squaring dispatch; it runs in the bands from the 600-word
/// floor up).
#[test]
fn test_eight_prime_sqr_matches_schoolbook() {
    for (i, &n) in [1usize, 2, 3, 8, 16, 17, 24, 100, 257, 600]
        .iter()
        .enumerate()
    {
        let a = pattern_words(n, 0x9abc_def0_1234_5678u64.wrapping_add(i as u64 * 2));
        let got = run_sqr_8p(&a);
        assert_eq!(got, words_from_digits(&schoolbook_sqr(&a)), "8p sqr {n}");
    }
    let ones = vec![Word::MAX; 100];
    assert_eq!(run_sqr_8p(&ones), words_from_digits(&schoolbook_sqr(&ones)));
}
