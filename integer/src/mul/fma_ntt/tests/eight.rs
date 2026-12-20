use super::common::*;
use super::*;

mod crt;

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

#[test]
fn test_eight_prime_matches_schoolbook_fixed() {
    let shapes = [
        (1usize, 1usize),
        (2, 2),
        (3, 3),
        (4, 5),
        (8, 8),
        (16, 17),
        (48, 49),
    ];
    for (i, &(la, lb)) in shapes.iter().enumerate() {
        let a = pattern_words(la, 0x8bad_f00d_5eed_c0dfu64.wrapping_add(i as u64 * 2));
        let b = pattern_words(lb, 0x5eed_c0de_8bad_f00du64.wrapping_add(i as u64 * 2));
        assert_eq!(run_mul_8p(&a, &b), words_from_digits(&schoolbook_mul(&a, &b)));
        let mut padded = a;
        padded[la - 1] = 0;
        assert_eq!(run_mul_8p(&padded, &b), words_from_digits(&schoolbook_mul(&padded, &b)));
    }
    let a = vec![Word::MAX; 6];
    let b = vec![Word::MAX; 6];
    assert_eq!(run_mul_8p(&a, &b), words_from_digits(&schoolbook_mul(&a, &b)));
}

#[test]
fn test_pack192_fixed_values() {
    const R2: [u64; 8] = [
        585_383_372_741_624,
        824_551_310_777_318,
        211_089_048_468_480,
        162_699_748_458_827,
        11_919_013_061_147,
        424_982_364_916_553,
        703_600_640_500_219,
        199_552_934_611_986,
    ];
    const R3: [u64; 8] = [
        59_350_062_683_154,
        991_919_767_792_564,
        1_072_839_879_819_265,
        21_274_001_298_052,
        610_888_624_647_144,
        933_032_119_844_877,
        488_075_932_133_466,
        252_936_372_648_633,
    ];
    const ONES1: [u64; 8] = [
        914_793_674_293_247,
        211_187_836_895_230,
        1_099_511_611_387,
        576_900_007_182_321,
        999_473_249_501_169,
        92_711_164_035_053,
        236_158_776_754_156,
        1_081_562_959_429_612,
    ];
    const ONES3: [u64; 8] = [
        858_410_204_139_948,
        912_948_923_327_327,
        1_033_271_422_484_864,
        1_063_470_810_256_405,
        903_340_239_268_957,
        454_911_954_465_984,
        454_514_620_417_643,
        920_721_706_337_848,
    ];
    const TWOWORDS: [u64; 8] = [
        756_118_169_355_111,
        370_729_841_414_503,
        1_125_624_223_498_224,
        762_317_419_134_282,
        931_960_613_083_000,
        843_285_140_830_225,
        103_892_571_719_822,
        585_450_524_923_556,
    ];
    for (pi, field) in FIELDS.iter().enumerate() {
        let p = field.modulus_u64();
        let r1 = (1u64 << 48) as f64;
        assert_eq!(field.to_u64(field.mulmod(r1, r1)), R2[pi]);
        assert_eq!(field.to_u64(field.mulmod(R2[pi] as f64, r1)), R3[pi]);
        let mut out = [1.0f64; 8];
        pack192(&mut out[..1], &[Word::MAX], *field);
        assert_eq!(out[0] as u64, ONES1[pi]);
        pack192(&mut out[..2], &[Word::MAX; 3], *field);
        assert_eq!([out[0] as u64, out[1] as u64], [ONES3[pi], 0]);
        pack192(&mut out[..2], &[Word::MAX; 5], *field);
        assert_eq!([out[0] as u64, out[1] as u64], [ONES3[pi], TWOWORDS[pi]]);
        assert!(out[0] < p as f64);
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
    assert!(plan_eight_prime(100, 100, Op::Sqr).is_none());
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

#[test]
fn test_eight_prime_chunked_fixed() {
    let shapes = [(12usize, 3usize), (48, 12), (1200, 300), (16_000, 4_000)];
    for (i, &(la, lb)) in shapes.iter().enumerate() {
        let a = pattern_words(la, 0x0dd_ba11_5d1e_d1e7u64.wrapping_add(i as u64 * 2));
        let b = pattern_words(lb, 0xd1e5_5d1e_0ddb_a111u64.wrapping_add(i as u64 * 2));
        assert_eq!(run_mul_8p_chunked(&a, &b), words_from_digits(&schoolbook_mul(&a, &b)));
    }
    let ones = vec![Word::MAX; 24];
    let small = vec![Word::MAX; 6];
    assert_eq!(
        run_mul_8p_chunked(&ones, &small),
        words_from_digits(&schoolbook_mul(&ones, &small))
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
