use super::super::*;

#[test]
fn test_plan_three_prime_shapes() {
    let p = plan_three_prime(2, 2, Op::Mul).unwrap();
    assert_eq!(
        (p.packing.bits(), p.m, p.n, p.t, p.len, p.packing.primes()),
        (64, 2, 2, 3, 4, 3)
    );
    let p = plan_three_prime(16_384, 16_384, Op::Mul).unwrap();
    assert_eq!((p.t, p.len), (32_767, 32_768));
    let p = plan_three_prime(16_385, 16_385, Op::Mul).unwrap();
    assert_eq!((p.t, p.len), (32_769, 49_152));
    assert!(plan_three_prime(0, 5, Op::Mul).is_none());
    assert!(plan_three_prime(5, 0, Op::Mul).is_none());
    let bound = three_prime_coeff_bound();
    assert!(bound > 1 << 21 && bound < 1 << 23);
    assert!(plan_three_prime(10, bound as usize, Op::Mul).is_some());
    assert!(plan_three_prime(bound as usize, bound as usize, Op::Mul).is_some());
    assert!(plan_three_prime(bound as usize + 1, bound as usize + 1, Op::Mul).is_none());
}

#[test]
fn test_plan_four_prime_shapes() {
    let p = plan_four_prime(2, 2, Op::Mul).unwrap();
    assert_eq!((p.packing.bits(), p.packing.primes(), p.len), (92, 4, 4));
    let p = plan_four_prime(1000, 1000, Op::Mul).unwrap();
    assert_eq!((p.packing.bits(), p.packing.primes(), p.m, p.n), (92, 4, 696, 696));
    assert_eq!((p.t, p.len), (1391, 1536));
    let words_max = (u128::from(four_prime_digit_bound(92)) * 92 / 64) as usize;
    let p = plan_four_prime(words_max, words_max, Op::Mul).unwrap();
    assert_eq!(p.packing.bits(), 92);
    let p = plan_four_prime(words_max + 1, words_max + 1, Op::Mul).unwrap();
    assert_eq!(p.packing.bits(), 64);
    assert!(plan_four_prime(1 << 33, 1 << 33, Op::Mul).is_none());
    assert!(plan_four_prime(0, 5, Op::Mul).is_none());
    assert!(plan_four_prime(5, 0, Op::Mul).is_none());
}
