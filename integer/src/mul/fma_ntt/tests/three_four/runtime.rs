use super::super::common::*;
use super::super::*;

fn run_mul_3p(a: &[Word], b: &[Word]) -> Vec<Word> {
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
fn test_four_prime_matches_schoolbook_fixed() {
    let shapes = [(1usize, 1usize), (2, 2), (3, 5), (16, 16), (100, 37)];
    for (i, &(la, lb)) in shapes.iter().enumerate() {
        let a = pattern_words(la, 0x5678_9abc_def0_1235u64.wrapping_add(i as u64 * 2));
        let b = pattern_words(lb, 0x1234_5678_9abc_def1u64.wrapping_add(i as u64 * 2));
        assert_eq!(run_mul_4p(&a, &b), words_from_digits(&schoolbook_mul(&a, &b)));
    }
    let mut a = pattern_words(17, 0x5678_9abc_def0_1235);
    a[16] = 0;
    let b = pattern_words(19, 0x1234_5678_9abc_def1);
    assert_eq!(run_mul_4p(&a, &b), words_from_digits(&schoolbook_mul(&a, &b)));
}

#[test]
fn test_three_prime_matches_schoolbook_fixed() {
    let shapes = [(1usize, 1usize), (2, 2), (3, 5), (16, 16), (100, 37)];
    for (i, &(la, lb)) in shapes.iter().enumerate() {
        let a = pattern_words(la, 0x1234_5678_9abc_def1u64.wrapping_add(i as u64 * 2));
        let b = pattern_words(lb, 0x9abc_def0_1234_5679u64.wrapping_add(i as u64 * 2));
        assert_eq!(run_mul_3p(&a, &b), words_from_digits(&schoolbook_mul(&a, &b)));
    }
    let a = vec![Word::MAX; 64];
    assert_eq!(run_mul_3p(&a, &a), words_from_digits(&schoolbook_mul(&a, &a)));
    let n = 16;
    let a = pattern_words(n, 0x1234_5678_9abc_def3);
    assert_eq!(run_sqr_3p(&a), words_from_digits(&schoolbook_sqr(&a)));
    let ones = vec![Word::MAX; 16];
    assert_eq!(run_sqr_3p(&ones), words_from_digits(&schoolbook_sqr(&ones)));
}

#[test]
fn test_pack92_pack64_canonical_fixed() {
    for field in [Field::P0, Field::P1, Field::P2, Field::P3] {
        let p = field.modulus_u64();
        let d = (1u64 << 50) - p;
        let a = p / d;
        let lo = (1u64 << 50) - 1;
        let words = vec![lo | ((a & ((1 << 14) - 1)) << 50), a >> 14];
        let mut out = [0.0f64; 4];
        pack_operand(&mut out, &words, Packing::Four92, field);
        let want = ((u128::from(a) << 50 | u128::from(lo)) % u128::from(p)) as f64;
        assert_eq!(out[0], want, "pack92 counterexample high={a}");
        assert!(out[0] < p as f64);

        let cases = [
            [0u64, 0, 0],
            [u64::MAX, u64::MAX, u64::MAX],
            [(1 << 50) - 1, (1 << 50) - 1, (1 << 50) - 1],
            [1 << 63, 1 << 32, 1 << 49],
        ];
        for &[w0, w1, w2] in &cases {
            let words = vec![w0, w1, w2];
            pack_operand(&mut out, &words, Packing::Four92, field);
            for (i, &r) in out.iter().enumerate().take(2) {
                let digit = if i == 0 {
                    (u128::from(w0) | (u128::from(w1) << 64)) & ((1u128 << 92) - 1)
                } else {
                    ((u128::from(w0) | (u128::from(w1) << 64)) >> 92)
                        | ((u128::from(w2) & ((1u128 << 56) - 1)) << 36)
                };
                let a = (digit >> 50) as u64;
                let mut b0 = (digit & ((1u128 << 50) - 1)) as u64;
                if b0 >= p {
                    b0 -= p;
                }
                let want =
                    ((u128::from(a) * u128::from(d) % u128::from(p)) + u128::from(b0)) as u64;
                let want = if want >= p { want - p } else { want };
                assert_eq!(r, want as f64, "pack92 digit {i}");
                assert!(r < p as f64);
            }
        }

        for &x in &[u64::MAX, p - 1, p, p + 1, (1 << 63) + (1 << 49)] {
            let mut out64 = [0.0f64; 1];
            pack_operand(&mut out64, &[x], Packing::Three64, field);
            assert_eq!(out64[0], (x % p) as f64);
            assert!(out64[0] < p as f64);
        }
    }
}
