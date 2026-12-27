use alloc::vec;

use super::super::testing::W;
use super::super::*;
use crate::test_utils::pattern_words;
use crate::UBig;

#[test]
fn test_ss_mul_matches_scalar_fixed() {
    for (i, &(la, lb)) in [(40usize, 40usize), (333, 333)].iter().enumerate() {
        let mut a = pattern_words(la, 0x5eed_1234_0000_0001u64.wrapping_add(i as u64 * 2));
        let mut b = pattern_words(lb, 0xbeef_5678_0000_0001u64.wrapping_add(i as u64 * 2));
        a[la - 1] %= 1 << (Word::BITS - 7);
        b[lb - 1] %= 1 << (Word::BITS - 7);
        if a[la - 1] == 0 {
            a[la - 1] = 1;
        }
        if b[lb - 1] == 0 {
            b[lb - 1] = 1;
        }
        let mut want = vec![0 as Word; la + lb];
        {
            let mut alloc =
                crate::memory::MemoryAllocation::new(mul::memory_requirement_exact(la + lb, lb));
            let mut mem = alloc.memory();
            mul::multiply(&mut want, &a, &b, &mut mem);
        }
        let mut got = vec![0 as Word; la + lb];
        let mut alloc = crate::memory::MemoryAllocation::new(memory_requirement_exact(la, lb));
        let mut mem = alloc.memory();
        let carry = add_signed_mul(&mut got, crate::Sign::Positive, &a, &b, &mut mem);
        assert_eq!(carry, 0);
        assert_eq!(got, want);
    }
}

#[test]
fn test_mul_wrapped_fixed() {
    for (i, &(la, lb, cover)) in [(40usize, 30usize, 300usize), (600, 300, 700)]
        .iter()
        .enumerate()
    {
        let a = pattern_words(la, 0x005e_1fc0_c11c_0001u64.wrapping_add(i as u64));
        let b = pattern_words(lb, 0x005e_1fc0_c11c_0002u64.wrapping_add(i as u64));
        let plan = WrappedPlan::new(cover);
        let width = plan.width();
        assert!(width >= cover);
        let mut out = vec![0 as Word; width];
        {
            let mut alloc = crate::memory::MemoryAllocation::new(plan.memory_requirement());
            let mut mem = alloc.memory();
            plan.mul(&mut out, &a, &b, &mut mem);
        }
        let full = UBig::from_words(&a) * UBig::from_words(&b);
        let modulus = (UBig::from(1u32) << (W as usize * width)) - UBig::from(1u32);
        assert_eq!(UBig::from_words(&out), &full % &modulus);
    }
}

#[test]
fn test_ss_sqr_matches_scalar_fixed() {
    for (i, &n) in [40usize, 333].iter().enumerate() {
        let mut a = pattern_words(n, 0xd00d_0000_0000_0001u64.wrapping_add(i as u64 * 2));
        a[n - 1] %= 1 << (Word::BITS - 5);
        if a[n - 1] == 0 {
            a[n - 1] = 1;
        }
        let mut want = vec![0 as Word; 2 * n];
        {
            let mut alloc =
                crate::memory::MemoryAllocation::new(mul::memory_requirement_exact(2 * n, n));
            let mut mem = alloc.memory();
            mul::multiply(&mut want, &a, &a, &mut mem);
        }
        let mut got = vec![0 as Word; 2 * n];
        let mut alloc = crate::memory::MemoryAllocation::new(memory_requirement_sqr(n));
        let mut mem = alloc.memory();
        let carry = add_signed_sqr_same_len(&mut got, crate::Sign::Positive, &a, &mut mem);
        assert_eq!(carry, 0);
        assert_eq!(got, want);
    }
}

#[test]
fn test_ss_zero_operands() {
    let a = pattern_words(100, 0x0000_0000_0000_0007);
    let zero = vec![0 as Word; 100];
    let mut alloc = crate::memory::MemoryAllocation::new(memory_requirement_exact(100, 100));
    let mut mem = alloc.memory();
    let mut got = vec![9 as Word; 200];
    let carry = add_signed_mul(&mut got, crate::Sign::Positive, &a, &zero, &mut mem);
    assert_eq!(carry, 0);
    assert!(got.iter().all(|&v| v == 9));
    let carry = add_signed_mul(&mut got, crate::Sign::Positive, &zero, &zero, &mut mem);
    assert_eq!(carry, 0);
    assert!(got.iter().all(|&v| v == 9));
}

#[test]
fn test_ss_leading_zero_words_fixed() {
    for (i, &(la, lb, zeros)) in [(1000usize, 1000usize, 1usize), (5000, 4000, 7)]
        .iter()
        .enumerate()
    {
        let mut a = pattern_words(la, 0x1ead_0000_0000_0001u64.wrapping_add(i as u64 * 2));
        let mut b = pattern_words(lb, 0x1ead_0000_0000_0002u64.wrapping_add(i as u64 * 2));
        a[la - zeros..].fill(0);
        b[lb - zeros..].fill(0);
        let mut want = vec![0 as Word; la + lb];
        {
            let mut alloc =
                crate::memory::MemoryAllocation::new(mul::memory_requirement_exact(la + lb, lb));
            let mut mem = alloc.memory();
            mul::multiply(&mut want, &a, &b, &mut mem);
        }
        let mut alloc = crate::memory::MemoryAllocation::new(memory_requirement_exact(la, lb));
        let mut mem = alloc.memory();
        let mut got = vec![0 as Word; la + lb];
        let carry = add_signed_mul(&mut got, crate::Sign::Positive, &a, &b, &mut mem);
        assert_eq!((carry, got), (0, want));

        let mut want_sqr = vec![0 as Word; 2 * la];
        {
            let mut alloc =
                crate::memory::MemoryAllocation::new(mul::memory_requirement_exact(2 * la, la));
            let mut mem = alloc.memory();
            mul::multiply(&mut want_sqr, &a, &a, &mut mem);
        }
        let mut alloc = crate::memory::MemoryAllocation::new(memory_requirement_sqr(la));
        let mut mem = alloc.memory();
        let mut got = vec![0 as Word; 2 * la];
        let carry = add_signed_sqr_same_len(&mut got, crate::Sign::Positive, &a, &mut mem);
        assert_eq!((carry, got), (0, want_sqr));
    }
}
