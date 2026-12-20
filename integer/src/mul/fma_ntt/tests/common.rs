use super::*;
use crate::arch::word::Word;
use crate::memory::MemoryAllocation;
#[cfg(not(feature = "std"))]
use alloc::vec;
#[cfg(not(feature = "std"))]
use alloc::vec::Vec;

/// Reference schoolbook product as little-endian 64-bit digits.
pub(super) fn schoolbook_mul(a: &[Word], b: &[Word]) -> Vec<u128> {
    const MASK: u128 = u64::MAX as u128;
    let mut out = vec![0u128; a.len() + b.len()];
    for (i, &x) in a.iter().enumerate() {
        let mut carry: u128 = 0;
        for (j, &y) in b.iter().enumerate() {
            let prod = u128::from(x) * u128::from(y);
            let cur = out[i + j] + (prod & MASK) + carry;
            out[i + j] = cur & MASK;
            carry = (prod >> 64) + (cur >> 64);
        }
        let mut k = i + b.len();
        loop {
            let sum = out[k] + carry;
            out[k] = sum & MASK;
            carry = sum >> 64;
            if carry == 0 {
                break;
            }
            k += 1;
        }
    }
    out
}

pub(super) fn schoolbook_sqr(a: &[Word]) -> Vec<u128> {
    schoolbook_mul(a, a)
}

pub(super) fn words_from_digits(digits: &[u128]) -> Vec<Word> {
    digits
        .iter()
        .map(|&d| {
            debug_assert!(d <= u64::MAX as u128);
            d as u64
        })
        .collect()
}

/// Fixed dense operand pattern with a nonzero top word.
pub(super) fn pattern_words(len: usize, step: u64) -> Vec<Word> {
    (0..len)
        .map(|i| {
            let w = (i as u64 + 1).wrapping_mul(step).wrapping_add(i as u64) as Word;
            if i + 1 == len && w == 0 {
                1
            } else {
                w
            }
        })
        .collect()
}

/// Fixed pseudo-random-looking word sequence.
pub(super) fn fixed_word(index: u64, salt: u64) -> Word {
    index
        .wrapping_mul(0x9E37_79B9_7F4A_7C15)
        .rotate_left(17)
        .wrapping_add(salt.wrapping_mul(0xC2B2_AE3D_27D4_EB4F))
}

pub(super) fn run_mul(a: &[Word], b: &[Word]) -> Vec<Word> {
    let plan = plan(a.len(), b.len(), Op::Mul).expect("plan expected feasible");
    let layout = memory_requirement(a.len(), b.len(), Op::Mul).expect("budget");
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut c = vec![0 as Word; a.len() + b.len()];
    let carry = add_signed_product(&mut c, Sign::Positive, a, b, &plan, &mut memory);
    assert_eq!(carry, 0);
    c
}

pub(super) fn run_sqr(a: &[Word]) -> Vec<Word> {
    let plan = plan(a.len(), a.len(), Op::Sqr).expect("plan expected feasible");
    let layout = memory_requirement(a.len(), a.len(), Op::Sqr).expect("budget");
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut out = vec![0 as Word; 2 * a.len()];
    let carry = square_into_zeroed(&mut out, a, &plan, &mut memory);
    assert_eq!(carry, 0);
    out
}
