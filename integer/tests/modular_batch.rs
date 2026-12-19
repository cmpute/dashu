//! Batch inversion (`invert_batch`) against the per-element inverse and the exact gcd,
//! for the Barrett backend, with the Montgomery backend cross-checked against it.

mod helpers;

use dashu_int::UBig;
use helpers::{check_batch_barrett, cross_check_batch_monty};

/// Moduli across the Single, Double and Large representations: the zero ring, even and odd,
/// prime and composite, single- and double-word, and multi-word.
fn moduli() -> Vec<UBig> {
    vec![
        UBig::ONE,                                     // the zero ring
        UBig::from(2u8),                               // even, single word
        UBig::from(6u8),                               // even composite
        UBig::from(30u8),                              // even, several small factors
        UBig::from(100u8),                             // even, with a normalization shift
        UBig::from(103u8),                             // odd prime
        UBig::from(0x1234_5679u32),                    // odd composite, single word
        UBig::from(u64::MAX),                          // single word on 64-bit, double on 32-bit
        UBig::from(u128::MAX),                         // double word on 64-bit, large on 32-bit
        (UBig::from(2u8).pow(127) - UBig::ONE) * 3u32, // odd composite, multi-word
        UBig::from(2u8).pow(521) - UBig::ONE,          // the Mersenne prime M521
    ]
}

/// A spread of values with units, zeros and elements sharing factors with the modulus,
/// including values above the modulus (which reduce wrap).
fn values(m: &UBig) -> Vec<UBig> {
    let mut vs = vec![UBig::ZERO, UBig::ONE, UBig::from(2u8), UBig::from(7u8)];
    if m > &UBig::ONE {
        vs.push(m - UBig::ONE);
    }
    if m > &UBig::from(2u8) {
        vs.push(m - UBig::from(2u8));
    }
    vs.push(m * 2u32); // wraps to the zero element
    vs.push(m * 2u32 + UBig::from(3u8)); // wraps to 3
    vs
}

#[test]
fn batch_answers_like_per_element() {
    for m in moduli() {
        let xs = values(&m);
        check_batch_barrett(&m, &xs);
        cross_check_batch_monty(&m, &xs);
    }
}

/// A non-invertible total product without a zero element, and one bad element at every
/// position of an otherwise good batch.
#[test]
fn batch_recovery_shapes() {
    // 2 · 3 = 6 ≡ 0 (mod 6): the bisection must land on both leaves
    check_batch_barrett(&UBig::from(6u8), &[UBig::from(2u8), UBig::from(3u8)]);
    // 5 · 3 = 15 ≡ 0 (mod 15), for Montgomery
    cross_check_batch_monty(&UBig::from(15u8), &[UBig::from(5u8), UBig::from(3u8)]);

    // 10 shares the factor 10 with 30; the units around it invert regardless of the
    // position of the bad element
    let units = [7u8, 11, 13, 17];
    for pos in 0..=units.len() {
        let mut xs = Vec::new();
        for (i, u) in units.iter().enumerate() {
            if i == pos {
                xs.push(UBig::from(10u8));
            }
            xs.push(UBig::from(*u));
        }
        if pos == units.len() {
            xs.push(UBig::from(10u8));
        }
        check_batch_barrett(&UBig::from(30u8), &xs);
    }

    // the same shape under Montgomery, where 10 shares the factor 5 with 15
    let units = [7u8, 11, 13, 14];
    for pos in 0..=units.len() {
        let mut xs = Vec::new();
        for (i, u) in units.iter().enumerate() {
            if i == pos {
                xs.push(UBig::from(10u8));
            }
            xs.push(UBig::from(*u));
        }
        if pos == units.len() {
            xs.push(UBig::from(10u8));
        }
        cross_check_batch_monty(&UBig::from(15u8), &xs);
    }
}

/// A larger deterministic batch over the Mersenne prime M521, where every nonzero residue
/// is a unit: the batch of 128 elements must agree with the per-element inverses exactly.
#[test]
fn batch_large_k_deterministic() {
    let m = UBig::from(2u8).pow(521) - UBig::ONE;
    let mut x = UBig::from(3u8);
    let mut xs = Vec::new();
    for _ in 0..128 {
        xs.push(x.clone());
        x = (&x * 65539u32 + UBig::from(11u8)) % &m;
    }
    check_batch_barrett(&m, &xs);
    cross_check_batch_monty(&m, &xs);
}
