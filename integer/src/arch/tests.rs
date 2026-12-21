//! Consolidated unit tests for the architecture-specific primitives.

use super::add::{add_with_carry, sub_with_borrow};
use super::digits::{digit_chunk_raw_to_ascii, DIGIT_CHUNK_LEN};
use super::word::Word;
use crate::radix::DigitCase;

#[test]
fn add_with_carry_boundaries() {
    let m = Word::MAX;
    let cases = [
        (0, 0, 0, 0, 0),
        (1, 0, 0, 1, 0),
        (m, 0, 1, 0, 1),
        (0, m, 1, 0, 1),
        (m, m, 0, m.wrapping_sub(1), 1),
        (m, m, 1, m, 1),
        (m >> 1, m >> 1, 1, m, 0),
    ];
    for (a, b, carry, low, high) in cases {
        assert_eq!(add_with_carry(a, b, carry), (low, high), "add {a:#x}+{b:#x}+{carry}");
    }
}

#[test]
fn sub_with_borrow_boundaries() {
    let m = Word::MAX;
    let cases = [
        (0, 0, 0, 0, 0),
        (0, 0, 1, m, 1),
        (0, m, 0, 1, 1),
        (0, m, 1, 0, 1),
        (1, 2, 0, m, 1),
        (m, m, 0, 0, 0),
        (m, m, 1, m, 1),
        (m >> 1, m, 0, (m >> 1).wrapping_sub(m), 1),
    ];
    for (a, b, borrow, low, high) in cases {
        assert_eq!(sub_with_borrow(a, b, borrow), (low, high), "sub {a:#x}-{b:#x}-{borrow}");
    }
}

fn expected_ascii(digit: u8, case: DigitCase) -> u8 {
    let offset = if digit < 10 { 0 } else { case as u8 };
    b'0' + digit + offset
}

#[test]
fn raw_to_ascii_boundary_digits() {
    for (case, digits) in [
        (DigitCase::NoLetters, &[0u8, 9][..]),
        (DigitCase::Lower, &[0, 9, 10, 15][..]),
        (DigitCase::Upper, &[0, 9, 10, 15][..]),
    ] {
        for &d in digits {
            let mut chunk = [d; DIGIT_CHUNK_LEN];
            digit_chunk_raw_to_ascii(&mut chunk, case);
            for (i, &out) in chunk.iter().enumerate() {
                assert_eq!(out, expected_ascii(d, case), "byte {i}, digit {d}");
            }
        }
    }
}

#[test]
fn raw_to_ascii_mixed_chunk() {
    let digits = [0u8, 1, 9, 10, 11, 15, 0, 7];
    let mut chunk = [0u8; DIGIT_CHUNK_LEN];
    for (i, b) in chunk.iter_mut().enumerate() {
        *b = digits[i % digits.len()];
    }
    digit_chunk_raw_to_ascii(&mut chunk, DigitCase::Lower);
    for (i, &out) in chunk.iter().enumerate() {
        assert_eq!(out, expected_ascii(digits[i % digits.len()], DigitCase::Lower), "byte {i}");
    }
}
