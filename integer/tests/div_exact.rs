//! Integration tests for exact division and divisibility (`DivExact`, `DivExactAssign`,
//! `UBig::div_exact`, `is_multiple_of`, and `is_multiple_of_const`).

use dashu_base::{DivExact, DivExactAssign, DivRem, Sign};
use dashu_int::{DoubleWord, IBig, UBig, Word};

mod helpers;

#[test]
fn test_div_exact_zero_large_divisor() {
    for divisor in [
        UBig::from_words(&[0, 0, 1]),
        UBig::from_words(&[Word::MAX, Word::MAX, 1]),
        UBig::from_words(&[2, 0, 1, 1]),
    ] {
        assert_eq!(UBig::ZERO.div_exact(divisor.clone(), &()), Some(UBig::ZERO));
        assert_eq!((&UBig::ZERO).div_exact(divisor.clone(), &()), Some(UBig::ZERO));
        assert!(UBig::ZERO.is_multiple_of(&divisor));
        let mut zero = UBig::ZERO;
        assert!(zero.div_exact_assign(divisor.clone(), &()));
        assert_eq!(zero, UBig::ZERO);
        let mut one = UBig::ONE;
        assert!(!one.div_exact_assign(divisor.clone(), &()));
        assert_eq!(one, UBig::ONE);
        assert!(!one.is_multiple_of(&divisor));

        for sign in [Sign::Positive, Sign::Negative] {
            let divisor = IBig::from_parts(sign, divisor.clone());
            assert_eq!(IBig::ZERO.div_exact(divisor.clone(), &()), Some(IBig::ZERO));
            assert_eq!((&IBig::ZERO).div_exact(divisor.clone(), &()), Some(IBig::ZERO));
            assert!(IBig::ZERO.is_multiple_of(&divisor));
            let mut zero = IBig::ZERO;
            assert!(zero.div_exact_assign(divisor, &()));
            assert_eq!(zero, IBig::ZERO);
            assert_eq!(zero.sign(), Sign::Positive);
        }
    }
}

/// `div_exact_assign` with a single-word divisor must agree with the general division: exact
/// (with the quotient in `n`) when `d | n` (here `n = d^i·rest` with `i ≥ 1`), leaving `n`
/// unchanged otherwise.
#[test]
fn test_div_exact_assign_matches_div() {
    for d in [2u16, 3, 5, 7, 10, 12, 16, 25, 255, 1001] {
        let d = d as Word;
        for i in [1usize, 2, 5] {
            for rest in [1u8, 5, 7, 11] {
                let n = UBig::from(d).pow(i) * rest;
                let want = &n / UBig::from_word(d);
                let mut got = n;
                assert!(got.div_exact_assign(d as DoubleWord, &()), "d={d} i={i} rest={rest}");
                assert_eq!(got, want, "d={d} i={i} rest={rest}");
            }
        }
        // a value not divisible by d (and not a multiple of its prime factors) stays unchanged
        let mut n = UBig::from(d).pow(2) + 1u8;
        let before = n.clone();
        assert!(!n.div_exact_assign(d as DoubleWord, &()), "d={d}");
        assert_eq!(n, before, "d={d}");
    }
}

/// `div_exact` must agree with `div_rem` for single-word, double-word, and multi-word divisors
/// (odd and even), and return `None` for non-divisible cases.
#[test]
fn test_div_exact_matches_div() {
    // single- and double-word divisors
    for d in [
        UBig::from(10u8).pow(8), // single word on 64-bit
        (UBig::ONE << 64) + 3u8, // double word on 64-bit (odd)
        (UBig::ONE << 70) * 5u8, // double word on 64-bit (even)
    ] {
        for i in 1..6usize {
            let n = d.clone().pow(i) * 7u8;
            let (q, r) = (&n).div_rem(&d);
            assert!(r.is_zero(), "d={d:?} i={i}");
            assert_eq!(n.clone().div_exact(d.clone(), &()), Some(q), "d={d:?} i={i}");
        }
        let n = d.clone().pow(2) + 1u8;
        assert_eq!(n.div_exact(d, &()), None, "d must not divide d^2+1");
    }

    // multi-word divisors
    let big = UBig::from(10u8).pow(50);
    for (a, b) in [
        (UBig::from(10u8).pow(80) * 7u8, UBig::from(10u8).pow(80)),
        (big.clone() * UBig::from(13u8), big.clone()),
        (UBig::from(2u8).pow(300) * 3u8, UBig::from(8u8)),
    ] {
        let (q, r) = (&a).div_rem(&b);
        assert_eq!(a.div_exact(b, &()), if r.is_zero() { Some(q) } else { None });
    }
    // not divisible → None (single- and multi-word divisors)
    assert_eq!(UBig::from(7u8).div_exact(3u8, &()), None);
    assert_eq!(UBig::from(7u8).div_exact(UBig::from(3u8), &()), None);
    assert_eq!(UBig::from(7u8).div_exact(big, &()), None);
}

/// `div_exact_assign` with a double-word divisor. The divisors are built relative to the word
/// size so they need two words on every platform: `Word::MAX²` is just below
/// `DoubleWord::MAX`, so it (and its neighbours) always span two words.
#[test]
fn test_div_exact_assign_dword() {
    let word = Word::MAX as DoubleWord;
    let base = word * word; // Word::MAX² (odd)
    for d in [
        base + 2,                                           // odd double word
        base + 3,                                           // even double word
        (1 as DoubleWord) << (2 * Word::BITS as usize - 1), // power of two
    ] {
        let d_ubig = UBig::from_dword(d);
        for i in 1..6usize {
            let n = d_ubig.clone().pow(i) * 7u8;
            let want = &n / &d_ubig;
            let mut got = n;
            assert!(got.div_exact_assign(d, &()), "d={d:?} i={i}");
            assert_eq!(got, want, "d={d:?} i={i}");
        }
        let mut n = d_ubig.clone().pow(2) + 1u8;
        let before = n.clone();
        assert!(!n.div_exact_assign(d, &()), "d={d:?}");
        assert_eq!(n, before, "d={d:?}");
    }
}

/// The `DivExact`/`DivExactAssign` trait impls: primitive divisors (including one wider than
/// `Word`, which falls back to the `UBig` divisor path) and the in-place assign form.
#[test]
fn test_div_exact_trait_impls() {
    // UBig ÷ UBig
    let a = UBig::from(10u8).pow(8) * 7u8;
    assert_eq!(a.clone().div_exact(UBig::from(10u8).pow(8), &()), Some(UBig::from(7u8)));
    assert_eq!(a.div_exact(UBig::from(3u8), &()), None);

    // UBig ÷ primitives — any width, including one that overflows Word (u128 on 64-bit Word)
    assert_eq!(UBig::from(10u8).pow(8).div_exact(10u8, &()), Some(UBig::from(10u8).pow(7)));
    assert_eq!(UBig::from(10u8).pow(8).div_exact(10u32, &()), Some(UBig::from(10u8).pow(7)));
    assert_eq!(UBig::from(10u8).pow(8).div_exact(10u128, &()), Some(UBig::from(10u8).pow(7)));
    let wide = 1u128 << 100; // > Word::MAX on any current platform
    assert_eq!(UBig::from(10u8).pow(8).div_exact(wide, &()), None);
    assert_eq!(UBig::from(wide).div_exact(1u128, &()), Some(UBig::from(wide)));

    // DivExactAssign with a primitive (in place)
    let mut b = UBig::from(10u8).pow(8) * 7u8;
    assert!(b.div_exact_assign(10u8, &()));
    assert_eq!(b, UBig::from(10u8).pow(7) * 7u8);
    assert!(!b.div_exact_assign(3u8, &())); // not divisible → unchanged
    assert_eq!(b, UBig::from(10u8).pow(7) * 7u8);

    // DivExactAssign with a multi-word divisor, unchanged on failure
    let d = UBig::from(10u8).pow(50);
    let mut c = d.clone().pow(2) * 7u8;
    assert!(c.div_exact_assign(d.clone(), &()));
    assert_eq!(c, &d * 7u8);
    let mut c = d.clone().pow(2) * 7u8;
    let before = c.clone();
    assert!(!c.div_exact_assign(d.clone() + 1u8, &()));
    assert_eq!(c, before);

    // reference receiver keeps the dividend borrowable
    let ref_a = UBig::from(10u8).pow(8) * 7u8;
    assert_eq!((&ref_a).div_exact(UBig::from(10u8).pow(8), &()), Some(UBig::from(7u8)));
    assert_eq!((&ref_a).div_exact(UBig::from(3u8), &()), None);
    assert_eq!(ref_a, UBig::from(10u8).pow(8) * 7u8); // unchanged
}

/// The `DivExact`/`DivExactAssign` trait impls for `IBig`: sign-aware exact division, primitive
/// divisors (unsigned and signed), and the in-place form.
#[test]
fn test_div_exact_ibig() {
    // IBig ÷ IBig
    let a = IBig::from(10u8).pow(8) * 7u8;
    assert_eq!(a.clone().div_exact(IBig::from(10u8).pow(8), &()), Some(IBig::from(7u8)));
    assert_eq!(a.div_exact(IBig::from(3u8), &()), None);
    // signs: quotient sign is the product of the operands' signs
    assert_eq!(IBig::from(-14i32).div_exact(IBig::from(7i32), &()), Some(IBig::from(-2i32)));
    assert_eq!(IBig::from(14i32).div_exact(IBig::from(-7i32), &()), Some(IBig::from(-2i32)));
    assert_eq!(IBig::from(-14i32).div_exact(IBig::from(-7i32), &()), Some(IBig::from(2i32)));

    // reference receiver keeps the dividend borrowable
    let ref_a = IBig::from(10u8).pow(8) * 7u8;
    assert_eq!((&ref_a).div_exact(IBig::from(10u8).pow(8), &()), Some(IBig::from(7u8)));
    assert_eq!((&ref_a).div_exact(IBig::from(3u8), &()), None);
    assert_eq!(ref_a, IBig::from(10u8).pow(8) * 7u8); // unchanged

    // primitive divisors
    assert_eq!(IBig::from(10u8).pow(8).div_exact(10u8, &()), Some(IBig::from(10u8).pow(7)));
    assert_eq!(IBig::from(-20i32).div_exact(5i32, &()), Some(IBig::from(-4i32)));
    assert_eq!(IBig::from(20i32).div_exact(-5i32, &()), Some(IBig::from(-4i32)));
    assert_eq!(IBig::from(20i32).div_exact(7i32, &()), None);

    // DivExactAssign
    let mut b = IBig::from(10u8).pow(8) * 7u8;
    assert!(b.div_exact_assign(IBig::from(10u8).pow(8), &()));
    assert_eq!(b, IBig::from(7u8));
    assert!(!b.div_exact_assign(3u8, &())); // unchanged on failure
    assert_eq!(b, IBig::from(7u8));
    assert!(b.div_exact_assign(-7i32, &()));
    assert_eq!(b, IBig::from(-1i32));
}

/// `is_multiple_of` must agree with the remainder check for single-word, double-word, and
/// multi-word divisors (odd, even, and power-of-two).
#[test]
fn test_is_multiple_of_matches_rem() {
    // single-word divisors (via the read-only Hensel test)
    for d in [2u16, 3, 5, 7, 10, 12, 16, 25, 255] {
        let d = d as Word;
        for i in [1usize, 2, 5] {
            for rest in [1u8, 5, 7, 11] {
                let n = UBig::from(d).pow(i) * rest;
                let want = (&n % UBig::from_word(d)).is_zero();
                assert_eq!(n.is_multiple_of(&UBig::from_word(d)), want, "d={d} i={i} rest={rest}");
            }
        }
    }

    // double-word divisors
    for d in [
        (UBig::ONE << 64) + 3u8,
        (UBig::ONE << 70) * 5u8,
        UBig::ONE << 100,
    ] {
        for i in [1usize, 3] {
            let n = d.clone().pow(i) * 7u8;
            let want = (&n % &d).is_zero();
            assert_eq!(n.is_multiple_of(&d), want, "d={d:?} i={i}");
        }
        let n = d.clone().pow(2) + 1u8;
        assert!(!n.is_multiple_of(&d));
    }

    // multi-word divisors
    let d = (UBig::ONE << 200) + 1u8;
    for i in [1usize, 2, 4] {
        let n = d.clone().pow(i) * 11u8;
        let want = (&n % &d).is_zero();
        assert_eq!(n.is_multiple_of(&d), want, "i={i}");
    }
    assert!(!(d.clone().pow(2) + 2u8).is_multiple_of(&d));
}

/// The `const` divisibility test agrees with the remainder for both word and dword divisors.
#[test]
fn test_is_multiple_of_const_matches_rem() {
    for (n, d) in [
        (UBig::from(24u8), 6u8),
        (UBig::from(24u8), 7u8),
        (UBig::from(10u8).pow(8), 10u8),
        (UBig::from(10u8).pow(8), 3u8),
    ] {
        assert_eq!(
            n.is_multiple_of_const(d as DoubleWord),
            (&n % UBig::from_word(d as Word)).is_zero()
        );
    }
}
