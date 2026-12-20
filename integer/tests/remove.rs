use dashu_int::UBig;

mod helpers;

#[test]
fn test_remove() {
    let mut zero = ubig!(0);
    assert_eq!(zero.remove(&ubig!(0)), None);
    assert_eq!(zero.remove(&ubig!(1)), None);

    let mut one = ubig!(1);
    assert_eq!(one.remove(&ubig!(0)), None);
    assert_eq!(one.remove(&ubig!(1)), None);

    for i in 0..32 {
        for b in [ubig!(2), ubig!(3), ubig!(10), ubig!(16)] {
            let mut a = b.clone().pow(i) * 5u8;
            assert_eq!(a.remove(&b), Some(i));
            assert_eq!(a, ubig!(5));
        }
    }
}

/// `remove_word` is the single-word specialization of `remove` — they must agree for every
/// single-word factor.
#[test]
fn test_remove_word() {
    use dashu_int::Word;

    let mut zero = ubig!(0);
    assert_eq!(zero.remove_word(0), None);
    assert_eq!(zero.remove_word(1), None);

    let mut one = ubig!(1);
    assert_eq!(one.remove_word(0), None);
    assert_eq!(one.remove_word(1), None);

    for i in 0..32 {
        for b in [2u32, 3, 10, 16] {
            let b = b as Word;
            let mut a = UBig::from(b).pow(i) * 5u8;
            assert_eq!(a.remove_word(b), Some(i));
            assert_eq!(a, ubig!(5));
        }
    }
}

/// A multi-word factor still falls through to the general `remove` path (not delegated to
/// `remove_word`), and must agree with removing it as the exact cofactor.
#[test]
fn test_remove_multiword_factor() {
    let factor = ubig!(0x10000000000000000); // 2^64: multi-word on every Word width
    assert!(factor.as_words().len() > 1);

    let mut a = factor.clone().pow(3) * 5u8;
    assert_eq!(a.remove(&factor), Some(3));
    assert_eq!(a, ubig!(5));
}

/// `remove_word` agrees with `remove` with the base factor split into an odd
/// part and extra powers of two, across word patterns.
#[test]
fn test_remove_word_matches_remove_with_rest_and_twos() {
    for (d, i, rest, extra_twos) in [
        (2u8, 0usize, 1u8, 0usize),
        (2, 3, 5, 2),
        (3, 4, 7, 1),
        (5, 2, 11, 3),
        (7, 3, 1, 2),
        (10, 2, 5, 1),
        (12, 1, 7, 2),
        (16, 3, 11, 0),
        (25, 2, 5, 2),
    ] {
        let d_word = d as dashu_int::Word;
        let n = UBig::from(d_word).pow(i) * rest;
        let n = n << extra_twos;
        let mut a = n.clone();
        let exp_a = a.remove_word(d_word);
        let mut b = n;
        let exp_b = b.remove(&UBig::from(d_word));
        assert_eq!(exp_a, exp_b, "d={d} i={i} rest={rest} twos={extra_twos}");
        assert_eq!(a, b, "d={d} i={i} rest={rest} twos={extra_twos}");
    }
}

/// A not-divisible factor must leave the value unchanged (`remove_word` computes the quotient in
/// a scratch and only commits it on an exact division).
#[test]
fn test_remove_word_noop_when_not_divisible() {
    for n in [3u32, 7, 9, 11, 13, 25, 100, 1000] {
        for d in [2u8, 3, 5, 7, 10] {
            let d = d as dashu_int::Word;
            let original = UBig::from(n);
            let mut a = original.clone();
            if a.remove_word(d) == Some(0) {
                assert_eq!(a, original, "not-divisible must leave n unchanged: d={d} n={n}");
            }
        }
    }
}

/// Multi-word operands, including a pure power of two, a mixed factor, and a large odd factor.
#[test]
fn test_remove_word_large() {
    let n = UBig::from(10u8).pow(200);
    let mut a = n.clone();
    assert_eq!(a.remove_word(10), Some(200));
    assert_eq!(a, UBig::ONE);

    // 5^200 · 2^100 · 7: the odd factor's 2-valuation is irrelevant to it.
    let mut b = UBig::from(5u8).pow(200) * (UBig::ONE << 100) * 7u8;
    assert_eq!(b.remove_word(5), Some(200));
    assert_eq!(b, (UBig::ONE << 100) * 7u8);

    // A pure power of two.
    let mut c = (UBig::ONE << 1000) * 3u8;
    assert_eq!(c.remove_word(4), Some(500));
    assert_eq!(c, UBig::from(3u8));
}
