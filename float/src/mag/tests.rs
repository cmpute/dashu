use super::*;
use core::cmp::Ordering::*;

/// A `Mag` as an exact dyadic `(numerator, power-of-two exponent)`.
fn dy(m: &Mag) -> (IBig, i128) {
    (IBig::from(m.man), m.exp - Word::BITS as i128)
}
fn dyi(n: IBig) -> (IBig, i128) {
    (n, 0)
}
/// Exact comparison of two dyadics.
fn dycmp(a: (IBig, i128), b: (IBig, i128)) -> Ordering {
    if a.1 == b.1 {
        a.0.cmp(&b.0)
    } else {
        let lo = a.1.min(b.1);
        (a.0 << (a.1 - lo) as usize).cmp(&(b.0 << (b.1 - lo) as usize))
    }
}
/// Every finite nonzero `Mag` in the arguments has its top significand bit set.
fn assert_normalized(ms: &[&Mag]) {
    for m in ms {
        if !m.is_special() {
            assert!(m.man >= MAG_ONE_HALF, "{m:?} not normalized");
        }
    }
}

#[test]
fn sentinels_and_ordering() {
    assert!(Mag::ZERO.is_zero() && !Mag::ZERO.is_infinite());
    assert!(Mag::INFINITY.is_infinite() && !Mag::INFINITY.is_zero());
    assert!(Mag::ONE == Mag::from_word(1));
    assert!(Mag::ZERO < Mag::ONE && Mag::ONE < Mag::INFINITY);
    assert_eq!(Mag::from_pow2(0), Mag::ONE);
}

#[test]
fn from_word_and_pow2_are_exact() {
    for x in [1u64, 2, 3, 7, 1 << 32, (1 << 63) + 1, u64::MAX] {
        let x = x as Word;
        assert_eq!(dycmp(dy(&Mag::from_word(x)), dyi(IBig::from(x))), Equal, "{x}");
    }
    for e in [-100isize, -1, 0, 1, 63, 100] {
        assert_eq!(dycmp(dy(&Mag::from_pow2(e)), (IBig::ONE, e as i128)), Equal, "2^{e}");
    }
    // the `i128` exponent spans the whole `isize` input range and saturates only at its limit
    assert!(!Mag::from_pow2(isize::MAX).is_infinite());
    assert!(!Mag::from_pow2(isize::MIN + 1).is_infinite());
    assert!(Mag::from_pow2_stored(i128::MAX).is_infinite());
    assert_normalized(&[&Mag::from_word(3), &Mag::from_pow2(-5)]);
}

#[test]
fn add_sub_mul_round_up() {
    let (a, b) = (Mag::from_word(3), Mag::from_word(5));
    let tiny = Mag::from_word(1).mul_pow2(-80);
    // exact: 3 + 5 = 8 ≤ add, add ≤ exact + one Mag-ulp
    assert!(dycmp(dy(&a.add(&b)), dyi(8.into())) != Less);
    assert!(dycmp(dy(&a.mul(&b)), dyi(15.into())) != Less);
    assert!(dycmp(dy(&a.mul_down(&b)), dyi(15.into())) != Greater);
    let d = b.sub_down(&a); // lower bound of 5 − 3 = 2
    assert!(dycmp(dy(&d), dyi(2.into())) != Greater);
    assert!(a.sub_down(&b).is_zero()); // floors at zero
    let s = a.sub_down(&tiny); // far below one ulp: stays in (1, a]
    assert!(dycmp(dy(&s), dy(&a)) != Greater && dycmp(dy(&s), dyi(1.into())) != Less);
    assert!(Mag::ZERO.mul(&Mag::INFINITY).is_zero());
    assert!(a.div(&Mag::ZERO).is_infinite() && Mag::ZERO.div(&a).is_zero());
    // far-apart exponents: the smaller operand is absorbed into one ulp
    let big = Mag::from_pow2(100);
    assert!(dycmp(dy(&big.add(&a)), dy(&big)) == Greater);
    assert!(dycmp(dy(&big.add(&a)), dy(&big.mul2())) == Less);
    assert_normalized(&[&a.add(&b), &a.mul(&b), &d, &big.add(&a)]);
}

#[test]
fn div_rounds_up() {
    let (a, b) = (Mag::from_word(7), Mag::from_word(3));
    let q = a.div(&b);
    let ((qm, qe), (bm, be)) = (dy(&q), dy(&b));
    assert!(dycmp((qm * bm, qe + be), dyi(7.into())) != Less); // q·b ≥ a
    assert!(dycmp(dy(&q), dyi(4.into())) == Less); // 7/3 = 2.33: q < 4
}

#[test]
fn from_int_rounds_up_at_width() {
    let small = IBig::from(12345u32);
    assert_eq!(dycmp(dy(&Mag::from_int(&small)), dyi(small.clone())), Equal);
    let two_words = (IBig::ONE << (Word::BITS as usize + 37)) + IBig::from(0xdeadbeefu32);
    let m = Mag::from_int(&two_words);
    assert!(dycmp(dy(&m), dyi(two_words.clone())) != Less);
    assert_eq!(m.exp, (Word::BITS as i128) + 38); // bit length preserved
    let three_words = (IBig::ONE << (2 * Word::BITS as usize + 1)) - IBig::ONE;
    let m3 = Mag::from_int(&three_words);
    assert!(dycmp(dy(&m3), dyi(three_words.clone())) != Less);
    assert_normalized(&[&m, &m3]);
}

#[test]
fn from_repr_brackets_base2() {
    let sig = (IBig::ONE << (Word::BITS as usize + 37)) + IBig::from(0xdeadbeefu32);
    for e in [-200isize, -3, 0, 5, 137] {
        let r = Repr::<2>::new(sig.clone(), e);
        let exact = (sig.clone(), e as i128);
        assert!(dycmp(dy(&Mag::from_repr(&r)), exact.clone()) != Less, "from_repr({e})");
        assert!(dycmp(dy(&Mag::from_repr_lower(&r)), exact) != Greater, "lower({e})");
    }
    // exact when the significand fits a Word (any width)
    let s = IBig::from(0x1234u32);
    let r = Repr::<2>::new(s.clone(), -20);
    assert_eq!(dycmp(dy(&Mag::from_repr(&r)), (s, -20i128)), Equal);
    assert!(Mag::from_repr(&Repr::<2>::zero()).is_zero());
    assert!(Mag::from_repr(&Repr::<2>::infinity()).is_infinite());
    assert!(Mag::from_repr_lower(&Repr::<2>::infinity()).is_infinite());
}

#[test]
fn from_repr_brackets_base10() {
    let sig = IBig::from(123456789u32);
    for e in [-40isize, -7, 0, 9] {
        let r = Repr::<10>::new(sig.clone(), e);
        let pow = IBig::from(dashu_int::UBig::from(10u8).pow(e.unsigned_abs()));
        let (um, ue) = dy(&Mag::from_repr(&r));
        let (lm, le) = dy(&Mag::from_repr_lower(&r));
        if e >= 0 {
            assert!(dycmp((um, ue), (sig.clone() * &pow, 0)) != Less, "up {e}");
            assert!(dycmp((lm, le), (sig.clone() * &pow, 0)) != Greater, "lo {e}");
        } else {
            assert!(dycmp((um * &pow, ue), dyi(sig.clone())) != Less, "up {e}");
            assert!(dycmp((lm * &pow, le), dyi(sig.clone())) != Greater, "lo {e}");
        }
    }
}

#[test]
fn exp_upper_bounds() {
    assert_eq!(Mag::ZERO.exp_upper(), Mag::ONE);
    let one = Mag::from_word(1);
    assert!(dycmp(dy(&one.exp_upper()), dyi(4.into())) != Less);
    assert!(dycmp(dy(&one.exp_upper()), dyi(5.into())) == Less);
    assert!(dycmp(dy(&Mag::from_pow2(-1).exp_upper()), dyi(2.into())) != Less);
    // small t: cover 1 + t and stay within 1 + 2t + one Mag-ulp
    let t = Mag::from_pow2(-30);
    let (bm, be) = dy(&t.exp_upper());
    assert!(dycmp((bm.clone(), be + 30), dyi((IBig::ONE << 30) + 1)) != Less);
    let bits = Word::BITS as isize;
    let s = (bits + 29) as usize;
    let rhs = (IBig::ONE << s) + (IBig::ONE << (s - 29)) + (IBig::ONE << (s - bits as usize + 1));
    assert!(dycmp((bm, be + s as i128), (rhs, 0i128)) != Greater);
    assert!(Mag::from_pow2(3).exp_upper() >= Mag::from_pow2(1).exp_upper());
    assert!(Mag::INFINITY.exp_upper().is_infinite());
    assert!(Mag::from_pow2(1000).exp_upper().is_infinite());
}

#[test]
fn to_repr_base2_is_exact() {
    assert_eq!(Mag::ZERO.to_repr::<2>(), Repr::<2>::zero());
    assert_eq!(Mag::INFINITY.to_repr::<2>(), Repr::<2>::infinity());
    assert_eq!(Mag::from_word(7).to_repr::<2>(), Repr::<2>::new(IBig::from(7u8), 0));
    assert_eq!(Mag::from_pow2(-100).to_repr::<2>(), Repr::<2>::new(IBig::ONE, -100));
    let m = Mag::from_word(3);
    let r = m.to_repr::<2>();
    assert_eq!(dycmp((r.significand().clone(), r.exponent() as i128), dy(&m)), Equal);
}

mod bounds;
