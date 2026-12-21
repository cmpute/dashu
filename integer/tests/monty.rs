//! Cross-validation of the Montgomery (`monty`) module against the Barrett-style
//! `modular::Reduced` implementation.

mod helpers;

use dashu_int::{fast_div::ConstDivisor, monty::MontgomeryRepr, UBig, Word};

/// A spread of odd moduli exercising the Single, Double and Large code paths.
fn moduli() -> Vec<UBig> {
    vec![
        ubig!(3),
        ubig!(101),
        ubig!(0x1234_5679),
        UBig::from(u64::MAX),          // single word on 64-bit, double on 32-bit
        UBig::from(u128::MAX),         // double word on 64-bit, large on 32-bit
        ubig!(2).pow(127) - UBig::ONE, // Mersenne prime M127
        ubig!(2).pow(521) - UBig::ONE, // Mersenne prime M521 (multi-word)
        ubig!(2).pow(607) - UBig::ONE, // Mersenne prime M607 (multi-word)
        (ubig!(2).pow(333) / 3u8) | UBig::ONE, // an arbitrary large odd modulus
    ]
}

/// Representative input values for a given modulus (some smaller, some larger than `m`).
fn values(m: &UBig) -> Vec<UBig> {
    vec![
        UBig::ZERO,
        UBig::ONE,
        ubig!(2),
        ubig!(7),
        ubig!(123),
        m.clone() - UBig::ONE,
        m.clone() - ubig!(2),
        m.clone() + ubig!(5), // larger than m (reduce must wrap)
        m.clone() * 2u32 + ubig!(3),
    ]
}

#[test]
fn cross_check_mul_sqr_add_sub() {
    for m in moduli() {
        let monty = MontgomeryRepr::new(m.clone());
        let barrett = ConstDivisor::new(m.clone());
        let vs = values(&m);

        for a in &vs {
            for b in &vs {
                let ma = monty.reduce(a.clone());
                let mb = monty.reduce(b.clone());
                let ba = barrett.reduce(a.clone());
                let bb = barrett.reduce(b.clone());

                assert_eq!((&ma * &mb).residue(), (&ba * &bb).residue(), "mul {a} {b} mod {m}");
                assert_eq!((&ma + &mb).residue(), (&ba + &bb).residue(), "add {a} {b} mod {m}");
                assert_eq!((&ma - &mb).residue(), (&ba - &bb).residue(), "sub {a} {b} mod {m}");
            }
            // squaring, negation, doubling
            let ma = monty.reduce(a.clone());
            let ba = barrett.reduce(a.clone());
            assert_eq!(ma.sqr().residue(), ba.sqr().residue(), "sqr {a} mod {m}");
            assert_eq!((-&ma).residue(), (-&ba).residue(), "neg {a} mod {m}");
            assert_eq!(ma.clone().dbl().residue(), ba.clone().dbl().residue(), "dbl {a} mod {m}");
        }
    }
}

#[test]
fn cross_check_pow() {
    let exponents = [UBig::ZERO, UBig::ONE, ubig!(2), ubig!(3), ubig!(50)];
    for m in moduli() {
        let monty = MontgomeryRepr::new(m.clone());
        let barrett = ConstDivisor::new(m.clone());
        for a in values(&m) {
            for e in &exponents {
                let ma = monty.reduce(a.clone());
                let ba = barrett.reduce(a.clone());
                assert_eq!(ma.pow(e).residue(), ba.pow(e).residue(), "pow {a}^{e} mod {m}");
            }
        }
    }
}

#[test]
fn cross_check_inv() {
    for m in moduli() {
        let monty = MontgomeryRepr::new(m.clone());
        let barrett = ConstDivisor::new(m.clone());
        for a in values(&m) {
            let ma = monty.reduce(a.clone());
            let ba = barrett.reduce(a.clone());
            match (ma.inv(), ba.inv()) {
                (Some(mi), Some(bi)) => {
                    assert_eq!(mi.residue(), bi.residue(), "inv {a} mod {m}");
                    // a * a^{-1} == 1
                    let one = monty.reduce(1u8);
                    assert_eq!((&ma * &mi).residue(), one.residue(), "inv product {a} mod {m}");
                }
                (None, None) => {}
                (mi, bi) => {
                    panic!("inv existence mismatch for {a} mod {m}: monty={mi:?} barrett={bi:?}")
                }
            }
        }
    }
}

#[test]
fn fermat_little_theorem() {
    // For a prime p and gcd(a, p) = 1: a^(p-1) == 1 (mod p).
    for p in [ubig!(2).pow(127) - UBig::ONE, ubig!(2).pow(607) - UBig::ONE] {
        let ring = MontgomeryRepr::new(p.clone());
        for a in [ubig!(2), ubig!(123), ubig!(0xdeadbeef)] {
            let ma = ring.reduce(a.clone());
            let result = ma.pow(&(p.clone() - UBig::ONE)).residue();
            assert_eq!(result, UBig::ONE, "Fermat failed for {a} mod {p}");
        }
    }
}

#[test]
fn round_trip_residue() {
    for m in moduli() {
        let ring = MontgomeryRepr::new(m.clone());
        for a in values(&m) {
            let expected = &a % &m;
            assert_eq!(ring.reduce(a.clone()).residue(), expected, "round-trip {a} mod {m}");
        }
    }
}

#[test]
fn is_zero() {
    use dashu_int::IBig;
    // One modulus per size class on every word size: 3 and 101 fit a word, 2^31 + 1 needs two
    // 16-bit words, 2^64 - 1 needs two 32-bit words, 2^96 + 1 needs two 64-bit words, and
    // 2^160 + 1 needs at least three words even with 64-bit words.
    let k = ubig!(0x1234_5679).pow(19);
    for m in [
        ubig!(3),
        ubig!(101),
        ubig!(0x8000_0001),
        UBig::from(u64::MAX),
        (UBig::ONE << 96) + UBig::ONE,
        (UBig::ONE << 160) + UBig::ONE,
    ] {
        let ring = MontgomeryRepr::new(m.clone());
        let values = [
            UBig::ZERO,
            UBig::ONE,
            ubig!(2),
            ubig!(7),
            &m - UBig::ONE,
            m.clone(),
            &m + UBig::ONE,
            m.clone() * 2u8 + UBig::ONE,
            &m * &k + UBig::ONE,
        ];
        for v in values {
            let residue = &v % &m;
            let x = ring.reduce(v);
            assert_eq!(x.is_zero(), residue.is_zero(), "{x}");
        }

        // negative values wrap around
        let m_int = IBig::from(m.clone());
        assert!(ring.reduce(-&m_int).is_zero());

        // the multiplicative identity is `ring.reduce(1)`
        let one = ring.reduce(1);
        assert_eq!(ring.reduce(&m + UBig::ONE), one);
        assert_ne!(ring.reduce(2u8), one);
    }
}

#[test]
fn mixed_rings_panic() {
    let m1 = ubig!(101);
    let m2 = ubig!(103);
    let r1 = MontgomeryRepr::new(m1);
    let r2 = MontgomeryRepr::new(m2);
    let a = r1.reduce(5u8);
    let b = r2.reduce(5u8);
    let result = std::panic::catch_unwind(|| {
        let _ = &a * &b;
    });
    assert!(result.is_err(), "multiplying across rings must panic");
}

#[test]
#[should_panic(expected = "Montgomery modulus must be odd")]
fn even_modulus_panics() {
    let _ = MontgomeryRepr::new(ubig!(100));
}

/// Odd moduli with enough words for the sub-quadratic multiplication kernels.
fn large_moduli() -> Vec<UBig> {
    let ones = |words: usize| (UBig::ONE << (64 * words)) - UBig::ONE;
    vec![
        ones(145), // R mod m = 1: Montgomery forms keep their length
        ones(146),
        ones(172) - ubig!(2),
        (UBig::ONE << 3904) + UBig::ONE, // 62 words
        (UBig::ONE << 4096) - ubig!(159),
        ubig!(3).pow(10000), // 248 words
        // a dense 145-word modulus
        (ubig!(0x9E3779B97F4A7C15).pow(145) >> 7) | UBig::ONE | (UBig::ONE << (64 * 145 - 1)),
    ]
}

#[test]
fn large_ring_operands_shorter_than_modulus() {
    // The operands of a multiplication in a large ring can be much shorter than the
    // modulus, and a shorter (unbalanced) product can need more scratch memory than the
    // full-length one.
    for m in large_moduli() {
        let monty = MontgomeryRepr::new(m.clone());
        let barrett = ConstDivisor::new(m.clone());
        let m_words = (dashu_base::BitTest::bit_len(&m) + 63) / 64;
        let y = &m - ubig!(2);
        let (my, by) = (monty.reduce(y.clone()), barrett.reduce(y.clone()));

        let lens = (1..m_words).step_by(7).chain(90..=115).chain([m_words - 1]);
        for words in lens.filter(|&w| w < m_words) {
            let x = (UBig::ONE << (64 * words)) - ubig!(3);
            let (mx, bx) = (monty.reduce(x.clone()), barrett.reduce(x.clone()));
            assert_eq!(mx.residue(), x, "monty reduce, {words} words");
            assert_eq!(bx.residue(), x, "barrett reduce, {words} words");

            let xy = (&x * &y) % &m;
            assert_eq!((&mx * &my).residue(), xy, "monty mul, {words} words");
            assert_eq!((&bx * &by).residue(), xy, "barrett mul, {words} words");
            let mut acc = my.clone();
            acc *= &mx;
            assert_eq!(acc.residue(), xy, "monty mul_assign, {words} words");
            let mut acc = by.clone();
            acc *= &bx;
            assert_eq!(acc.residue(), xy, "barrett mul_assign, {words} words");

            let xx = (&x * &x) % &m;
            assert_eq!(mx.sqr().residue(), xx, "monty sqr, {words} words");
            assert_eq!(bx.sqr().residue(), xx, "barrett sqr, {words} words");
            // multiplying a value by itself takes the squaring path
            assert_eq!((&mx * &mx).residue(), xx, "monty self-mul, {words} words");
            assert_eq!((&bx * &bx).residue(), xx, "barrett self-mul, {words} words");

            if words % 16 == 0 {
                let cube = (&xx * &x) % &m;
                let three = ubig!(3);
                assert_eq!(mx.pow(&three).residue(), cube, "monty pow, {words} words");
                assert_eq!(bx.pow(&three).residue(), cube, "barrett pow, {words} words");
            }
        }
    }
}

/// Rings straddling the mul_low-REDC threshold (see the `monty::mul` module): below it
/// the fused per-limb REDC runs, above it the two-product mul_low reduction — and at the
/// largest size the products themselves cross into the transform band on 64-bit words.
/// Both reduction paths must agree with the Barrett backend.
#[test]
fn cross_check_mul_low_threshold_rings() {
    for words in [40usize, 130, 300, 1100, 4000, 4001, 4200] {
        // An odd modulus with a nonzero top word at every word width.
        let m = (UBig::ONE << (Word::BITS as usize * words)) - ubig!(9);
        // The transform-band sizes ride the packed spectra (the realistic large-ring
        // construction), the smaller ones carry none.
        let monty = MontgomeryRepr::new_with_spectra(m.clone());
        let barrett = ConstDivisor::new(m.clone());

        let pairs = if words <= 300 {
            let vs = values(&m);
            vs.iter()
                .flat_map(|a| vs.iter().map(move |b| (a.clone(), b.clone())))
                .collect::<Vec<_>>()
        } else {
            vec![
                (&m - UBig::ONE, &m - ubig!(2)),
                (ubig!(123456789), &m - UBig::ONE),
                (ubig!(123456789), ubig!(987654321)),
            ]
        };
        for (a, b) in pairs {
            let (ma, mb) = (monty.reduce(a.clone()), monty.reduce(b.clone()));
            let (ba, bb) = (barrett.reduce(a.clone()), barrett.reduce(b.clone()));
            let ab = (&a * &b) % &m;
            assert_eq!((&ma * &mb).residue(), ab, "mul, {words} words");
            assert_eq!((&ba * &bb).residue(), ab, "barrett mul, {words} words");
            let aa = (&a * &a) % &m;
            assert_eq!(ma.sqr().residue(), aa, "sqr, {words} words");
            assert_eq!(ba.sqr().residue(), aa, "barrett sqr, {words} words");
            // The residue exit round-trips through the reduction as well.
            assert_eq!(ma.residue(), &a % &m, "residue, {words} words");
            assert_eq!(ba.residue(), &a % &m, "barrett residue, {words} words");
        }

        // A short exponentiation rides the same reduction.
        let e = if words <= 300 { ubig!(50) } else { ubig!(3) };
        let a = &m - ubig!(5);
        let (ma, ba) = (monty.reduce(a.clone()), barrett.reduce(a.clone()));
        assert_eq!(ma.pow(&e).residue(), ba.pow(&e).residue(), "pow, {words} words");
    }
}
