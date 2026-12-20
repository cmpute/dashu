use dashu_base::{DivRem, DivRemAssign, Sign::Negative};
use dashu_int::fast_div::ConstDivisor;

mod helpers;

#[test]
fn test_value() {
    let ring = ConstDivisor::new(ubig!(100));
    assert_eq!(ring.value(), ubig!(100));

    let ring = ConstDivisor::new(ubig!(10).pow(100));
    assert_eq!(ring.value(), ubig!(10).pow(100));
}

#[test]
fn test_const_div() {
    let divisors = [
        ubig!(1),
        ubig!(2),
        ubig!(3),
        ubig!(127),
        ubig!(12345),
        (ubig!(1) << 32) - ubig!(1),
        (ubig!(1) << 64) - ubig!(1),
        (ubig!(1) << 128) - ubig!(1),
        (ubig!(1) << 256) - ubig!(1),
        // single-word divisors with the top bit set (for 16, 32 and 64-bit words)
        ubig!(1) << 15,
        ubig!(54321),
        ubig!(1) << 31,
        (ubig!(1) << 32) - ubig!(5),
        ubig!(1) << 63,
        ubig!(10).pow(19),
        ubig!(12230851401180803962),
        (ubig!(1) << 64) - ubig!(59),
    ];

    let numbers = [
        ubig!(0),
        ubig!(1),
        ubig!(2),
        ubig!(3),
        ubig!(3).pow(5),
        ubig!(3).pow(10),
        ubig!(3).pow(20),
        ubig!(3).pow(40),
        ubig!(3).pow(80),
        ubig!(3).pow(120),
        ubig!(3).pow(160),
        // double-word values whose high word is not below a single-word divisor
        (ubig!(1) << 32) - ubig!(1),
        ubig!(54321) << 16,
        ubig!(1) << 63,
        (ubig!(1) << 64) - ubig!(1),
        ubig!(10).pow(19) << 64,
        (ubig!(10).pow(19) << 64) - ubig!(1),
        ubig!(310294617813053814596035627585005097510),
        ubig!(1) << 127,
        (ubig!(1) << 128) - ubig!(1),
    ];

    for d in &divisors {
        let const_d = &(ConstDivisor::new(d.clone()));
        for n in &numbers {
            assert_eq!(n / d, n / const_d);
            assert_eq!(n / d, n.clone() / const_d);
            assert_eq!(n % d, n % const_d);
            assert_eq!(n % d, n.clone() % const_d);
            assert_eq!(n.div_rem(d), n.div_rem(const_d));
            assert_eq!(n.div_rem(d), n.clone().div_rem(const_d));
            assert_eq!(n % d, const_d.reduce(n.clone()).residue());

            let mut x = n.clone();
            x /= const_d;
            assert_eq!(x, n / d);

            let mut x = n.clone();
            x %= const_d;
            assert_eq!(x, n % d);

            let mut x = n.clone();
            assert_eq!(x.div_rem_assign(const_d), n % d);
            assert_eq!(x, n / d);

            let i = &(Negative * n.clone());
            assert_eq!(i / d, i / const_d);
            assert_eq!(i / d, i.clone() / const_d);
            assert_eq!(i % d, i % const_d);
            assert_eq!(i % d, i.clone() % const_d);
            // assert_eq!(i.div_rem(d), n.div_rem(const_d));
            // assert_eq!(i.div_rem(d), n.clone().div_rem(const_d));

            let mut x = i.clone();
            x /= const_d;
            assert_eq!(x, i / d);

            let mut x = i.clone();
            x %= const_d;
            assert_eq!(x, i % d);

            let mut x = i.clone();
            assert_eq!(x.div_rem_assign(const_d), i % d);
            assert_eq!(x, i / d);
        }
    }
}

/// Multi-word divisors × much longer dividends: the domain of the preinverse block
/// kernel. The plain `new` divisor and the `new_with_reciprocal` divisor must both agree
/// with the plain division operators bit for bit.
///
/// The divisors are chosen ≥3 words on every supported word width and exercise the
/// boundary shapes: all-ones (preinverse = 0), a power of two (remainder shifts), a top
/// word of 1 (large normalization shift) and carry-rich patterns.
#[test]
fn test_const_div_long_dividend() {
    let divisors = [
        ubig!(3).pow(120),
        ubig!(10).pow(50),
        (ubig!(1) << 192) - ubig!(1),
        (ubig!(1) << 192) + ubig!(1),
        ubig!(1) << 255,
        (ubig!(1) << 256) - ubig!(12345),
        ubig!(1) << 320,
        ubig!(3).pow(333),
    ];

    for d in &divisors {
        assert!(d.as_words().len() >= 3, "divisor must reach ConstLargeDivisor");
        let d_len = d.as_words().len();
        let plain = &(ConstDivisor::new(d.clone()));
        let prepared = &(ConstDivisor::new_with_reciprocal(d.clone()));
        assert_eq!(plain, prepared, "value equality must ignore the prepared reciprocal");
        assert_eq!(prepared.value(), *d);

        // dividend shapes: shorter than 2*d_len (fallback path), twice the divisor length
        // up, all-ones (maximal carries), quotients of all ones with remainders d−1 and 0,
        // and a large non-multiple tail
        let mut numbers = vec![
            ubig!(0),
            d - ubig!(1),
            d.clone(),
            (d << 1) + ubig!(1),
            (ubig!(1) << (2 * d_len * 64)) - ubig!(1),
            (ubig!(1) << (2 * d_len * 64 + 1)) - ubig!(1),
            (ubig!(1) << (4 * d_len * 64)) - ubig!(1),
            (ubig!(1) << (8 * d_len * 64)) - ubig!(1),
            ubig!(3).pow(2 * d_len * 10),
        ];
        for rem in [1u32, 0u32] {
            let quotient = (ubig!(1) << (3 * d_len * 64)) - ubig!(1);
            numbers.push(&quotient * d + (d - rem));
        }

        for n in &numbers {
            assert_eq!(n / d, n / plain, "plain div, d={d:?} n={n:?}");
            assert_eq!(n / d, n / prepared, "prepared div, d={d:?} n={n:?}");
            assert_eq!(n % d, n % plain, "plain rem, d={d:?} n={n:?}");
            assert_eq!(n % d, n % prepared, "prepared rem, d={d:?} n={n:?}");
            assert_eq!(n.div_rem(d), n.div_rem(prepared));
            assert_eq!(n % d, prepared.reduce(n.clone()).residue());

            let mut x = n.clone();
            assert_eq!(x.div_rem_assign(prepared), n % d);
            assert_eq!(x, n / d);
        }
    }
}

/// Divisors at and above the length where the prepared reciprocal of
/// `new_with_reciprocal` is the quotient-sized kind (`div::barrett`), with
/// dividends at every ratio to the divisor. The divisor must agree with the
/// plain division operators bit for bit, and the value equality must ignore
/// the prepared reciprocal. One divisor just below the threshold uses the
/// ordinary division kernels.
#[test]
fn test_const_div_barrett() {
    let divisors = [
        // one word below the preparation threshold on 64-bit words
        (ubig!(1) << 48575) + ubig!(1),
        // at and above the threshold: the quotient-sized reciprocal
        ubig!(1) << 48639,
        (ubig!(1) << 48641) - ubig!(1),
        ubig!(3).pow(31000),
    ];

    for d in &divisors {
        assert!(d.as_words().len() >= 300, "divisor must be long enough to route its engine");
        let d_len = d.as_words().len();
        let plain = &(ConstDivisor::new(d.clone()));
        let prepared = &(ConstDivisor::new_with_reciprocal(d.clone()));
        assert_eq!(plain, prepared, "value equality must ignore the prepared reciprocal");
        assert_eq!(prepared.value(), *d);

        // dividend shapes: shorter than the divisor (fallback path), barely
        // above it (a single block), twice the divisor length up, all-ones
        // (maximal carries), quotients of all ones with remainders d−1 and 0,
        // and a large non-multiple tail; unoptimized builds stop at four
        // times the divisor
        let ratios = [1usize, 2, 3, 5, 8, 16, 32];
        let mut numbers = vec![
            ubig!(0),
            d - ubig!(1),
            d.clone(),
            d + ubig!(1),
            (d << 1) + ubig!(1),
        ];
        for ratio in ratios {
            if ratio > 4 && cfg!(debug_assertions) {
                break;
            }
            numbers.push((ubig!(1) << (ratio * d_len * 64)) - ubig!(1));
            numbers.push(ubig!(3).pow(2 * ratio * d_len * 10));
            for rem in [1u32, 0u32] {
                let quotient = (ubig!(1) << (ratio * d_len * 64)) - ubig!(1);
                numbers.push(&quotient * d + (d - rem));
            }
        }

        for n in &numbers {
            assert_eq!(n / d, n / prepared, "prepared div, d={d:?} n={n:?}");
            assert_eq!(n % d, n % prepared, "prepared rem, d={d:?} n={n:?}");
            assert_eq!(n.div_rem(d), n.div_rem(prepared));
            assert_eq!(n % d, prepared.reduce(n.clone()).residue());

            let mut x = n.clone();
            assert_eq!(x.div_rem_assign(prepared), n % d);
            assert_eq!(x, n / d);

            let mut x = n.clone();
            x /= prepared;
            assert_eq!(x, n / d);
        }
    }
}

/// Near a transform-length boundary the estimate for the last block can
/// require more scratch than either product of a full block.
#[cfg(all(
    feature = "fma-ntt",
    any(
        target_feature = "fma",
        all(target_arch = "aarch64", target_feature = "neon")
    ),
    not(any(
        force_bits = "16",
        force_bits = "32",
        target_pointer_width = "16",
        target_pointer_width = "32"
    ))
))]
#[test]
fn test_const_div_short_block_at_transform_boundary() {
    use dashu_int::UBig;

    let d = (UBig::ONE << (16_386 * 64 - 1)) + 1u8;
    let divisor = ConstDivisor::new_with_reciprocal(d.clone());
    // x = (d - 1) * y = d * (y - 1) + (d - y).
    for words in [16_383, 16_384, 16_385] {
        let shift = words * 64 - 1;
        let y = UBig::ONE << shift;
        let x = UBig::ONE << (16_386 * 64 - 1 + shift);
        let (q, r) = (&x).div_rem(&divisor);
        assert_eq!(q, &y - 1u8);
        assert_eq!(r, &d - y);
    }
}

/// `DivExact` / `DivExactAssign` with a `ConstDivisor` precompute: exact quotients agree with
/// `div_rem`, non-divisible cases return `None` (leaving the dividend unchanged for the
/// in-place form).
#[test]
fn test_div_exact_with_const_divisor() {
    use dashu_base::{DivExact, DivExactAssign};
    use dashu_int::UBig;

    for d in [
        UBig::from(1001u32),      // single word
        (UBig::ONE << 64) + 3u8,  // double word on 64-bit
        UBig::from(10u8).pow(50), // multi word
    ] {
        let pre = ConstDivisor::new(d.clone());
        for i in 1..5usize {
            let n = d.clone().pow(i) * 7u8;
            let (q, r) = (&n).div_rem(&d);
            assert!(r.is_zero(), "d={d:?} i={i}");
            assert_eq!(n.clone().div_exact(d.clone(), &pre), Some(q.clone()), "d={d:?} i={i}");

            // in-place form, exact division
            let mut m = n;
            assert!(m.div_exact_assign(d.clone(), &pre), "d={d:?} i={i}");
            assert_eq!(m, q, "d={d:?} i={i}");
        }

        // not divisible → None / unchanged
        let n = d.clone().pow(2) + 1u8;
        assert_eq!(n.clone().div_exact(d.clone(), &pre), None, "d={d:?}");
        let mut m = n;
        let before = m.clone();
        assert!(!m.div_exact_assign(d.clone(), &pre), "d={d:?}");
        assert_eq!(m, before, "d={d:?}");
    }

    // reference receiver keeps the dividend borrowable
    let d = UBig::from(1001u32);
    let pre = ConstDivisor::new(d.clone());
    let a = UBig::from(7u8) * &d;
    assert_eq!((&a).div_exact(d.clone(), &pre), Some(UBig::from(7u8)));
    assert_eq!(a, UBig::from(7u8) * d); // unchanged
}
