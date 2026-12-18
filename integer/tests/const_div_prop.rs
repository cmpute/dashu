//! Property tests for divisions against a `ConstDivisor` with long dividends.
//! Small divisors exercise the fallback. The larger cases cover the default
//! preparation threshold on 64-bit words.
//!
//! Every case compares the prepared divisor against both the plain `ConstDivisor::new`
//! and the ordinary `/` / `%` operators, and checks the division identity `q·d + r == x`
//! with `r < d`. Adversarial shapes (all-ones words, normalized boundary divisors,
//! exact remainders of d−1 and 0) complement the uniform strategies.
//!
//! Portable across `Word` = u16/u32/u64: sizes are chosen in words and values are built
//! with `Word` slices, so no bit width or word count is hardcoded.

use dashu_base::DivRem;
use dashu_int::fast_div::ConstDivisor;
use dashu_int::{IBig, UBig, Word};
use proptest::prelude::*;

/// Divisor words spanning 3 to 24 words (always `ConstLargeDivisor`), top word nonzero:
/// a uniform case plus normalized boundary shapes.
fn divisor_ubig() -> impl Strategy<Value = UBig> {
    let uniform = prop::collection::vec(any::<Word>(), 3..=24).prop_map(|mut words| {
        if words.last() == Some(&Word::MIN) {
            *words.last_mut().unwrap() = Word::MAX;
        }
        words
    });
    let boundaries = (prop::collection::vec(any::<Word>(), 2..=23)).prop_map(|mut words| {
        // push a nonzero top word at one of the normalization extremes: just above B/2,
        // or 1 (maximal normalization shift)
        words.push(if words[0] % 2 == 0 {
            (Word::MIN + 1) | (1 << (Word::BITS - 1))
        } else {
            1
        });
        words
    });
    prop_oneof![
        uniform,
        Just(vec![Word::MAX; 5]), // all ones
        boundaries,
    ]
    .prop_map(|words| UBig::from_words(&words))
}

/// Dividends at least twice as long as the divisor, with a nonzero top word.
fn dividend_ubig(d_len: usize) -> impl Strategy<Value = UBig> {
    prop::collection::vec(any::<Word>(), 2 * d_len..=(2 * d_len + 180)).prop_map(|mut words| {
        if words.last() == Some(&Word::MIN) {
            *words.last_mut().unwrap() = Word::MAX;
        }
        UBig::from_words(&words)
    })
}

/// Dividends with controlled remainders: multiples of `d` plus d−1 (the largest
/// remainder, the estimate's worst case) plus 0, or all-ones words.
fn adversarial_dividend(d: &UBig) -> impl Strategy<Value = UBig> {
    let d_len = d.as_words().len();
    let d = d.clone();
    prop::collection::vec(any::<Word>(), d_len..=(d_len + 180)).prop_map(move |k_words| {
        let k = UBig::from_words(&k_words);
        match k_words[0] % 3 {
            0 => &k * &d + (&d - 1u8),
            1 => &k * &d,
            _ => UBig::from_words(&vec![
                Word::MAX;
                2 * d.as_words().len() + (k_words.len() - d_len).min(4)
            ]),
        }
    })
}

fn assert_long_division(x: &UBig, d: &UBig) -> Result<(), TestCaseError> {
    let ring = ConstDivisor::new_with_reciprocal(d.clone());
    let plain = ConstDivisor::new(d.clone());

    let (q_ref, r_ref) = x.div_rem(d);

    // the identity must hold exactly, with a remainder below the divisor
    let (q, r) = x.div_rem(&ring);
    prop_assert_eq!(&q, &q_ref, "quotient");
    prop_assert_eq!(&r, &r_ref, "remainder");
    prop_assert!(r < *d, "remainder bound");
    prop_assert_eq!(&(&q * d + &r), x, "division identity");

    // the prepared divisor agrees with the plain divisor and the reduce() path
    prop_assert_eq!(&(x % &plain), &r_ref, "plain ring");
    prop_assert_eq!(&ring.reduce(x.clone()).residue(), &r_ref, "reduce");

    // truncated signs: (−x) % d == −(x % d)
    let neg = -IBig::from(x.clone());
    prop_assert_eq!(-IBig::from(r_ref.clone()), neg % &ring, "signed rem");
    Ok(())
}

proptest! {
    #![proptest_config(ProptestConfig {
        cases: 128,
        max_shrink_iters: 1024,
        ..ProptestConfig::default()
    })]

    #[test]
    fn uniform_long_division(
        pair in divisor_ubig().prop_flat_map(|d| {
            let d_len = d.as_words().len();
            dividend_ubig(d_len).prop_map(move |x| (d.clone(), x))
        }),
    ) {
        let (d, x) = pair;
        assert_long_division(&x, &d)?;
    }

    #[test]
    fn adversarial_long_division(
        pair in divisor_ubig().prop_flat_map(|d| {
            adversarial_dividend(&d).prop_map(move |x| (d.clone(), x))
        }),
    ) {
        let (d, x) = pair;
        assert_long_division(&x, &d)?;
    }
}

proptest! {
    #![proptest_config(ProptestConfig {
        cases: 6,
        max_shrink_iters: 32,
        ..ProptestConfig::default()
    })]

    #[test]
    fn reciprocal_block_boundaries(
        mut d in prop::collection::vec(any::<Word>(), 761),
        mut x in prop::collection::vec(any::<Word>(), 3 * 761),
    ) {
        // Check both sides of the 760-word threshold. A full block uses
        // d_len - 1 words. Follow it by zero, one or almost a full block.
        for n in [759, 760, 761] {
            d[n - 1] |= 1;
            let divisor = UBig::from_words(&d[..n]);
            for tail in [0, 1, n - 2] {
                let len = n + (n - 1) + tail;
                x[len - 1] |= 1;
                assert_long_division(&UBig::from_words(&x[..len]), &divisor)?;
            }
        }
    }
}
