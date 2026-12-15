//! The radix formatter's reciprocal splits (`div::barrett`): a conversion
//! that divides by a power of the radix through a prepared reciprocal — every
//! power row from the reciprocal floor up — must format exactly as its parse
//! reads it back, in the base-10 fast path and in the generic radix path.

use dashu_int::{IBig, UBig, Word};
use proptest::prelude::*;

/// A number of `words` words from a deterministic walk seeded with `seed`
/// (so a failing case shrinks and reproduces), with a nonzero top word.
fn number(words: usize, seed: u64) -> UBig {
    let mut x = seed | 1;
    let mut next = || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x
    };
    let limbs: Vec<Word> = (0..words)
        .map(|i| {
            let mut word = next() as Word;
            if i + 1 == words && word == 0 {
                word = 1;
            }
            word
        })
        .collect();
    UBig::from_words(&limbs)
}

/// Format and parse back: decimal, and the generic non-power-of-two radixes.
fn check_round_trip(a: &UBig) {
    assert_eq!(a.to_string().parse::<UBig>().unwrap(), *a, "decimal");
    for radix in [3u32, 7, 11, 36] {
        let text = a.in_radix(radix as u8).to_string();
        assert_eq!(UBig::from_str_radix(&text, radix).unwrap(), *a, "radix {radix}");
    }
    let negative = -IBig::from(a.clone());
    assert_eq!(negative.to_string().parse::<IBig>().unwrap(), negative);
}

/// Sizes across the decimal power rows (304·2^i digits each: 16, 32, 64,
/// 127, 253, 505, 1010, 2020, 4040, ... words for 64-bit words), from the
/// smallest numbers up to the ones whose powers from the reciprocal floor
/// (2020 words) up all take part: a 4100-word number is split by the
/// 2020-word power alone (the top power's single division), an 8300-word
/// one by it four times, by the 4040-word power twice and by the 8079-word
/// one once, and the two largest ones further down their trees.
#[test]
fn test_reciprocal_rows_round_trip() {
    let cases: Vec<(usize, u64)> = vec![
        (70, 0x1234_5678_9abc_def0),
        (130, 0x0fed_cba9_8765_4321),
        (260, 0x51ed_270b),
        (520, 0x1a2b_3c4d),
        (1030, 0xbe57_3eed),
        (2050, 0x54d4_5fb4),
        (4100, 0x005e_1fc0),
        (8300, 0xdead_beef),
        (17000, 0xc0ff_ee00),
        (34000, 0x5eed_5eed),
    ];
    for (words, seed) in cases
        .into_iter()
        // debug builds (and the assertion-enabled CI profile): the two
        // largest conversions take minutes there unoptimized
        .filter(|&(words, _)| words <= 8300 || !cfg!(debug_assertions))
    {
        let a = number(words, seed);
        check_round_trip(&a);
    }
}

proptest! {
    #[test]
    fn test_reciprocal_round_trip(
        words in 64usize..=600,
        seed in any::<u64>(),
    ) {
        let a = number(words, seed);
        check_round_trip(&a);
    }
}

proptest! {
    // The sizes whose powers from the reciprocal floor up take part: 4100
    // to 8079 words are split by the 2020-word power, 8080 up by it and by
    // the 4040-word one. A conversion of this size costs seconds unoptimized,
    // so debug builds take a few cases only.
    #![proptest_config(ProptestConfig::with_cases(if cfg!(debug_assertions) { 8 } else { 128 }))]
    #[test]
    fn test_reciprocal_round_trip_large(
        words in 4100usize..=9000,
        seed in any::<u64>(),
    ) {
        let a = number(words, seed);
        check_round_trip(&a);
    }
}
