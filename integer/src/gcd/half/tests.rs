use super::*;
use crate::{ibig::IBig, memory::MemoryAllocation, ubig::UBig};
use alloc::vec::Vec;

/// A tiny threshold, so that the recursion runs on operands of a few words.
const TINY: usize = MIN_THRESHOLD_HALF_GCD;

fn to_ubig(words: &[Word]) -> UBig {
    UBig::from_words(&words[..locate_top_word_plus_one(words)])
}

/// The adjacent pairs of the Euclid sequence of `(x, y)`, down to `(gcd, 0)`.
fn euclid_pairs(x: &UBig, y: &UBig) -> Vec<(UBig, UBig)> {
    let (mut prev, mut curr) = (x.clone(), y.clone());
    let mut pairs = Vec::new();
    while curr != UBig::ZERO {
        pairs.push((prev.clone(), curr.clone()));
        let next = &prev % &curr;
        prev = curr;
        curr = next;
    }
    pairs.push((prev, curr));
    pairs
}

/// The matrix image of `(x, y)`, as the parent of the level would apply it.
fn image(m: &Matrix, x: &UBig, y: &UBig) -> (IBig, IBig) {
    let (a, b, c, d) = (
        IBig::from(to_ubig(m.a.as_slice())),
        IBig::from(to_ubig(m.b.as_slice())),
        IBig::from(to_ubig(m.c.as_slice())),
        IBig::from(to_ubig(m.d.as_slice())),
    );
    let (x, y) = (IBig::from(x.clone()), IBig::from(y.clone()));
    if m.odd {
        (&a * &y - &b * &x, &d * &x - &c * &y)
    } else {
        (&a * &x - &b * &y, &d * &y - &c * &x)
    }
}

/// Run a level on `(x, y)` and check the pair and the matrix against the
/// naive Euclid sequence: the pair must be adjacent in the sequence, and
/// the matrix must map the initial pair to it.
fn check_level(x: &[Word], y: &[Word], target: usize, rule: Rule<'_>) {
    check_level_at(x, y, target, rule, TINY);
}

/// [check_level] with the recursion threshold of the level: one of
/// `x.len()` words makes every level a leaf running Lehmer rounds only.
fn check_level_at(x: &[Word], y: &[Word], target: usize, rule: Rule<'_>, threshold: usize) {
    let pairs = euclid_pairs(&to_ubig(x), &to_ubig(y));
    check_level_in(x, y, target, rule, threshold, &pairs);
}

/// [check_level_at] with the Euclid sequence of the pair computed once, for
/// many levels on the same operands.
fn check_level_in(
    x: &[Word],
    y: &[Word],
    target: usize,
    rule: Rule<'_>,
    threshold: usize,
    pairs: &[(UBig, UBig)],
) {
    let (x0, y0) = (to_ubig(x), to_ubig(y));
    let cap = cap_for(x.len());
    let layout = memory::add_layout(
        memory::array_layout::<Word>(4 * cap),
        level_requirement(x.len(), threshold),
    );
    let allocation = &mut MemoryAllocation::new(layout);
    let mut mem = allocation.memory();
    let (mcols, mut memory) = mem.allocate_slice_fill::<Word>(4 * cap, 0);
    let mut m = Matrix::new(mcols);
    let (mut cx, mut cy) = (x.to_vec(), y.to_vec());
    let (lx, ly, swapped) =
        reduce(&mut cx, &mut cy, target, rule, Some(&mut m), None, threshold, &mut memory);
    // after an exchange the larger operand lives in the second buffer
    let (x1, y1) = if swapped {
        (&to_ubig(&cy[..lx]), &to_ubig(&cx[..ly]))
    } else {
        (&to_ubig(&cx[..lx]), &to_ubig(&cy[..ly]))
    };
    assert!(y1 == &UBig::ZERO || x1 > y1, "the pair is out of order: {:?} {:?}", x1, y1);
    assert!(
        pairs.contains(&(x1.clone(), y1.clone())),
        "the pair is not in the Euclid sequence"
    );
    // the matrix maps the initial pair to the final one, both in order
    let (mx, my) = image(&m, &x0, &y0);
    assert_eq!((mx, my), (IBig::from(x1.clone()), IBig::from(y1.clone())));
}

/// Fixed operand pairs of a few words: a balanced pair, operands of very
/// different sizes, near-equal operands (long runs of unit quotients), an
/// exact multiple (the sequence ends after one huge quotient), and the
/// consecutive Fibonacci numbers F(300), F(299) (the slowest descent).
fn fixed_pairs() -> Vec<(UBig, UBig)> {
    let mut pairs = vec![
        (
            UBig::from(0x1234_5678_9abc_def0_0fed_cba9_8765_4321u128),
            UBig::from(0x55aa_66bb_9abc_def0u128),
        ),
        (
            ((UBig::ONE << 190) - UBig::ONE) + (UBig::from(0x1234u32) << 128),
            ((UBig::ONE << 190) - UBig::from(2u8)) + (UBig::from(0x1234u32) << 128),
        ),
        (
            UBig::from(0xdead_beef_cafe_babe_0123_4567_89ab_cdefu128) * 2u8 + UBig::ONE,
            UBig::from(0x1234_5678_9abc_def0_0fed_cba9_8765_4321u128),
        ),
    ];
    let (y, q) = (
        UBig::from(0x0f1e_2d3c_4b5a_6978_9abc_def0u128),
        UBig::from(0x1234_5678_9abc_def0_0001u128),
    );
    pairs.push((&q * &y, y));
    let (mut fa, mut fb) = (UBig::ONE, UBig::from(2u8));
    for _ in 2..300 {
        let next = &fa + &fb;
        fa = fb;
        fb = next;
    }
    pairs.push((fb, fa));
    pairs
}

#[test]
fn test_ceil_shift() {
    let w = WORD_BITS_USIZE;
    let one = 1 as DoubleWord;
    assert_eq!(ceil_shift(&[5], 0), 5);
    assert_eq!(ceil_shift(&[5], 1), 3);
    assert_eq!(ceil_shift(&[5], 2), 2);
    assert_eq!(ceil_shift(&[5], 3), 1);
    assert_eq!(ceil_shift(&[0, 1], w), 1);
    assert_eq!(ceil_shift(&[1, 1], w), 2);
    assert_eq!(ceil_shift(&[1, 1], w - 1), 3);
    assert_eq!(ceil_shift(&[1, 0, 1], 2 * w), 2);
    // a quotient of a double word
    assert_eq!(ceil_shift(&[0, 1, 1], w), one << w | 1);
    assert_eq!(ceil_shift(&[0, 3, 1], w + 1), one << (w - 1) | 2);
    assert_eq!(ceil_shift(&[1, 0, 1, 1], 2 * w), one << w | 2);
    assert_eq!(ceil_shift(&[1, 0, 1], 2 * w - 1), 3);
    assert_eq!(ceil_shift(&[0, 0, 1], 2 * w - 1), 2);
    // beyond a double word the quotient saturates
    assert_eq!(ceil_shift(&[0, 0, 0, 1, 1], 2 * w), DoubleWord::MAX);
    assert_eq!(ceil_shift(&[1, 0, 0, 0, 0, 1], 3 * w), DoubleWord::MAX);
    assert_eq!(ceil_shift(&[], 0), 0);
}

/// Check that `value` is `num / 2^shift` rounded up at the resolution of its
/// mantissa: an upper bound that is less than one unit of the last place
/// above the exact value.
fn check_rounded_up(value: Scaled, num: &IBig, shift: usize) {
    let m = IBig::from(value.mant);
    let e = value.exp + shift as isize;
    let (lower, exact) = if e >= 0 {
        (&m << e as usize, num.clone())
    } else {
        (m.clone(), num << (-e) as usize)
    };
    assert!(lower >= exact, "{:?} < {} / 2^{}", (value.mant, value.exp), num, shift);
    let below = &m - IBig::ONE;
    let below = if e >= 0 { below << e as usize } else { below };
    assert!(
        below < exact,
        "{:?} is loose against {} / 2^{}",
        (value.mant, value.exp),
        num,
        shift
    );
}

/// The exact value as `(numerator, shift)` with `value = numerator / 2^shift`.
fn exact(value: Scaled) -> (IBig, usize) {
    if value.exp >= 0 {
        (IBig::from(value.mant) << value.exp as usize, 0)
    } else {
        (IBig::from(value.mant), (-value.exp) as usize)
    }
}

#[test]
fn test_scaled_rounds_up() {
    let numbers: [u128; 7] = [
        0,
        7,
        u64::MAX as u128,
        0xffff_ffff_ffff_ffff_0fed_cba9_8765_4321,
        0x1234_5678_9abc_def0_0fed_cba9_8765_4321,
        0x1357_9bdf_2468_ace0_0f1e_2d3c_4b5a_6978,
        (1u128 << 127) + 0x0102_0300 + 3,
    ];
    let numbers: Vec<Vec<Word>> = numbers
        .iter()
        .map(|&v| UBig::from(v).as_words().to_vec())
        .collect();
    for n in &numbers {
        for shift in [
            0usize,
            1,
            WORD_BITS_USIZE - 1,
            WORD_BITS_USIZE,
            WORD_BITS_USIZE + 1,
            400,
        ] {
            check_rounded_up(Scaled::ratio_up(n, shift), &IBig::from(UBig::from_words(n)), shift);
        }
    }
    // products and sums of the same numbers at another shift
    let scaled: Vec<Scaled> = numbers.iter().map(|n| Scaled::ratio_up(n, 70)).collect();
    for a in &scaled {
        let (na, sa) = exact(*a);
        for b in &scaled {
            let (nb, sb) = exact(*b);
            check_rounded_up(a.mul_up(*b), &(na.clone() * &nb), sa + sb);
            check_rounded_up(a.add_up(*b), &((na.clone() << sb) + (nb.clone() << sa)), sa + sb);
        }
        check_rounded_up(a.add_up(Scaled::ONE), &(na + (IBig::ONE << sa)), sa);
    }
    // the mantissa overflows: the sum is halved with the dropped bit rounded up
    let e = 1 - WORD_BITS as isize;
    let (hi, lo) = (
        Scaled {
            mant: HALF + HALF / 2 + 1,
            exp: e,
        },
        Scaled {
            mant: HALF / 2 + 2,
            exp: e,
        },
    );
    let sum = hi.add_up(lo);
    assert_eq!((sum.mant, sum.exp), (HALF + 2, e + 1));
    let (hi, lo) = (
        Scaled {
            mant: HALF + HALF / 2 + 1,
            exp: e,
        },
        Scaled {
            mant: HALF / 2 + 1,
            exp: e,
        },
    );
    let sum = hi.add_up(lo);
    assert_eq!((sum.mant, sum.exp), (HALF + 1, e + 1));
    // an addend below the resolution of the larger one only rounds it up
    let (hi, lo) = (
        Scaled {
            mant: HALF + 1,
            exp: 0,
        },
        Scaled {
            mant: HALF,
            exp: -(WORD_BITS as isize + 30),
        },
    );
    let sum = hi.add_up(lo);
    assert_eq!((sum.mant, sum.exp), (HALF + 2, 0));
    // a mantissa of all ones carries into the exponent
    let hi = Scaled {
        mant: Word::MAX,
        exp: 5,
    };
    let sum = hi.add_up(Scaled {
        mant: HALF,
        exp: 5 - WORD_BITS as isize,
    });
    assert_eq!((sum.mant, sum.exp), (HALF, 6));

    assert!(Scaled::from_word(0).is_zero());
    assert!(Scaled::ZERO.mul_up(Scaled::ONE).is_zero());
    assert_eq!(Scaled::from_word(1).exp(), Scaled::ONE.exp());
}

#[test]
fn test_reduce_matches_euclid() {
    for (x, y) in fixed_pairs() {
        let (x, y) = (x.as_words().to_vec(), y.as_words().to_vec());
        for target in [1, 2, 3, x.len() / 2, x.len() - 1] {
            for mult in [Scaled::ZERO, Scaled::from_word(4)] {
                check_level(&x, &y, target, Rule { floor: &[], mult });
            }
        }
    }
}

/// Levels of Lehmer rounds only (the threshold at the size of the operands):
/// long enough to fill the pending matrix several times, with exact steps
/// between the rounds (the huge quotients of the pattern fail the guess).
/// The matrix composed in bulk must map the initial pair to the final one.
#[test]
fn test_reduce_lehmer_levels() {
    // the quotient pattern of the undone division step regression of `gcd.rs`
    let mut quotients: Vec<UBig> = (0..150u64)
        .map(|i| UBig::from(1 + i * 7919 % 300))
        .collect();
    let one = UBig::ONE;
    quotients.push(&one << 128);
    quotients.push(&one << (WORD_BITS_USIZE * 112));
    quotients.extend((0..60u64).map(|i| UBig::from(1 + i * 3 % 5)));
    let (mut a, mut b) = (UBig::from(2u8), UBig::ONE);
    for q in quotients.iter().rev() {
        let next = &a * q + &b;
        b = a;
        a = next;
    }
    for (x, y) in fixed_pairs().into_iter().chain([(a, b)]) {
        let (x, y) = (x.as_words().to_vec(), y.as_words().to_vec());
        let pairs = euclid_pairs(&to_ubig(&x), &to_ubig(&y));
        for target in [1, 2, 3, x.len() / 2, x.len() - 1] {
            for mult in [Scaled::ZERO, Scaled::from_word(4)] {
                check_level_in(&x, &y, target, Rule { floor: &[], mult }, x.len(), &pairs);
            }
        }
    }
}

/// A pair of about `words` words from a deterministic quotient pattern:
/// quotients of at most 256 throughout, plus one near `1 << 60` every seventh
/// step when `wide` (the shape that leaves little room to a rule).
fn pattern_pair(words: usize, wide: bool) -> (UBig, UBig) {
    let bits = words * WORD_BITS_USIZE;
    let mut a = UBig::from(2u8);
    let mut b = UBig::ONE;
    let mut total = 3usize;
    let mut i = 0u64;
    while total < bits {
        let q = if wide && i % 7 == 0 {
            (UBig::ONE << 59) + UBig::from(i.wrapping_mul(0x9E37_79B9) >> 5)
        } else {
            UBig::from(1 + (i.wrapping_mul(7919) % 255))
        };
        let next = &a * &q + &b;
        b = a;
        a = next;
        total += q.bit_len();
        i += 1;
    }
    (a, b)
}

/// `2^k` as a [`Scaled`] multiplier.
fn pow2(k: usize) -> Scaled {
    Scaled {
        mant: HALF,
        exp: 1 - WORD_BITS as isize + k as isize,
    }
}

/// Words of the smaller operand of the double-word tests: above the 300 words
/// where the rounds guess on double words at every word size, without growing
/// with the word size (the naive oracle is cubic in the words).
fn dword_words() -> usize {
    240 + 5 * WORD_BITS_USIZE
}

/// Levels whose Lehmer rounds guess on double words, where the certified margin
/// spans all of its regimes: bounds far below one, of a few units, beyond a word
/// (kept with their exponent), above every simulated value. With `threshold` at
/// a quarter of the operands the rounds run below two levels of recursion, under
/// rules derived by the parents. The probe of [reduce] checks the rule after
/// every step; the pair and the matrix are checked against the Euclid sequence.
#[test]
fn test_reduce_dword_margins() {
    let small = dword_words();
    let k = small * WORD_BITS_USIZE * 10_000 / 6942;
    let (mut fa, mut fb) = (UBig::ONE, UBig::from(2u8));
    for _ in 2..k {
        let next = &fa + &fb;
        fa = fb;
        fb = next;
    }
    let pairs = [
        pattern_pair(small, false),
        pattern_pair(small, true),
        pattern_pair(2 * small, true),
        (fb, fa),
    ];
    let floors: [&[Word]; 2] = [&[], &[1]];
    for (x, y) in pairs {
        let (x, y) = (x.as_words().to_vec(), y.as_words().to_vec());
        let sequence = euclid_pairs(&to_ubig(&x), &to_ubig(&y));
        // multipliers that make the rule tight within the first rounds
        let tight = |shift| Scaled::ratio_up(&x, shift).mul_up(Scaled::from_word(2));
        for threshold in [x.len(), x.len() / 4] {
            for mult in [
                Scaled::ZERO,
                pow2(2),
                pow2(20),
                pow2(80),
                pow2(105),
                pow2(90),
                tight(3),
                tight(40),
                tight(100),
                tight(200),
            ] {
                for floor in floors {
                    for target in [1, x.len() / 2] {
                        check_level_in(&x, &y, target, Rule { floor, mult }, threshold, &sequence);
                    }
                }
            }
        }
    }
}

/// A floor within a few words of the operands: its share of the simulated
/// double word does not fit a word, so the margin must keep the remainder above
/// the floor itself (the bound of a partial Euclid algorithm close to the
/// operands). The rounds compose nothing here, and the exact steps stop at the
/// rule.
#[test]
fn test_reduce_tight_floor() {
    let (a, b) = pattern_pair(dword_words(), false);
    let sequence = euclid_pairs(&a, &b);
    for drop in [100usize, b.bit_len() / 2] {
        let floor = &b - (UBig::ONE << drop);
        let floor = floor.as_words().to_vec();
        for mult in [Scaled::ONE, pow2(2), pow2(60)] {
            for target in [1, 50] {
                check_level_in(
                    a.as_words(),
                    b.as_words(),
                    target,
                    Rule {
                        floor: &floor,
                        mult,
                    },
                    a.as_words().len(),
                    &sequence,
                );
            }
        }
    }
}

#[test]
fn test_step_dispatch() {
    // operands of exactly `words` words from a fixed pattern
    let pattern = |words: usize, seed: u64| -> Vec<Word> {
        let mut x = seed | 1;
        let mut v: Vec<Word> = (0..words)
            .map(|i| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                if i + 1 == words {
                    x as Word | (1 << (WORD_BITS_USIZE - 1))
                } else {
                    x as Word
                }
            })
            .collect();
        v.reverse();
        v
    };
    let threshold = THRESHOLD_HALF_GCD_DEFAULT;
    let (x, y) = (pattern(2 * threshold + 4, 0x1234_5678), pattern(2 * threshold, 0x9abc_def0));
    let layout = memory_requirement(x.len(), threshold);
    let allocation = &mut MemoryAllocation::new(layout);
    let (mut cx, mut cy) = (x, y);
    assert!(step(&mut cx, &mut cy, None, None, threshold, &mut allocation.memory()).is_some());
    // below twice the threshold, or with the smaller operand in the low half, the
    // drivers take their own rounds
    let (mut sx, mut sy) = (pattern(3, 7), pattern(2, 9));
    if to_ubig(&sy) >= to_ubig(&sx) {
        mem::swap(&mut sx, &mut sy);
    }
    assert!(step(&mut sx, &mut sy, None, None, threshold, &mut allocation.memory()).is_none());
    let (mut ux, mut uy) = (pattern(2 * threshold, 5), pattern(threshold, 11));
    assert!(step(&mut ux, &mut uy, None, None, threshold, &mut allocation.memory()).is_none());
}
