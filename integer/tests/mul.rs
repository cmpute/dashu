use core::{
    fmt::Debug,
    ops::{Mul, MulAssign},
};

mod helpers;

fn test_mul<'a, T>(a: &'a T, b: &'a T, c: &'a T)
where
    T: Mul<T, Output = T>,
    T: Mul<&'a T, Output = T>,
    &'a T: Mul<T, Output = T>,
    &'a T: Mul<&'a T, Output = T>,
    T: MulAssign<T>,
    T: MulAssign<&'a T>,
    T: Clone,
    T: Debug,
    T: Eq,
{
    assert_eq!(a * b, *c);
    assert_eq!(a.clone() * b, *c);
    assert_eq!(a * b.clone(), *c);
    assert_eq!(a.clone() * b.clone(), *c);

    let mut x = a.clone();
    x *= b;
    assert_eq!(x, *c);

    let mut x = a.clone();
    x *= b.clone();
    assert_eq!(x, *c);
}

#[test]
fn test_mul_ubig() {
    let test_cases = [
        (ubig!(0), ubig!(4), ubig!(0)),
        (ubig!(0), ubig!(1) << 100, ubig!(0)),
        (ubig!(3), ubig!(4), ubig!(12)),
        (
            ubig!(0x123456789abc),
            ubig!(0x444333222111fff),
            ubig!(0x4daae4d8531f8de7e1fb5ae544),
        ),
        (
            ubig!(1),
            ubig!(0x123456789123456789123456789123456789),
            ubig!(0x123456789123456789123456789123456789),
        ),
        (
            ubig!(0x10),
            ubig!(0x123456789123456789123456789123456789),
            ubig!(0x1234567891234567891234567891234567890),
        ),
        (
            ubig!(0x1000000000000000),
            ubig!(0x123456789123456789123456789123456789),
            ubig!(0x123456789123456789123456789123456789000000000000000),
        ),
        (
            ubig!(0x123456789123456789123456789123456789123456789123456789),
            ubig!(0xabcdefabcdefabcdefabcdefabcdef),
            ubig!(0xc379ab6dbd40ef67e528bfffd3039491348e20491348e20491348d5ccf67db24c3a1cca8f7891375de7),
        ),
        (ubig!(5), ubig!(1) << 50, ubig!(5) << 50),
        (ubig!(5), ubig!(1) << 100, ubig!(5) << 100),
    ];

    for (a, b, c) in &test_cases {
        test_mul(a, b, c);
        test_mul(b, a, c);
    }
}

#[test]
fn test_mul_ibig() {
    let test_cases = [
        (ibig!(3), ibig!(4), ibig!(12)),
        (ibig!(-3), ibig!(4), ibig!(-12)),
        (ibig!(-3), ibig!(-4), ibig!(12)),
    ];

    for (a, b, c) in &test_cases {
        test_mul(a, b, c);
        test_mul(b, a, c);
    }
}

#[test]
#[allow(clippy::op_ref, clippy::erasing_op)]
fn test_mul_ubig_primitive() {
    assert_eq!(ubig!(3) * 4u8, ubig!(12));
    assert_eq!(ubig!(3) * &4u8, ubig!(12));
    assert_eq!(&ubig!(3) * 4u8, ubig!(12));
    assert_eq!(&ubig!(3) * &4u8, ubig!(12));
    assert_eq!(4u8 * ubig!(3), ubig!(12));
    assert_eq!(4u8 * &ubig!(3), ubig!(12));
    assert_eq!(&4u8 * ubig!(3), ubig!(12));
    assert_eq!(&4u8 * &ubig!(3), ubig!(12));
    let mut x = ubig!(3);
    x *= 2u8;
    x *= &2u8;
    assert_eq!(x, ubig!(12));
}

#[test]
#[allow(clippy::op_ref)]
fn test_mul_ibig_primitive() {
    assert_eq!(ibig!(-3) * -4, ibig!(12));
    assert_eq!(ibig!(-3) * &-4, ibig!(12));
    assert_eq!(&ibig!(-3) * -4, ibig!(12));
    assert_eq!(&ibig!(-3) * &-4, ibig!(12));
    assert_eq!(-4 * ibig!(-3), ibig!(12));
    assert_eq!(-4 * &ibig!(-3), ibig!(12));
    assert_eq!(&-4 * ibig!(-3), ibig!(12));
    assert_eq!(&-4 * &ibig!(-3), ibig!(12));
    let mut x = ibig!(-3);
    x *= 2;
    x *= &-2;
    assert_eq!(x, ibig!(12));
}

#[test]
fn test_mul_ubig_ibig() {
    let test_cases = [
        (ubig!(0), ibig!(4), ibig!(0)),
        (ubig!(0), ibig!(1) << 100, ibig!(0)),
        (ubig!(4), ibig!(0), ibig!(0)),
        (ubig!(1) << 100, ibig!(0), ibig!(0)),
        (ubig!(3), ibig!(4), ibig!(12)),
        (ubig!(3), ibig!(-4), ibig!(-12)),
        (
            ubig!(0x123456789abc),
            ibig!(0x444333222111fff),
            ibig!(0x4daae4d8531f8de7e1fb5ae544),
        ),
        (
            ubig!(0x123456789abc),
            ibig!(-0x444333222111fff),
            ibig!(-0x4daae4d8531f8de7e1fb5ae544),
        ),
        (
            ubig!(1),
            ibig!(-0x123456789123456789123456789123456789),
            ibig!(-0x123456789123456789123456789123456789),
        ),
        (
            ubig!(0x10),
            ibig!(-0x123456789123456789123456789123456789),
            ibig!(-0x1234567891234567891234567891234567890),
        ),
        (
            ubig!(0x1000000000000000),
            ibig!(-0x123456789123456789123456789123456789),
            ibig!(-0x123456789123456789123456789123456789000000000000000),
        ),
        (
            ubig!(0x123456789123456789123456789123456789123456789123456789),
            ibig!(-0xabcdefabcdefabcdefabcdefabcdef),
            ibig!(-0xc379ab6dbd40ef67e528bfffd3039491348e20491348e20491348d5ccf67db24c3a1cca8f7891375de7),
        ),
        (ubig!(5), ibig!(-1) << 50, ibig!(-5) << 50),
        (ubig!(5), ibig!(-1) << 100, ibig!(-5) << 100),
    ];

    for (a, b, c) in &test_cases {
        assert_eq!(a * b, *c);
        assert_eq!(a.clone() * b, *c);
        assert_eq!(a * b.clone(), *c);
        assert_eq!(a.clone() * b.clone(), *c);

        let mut x = b.clone();
        x *= a;
        assert_eq!(x, *c);

        let mut x = b.clone();
        x *= a.clone();
        assert_eq!(x, *c);
    }
}

#[test]
fn test_sqr() {
    let test_cases = [
        (ubig!(0), ubig!(0)),
        (ubig!(1), ubig!(1)),
        (ubig!(10), ubig!(100)),
        (ubig!(1) << 16, ubig!(1) << 32),
        ((ubig!(1) << 64) - ubig!(1), (ubig!(1) << 128) - (ubig!(1) << 65) + ubig!(1)),
        ((ubig!(1) << 128) - ubig!(2), (ubig!(1) << 256) - (ubig!(1) << 130) + ubig!(4)),
        ((ubig!(1) << 128) - ubig!(2), (ubig!(1) << 256) - (ubig!(1) << 130) + ubig!(4)),
    ];

    for (a, b) in test_cases {
        assert_eq!(a.sqr(), b);
        assert_eq!((-a).sqr(), b);
    }

    // 3^[25, 50, 100, 200, 400, 800]
    let pow3 = [
        ubig!(847288609443),
        ubig!(717897987691852588770249),
        ubig!(515377520732011331036461129765621272702107522001),
        ubig!(265613988875874769338781322035779626829233452653394495974574961739092490901302182994384699044001),
        ubig!(70550791086553325712464271575934796216507949612787315762871223209262085551582934156579298529447134158154952334825355911866929793071824566694145084454535257027960285323760313192443283334088001),
        ubig!(4977414122938492192881464029729961679802517669640314331069754317413863193300588672960378941038799444233797200629740876278809425638436874294137213623651683084623545115805694417048191856898335577690331770093271154442020977681305435856437590481321498962517248672813060123683011804992094505499691756946329466238029256908317387659245893361869285485179777099016847012698558309358412176001),
    ];
    for ab in pow3.windows(2) {
        let a = ab.first().unwrap();
        let b = ab.last().unwrap();
        assert_eq!(&a.sqr(), b);
        assert_eq!(&(-a).sqr(), b);
    }
}

/// Operand word counts whose products go through the transform-based multiplication, including
/// sizes where the transform coefficients straddle word boundaries (with 32-bit and 64-bit words).
const LARGE_MUL_WORDS: [usize; 7] = [4000, 4001, 4050, 4096, 4097, 5000, 65537];

#[test]
fn test_sqr_two_pow_minus_d_large() {
    use dashu_int::{UBig, Word};

    // (2^n - d)^2 = 2^(2n) - d * 2^(n+1) + d^2
    let ds = [
        ubig!(1),
        ubig!(2),
        (ubig!(1) << 64) - ubig!(2),
        ubig!(1) << 64,
    ];
    for words in LARGE_MUL_WORDS {
        let n = words * Word::BITS as usize;
        for d in &ds {
            let a = (UBig::ONE << n) - d;
            let expected = (UBig::ONE << (2 * n)) - (d << (n + 1)) + d * d;
            assert!(a.sqr() == expected, "sqr, words = {words}, d = {d}");
            assert!(&a * &a == expected, "mul, words = {words}, d = {d}");
        }
    }
}

#[test]
fn test_mul_all_ones_large() {
    use dashu_int::{UBig, Word};

    // Pseudo-random words that are each all ones, zero or one (long carry chains).
    fn words(len: usize) -> Vec<Word> {
        let mut s: u64 = 1;
        (0..len)
            .map(|_| {
                s ^= s << 13;
                s ^= s >> 7;
                s ^= s << 17;
                if s % 2 == 0 {
                    Word::MAX
                } else {
                    (s as Word) & 1
                }
            })
            .collect()
    }

    // a = 2^n - 1, so a * y = (y << n) - y
    let check = |a_words: usize, y: &UBig| {
        let n = a_words * Word::BITS as usize;
        let a = (UBig::ONE << n) - UBig::ONE;
        let expected = (y << n) - y;
        assert!(&a * y == expected, "a_words = {a_words}, y = {y:?}");
        assert!(y * &a == expected, "a_words = {a_words}, y = {y:?}");
    };
    for len in LARGE_MUL_WORDS {
        let x = UBig::from_words(&words(len));
        check(len, &x);
        check(len, &(&x - UBig::ONE));
        check(len, &((UBig::ONE << (len * Word::BITS as usize)) - ubig!(2)));
    }
    // unbalanced operands (the transform of the short operand is reused across chunks of the
    // long one)
    check(2500, &UBig::from_words(&words(15000)));
    check(4000, &UBig::from_words(&words(13000)));
}

/// Public `UBig::sqr` vs multiplication over the simple-kernel size range and
/// carry-heavy patterns (moved out of `src/sqr/simple.rs`).
mod sqr_matches_mul {
    use dashu_int::{UBig, Word};

    fn pattern_words(len: usize, step: u64) -> Vec<Word> {
        (0..len)
            .map(|i| {
                let w = (i as u64 + 1).wrapping_mul(step).wrapping_add(i as u64) as Word;
                if i + 1 == len && w == 0 {
                    1
                } else {
                    w
                }
            })
            .collect()
    }

    /// Fixed step constants (odd, mixed bit runs) — one operand flavor per
    /// former random seed.
    const STEPS: [u64; 6] = [
        0x0123_4567_89ab_cdef,
        0xfedc_ba98_7654_3211,
        0x1357_9bdf_2468_ace1,
        0x0f0f_0f0f_0f0f_0f0f,
        0x3333_3333_3333_3335,
        0x5eed_5eed_5eed_5eed,
    ];

    #[test]
    fn sqr_matches_mul_simple_range() {
        // sizes 2..=128 span simple directly (<=30) and as the basecase of karatsuba/toom
        for words in 2..=128 {
            for &step in &STEPS {
                let a = UBig::from_words(&pattern_words(words, step));
                assert_eq!(a.sqr(), &a * &a, "sqr != mul at words={words} step={step:#x}");
            }
        }
    }

    #[test]
    fn sqr_matches_mul_adversarial() {
        // patterns that stress carry propagation: all-ones, single high bit, mixed
        for words in [2, 3, 4, 5, 7, 8, 15, 16, 17, 30, 31, 32, 48] {
            let ones = vec![Word::MAX; words];
            let a = UBig::from_words(&ones);
            assert_eq!(a.sqr(), &a * &a, "all-ones mismatch at words={words}");

            let mut hi: Vec<Word> = vec![0; words];
            hi[words - 1] = Word::MAX;
            let a = UBig::from_words(&hi);
            assert_eq!(a.sqr(), &a * &a, "single-high-bit mismatch at words={words}");

            let mixed: Vec<Word> = (0..words)
                .map(|k| {
                    if k % 2 == 0 {
                        Word::MAX
                    } else {
                        Word::from(1u8)
                    }
                })
                .collect();
            let a = UBig::from_words(&mixed);
            assert_eq!(a.sqr(), &a * &a, "mixed mismatch at words={words}");
        }
    }
}

/// Public-dispatcher budget regression for shapes in and around the Toom-4x2 band
/// (moved out of `src/mul/toom_4_2.rs`).
#[test]
fn toom42_dispatch_budget_sweep() {
    use dashu_int::{UBig, Word};
    fn pattern_words(len: usize, step: u64) -> Vec<Word> {
        (0..len)
            .map(|i| {
                let w = (i as u64 + 1).wrapping_mul(step).wrapping_add(i as u64) as Word;
                if i + 1 == len && w == 0 {
                    1
                } else {
                    w
                }
            })
            .collect()
    }
    for &ys in &[96usize, 128, 256, 512, 1024] {
        for &ratio in &[1.5f64, 2.0, 2.6, 4.0] {
            let xs = ((ys as f64) * ratio).round() as usize;
            if xs < ys {
                continue;
            }
            let a = pattern_words(xs, 0x5150_5150_5150_5151);
            let b = pattern_words(ys, 0xc0de_c0de_c0de_c0df);
            let ua = UBig::from_words(&a);
            let ub = UBig::from_words(&b);
            let ub1 = &ub - 1u8;
            let full = &ua * &ub;
            let part = &ua * &ub1;
            assert_eq!(full - &part, ua, "identity failed at {xs}x{ys}");
        }
    }
}
