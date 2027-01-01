use dashu_base::SquareRoot;
use dashu_int::ops::{ExtendedGcd, Gcd, PartialEuclid};
use dashu_int::{IBig, UBig};

mod helpers;

use helpers::{
    check_partial_euclid, euclid_backwards, euclid_sequence, fib_pair, first_crossing,
    pattern_number, WORD_BITS,
};

#[test]
fn test_gcd_ubig_ibig() {
    // test cases (x, y, gcd(x,y))
    let test_cases = [
        // trivial cases
        (ubig!(0), ubig!(123), ubig!(123)),
        (ubig!(123), ubig!(0), ubig!(123)),
        (ubig!(1), ubig!(123), ubig!(1)),
        (ubig!(123), ubig!(1), ubig!(1)),
        (ubig!(123), ubig!(123), ubig!(123)),
        (
            ubig!(0),
            ubig!(0x123456789123456789123456789123456789),
            ubig!(0x123456789123456789123456789123456789),
        ),
        (ubig!(1), ubig!(0x123456789123456789123456789123456789), ubig!(1)),
        (
            ubig!(0x123456789123456789123456789123456789),
            ubig!(0x123456789123456789123456789123456789),
            ubig!(0x123456789123456789123456789123456789),
        ),
        (
            ubig!(0),
            ubig!(0x100000000000000000000000000000000000000000000000000000000000000000000000009d),
            ubig!(0x100000000000000000000000000000000000000000000000000000000000000000000000009d),
        ),
        (
            ubig!(1),
            ubig!(0x100000000000000000000000000000000000000000000000000000000000000000000000009d),
            ubig!(1),
        ),
        // small cases
        (ubig!(3), ubig!(7), ubig!(1)),
        (ubig!(8), ubig!(9), ubig!(1)),
        (ubig!(9), ubig!(8), ubig!(1)),
        (ubig!(42), ubig!(56), ubig!(14)),
        (ubig!(7966496), ubig!(314080416), ubig!(32)),
        // big cases
        (
            ubig!(0xffffffffffffffffffffffff1), // largest prime under 2^100
            ubig!(0x7ffffffffffffffffffffff8d), // largest prime under 2^99
            ubig!(1),
        ),
        (
            ubig!(0xffffffffffffffffffffffffffffff61), // largest prime under 2^128
            ubig!(0xffffffffffffffffffffffffffffff53), // second largest prime under 2^128
            ubig!(1),
        ),
        (
            ubig!(0x3ffffffffffffffffffffffffffffffffffffd), // largest prime under 2^150
            ubig!(0x1fffffffffffffffffffffffffffffffffffe1), // largest prime under 2^149
            ubig!(1),
        ),
        (ubig!(0x123456789123456789123456789123456789), ubig!(0x987654321), ubig!(0x2d)),
        (
            ubig!(0x123456789123456789123456789123456789),
            ubig!(0x987654321987654321987654321987654321),
            ubig!(0x2d00000002d00000002d00000002d),
        ),
        (
            ubig!(0x5a4653ca673768565b41f775d6947d55cf3813d1), // 3^100
            ubig!(0x1000000000000000000000000000000000000000),
            ubig!(1),
        ),
        (
            ubig!(0x1000000000000000000000000000000000000000000000000eb), // first prime after 2^200
            ubig!(0x100000000000000000000000000000000000000000000000000000000000000000000000009d), // first prime after 2^300
            ubig!(1),
        ),
        (
            ubig!(0x100000000000000000000000000000000000000000000000000000000000000000000000009d),
            ubig!(0x100000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000b5), // first prime after 2^400
            ubig!(1),
        ),
        (
            ubig!(0x123456789),
            ubig!(0x100000000000000000000000000000000000000000000000000000000000000000000000009d),
            ubig!(1),
        ),
        (
            ubig!(0x123456789123456789123456789),
            ubig!(0x100000000000000000000000000000000000000000000000000000000000000000000000009d),
            ubig!(1),
        ),
        (
            ubig!(9541590761809372806823445181494772614224189786781),
            ubig!(269120040206265862655074245332316974136638590557129744496105952360956998867985564496114298920939436079650169510482532190861609609644663884343086721587551983677544514295),
            ubig!(1),
        ),
        (
            ubig!(82374668589351327716850961655220860777198309362585356767551962516307253429467315703959898802658586372875264763319007374387473758850822495865554449187711436126),
            ubig!(26670195456596011221424694237548782549589802807766865293275505988717182112618046143878494843215456811172970603344701167285123673971424775466198384682101501381319877471305282410925936647623427837324275758273098197674268400910393213728144245761180650830272102839801127045093737937200818),
            ubig!(6),
        ),
        // random cases
        (ubig!(2032), ubig!(494444716490368), ubig!(16)),
        (ubig!(188), ubig!(614678047460453929180024679), ubig!(47)),
        (ubig!(22725712718635), ubig!(2072275484441518576), ubig!(37)),
    ];

    for (a, b, c) in &test_cases {
        let ia = -a.clone();
        let ib = -b.clone();

        assert_eq!(&a.gcd(b), c);
        assert_eq!(&a.gcd(b.clone()), c);
        assert_eq!(&b.gcd(a), c);
        assert_eq!(&b.clone().gcd(a), c);
        assert_eq!(&(&ia).gcd(&ib), c);
        assert_eq!(&(&ia).gcd(ib.clone()), c);
        assert_eq!(&(&ib).gcd(&ia), c);
        assert_eq!(&(ib.clone()).gcd(&ia), c);

        let (g, x, y) = a.gcd_ext(b);
        assert_eq!(&g, c);
        assert_eq!(x * a + y * b, g.into());
        let (g, y, x) = b.gcd_ext(a);
        assert_eq!(&g, c);
        assert_eq!(x * a + y * b, g.into());

        let (g, x, y) = (&ia).gcd_ext(&ib);
        assert_eq!(&g, c);
        assert_eq!(x * &ia + y * &ib, g.into());
        let (g, y, x) = (&ib).gcd_ext(&ia);
        assert_eq!(&g, c);
        assert_eq!(x * &ia + y * &ib, g.into());
    }
}

#[test]
fn test_gcd_ext_one_divides_the_other() {
    // Regression: when one operand is a multiple of the other, the Bézout
    // cofactor of the larger operand is zero, so reconstructing it as
    // `(g - rhs*b) / lhs` divides a value with fewer words than `lhs`. For
    // operands past the multi-word (≈5-word) threshold this tripped
    // `assert!(lhs_len >= n)` in the divider, e.g. `gcd_ext(2^320, 2^160)`.
    let cases = [
        (ubig!(1) << 320, ubig!(1) << 160),
        (ubig!(1) << 512, ubig!(1) << 64),
        ((ubig!(1) << 320) * ubig!(3), ubig!(1) << 160),
        (ubig!(1) << 4096, ubig!(1) << 320),
    ];
    for (a, b) in &cases {
        let c = a.gcd(b);
        let (g, x, y) = a.gcd_ext(b);
        assert_eq!(&g, &c);
        assert_eq!(x * a + y * b, g.into());
        let (g, x, y) = b.gcd_ext(a);
        assert_eq!(&g, &c);
        assert_eq!(x * b + y * a, g.into());
    }
}

#[test]
#[should_panic]
fn test_gcd_0() {
    let _ = ubig!(0).gcd(ubig!(0));
}

#[test]
#[should_panic]
fn test_gcd_ext_0() {
    let _ = ubig!(0).gcd_ext(ubig!(0));
}

#[test]
fn test_gcd_large_lopsided_reduction() {
    // Regression test: the gcd scratchpad is reserved once from the *initial* operand
    // lengths, but each euclidean step's division dispatches on the *current* lengths.
    // Before the fix, two large, similarly-sized operands (zero initial scratch) that
    // later reduced through a lopsided euclidean step (divisor > 48 words and quotient
    // > 32 words, taking the Burnikel-Ziegler + Karatsuba path) aborted with
    // "internal error: not enough memory allocated" in both debug and release.
    use dashu_int::Word;

    // Build a reduction that starts from similar-sized operands (so the initial division
    // is "simple" and reserves zero scratch) but reaches a lopsided Burnikel-Ziegler
    // step. Let R (~100 words), Q (~50 words), L = Q*R + 1 (~150 words); then
    //   gcd(L+R, L): step 1 (L+R)/L has quotient 1  -> next pair (L, R)
    //                step 2  L/R has quotient Q (>32 words) with divisor R (>48 words)
    //                -> Burnikel-Ziegler + Karatsuba, the under-reserved step.
    // R and Q are fixed all-ones values chosen only for their size; the path is selected
    // by operand length, not value.
    let r = (ubig!(1) << (100 * Word::BITS as usize)) - ubig!(1); // ~100 words
    let q = (ubig!(1) << (50 * Word::BITS as usize)) - ubig!(1); // ~50 words
    let l = &q * &r + ubig!(1);
    let a = &l + &r; // L + R
    let b = l; // L

    // gcd(L+R, L) = gcd(L, R) = gcd(Q*R+1, R) = gcd(1, R) = 1.
    assert_eq!((&a).gcd(&b), ubig!(1));
}

/// Fixed-width deterministic regression subset for the bounded gcd property
/// suite in `gcd_prop.rs`.
#[test]
fn test_gcd_ext_fixed_widths() {
    use dashu_int::UBig;

    for bits in [16usize, 32, 64, 128, 512, 2_048] {
        let a = (UBig::ONE << bits) + ubig!(0x1234_5679) + 1u8;
        let b = (UBig::ONE << (bits / 2)) + ubig!(0x9876_5431) + 1u8;
        let (g, ca, cb) = (&a).gcd_ext(&b);
        assert_eq!(g, (&a).gcd(&b));
        assert_eq!(&a % &g, UBig::ZERO);
        assert_eq!(&b % &g, UBig::ZERO);
        assert_eq!(a * ca + b * cb, g.into());
    }
}

/// Check `gcd_ext` in both operand orders against `gcd` and the Bezout identity.
fn check_gcd_ext(a: &dashu_int::UBig, b: &dashu_int::UBig) {
    use dashu_int::IBig;
    for (x, y) in [(a, b), (b, a)] {
        let g = x.gcd(y);
        let (g_ext, s, t) = x.gcd_ext(y);
        assert_eq!(g_ext, g, "gcd of {x:?} and {y:?}");
        assert_eq!(
            s * IBig::from(x.clone()) + t * IBig::from(y.clone()),
            IBig::from(g),
            "Bezout identity for {x:?} and {y:?}"
        );
    }
}

#[test]
fn test_gcd_ext_large_cofactor_shapes() {
    use dashu_int::Word;

    // Pseudo-random operand with `n` 64-bit words.
    fn words(seed: u64, n: usize) -> UBig {
        let mut s = seed;
        let mut bytes = Vec::new();
        for _ in 0..n {
            s = s.wrapping_add(0x9E3779B97F4A7C15);
            let mut z = s;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
            bytes.extend_from_slice(&(z ^ (z >> 31)).to_le_bytes());
        }
        *bytes.last_mut().unwrap() |= 0x80;
        UBig::from_le_bytes(&bytes)
    }

    // A large common factor makes the Bezout coefficients much shorter than the operands,
    // so the products and divisions recovering them are unbalanced.
    for (g_len, x_len, y_len) in [
        (1, 96, 96),
        (30, 96, 96),
        (48, 96, 96),
        (49, 96, 96),
        (50, 96, 96),
        (60, 96, 96),
        (50, 95, 95),
        (50, 95, 96),
        (49, 97, 97),
        (100, 150, 149),
        (200, 110, 100),
        (120, 300, 290),
    ] {
        let g = words(0x1234, g_len);
        check_gcd_ext(&(&g * words(1, x_len)), &(&g * words(2, y_len)));
    }
    // cofactors differing by 2
    let x = (words(7, 96) << 1) + UBig::ONE;
    for g_len in [30, 49] {
        let g = words(0x1234, g_len);
        check_gcd_ext(&(&g * (&x + ubig!(2))), &(&g * &x));
    }

    // sparse operands with long runs of zero words
    let one = UBig::ONE;
    let three = ubig!(3);
    check_gcd_ext(&(&one << 7360), &((&three << 5184) + (&one << 3712) + (&one << 3392)));
    check_gcd_ext(&(&one << 7360), &((&three << 5184) + (&one << 3712)));
    check_gcd_ext(&(&one << 9216), &((&three << 3136) + (&three << 9216)));
    check_gcd_ext(&(&one << 640), &((&three << 64) + (&one << 640)));
    // a quotient of 1 applied to a coefficient that is longer than the other one
    check_gcd_ext(&(&one << (64 * 35)), &((&three << (64 * 18)) + (&one << (64 * 17)) + &one));
    check_gcd_ext(
        &(&one << (64 * 39)),
        &((&three << (64 * 22)) + (&one << (64 * 21)) + (&one << 256)),
    );
    let w = Word::BITS as usize;
    for (hi, mid, lo) in [(115, 81, 58), (115, 81, 53), (144, 49, 0), (200, 130, 61)] {
        let b = (&three << (mid * w)) + (&one << (lo * w)) + (&one << (lo * w / 2));
        check_gcd_ext(&(&one << (hi * w)), &b);
        check_gcd_ext(&((&one << (hi * w)) + &b), &(&b * &three));
    }
}

#[test]
fn test_partial_euclid_fixed() {
    let test_cases = [
        // (a, b, bound)
        // bound below every element: run the sequence to the end
        (ubig!(144), ubig!(89), ubig!(0)), // (1, 0): gcd(144, 89) = 1
        // small word-sized cases
        (ubig!(144), ubig!(89), ubig!(13)), // (21, 13)
        (ubig!(144), ubig!(89), ubig!(12)), // (13, 8)
        // bound exactly equal to a remainder
        (ubig!(100), ubig!(30), ubig!(10)), // (30, 10)
        // the sequence terminates (curr == 0) before crossing the bound
        (ubig!(100), ubig!(30), ubig!(9)), // (10, 0)
        (ubig!(100), ubig!(20), ubig!(5)), // b divides a: (20, 0)
        // b is already below the bound
        (ubig!(100), ubig!(5), ubig!(10)), // (100, 5)
        (ubig!(100), ubig!(1), ubig!(1)),  // (100, 1)
        // multi-word cases (values cross-checked with the reference below)
        (ubig!(34889), ubig!(12125), ubig!(186)), // (237, 64)
        (
            ubig!(0xffffffffffffffffffffffff1), // largest prime under 2^100
            ubig!(0x7ffffffffffffffffffffff8d), // largest prime under 2^99
            ubig!(0x3ffffffffffffffffffffff),   // ~2^98
        ),
        (
            ubig!(0x1000000000000000000000000000000000000000000000000eb), // prime after 2^200
            ubig!(0x3ffffffffffffffffffffffffffffffffffffd),              // prime under 2^150
            ubig!(0x1fffffffffffffffffffffffff),                          // ~2^133
        ),
        (
            ubig!(0x100000000000000000000000000000000000000000000000000000000000000000000000009d), // prime after 2^300
            ubig!(0x1000000000000000000000000000000000000000000000000eb), // prime after 2^200
            ubig!(0x10000000000000000000000000000000),                    // 2^133
        ),
    ];

    for (a, b, bound) in &test_cases {
        check_partial_euclid(a, b, bound);
    }
}

#[test]
fn test_partial_euclid_dword_guess_path() {
    // Operands of more than `MIN_DWORD_GUESS_LEN` (300) words exercise the
    // double word Lehmer guess with the bound-aware early stop.
    use dashu_int::Word;

    let w = Word::BITS as usize;
    let a = (UBig::ONE << (400 * w)) - ubig!(1); // ~400 words
    let b = (UBig::ONE << (399 * w)) - ubig!(1); // ~399 words
    let bound = (UBig::ONE << (200 * w)) - ubig!(1);
    check_partial_euclid(&a, &b, &bound);

    // a bound deep in the sequence, forcing the reduction to continue through
    // the word-guess phase after the operands have shrunk below 300 words
    let bound2 = (UBig::ONE << (30 * w)) - ubig!(1);
    check_partial_euclid(&a, &b, &bound2);
}

#[test]
fn test_partial_euclid_dword_guess_stress() {
    // End-to-end stress for the bound-aware margin inside the double word
    // Lehmer guesses (operands of at least `MIN_DWORD_GUESS_LEN` words). The
    // pairs below shrink slowly through the double word regime (long runs of
    // small quotients compose into deep guesses), and the bounds are taken
    // at sequence elements and their ±1 neighbors, so a composed step that
    // jumps over the exact crossing pair is caught.
    use dashu_int::Word;

    // Pseudo-random operand with `n` words (same generator as in
    // `test_gcd_ext_large_cofactor_shapes`).
    fn words(seed: u64, n: usize) -> UBig {
        let mut s = seed;
        let mut bytes = Vec::new();
        for _ in 0..n {
            s = s.wrapping_add(0x9E3779B97F4A7C15);
            let mut z = s;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
            bytes.extend_from_slice(&(z ^ (z >> 31)).to_le_bytes());
        }
        *bytes.last_mut().unwrap() |= 0x80;
        UBig::from_le_bytes(&bytes)
    }

    // (F(n+1), F(n)) by fast doubling: every quotient of the Euclid sequence
    // of a consecutive Fibonacci pair is 1, the slowest possible descent.
    fn fib_pair(n: usize) -> (UBig, UBig) {
        let (mut fa, mut fb) = (UBig::ZERO, UBig::ONE); // F(0), F(1)
        for bit in (0..usize::BITS - n.leading_zeros()).rev() {
            // (F(2k), F(2k+1)) = (F(k)*(2*F(k+1) - F(k)), F(k)^2 + F(k+1)^2)
            let t = &fb * ubig!(2) - &fa;
            let c = &fa * &t;
            let d = fa.sqr() + fb.sqr();
            if (n >> bit) & 1 == 0 {
                fa = c;
                fb = d;
            } else {
                fa = d.clone();
                fb = c + d;
            }
        }
        (fb, fa)
    }

    let w = Word::BITS as usize;
    let cases = [
        (words(0xABCD, 320), words(0x1234, 300)),
        (words(0xBEEF, 400), words(0x5678, 350)), // descends through the threshold
        ((UBig::ONE << (w * 320)) - UBig::ONE, (UBig::ONE << (w * 301)) - UBig::ONE),
        fib_pair(28_000), // ~300 words, ~28000 quotient-1 sub-steps
    ];

    for (a, b) in &cases {
        let seq = euclid_sequence(a, b);
        let n = seq.len();
        for &idx in &[1usize, n / 8, n / 4, n / 2, (3 * n) / 4, n - 3, n - 2] {
            let r = &seq[idx];
            if r == &UBig::ZERO {
                continue;
            }
            for bound in [r - UBig::ONE, r.clone(), r + UBig::ONE] {
                if &bound >= a {
                    continue;
                }
                check_partial_euclid(a, b, &bound);
            }
        }
    }
}

#[test]
fn test_partial_euclid_ibig() {
    // IBig runs the sequence on the absolute values; the remainders are
    // unsigned regardless of the operand signs.
    for (a, b) in [
        (ibig!(34889), ibig!(12125)),
        (ibig!(34889), ibig!(-12125)),
        (ibig!(-34889), ibig!(12125)),
        (ibig!(-34889), ibig!(-12125)),
    ] {
        let (prev, curr) = a.clone().partial_euclid(b.clone(), &ubig!(186));
        assert_eq!((prev, curr), (ubig!(237), ubig!(64)));

        // reference receivers
        let (prev, curr) = (&a).partial_euclid(&b, &ubig!(186));
        assert_eq!((prev, curr), (ubig!(237), ubig!(64)));
    }

    // mixed unsigned/signed operands
    let (prev, curr) = ubig!(34889).partial_euclid(ibig!(-12125), &ubig!(186));
    assert_eq!((prev, curr), (ubig!(237), ubig!(64)));
    let (prev, curr) = ibig!(-34889).partial_euclid(ubig!(12125), &ubig!(186));
    assert_eq!((prev, curr), (ubig!(237), ubig!(64)));
}

#[test]
#[should_panic(expected = "partial_euclid requires a > b")]
fn test_partial_euclid_panic_ibig_abs() {
    // |5| == |-5| violates the precondition
    let _ = ibig!(5).partial_euclid(ibig!(-5), &ubig!(1));
}

#[test]
#[should_panic(expected = "partial_euclid requires a > b")]
fn test_partial_euclid_panic_a_le_b() {
    let _ = ubig!(5).partial_euclid(ubig!(5), &ubig!(1));
}

#[test]
#[should_panic(expected = "partial_euclid requires a > bound")]
fn test_partial_euclid_panic_a_le_bound() {
    let _ = ubig!(5).partial_euclid(ubig!(3), &ubig!(5));
}

#[test]
fn test_partial_euclid_cornacchia() {
    // End-to-end validation of the exact crossing semantics with Cornacchia's
    // method (Basilla 2004): solve x^2 + d*y^2 = m for small parameters.
    //
    // With a square root r of -d mod m reduced to r <= m/2 and r > sqrt(m),
    // the Euclid sequence of (m, r) stops at the first remainder curr <=
    // sqrt(m), and the check "(m - curr^2) is a perfect-square multiple of d"
    // must succeed for that solution's root. Soundness is additionally
    // verified for every root in range: whenever the check passes, the
    // recovered pair must satisfy the equation.
    fn isqrt(n: u64) -> u64 {
        let mut r = 0u64;
        while (r + 1) * (r + 1) <= n {
            r += 1;
        }
        r
    }

    for m in [
        5u64, 13, 17, 25, 29, 37, 41, 53, 61, 65, 73, 85, 89, 97, 101, 109,
    ] {
        let isq = isqrt(m);
        for d in [1u64, 2, 3, 5, 7, 13] {
            if d >= m || gcd_u64(m, d) != 1 {
                continue; // requires gcd(d, m) = 1 and m > d
            }
            let neg_d = m - d; // -d mod m (d < m)

            // soundness for every square root of -d in (sqrt(m), m/2]
            for t in (isq + 1)..=(m / 2) {
                if (t * t) % m != neg_d {
                    continue;
                }
                let (prev, curr) = UBig::from(m).partial_euclid(UBig::from(t), &UBig::from(isq));
                assert!(prev > UBig::from(isq));
                assert!(curr <= UBig::from(isq));
                let curr = u64::try_from(curr).unwrap();
                if curr >= 1 && (m - curr * curr) % d == 0 {
                    let y = (m - curr * curr) / d;
                    let ys = isqrt(y);
                    if ys * ys == y {
                        // the recovered pair must solve the equation
                        assert_eq!(curr * curr + d * ys * ys, m, "m = {m}, d = {d}, t = {t}");
                    }
                }
            }

            // completeness: for every primitive solution, if its root reduced
            // to r <= m/2 stays above sqrt(m), Cornacchia must recover it
            for x in 1..=isq {
                let rem = m - x * x;
                if rem % d != 0 {
                    continue;
                }
                let y = rem / d;
                let ys = isqrt(y);
                if ys * ys != y || gcd_u64(x, ys) != 1 {
                    continue;
                }
                // r = x * y^{-1} mod m
                let mut inv = 1u64;
                while (inv * ys) % m != 1 {
                    inv += 1;
                }
                let r = (x % m) * inv % m;
                let r = r.min(m - r);
                if r <= isq {
                    continue; // degenerate root, out of Cornacchia's range
                }
                let (prev, curr) = UBig::from(m).partial_euclid(UBig::from(r), &UBig::from(isq));
                let curr = u64::try_from(curr).unwrap();
                assert!(curr <= isq && u64::try_from(prev).unwrap() > isq);
                assert!(
                    curr * curr <= m && (m - curr * curr) % d == 0,
                    "Cornacchia failed to recover the solution for m = {m}, d = {d}, r = {r}"
                );
                let y2 = (m - curr * curr) / d;
                let ys2 = isqrt(y2);
                assert_eq!(
                    ys2 * ys2,
                    y2,
                    "Cornacchia check not a perfect square for m = {m}, d = {d}, r = {r}"
                );
            }
        }
    }
}

fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

/// A pseudo-random operand of `bits` bits (a multiple of the word width):
/// an arbitrary limb pattern from a deterministic walk.
fn pattern_bits(bits: usize, seed: u64) -> UBig {
    assert!(bits % WORD_BITS == 0);
    pattern_number(bits / WORD_BITS, seed)
}

/// A Euclid sequence built backwards until its operands exceed `bits` bits:
/// every `small_mod`-th quotient is small (1 to 3), the others spread over
/// `width` bits (at most a word, so that the remainders pass through every
/// word length). The sequence ends at the pair `(2g, g)` (so its gcd is `g`),
/// and the remainders are listed from the operands down to `g`: the pair
/// starting at any entry is an exact pair of that size with gcd `g`.
fn mixed_sequence(bits: usize, width: u64, small_mod: u64, mut state: u64, g: &UBig) -> Vec<UBig> {
    let width = width.min(WORD_BITS as u64);
    // the remainders from the last pair up to the first, one quotient at a time
    let mut reversed = vec![g.clone(), g << 1];
    for i in 0.. {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        let q = if small_mod > 0 && i % small_mod == 0 {
            1 + state % 3
        } else {
            1 + (state ^ state >> 32) % (1 << width)
        };
        let next = &reversed[reversed.len() - 1] * q + &reversed[reversed.len() - 2];
        reversed.push(next);
        if reversed.last().unwrap().bit_len() > bits {
            break;
        }
    }
    reversed.reverse();
    reversed
}

/// The suffix of `sequence` starting at its first remainder of at most `bits`
/// bits (of exactly `words` words when `words` is set).
fn suffix_from(sequence: &[UBig], bits: usize, words: Option<usize>) -> &[UBig] {
    let _ = &bits;
    let start = sequence
        .iter()
        .position(|r| match words {
            Some(words) => r.as_words().len() == words,
            None => r.bit_len() <= bits,
        })
        .unwrap();
    &sequence[start..]
}

/// `gcd` through the `UBig` and `IBig` paths in both orders and all sign
/// combinations, and `gcd_ext` through the Bezout identity.
fn check_gcd_and_ext(a: &UBig, b: &UBig, g: &UBig) {
    assert!(a > b);
    for (x, y) in [(a, b), (b, a)] {
        assert_eq!(&x.gcd(y), g, "gcd({x:?}, {y:?})");
        assert_eq!(&(&x.clone()).gcd(&y.clone()), g);
        let (ix, iy) = (IBig::from(x.clone()), IBig::from(y.clone()));
        for sx in [1i8, -1i8] {
            for sy in [1i8, -1i8] {
                let (jx, jy) = (&ix * sx, &iy * sy);
                assert_eq!(&(&jx).gcd(&jy), g, "gcd({jx:?}, {jy:?})");
                assert_eq!(&jx.clone().gcd(jy.clone()), g);

                let (gg, cx, cy) = jx.clone().gcd_ext(&jy);
                assert_eq!(gg, *g, "gcd_ext({jx:?}, {jy:?})");
                assert_eq!(
                    cx * &jx + cy * &jy,
                    IBig::from(gg),
                    "Bezout identity for ({jx:?}, {jy:?})"
                );
            }
        }
    }
}

/// The three operations of the GCD family on an ordered pair with a known
/// gcd, whose contiguous sequence of remainders `[a, b, r_2, ...]` is listed:
/// `partial_euclid` must stop at the first pair of the sequence whose second
/// element is at most the bound, for about eight bounds spread over the
/// sequence and the last remainders (where the bound is crossed by the
/// word-sized steps).
fn check_gcd_family(a: &UBig, b: &UBig, g: &UBig, sequence: &[UBig]) {
    check_gcd_and_ext(a, b, g);
    assert!(sequence.len() >= 4 && sequence[0] == *a && sequence[1] == *b);

    let step = (sequence.len() - 3) / 6;
    let bounds: Vec<&UBig> = sequence[2..sequence.len() - 1]
        .iter()
        .step_by(step)
        .chain(&sequence[sequence.len() - 3..sequence.len() - 1])
        .collect();
    assert!(bounds.len() >= 7);
    for bound in bounds {
        let (prev, curr) = (&a.clone()).partial_euclid(&b.clone(), bound);
        let (expected_prev, expected_curr) = first_crossing(sequence, bound);
        assert_eq!(
            (&prev, &curr),
            (&expected_prev, &expected_curr),
            "partial_euclid with bound {bound:?} for ({a:?}, {b:?})"
        );
        assert!(prev > *bound && curr <= *bound);

        let (ia, ib) = (IBig::from(a.clone()), IBig::from(b.clone()));
        let (signed_prev, signed_curr) = (&ia).partial_euclid(&ib, bound);
        assert_eq!((&signed_prev, &signed_curr), (&prev, &curr), "partial_euclid through IBig");
    }
}

/// Regression: a level of the half reduction undoes a division step whose
/// outcome crosses its rule, restoring `x = q * y + r` exactly. The sequence
/// places a two-word quotient right before the target of a child of the top
/// level, where the rule leaves no room for it: the child divides exactly, the
/// remainder falls below the rule, and the step is undone. The quotient after
/// a big one is big as well (the pair is then `(y, tiny)`), so the sequence
/// continues with a huge one. All three drivers pass through the level; the
/// bounds below the big quotients are the ones the undone step used to spoil.
#[test]
fn test_gcd_undone_division_step() {
    let one = UBig::ONE;
    let mut quotients: Vec<UBig> = (0..150u64)
        .map(|i| UBig::from(1 + i * 7919 % 300))
        .collect();
    quotients.push(&one << 128);
    quotients.push(&one << (64 * 112));
    quotients.extend((0..60u64).map(|i| UBig::from(1 + i * 3 % 5)));
    let sequence = euclid_backwards(&quotients, (2, 1));
    let (a, b) = (&sequence[0], &sequence[1]);
    // well above the recursion threshold at every word size
    assert!(a.as_words().len() >= 2 * 128 / 2);
    check_gcd_family(a, b, &UBig::ONE, &sequence);
    // the bounds right after the big quotients
    let big = 150 + 2;
    for bound in &sequence[big..big + 4] {
        let (prev, curr) = (&a.clone()).partial_euclid(&b.clone(), bound);
        let (expected_prev, expected_curr) = first_crossing(&sequence, bound);
        assert_eq!((&prev, &curr), (&expected_prev, &expected_curr));
    }
}

/// `F(k)` by fast doubling.
fn fibonacci(k: usize) -> UBig {
    if k == 0 {
        UBig::ZERO
    } else {
        fib_pair(k - 1).0
    }
}

/// `partial_euclid` on the consecutive Fibonacci pair `(F(n+1), F(n))`, whose
/// sequence is `(F(k+1), F(k))` for `k = n, n-1, ...`: the bound at `F(k)`,
/// one above it (the same crossing pair) and one below it (the next pair) for
/// `k >= 4`, the bound at `F(3)` (one above it is `F(4)` already), and the
/// bounds 1 and 0 at the very end of the sequence.
fn check_partial_euclid_fibonacci(n: usize, ks: &[usize]) {
    let (fa, fb) = fib_pair(n);
    // (bound, expected prev, expected curr)
    let mut cases: Vec<(UBig, UBig, UBig)> = vec![
        (ubig!(1), ubig!(2), ubig!(1)), // (F(3), F(2))
        (ubig!(0), ubig!(1), ubig!(0)), // (F(1), F(0))
        (fibonacci(3), fibonacci(4), fibonacci(3)),
        (&fibonacci(3) - UBig::ONE, fibonacci(3), fibonacci(2)),
    ];
    for &k in ks {
        assert!(k >= 4 && k <= n);
        let fk = fibonacci(k);
        cases.push((fk.clone(), fibonacci(k + 1), fk.clone()));
        cases.push((&fk + UBig::ONE, fibonacci(k + 1), fk.clone()));
        cases.push((&fk - UBig::ONE, fk.clone(), fibonacci(k - 1)));
    }
    for (bound, expected_prev, expected_curr) in &cases {
        assert!(expected_prev > bound && expected_curr <= bound);
        let (prev, curr) = (&fa).partial_euclid(&fb, bound);
        assert_eq!(
            (&prev, &curr),
            (expected_prev, expected_curr),
            "partial_euclid(F({}), F({})) with bound {bound:?}",
            n + 1,
            n
        );
        let (ia, ib) = (IBig::from(fa.clone()), IBig::from(fb.clone()));
        let (signed_prev, signed_curr) = (&ia).partial_euclid(&ib, bound);
        assert_eq!((&signed_prev, &signed_curr), (&prev, &curr));
    }
}

/// Large operands with an exact oracle: a planted gcd times a pair of
/// coprime factors (a backward-built sequence), a gcd planted as the unit of
/// the sequence, unbalanced sizes, and a consecutive Fibonacci pair. Past 128
/// words the larger operand goes through the recursive half reduction at
/// every level of the recursion.
#[test]
fn test_gcd_large_operands() {
    // the sizes in bits, capped at 1024 words for the narrower word widths
    for bits in [4096usize, 16384, 32768].map(|bits| bits.min(1024 * WORD_BITS)) {
        // the planted gcd, the coprime factors from a mixed quotient pattern
        // (the larger operand has the size, the gcd an eighth of it)
        let g = pattern_bits(bits / 8, 0x1234_5678);
        let one = UBig::ONE;
        let full = mixed_sequence(bits - bits / 8, 32, 5, 0x9abc_def0, &one);
        let sequence = suffix_from(&full, bits - bits / 8, None);
        let planted: Vec<UBig> = sequence.iter().map(|r| r * &g).collect();
        assert!(planted[0].bit_len() > bits / 2 && planted[0].bit_len() <= bits);
        check_gcd_family(&planted[0], &planted[1], &g, &planted);

        // the same gcd planted as the unit of the sequence itself, with a
        // huge quotient pattern: the sequence has few, wide steps
        let full = mixed_sequence(bits, 60, 7, 0x0f1e_2d3c, &g);
        let wide = suffix_from(&full, bits, None);
        check_gcd_family(&wide[0], &wide[1], &g, wide);

        // unbalanced: the smaller operand is an eighth of the larger. The first
        // quotient is huge and the sequence then goes on as the one of the
        // smaller operand, built from its first pair
        let full = mixed_sequence(bits / 8, 32, 5, 0x55aa_55aa, &one);
        let small = suffix_from(&full, bits / 8, None);
        let q = pattern_bits(bits - bits / 8, 0x1357_9bdf);
        let mut unbalanced = vec![&q * &small[0] + &small[1]];
        unbalanced.extend_from_slice(small);
        let unbalanced: Vec<UBig> = unbalanced.iter().map(|r| r * &g).collect();
        check_gcd_family(&unbalanced[0], &unbalanced[1], &g, &unbalanced);

        // the worst case of the Euclidean algorithm: every quotient is 1
        let n = bits * 10_000 / 6942;
        let (fa, fb) = fib_pair(n);
        check_gcd_and_ext(&fa, &fb, &UBig::ONE);
        check_partial_euclid_fibonacci(n, &[n / 2, n / 3, n / 10, 300, 64, 4]);
    }
}

/// Around the recursion boundary of the half reduction (the larger operand
/// has at least twice the default threshold of 64 words): with 127 words the
/// Lehmer rounds run alone, from 128 words on the first level recurses, from
/// 256 words on its child does too.
#[test]
fn test_gcd_half_reduction_boundary() {
    let g = pattern_number(3, 0x1234);
    let full = mixed_sequence(300 * WORD_BITS, 32, 5, 0x9abc_def0, &g);
    for words in [126usize, 127, 128, 129, 130, 254, 255, 256, 257, 258] {
        let planted = suffix_from(&full, 0, Some(words));
        let (a, b) = (&planted[0], &planted[1]);
        assert_eq!(a.as_words().len(), words, "{words} words");
        check_gcd_family(a, b, &g, planted);

        // the first Fibonacci number of exactly `words` words with the one
        // before it: the slowest descent, crossing the boundary one step at
        // a time
        let n = (words * WORD_BITS - 1) * 10_000 / 6942;
        let n = (n..)
            .find(|&n| fib_pair(n).0.as_words().len() == words)
            .unwrap();
        let (fa, fb) = fib_pair(n);
        check_gcd_and_ext(&fa, &fb, &UBig::ONE);
        check_partial_euclid_fibonacci(n, &[n - 1, n - 2, n / 2, 4]);
    }
}

/// `partial_euclid` on large operands against the backward-built oracle:
/// the bound at a half-size remainder (the shape Cornacchia's method
/// inspects), one unit above and below it, between two consecutive
/// remainders, at the last remainders, and at zero. The crossing is pinned
/// down exactly through the recursive half reduction and the certified
/// margins of the Lehmer rounds alike.
#[test]
fn test_partial_euclid_large_backward_oracle() {
    for bits in [4096usize, 16384, 32768].map(|bits| bits.min(1024 * WORD_BITS)) {
        let one = UBig::ONE;
        let full = [
            mixed_sequence(bits, 32, 5, 0x1234_5678, &one),
            mixed_sequence(bits, 60, 7, 0x0f1e_2d3c, &one),
            mixed_sequence(bits, 2, 0, 0x55aa_55aa, &one),
        ];
        for full in &full {
            let sequence = suffix_from(full, bits, None);
            let (a, b) = (&sequence[0], &sequence[1]);
            assert!(a.bit_len() > bits / 2, "{} bits", a.bit_len());
            // the first remainder of about half the size
            let half = sequence
                .iter()
                .position(|r| r.bit_len() <= bits / 2)
                .unwrap();
            let last = sequence.len() - 1;
            let bounds = [
                UBig::ZERO,
                sequence[last].clone(),
                sequence[last - 1].clone(),
                &sequence[last - 1] - UBig::ONE,
                &sequence[last - 2] - UBig::ONE,
                sequence[half].clone(),
                &sequence[half] + UBig::ONE,
                &sequence[half] - UBig::ONE,
                &sequence[half - 1] - UBig::ONE,
                (&sequence[half] + &sequence[half + 1]) >> 1,
            ];
            for bound in &bounds {
                let (prev, curr) = (&a.clone()).partial_euclid(&b.clone(), bound);
                let (expected_prev, expected_curr) = first_crossing(sequence, bound);
                assert_eq!(
                    (&prev, &curr),
                    (&expected_prev, &expected_curr),
                    "partial_euclid with bound {bound:?} at {bits} bits"
                );
                assert!(prev > *bound && curr <= *bound);
            }
        }
    }
    // the Cornacchia shape on pseudo-random operands: the bound sits at the
    // square root of the larger operand, against the naive reference walk
    for bits in [4096usize, 16384] {
        let a = pattern_bits(bits, 0xdead_beef);
        let b = &pattern_bits(bits, 0xc0ff_ee11) % &a;
        check_partial_euclid(&a, &b, &a.sqrt());
        check_partial_euclid(&a, &b, &(&a.sqrt() + UBig::ONE));
    }
}
