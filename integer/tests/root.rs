use dashu_int::ops::*;
use dashu_int::{UBig, Word};

mod helpers;
use helpers::check_nth_root;

#[test]
fn test_sqrt() {
    // some fixed cases
    let a = ubig!(10000);
    assert_eq!(a.sqrt(), ubig!(100));
    assert_eq!(a.sqrt_rem(), (ubig!(100), ubig!(0)));
    let a = ubig!(100000);
    assert_eq!(a.sqrt(), ubig!(316));
    assert_eq!(a.sqrt_rem(), (ubig!(316), ubig!(144)));
    let a = ubig!(1234567890123456789);
    assert_eq!(a.sqrt(), ubig!(1111111106));
    assert_eq!(a.sqrt_rem(), (ubig!(1111111106), ubig!(246913553)));
    let a = ubig!(12345679012345678987654320987654321);
    assert_eq!(a.sqrt(), ubig!(111111111111111111));
    assert_eq!(a.sqrt_rem(), (ubig!(111111111111111111), ubig!(0)));
    let a = ubig!(100788288067706660892852085821456193179743392153874910688885216801600345870807);
    assert_eq!(a.sqrt(), ubig!(317471712232297416216550966658362741242));
    assert_eq!(
        a.sqrt_rem(),
        (
            ubig!(317471712232297416216550966658362741242),
            ubig!(547939222817117722717438201919698168243)
        )
    );

    assert_eq!(ibig!(10000).sqrt(), ubig!(100));
    assert_eq!(ibig!(100000).sqrt(), ubig!(316));

    // sqrt on 2^i - 1
    for i in [10, 20, 50, 64, 100, 128, 200, 256, 512, 400, 512] {
        let a = (ubig!(1) << i) - ubig!(1);
        let s = (ubig!(1) << (i / 2)) - ubig!(1);
        assert_eq!(a.sqrt(), s);
        assert_eq!(a.sqrt_rem(), (s.clone(), s * 2u8), "failed when i = {}", i);
    }

    // sqrt on 3^(3+12*i)
    let sqrt3_cases = [
        (ubig!(5), ubig!(2)),             // sqrt(3^3)
        (ubig!(3787), ubig!(7538)),       // sqrt(3^15)
        (ubig!(2761448), ubig!(2428283)), // sqrt(3^27)
        (ubig!(2013095912), ubig!(2107864523)),
        (ubig!(1467546920229), ubig!(1934876898306)),
        (ubig!(1069841704847421), ubig!(1224877059345186)),
        (ubig!(779914602833770326), ubig!(501110532100715031)),
        (ubig!(568557745465818567888), ubig!(225657412133007072843)),
        (ubig!(414478596444581735990496), ubig!(553764985337871833514651)),
        (ubig!(302154896808100085537072070), ubig!(598857875470661932825826247)),
        (ubig!(220270919773104962356525539752), ubig!(186420045640482600067047651323)),
        (
            ubig!(160577500514593517557907118479516),
            ubig!(155515158234106646561085883459451),
        ),
        (
            ubig!(117060997875138674299714289371567517),
            ubig!(2066707243966299471754695247556498),
        ),
        (
            ubig!(85337467450976093564491716951872719899),
            ubig!(74283355028981034794886393634200214866),
        ),
        (
            ubig!(62211013771761572208514461657915212806688),
            ubig!(35437748659873332231051228234751469262203),
        ),
        (
            ubig!(45351829039614186140007042548620190136075759),
            ubig!(57415363151470492239180169175796859839103146),
        ),
        (
            ubig!(33061483369878741696065134017944118609199228772),
            ubig!(30190341552430022310094722410181632071126298123),
        ),
    ];
    for (i, (s, r)) in sqrt3_cases.into_iter().enumerate() {
        let e = 3 + 12 * i;
        let pow = ubig!(3).pow(e);
        assert_eq!(pow.sqrt(), s);
        assert_eq!(pow.sqrt_rem(), (s, r));
    }
}

#[test]
#[should_panic]
fn test_sqrt_negative_panic() {
    let _ = ibig!(-1).sqrt();
}

#[test]
fn test_sqrt_rem_perfect_square_trailing_zeros() {
    // Regression: a perfect square whose estimate has many trailing zero bits. `sqrt_rem` squares
    // the estimate's all-zero low half to verify the remainder, routing through the FFT sqr path
    // which previously panicked on the zero input (`la_bits == 0`). The shift is large enough that
    // the low half exceeds THRESHOLD_SS_NTT (4000 words), forcing the FFT path. This is the
    // `dashu-float` `hypot(3,4)` crash, reached directly through the integer sqrt.
    let shift = 560_000usize;
    let s = ubig!(1) << shift;
    let n = &s * &s;
    assert_eq!(n.sqrt_rem(), (s, ubig!(0)));
}

#[test]
fn test_nth_root() {
    // the nth root of 0 is 0 (regression: it used to return 1 via the `bits <= n` shortcut)
    assert_eq!(NthRoot::nth_root(&ubig!(0), 1), ubig!(0));
    assert_eq!(NthRoot::nth_root(&ubig!(0), 3), ubig!(0));
    assert_eq!(NthRoot::nth_root(&ubig!(0), 5), ubig!(0));
    assert_eq!(NthRoot::nth_root(&ibig!(0), 3), ibig!(0));
    assert_eq!(NthRoot::nth_root(&ubig!(2), 1), ubig!(2));
    assert_eq!(NthRoot::nth_root(&ubig!(2), 2), ubig!(1));
    assert_eq!(NthRoot::nth_root(&ubig!(2), 3), ubig!(1));
    assert_eq!(NthRoot::nth_root(&ibig!(-2), 1), ibig!(-2));
    assert_eq!(NthRoot::nth_root(&ibig!(2), 2), ibig!(1));
    assert_eq!(NthRoot::nth_root(&ibig!(-2), 3), ibig!(-1));
    assert_eq!(NthRoot::nth_root(&ibig!(-32), 5), ibig!(-2));

    let test_cases = [
        (
            ubig!(123456789),
            [
                ubig!(11111),
                ubig!(497),
                ubig!(105),
                ubig!(41),
                ubig!(22),
                ubig!(14),
            ],
        ),
        (
            (ubig!(1) << 512) + ubig!(1),
            [
                ubig!(
                    115792089237316195423570985008687907853269984665640564039457584007913129639936
                ),
                ubig!(2375668978229576954621987151322942598255746237355560),
                ubig!(340282366920938463463374607431768211456),
                ubig!(6690699980388625489511488543534),
                ubig!(48740834812604276470692694),
                ubig!(10427830626922116451064),
            ],
        ),
    ];

    for (n, roots) in test_cases {
        for (i, root) in roots.into_iter().enumerate() {
            assert_eq!(NthRoot::nth_root(&n, i + 2), root);
        }
    }

    // large order roots
    assert_eq!(NthRoot::nth_root(&ubig!(123456789), 26), ubig!(2));
    assert_eq!(NthRoot::nth_root(&ubig!(123456789), 27), ubig!(1));
    let n128 = (ubig!(1) << 128) + ubig!(1);
    assert_eq!(NthRoot::nth_root(&n128, 128), ubig!(2));
    assert_eq!(NthRoot::nth_root(&n128, 129), ubig!(1));
}

#[test]
#[should_panic]
fn test_zeroth_root_panic() {
    let _ = NthRoot::nth_root(&ubig!(2), 0);
}

#[test]
#[should_panic]
fn test_even_root_negative_panic() {
    let _ = NthRoot::nth_root(&ibig!(-1), 4);
}

#[test]
fn test_cbrt_ibig() {
    use dashu_int::IBig;

    // the cubic root of a negative integer is a (negative) real number
    assert_eq!(ibig!(-1).cbrt(), ibig!(-1));
    assert_eq!(ibig!(-7).cbrt(), ibig!(-1));
    assert_eq!(ibig!(-8).cbrt(), ibig!(-2));
    assert_eq!(ibig!(-9).cbrt(), ibig!(-2));
    for v in [-1000i64, -999, -27, -26, -2, 0, 2, 27, 1000] {
        let x = IBig::from(v);
        assert_eq!(x.cbrt(), NthRoot::nth_root(&x, 3));
        assert_eq!((-&x).cbrt(), -x.cbrt());
    }
    let big = -(ibig!(3).pow(300));
    assert_eq!(big.cbrt(), -ibig!(3).pow(100));
    assert_eq!((big + ibig!(1)).cbrt(), -ibig!(3).pow(100) + ibig!(1));
}

/// Check that `nth_root` is tight: r^n <= x < (r + 1)^n.

#[test]
fn test_nth_root_large_order() {
    // Roots of a few bits with a large (prime) order: these must not take a number of
    // iterations proportional to the order.
    assert_eq!(check_nth_root(&(ubig!(1) << 2016), 1009), ubig!(3));
    assert_eq!(check_nth_root(&(ubig!(1) << 2016), 1008), ubig!(4));
    assert_eq!(check_nth_root(&((ubig!(1) << 421) - ubig!(1)), 211), ubig!(3));
    assert_eq!(check_nth_root(&((ubig!(1) << 422) + ubig!(1)), 211), ubig!(4));
    assert_eq!(check_nth_root(&(ubig!(1) << 420), 211), ubig!(3));
    assert_eq!(check_nth_root(&(ubig!(1) << 3000), 11).pow(11) >> 2990, ubig!(1023));
    for n in [101usize, 211, 307, 401, 1009, 2003] {
        assert_eq!(check_nth_root(&((ubig!(1) << (2 * n - 1)) - ubig!(1)), n), ubig!(3));
        assert_eq!(check_nth_root(&(ubig!(1) << (2 * n - 2)), n), ubig!(3));
        // a composite order whose cofactor leaves a root of 1 for the prime part
        assert_eq!(check_nth_root(&((ubig!(1) << (2 * n - 1)) - ubig!(1)), 2 * n), ubig!(1));
        assert_eq!(check_nth_root(&(ubig!(1) << (6 * n)), 6 * n), ubig!(2));
        assert_eq!(check_nth_root(&((ubig!(1) << (6 * n)) - ubig!(1)), 6 * n), ubig!(1));
    }
    assert_eq!(NthRoot::nth_root(&ibig!(-1), 1009), ibig!(-1));
    assert_eq!(NthRoot::nth_root(&(-(ibig!(1) << 2016)), 1009), ibig!(-3));
}

#[test]
fn test_nth_root_tight() {
    // exact powers and their neighbours, for roots from a few bits to a few thousand bits
    let bases = [
        ubig!(2),
        ubig!(3),
        ubig!(10),
        ubig!(255),
        ubig!(256),
        ubig!(65537),
        ubig!(0xfedcba9876543210),
        (ubig!(1) << 100) - ubig!(1),
        ubig!(3).pow(150),
        (ubig!(1) << 700) + ubig!(12345),
        ubig!(7).pow(1100),
    ];
    for n in [
        3usize, 4, 5, 6, 7, 9, 10, 11, 13, 22, 30, 35, 49, 64, 77, 101, 131, 257,
    ] {
        for base in &bases {
            if dashu_base::BitTest::bit_len(base) * n > 40_000 {
                continue;
            }
            let power = base.pow(n);
            assert_eq!(check_nth_root(&power, n), *base);
            assert_eq!(check_nth_root(&(&power + ubig!(1)), n), *base);
            assert_eq!(check_nth_root(&(&power - ubig!(1)), n), base - ubig!(1));
            // between two consecutive powers
            check_nth_root(&(&power + (&power >> 3)), n);
            check_nth_root(&(&power << (n / 2)), n);
        }
        for bits in [1usize, 2, 63, 64, 65, 127, 128, 129, 300, 1000] {
            let x = ubig!(1) << bits;
            check_nth_root(&x, n);
            check_nth_root(&(&x - ubig!(1)), n);
            check_nth_root(&(&x + ubig!(1)), n);
        }
    }
}

#[test]
fn test_cbrt_boundaries() {
    let w = Word::BITS as usize;
    for bits in [w, 2 * w, 3 * w, 3 * w + 1, 6 * w + 4, 9 * w + 5] {
        let power = ubig!(1) << bits;
        // Just below a cube with a zero low root block, the quotient
        // reaches B and the candidate must be decremented across the split.
        let base = (ubig!(1) << (bits / 3)) + (ubig!(1) << (bits / 4));
        for center in [power, base.cubic()] {
            for x in [&center - ubig!(1), center.clone(), &center + ubig!(1)] {
                let (root, rem) = x.cbrt_rem();
                assert_eq!(root.cubic() + &rem, x);
                assert!(rem <= 3u8 * &root * (&root + ubig!(1)));
                assert_eq!(x.cbrt(), root);
                assert_eq!(NthRoot::nth_root(&x, 3), root);
                assert_eq!(x.nth_root(3), (root.clone(), rem.is_zero()));
                assert_eq!(x.nth_root_rem(3), (root, rem));
            }
        }
    }
}

#[test]
fn test_cbrt_rem_largest_remainder() {
    // The remainder of a floored cubic root is at most 3*root^2 + 3*root, and reaches
    // that bound right below every cube (the bound is not strict).
    assert_eq!(7u8.cbrt_rem(), (1, 6));
    assert_eq!(26u16.cbrt_rem(), (2, 18));
    assert_eq!(63u32.cbrt_rem(), (3, 36));
    assert_eq!(ubig!(7).cbrt_rem(), (ubig!(1), ubig!(6)));
    for r in (1u64..=40).chain([1 << 20, (1 << 21) - 1]) {
        let bound = 3 * r * r + 3 * r;
        let n = r.pow(3) + bound; // (r + 1)^3 - 1
        assert_eq!(n.cbrt_rem(), (r as u32, bound));
        assert_eq!((n + 1).cbrt_rem(), (r as u32 + 1, 0));
        assert_eq!(dashu_int::UBig::from(n).cbrt_rem(), (r.into(), bound.into()));
    }
    let r = ubig!(3).pow(100);
    let bound = ubig!(3) * &r * (&r + ubig!(1));
    assert_eq!((r.pow(3) + &bound).cbrt_rem(), (r, bound));
}

#[test]
fn test_nth_root_transform() {
    // Exercise large products and divisions in both the cube-root lift and
    // the general Newton kernel. Sizes are in words to cover all word widths.
    let dense = |words: usize, step: u64| -> UBig {
        let words: Vec<Word> = (0..words)
            .map(|i| ((i as u64 + 1).wrapping_mul(step) as Word) | 1 << (Word::BITS - 1))
            .collect();
        UBig::from_words(&words)
    };
    for (n, words) in [(3usize, 13_000usize), (11, 9_000)] {
        check_nth_root(&dense(words, 0x9e37_79b9_7f4a_7c15), n);
    }
    let base = dense(4_400, 0x2545_f491_4f6c_dd1d);
    assert_eq!(check_nth_root(&base.pow(3), 3), base);
}

#[test]
fn test_nth_root_bit_by_bit() {
    // A root of at most log2(n) + 2 bits is found bit by bit, comparing the power of each
    // candidate's odd part with the number shifted by the candidate's position. Most
    // candidates are settled by the length; the last candidate of a root that is not a
    // power of two is compared word by word, for the exact power and both its neighbours.
    // With a prime order the search runs on numbers of several words for every root length
    // up to that bound.
    let word_bits = Word::BITS as usize;
    for n in [23usize, 101, 211, 1009] {
        let max_bits = (usize::BITS - n.leading_zeros()) as usize + 2;
        for bits in 1..=max_bits {
            let top = ubig!(1) << (bits - 1);
            // the bits below the top are all rejected, all accepted, or few (the number then
            // has a small top word)
            for root in [top.clone(), &top * ubig!(2) - ubig!(1), &top + ubig!(1)] {
                let power = root.pow(n);
                assert_eq!(check_nth_root(&power, n), root);
                check_nth_root(&(&power - ubig!(1)), n);
                check_nth_root(&(&power + ubig!(1)), n);
                // the leading part of the number alone, cut inside a word and at word edges
                for shift in [1, 7, word_bits - 1, word_bits, word_bits + 1] {
                    check_nth_root(&(&power >> shift), n);
                }
            }
        }
    }
}

#[test]
fn test_nth_root_inline_estimate() {
    // The number needs more than a double word while its root, and so the estimates of the
    // Newton iteration, fit in one: the quotient of a step then divides by the power of an
    // inline estimate. The roots start right above the length found bit by bit and reach the
    // top of a double word.
    let word_bits = Word::BITS as usize;
    for n in [3usize, 5, 11, 13, 19, 101] {
        let min_bits = (usize::BITS - n.leading_zeros()) as usize + 1;
        for root_bits in [min_bits + 1, word_bits, 2 * word_bits - 1, 2 * word_bits] {
            let low = ubig!(0x9e37_79b9_7f4a_7c15) & ((ubig!(1) << (root_bits - 1)) - ubig!(1));
            let root = (ubig!(1) << (root_bits - 1)) | low;
            let power = root.pow(n);
            assert_eq!(check_nth_root(&power, n), root);
            assert_eq!(check_nth_root(&(&power - ubig!(1)), n), &root - ubig!(1));
            assert_eq!(check_nth_root(&(&power + ubig!(1)), n), root);
            // between two consecutive powers
            check_nth_root(&(&power + (&power >> 3)), n);
        }
    }
}

#[test]
fn test_nth_root_rem() {
    assert_eq!(NthRootRem::nth_root_rem(&ubig!(0), 1), (ubig!(0), ubig!(0)));
    assert_eq!(NthRootRem::nth_root_rem(&ubig!(0), 5), (ubig!(0), ubig!(0)));
    assert_eq!(NthRootRem::nth_root_rem(&ubig!(1), 5), (ubig!(1), ubig!(0)));
    assert_eq!(NthRootRem::nth_root_rem(&ubig!(2), 5), (ubig!(1), ubig!(1)));
    assert_eq!(NthRootRem::nth_root_rem(&ubig!(31), 5), (ubig!(1), ubig!(30)));
    assert_eq!(NthRootRem::nth_root_rem(&ubig!(32), 5), (ubig!(2), ubig!(0)));
    assert_eq!(NthRootRem::nth_root_rem(&ubig!(1024), 5), (ubig!(4), ubig!(0)));
    assert_eq!(NthRootRem::nth_root_rem(&ubig!(1025), 5), (ubig!(4), ubig!(1)));
    assert_eq!(NthRootRem::nth_root_rem(&ubig!(100), 1), (ubig!(100), ubig!(0)));
    assert_eq!(NthRootRem::nth_root_rem(&ubig!(100), 2), ubig!(100).sqrt_rem());

    // Largest remainder for a small root: (r+1)^n - 1 - r^n.
    let r = ubig!(3);
    let x = (&r + ubig!(1)).pow(7) - ubig!(1);
    let max_rem = (&r + ubig!(1)).pow(7) - r.pow(7) - ubig!(1);
    assert_eq!(x.nth_root_rem(7), (r.clone(), max_rem));

    // Orders that peel no small factor use the direct kernel; orders reduced by
    // the small-factor chain (including 70 = 2 * 5 * 7 and odd multiples of 3)
    // form the remainder with one power.
    for &n in &[11usize, 13, 15, 21, 35, 45, 49, 70, 75, 100, 105, 128, 1009] {
        for x in [
            &(ubig!(1) << 300) - ubig!(1),
            &(ubig!(1) << 300) + ubig!(123),
            ubig!(3).pow(50) - ubig!(1),
            ubig!(3).pow(50),
        ] {
            let (root, rem) = NthRootRem::nth_root_rem(&x, n);
            let rn = root.pow(n);
            assert_eq!(&rn + &rem, x, "remainder mismatch: n = {n}, x = {x:?}");
            assert!(rem < (&root + ubig!(1)).pow(n) - rn, "remainder too large: n = {n}");
            assert_eq!(root, check_nth_root(&x, n));
        }
    }

    // Multi-limb exact powers for direct and composite orders.
    let base = (ubig!(1) << 200) + ubig!(12345);
    for &n in &[7usize, 9, 11, 70] {
        let power = base.pow(n);
        assert_eq!(power.nth_root_rem(n), (base.clone(), ubig!(0)));
        let next = (&power + ubig!(1)).nth_root_rem(n);
        assert_eq!(next, (base.clone(), ubig!(1)));
    }
}

#[test]
#[should_panic]
fn test_zeroth_root_rem_panic() {
    let _ = NthRootRem::nth_root_rem(&ubig!(2), 0);
}

#[test]
fn test_nth_root_exact() {
    use helpers::check_nth_root;

    let cases = [
        (ubig!(0), 5usize),
        (ubig!(1), 5),
        (ubig!(2), 5),
        (ubig!(31), 5),
        (ubig!(32), 5),
        (ubig!(1024), 5),
        (ubig!(1025), 5),
        (ubig!(100), 1),
        (ubig!(100), 2),
        (ubig!(3).pow(50), 50),
        (&ubig!(3).pow(50) - ubig!(1), 50),
        (ubig!(3).pow(70), 70),
        (&ubig!(3).pow(70) + ubig!(1), 70),
    ];
    for (x, n) in cases {
        let (root, exact) = x.nth_root(n);
        assert_eq!(root, check_nth_root(&x, n));
        assert_eq!(exact, root.pow(n) == x, "x={x:?} n={n}");
        let (root_rem, rem) = x.nth_root_rem(n);
        assert_eq!(root_rem, root);
        assert_eq!(exact, rem.is_zero());
    }

    // Prime and composite orders on multi-limb inputs.
    let base = (ubig!(1) << 200) + ubig!(12345);
    for &n in &[9usize, 11, 49, 70, 105] {
        let power = base.pow(n);
        assert_eq!(power.nth_root(n), (base.clone(), true));
        assert_eq!((&power + ubig!(1)).nth_root(n), (base.clone(), false));
    }

    // Signed inputs: odd roots of negatives are exact iff the magnitude is.
    let signed_cases = [
        (ibig!(-1024), 5usize),
        (ibig!(-1001), 3),
        (ibig!(-32), 5),
        (ibig!(1024), 5),
    ];
    for (x, n) in signed_cases {
        let (root, exact) = x.nth_root(n);
        assert_eq!(root, NthRoot::nth_root(&x, n));
        assert_eq!(exact, root.pow(n) == x, "x={x:?} n={n}");
    }
}

#[test]
#[should_panic]
fn test_zeroth_nth_root_panic() {
    let _ = ubig!(2).nth_root(0);
}

#[test]
#[should_panic]
fn test_negative_even_nth_root_panic() {
    let _ = ibig!(-4).nth_root(2);
}
