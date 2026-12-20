//! Integration tests for `num_modular::ModularSymbols` on `UBig` and `IBig`.

mod helpers;
use dashu_base::DivRemEuclid;
use dashu_int::{IBig, UBig};
use num_modular::ModularSymbols;

/// Independent oracle for the Legendre symbol `(a | p)` on an odd prime `p`, by brute-force
/// checking whether `a mod p` is a square in `0..p`.
fn legendre_oracle(a: i64, p: i64) -> i8 {
    let r = a.rem_euclid(p);
    if r == 0 {
        return 0;
    }
    for x in 1..=(p / 2) {
        if (x * x) % p == r {
            return 1;
        }
    }
    -1
}

/// Independent oracle for the Kronecker symbol `(a | n)` from its defining prime-factorization
/// formula `n = u * 2^s * prod p_i^{e_i}`.
fn kronecker_oracle(a: i64, n: i64) -> i8 {
    if n == 0 {
        return if a.abs() == 1 { 1 } else { 0 };
    }
    let mut res: i8 = if n < 0 && a < 0 { -1 } else { 1 };
    let mut m = n.abs();
    let s = m.trailing_zeros();
    if s > 0 {
        if a % 2 == 0 {
            return 0;
        }
        let a8 = a.rem_euclid(8);
        let k2: i8 = if a8 == 1 || a8 == 7 { 1 } else { -1 };
        if s & 1 == 1 {
            res *= k2;
        }
        m >>= s;
    }
    let mut d = 3i64;
    while d * d <= m {
        while m % d == 0 {
            res *= legendre_oracle(a, d);
            m /= d;
        }
        d += 2;
    }
    if m > 1 {
        res *= legendre_oracle(a, m);
    }
    res
}

/// Exhaustively check `IBig` (against `&IBig` and `&UBig`) and `UBig` across `[-48, 48] x [-48, 48]`
/// against the independent prime-factorization oracle.
#[test]
fn exhaustive_small_grid_matches_definition() {
    let small_primes = [2i64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47];

    for a in -48i64..=48 {
        let ia = IBig::from(a);
        for n in -48i64..=48 {
            let in_ = IBig::from(n);
            let exp_kron = kronecker_oracle(a, n);

            // Kronecker: IBig vs &IBig
            assert_eq!(ia.kronecker(&in_), exp_kron, "kronecker({a}, {n})");

            // Jacobi: IBig vs &IBig
            if n > 0 && n % 2 != 0 {
                assert_eq!(ia.checked_jacobi(&in_), Some(exp_kron), "jacobi({a}, {n})");
                assert_eq!(ia.jacobi(&in_), exp_kron, "jacobi({a}, {n})");
            } else {
                assert_eq!(ia.checked_jacobi(&in_), None, "jacobi({a}, {n})");
            }

            // Legendre: IBig vs &IBig on primes and non-prime boundaries
            if n <= 1 || (n > 2 && n % 2 == 0) {
                assert_eq!(ia.checked_legendre(&in_), None, "legendre({a}, {n})");
            } else if n == 2 {
                assert_eq!(
                    ia.checked_legendre(&in_),
                    Some(if a % 2 == 0 { 0 } else { 1 }),
                    "legendre({a}, 2)"
                );
            } else if small_primes.contains(&n) {
                assert_eq!(ia.checked_legendre(&in_), Some(exp_kron), "legendre({a}, {n})");
                assert_eq!(ia.legendre(&in_), exp_kron, "legendre({a}, {n})");
            }

            // Mixed IBig vs &UBig and UBig vs &UBig when n >= 0
            if n >= 0 {
                let un = UBig::from(n as u64);
                assert_eq!(ia.kronecker(&un), exp_kron, "kronecker(IBig({a}), UBig({n}))");
                assert_eq!(
                    ia.checked_jacobi(&un),
                    ia.checked_jacobi(&in_),
                    "jacobi(IBig({a}), UBig({n}))"
                );
                assert_eq!(
                    ia.checked_legendre(&un),
                    ia.checked_legendre(&in_),
                    "legendre(IBig({a}), UBig({n}))"
                );

                if a >= 0 {
                    let ua = UBig::from(a as u64);
                    assert_eq!(ua.kronecker(&un), exp_kron, "kronecker(UBig({a}), UBig({n}))");
                    assert_eq!(
                        ua.checked_jacobi(&un),
                        ia.checked_jacobi(&in_),
                        "jacobi(UBig({a}), UBig({n}))"
                    );
                    assert_eq!(
                        ua.checked_legendre(&un),
                        ia.checked_legendre(&in_),
                        "legendre(UBig({a}), UBig({n}))"
                    );
                }
            }
        }
    }
}

/// Cross-check against primitive `i64` `ModularSymbols` (excluding `(-1 | 0)` where `num-modular`
/// 0.6 returns 0 instead of the standard 1).
#[test]
fn matches_primitive_i64_symbols() {
    let values = [
        -1_000_000_007i64,
        -65537,
        -101,
        -15,
        -8,
        -7,
        -2,
        -1,
        0,
        1,
        2,
        3,
        7,
        8,
        15,
        101,
        65537,
        1_000_000_007,
    ];
    for &a in &values {
        let ia = IBig::from(a);
        for &n in &values {
            let in_ = IBig::from(n);
            assert_eq!(ia.checked_jacobi(&in_), a.checked_jacobi(&n), "jacobi({a}, {n})");
            if !(a == -1 && n == 0) {
                assert_eq!(ia.kronecker(&in_), a.kronecker(&n), "kronecker({a}, {n})");
            }
            if n >= 3 && n % 2 != 0 {
                assert_eq!(ia.checked_legendre(&in_), a.checked_legendre(&n), "legendre({a}, {n})");
            }
        }
    }
}

/// Large multi-word primes (Mersenne primes M127 and M521) and composites: Legendre, Jacobi,
/// Kronecker, and signed/unsigned consistency.
#[test]
fn large_multi_word_symbols() {
    let m127 = (UBig::ONE << 127) - UBig::ONE; // prime, 3 mod 4
    let m521 = (UBig::ONE << 521) - UBig::ONE; // prime, 3 mod 4
    let p_1mod4 = (UBig::ONE << 192) + UBig::from(133u32); // 1 mod 4 (composite or prime, odd)
    let im127 = IBig::from(m127.clone());
    let im521 = IBig::from(m521.clone());

    // (-1 | p) = -1 for p ≡ 3 (mod 4)
    assert_eq!(IBig::NEG_ONE.checked_legendre(&im127), Some(-1));
    assert_eq!(IBig::NEG_ONE.checked_legendre(&m127), Some(-1));
    assert_eq!(IBig::NEG_ONE.checked_jacobi(&im127), Some(-1));
    assert_eq!(IBig::NEG_ONE.checked_jacobi(&m127), Some(-1));
    assert_eq!(IBig::NEG_ONE.checked_legendre(&im521), Some(-1));
    assert_eq!(IBig::NEG_ONE.checked_jacobi(&p_1mod4), Some(1));

    // (2 | M_p) = 1 since M_p ≡ 7 (mod 8)
    assert_eq!(IBig::from(2).checked_legendre(&im127), Some(1));
    assert_eq!(IBig::from(-2).checked_legendre(&im127), Some(-1));
    assert_eq!(IBig::from(2).checked_legendre(&im521), Some(1));
    assert_eq!(IBig::from(-2).checked_legendre(&im521), Some(-1));

    // (-a | n) agrees with (a mod_euclid n | n) and with Kronecker for large negative numerators
    let neg_big = -(IBig::ONE << 300) - IBig::from(123456789u64);
    let rem_m521 = (&neg_big).div_rem_euclid(&im521).1;
    assert_eq!(neg_big.checked_legendre(&im521), rem_m521.checked_legendre(&m521));
    assert_eq!(neg_big.checked_jacobi(&im521), rem_m521.checked_jacobi(&m521));
    assert_eq!(neg_big.checked_jacobi(&m521), rem_m521.checked_jacobi(&m521));
    assert_eq!(neg_big.kronecker(&im521), neg_big.jacobi(&im521));

    // Negative multi-word denominator: (a | -n) = (a | -1) * (a | n)
    let neg_m521 = -&im521;
    assert_eq!(neg_big.kronecker(&neg_m521), -neg_big.kronecker(&im521));
    assert_eq!((-&neg_big).kronecker(&neg_m521), (-&neg_big).kronecker(&im521));
    assert_eq!(neg_big.checked_jacobi(&neg_m521), None);
    assert_eq!(neg_big.checked_legendre(&neg_m521), None);

    // Multi-word even negative denominator
    let neg_even = -(IBig::ONE << 257) * IBig::from(3);
    let odd_neg = -(IBig::ONE << 300) - IBig::from(3);
    assert_eq!(
        odd_neg.kronecker(&neg_even),
        odd_neg.kronecker(&IBig::NEG_ONE)
            * odd_neg.kronecker(&(IBig::ONE << 257))
            * odd_neg.kronecker(&IBig::from(3))
    );
}
