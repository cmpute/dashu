//! Tests of `Reduced::sqrt`, `Montgomery::sqrt` and their per-modulus `SqrtPlan`s.
//!
//! The oracles do not go through the implementation: small moduli are checked residue by
//! residue against a brute-force search, large primes against squares built beforehand and
//! against Euler's criterion (`pow`). The plans go through the same oracles, and element by
//! element against `sqrt`.

use dashu_int::{fast_div::ConstDivisor, monty::MontgomeryRepr, UBig, Word};
use num_modular::ModularSymbols;
use proptest::prelude::*;

/// Square roots through `Reduced`.
fn barrett_sqrt(ring: &ConstDivisor, a: &UBig) -> Option<UBig> {
    ring.reduce(a.clone()).sqrt().map(|r| r.residue())
}

/// Square roots through `Montgomery`.
fn monty_sqrt(ring: &MontgomeryRepr, a: &UBig) -> Option<UBig> {
    ring.reduce(a.clone()).sqrt().map(|r| r.residue())
}

/// Square roots through the plan of a `ConstDivisor`.
fn barrett_sqrt_plan(ring: &ConstDivisor, a: &UBig) -> Option<UBig> {
    ring.sqrt_plan()
        .sqrt(ring.reduce(a.clone()))
        .map(|r| r.residue())
}

/// Square roots through the plan of a `MontgomeryRepr`.
fn monty_sqrt_plan(ring: &MontgomeryRepr, a: &UBig) -> Option<UBig> {
    ring.sqrt_plan()
        .sqrt(ring.reduce(a.clone()))
        .map(|r| r.residue())
}

/// Whether `root` is a square root of `a` modulo `n`, and not larger than its negation.
fn is_smaller_root(root: &UBig, a: &UBig, n: &UBig) -> bool {
    root.sqr() % n == *a && root + root <= *n
}

/// The Jacobi symbol `(a|n)` for an odd `n`, by the elementary recursion. An independent
/// reference for composite moduli, where Euler's criterion does not apply.
fn jacobi(mut a: u64, mut n: u64) -> i64 {
    let mut t = 1;
    a %= n;
    while a != 0 {
        while a % 2 == 0 {
            a /= 2;
            if n % 8 == 3 || n % 8 == 5 {
                t = -t;
            }
        }
        core::mem::swap(&mut a, &mut n);
        if a % 4 == 3 && n % 4 == 3 {
            t = -t;
        }
        a %= n;
    }
    if n == 1 {
        t
    } else {
        0
    }
}

/// Check `sqrt` on the residues `0, stride, 2 * stride, ..` of `n` against a brute-force
/// search.
///
/// A residue without a root must get `None`. A residue with a root must get the least one when
/// `complete` (a prime modulus); otherwise `None` or a true root.
fn check_against_brute_force(
    sqrt: &dyn Fn(&UBig) -> Option<UBig>,
    n: u64,
    stride: u64,
    complete: bool,
) {
    // the least root of every residue
    let mut least = vec![u64::MAX; n as usize];
    for x in 0..n {
        let a = (x * x % n) as usize;
        least[a] = least[a].min(x);
    }

    let modulus = UBig::from(n);
    for a in (0..n).step_by(stride as usize) {
        let residue = UBig::from(a);
        let got = sqrt(&residue);
        if least[a as usize] == u64::MAX {
            assert_eq!(got, None, "a={a} mod {n}");
        } else if complete {
            assert_eq!(got, Some(UBig::from(least[a as usize])), "a={a} mod {n}");
        } else {
            match got {
                None => {}
                Some(root) => {
                    assert!(is_smaller_root(&root, &residue, &modulus), "a={a} mod {n}")
                }
            }
        }
    }
}

/// Check `sqrt` modulo the odd prime `p`: every square gets its smaller root, and every
/// non-residue gets `None`.
fn check_prime(sqrt: &dyn Fn(&UBig) -> Option<UBig>, p: &UBig) {
    let one = UBig::ONE;
    let half = (p - &one) >> 1;
    let ring = ConstDivisor::new(p.clone());

    assert_eq!(sqrt(&UBig::ZERO), Some(UBig::ZERO));
    assert_eq!(sqrt(&one), Some(one));

    // the least quadratic non-residue, by Euler's criterion
    let z = (2u64..)
        .find(|&z| ring.reduce(UBig::from(z)).pow(&half).residue() == p - 1u8)
        .unwrap();

    // the roots whose squares are checked
    let roots = [
        UBig::from(2u8),
        UBig::from(3u8),
        UBig::from(5u8),
        UBig::from(7u8),
        UBig::from(42u8),
        UBig::from(12345u32),
        p - 2u8,
        p - 3u8,
        half,
        (UBig::ONE << 100) + UBig::from(12345u32),
    ];

    for x in roots {
        let x = &x % p;
        let a = &x.sqr() % p;
        let expected = if &x + &x <= *p { x.clone() } else { p - &x };
        assert_eq!(sqrt(&a), Some(expected), "square of {x} mod {p}");

        // z * x² is a quadratic non-residue
        let a = a * z % p;
        assert_eq!(sqrt(&a), None, "{z} times the square of {x} mod {p}");
    }
}

/// Known primes, with the 2-adicity of `p - 1`: the number of rounds the Tonelli–Shanks loop
/// can take. A 2-adicity of 1 or 2 means `p ≡ 3 (mod 4)` or `p ≡ 5 (mod 8)`, where a closed
/// form is used instead.
fn large_primes() -> Vec<(UBig, usize)> {
    let hex = |s: &str| UBig::from_str_radix(s, 16).unwrap();
    vec![
        ((UBig::ONE << 61) - UBig::ONE, 1), // Mersenne
        ((UBig::ONE << 127) - UBig::ONE, 1),
        (hex("FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F"), 1), // secp256k1
        (hex("FFFFFFFF00000001000000000000000000000000FFFFFFFFFFFFFFFFFFFFFFFF"), 1), // NIST P-256
        ((UBig::ONE << 255) - UBig::from(19u8), 2),
        ((UBig::ONE << 64) - (UBig::ONE << 32) + UBig::ONE, 32),
        ((UBig::ONE << 16) + UBig::ONE, 16),
        (hex("30644E72E131A029B85045B68181585D2833E84879B9709143E1F593F0000001"), 28),
        (hex("73EDA753299D7D483339D80809A1D80553BDA402FFFE5BFEFFFFFFFF00000001"), 32),
    ]
}

#[test]
fn small_primes() {
    const PRIMES_BELOW_300: [u64; 62] = [
        2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89,
        97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181,
        191, 193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281,
        283, 293,
    ];
    for p in PRIMES_BELOW_300 {
        check_against_brute_force(
            &|a| barrett_sqrt(&ConstDivisor::new(UBig::from(p)), a),
            p,
            1,
            true,
        );
        check_against_brute_force(
            &|a| barrett_sqrt_plan(&ConstDivisor::new(UBig::from(p)), a),
            p,
            1,
            true,
        );
        if p > 2 {
            check_against_brute_force(
                &|a| monty_sqrt(&MontgomeryRepr::new(UBig::from(p)), a),
                p,
                1,
                true,
            );
            check_against_brute_force(
                &|a| monty_sqrt_plan(&MontgomeryRepr::new(UBig::from(p)), a),
                p,
                1,
                true,
            );
        }
    }
}

/// 2^16 + 1 is prime and `p - 1` is divisible by 2^16, so the Tonelli–Shanks loop can take up
/// to 16 rounds.
#[test]
fn fermat_prime_65537() {
    let n = (UBig::ONE << 16) + UBig::ONE;
    check_against_brute_force(&|a| barrett_sqrt(&ConstDivisor::new(n.clone()), a), 65537, 97, true);
    check_against_brute_force(&|a| monty_sqrt(&MontgomeryRepr::new(n.clone()), a), 65537, 97, true);
    check_against_brute_force(
        &|a| barrett_sqrt_plan(&ConstDivisor::new(n.clone()), a),
        65537,
        97,
        true,
    );
    check_against_brute_force(
        &|a| monty_sqrt_plan(&MontgomeryRepr::new(n.clone()), a),
        65537,
        97,
        true,
    );
}

/// Every residue of small composite moduli: `None` where there is no root, and otherwise
/// `None` or a true root — never a wrong one. The moduli cover each case the implementation
/// distinguishes: `≡ 3 (mod 4)`, `≡ 5 (mod 8)`, and the rest.
#[test]
fn small_composite_moduli() {
    for n in [
        9u64, 15, 21, 25, 27, 33, 35, 39, 45, 49, 55, 63, 65, 77, 85, 91, 95, 111, 121, 125, 133,
        143, 159, 183, 195, 215, 219, 255, 303, 323, 391, 415, 671,
    ] {
        check_against_brute_force(
            &|a| barrett_sqrt(&ConstDivisor::new(UBig::from(n)), a),
            n,
            1,
            false,
        );
        check_against_brute_force(
            &|a| monty_sqrt(&MontgomeryRepr::new(UBig::from(n)), a),
            n,
            1,
            false,
        );
        check_against_brute_force(
            &|a| barrett_sqrt_plan(&ConstDivisor::new(UBig::from(n)), a),
            n,
            1,
            false,
        );
        check_against_brute_force(
            &|a| monty_sqrt_plan(&MontgomeryRepr::new(UBig::from(n)), a),
            n,
            1,
            false,
        );
    }

    // even moduli exist only for `Reduced`
    for n in [4u64, 6, 8, 12, 16, 100, 1024] {
        check_against_brute_force(
            &|a| barrett_sqrt(&ConstDivisor::new(UBig::from(n)), a),
            n,
            1,
            false,
        );
        check_against_brute_force(
            &|a| barrett_sqrt_plan(&ConstDivisor::new(UBig::from(n)), a),
            n,
            1,
            false,
        );
    }

    // the ring modulo 1 has the single element 0
    assert_eq!(
        ConstDivisor::new(UBig::ONE)
            .reduce(0)
            .sqrt()
            .map(|r| r.residue()),
        Some(UBig::ZERO)
    );
}

/// An even modulus is answered only for 0 and 1, also where other roots exist.
#[test]
fn even_moduli() {
    for n in [4u64, 8, 100] {
        let ring = ConstDivisor::new(UBig::from(n));
        assert_eq!(ring.reduce(0).sqrt().map(|r| r.residue()), Some(UBig::ZERO));
        assert_eq!(ring.reduce(1).sqrt().map(|r| r.residue()), Some(UBig::ONE));
    }
    // 4 = 2² (mod 8) and 25 = 5² (mod 100)
    assert!(ConstDivisor::new(UBig::from(8u8))
        .reduce(4)
        .sqrt()
        .is_none());
    assert!(ConstDivisor::new(UBig::from(100u8))
        .reduce(25)
        .sqrt()
        .is_none());
}

#[test]
fn large_primes_sqrt() {
    for (p, s) in large_primes() {
        // the 2-adicity is what makes the prime interesting here
        assert_eq!((&p - UBig::ONE).trailing_zeros(), Some(s));

        check_prime(&|a| barrett_sqrt(&ConstDivisor::new(p.clone()), a), &p);
        check_prime(&|a| monty_sqrt(&MontgomeryRepr::new(p.clone()), a), &p);
        check_prime(&|a| barrett_sqrt_plan(&ConstDivisor::new(p.clone()), a), &p);
        check_prime(&|a| monty_sqrt_plan(&MontgomeryRepr::new(p.clone()), a), &p);
    }
}

/// A square has no quadratic non-residue among its units, so the search cannot succeed. It must
/// not run on to its limit either: the modulus is recognized as a square, and `None` comes back
/// at once.
#[test]
fn large_square_modulus() {
    let p = (UBig::ONE << 127) - UBig::ONE;
    let n = &p * &p;
    assert!(barrett_sqrt(&ConstDivisor::new(n.clone()), &UBig::from(4u8)).is_none());
    assert!(monty_sqrt(&MontgomeryRepr::new(n.clone()), &UBig::from(4u8)).is_none());
    assert!(barrett_sqrt_plan(&ConstDivisor::new(n.clone()), &UBig::from(4u8)).is_none());
    assert!(monty_sqrt_plan(&MontgomeryRepr::new(n.clone()), &UBig::from(4u8)).is_none());
}

/// The two implementations agree on odd moduli, including one `≡ 5 (mod 8)`.
#[test]
fn monty_agrees_with_reduced() {
    let moduli = [
        UBig::from(9u8),
        UBig::from(15u8),
        UBig::from(65u8),
        UBig::from(91u8),
        UBig::from(101u8),
        UBig::from(0x8000_0001u32),
        UBig::from(u64::MAX),
        UBig::from(0x8000_0000_0000_0005u64),
        (UBig::ONE << 96) + UBig::ONE,
        (UBig::ONE << 160) + UBig::ONE,
        (UBig::ONE << 61) - UBig::ONE,
        (UBig::ONE << 127) - UBig::ONE,
    ];
    for n in moduli {
        let barrett = ConstDivisor::new(n.clone());
        let monty = MontgomeryRepr::new(n.clone());
        for a in
            (0..300u32)
                .map(UBig::from)
                .chain([&n - 2u8, &n - 3u8, &n >> 1, (&n >> 2) * 3u8 + 7u8])
        {
            assert_eq!(barrett_sqrt(&barrett, &a), monty_sqrt(&monty, &a), "sqrt of {a} mod {n}");
        }
    }
}

/// Odd moduli for the plans, covering each residue class modulo 8, the single-, double- and
/// multi-word sizes (with 64-bit words), composite and square moduli, and every 2-adicity of
/// the prime list.
fn plan_moduli() -> Vec<UBig> {
    let mut moduli = large_primes()
        .into_iter()
        .map(|(p, _)| p)
        .collect::<Vec<_>>();
    moduli.extend([
        UBig::from(9u8),
        UBig::from(15u8),
        UBig::from(21u8),
        UBig::from(25u8),
        UBig::from(33u8),
        UBig::from(45u8),
        UBig::from(49u8),
        UBig::from(65u8),
        UBig::from(91u8),
        UBig::from(95u8),
        UBig::from(101u8),
        UBig::from(121u8),
        UBig::from(289u16),
        UBig::from(671u16),
        UBig::from(0x8000_0001u32),
        UBig::from(u64::MAX),
        UBig::from(0x8000_0000_0000_0005u64),
        (UBig::ONE << 96) + UBig::ONE,
        (UBig::ONE << 160) + UBig::ONE,
        // the square of a Mersenne prime: no quadratic non-residue among its units
        ((UBig::ONE << 61) - UBig::ONE).sqr(),
    ]);
    moduli
}

/// One plan per modulus answers every element exactly as `sqrt` does, through both backends:
/// the same smaller root where there is one, and the same `None` otherwise, including where a
/// composite modulus makes the ladder fail.
#[test]
fn plan_matches_sqrt() {
    for n in plan_moduli() {
        let barrett = ConstDivisor::new(n.clone());
        let monty = MontgomeryRepr::new(n.clone());
        let (barrett_plan, monty_plan) = (barrett.sqrt_plan(), monty.sqrt_plan());
        let residues =
            (0..300u32)
                .map(UBig::from)
                .chain([&n - 2u8, &n - 3u8, &n >> 1, (&n >> 2) * 3u8 + 7u8]);
        for a in residues {
            let x = barrett.reduce(a.clone());
            assert_eq!(
                barrett_plan.sqrt(x.clone()).map(|r| r.residue()),
                x.sqrt().map(|r| r.residue()),
                "plan vs sqrt of {a} mod {n} (ConstDivisor)"
            );
            let x = monty.reduce(a.clone());
            assert_eq!(
                monty_plan.sqrt(x.clone()).map(|r| r.residue()),
                x.sqrt().map(|r| r.residue()),
                "plan vs sqrt of {a} mod {n} (Montgomery)"
            );
        }
    }
}

/// One plan serves roots from several threads at once: every thread gets the smaller root of
/// each square and `None` for each non-residue.
#[test]
fn plan_shared_across_threads() {
    const THREADS: usize = 4;

    for (p, _) in large_primes() {
        let barrett = ConstDivisor::new(p.clone());
        let monty = MontgomeryRepr::new(p.clone());
        let (barrett_plan, monty_plan) = (barrett.sqrt_plan(), monty.sqrt_plan());

        // the squares of a few hundred spread-out roots, each with a non-residue twin
        let z = (2u64..)
            .find(|&z| UBig::from(z).checked_jacobi(&p) == Some(-1))
            .unwrap();
        let cases: Vec<(UBig, UBig)> = (1u32..300)
            .map(|i| {
                let x = ((UBig::from(i) << 100) + i * 7u32 + 3u8) % &p;
                let residue = &x.sqr() % &p;
                // the smaller of x and -x is the root the plan must return
                let root = if &x + &x <= p { x } else { &p - &x };
                (residue, root)
            })
            .collect();
        let non_residues: Vec<UBig> = cases.iter().map(|(residue, _)| residue * z % &p).collect();

        // The threads share the rings and the plans by reference.
        let (barrett, monty, p) = (&barrett, &monty, &p);
        let (barrett_plan, monty_plan) = (&barrett_plan, &monty_plan);
        std::thread::scope(|scope| {
            for thread in 0..THREADS {
                let (cases, non_residues) = (&cases, &non_residues);
                scope.spawn(move || {
                    for i in (thread..cases.len()).step_by(THREADS) {
                        let (residue, root) = &cases[i];
                        assert_eq!(
                            barrett_plan
                                .sqrt(barrett.reduce(residue.clone()))
                                .map(|r| r.residue()),
                            Some(root.clone()),
                            "plan root of {residue} mod {p}"
                        );
                        assert_eq!(
                            monty_plan
                                .sqrt(monty.reduce(residue.clone()))
                                .map(|r| r.residue()),
                            Some(root.clone()),
                            "plan root of {residue} mod {p}"
                        );
                        assert_eq!(
                            barrett_plan.sqrt(barrett.reduce(non_residues[i].clone())),
                            None
                        );
                        assert_eq!(monty_plan.sqrt(monty.reduce(non_residues[i].clone())), None);
                    }
                });
            }
        });
    }
}

/// A prime of the fixed list, and a random residue below it.
fn prime_and_residue() -> impl Strategy<Value = (UBig, UBig)> {
    (
        prop::sample::select(large_primes()),
        prop::collection::vec(any::<Word>(), 1..12),
    )
        .prop_map(|((p, _), words)| (p.clone(), UBig::from_words(&words) % &p))
}

/// A product of two or three small primes (possibly with repetitions), and a random residue
/// below it. The modulus fits a `u64`, for the reference Jacobi symbol.
fn composite_and_residue() -> impl Strategy<Value = (u64, UBig)> {
    const SMALL_PRIMES: [u64; 15] = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53];
    (
        prop::collection::vec(prop::sample::select(SMALL_PRIMES.to_vec()), 2..=3),
        any::<u64>(),
    )
        .prop_map(|(primes, a)| {
            let n = primes.iter().product();
            (n, UBig::from(a % n))
        })
}

proptest! {
    /// The square of any residue has the smaller root for a prime modulus.
    #[test]
    fn sqrt_of_square((p, x) in prime_and_residue()) {
        let a = &x.sqr() % &p;
        let expected = if &x + &x <= p { x.clone() } else { &p - &x };
        prop_assert_eq!(barrett_sqrt(&ConstDivisor::new(p.clone()), &a), Some(expected.clone()));
        prop_assert_eq!(monty_sqrt(&MontgomeryRepr::new(p), &a), Some(expected));
    }

    /// For a prime modulus, exactly the quadratic residues (by Euler's criterion) get a root.
    #[test]
    fn sqrt_finds_every_residue((p, a) in prime_and_residue()) {
        let ring = ConstDivisor::new(p.clone());
        let is_residue = a.is_zero()
            || ring.reduce(a.clone()).pow(&((&p - UBig::ONE) >> 1)) == ring.reduce(1);

        let got = monty_sqrt(&MontgomeryRepr::new(p.clone()), &a);
        prop_assert_eq!(got.is_some(), is_residue, "a = {} mod {}", a, p);
        if let Some(root) = got {
            prop_assert!(is_smaller_root(&root, &a, &p), "root of {} mod {}: {}", a, p, root);
        }
    }

    /// For a composite odd modulus the answer is `None` or a true root, and `None` whenever
    /// the Jacobi symbol rules out a root.
    #[test]
    fn sqrt_on_composite_modulus((n, a) in composite_and_residue()) {
        let a_int = u64::try_from(&a).unwrap();
        let no_root = jacobi(a_int, n) == -1;

        let barrett = ConstDivisor::new(UBig::from(n));
        let monty = MontgomeryRepr::new(UBig::from(n));
        for got in [barrett_sqrt(&barrett, &a), monty_sqrt(&monty, &a)] {
            match got {
                None => {}
                Some(root) => {
                    prop_assert!(is_smaller_root(&root, &a, &UBig::from(n)), "root of {} mod {}", a, n);
                    prop_assert!(
                        !no_root,
                        "a root of {} mod {} although the Jacobi symbol is -1",
                        a,
                        n
                    );
                }
            }
        }
        if no_root {
            prop_assert!(barrett_sqrt(&barrett, &a).is_none() && monty_sqrt(&monty, &a).is_none());
        }
    }

    /// The plan of a prime modulus answers every element exactly as `sqrt` does.
    #[test]
    fn sqrt_plan_matches_sqrt_on_prime((p, a) in prime_and_residue()) {
        prop_assert!(plan_agrees_with_sqrt(&p, &a).is_ok());
    }

    /// So does the plan of a composite modulus, where both can fail.
    #[test]
    fn sqrt_plan_matches_sqrt_on_composite((n, a) in composite_and_residue()) {
        prop_assert!(plan_agrees_with_sqrt(&UBig::from(n), &a).is_ok());
    }
}

/// Check that the plan of `n` answers `a` as `sqrt` does, through both backends.
fn plan_agrees_with_sqrt(n: &UBig, a: &UBig) -> Result<(), TestCaseError> {
    let barrett = ConstDivisor::new(n.clone());
    let x = barrett.reduce(a.clone());
    prop_assert_eq!(
        barrett.sqrt_plan().sqrt(x.clone()).map(|r| r.residue()),
        x.sqrt().map(|r| r.residue()),
        "plan vs sqrt of {} mod {} (ConstDivisor)",
        a,
        n
    );
    let monty = MontgomeryRepr::new(n.clone());
    let x = monty.reduce(a.clone());
    prop_assert_eq!(
        monty.sqrt_plan().sqrt(x.clone()).map(|r| r.residue()),
        x.sqrt().map(|r| r.residue()),
        "plan vs sqrt of {} mod {} (Montgomery)",
        a,
        n
    );
    Ok(())
}
