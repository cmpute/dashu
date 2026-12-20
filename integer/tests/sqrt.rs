//! Tests of `Reduced::sqrt`, `Montgomery::sqrt` and their per-modulus `SqrtPlan`s.
//!
//! The oracles do not go through the implementation: small moduli are checked residue by
//! residue against a brute-force search, large primes against squares built beforehand and
//! against Euler's criterion (`pow`). The plans go through the same oracles, and element by
//! element against `sqrt`.

mod helpers;
use dashu_int::{
    fast_div::ConstDivisor,
    modular::{Reduced, SqrtPlan as ModularSqrtPlan},
    monty::{Montgomery, MontgomeryRepr, SqrtPlan as MontySqrtPlan},
    UBig,
};
use helpers::{barrett_sqrt, is_smaller_root, large_primes, monty_sqrt};
use num_modular::ModularSymbols;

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

/// The two square-root backends behind a common interface for the fixed cases.
trait SqrtBackend {
    type Elem<'a>;
    type Plan<'a>;

    fn new(n: UBig) -> Self;
    fn reduce<'a>(&'a self, a: &UBig) -> Self::Elem<'a>;
    fn elem_sqrt<'a>(x: &Self::Elem<'a>) -> Option<Self::Elem<'a>>;
    fn elem_residue<'a>(x: &Self::Elem<'a>) -> UBig;
    fn sqrt_plan<'a>(&'a self) -> Self::Plan<'a>;
    fn plan_sqrt<'a>(plan: &Self::Plan<'a>, x: &Self::Elem<'a>) -> Option<Self::Elem<'a>>;
}

impl SqrtBackend for ConstDivisor {
    type Elem<'a> = Reduced<'a>;
    type Plan<'a> = ModularSqrtPlan<'a>;
    fn new(n: UBig) -> Self {
        ConstDivisor::new(n)
    }
    fn reduce<'a>(&'a self, a: &UBig) -> Self::Elem<'a> {
        self.reduce(a.clone())
    }
    fn elem_sqrt<'a>(x: &Self::Elem<'a>) -> Option<Self::Elem<'a>> {
        x.sqrt()
    }
    fn elem_residue<'a>(x: &Self::Elem<'a>) -> UBig {
        x.residue()
    }
    fn sqrt_plan<'a>(&'a self) -> Self::Plan<'a> {
        self.sqrt_plan()
    }
    fn plan_sqrt<'a>(plan: &Self::Plan<'a>, x: &Self::Elem<'a>) -> Option<Self::Elem<'a>> {
        plan.sqrt(x.clone())
    }
}

impl SqrtBackend for MontgomeryRepr {
    type Elem<'a> = Montgomery<'a>;
    type Plan<'a> = MontySqrtPlan<'a>;
    fn new(n: UBig) -> Self {
        MontgomeryRepr::new(n)
    }
    fn reduce<'a>(&'a self, a: &UBig) -> Self::Elem<'a> {
        self.reduce(a.clone())
    }
    fn elem_sqrt<'a>(x: &Self::Elem<'a>) -> Option<Self::Elem<'a>> {
        x.sqrt()
    }
    fn elem_residue<'a>(x: &Self::Elem<'a>) -> UBig {
        x.residue()
    }
    fn sqrt_plan<'a>(&'a self) -> Self::Plan<'a> {
        self.sqrt_plan()
    }
    fn plan_sqrt<'a>(plan: &Self::Plan<'a>, x: &Self::Elem<'a>) -> Option<Self::Elem<'a>> {
        plan.sqrt(x.clone())
    }
}

fn backend_sqrt<R: SqrtBackend>(ring: &R, a: &UBig) -> Option<UBig> {
    let x = R::reduce(ring, a);
    R::elem_sqrt(&x).map(|r| R::elem_residue(&r))
}

fn backend_plan_sqrt<R: SqrtBackend>(ring: &R, a: &UBig) -> Option<UBig> {
    let plan = R::sqrt_plan(ring);
    let x = R::reduce(ring, a);
    R::plan_sqrt(&plan, &x).map(|r| R::elem_residue(&r))
}

/// Fixed composite / closed-form / 5-mod-8 / non-unit cases on both backends.
#[test]
fn backend_fixed_sqrt_cases() {
    fn check<R: SqrtBackend>() {
        let ring = R::new(UBig::from(65u8));
        assert!(backend_sqrt(&ring, &UBig::from(2u8)).is_none());
        let ring = R::new(UBig::from(25u8));
        assert!(backend_sqrt(&ring, &UBig::from(4u8)).is_none());
        let ring = R::new(UBig::from(91u8));
        assert_eq!(backend_sqrt(&ring, &UBig::from(9u8)), Some(UBig::from(10u8)));
        let ring = R::new(UBig::from(15u8));
        assert!(backend_sqrt(&ring, &UBig::from(2u8)).is_none());
        assert!(backend_sqrt(&ring, &UBig::from(6u8)).is_none());
        let ring = R::new(UBig::from(671u16));
        assert_eq!(backend_sqrt(&ring, &UBig::from(375u16)), Some(UBig::from(186u8)));
        let ring = R::new(UBig::from(13u8));
        assert_eq!(backend_sqrt(&ring, &UBig::from(9u8)), Some(UBig::from(3u8)));
        assert_eq!(backend_sqrt(&ring, &UBig::from(4u8)), Some(UBig::from(2u8)));
        let ring = R::new(UBig::from(45u8));
        assert!(backend_sqrt(&ring, &UBig::from(11u8)).is_none());
        assert!(backend_sqrt(&ring, &UBig::from(16u8)).is_none());
        assert_eq!(backend_sqrt(&ring, &UBig::from(34u8)), Some(UBig::from(22u8)));
    }
    check::<ConstDivisor>();
    check::<MontgomeryRepr>();
}

/// The plan cases modulo 7, 13 and 17 on both backends; the no-non-residue
/// moduli answer `None` for a unit even when a root exists (4 mod 9, 4 mod 289).
#[test]
fn backend_fixed_plan_cases() {
    fn check<R: SqrtBackend>() {
        let ring = R::new(UBig::from(7u8));
        assert_eq!(backend_plan_sqrt(&ring, &UBig::from(0u8)), Some(UBig::ZERO));
        assert_eq!(backend_plan_sqrt(&ring, &UBig::from(1u8)), Some(UBig::ONE));
        assert_eq!(backend_plan_sqrt(&ring, &UBig::from(2u8)), Some(UBig::from(3u8)));
        assert!(backend_plan_sqrt(&ring, &UBig::from(3u8)).is_none());

        let ring = R::new(UBig::from(13u8));
        assert_eq!(backend_plan_sqrt(&ring, &UBig::from(9u8)), Some(UBig::from(3u8)));
        assert_eq!(backend_plan_sqrt(&ring, &UBig::from(4u8)), Some(UBig::from(2u8)));

        let ring = R::new(UBig::from(17u8));
        for (a, root) in [
            (2u8, 6u8),
            (4, 2),
            (8, 5),
            (9, 3),
            (13, 8),
            (15, 7),
            (16, 4),
        ] {
            assert_eq!(
                backend_plan_sqrt(&ring, &UBig::from(a)),
                Some(UBig::from(root)),
                "sqrt of {a} mod 17"
            );
        }
        for a in [3u8, 5, 6, 7, 10, 11, 12, 14] {
            assert!(backend_plan_sqrt(&ring, &UBig::from(a)).is_none(), "sqrt of {a} mod 17");
        }

        let ring = R::new(UBig::from(29u8));
        assert_eq!(backend_plan_sqrt(&ring, &UBig::from(28u8)), Some(UBig::from(12u8)));

        for n in [9u32, 289] {
            let ring = R::new(UBig::from(n));
            assert!(backend_plan_sqrt(&ring, &UBig::from(4u8)).is_none(), "plan of 4 mod {n}");
        }
    }
    check::<ConstDivisor>();
    check::<MontgomeryRepr>();
}

/// The plan agrees with `sqrt` on the fixed composite-modulus table, on both backends.
#[test]
fn backend_fixed_plan_composite_table() {
    fn check<R: SqrtBackend>() {
        for (n, a) in [
            (65u32, 2u32),
            (25, 4),
            (91, 9),
            (15, 2),
            (671, 375),
            (45, 11),
            (45, 16),
            (45, 34),
            (15, 6),
        ] {
            let ring = R::new(UBig::from(n));
            let a = UBig::from(a);
            assert_eq!(
                backend_plan_sqrt(&ring, &a),
                backend_sqrt(&ring, &a),
                "sqrt of {a} mod {n}"
            );
        }
    }
    check::<ConstDivisor>();
    check::<MontgomeryRepr>();
}

/// The trivial and even moduli are handled before the plan is consulted; the
/// public plan entry therefore agrees with `sqrt` there too.
#[test]
fn backend_plan_trivial_modulus() {
    for n in [1u32, 2, 8, 100] {
        let ring = ConstDivisor::new(UBig::from(n));
        for a in 0..n {
            let a = UBig::from(a);
            assert_eq!(
                backend_plan_sqrt(&ring, &a),
                backend_sqrt(&ring, &a),
                "sqrt of {a} mod {n}"
            );
        }
    }

    let ring = ConstDivisor::new(UBig::from(8u8));
    assert_eq!(backend_plan_sqrt(&ring, &UBig::from(0u8)), Some(UBig::ZERO));
    assert_eq!(backend_plan_sqrt(&ring, &UBig::from(1u8)), Some(UBig::ONE));
    assert!(backend_plan_sqrt(&ring, &UBig::from(4u8)).is_none());

    let ring = ConstDivisor::new(UBig::from(100u8));
    assert!(backend_plan_sqrt(&ring, &UBig::from(25u8)).is_none());

    let ring = ConstDivisor::new(UBig::ONE);
    assert_eq!(backend_plan_sqrt(&ring, &UBig::ZERO), Some(UBig::ZERO));
}

/// A plan rejects elements from a different ring, for both backends and for a
/// closed-form modulus.
#[test]
fn backend_plan_different_ring_panics() {
    fn assert_panics<R: SqrtBackend>(m: u8, a: u8) {
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let ring = R::new(UBig::from(m));
            let other = R::new(UBig::from(m));
            let plan = R::sqrt_plan(&ring);
            let x = R::reduce(&other, &UBig::from(a));
            let _ = R::plan_sqrt(&plan, &x);
        }));
        let err = result.expect_err("plan accepted an element from another ring");
        let msg = err
            .downcast_ref::<String>()
            .map(String::as_str)
            .or_else(|| err.downcast_ref::<&str>().copied())
            .unwrap_or_default();
        assert!(msg.contains("Modulo values from different rings"), "unexpected panic: {msg}");
    }
    assert_panics::<ConstDivisor>(17, 2);
    assert_panics::<ConstDivisor>(7, 2);
    assert_panics::<MontgomeryRepr>(17, 2);
    assert_panics::<MontgomeryRepr>(7, 2);
}

#[test]
fn backend_plan_send_sync() {
    fn assert_send_sync<T: Send + Sync>() {}
    assert_send_sync::<ModularSqrtPlan<'static>>();
    assert_send_sync::<MontySqrtPlan<'static>>();
}
