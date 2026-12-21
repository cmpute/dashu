//! Bounded property tests for modular square roots and their `SqrtPlan`s.

use dashu_int::{fast_div::ConstDivisor, monty::MontgomeryRepr, UBig};
use proptest::prelude::*;

mod helpers;
use helpers::{
    barrett_sqrt, composite_and_residue, is_smaller_root, jacobi, monty_sqrt,
    plan_agrees_with_sqrt, prime_and_residue,
};

const BASE_CASES: u32 = 4096;

proptest! {
    #![proptest_config(helpers::proptest_config(BASE_CASES))]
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
