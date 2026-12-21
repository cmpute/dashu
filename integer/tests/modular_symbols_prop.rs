//! Bounded property tests for the algebraic laws of `ModularSymbols` on
//! multi-word `IBig`/`UBig`.

use dashu_base::{BitTest, DivRemEuclid, Gcd, UnsignedAbs};
use dashu_int::{IBig, UBig};
use num_modular::ModularSymbols;
use proptest::prelude::*;

mod helpers;

fn arb_ibig() -> impl Strategy<Value = IBig> {
    (any::<bool>(), prop::collection::vec(any::<u32>(), 0..=6)).prop_map(|(neg, limbs)| {
        let mut u = UBig::ZERO;
        for limb in limbs {
            u = (u << 32) | UBig::from(limb);
        }
        let i = IBig::from(u);
        if neg {
            -i
        } else {
            i
        }
    })
}

fn arb_odd_ubig() -> impl Strategy<Value = UBig> {
    prop::collection::vec(any::<u32>(), 1..=6).prop_map(|limbs| {
        let mut u = UBig::ZERO;
        for limb in limbs {
            u = (u << 32) | UBig::from(limb);
        }
        u | UBig::ONE
    })
}

const BASE_CASES: u32 = 4096;

proptest! {
    #![proptest_config(helpers::proptest_config(BASE_CASES))]

    /// Algebraic laws on multi-word `IBig` / `UBig`:
    /// - complete multiplicativity of Kronecker in both arguments;
    /// - Jacobi agreement with Euclidean residue `a mod n`, with Kronecker,
    ///   and between `&IBig` and `&UBig` moduli;
    /// - quadratic reciprocity for positive odd integers.
    #[test]
    fn algebraic_laws_random(
        a in arb_ibig(),
        b in arb_ibig(),
        m in arb_ibig(),
        n in arb_ibig(),
        odd in arb_odd_ubig(),
    ) {
        // Multiplicativity of Kronecker in the first argument
        prop_assert_eq!((&a * &b).kronecker(&n), a.kronecker(&n) * b.kronecker(&n));

        // Multiplicativity of Kronecker in the second argument
        if !m.is_zero() && !n.is_zero() {
            prop_assert_eq!(a.kronecker(&(&m * &n)), a.kronecker(&m) * a.kronecker(&n));
        }

        // Jacobi agrees with Euclidean residue and with Kronecker on positive odd modulus
        let iodd = IBig::from(odd.clone());
        let rem = (&a).div_rem_euclid(&iodd).1;
        let expected = rem.checked_jacobi(&odd);
        prop_assert_eq!(a.checked_jacobi(&iodd), expected);
        prop_assert_eq!(a.checked_jacobi(&odd), expected);
        prop_assert_eq!(Some(a.kronecker(&iodd)), expected);
        prop_assert_eq!(Some(a.kronecker(&odd)), expected);

        // Consistency between IBig(&UBig) and IBig(&IBig) for non-negative n
        let un = n.clone().unsigned_abs();
        let pos_n = IBig::from(un.clone());
        prop_assert_eq!(a.kronecker(&un), a.kronecker(&pos_n));
        prop_assert_eq!(a.checked_jacobi(&un), a.checked_jacobi(&pos_n));

        // Quadratic reciprocity on two positive odd integers
        let odd2 = m.unsigned_abs() | UBig::ONE;
        let i1 = IBig::from(odd.clone());
        let i2 = IBig::from(odd2.clone());
        let lhs = i1.jacobi(&i2) * i2.jacobi(&i1);
        let rhs = if odd.bit(1) && odd2.bit(1) { -1 } else { 1 };
        let g = Gcd::gcd(&odd, &odd2);
        if g.is_one() {
            prop_assert_eq!(lhs, rhs);
        } else {
            prop_assert_eq!(lhs, 0);
        }
    }
}
