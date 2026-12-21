use core::str::FromStr;

use dashu_float::round::mode::{Down, HalfAway, HalfEven, Zero};
use dashu_float::{DBig, FBig, Repr, Word};
use dashu_int::IBig;

type FBin = FBig<Zero, 2>;

mod helpers;

#[test]
#[rustfmt::skip::macros(fbig)]
fn test_sum() {
    let nums = [
        fbig!(-0x1p2),
        fbig!(-0x1p1),
        fbig!(-0x1),
        fbig!(-0x1p-1),
        fbig!(-0x1p-2),
        fbig!(0),
        fbig!(0x1p-2),
        fbig!(0x1p-1),
        fbig!(0x1),
        fbig!(0x1p1),
        fbig!(0x1p2),
    ];

    assert_eq!(nums[..0].iter().sum::<FBin>(), fbig!(0));
    assert_eq!(nums[..1].iter().sum::<FBin>(), fbig!(-0x1p2));
    assert_eq!(nums[..2].iter().sum::<FBin>(), fbig!(-0x3p1));
    assert_eq!(nums[..4].iter().sum::<FBin>(), fbig!(-0xfp-1));
    // The full set is symmetric around zero, so the correctly-rounded sum is exactly 0. (The previous
    // per-step fold accumulated rounding and reported 0x1p-2 here.)
    assert_eq!(nums.iter().sum::<FBin>(), fbig!(0));
    assert_eq!(nums.into_iter().sum::<FBin>(), fbig!(0));

    let nums = [
        dbig!(-0001e2),
        dbig!(-1e1),
        dbig!(-1),
        dbig!(-1e-1),
        dbig!(-1e-2),
        dbig!(0),
        dbig!(1e-2),
        dbig!(1e-1),
        dbig!(1),
        dbig!(1e1),
        dbig!(1e2),
    ];

    assert_eq!(nums[..0].iter().sum::<DBig>(), dbig!(0));
    assert_eq!(nums[..1].iter().sum::<DBig>(), dbig!(-1e2));
    assert_eq!(nums[..2].iter().sum::<DBig>(), dbig!(-11e1));
    assert_eq!(nums[..4].iter().sum::<DBig>(), dbig!(-1111e-1));
    // Symmetric around zero → the correctly-rounded sum is exactly 0 (the previous fold gave 1e-2).
    assert_eq!(nums.iter().sum::<DBig>(), dbig!(0));
    assert_eq!(nums.into_iter().sum::<DBig>(), dbig!(0));
}

#[test]
#[rustfmt::skip::macros(fbig)]
fn test_prod() {
    let nums = [
        fbig!(-0x1p2),
        fbig!(0x1p1),
        fbig!(-0x1),
        fbig!(0x1p-1),
        fbig!(-0x1p-2),
        fbig!(0),
    ];

    assert_eq!(nums[..0].iter().product::<FBin>(), fbig!(0x1));
    assert_eq!(nums[..1].iter().product::<FBin>(), fbig!(-0x1p2));
    assert_eq!(nums[..2].iter().product::<FBin>(), fbig!(-0x1p3));
    assert_eq!(nums[..4].iter().product::<FBin>(), fbig!(0x1p2));
    assert_eq!(nums.iter().product::<FBin>(), fbig!(0));
    assert_eq!(nums.into_iter().product::<FBin>(), fbig!(0));

    let nums = [
        dbig!(-0001e2),
        dbig!(1e1),
        dbig!(-1),
        dbig!(1e-1),
        dbig!(-1e-2),
        dbig!(0),
    ];

    assert_eq!(nums[..0].iter().product::<DBig>(), dbig!(1));
    assert_eq!(nums[..1].iter().product::<DBig>(), dbig!(-1e2));
    assert_eq!(nums[..2].iter().product::<DBig>(), dbig!(-1e3));
    assert_eq!(nums[..4].iter().product::<DBig>(), dbig!(1e2));
    assert_eq!(nums.iter().product::<DBig>(), dbig!(0));
    assert_eq!(nums.into_iter().product::<DBig>(), dbig!(0));
}

// ---- public iterator tests moved from float/src/iter.rs ----

type F = FBig<HalfAway, 10>;

fn r<const B: Word>(sig: i128, exp: isize) -> Repr<B> {
    Repr::new(IBig::from(sig), exp)
}

#[test]
fn sum_empty() {
    let s: F = core::iter::empty::<F>().sum();
    assert_eq!(s, F::ZERO);
    assert!(s.repr().is_pos_zero());
}

#[test]
fn sum_single() {
    let a = F::from_str("1.234").unwrap();
    let s: F = core::iter::once(a.clone()).sum();
    assert_eq!(s, a);
}

#[test]
fn sum_cancellation_is_positive_zero() {
    // 0.5 + (-0.5) must yield +0 under round-to-nearest (IEEE 754 §6.3), matching chained `+` —
    // the exact-cancellation exponent (-1) must not be mistaken for the `-0` sentinel.
    let half = F::from_str("0.5").unwrap();
    let s: F = [half.clone(), -half].into_iter().sum();
    assert!(s.repr().is_pos_zero());
    assert!(!s.repr().is_neg_zero());
}

// The sign of a zero sum follows IEEE 754 §6.3 folded left: like-signed zeros keep their
// sign, a single addend is itself, and mixed-sign zeros cancel to +0 (nearest).
#[test]
fn sum_keeps_sign_of_all_neg_zero_addends() {
    let nz = -F::ZERO; // -0
    assert!(nz.repr().is_neg_zero());
    let s: F = core::iter::once(nz.clone()).sum();
    assert!(s.repr().is_neg_zero(), "sum of one -0 is -0");
    let s: F = [nz.clone(), nz.clone()].into_iter().sum();
    assert!(s.repr().is_neg_zero(), "sum of two -0 is -0");
    let s: F = [nz, F::ZERO].into_iter().sum();
    assert!(s.repr().is_pos_zero(), "-0 + (+0) is +0 (nearest)");
}

#[test]
fn sum_zero_is_neg_zero_under_down() {
    type FD = FBig<Down, 10>;
    // exact cancellation of nonzero addends → -0 under roundTowardNegative
    let one = FD::from_str("1.0").unwrap();
    let s: FD = [one.clone(), -one].into_iter().sum();
    assert!(s.repr().is_neg_zero());
}

#[test]
fn sum_ref_iter() {
    let a = F::from_str("1.23").unwrap();
    let b = F::from_str("4.56").unwrap();
    let vals = [a, b];
    let s: F = vals.iter().sum();
    assert_eq!(s, F::from_str("5.79").unwrap());
}

#[test]
fn sum_exact_cancellation() {
    let a = F::from_str("1.00").unwrap();
    let b = F::from_str("-1.00").unwrap();
    let s: F = [a, b].into_iter().sum();
    assert!(s.repr().is_pos_zero()); // exact zero → +0
}

#[test]
fn sum_uses_max_precision() {
    let a = F::from_str("1.234").unwrap(); // precision 4
    let b = F::from_str("5.6").unwrap(); // precision 2
    let s: F = [a, b].into_iter().sum();
    assert_eq!(s, F::from_str("6.834").unwrap());
    assert_eq!(s.precision(), 4); // max of the two operand precisions
}

// The headline regression: per-step truncation loses almost all the mass, the precise sum does
// not. 11 copies of 0.9 at precision 1, truncation: exact sum 9.9 → 9, naive fold → 1.
#[test]
fn sum_precise_beats_naive_truncation() {
    type Z = FBig<Zero, 10>;
    let vals: Vec<Z> = (0..11)
        .map(|_| Z::from_parts(9.into(), -1)) // 0.9, precision 1
        .collect();

    let precise: Z = vals.iter().cloned().sum();
    assert_eq!(precise, Z::from_parts(9.into(), 0)); // 9.9 truncated to 1 digit = 9

    let naive: Z = vals.iter().cloned().fold(Z::ZERO, |acc, v| acc + v);
    assert_eq!(naive, Z::from_parts(1.into(), 0)); // 0.9+0.9=1.8→1, then stuck at 1
    assert_ne!(precise, naive);
}

// Fixed exact anchors (previously compared against an unlimited-precision oracle).
#[test]
fn sum_matches_fixed_exact_anchor() {
    fn check<const B: Word>(strs: &[&str], expected: &str, precision: usize) {
        let vals: Vec<FBig<HalfEven, B>> = strs
            .iter()
            .map(|s| FBig::<HalfEven, B>::from_str(s).unwrap())
            .collect();
        let precise: FBig<HalfEven, B> = vals.into_iter().sum();
        assert_eq!(precise.precision(), precision);
        assert_eq!(precise, FBig::<HalfEven, B>::from_str(expected).unwrap());
    }
    check::<10>(&["1.234", "5.6", "0.001"], "6.835", 4);
    check::<10>(&["9.99", "0.009", "0.0009"], "9.9999", 5);
    check::<2>(&["1.1", "0.01", "0.001", "0.0001"], "1.1111", 5);
}

#[test]
fn product_owned_and_ref() {
    let a = F::from_str("1.2").unwrap();
    let b = F::from_str("3.0").unwrap();
    let expected = &a * &b;
    let owned: F = [a.clone(), b.clone()].into_iter().product();
    let by_ref: F = [a, b].iter().product();
    assert_eq!(owned, expected);
    assert_eq!(by_ref, expected);
}

#[test]
#[should_panic(expected = "arithmetic operations with the infinity are not allowed")]
fn sum_infinite_panics() {
    let _: F = core::iter::once(F::INFINITY).sum();
}

// Exercises the zero short-circuit in `impl Add for &Repr`: a `-0` sentinel exponent must not
// corrupt the accumulator exponent.
#[test]
fn repr_add_neg_zero_is_identity() {
    let nz = Repr::<10>::neg_zero();
    let x = r::<10>(5, -2); // 0.05
                            // -0 + x == x, x + -0 == x (exact, pre-rounding)
    assert_eq!(&nz + &x, x);
    assert_eq!(&x + &nz, x);
    assert_eq!(&nz + &nz, Repr::<10>::neg_zero());
    // 1 + -1 cancels to +0 (not -0)
    assert_eq!(&r::<10>(1, 0) + &r::<10>(-1, 0), Repr::<10>::zero());
}
