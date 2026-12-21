//! Exact-path integer-ratio division (`Context::div_int`) fixed regression tests.

use dashu_base::Approximation::*;
use dashu_float::round::mode;
use dashu_float::round::{Round, Rounded, Rounding, Rounding::*};
use dashu_float::{Context, FBig, FpError, Repr, Word};
use dashu_int::{IBig, UBig};

/// An integer ratio with the given parts.
fn ratio(numerator: i64, denominator: u64) -> (IBig, UBig) {
    (IBig::from(numerator), UBig::from(denominator))
}

/// A float with the given value, flagged exact (`None`) or inexact with the adjustment
/// that was applied to the truncated significand.
fn rounded<R: Round, const B: Word>(value: i64, adjust: Option<Rounding>) -> Rounded<FBig<R, B>> {
    match adjust {
        None => Exact(FBig::from(value)),
        Some(adjust) => Inexact(FBig::from(value), adjust),
    }
}

#[test]
fn test_div_int_rounding_decision() {
    // One input per outcome of comparing the dropped part with half a unit of the last kept
    // digit, all at precision 1 in base 10. The numerator's top `precision + denominator`
    // digits are divided by the denominator; a digit is dropped from the quotient when it
    // is 10 or more, and the digits below the divided part are the sticky digits.
    // (input, value under HalfEven, value under HalfAway)
    let cases = [
        // padded numerator, the quotient fits the precision
        ((12, 8), (2, Some(AddOne)), (2, Some(AddOne))), // 1.5: an exact tie, odd digit
        ((20, 8), (2, Some(NoOp)), (3, Some(AddOne))),   // 2.5: an exact tie, even digit
        ((11, 8), (1, Some(NoOp)), (1, Some(NoOp))),     // 1.375
        ((13, 8), (2, Some(AddOne)), (2, Some(AddOne))), // 1.625
        ((16, 8), (2, None), (2, None)),                 // 2: exact
        ((12, 5), (2, Some(NoOp)), (2, Some(NoOp))),     // 2.4: a fifth below the tie
        ((13, 5), (3, Some(AddOne)), (3, Some(AddOne))), // 2.6: a fifth above
        ((10, 5), (2, None), (2, None)),                 // 2: exact
        // padded numerator, one digit of the quotient is dropped
        ((19, 1), (20, Some(AddOne)), (20, Some(AddOne))), // 19: digit 9 is past the half on its own
        ((11, 1), (10, Some(NoOp)), (10, Some(NoOp))),     // 11: digit 1 is far below the half
        ((15, 1), (20, Some(AddOne)), (20, Some(AddOne))), // 15: an exact tie, odd
        ((25, 1), (20, Some(NoOp)), (30, Some(AddOne))),   // 25: an exact tie, even
        ((29, 2), (10, Some(NoOp)), (10, Some(NoOp))),     // 14.5: digit 4, remainder one half
        ((31, 2), (20, Some(AddOne)), (20, Some(AddOne))), // 15.5: digit 5, a remainder is left
        ((251, 10), (30, Some(AddOne)), (30, Some(AddOne))), // 25.1: digit 5, a remainder is left
        ((30, 2), (20, Some(AddOne)), (20, Some(AddOne))), // 15: digit 5, an exact tie
        ((303, 10), (30, Some(NoOp)), (30, Some(NoOp))),   // 30.3: the dropped digit is 0
        ((20, 2), (10, None), (10, None)),                 // 10: exact
        ((99, 1), (100, Some(AddOne)), (100, Some(AddOne))), // 99: rounding up carries a digit
        // wide numerator: the digits cut off are the sticky part
        ((130, 2), (60, Some(NoOp)), (70, Some(AddOne))), // 65: an exact tie, even
        ((131, 2), (70, Some(AddOne)), (70, Some(AddOne))), // 65.5: sticky digits tip the tie
        ((125, 2), (60, Some(NoOp)), (60, Some(NoOp))),   // 62.5: no remainder, two below
        ((250, 1), (200, Some(NoOp)), (300, Some(AddOne))), // 250: digit 5, an exact tie
        ((257, 1), (300, Some(AddOne)), (300, Some(AddOne))), // 257: digit 5, sticky digits
        ((247, 1), (200, Some(NoOp)), (200, Some(NoOp))), // 247: digit 4, out of reach
        ((275, 1), (300, Some(AddOne)), (300, Some(AddOne))), // 275: digit 7, past the half
        ((225, 1), (200, Some(NoOp)), (200, Some(NoOp))), // 225: digit 2
        ((125, 5), (20, Some(NoOp)), (30, Some(AddOne))), // 25: a fifth below the tie, closed by the sticky digits
        ((124, 5), (20, Some(NoOp)), (20, Some(NoOp))),   // 24.8: a fifth below, not quite closed
        ((126, 5), (30, Some(AddOne)), (30, Some(AddOne))), // 25.2: a fifth below, crossed
        ((119, 5), (20, Some(NoOp)), (20, Some(NoOp))),   // 23.8: far below, large sticky digits
        ((2503, 10), (300, Some(AddOne)), (300, Some(AddOne))), // 250.3: digit 5, sticky digits
        ((3005, 10), (300, Some(NoOp)), (300, Some(NoOp))), // 300.5: the dropped digit is 0
    ];
    for ((num, den), even, away) in cases {
        let (num, den) = ratio(num, den);
        assert_eq!(
            Context::<mode::HalfEven>::new(1)
                .div_int::<10>(&num, &den)
                .unwrap(),
            rounded::<mode::HalfEven, 10>(even.0, even.1),
            "{num}/{den} under HalfEven"
        );
        assert_eq!(
            Context::<mode::HalfAway>::new(1)
                .div_int::<10>(&num, &den)
                .unwrap(),
            rounded::<mode::HalfAway, 10>(away.0, away.1),
            "{num}/{den} under HalfAway"
        );
    }
}

#[test]
fn test_div_int_rounding_modes() {
    // 65.5 at 1 digit: the sticky digit settles the tie, so the result rounds away from
    // zero under every mode that looks at the size of the dropped part
    let (num, den) = ratio(131, 2);
    assert_eq!(
        Context::<mode::HalfEven>::new(1)
            .div_int::<10>(&num, &den)
            .unwrap(),
        rounded::<mode::HalfEven, 10>(70, Some(AddOne))
    );
    assert_eq!(
        Context::<mode::HalfAway>::new(1)
            .div_int::<10>(&num, &den)
            .unwrap(),
        rounded::<mode::HalfAway, 10>(70, Some(AddOne))
    );
    assert_eq!(
        Context::<mode::Zero>::new(1)
            .div_int::<10>(&num, &den)
            .unwrap(),
        rounded::<mode::Zero, 10>(60, Some(NoOp))
    );
    assert_eq!(
        Context::<mode::Away>::new(1)
            .div_int::<10>(&num, &den)
            .unwrap(),
        rounded::<mode::Away, 10>(70, Some(AddOne))
    );
    assert_eq!(
        Context::<mode::Up>::new(1)
            .div_int::<10>(&num, &den)
            .unwrap(),
        rounded::<mode::Up, 10>(70, Some(AddOne))
    );
    assert_eq!(
        Context::<mode::Down>::new(1)
            .div_int::<10>(&num, &den)
            .unwrap(),
        rounded::<mode::Down, 10>(60, Some(NoOp))
    );

    // the same value negated: the directed modes follow the sign
    let (num, den) = ratio(-131, 2);
    assert_eq!(
        Context::<mode::Zero>::new(1)
            .div_int::<10>(&num, &den)
            .unwrap(),
        rounded::<mode::Zero, 10>(-60, Some(NoOp))
    );
    assert_eq!(
        Context::<mode::Away>::new(1)
            .div_int::<10>(&num, &den)
            .unwrap(),
        rounded::<mode::Away, 10>(-70, Some(SubOne))
    );
    assert_eq!(
        Context::<mode::Up>::new(1)
            .div_int::<10>(&num, &den)
            .unwrap(),
        rounded::<mode::Up, 10>(-60, Some(NoOp))
    );
    assert_eq!(
        Context::<mode::Down>::new(1)
            .div_int::<10>(&num, &den)
            .unwrap(),
        rounded::<mode::Down, 10>(-70, Some(SubOne))
    );
}

#[test]
fn test_div_int_odd_base() {
    // In base 3 at precision 1, the numerator 11k₃ is split into 11₃ = 4 and the sticky
    // digit k. The quotient 4 drops the digit 1, which is one third below the half, and
    // leaves no remainder: the sticky digit alone decides.
    let nine = || FBig::<mode::HalfEven, 3>::from(9u8);
    let (num, den) = ratio(12, 1);
    assert_eq!(
        Context::<mode::HalfEven>::new(1)
            .div_int::<3>(&num, &den)
            .unwrap(),
        Inexact(nine(), NoOp)
    ); // 110₃
    let (num, den) = ratio(13, 1);
    assert_eq!(
        Context::<mode::HalfEven>::new(1)
            .div_int::<3>(&num, &den)
            .unwrap(),
        Inexact(nine(), NoOp)
    ); // 111₃
    let (num, den) = ratio(14, 1);
    assert_eq!(
        Context::<mode::HalfEven>::new(1)
            .div_int::<3>(&num, &den)
            .unwrap(), // 112₃
        Inexact(FBig::<mode::HalfEven, 3>::from(18u8), AddOne)
    );
}

#[test]
fn test_div_int_special_values() {
    // a zero numerator is an exact zero that keeps the precision
    let (num, den) = ratio(0, 7);
    let zero = Context::<mode::HalfEven>::new(24)
        .div_int::<10>(&num, &den)
        .unwrap();
    assert_eq!(zero, Exact(FBig::<mode::HalfEven, 10>::ZERO));
    assert_eq!(zero.value().precision(), 24);

    // nonzero / 0 = ±inf: a value, not an error, exactly the result
    let (num, den) = ratio(5, 0);
    let pos = Context::<mode::HalfEven>::new(8)
        .div_int::<10>(&num, &den)
        .unwrap();
    assert_eq!(pos.value_ref().precision(), 8);
    assert_eq!(pos.map(FBig::into_repr), Exact(Repr::<10>::infinity()));
    let (num, den) = ratio(-5, 0);
    let neg = Context::<mode::HalfEven>::new(8)
        .div_int::<10>(&num, &den)
        .unwrap();
    assert_eq!(neg.map(FBig::into_repr), Exact(Repr::<10>::neg_infinity()));

    // 0/0 is indeterminate
    let (num, den) = ratio(0, 0);
    assert_eq!(
        Context::<mode::HalfEven>::new(8).div_int::<10>(&num, &den),
        Err(FpError::Indeterminate)
    );
}

#[test]
#[should_panic]
fn test_div_int_unlimited_precision_panics() {
    let (num, den) = ratio(1, 3);
    drop(Context::<mode::HalfEven>::new(0).div_int::<10>(&num, &den));
}
