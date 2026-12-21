//! Tests for the hyperbolic functions: fixture values, IEEE-754 special values,
//! identities, and domain handling.

mod helpers;

use core::str::FromStr;

use dashu_base::Sign;
use dashu_float::ops::Abs;
use dashu_float::{round::mode, Context, DBig, FBig, Repr};
use dashu_int::IBig;

#[test]
fn test_values() {
    // Low-precision fixtures, verified against mpmath
    // (sinh(0.5)=0.5210953054937474, cosh(0.5)=1.1276259652063807, …).
    let x = dbig!(0.5000000);
    assert_eq!(x.sinh().to_string(), "0.52109531");
    assert_eq!(x.cosh().to_string(), "1.127626");
    assert_eq!(x.tanh().to_string(), "0.46211716");
    assert_eq!(x.asinh().to_string(), "0.48121183");
    assert_eq!(x.atanh().to_string(), "0.54930614");
    let two = dbig!(2.000000);
    assert_eq!(two.acosh().to_string(), "1.316958");
}

#[test]
fn test_signed_zeros() {
    let ctx = Context::<mode::HalfEven>::new(30);
    // odd functions preserve the sign of zero: sinh/tanh/asinh/atanh(−0) = −0
    assert!(ctx
        .sinh::<10>(&Repr::<10>::zero(), None)
        .unwrap()
        .value()
        .repr()
        .is_pos_zero());
    assert!(ctx
        .sinh::<10>(&Repr::<10>::neg_zero(), None)
        .unwrap()
        .value()
        .repr()
        .is_neg_zero());
    assert!(ctx
        .tanh::<10>(&Repr::<10>::neg_zero(), None)
        .unwrap()
        .value()
        .repr()
        .is_neg_zero());
    assert!(ctx
        .asinh::<10>(&Repr::<10>::neg_zero(), None)
        .unwrap()
        .value()
        .repr()
        .is_neg_zero());
    assert!(ctx
        .atanh::<10>(&Repr::<10>::neg_zero(), None)
        .unwrap()
        .value()
        .repr()
        .is_neg_zero());
    // even function: cosh(±0) = 1
    assert_eq!(
        ctx.cosh::<10>(&Repr::<10>::neg_zero(), None)
            .unwrap()
            .value(),
        dbig!(1)
    );
}

/// Exact results at zero do not need a precision to round to: a zero carrying unlimited
/// precision (`FBig::ZERO`) used to panic with "precision cannot be 0".
#[test]
fn test_exact_results_at_unlimited_precision_zero() {
    type F = FBig<mode::HalfEven, 2>;
    // the unlimited-precision zeros (`try_from(0.0)` counts as one digit since #144)
    for zero in [F::ZERO, -F::ZERO] {
        assert_eq!(zero.precision(), 0);
        assert_eq!(zero.sinh(), F::ZERO);
        assert_eq!(zero.cosh(), F::ONE);
        assert_eq!(zero.sinh_cosh(), (F::ZERO, F::ONE));
        assert_eq!(zero.sinh_pi(), F::ZERO);
        assert_eq!(zero.cosh_pi(), F::ONE);
        assert_eq!(zero.sinh_cosh_pi(), (F::ZERO, F::ONE));
        assert_eq!(zero.tanh(), F::ZERO);
        assert_eq!(zero.asinh(), F::ZERO);
        assert_eq!(zero.atanh(), F::ZERO);
    }
    let neg_zero = F::try_from(-0.0f64).unwrap();
    assert!(neg_zero.sinh().repr().is_neg_zero());
    assert!(neg_zero.sinh_pi().repr().is_neg_zero());
    assert!(neg_zero.tanh().repr().is_neg_zero());
    assert!(neg_zero.asinh().repr().is_neg_zero());
    assert!(neg_zero.atanh().repr().is_neg_zero());
    // acosh(1) = 0 is exact as well
    assert_eq!(F::ONE.acosh(), F::ZERO);
}

/// Tiny arguments, down to exponents in the lower half of the `isize` range: `sinh`, `tanh`,
/// `asinh` and `atanh` are the float next to `x` on a known side, `cosh` the float next to 1 —
/// decided directly, under every mode and with the right flag, instead of by a working
/// precision of `2·|log2 x|` bits (or an underflowing `x²`).
#[test]
fn test_tiny_argument() {
    use dashu_base::Approximation::Inexact;
    use dashu_float::round::Rounding::{AddOne, NoOp};
    let p = 53usize;
    let ones = (IBig::ONE << p) - IBig::ONE;
    for e in [
        -1000isize,
        -1_000_000,
        isize::MIN / 4,
        -(isize::MAX / 2) - 10,
    ] {
        let x = Repr::<2>::new(IBig::ONE, e);
        let same = || FBig::<mode::Down, 2>::from_parts(1.into(), e);
        let inside = || FBig::<mode::Down, 2>::from_parts(ones.clone(), e - p as isize);
        let down = Context::<mode::Down>::new(p);
        // sinh and atanh move away from zero, tanh and asinh towards it
        assert_eq!(down.sinh(&x, None), Ok(Inexact(same(), NoOp)), "e = {e}");
        assert_eq!(down.atanh(&x, None), Ok(Inexact(same(), NoOp)));
        assert_eq!(down.tanh(&x, None), Ok(Inexact(inside(), NoOp)));
        assert_eq!(down.asinh(&x, None), Ok(Inexact(inside(), NoOp)));
        assert_eq!(down.cosh(&x, None), Ok(Inexact(FBig::ONE, NoOp)));
        assert_eq!(down.cosh_pi(&x, None), Ok(Inexact(FBig::ONE, NoOp)));
        assert_eq!(down.sinh_cosh(&x, None), (down.sinh(&x, None), down.cosh(&x, None)));
        assert_eq!(down.sinh_cosh_pi(&x, None), (down.sinh_pi(&x, None), down.cosh_pi(&x, None)));

        let up = Context::<mode::Up>::new(p);
        let above_one = FBig::<mode::Up, 2>::from_parts((IBig::ONE << (p - 1)) + 1, 1 - p as isize);
        assert_eq!(up.cosh(&x, None), Ok(Inexact(above_one.clone(), AddOne)));
        assert_eq!(up.cosh_pi(&x, None), Ok(Inexact(above_one, AddOne)));
        let next = FBig::<mode::Up, 2>::from_parts((IBig::ONE << (p - 1)) + 1, e + 1 - p as isize);
        assert_eq!(up.sinh(&x, None), Ok(Inexact(next, AddOne)));
        assert_eq!(up.tanh(&x, None), Ok(Inexact(FBig::from_parts(1.into(), e), AddOne)));

        // sinh(π·x) = π·x·(1 + tiny): the digits of π, at the argument's exponent
        let pi = Context::<mode::Down>::new(p).pi::<2>(None).value();
        let (sig, exp) = pi.into_repr().into_parts();
        let want = FBig::<mode::Down, 2>::from_parts(sig, exp + e);
        assert_eq!(down.sinh_pi(&x, None).unwrap().value(), want, "sinh_pi, e = {e}");
    }
}

/// Right at the bottom of the exponent range the neighbours of `x` have no representable last
/// place: the functions that return `x ± tiny` report an underflow, `cosh` is the float next
/// to 1.
#[test]
fn test_argument_at_bottom_of_exponent_range() {
    use dashu_base::Approximation::Inexact;
    use dashu_float::round::Rounding::NoOp;
    use dashu_float::FpError;
    let x = Repr::<2>::new(IBig::ONE, isize::MIN + 10);
    let neg = -x.clone();
    let down = Context::<mode::Down>::new(53);
    assert_eq!(down.sinh(&x, None), Err(FpError::Underflow(Sign::Positive)));
    assert_eq!(down.tanh(&neg, None), Err(FpError::Underflow(Sign::Negative)));
    assert_eq!(down.asinh(&x, None), Err(FpError::Underflow(Sign::Positive)));
    assert_eq!(down.atanh(&neg, None), Err(FpError::Underflow(Sign::Negative)));
    assert_eq!(down.cosh(&x, None), Ok(Inexact(FBig::ONE, NoOp)));
    let (s, c) = down.sinh_cosh(&x, None);
    assert_eq!(s, Err(FpError::Underflow(Sign::Positive)));
    assert_eq!(c, Ok(Inexact(FBig::ONE, NoOp)));
}

/// `asinh(x) = x − x³/6 + 3x⁵/40 − …`, and for `x = c·3^-100` in base 3 the first two terms
/// add up to an exact midpoint of two 255-digit floats (`3^54/2` is a half-integer). The result
/// is that midpoint plus `3x⁵/40`, a near-tie that takes about twice the precision to resolve —
/// and that the round-to-nearest modes could not resolve at any working precision: the loop did
/// not return (the half-ulp bound of an odd base stops `3^-129` ulps short of the midpoint).
#[test]
fn test_asinh_near_tie_in_odd_base() {
    use dashu_base::Approximation::Inexact;
    use dashu_float::round::Rounding::AddOne;
    let three = IBig::from(3);
    // (c, the half-integer part c³·3^k/2 that x³/6 removes, the exponent of the last place)
    let cases = [
        (1, three.pow(54), -355isize),
        (7, IBig::from(343) * three.pow(52), -353),
    ];
    for (c, odd, last) in cases {
        let x = Repr::<3>::new(IBig::from(c), -100);
        // in units of the last place: x − x³/6 = c·3^(−100 − last) − odd/2
        let below = IBig::from(c) * three.pow((-100 - last) as usize) - (&odd + IBig::ONE) / 2;
        let above = &below + IBig::ONE;
        let f = |sig: &IBig| FBig::<mode::HalfEven, 3>::from_parts(sig.clone(), last);
        // just above the midpoint: the nearest modes round up, towards zero truncates
        assert_eq!(
            Context::<mode::HalfEven>::new(255).asinh(&x, None),
            Ok(Inexact(f(&above), AddOne)),
            "c = {c}"
        );
        assert_eq!(
            Context::<mode::HalfAway>::new(255)
                .asinh(&x, None)
                .unwrap()
                .value()
                .repr(),
            f(&above).repr()
        );
        assert_eq!(
            Context::<mode::Down>::new(255)
                .asinh(&x, None)
                .unwrap()
                .value()
                .repr(),
            f(&below).repr()
        );
        // odd: the mirror image, with the flag of a negative value
        let neg = Context::<mode::HalfEven>::new(255)
            .asinh(&-x.clone(), None)
            .unwrap();
        assert_eq!(neg.value_ref().repr(), (-f(&above)).repr());
        // one digit more or less and it is an ordinary rounding
        for p in [200usize, 254, 256] {
            let narrow = Context::<mode::HalfEven>::new(p).asinh(&x, None).unwrap();
            let wide = Context::<mode::HalfEven>::new(700).asinh(&x, None).unwrap();
            assert_eq!(narrow.value(), wide.value().with_precision(p).value(), "p = {p}");
        }
    }
}

/// The `Rounding` flag of a `tanh` that saturates next to `±1` is the adjustment applied to
/// the truncated significand, as everywhere else: `tanh(13)` at 10 digits towards zero is the
/// truncation `0.9999999999` itself — `NoOp`, like `tanh(12)` one step below the saturation
/// shortcut — and a result carried up to `±1` is `AddOne` / `SubOne`.
#[test]
fn test_tanh_saturation_flag() {
    use dashu_base::Approximation::Inexact;
    use dashu_float::round::Rounding::{AddOne, NoOp, SubOne};
    type Z = FBig<mode::Zero, 10>;
    let nines = Z::from_str("0.9999999999").unwrap();
    let ctx = Context::<mode::Zero>::new(10);
    for s in ["12", "13", "100", "1e30"] {
        let x = Z::from_str(s).unwrap();
        assert_eq!(ctx.tanh(x.repr(), None), Ok(Inexact(nines.clone(), NoOp)), "tanh({s})");
        let neg = -x;
        assert_eq!(ctx.tanh(neg.repr(), None), Ok(Inexact(-nines.clone(), NoOp)), "tanh(-{s})");
    }
    // 400 digits: 461.0 is below the shortcut's threshold, 461.4 above it
    let ctx = Context::<mode::Zero>::new(400);
    let nines = Z::from_str(&format!("0.{}", "9".repeat(400))).unwrap();
    for s in ["461.0", "461.4"] {
        let x = Z::from_str(s).unwrap();
        assert_eq!(ctx.tanh(x.repr(), None), Ok(Inexact(nines.clone(), NoOp)), "tanh({s})");
    }
    // the modes that carry the magnitude up to 1 (1 − tanh(12.5) = 2.8e-11, below half an ulp;
    // 12.5 is still on the Ziv path, 13 past the shortcut's threshold)
    type H = FBig<mode::HalfEven, 10>;
    let ctx = Context::<mode::HalfEven>::new(10);
    for s in ["12.5", "13", "100"] {
        let x = H::from_str(s).unwrap();
        assert_eq!(ctx.tanh(x.repr(), None), Ok(Inexact(H::ONE, AddOne)), "tanh({s})");
        let neg = -x;
        assert_eq!(ctx.tanh(neg.repr(), None), Ok(Inexact(H::NEG_ONE, SubOne)), "tanh(-{s})");
    }
    // base 2 at each of the standard precisions, both directed modes
    for p in [20usize, 50, 100, 500] {
        let x = Repr::<2>::new(IBig::from(1755648), 0);
        let ones = FBig::from_parts((IBig::ONE << p) - IBig::ONE, -(p as isize));
        let down = Context::<mode::Down>::new(p);
        assert_eq!(down.tanh(&x, None), Ok(Inexact(ones, NoOp)), "p = {p}");
        assert_eq!(down.tanh(&-x.clone(), None), Ok(Inexact(FBig::NEG_ONE, SubOne)));
        let up = Context::<mode::Up>::new(p);
        assert_eq!(up.tanh(&x, None), Ok(Inexact(FBig::ONE, AddOne)));
    }
}

/// `sinh_pi` / `cosh_pi` of a large argument at a low precision: the exponent `π·x` formed at
/// the working precision was uncertain by whole units (`x = 2^45` at 1 bit: by `2^39`), and the
/// resulting radius — astronomically larger than the value — ran the certification out of
/// memory. The working precision now covers the argument's integer digits, and an argument
/// past the exponent range is reported as an overflow at once.
#[test]
fn test_sinh_cosh_pi_large_argument() {
    use dashu_float::FpError;
    // The reported 45..60 exponents overflow the 32-bit isize exponent range; the smaller
    // exponents still exercise the same low-precision π·x uncertainty there.
    let exponents: &[isize] = if cfg!(target_pointer_width = "64") {
        &[30, 38, 45, 60]
    } else {
        &[18, 22, 25, 27]
    };
    for &e in exponents {
        let x = Repr::<2>::new(IBig::from(1), e);
        // the reference: 100 bits, truncated once more (truncations compose)
        let wide = Context::<mode::Zero>::new(100);
        let (sh_wide, ch_wide) = wide.sinh_cosh_pi(&x, None);
        let (sh_wide, ch_wide) = (sh_wide.unwrap().value(), ch_wide.unwrap().value());
        // sinh(π·2^e) = 2^(π·2^e/ln 2 − 1): the leading bit is in the right place
        let lead = (sh_wide.repr().exponent() + sh_wide.repr().digits() as isize) as f64;
        let want = core::f64::consts::PI * 2f64.powi(e as i32) / core::f64::consts::LN_2;
        assert!((lead - want).abs() <= want * 1e-15 + 2.0, "2^{e}: {lead} vs {want}");
        for p in [1usize, 5, 20, 50] {
            let ctx = Context::<mode::Zero>::new(p);
            let sh = ctx.sinh_pi(&x, None).unwrap().value();
            let ch = ctx.cosh_pi(&x, None).unwrap().value();
            assert_eq!(sh, sh_wide.clone().with_precision(p).value(), "sinh_pi(2^{e}) at {p}");
            assert_eq!(ch, ch_wide.clone().with_precision(p).value(), "cosh_pi(2^{e}) at {p}");
            let (sh2, ch2) = ctx.sinh_cosh_pi(&x, None);
            assert_eq!((sh2.unwrap().value(), ch2.unwrap().value()), (sh.clone(), ch));
            let neg = ctx.sinh_pi(&-x.clone(), None).unwrap().value();
            assert_eq!(neg, -sh);
        }
    }
    // past the exponent range, however far: an overflow, not an attempt to reduce the argument
    for e in [62isize, 70, 100_000, 1isize << 30, isize::MAX - 10] {
        let x = Repr::<2>::new(IBig::from(1), e);
        let neg = -x.clone();
        for p in [1usize, 53] {
            let ctx = Context::<mode::Zero>::new(p);
            let pos_overflow = Err(FpError::Overflow(Sign::Positive));
            let neg_overflow = Err(FpError::Overflow(Sign::Negative));
            assert_eq!(ctx.sinh_pi(&x, None), pos_overflow, "sinh_pi(2^{e})");
            assert_eq!(ctx.sinh_pi(&neg, None), neg_overflow);
            assert_eq!(ctx.cosh_pi(&neg, None), pos_overflow);
            assert_eq!(ctx.sinh_cosh_pi(&neg, None), (neg_overflow.clone(), pos_overflow.clone()));
            if e >= 100 {
                // sinh/cosh themselves overflow from 2^63·ln 2 on
                assert_eq!(ctx.sinh(&neg, None), neg_overflow);
                assert_eq!(ctx.cosh(&x, None), pos_overflow);
                assert_eq!(ctx.sinh_cosh(&x, None), (pos_overflow.clone(), pos_overflow));
            }
        }
    }
}

/// `asinh` / `acosh` of a huge argument are `ln(2|x|)` to within `1/(2x²)`. The textbook
/// compositions used to be formed regardless — `x² + 1` and `1 + (x + …)` aligned a unit
/// against the argument digit for digit, and ran out of memory for huge arguments.
#[test]
fn test_asinh_acosh_huge_argument() {
    type F = FBig<mode::HalfEven, 2>;
    for e in [
        1isize << 20,
        1isize << 30,
        isize::MAX / 2 - 100,
        isize::MAX - 100,
    ] {
        for p in [5usize, 20, 50, 100, 500] {
            for sig in [1, 5] {
                let x = F::from_parts(IBig::from(sig), e).with_precision(p).value();
                let ln_2x = F::from_parts(IBig::from(2 * sig), e)
                    .with_precision(p)
                    .value()
                    .ln();
                assert_eq!(x.asinh(), ln_2x, "asinh({sig}·2^{e}) at {p} bits");
                assert_eq!(x.acosh(), ln_2x, "acosh({sig}·2^{e}) at {p} bits");
                assert_eq!((-x).asinh(), -ln_2x, "asinh(-{sig}·2^{e}) at {p} bits");
            }
        }
    }
    // Around the magnitude where the asymptotic form takes over (x² past the working
    // precision), every mode agrees with the same call at a precision wide enough to stay on
    // the general composition, rounded once more.
    fn check<R: dashu_float::round::ErrorBounds>(sig: i32, e: isize, p: usize) {
        let x = Repr::<2>::new(IBig::from(sig), e);
        let wide = Context::<mode::HalfEven>::new(p + 2 * e as usize + 200);
        let narrow = Context::<R>::new(p);
        let reround = |v: FBig<mode::HalfEven, 2>| {
            FBig::<R, 2>::from_repr(v.into_repr(), Context::new(0))
                .with_precision(p)
                .value()
        };
        let asinh = narrow.asinh(&x, None).unwrap().value();
        assert_eq!(asinh, reround(wide.asinh(&x, None).unwrap().value()), "asinh {sig}·2^{e} @{p}");
        let neg = narrow.asinh(&-x.clone(), None).unwrap().value();
        assert_eq!(neg, reround(wide.asinh(&-x.clone(), None).unwrap().value()));
        if sig > 0 {
            let acosh = narrow.acosh(&x, None).unwrap().value();
            assert_eq!(
                acosh,
                reround(wide.acosh(&x, None).unwrap().value()),
                "acosh {sig}·2^{e} @{p}"
            );
        }
    }
    for p in [20usize, 50, 100, 500] {
        for e in [p / 2, p / 2 + 20, p / 2 + 40, p, 2 * p] {
            for sig in [1, 3, 7] {
                check::<mode::HalfEven>(sig, e as isize, p);
                check::<mode::Down>(sig, e as isize, p);
                check::<mode::Up>(sig, e as isize, p);
                check::<mode::Zero>(sig, e as isize, p);
            }
        }
    }
}

#[test]
fn test_infinities() {
    let ctx = Context::<mode::HalfEven>::new(30);
    let one = dbig!(1);

    // sinh(±inf) = ±inf
    let r = ctx
        .sinh::<10>(&Repr::<10>::infinity(), None)
        .unwrap()
        .value();
    assert!(r.repr().is_infinite() && r.repr().sign() == Sign::Positive);
    let r = ctx
        .sinh::<10>(&Repr::<10>::neg_infinity(), None)
        .unwrap()
        .value();
    assert!(r.repr().is_infinite() && r.repr().sign() == Sign::Negative);

    // cosh(±inf) = +inf
    let r = ctx
        .cosh::<10>(&Repr::<10>::neg_infinity(), None)
        .unwrap()
        .value();
    assert!(r.repr().is_infinite() && r.repr().sign() == Sign::Positive);

    // tanh(±inf) = ±1 (finite values, not infinities)
    assert!(!ctx
        .tanh::<10>(&Repr::<10>::infinity(), None)
        .unwrap()
        .value()
        .repr()
        .is_infinite());
    assert_eq!(
        ctx.tanh::<10>(&Repr::<10>::infinity(), None)
            .unwrap()
            .value(),
        one.clone()
    );
    assert_eq!(
        ctx.tanh::<10>(&Repr::<10>::neg_infinity(), None)
            .unwrap()
            .value(),
        -one
    );

    // asinh(±inf) = ±inf
    let r = ctx
        .asinh::<10>(&Repr::<10>::neg_infinity(), None)
        .unwrap()
        .value();
    assert!(r.repr().is_infinite() && r.repr().sign() == Sign::Negative);

    // acosh(+inf) = +inf
    let r = ctx
        .acosh::<10>(&Repr::<10>::infinity(), None)
        .unwrap()
        .value();
    assert!(r.repr().is_infinite() && r.repr().sign() == Sign::Positive);
}

#[test]
fn test_pythagorean_identity() {
    let x = dbig!(1.234).with_precision(30).value();
    let s = x.sinh();
    let c = x.cosh();
    let resid = (&c * &c - &s * &s - DBig::ONE).abs();
    assert!(resid < dbig!(1e-27), "cosh²-sinh²-1 = {resid}");
}

#[test]
fn test_round_trips() {
    let x = dbig!(1.5).with_precision(30).value();
    let tol = dbig!(1e-27);
    assert!((x.sinh().asinh() - &x).abs() < tol);
    assert!((x.cosh().acosh() - &x).abs() < tol);
    assert!((x.tanh().atanh() - &x).abs() < tol);
}

#[test]
fn test_acosh_one_is_zero() {
    let ctx = Context::<mode::HalfEven>::new(30);
    let r = ctx.acosh::<10>(&Repr::<10>::one(), None).unwrap().value();
    assert!(r.repr().is_pos_zero());
}

/// `acosh` just above 1 under a context narrower than the argument: `x − 1` is all rounding
/// error at the first working precision, which used to trip a debug assertion in the ball
/// square root (`1 + 5/4096` at 1 bit, `1 + 11e-43` at 11 digits).
#[test]
fn test_acosh_just_above_one_wide_argument() {
    let x = Repr::<2>::new(IBig::from(4101), -12); // 1 + 5/4096, acosh ≈ 0.0494
    let r = Context::<mode::HalfEven>::new(1)
        .acosh(&x, None)
        .unwrap()
        .value();
    assert_eq!(r.repr(), &Repr::<2>::new(IBig::ONE, -4));
    let r = Context::<mode::HalfEven>::new(2)
        .acosh(&x, None)
        .unwrap()
        .value();
    assert_eq!(r.repr(), &Repr::<2>::new(IBig::from(3), -6));

    // 1 + 11e-43: acosh(1 + δ) = √(2δ)·(1 − δ/12 + …) = √22·1e-21.5
    let sig: IBig = "10000000000000000000000000000000000000000011"
        .parse()
        .unwrap();
    let x = Repr::<10>::new(sig, -43);
    let r11 = Context::<mode::HalfEven>::new(11)
        .acosh(&x, None)
        .unwrap()
        .value();
    let r12 = Context::<mode::HalfEven>::new(12)
        .acosh(&x, None)
        .unwrap()
        .value();
    assert_eq!(r12.repr(), &Repr::<10>::new(IBig::from(148323969742u64), -32));
    assert_eq!(r11.repr(), &Repr::<10>::new(IBig::from(14832396974u64), -31));

    // a small sweep against a precision that holds the argument exactly, rounded once more
    for p in [20usize, 50, 100] {
        for k in [p + 10, 2 * p + 1, 3 * p - 1] {
            for m in [1u8, 3, 5, 7] {
                let x = Repr::<2>::new((IBig::ONE << k) + IBig::from(m), -(k as isize));
                let narrow = Context::<mode::HalfEven>::new(p)
                    .acosh(&x, None)
                    .unwrap()
                    .value();
                let wide = Context::<mode::HalfEven>::new(p + k + 80)
                    .acosh(&x, None)
                    .unwrap()
                    .value();
                assert_eq!(narrow, wide.with_precision(p).value(), "p={p} k={k} m={m}");
            }
        }
    }
}

#[test]
fn test_atanh_one_is_infinity() {
    let ctx = Context::<mode::HalfEven>::new(30);
    let r = ctx.atanh::<10>(&Repr::<10>::one(), None).unwrap().value();
    assert!(r.repr().is_infinite() && r.repr().sign() == Sign::Positive);
    let r = ctx
        .atanh::<10>(&dbig!(-1).into_repr(), None)
        .unwrap()
        .value();
    assert!(r.repr().is_infinite() && r.repr().sign() == Sign::Negative);

    // the pole is an exact row: it needs no precision to round to, so the unlimited-precision
    // constants reach it too (they used to panic with "precision cannot be 0")
    type F = FBig<mode::HalfEven, 2>;
    assert_eq!(F::ONE.precision(), 0);
    assert_eq!(F::ONE.atanh(), F::INFINITY);
    assert_eq!(F::NEG_ONE.atanh(), F::NEG_INFINITY);
    assert_eq!(DBig::ONE.atanh(), DBig::INFINITY);
    assert_eq!(DBig::NEG_ONE.atanh(), DBig::NEG_INFINITY);
}

/// Anything but the exact rows still needs a precision.
#[test]
#[should_panic(expected = "precision cannot be 0")]
fn test_atanh_unlimited_precision_inexact_panics() {
    let half = FBig::<mode::HalfEven, 2>::from_parts(1.into(), -1)
        .with_precision(0)
        .value();
    let _ = half.atanh();
}

#[test]
#[should_panic]
fn test_acosh_out_of_domain_panics() {
    let _ = dbig!(0.5).acosh();
}

#[test]
#[should_panic]
fn test_atanh_out_of_domain_panics() {
    let _ = dbig!(2).atanh();
}

// ---- regressions moved from float/src/math/hyper.rs ----

fn acosh_near_tie_arg() -> FBig<mode::HalfEven, 10> {
    use core::str::FromStr;
    FBig::<mode::HalfEven, 10>::from_str(
        "1.000008608520579272799119633794615751764072075741189452445358800365413956109281413683821004335915587724859246904",
    )
    .unwrap()
}

/// The expected tanh saturation endpoint: `±1` when the mode stays, otherwise the largest
/// p-bit significand just inside it (`±(2^p − 1) × 2^{−p}`).
fn tanh_endpoint_repr(sign: Sign, p: usize, stays: bool) -> Repr<2> {
    if stays {
        if sign == Sign::Positive {
            Repr::<2>::one()
        } else {
            Repr::<2>::neg_one()
        }
    } else {
        let next_mag = (ubig!(1) << p) - ubig!(1);
        Repr::new(IBig::from_parts(sign, next_mag), -(p as isize))
    }
}

// `sinh`/`cosh` go through `unwrap_fp`, so a huge-|x| overflow saturates to the directed
// endpoint: outward (Up) → ±∞ (cosh) / sign·∞ (sinh), inward (Zero) → the largest finite.
#[test]
fn test_sinh_cosh_directed_overflow() {
    let p = 53;
    let max_sig = (IBig::ONE << p) - IBig::ONE;
    let huge = FBig::<mode::HalfEven, 2>::from_parts(IBig::ONE << 63, 0)
        .with_precision(p)
        .value();

    let sinh_up = huge.clone().with_rounding::<mode::Up>().sinh();
    let sinh_zero = huge.clone().with_rounding::<mode::Zero>().sinh();
    assert!(
        sinh_up.repr().is_infinite() && sinh_up.repr().sign() == Sign::Positive,
        "sinh Up -> +∞"
    );
    assert_eq!(sinh_zero.repr().significand(), &max_sig, "sinh Zero -> largest finite");
    assert_eq!(sinh_zero.repr().exponent(), isize::MAX);

    let cosh_up = huge.clone().with_rounding::<mode::Up>().cosh();
    let cosh_zero = huge.clone().with_rounding::<mode::Zero>().cosh();
    assert!(
        cosh_up.repr().is_infinite() && cosh_up.repr().sign() == Sign::Positive,
        "cosh Up -> +∞"
    );
    assert_eq!(cosh_zero.repr().significand(), &max_sig, "cosh Zero -> largest finite");
    assert_eq!(cosh_zero.repr().exponent(), isize::MAX);

    // Negative huge: this is the case the closure's sign remap exists for — `exp_m1(−x)`
    // overflows carrying a positive sign that sinh must flip to negative (and cosh must leave
    // positive). Under `Up`, a negative overflow rounds inward (largest finite negative) while a
    // positive overflow reaches +∞.
    let neg_max_sig = -max_sig.clone();
    let sinh_neg_up = (-huge.clone()).with_rounding::<mode::Up>().sinh();
    assert_eq!(sinh_neg_up.repr().sign(), Sign::Negative, "sinh(−huge) sign");
    assert_eq!(
        sinh_neg_up.repr().significand(),
        &neg_max_sig,
        "sinh(−huge) Up -> largest finite"
    );
    assert_eq!(sinh_neg_up.repr().exponent(), isize::MAX);
    let cosh_neg_up = (-huge.clone()).with_rounding::<mode::Up>().cosh();
    assert!(
        cosh_neg_up.repr().is_infinite() && cosh_neg_up.repr().sign() == Sign::Positive,
        "cosh(−huge) Up -> +∞"
    );

    // sinh_cosh(−huge) = (largest finite negative, +∞) under Up — per-slot sign remap.
    let (sh, ch) = (-huge.clone()).with_rounding::<mode::Up>().sinh_cosh();
    assert_eq!(sh.repr().sign(), Sign::Negative, "sinh_cosh[0](−huge) sign");
    assert_eq!(
        sh.repr().significand(),
        &neg_max_sig,
        "sinh_cosh[0](−huge) Up -> largest finite"
    );
    assert!(
        ch.repr().is_infinite() && ch.repr().sign() == Sign::Positive,
        "sinh_cosh[1](−huge) -> +∞"
    );
}

#[test]
fn acosh_rounds_up_above_decimal_tie() {
    use core::str::FromStr;
    let x = acosh_near_tie_arg();
    let y = Context::<mode::HalfEven>::new(50)
        .acosh(x.repr(), None)
        .unwrap()
        .value();
    assert_eq!(
        y,
        FBig::<mode::HalfEven, 10>::from_str(
            "0.0041493392794990204344718343065778753953054547309876"
        )
        .unwrap()
    );
}

/// The two exponentials of `sinh(1e14)` sit ~10¹⁵ digits apart: the ball compositions must
/// drop the negligible one instead of trying to align that gap (an out-of-memory panic
/// before the guarded add existed), and the plain `sinh`/`cosh` must survive the same
/// argument through the core sticky-collapse in the aligned sum.
// The ~10¹⁴-scale argument needs the 64-bit `isize` exponent range; on 32-bit targets the
// overflow guard fires first (its range is ~4000× smaller), so the test is 64-bit-only.
#[cfg(target_pointer_width = "64")]
#[test]
fn test_sinh_huge_argument_no_oom() {
    let x = dbig!(189870321059487.19);
    let ctx = Context::<mode::HalfEven>::new(20);
    let v = ctx.sinh::<10>(x.repr(), None).unwrap().value();
    assert_eq!(v.repr().sign(), Sign::Positive);
    let v = ctx.sinh_pi::<10>(x.repr(), None).unwrap().value();
    assert_eq!(v.repr().sign(), Sign::Positive);
    let v = ctx.cosh::<10>(x.repr(), None).unwrap().value();
    assert_eq!(v.repr().sign(), Sign::Positive);
    let v = ctx.cosh_pi::<10>(x.repr(), None).unwrap().value();
    assert_eq!(v.repr().sign(), Sign::Positive);
    let (s, c) = ctx.sinh_cosh_pi::<10>(x.repr(), None);
    assert_eq!(s.unwrap().value().repr().sign(), Sign::Positive);
    assert_eq!(c.unwrap().value().repr().sign(), Sign::Positive);
    // odd: the negative side flips sinh's sign only
    let neg = -x;
    assert_eq!(
        ctx.sinh_pi::<10>(neg.repr(), None)
            .unwrap()
            .value()
            .repr()
            .sign(),
        Sign::Negative
    );
    assert_eq!(
        ctx.cosh_pi::<10>(neg.repr(), None)
            .unwrap()
            .value()
            .repr()
            .sign(),
        Sign::Positive
    );
}

/// Fixed near-tie anchors for `acosh`/`asinh` under directed and nearest rounding at p = 50
/// (replacing the former p+60 oracle re-rounding). The inputs have more digits than the working
/// precision, so the input's own rounding must be part of the certified radius.
#[test]
fn acosh_asinh_directed_fixed_anchor_near_tie() {
    let x = acosh_near_tie_arg();
    let asinh_arg = FBig::<mode::HalfEven, 10>::from_str(
        "0.0041493392794990204344718343065778753953054547309875500000000000000000000000000000000000000000000000000000001179",
    )
    .unwrap();
    let acosh_even = Repr::<10>::new(
        IBig::from_str_radix("41493392794990204344718343065778753953054547309876", 10).unwrap(),
        -52,
    );
    let acosh_down = Repr::<10>::new(
        IBig::from_str_radix("41493392794990204344718343065778753953054547309875", 10).unwrap(),
        -52,
    );
    let asinh_even = Repr::<10>::new(
        IBig::from_str_radix("41493273730508242362801878820637517268344153694599", 10).unwrap(),
        -52,
    );
    let asinh_down = Repr::<10>::new(
        IBig::from_str_radix("41493273730508242362801878820637517268344153694598", 10).unwrap(),
        -52,
    );
    macro_rules! check {
        ($mode:ty, $want_acosh:expr, $want_asinh:expr) => {{
            let got_acosh = Context::<$mode>::new(50)
                .acosh::<10>(x.repr(), None)
                .unwrap()
                .value();
            assert_eq!(got_acosh.repr(), &$want_acosh, "{} acosh p=50", stringify!($mode));
            let got_asinh = Context::<$mode>::new(50)
                .asinh::<10>(asinh_arg.repr(), None)
                .unwrap()
                .value();
            assert_eq!(got_asinh.repr(), &$want_asinh, "{} asinh p=50", stringify!($mode));
        }};
    }
    check!(mode::Down, acosh_down, asinh_down);
    check!(mode::Zero, acosh_down, asinh_down);
    check!(mode::Up, acosh_even, asinh_even);
    check!(mode::HalfEven, acosh_even, asinh_even);
}

/// Fixed `sinh_pi`/`cosh_pi` anchors at the `|pi x| = 1` series/exp boundary (x = 0.5): an early
/// version carried the exp_m1 form's `+1` into the true-exp composition, returning cosh_pi(0.5)
/// = 3.509... instead of 2.509...
#[test]
fn test_sinh_cosh_pi_fixed_anchor() {
    let x = dbig!(0.5);
    let cases: [(usize, &str, &str, isize); 2] = [
        (20, "23012989023072948735", "25091784786580567820", -19),
        (
            50,
            "23012989023072948734630400234344271781781465165164",
            "25091784786580567820099956432694059482120243581482",
            -49,
        ),
    ];
    for (p, s_sig, c_sig, exp) in cases {
        let want_s = Repr::<10>::new(IBig::from_str_radix(s_sig, 10).unwrap(), exp);
        let want_c = Repr::<10>::new(IBig::from_str_radix(c_sig, 10).unwrap(), exp);
        let ctx = Context::<mode::HalfEven>::new(p);
        let s = ctx.sinh_pi::<10>(x.repr(), None).unwrap().value();
        let c = ctx.cosh_pi::<10>(x.repr(), None).unwrap().value();
        assert_eq!(s.repr(), &want_s, "sinh_pi(0.5) at p={p}");
        assert_eq!(c.repr(), &want_c, "cosh_pi(0.5) at p={p}");
        let (ps, pc) = ctx.sinh_cosh_pi::<10>(x.repr(), None);
        assert_eq!(ps.unwrap().value().repr(), &want_s);
        assert_eq!(pc.unwrap().value().repr(), &want_c);
    }
    // Down at p = 50 steps one ulp below the exact nearest result for cosh_pi(0.5)
    let want_c_down = Repr::<10>::new(
        IBig::from_str_radix("25091784786580567820099956432694059482120243581481", 10).unwrap(),
        -49,
    );
    let got = Context::<mode::Down>::new(50)
        .cosh_pi::<10>(x.repr(), None)
        .unwrap()
        .value();
    assert_eq!(got.repr(), &want_c_down);
}

/// Fixed expected endpoints for `atanh(1 - 10^-n)` / `acosh(1 + 10^-n)` at the four required
/// precisions: an argument that merely rounds onto ±1 is not the endpoint.
#[test]
fn test_hyperbolic_endpoints_compare_exactly() {
    // (p, n, atanh_sig, atanh_exp, acosh_sig, acosh_exp)
    let cases: [(usize, usize, &str, isize, &str, isize); 4] = [
        (
            20,
            35,
            "40641812717675772125",
            -18,
            "44721359549995793928",
            -37,
        ),
        (
            50,
            80,
            "92449977310041800015428274248103656588081809612331",
            -48,
            "14142135623730950488016887242096980785696718753769",
            -89,
        ),
        (
            100,
            155,
            "1787969182973185131661029537987673143731231154359100332696432523297335740609796645760927150579420775",
            -97,
            "4472135954999579392818347337462552470881236719223051448541794490821041851275609798828828816757564550",
            -177,
        ),
        (
            500,
            755,
            "86957244619553221837150039020407657665345356202454192607964162262000535696418540864689187658482156696786383921647334420197893862318663861592003981721060762576076283492831107773612961381621497828120410992919211234304500898690833525439354403982458260154135054331129934957863588721094733567590406855986654611229373754019725679826305520253872639670630183281238919108166410492289433530101586963822872111854093175113257911266321707166053142736220299767974428450118575620619975109948568832590357863285827520",
            -497,
            "44721359549995793928183473374625524708812367192230514485417944908210418512756097988288288167575645499390163523015475670085065354488941477271727202430669054177335563463837583316225532906452797131610715227008350675700068467848281288841728650781945051852544577525990348048813632235518178189969847427814594577969641772830853797881982633871540394973577688501795082659123663538429999548496030608682300719153366650249976303562788160011248417104870844711122126126856404681866639658679194927045424026834992284",
            -877,
        ),
    ];
    for (p, n, at_sig, at_exp, ac_sig, ac_exp) in cases {
        let below = DBig::from_str(&format!("0.{}", "9".repeat(n))).unwrap(); // 1 - 10^-n
        let above = DBig::from_str(&format!("1.{}1", "0".repeat(n - 1))).unwrap(); // 1 + 10^-n
        let ctx = Context::<mode::HalfEven>::new(p);
        let want_at = Repr::<10>::new(IBig::from_str_radix(at_sig, 10).unwrap(), at_exp);
        let a = ctx.atanh::<10>(below.repr(), None).unwrap().value();
        assert!(a.repr().is_finite(), "atanh(1 - 10^-{n}) at p={p} is finite, not -inf");
        assert_eq!(a.repr(), &want_at, "atanh(1 - 10^-{n}) at p={p}");

        let want_ac = Repr::<10>::new(IBig::from_str_radix(ac_sig, 10).unwrap(), ac_exp);
        let c = ctx.acosh::<10>(above.repr(), None).unwrap().value();
        assert!(
            !c.repr().significand().is_zero(),
            "acosh(1 + 10^-{n}) at p={p} is not an exact 0"
        );
        assert_eq!(c.repr(), &want_ac, "acosh(1 + 10^-{n}) at p={p}");

        // the exact endpoints keep their exact results
        let one = Repr::<10>::one();
        assert!(ctx
            .atanh::<10>(&one, None)
            .unwrap()
            .value()
            .repr()
            .is_infinite());
        assert!(ctx
            .atanh::<10>(&(-Repr::<10>::one()), None)
            .unwrap()
            .value()
            .repr()
            .is_infinite());
        assert!(ctx
            .acosh::<10>(&one, None)
            .unwrap()
            .value()
            .repr()
            .significand()
            .is_zero());
    }
}

// tanh saturates at ±1 for large |x|; this pins the mode-aware endpoint at the reported
// reproducer magnitude for all four required precisions, both signs, and every rounding mode.
#[test]
fn test_tanh_large_argument_saturation() {
    let mags = [ubig!(1755648)];
    for &p in &[20usize, 50, 100, 500] {
        for mag in &mags {
            for &sign in &[Sign::Positive, Sign::Negative] {
                let x = Repr::<2>::new(IBig::from_parts(sign, mag.clone()), 0);
                macro_rules! check {
                    ($mode:ty, $stays:expr) => {{
                        use dashu_float::round::Rounding;
                        let r = Context::<$mode>::new(p)
                            .tanh::<2>(&x, None)
                            .unwrap_or_else(|e| panic!("tanh failed: {e:?}"));
                        let name = stringify!($mode);
                        let want = tanh_endpoint_repr(sign, p, $stays);
                        let got_adj = match &r {
                            dashu_base::Approximation::Inexact(_, adj) => *adj,
                            _ => panic!("{name} tanh(±{mag}) p={p} must be inexact"),
                        };
                        let got = r.value();
                        assert_eq!(got.repr(), &want, "{name} tanh(±{mag}) p={p}");
                        // the flag is the adjustment to the truncated all-nines significand
                        let expected_adj = if !$stays {
                            Rounding::NoOp
                        } else if sign == Sign::Positive {
                            Rounding::AddOne
                        } else {
                            Rounding::SubOne
                        };
                        assert_eq!(got_adj, expected_adj, "{name} flag tanh(±{mag}) p={p}");
                        assert_eq!(got.precision(), p, "{name} endpoint lost the input precision");
                    }};
                }
                check!(mode::HalfEven, true);
                check!(mode::HalfAway, true);
                check!(mode::Away, true);
                check!(mode::Up, sign == Sign::Positive);
                check!(mode::Down, sign == Sign::Negative);
                check!(mode::Zero, false);
            }
        }
    }
}

// Below the saturation threshold the value goes through the normal Ziv path — fixed anchors
// for inputs just below the threshold at p=20 (mag 7) and p=50 (mag 17), including the exact
// Down/Up neighbors rather than only a bracket.
#[test]
fn test_tanh_below_threshold_fixed_anchor() {
    struct Case {
        mag: i64,
        p: usize,
        sig: &'static str,
        exp: isize,
        down_sig: &'static str,
        down_exp: isize,
        up_sig: &'static str,
        up_exp: isize,
    }
    let cases = [
        Case {
            mag: 7,
            p: 20,
            sig: "1048574",
            exp: -20,
            down_sig: "524287",
            down_exp: -19,
            up_sig: "1048575",
            up_exp: -20,
        },
        Case {
            mag: 17,
            p: 50,
            sig: "1125899906842620",
            exp: -50,
            down_sig: "281474976710655",
            down_exp: -48,
            up_sig: "1125899906842621",
            up_exp: -50,
        },
    ];
    for Case {
        mag,
        p,
        sig,
        exp,
        down_sig,
        down_exp,
        up_sig,
        up_exp,
    } in cases
    {
        let x = Repr::<2>::new(IBig::from(mag), 0);
        let neg_x = Repr::<2>::new(IBig::from(-mag), 0);
        let want = Repr::<2>::new(IBig::from_str_radix(sig, 10).unwrap(), exp);
        let want_neg = Repr::<2>::new(-IBig::from_str_radix(sig, 10).unwrap(), exp);
        let want_down = Repr::<2>::new(IBig::from_str_radix(down_sig, 10).unwrap(), down_exp);
        let want_up = Repr::<2>::new(IBig::from_str_radix(up_sig, 10).unwrap(), up_exp);
        let want_neg_down = Repr::<2>::new(-IBig::from_str_radix(up_sig, 10).unwrap(), up_exp);
        let want_neg_up = Repr::<2>::new(-IBig::from_str_radix(down_sig, 10).unwrap(), down_exp);
        let got = Context::<mode::HalfEven>::new(p)
            .tanh::<2>(&x, None)
            .unwrap()
            .value();
        let got_neg = Context::<mode::HalfEven>::new(p)
            .tanh::<2>(&neg_x, None)
            .unwrap()
            .value();
        assert_eq!(got.repr(), &want, "tanh({mag}) p={p}");
        assert_eq!(got_neg.repr(), &want_neg, "tanh(-{mag}) p={p}");
        let down = Context::<mode::Down>::new(p)
            .tanh::<2>(&x, None)
            .unwrap()
            .value();
        let up = Context::<mode::Up>::new(p)
            .tanh::<2>(&x, None)
            .unwrap()
            .value();
        assert_eq!(down.repr(), &want_down, "Down tanh({mag}) p={p}");
        assert_eq!(up.repr(), &want_up, "Up tanh({mag}) p={p}");
        let neg_down = Context::<mode::Down>::new(p)
            .tanh::<2>(&neg_x, None)
            .unwrap()
            .value();
        let neg_up = Context::<mode::Up>::new(p)
            .tanh::<2>(&neg_x, None)
            .unwrap()
            .value();
        assert_eq!(neg_down.repr(), &want_neg_down, "Down tanh(-{mag}) p={p}");
        assert_eq!(neg_up.repr(), &want_neg_up, "Up tanh(-{mag}) p={p}");
    }
}

/// Fixed directed anchors for the generic hyperbolic path at p = 34 (verified against mpmath).
/// The inputs cover a near-1 positive, a large positive and a negative unit interval value.
#[test]
fn hyperbolic_directed_fixed_anchors() {
    const ARGS: [&str; 3] = [
        "1.000008608520579272799119633794615751764072075741189452445358800365413956109281413683821004335915587724859246904",
        "12.345678901234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890123456",
        "-0.8608520579272799119633794615751764072075741189452445358800365413956109281413683821004335915587724859246904",
    ];
    struct Case {
        arg: usize,
        op: &'static str,
        mode: &'static str,
        sig: &'static str,
        exp: isize,
    }
    let cases = [
        Case {
            arg: 0,
            op: "sinh",
            mode: "Down",
            sig: "1175214477328747003308586537112082",
            exp: -33,
        },
        Case {
            arg: 0,
            op: "cosh",
            mode: "Down",
            sig: "1543090751616080422234918540823414",
            exp: -33,
        },
        Case {
            arg: 0,
            op: "tanh",
            mode: "Down",
            sig: "7615977712898245002825362262483731",
            exp: -34,
        },
        Case {
            arg: 0,
            op: "asinh",
            mode: "Down",
            sig: "8813796741497203072273906933518539",
            exp: -34,
        },
        Case {
            arg: 0,
            op: "acosh",
            mode: "Down",
            sig: "4149339279499020434471834306577875",
            exp: -36,
        },
        Case {
            arg: 0,
            op: "sinh",
            mode: "Up",
            sig: "1175214477328747003308586537112083",
            exp: -33,
        },
        Case {
            arg: 0,
            op: "cosh",
            mode: "Up",
            sig: "1543090751616080422234918540823415",
            exp: -33,
        },
        Case {
            arg: 0,
            op: "tanh",
            mode: "Up",
            sig: "7615977712898245002825362262483732",
            exp: -34,
        },
        Case {
            arg: 0,
            op: "asinh",
            mode: "Up",
            sig: "881379674149720307227390693351854",
            exp: -33,
        },
        Case {
            arg: 0,
            op: "acosh",
            mode: "Up",
            sig: "4149339279499020434471834306577876",
            exp: -36,
        },
        Case {
            arg: 1,
            op: "sinh",
            mode: "Down",
            sig: "1149820974243200210872139659227625",
            exp: -28,
        },
        Case {
            arg: 1,
            op: "cosh",
            mode: "Down",
            sig: "1149820974286685241254338060061108",
            exp: -28,
        },
        Case {
            arg: 1,
            op: "tanh",
            mode: "Down",
            sig: "9999999999621810426539007767980332",
            exp: -34,
        },
        Case {
            arg: 1,
            op: "asinh",
            mode: "Down",
            sig: "3208089524915763553558739761591485",
            exp: -33,
        },
        Case {
            arg: 1,
            op: "acosh",
            mode: "Down",
            sig: "320480899543637117983984388455295",
            exp: -32,
        },
        Case {
            arg: 1,
            op: "sinh",
            mode: "Up",
            sig: "1149820974243200210872139659227626",
            exp: -28,
        },
        Case {
            arg: 1,
            op: "cosh",
            mode: "Up",
            sig: "1149820974286685241254338060061109",
            exp: -28,
        },
        Case {
            arg: 1,
            op: "tanh",
            mode: "Up",
            sig: "9999999999621810426539007767980333",
            exp: -34,
        },
        Case {
            arg: 1,
            op: "asinh",
            mode: "Up",
            sig: "3208089524915763553558739761591486",
            exp: -33,
        },
        Case {
            arg: 1,
            op: "acosh",
            mode: "Up",
            sig: "3204808995436371179839843884552951",
            exp: -33,
        },
        Case {
            arg: 2,
            op: "sinh",
            mode: "Down",
            sig: "-9711867121533771991631688725397121",
            exp: -34,
        },
        Case {
            arg: 2,
            op: "cosh",
            mode: "Down",
            sig: "1393988389429154011533680592677041",
            exp: -33,
        },
        Case {
            arg: 2,
            op: "tanh",
            mode: "Down",
            sig: "-6966964140577121681098676317178184",
            exp: -34,
        },
        Case {
            arg: 2,
            op: "asinh",
            mode: "Down",
            sig: "-7794839278225581461252951561600329",
            exp: -34,
        },
        Case {
            arg: 2,
            op: "atanh",
            mode: "Down",
            sig: "-1296626029441668297041196065948114",
            exp: -33,
        },
        Case {
            arg: 2,
            op: "sinh",
            mode: "Up",
            sig: "-971186712153377199163168872539712",
            exp: -33,
        },
        Case {
            arg: 2,
            op: "cosh",
            mode: "Up",
            sig: "1393988389429154011533680592677042",
            exp: -33,
        },
        Case {
            arg: 2,
            op: "tanh",
            mode: "Up",
            sig: "-6966964140577121681098676317178183",
            exp: -34,
        },
        Case {
            arg: 2,
            op: "asinh",
            mode: "Up",
            sig: "-7794839278225581461252951561600328",
            exp: -34,
        },
        Case {
            arg: 2,
            op: "atanh",
            mode: "Up",
            sig: "-1296626029441668297041196065948113",
            exp: -33,
        },
    ];
    for &Case {
        arg,
        op,
        mode,
        sig,
        exp,
    } in &cases
    {
        let x = FBig::<mode::HalfEven, 10>::from_str(ARGS[arg]).unwrap();
        let want = Repr::<10>::new(IBig::from_str_radix(sig, 10).unwrap(), exp);
        macro_rules! eval {
            ($m:ty) => {{
                let ctx = Context::<$m>::new(34);
                match op {
                    "sinh" => ctx.sinh::<10>(x.repr(), None),
                    "cosh" => ctx.cosh::<10>(x.repr(), None),
                    "tanh" => ctx.tanh::<10>(x.repr(), None),
                    "asinh" => ctx.asinh::<10>(x.repr(), None),
                    "acosh" => ctx.acosh::<10>(x.repr(), None),
                    "atanh" => ctx.atanh::<10>(x.repr(), None),
                    _ => panic!("unknown op {op}"),
                }
                .unwrap()
                .value()
                .repr()
                    == &want
            }};
        }
        let ok = match mode {
            "Down" => eval!(mode::Down),
            "Up" => eval!(mode::Up),
            _ => panic!("unknown mode {mode}"),
        };
        assert!(ok, "{op} {mode} arg{arg} p=34");
    }
}

/// `sinh(π·x)` is `π·x` for a tiny `x`: near the bottom of the exponent range it is the
/// significand of π at the exponent of the argument, or an underflow once that leaves the
/// range. `sinh_pi(2^(isize::MIN + 10))` at 53 bits used to be `Err(Overflow)` — `+inf`
/// through `FBig::sinh_pi` — because the underflow of the product `π·x`, formed at the
/// working precision, was reported as the overflow of the exponentials.
#[test]
fn test_sinh_pi_at_bottom_of_exponent_range() {
    use dashu_base::Approximation::Inexact;
    use dashu_float::round::Rounding::NoOp;
    use dashu_float::FpError;
    type F = FBig<mode::HalfEven, 2>;
    let ctx = Context::<mode::HalfEven>::new(53);
    for sign in [1, -1] {
        let x = Repr::<2>::new(IBig::from(sign), isize::MIN + 10);
        let under = Err(FpError::Underflow(x.sign()));
        assert_eq!(ctx.sinh_pi(&x, None), under);
        assert_eq!(ctx.sinh(&x, None), under);
        let (s, c) = ctx.sinh_cosh_pi(&x, None);
        assert_eq!(s, under);
        assert_eq!(c, Ok(Inexact(F::ONE, NoOp)));
        let f = F::from_repr(x, ctx);
        assert!(!f.sinh_pi().repr().is_infinite());
        assert!(f.sinh_pi().repr().significand().is_zero());
        assert!(!f.sinh_cosh_pi().0.repr().is_infinite());
    }

    // representable results: the digits of ±π·m, at every precision and mode
    fn check<R: dashu_float::round::ErrorBounds>(p: usize) {
        let ctx = Context::<R>::new(p);
        for e in [
            isize::MIN + p as isize + 10,
            isize::MIN + 3000,
            isize::MIN / 2,
            isize::MIN / 4 - 10,
            isize::MIN / 4 + 10,
        ] {
            for m in [1i32, -1, 12345, -7] {
                let x = Repr::<2>::new(IBig::from(m), e);
                let x0 = Repr::<2>::new(IBig::from(m), -2000);
                let want = ctx.sinh_pi(&x0, None).map(|a| {
                    a.map(|v| {
                        let (sig, exp) = v.into_repr().into_parts();
                        FBig::<R, 2>::from_parts(sig, exp + (e + 2000))
                    })
                });
                assert_eq!(ctx.sinh_pi(&x, None), want, "p = {p}, {m}·2^{e}");
                assert_eq!(ctx.sinh_cosh_pi(&x, None).0, want, "p = {p}, {m}·2^{e}");
            }
        }
    }
    for p in [20usize, 50, 100, 500] {
        check::<mode::HalfEven>(p);
        check::<mode::Up>(p);
        check::<mode::Down>(p);
        check::<mode::Zero>(p);
    }
}
