//! Tests for the hyperbolic functions: fixture values, IEEE-754 special values,
//! identities, and domain handling.

use core::str::FromStr;

use dashu_base::Sign;
use dashu_float::ops::Abs;
use dashu_float::{round::mode, Context, DBig, Repr};
use dashu_int::IBig;

#[test]
fn test_values() {
    // Low-precision fixtures, verified against mpmath
    // (sinh(0.5)=0.5210953054937474, cosh(0.5)=1.1276259652063807, …).
    let x = DBig::from_str("0.5000000").unwrap();
    assert_eq!(x.sinh().to_string(), "0.52109531");
    assert_eq!(x.cosh().to_string(), "1.127626");
    assert_eq!(x.tanh().to_string(), "0.46211716");
    assert_eq!(x.asinh().to_string(), "0.48121183");
    assert_eq!(x.atanh().to_string(), "0.54930614");
    let two = DBig::from_str("2.000000").unwrap();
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
        DBig::from_str("1").unwrap()
    );
}

#[test]
fn test_infinities() {
    let ctx = Context::<mode::HalfEven>::new(30);
    let one = DBig::from_str("1").unwrap();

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
    let x = DBig::from_str("1.234").unwrap().with_precision(30).value();
    let s = x.sinh();
    let c = x.cosh();
    let resid = (&c * &c - &s * &s - DBig::ONE).abs();
    assert!(resid < DBig::from_parts(IBig::from(1), -27), "cosh²-sinh²-1 = {resid}");
}

#[test]
fn test_round_trips() {
    let x = DBig::from_str("1.5").unwrap().with_precision(30).value();
    let tol = DBig::from_parts(IBig::from(1), -27);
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

#[test]
fn test_atanh_one_is_infinity() {
    let ctx = Context::<mode::HalfEven>::new(30);
    let r = ctx.atanh::<10>(&Repr::<10>::one(), None).unwrap().value();
    assert!(r.repr().is_infinite() && r.repr().sign() == Sign::Positive);
    let r = ctx
        .atanh::<10>(&Repr::new(IBig::from(-1), 0), None)
        .unwrap()
        .value();
    assert!(r.repr().is_infinite() && r.repr().sign() == Sign::Negative);
}

#[test]
#[should_panic]
fn test_acosh_out_of_domain_panics() {
    let _ = DBig::from_str("0.5").unwrap().acosh();
}

#[test]
#[should_panic]
fn test_atanh_out_of_domain_panics() {
    let _ = DBig::from_str("2").unwrap().atanh();
}

#[test]
fn test_hyper_tiny_argument_rounding_modes() {
    use core::convert::TryFrom;
    use dashu_float::FpError;
    use dashu_int::UBig;

    // For tiny `x`, `cosh(x) = 1 + x²/2 + …` sits strictly above `1` (both signs), and
    // `sinh(x) = x + x³/6 + …` pushes strictly away from zero (`res_sign = sign(x)`). Cover all
    // four base-2 precision tiers, all six modes, both sides of the cutoffs, `sinh_cosh`,
    // `cosh_pi`/`sinh_pi`/`sinh_cosh_pi`, and extreme exponents.
    for p in [20usize, 50, 100, 500] {
        let one = Repr::<2>::one();
        let succ_one =
            Repr::<2>::new(IBig::from((UBig::ONE << (p - 1)) + UBig::ONE), -(p as isize) + 1);

        let cosh_exponents = [-(p as isize) / 2, -(p as isize) / 2 - 4]
            .into_iter()
            .chain(
                [20u32, 40, 62]
                    .into_iter()
                    .filter_map(|k| isize::try_from(-(1i64 << k)).ok()),
            )
            .chain([isize::MIN + p as isize + 7])
            .collect::<Vec<_>>();

        macro_rules! check_all {
            ($mode:ty, $cosh_want:expr, $sinh_pos_steps:expr, $sinh_neg_steps:expr) => {{
                let ctx = Context::<$mode>::new(p);
                for &e in &cosh_exponents {
                    for sign in [Sign::Positive, Sign::Negative] {
                        let x = Repr::<2>::new(IBig::from_parts(sign, UBig::ONE), e);
                        let c = ctx.cosh(&x, None).unwrap().value();
                        assert_eq!(
                            c.repr(),
                            &$cosh_want,
                            "cosh(±2^{e}) at p={p} in {}",
                            stringify!($mode)
                        );

                        // `sinh(±2^e)` pushing away from zero uses the outer gap `2^(e + 1 - p)`.
                        let away = Repr::<2>::new(
                            IBig::from_parts(sign, (UBig::ONE << (p - 1)) + UBig::ONE),
                            e + 1 - p as isize,
                        );
                        let sinh_steps = if sign == Sign::Positive {
                            $sinh_pos_steps
                        } else {
                            $sinh_neg_steps
                        };
                        let s_want = if sinh_steps { &away } else { &x };
                        let s = ctx.sinh(&x, None).unwrap().value();
                        assert_eq!(
                            s.repr(),
                            s_want,
                            "sinh({sign:?} 2^{e}) at p={p} in {}",
                            stringify!($mode)
                        );

                        // `sinh_cosh` matches `(sinh, cosh)` bit-for-bit.
                        let (sc_s, sc_c) = ctx.sinh_cosh(&x, None);
                        assert_eq!(sc_s.unwrap().value().repr(), s_want);
                        assert_eq!(sc_c.unwrap().value().repr(), &$cosh_want);
                    }
                }
            }};
        }
        // cosh(x) = 1 + δ (δ > 0): Away/Up -> succ(1); Zero/Down/HalfEven/HalfAway -> 1.
        // sinh(x) = x + sign(x)·δ:
        //   Zero: neither steps
        //   Away: both step away from 0
        //   Down: x>0 stays, x<0 steps away from 0
        //   Up:   x>0 steps away from 0, x<0 stays
        //   HalfEven / HalfAway: neither steps
        check_all!(mode::Zero, one, false, false);
        check_all!(mode::Away, succ_one, true, true);
        check_all!(mode::Down, one, false, true);
        check_all!(mode::Up, succ_one, true, false);
        check_all!(mode::HalfEven, one, false, false);
        check_all!(mode::HalfAway, one, false, false);
    }

    // ×π tiny arguments: `cosh_pi` / `sinh_cosh_pi` settle `cosh` directly, and `sinh_pi` still
    // succeeds when `x²` underflows `isize::MIN` (never misreported as `Overflow`).
    let p = 53usize;
    let one = Repr::<2>::one();
    let succ_one =
        Repr::<2>::new(IBig::from((UBig::ONE << (p - 1)) + UBig::ONE), -(p as isize) + 1);
    let pi_exps = [-40isize]
        .into_iter()
        .chain(
            [20u32, 40, 62]
                .into_iter()
                .filter_map(|k| isize::try_from(-(1i64 << k)).ok()),
        )
        .chain([isize::MIN + 200])
        .collect::<Vec<_>>();
    for &e in &pi_exps {
        for sign in [Sign::Positive, Sign::Negative] {
            let x = Repr::<2>::new(IBig::from_parts(sign, UBig::ONE), e);
            assert_eq!(
                Context::<mode::Up>::new(p)
                    .cosh_pi(&x, None)
                    .unwrap()
                    .value()
                    .repr(),
                &succ_one
            );
            assert_eq!(
                Context::<mode::Zero>::new(p)
                    .cosh_pi(&x, None)
                    .unwrap()
                    .value()
                    .repr(),
                &one
            );
            let (s_pi, c_pi) = Context::<mode::Up>::new(p).sinh_cosh_pi(&x, None);
            assert_eq!(c_pi.unwrap().value().repr(), &succ_one);
            let s_pi = s_pi.unwrap().value();
            assert_eq!(
                s_pi.repr(),
                Context::<mode::Up>::new(p)
                    .sinh_pi(&x, None)
                    .unwrap()
                    .value()
                    .repr()
            );
            assert_eq!(s_pi.repr().sign(), sign);
        }
    }

    // `sinh` near `isize::MIN` reports `Underflow` (NOT `Overflow`!) when stepping away from zero
    // crosses `isize::MIN`, while huge positive and negative inputs still report `Overflow`.
    let pos_edge = Repr::<2>::new(IBig::ONE, isize::MIN + 52);
    assert_eq!(
        Context::<mode::Up>::new(53).sinh(&pos_edge, None),
        Err(FpError::Underflow(Sign::Positive))
    );
    let neg_edge = Repr::<2>::new(-IBig::ONE, isize::MIN + 52);
    assert_eq!(
        Context::<mode::Down>::new(53).sinh(&neg_edge, None),
        Err(FpError::Underflow(Sign::Negative))
    );
    let huge_pos = Repr::<2>::new(IBig::from(isize::MAX), 2);
    let huge_neg = Repr::<2>::new(-IBig::from(isize::MAX), 2);
    assert_eq!(
        Context::<mode::HalfEven>::new(53).sinh(&huge_pos, None),
        Err(FpError::Overflow(Sign::Positive))
    );
    assert_eq!(
        Context::<mode::HalfEven>::new(53).sinh(&huge_neg, None),
        Err(FpError::Overflow(Sign::Negative))
    );
    assert_eq!(
        Context::<mode::HalfEven>::new(53).cosh(&huge_neg, None),
        Err(FpError::Overflow(Sign::Positive))
    );
    assert_eq!(
        Context::<mode::HalfEven>::new(53).sinh_pi(&huge_neg, None),
        Err(FpError::Overflow(Sign::Negative))
    );
    assert_eq!(
        Context::<mode::HalfEven>::new(53).cosh_pi(&huge_neg, None),
        Err(FpError::Overflow(Sign::Positive))
    );

    // Wide input (`d > p`) exact midpoint for `sinh`: `sinh(x)` pushes away from zero on both
    // signs, breaking `HalfEven` ties away from zero.
    let pos_mid = Repr::<2>::new((IBig::ONE << 53) + IBig::ONE, -200);
    let pos_hi = Repr::<2>::new((IBig::ONE << 52) + IBig::ONE, -199);
    assert_eq!(
        Context::<mode::HalfEven>::new(53)
            .sinh(&pos_mid, None)
            .unwrap()
            .value()
            .repr(),
        &pos_hi
    );
    let neg_mid = Repr::<2>::new(-((IBig::ONE << 53) + IBig::ONE), -200);
    let neg_lo = Repr::<2>::new(-((IBig::ONE << 52) + IBig::ONE), -199);
    assert_eq!(
        Context::<mode::HalfEven>::new(53)
            .sinh(&neg_mid, None)
            .unwrap()
            .value()
            .repr(),
        &neg_lo
    );

    // Base 10 check at `p = 10` (`x = 10^-50`):
    let x10 = Repr::<10>::new(IBig::ONE, -50);
    let succ10 = Repr::<10>::new(IBig::from(10u32).pow(9) + 1u8, -9);
    assert_eq!(
        Context::<mode::Up>::new(10)
            .cosh(&x10, None)
            .unwrap()
            .value()
            .repr(),
        &succ10
    );
    assert_eq!(
        Context::<mode::Zero>::new(10)
            .cosh(&x10, None)
            .unwrap()
            .value()
            .repr(),
        &Repr::<10>::one()
    );
}
