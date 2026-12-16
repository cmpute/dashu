use dashu_float::ops::Abs;
use dashu_float::{round, DBig, FBig, Repr};

#[test]
fn test_pi() {
    let pi = DBig::pi(10);
    assert_eq!(pi.to_string(), "3.141592654");

    let pi20 = DBig::pi(20);
    assert_eq!(pi20.to_string(), "3.1415926535897932385");

    let pi100 = DBig::pi(100);
    assert_eq!(pi100.to_string(), "3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117068");

    let pi500 = DBig::pi(500);
    assert_eq!(pi500.to_string(), "3.1415926535897932384626433832795028841971693993751058209749445923078164062862089986280348253421170679821480865132823066470938446095505822317253594081284811174502841027019385211055596446229489549303819644288109756659334461284756482337867831652712019091456485669234603486104543266482133936072602491412737245870066063155881748815209209628292540917153643678925903600113305305488204665213841469519415116094330572703657595919530921861173819326117931051185480744623799627495673518857527248912279381830119491");

    let pi_bin = FBig::<round::mode::HalfAway, 2>::pi(100);
    assert_eq!(pi_bin.to_string(), "11.00100100001111110110101010001000100001011010001100001000110100110001001100011001100010100010111");
}

#[test]
fn test_sin_cos() {
    let x = DBig::ZERO.with_precision(30).value();
    let (s, c) = x.sin_cos();
    assert_eq!(s, DBig::ZERO);
    assert_eq!(c, DBig::ONE.with_precision(30).value());

    let pi = DBig::pi(30);
    let (s, c) = pi.sin_cos();
    assert!(s.abs() < DBig::from_parts(1.into(), -29));
    let neg_one = -DBig::ONE.with_precision(30).value();
    assert!((c - neg_one).abs() < DBig::from_parts(1.into(), -29));
}

#[test]
fn test_tan() {
    let x = DBig::ZERO.with_precision(30).value();
    assert_eq!(x.tan(), DBig::ZERO);

    let pi = DBig::pi(30);
    let pi4: DBig = pi / 4;
    let tan_pi4 = pi4.tan();
    assert!((tan_pi4 - DBig::ONE).abs() < DBig::from_parts(1.into(), -29));
}

#[test]
fn test_atan() {
    let x = DBig::ZERO.with_precision(30).value();
    assert_eq!(x.atan(), DBig::ZERO);

    let one = DBig::ONE.with_precision(30).value();
    let pi = DBig::pi(30);
    let pi4: DBig = pi / 4;
    let atan_one = one.atan();
    assert!((atan_one - pi4).abs() < DBig::from_parts(1.into(), -29));
}

#[test]
fn test_asin_acos() {
    let x = DBig::ZERO.with_precision(30).value();
    assert_eq!(x.asin(), DBig::ZERO);

    let pi = DBig::pi(30);
    let half_pi: DBig = &pi / 2;
    assert!((x.acos() - half_pi).abs() < DBig::from_parts(1.into(), -29));

    let half = DBig::from_parts(5.into(), -1).with_precision(30).value();
    let asin_half = half.asin();
    // asin(0.5) = pi/6
    let pi6: DBig = &pi / 6;
    assert!((asin_half - pi6).abs() < DBig::from_parts(1.into(), -29));
}

#[test]
#[should_panic]
fn test_asin_out_of_domain_panics() {
    // asin(|x| > 1) is out of domain; the FBig convenience layer panics.
    let two = DBig::from_parts(2.into(), 0).with_precision(10).value();
    let _ = two.asin();
}

#[test]
fn test_atan2() {
    let zero = DBig::ZERO.with_precision(30).value();
    let one = DBig::ONE.with_precision(30).value();
    let neg_one = -one.clone();
    let pi = DBig::pi(30);

    // atan2(0, 1) = 0
    assert_eq!(zero.atan2(&one), zero);

    // atan2(1, 0) = pi/2
    let half_pi: DBig = &pi / 2;
    assert!((one.atan2(&zero) - half_pi.clone()).abs() < DBig::from_parts(1.into(), -29));

    // atan2(0, -1) = pi
    assert!((zero.atan2(&neg_one) - &pi).abs() < DBig::from_parts(1.into(), -29));

    // atan2(-1, 0) = -pi/2
    let m_half_pi: DBig = -half_pi;
    assert!((neg_one.atan2(&zero) - m_half_pi).abs() < DBig::from_parts(1.into(), -29));
}

#[test]
#[should_panic]
fn test_atan2_zero_zero_panics() {
    // atan2(0, 0) is indeterminate; the FBig convenience layer panics.
    let z0 = DBig::ZERO.with_precision(10).value();
    let _ = z0.atan2(&z0);
}

#[test]
fn test_atan2_infinities() {
    let x = DBig::ZERO.with_precision(30).value();
    let ctx = x.context();
    let inf = Repr::infinity();
    let neg_inf = Repr::neg_infinity();
    let pi = ctx.pi::<10>(None).value();
    let pi_4 = &pi / 4;
    let pi_3_4 = &pi * 3 / 4;

    // atan2(+inf, +inf) = pi/4
    let res: DBig = ctx.atan2(&inf, &inf, None).unwrap().value();
    let diff: DBig = res - &pi_4;
    assert!(diff.abs() < DBig::from_parts(1.into(), -29));

    // atan2(+inf, -inf) = 3pi/4
    let res: DBig = ctx.atan2(&inf, &neg_inf, None).unwrap().value();
    let diff: DBig = res - &pi_3_4;
    assert!(diff.abs() < DBig::from_parts(1.into(), -29));

    // atan2(-inf, +inf) = -pi/4
    let res: DBig = ctx.atan2(&neg_inf, &inf, None).unwrap().value();
    let diff: DBig = res + &pi_4;
    assert!(diff.abs() < DBig::from_parts(1.into(), -29));

    // atan2(-inf, -inf) = -3pi/4
    let res: DBig = ctx.atan2(&neg_inf, &neg_inf, None).unwrap().value();
    let diff: DBig = res + &pi_3_4;
    assert!(diff.abs() < DBig::from_parts(1.into(), -29));
}

#[test]
fn test_trig_tiny_argument_rounding_modes() {
    use core::convert::TryFrom;
    use dashu_base::Sign;
    use dashu_float::round::mode;
    use dashu_float::{Context, FpError};
    use dashu_int::{IBig, UBig};

    // For tiny `x`, `cos(x) = 1 − x²/2 + …` sits strictly below `1` (both signs), and
    // `sin(x) = x − x³/6 + …` pulls strictly toward zero (`res_sign = -sign(x)`). Cover all four
    // base-2 precision tiers, all six modes, both sides of the cutoffs, `sin_cos`, `cos_pi`/
    // `cos_unit`/`sin_cos_pi`/`sin_cos_unit`, and exponents down to the bottom of `isize`.
    for p in [20usize, 50, 100, 500] {
        let one = Repr::<2>::one();
        let pred_one = Repr::<2>::new(IBig::from((UBig::ONE << p) - UBig::ONE), -(p as isize));

        // Exponents span above the cutoff (`-(p/2)`), across it (`-(p/2) - 4`), astronomical
        // scales, and near `isize::MIN`.
        let cos_exponents = [-(p as isize) / 2, -(p as isize) / 2 - 4]
            .into_iter()
            .chain(
                [20u32, 40, 62]
                    .into_iter()
                    .filter_map(|k| isize::try_from(-(1i64 << k)).ok()),
            )
            .chain([isize::MIN + p as isize + 7])
            .collect::<Vec<_>>();

        macro_rules! check_all {
            ($mode:ty, $cos_want:expr, $sin_pos_steps:expr, $sin_neg_steps:expr) => {{
                let ctx = Context::<$mode>::new(p);
                for &e in &cos_exponents {
                    for sign in [Sign::Positive, Sign::Negative] {
                        let x = Repr::<2>::new(IBig::from_parts(sign, UBig::ONE), e);
                        let c = ctx.cos(&x, None).unwrap().value();
                        assert_eq!(
                            c.repr(),
                            &$cos_want,
                            "cos(±2^{e}) at p={p} in {}",
                            stringify!($mode)
                        );

                        // `sin(±2^e)` pulling toward zero crosses the power-of-2 boundary.
                        let toward_zero = Repr::<2>::new(
                            IBig::from_parts(sign, (UBig::ONE << p) - UBig::ONE),
                            e - p as isize,
                        );
                        let sin_steps = if sign == Sign::Positive {
                            $sin_pos_steps
                        } else {
                            $sin_neg_steps
                        };
                        let s_want = if sin_steps { &toward_zero } else { &x };
                        let s = ctx.sin(&x, None).unwrap().value();
                        assert_eq!(
                            s.repr(),
                            s_want,
                            "sin({sign:?} 2^{e}) at p={p} in {}",
                            stringify!($mode)
                        );

                        // `sin_cos` matches `(sin, cos)` bit-for-bit.
                        let (sc_s, sc_c) = ctx.sin_cos(&x, None);
                        assert_eq!(sc_s.unwrap().value().repr(), s_want);
                        assert_eq!(sc_c.unwrap().value().repr(), &$cos_want);
                    }
                }
            }};
        }
        // cos(x) = 1 - δ (δ > 0): Zero/Down -> pred(1); Away/Up/HalfEven/HalfAway -> 1.
        // sin(x) = x - sign(x)·δ:
        //   Zero: both step toward 0
        //   Away: neither steps
        //   Down: x>0 steps toward 0, x<0 stays
        //   Up:   x>0 stays, x<0 steps toward 0
        //   HalfEven / HalfAway: neither steps
        check_all!(mode::Zero, pred_one, true, true);
        check_all!(mode::Away, one, false, false);
        check_all!(mode::Down, pred_one, true, false);
        check_all!(mode::Up, one, false, true);
        check_all!(mode::HalfEven, one, false, false);
        check_all!(mode::HalfAway, one, false, false);
    }

    // ×π / ×u tiny arguments: `cos_pi`, `cos_unit`, `sin_cos_pi`, `sin_cos_unit` settle `cos`
    // directly under every mode, and `sin_pi`/`sin_unit` still succeed when `x²` underflows
    // `isize::MIN` (e.g. `e = isize::MIN + 200`, far below `isize::MIN / 2`).
    let p = 53usize;
    let one = Repr::<2>::one();
    let pred_one = Repr::<2>::new(IBig::from((UBig::ONE << p) - UBig::ONE), -(p as isize));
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
                Context::<mode::Zero>::new(p)
                    .cos_pi(&x, None)
                    .unwrap()
                    .value()
                    .repr(),
                &pred_one
            );
            assert_eq!(
                Context::<mode::Up>::new(p)
                    .cos_pi(&x, None)
                    .unwrap()
                    .value()
                    .repr(),
                &one
            );
            assert_eq!(
                Context::<mode::Down>::new(p)
                    .cos_unit(&x, 360, None)
                    .unwrap()
                    .value()
                    .repr(),
                &pred_one
            );
            let (s_pi, c_pi) = Context::<mode::Zero>::new(p).sin_cos_pi(&x, None);
            assert_eq!(c_pi.unwrap().value().repr(), &pred_one);
            let s_pi = s_pi.unwrap().value();
            assert_eq!(
                s_pi.repr(),
                Context::<mode::Zero>::new(p)
                    .sin_pi(&x, None)
                    .unwrap()
                    .value()
                    .repr()
            );
            assert_eq!(s_pi.repr().sign(), sign);
        }
    }

    // `sin` near `isize::MIN`: `2^(isize::MIN + 52)` stays finite under Up/HalfEven, and reports
    // `Underflow` under Down/Zero (its 53-bit predecessor sits at `isize::MIN - 1`).
    let pos_edge = Repr::<2>::new(IBig::ONE, isize::MIN + 52);
    assert_eq!(
        Context::<mode::Down>::new(53).sin(&pos_edge, None),
        Err(FpError::Underflow(Sign::Positive))
    );
    assert_eq!(
        Context::<mode::Up>::new(53)
            .sin(&pos_edge, None)
            .unwrap()
            .value()
            .repr(),
        &pos_edge
    );

    // Wide input (`d > p`) exact midpoint for `sin`: `sin(x) < x` for `x > 0`, so `HalfAway`
    // rounds toward zero instead of away; and `sin_cos` in the split band where `cos` is tiny
    // while `sin` still runs Ziv (e.g. `x = (2^10 + 1)·2^-30 + 2^-120` at `p = 10` where `-x³/6`
    // pushes `sin(x)` across the midpoint from above to below).
    let pos_mid = Repr::<2>::new((IBig::ONE << 53) + IBig::ONE, -200);
    let pos_lo = Repr::<2>::new(IBig::ONE, -147);
    assert_eq!(
        Context::<mode::HalfAway>::new(53)
            .sin(&pos_mid, None)
            .unwrap()
            .value()
            .repr(),
        &pos_lo
    );
    let cross_mid = Repr::<2>::new((((IBig::ONE << 10) + IBig::ONE) << 90) + IBig::ONE, -120);
    let cross_want = Repr::<2>::new(IBig::ONE, -20);
    let (sc_s, sc_c) = Context::<mode::HalfEven>::new(10).sin_cos(&cross_mid, None);
    assert_eq!(sc_s.unwrap().value().repr(), &cross_want);
    assert_eq!(sc_c.unwrap().value().repr(), &one);

    // Base 10 check at `p = 10` (`x = 10^-50`):
    let x10 = Repr::<10>::new(IBig::ONE, -50);
    let pred10 = Repr::<10>::new(IBig::from(10u32).pow(10) - 1u8, -10);
    assert_eq!(
        Context::<mode::Zero>::new(10)
            .cos(&x10, None)
            .unwrap()
            .value()
            .repr(),
        &pred10
    );
    assert_eq!(
        Context::<mode::Up>::new(10)
            .cos(&x10, None)
            .unwrap()
            .value()
            .repr(),
        &Repr::<10>::one()
    );
}
