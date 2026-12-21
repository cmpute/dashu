mod helpers;

use core::str::FromStr;

use dashu_base::{AbsOrd, Approximation::Inexact, Sign};
use dashu_float::ops::Abs;
use dashu_float::round::mode::{Away, Down, HalfAway, HalfEven, Up, Zero};
use dashu_float::round::Rounding::{AddOne, NoOp, SubOne};
use dashu_float::round::{mode, ErrorBounds, Round};
use dashu_float::{round, Context, DBig, FBig, FpError, Repr, Word};
use dashu_int::IBig;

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
    assert!(s.abs() < dbig!(1e-29));
    let neg_one = -DBig::ONE.with_precision(30).value();
    assert!((c - neg_one).abs() < dbig!(1e-29));
}

#[test]
fn test_tan() {
    let x = DBig::ZERO.with_precision(30).value();
    assert_eq!(x.tan(), DBig::ZERO);

    let pi = DBig::pi(30);
    let pi4: DBig = pi / 4;
    let tan_pi4 = pi4.tan();
    assert!((tan_pi4 - DBig::ONE).abs() < dbig!(1e-29));
}

#[test]
fn test_atan() {
    let x = DBig::ZERO.with_precision(30).value();
    assert_eq!(x.atan(), DBig::ZERO);

    let one = DBig::ONE.with_precision(30).value();
    let pi = DBig::pi(30);
    let pi4: DBig = pi / 4;
    let atan_one = one.atan();
    assert!((atan_one - pi4).abs() < dbig!(1e-29));
}

#[test]
fn test_asin_acos() {
    let x = DBig::ZERO.with_precision(30).value();
    assert_eq!(x.asin(), DBig::ZERO);

    let pi = DBig::pi(30);
    let half_pi: DBig = &pi / 2;
    assert!((x.acos() - half_pi).abs() < dbig!(1e-29));

    let half = dbig!(0.5).with_precision(30).value();
    let asin_half = half.asin();
    // asin(0.5) = pi/6
    let pi6: DBig = &pi / 6;
    assert!((asin_half - pi6).abs() < dbig!(1e-29));
}

#[test]
#[should_panic]
fn test_asin_out_of_domain_panics() {
    // asin(|x| > 1) is out of domain; the FBig convenience layer panics.
    let two = dbig!(2).with_precision(10).value();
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
    assert!((one.atan2(&zero) - half_pi.clone()).abs() < dbig!(1e-29));

    // atan2(0, -1) = pi
    assert!((zero.atan2(&neg_one) - &pi).abs() < dbig!(1e-29));

    // atan2(-1, 0) = -pi/2
    let m_half_pi: DBig = -half_pi;
    assert!((neg_one.atan2(&zero) - m_half_pi).abs() < dbig!(1e-29));
}

/// `atan2` / `atan2_unit` take two operands and return the result at the higher of their
/// precisions, like `+`, `/`, `powf` and `hypot`. They used to keep the receiver's: a `1` of
/// precision 1 against an `x` of precision 40 gave `0.3`.
#[test]
fn test_atan2_takes_the_higher_precision() {
    let y = DBig::from(1);
    let x = DBig::from_str("3.000000000000000000000000000000000000001").unwrap();
    assert_eq!((y.precision(), x.precision()), (1, 40));
    let r = y.atan2(&x);
    assert_eq!(r.precision(), 40);
    assert_eq!(r.to_string(), "0.3217505543966421934014046143586613190207");
    assert_eq!(r, y.clone().with_precision(40).value().atan2(&x));
    // whichever operand is the wide one
    assert_eq!(x.atan2(&y).precision(), 40);
    let u = y.atan2_unit(&x, 360);
    assert_eq!(u.precision(), 40);
    assert_eq!(u, y.clone().with_precision(40).value().atan2_unit(&x, 360));
    assert_eq!(x.atan2_unit(&y, 360).precision(), 40);

    // the same value as the context-level call at the wider precision
    type F = FBig<HalfEven, 2>;
    for (py, px) in [
        (20usize, 50usize),
        (50, 20),
        (100, 500),
        (500, 100),
        (50, 50),
    ] {
        let y = F::from(3).with_precision(py).value();
        let x = F::from(-7).with_precision(px).value();
        let ctx = Context::<HalfEven>::new(py.max(px));
        let r = y.atan2(&x);
        assert_eq!(r.precision(), py.max(px));
        assert_eq!(r, ctx.atan2(y.repr(), x.repr(), None).unwrap().value());
        let r = y.atan2_unit(&x, 360);
        assert_eq!(r.precision(), py.max(px));
        assert_eq!(
            r,
            ctx.atan2_unit(y.repr(), x.repr(), 360, None)
                .unwrap()
                .value()
        );

        // the cached wrapper is a drop-in replacement
        let cache = std::rc::Rc::new(core::cell::RefCell::new(dashu_float::ConstCache::new()));
        let cy = dashu_float::CachedFBig::new(y.clone(), cache.clone());
        let cx = dashu_float::CachedFBig::new(x.clone(), cache);
        assert_eq!(cy.atan2(&cx).as_fbig(), &y.atan2(&x));
        assert_eq!(cy.atan2(&cx).as_fbig().precision(), py.max(px));
        assert_eq!(cy.atan2_unit(&cx, 360).as_fbig(), &y.atan2_unit(&x, 360));
        assert_eq!(cy.atan2_unit(&cx, 360).as_fbig().precision(), py.max(px));
    }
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
    assert!(diff.abs() < dbig!(1e-29));

    // atan2(+inf, -inf) = 3pi/4
    let res: DBig = ctx.atan2(&inf, &neg_inf, None).unwrap().value();
    let diff: DBig = res - &pi_3_4;
    assert!(diff.abs() < dbig!(1e-29));

    // atan2(-inf, +inf) = -pi/4
    let res: DBig = ctx.atan2(&neg_inf, &inf, None).unwrap().value();
    let diff: DBig = res + &pi_4;
    assert!(diff.abs() < dbig!(1e-29));

    // atan2(-inf, -inf) = -3pi/4
    let res: DBig = ctx.atan2(&neg_inf, &neg_inf, None).unwrap().value();
    let diff: DBig = res + &pi_3_4;
    assert!(diff.abs() < dbig!(1e-29));
}

// ---- trig regressions and exact tables moved from float/src/math/trig.rs ----

/// Assert the value is a zero and report its sign; asserts non-zero-ness by construction.
fn zero_sign<R: Round, const B: Word>(v: &FBig<R, B>) -> bool {
    assert!(v.repr().significand().is_zero());
    v.repr().is_neg_zero()
}

/// Assert the value is ±1 and return it as a sign-carrying integer.
fn plus_minus_one<R: Round, const B: Word>(v: &FBig<R, B>) -> IBig {
    let i = IBig::try_from(v.clone()).unwrap();
    assert!(i == ibig!(1) || i == ibig!(-1));
    i
}

#[test]
fn test_atan_infinity_is_preserved() {
    let ctx = Context::<mode::HalfEven>::new(53);
    // atan(±inf) = ±π/2 — a finite result, preserved (not an error)
    let r = ctx.atan::<2>(&Repr::<2>::infinity(), None).unwrap().value();
    assert!(r.repr().sign() == Sign::Positive);
    // it should be approximately π/2
    assert!(r > FBig::<mode::HalfEven>::ONE);
}

/// Regression: a tiny *negative* argument used to panic in `reduce_to_quadrant`.
/// `round()` of a value in (-1, 0) yields signed zero (exponent sentinel -1),
/// which `IBig::try_from` now accepts as plain 0.
#[test]
fn test_trig_tiny_negative_no_panic() {
    let ctx = Context::<mode::HalfAway>::new(30);
    for &e in &[-1isize, -2, -10, -30] {
        // x = -1 * BASE^e, a tiny negative value
        let x = Repr::<10>::new(ibig!(-1), e);
        let s = ctx.sin::<10>(&x, None).unwrap().value();
        let c = ctx.cos::<10>(&x, None).unwrap().value();
        let (ss, cc) = ctx.sin_cos::<10>(&x, None);
        let ss = ss.unwrap().value();
        let cc = cc.unwrap().value();
        // sin is odd, cos is even: sin(x) ≈ x (negative), cos(x) ≈ 1
        assert_eq!(s.sign(), Sign::Negative);
        assert_eq!(c.sign(), Sign::Positive);
        assert_eq!(ss.sign(), Sign::Negative);
        assert_eq!(cc.sign(), Sign::Positive);
    }
}

/// Regression: a 49-digit significand at precision 100 used to assertion-fail in `Context::sin`'s
/// rounding logic (found during fuzzing). Promoted here from the excluded `fuzz/` crate so it runs
/// in CI; rewritten to the current `Context::sin` API.
#[test]
fn test_sin_many_digit_rounding_no_panic() {
    let x = dbig!(-5.525474318981006776603409487767135633516667011547942409467e-3);
    let ctx = Context::<mode::HalfEven>::new(100);
    let s = ctx.sin::<10>(x.repr(), None).unwrap().value();
    // sin(x) ≈ x for a small negative x — completing without panicking is the regression guard.
    assert_eq!(s.sign(), Sign::Negative);
}

/// tan near a pole (π/2) must not panic, and its sign must follow the pole side: just below →
/// large positive (→ +∞), just above → large negative (→ −∞). Guards the pole check, which
/// tests `cos` with `significand.is_zero()` (not `is_pos_zero`, which would miss `-0`) and
/// assigns the infinity sign as `sign(sin)·sign(cos)`.
#[test]
fn test_tan_near_pole_signs_and_no_panic() {
    let p = 53usize;
    let ctx = Context::<mode::HalfEven>::new(p);
    let half_pi = FBig::<mode::HalfEven>::pi(p) / 2u8;
    // a clear offset either side of the pole (≈2⁻¹⁰, far larger than half_pi's rounding error)
    let eps = FBig::<mode::HalfEven>::ONE >> 10;
    let below = ctx
        .tan::<2>((half_pi.clone() - &eps).repr(), None)
        .unwrap()
        .value();
    let above = ctx
        .tan::<2>((half_pi.clone() + &eps).repr(), None)
        .unwrap()
        .value();
    assert_eq!(below.sign(), Sign::Positive, "tan just below π/2 is large positive");
    assert_eq!(above.sign(), Sign::Negative, "tan just above π/2 is large negative");
    // sanity: tan(π/4) = 1
    let pi = FBig::<mode::HalfEven>::pi(p);
    let q = ctx.tan::<2>((pi / 4u8).repr(), None).unwrap().value();
    assert!(
        (q.clone() - FBig::ONE).abs_cmp(&(FBig::ONE >> 40)).is_le(),
        "tan(π/4) ≈ 1, got {q:?}"
    );
}

/// The exact reduction mod 2 holds for arbitrarily large arguments: a huge integer part
/// plus a `2^-10` residue must give exactly the same result as the bare residue (the
/// radian `sin` would need ~1000 extra guard digits here), and huge integers hit the
/// exact-case table through the no-materialization path.
#[test]
fn test_sin_pi_huge_exact_reduction() {
    for &p in &[20usize, 50, 100, 500] {
        let ctx = Context::<mode::HalfEven>::new(p);

        // x = ((2^60 + 1)·2^950 + 1)·2^-10 ≡ 2^-10 (mod 2)
        let sig = (((ibig!(1) << 60usize) + 1) << 950usize) + 1;
        let x = Repr::<2>::new(sig, -10);
        let residue = Repr::<2>::new(ibig!(1), -10);
        assert_eq!(
            ctx.sin_pi::<2>(&x, None).unwrap().value(),
            ctx.sin_pi::<2>(&residue, None).unwrap().value(),
            "sin_pi(huge) == sin_pi(2^-10) at p={p}"
        );
        assert_eq!(
            ctx.cos_pi::<2>(&x, None).unwrap().value(),
            ctx.cos_pi::<2>(&residue, None).unwrap().value(),
            "cos_pi(huge) == cos_pi(2^-10) at p={p}"
        );

        // an even integer at a huge exponent: quarter_class must not materialize 2^940
        let huge_int = Repr::<2>::new((ibig!(1) << 60usize) + 1, 940);
        assert_eq!(ctx.sin_pi::<2>(&huge_int, None).unwrap().value(), FBig::<mode::HalfEven>::ZERO);
        assert_eq!(ctx.cos_pi::<2>(&huge_int, None).unwrap().value(), FBig::<mode::HalfEven>::ONE);
        // ...and an odd one at a small exponent: cos_pi(2^60+1) = -1 (odd integer)
        assert_eq!(
            ctx.cos_pi::<2>(&Repr::<2>::new((ibig!(1) << 60usize) + 1, 0), None)
                .unwrap()
                .value(),
            FBig::<mode::HalfEven>::NEG_ONE
        );
    }
}

/// An astronomically-scaled tiny argument (`|x| < 1/4` with s ~ 10⁹) must take the
/// k = 0 fast path — materializing `B^s` here would allocate ~125 MB — and still round
/// to the fixed expected values below.
// The 10⁹-scale exponent needs the 64-bit `isize` range; on 32-bit targets the underflow
// guard fires first (its range is ~4000× smaller), so the test is 64-bit-only.
#[cfg(target_pointer_width = "64")]
#[test]
fn test_sin_pi_tiny_no_materialization() {
    let x = Repr::<2>::new(ibig!(3), -1_000_000_000);
    // (p, result significand, exponent), base 2: sin_pi(3·2^-10⁹) = 3π·2^-10⁹ to p bits.
    let cases: [(usize, &str, isize); 4] = [
        (20, "308831", -1000000015),
        (50, "331604894626333", -1000000045),
        (100, "373353919968346627845782916933", -1000000095),
        (500, "1928186228643065012486884528406954411556518431708797665661377796391470601605656383657557008617297043446827909709915168090543804166821250680954915200981", -1000000496),
    ];
    for (p, sig, exp) in cases {
        let s = Context::<mode::HalfEven>::new(p)
            .sin_pi::<2>(&x, None)
            .unwrap()
            .value();
        assert_eq!(s.sign(), Sign::Positive);
        let want = Repr::<2>::new(IBig::from_str_radix(sig, 10).unwrap(), exp);
        assert_eq!(s.repr(), &want, "sin_pi(3·2^-10⁹) at p={p}");
    }
}

/// `tan_pi` just off a pole: large positive below, large negative above (the poles
/// themselves are `Indeterminate`).
#[test]
fn test_tan_pi_near_pole_signs() {
    for &p in &[20usize, 50, 100, 500] {
        let ctx = Context::<mode::HalfEven>::new(p);
        let eps = FBig::<mode::HalfEven>::ONE >> 10;
        // both operands must carry the context precision: at precision 1 the subtraction
        // 0.5 − 2^-10 rounds back onto the exact pole
        let half: FBig<mode::HalfEven> = FBig::ONE.with_precision(p).value() / 2u8;
        let eps: FBig<mode::HalfEven> = eps.with_precision(p).value();
        let below = ctx
            .tan_pi::<2>((half.clone() - &eps).repr(), None)
            .unwrap()
            .value();
        let above = ctx
            .tan_pi::<2>((half.clone() + &eps).repr(), None)
            .unwrap()
            .value();
        assert_eq!(below.sign(), Sign::Positive, "tan_pi just below 1/2 at p={p}");
        assert_eq!(above.sign(), Sign::Negative, "tan_pi just above 1/2 at p={p}");
    }
}

/// The ×π family is exactly the ×u family at u = 2: every value agrees.
#[test]
fn test_pi_family_equals_unit_family() {
    for input in [
        "0.1", "0.25", "0.3", "0.5", "1.2", "2.5", "-0.75", "10.1", "1e50",
    ] {
        let x = DBig::from_str(input).unwrap();
        for &p in &[20usize, 50, 100, 500] {
            let ctx = Context::<mode::HalfEven>::new(p);
            assert_eq!(
                ctx.sin_pi::<10>(x.repr(), None).unwrap().value(),
                ctx.sin_unit::<10>(x.repr(), 2, None).unwrap().value(),
                "sin_pi == sin_unit(2), x={input}"
            );
            assert_eq!(
                ctx.cos_pi::<10>(x.repr(), None).unwrap().value(),
                ctx.cos_unit::<10>(x.repr(), 2, None).unwrap().value()
            );
            let t_pi = ctx.tan_pi::<10>(x.repr(), None);
            let t_u = ctx.tan_unit::<10>(x.repr(), 2, None);
            assert!(
                t_pi.is_err() == t_u.is_err() && t_pi.map(|v| v.value()) == t_u.map(|v| v.value())
            );
            let (s_pi, c_pi) = ctx.sin_cos_pi::<10>(x.repr(), None);
            let (s_u, c_u) = ctx.sin_cos_unit::<10>(x.repr(), 2, None);
            assert_eq!(s_pi.unwrap().value(), s_u.unwrap().value());
            assert_eq!(c_pi.unwrap().value(), c_u.unwrap().value());
        }
    }
}

/// An argument that merely *rounds* onto `±1` is not the endpoint: the inverse functions have
/// a vertical tangent there, so the true result sits `√(2δ)` away — many ulps of the result.
///
/// Regression: `asin_ball`'s endpoint branch keyed on `√(1−x²)` *collapsing* onto zero, and
/// `Ball::sqrt` returned that zero with the radius dropped — so `asin(1 − 10⁻¹⁵⁵)` at 100
/// digits returned exactly `π/2`, a result ~10⁹ ulps off, certified by the Ziv loop because
/// the endpoint branch reports only a few ulps of radius. (The `acos`/×u rows restated here
/// were saved by the loop's zero-candidate guard, which refuses to certify an exact zero
/// against a nonzero radius; they are asserted for the same reason.)
#[test]
fn test_inverse_endpoints_compare_exactly() {
    struct Case {
        p: usize,
        n: usize,
        asin: &'static str,
        asin_exp: isize,
        acos: &'static str,
        acos_exp: isize,
        asin_u: &'static str,
        asin_u_exp: isize,
        acos_u: &'static str,
        acos_u_exp: isize,
    }
    // `1 − 10^-n` with `n = 1.5p + 5`: beyond the initial guard (50), so the argument rounds
    // onto exactly `1` at the first work precision for p ≥ 100 — the case that used to snap —
    // yet `√(2·10^-n)` is far above a result ulp. Fixed expected values at each p pin the
    // correctly rounded results.
    let cases = [
        Case {
            p: 20,
            n: 35,
            asin: "15707963267948966148",
            asin_exp: -19,
            acos: "44721359549995793928",
            acos_exp: -37,
            asin_u: "89999999999999999744",
            asin_u_exp: -18,
            acos_u: "25623451563018374105",
            acos_u_exp: -35,
        },
        Case {
            p: 50,
            n: 80,
            asin: "15707963267948966192313216916397514420984432783313",
            asin_exp: -49,
            acos: "14142135623730950488016887242096980785696718753769",
            acos_exp: -89,
            asin_u: "89999999999999999999999999999999999999991897153155",
            asin_u_exp: -48,
            acos_u: "8102846845413954625996792719060665243981167349597",
            acos_u_exp: -87,
        },
        Case {
            p: 100,
            n: 155,
            asin: "1570796326794896619231321691639751442098584699687552910487472296153908203143100027178062413091665716",
            asin_exp: -99,
            acos: "447213595499957939281834733746255247088123671922305144854179449082104185127560979882882881675756455",
            acos_exp: -176,
            asin_u: "8999999999999999999999999999999999999999999999999999999999999999999999999999974376548436981625894837",
            asin_u_exp: -98,
            acos_u: "2562345156301837410516345635053691034127998085859699023414788639922514100072623219532177078172814218",
            acos_u_exp: -175,
        },
        Case {
            p: 500,
            n: 755,
            asin: "15707963267948966192313216916397514420985846996875529104874722961539082031431044993140174126710585339910740432566411533235469223047752911158626797040642405587251420513509692605527798223114744774651909822144054878329667230642378241168933915826356009545728242834617301743052271633241066968036301245706368622935033031577940874407604604814146270458576821839462951800056652652744102287885561184763913629863691911726304089147398268700072424245114057315174227616213911525459669183783264234292616675439389661",
            asin_exp: -499,
            acos: "44721359549995793928183473374625524708812367192230514485417944908210418512756097988288288167575645499390163523015475670085065354488941477271727202430669054177335563463837583316225532906452797131610715227008350675700068467848281288841728650781945051852544577525990348048813632235518178189969847427814594577969641772830853797881982633871540394973577688501795082659123663538429999548496030608682300719153366650249976303562788160011248417104870844711122126126856404681866639658679194927045424026834992284",
            acos_exp: -877,
            asin_u: "8999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999974376548436981625894836543649463089658720019141403009765852113600774858999273767804678229218271857823799211283028197724904",
            asin_u_exp: -497,
            acos_u: "25623451563018374105163456350536910341279980858596990234147886399225141000726232195321770781728142176200788716971802275095975325300251595942577119724614977948519615801567281191881136025179744500130124198545856098572603806838435957599399449144231841790425368679098475603492168863765847007492526805084993711613727315005604111130697926643892055712450361639166688734046043401308373233816705457021646176202295638243261397653764389300002172921162456232888278916185442068195320534483393948086188691026193282",
            acos_u_exp: -875,
        },
    ];
    for Case {
        p,
        n,
        asin: asin_sig,
        asin_exp,
        acos: acos_sig,
        acos_exp,
        asin_u: asin_u_sig,
        asin_u_exp,
        acos_u: acos_u_sig,
        acos_u_exp,
    } in cases
    {
        let x = DBig::from_str(&format!("0.{}", "9".repeat(n))).unwrap();
        let ctx = Context::<mode::HalfEven>::new(p);
        let one = Repr::<10>::one();
        let rep = |sig: &str, exp: isize| {
            FBig::<mode::HalfEven, 10>::from_repr(
                Repr::<10>::new(IBig::from_str_radix(sig, 10).unwrap(), exp),
                Context::<mode::HalfEven>::new(0),
            )
            .with_precision(p)
            .value()
        };

        let asin = ctx.asin::<10>(x.repr(), None).unwrap().value();
        assert_eq!(asin, rep(asin_sig, asin_exp), "asin(1 - 10^-{n}) at p={p}");
        assert_ne!(
            asin,
            ctx.asin::<10>(&one, None).unwrap().value(),
            "asin(1 - 10^-{n}) is not the endpoint"
        );

        let acos = ctx.acos::<10>(x.repr(), None).unwrap().value();
        assert_eq!(acos, rep(acos_sig, acos_exp), "acos(1 − 10^-{n}) at p={p}");
        assert!(!acos.repr().significand().is_zero(), "acos is not an exact 0");

        // the ×u inverses route through the same kernels
        let asin_u = ctx.asin_unit::<10>(x.repr(), 360, None).unwrap().value();
        assert_eq!(asin_u, rep(asin_u_sig, asin_u_exp), "asin_unit(1 − 10^-{n}, 360) at p={p}");
        assert_ne!(
            asin_u,
            ctx.asin_unit::<10>(&one, 360, None).unwrap().value(),
            "asin_unit(1 − 10^-{n}) is not the u/4 endpoint"
        );
        let acos_u = ctx.acos_unit::<10>(x.repr(), 360, None).unwrap().value();
        assert_eq!(acos_u, rep(acos_u_sig, acos_u_exp), "acos_unit(1 − 10^-{n}, 360) at p={p}");
        assert!(!acos_u.repr().significand().is_zero(), "acos_unit is not an exact 0");
    }
}

/// The ×π exact-case table: quarter-integer arguments resolve exactly at every precision
/// and rounding mode (they bypass the Ziv loop). Trimmed to representative rows per family
/// (zeros with sign, ±1, parity, quarter-integers, poles).
#[test]
fn test_pi_family_exact_cases() {
    fn check<R: ErrorBounds>(mode_ctx: &Context<R>, p: usize) {
        let x = |v: &str| DBig::from_str(v).unwrap();
        // sin_pi: integers -> ±0 with the sign of x; odd half-integers -> ±1
        for (input, neg_zero, expect_one) in [
            ("0", Some(false), None),
            ("-1", Some(true), None),
            ("-0.5", None, Some(false)),
            ("2.5", None, Some(true)),
        ] {
            let s = mode_ctx
                .sin_pi::<10>(x(input).repr(), None)
                .unwrap()
                .value();
            match (neg_zero, expect_one) {
                (Some(expected), _) => {
                    assert_eq!(zero_sign(&s), expected, "sin_pi({input}) sign of zero, p={p}")
                }
                (_, Some(positive)) => assert_eq!(
                    plus_minus_one(&s),
                    IBig::from(if positive { 1 } else { -1 }),
                    "sin_pi({input}) magnitude, p={p}"
                ),
                _ => panic!("test table row misconfigured"),
            }
        }

        // cos_pi: integers -> ±1 by parity; odd half-integers -> +0
        for (input, neg_one, is_zero) in [
            ("0", false, false),
            ("1", true, false),
            ("2", false, false),
            ("0.5", false, true),
        ] {
            let c = mode_ctx
                .cos_pi::<10>(x(input).repr(), None)
                .unwrap()
                .value();
            if is_zero {
                assert!(!zero_sign(&c), "cos_pi({input}) is +0, p={p}");
            } else {
                assert_eq!(
                    plus_minus_one(&c),
                    IBig::from(if neg_one { -1 } else { 1 }),
                    "cos_pi({input}), p={p}"
                );
            }
        }

        // tan_pi: integer zeros carry the sign of x; quarter-integers -> ±1; poles are indeterminate
        for (input, neg_zero, expect_one) in [
            ("0", Some(false), None),
            ("-1", Some(true), None),
            ("0.25", None, Some(true)),
            ("-0.25", None, Some(false)),
            ("0.75", None, Some(false)),
            ("-0.75", None, Some(true)),
        ] {
            let t = mode_ctx
                .tan_pi::<10>(x(input).repr(), None)
                .unwrap()
                .value();
            match (neg_zero, expect_one) {
                (Some(expected), _) => {
                    assert_eq!(zero_sign(&t), expected, "tan_pi({input}), p={p}")
                }
                (_, Some(positive)) => assert_eq!(
                    plus_minus_one(&t),
                    IBig::from(if positive { 1 } else { -1 }),
                    "tan_pi({input}), p={p}"
                ),
                _ => panic!("test table row misconfigured"),
            }
        }
        for input in ["0.5", "2.5"] {
            let x = x(input);
            assert!(
                matches!(mode_ctx.tan_pi::<10>(x.repr(), None), Err(FpError::Indeterminate)),
                "tan_pi({input}) is an indeterminate pole, p={p}"
            );
        }

        // sin_cos_pi agrees with the tables at half-integers
        let x = x("-0.5");
        let (s, c) = mode_ctx.sin_cos_pi::<10>(x.repr(), None);
        assert_eq!(plus_minus_one(&s.unwrap().value()), ibig!(-1));
        assert!(!zero_sign(&c.unwrap().value()));

        // the string parser collapses "-0" to +0, so probe the -0 sentinel directly
        let s = mode_ctx
            .sin_pi::<10>(&Repr::neg_zero(), None)
            .unwrap()
            .value();
        assert!(zero_sign(&s), "sin_pi(-0) is -0");
        let t = mode_ctx
            .tan_pi::<10>(&Repr::neg_zero(), None)
            .unwrap()
            .value();
        assert!(zero_sign(&t), "tan_pi(-0) is -0");
    }

    for &p in &[20usize, 50, 100, 500] {
        check(&Context::<mode::HalfEven>::new(p), p);
        check(&Context::<mode::Down>::new(p), p);
        check(&Context::<mode::Up>::new(p), p);
    }
}

/// The ×u forward family's exact-value tables, in degrees (u = 360), u = 1 and u = 12,
/// trimmed to representative rows per family across the required precision settings.
#[test]
fn test_unit_family_exact_tables() {
    fn check<R: ErrorBounds>(mode_ctx: &Context<R>) {
        let x = |v: &str| DBig::from_str(v).unwrap();
        let sin_u = |v: &str, u: usize| {
            mode_ctx
                .sin_unit::<10>(x(v).repr(), u, None)
                .unwrap()
                .value()
        };
        let cos_u = |v: &str, u: usize| {
            mode_ctx
                .cos_unit::<10>(x(v).repr(), u, None)
                .unwrap()
                .value()
        };
        let tan_u = |v: &str, u: usize| {
            mode_ctx
                .tan_unit::<10>(x(v).repr(), u, None)
                .unwrap()
                .value()
        };

        // degrees: quarters and sixths
        assert_eq!(sin_u("90", 360), dbig!(1));
        assert_eq!(sin_u("270", 360), -dbig!(1));
        let zero = sin_u("180", 360);
        assert!(zero.repr().significand().is_zero() && !zero.repr().is_neg_zero());
        assert_eq!(cos_u("90", 360), DBig::ZERO);
        assert_eq!(cos_u("180", 360), -dbig!(1));
        assert_eq!(sin_u("30", 360), dbig!(0.5));
        assert_eq!(sin_u("210", 360), dbig!(-0.5));
        assert_eq!(cos_u("60", 360), dbig!(0.5));
        assert_eq!(cos_u("120", 360), dbig!(-0.5));
        // degrees: tangent eighths and poles
        assert_eq!(tan_u("45", 360), dbig!(1));
        assert_eq!(tan_u("135", 360), -dbig!(1));
        assert!(tan_u("180", 360).repr().is_pos_zero(), "tan_unit(180°) is +0 (sign of x)");
        assert!(tan_u("-180", 360).repr().is_neg_zero(), "tan_unit(-180°) is -0 (sign of x)");
        for pole in ["90", "270"] {
            assert!(matches!(
                mode_ctx.tan_unit::<10>(x(pole).repr(), 360, None),
                Err(FpError::Indeterminate)
            ));
        }
        // u = 1: sin_unit(x, 1) = sin(2πx)
        assert_eq!(sin_u("0.25", 1), dbig!(1));
        assert_eq!(sin_u("0.50", 1), DBig::ZERO);
        // u = 12: sixth points
        assert_eq!(sin_u("1", 12), dbig!(0.5));
        assert_eq!(cos_u("2", 12), dbig!(0.5));
        assert_eq!(cos_u("3", 12), DBig::ZERO);
        // sin_cos_unit agrees with the separate evaluations
        for deg in ["30", "45", "90", "100"] {
            let xd = x(deg);
            let (s, c) = mode_ctx.sin_cos_unit::<10>(xd.repr(), 360, None);
            assert_eq!(s.unwrap().value(), sin_u(deg, 360), "sin_cos_unit sin {deg}°");
            assert_eq!(c.unwrap().value(), cos_u(deg, 360), "sin_cos_unit cos {deg}°");
        }
        // u = 0 is out of domain for the forward family
        let r1 = mode_ctx.sin_unit::<10>(x("1").repr(), 0, None);
        let r2 = mode_ctx.cos_unit::<10>(x("1").repr(), 0, None);
        let r3 = mode_ctx.tan_unit::<10>(x("1").repr(), 0, None);
        let (r4s, r4c) = mode_ctx.sin_cos_unit::<10>(x("1").repr(), 0, None);
        for (i, r) in [r1, r2, r3, r4s, r4c].into_iter().enumerate() {
            assert!(
                matches!(r.map(|_| ()), Err(FpError::OutOfDomain)),
                "u = 0 is out of domain (slot {i})"
            );
        }
    }

    for &p in &[20usize, 50, 100, 500] {
        check(&Context::<mode::HalfEven>::new(p));
        check(&Context::<mode::Down>::new(p));
        check(&Context::<mode::Up>::new(p));
    }
}

/// The inverse ×u family: exact rows (in degrees), the u = 0 limits, domain errors, and the
/// roundtrip identity on the degrees scale.
#[test]
fn test_inverse_unit_family() {
    fn check<R: ErrorBounds>(mode_ctx: &Context<R>) {
        let x = |v: &str| DBig::from_str(v).unwrap();
        let u = 360usize;

        // exact rows
        assert_eq!(
            mode_ctx
                .asin_unit::<10>(x("1").repr(), u, None)
                .unwrap()
                .value(),
            dbig!(90)
        );
        assert_eq!(
            mode_ctx
                .asin_unit::<10>(x("-1").repr(), u, None)
                .unwrap()
                .value(),
            dbig!(-90)
        );
        assert_eq!(
            mode_ctx
                .asin_unit::<10>(x("0.5").repr(), u, None)
                .unwrap()
                .value(),
            dbig!(30)
        );
        assert_eq!(
            mode_ctx
                .acos_unit::<10>(x("1").repr(), u, None)
                .unwrap()
                .value(),
            DBig::ZERO
        );
        assert_eq!(
            mode_ctx
                .acos_unit::<10>(x("0").repr(), u, None)
                .unwrap()
                .value(),
            dbig!(90)
        );
        assert_eq!(
            mode_ctx
                .acos_unit::<10>(x("-0.5").repr(), u, None)
                .unwrap()
                .value(),
            dbig!(120)
        );
        assert_eq!(
            mode_ctx
                .atan_unit::<10>(x("1.0").repr(), u, None)
                .unwrap()
                .value(),
            dbig!(45)
        );
        assert_eq!(
            mode_ctx
                .atan_unit::<10>(&Repr::infinity(), u, None)
                .unwrap()
                .value(),
            dbig!(90)
        );

        // atan2_unit's C99 table, in u-fractions
        let quarter = |a: &str, b: &str| {
            mode_ctx
                .atan2_unit::<10>(x(a).repr(), x(b).repr(), u, None)
                .unwrap()
                .value()
        };
        assert_eq!(quarter("1.0", "1.0"), dbig!(45));
        assert_eq!(quarter("1.0", "-1.0"), dbig!(135));
        assert_eq!(quarter("-1.0", "1.0"), dbig!(-45));
        assert_eq!(quarter("-1.0", "-1.0"), dbig!(-135));
        assert_eq!(quarter("0", "1"), DBig::ZERO);
        assert_eq!(quarter("1", "0"), dbig!(90));
        assert_eq!(quarter("0", "-1"), dbig!(180));
        assert_eq!(
            mode_ctx
                .atan2_unit::<10>(&Repr::infinity(), &Repr::infinity(), u, None)
                .unwrap()
                .value(),
            dbig!(45)
        );
        assert_eq!(
            mode_ctx
                .atan2_unit::<10>(&Repr::infinity(), &Repr::neg_infinity(), u, None)
                .unwrap()
                .value(),
            dbig!(135)
        );
        // the rest of the table: the negative axes and the non-diagonal infinity rows.
        // Infinities have no string spelling, so `row` takes the reprs directly.
        let (inf, neg_inf) = (Repr::<10>::infinity(), Repr::<10>::neg_infinity());
        let row =
            |a: &Repr<10>, b: &Repr<10>| mode_ctx.atan2_unit::<10>(a, b, u, None).unwrap().value();
        assert_eq!(quarter("-1", "0"), dbig!(-90));
        assert_eq!(quarter("-0", "-1"), dbig!(-180));
        assert_eq!(row(&neg_inf, &inf), dbig!(-45));
        assert_eq!(row(&neg_inf, &neg_inf), dbig!(-135));
        assert_eq!(row(&inf, x("1").repr()), dbig!(90));
        assert_eq!(row(&neg_inf, x("1").repr()), dbig!(-90));
        assert_eq!(row(x("1").repr(), &neg_inf), dbig!(180));
        assert_eq!(row(x("-1").repr(), &neg_inf), dbig!(-180));
        // the signed-zero rows carry the sign of y; `+0 == −0` compares equal, so they
        // are asserted by sign
        assert!(quarter("-0", "1").repr().is_neg_zero(), "atan2_unit(−0, +x) is −0");
        assert!(row(x("1").repr(), &inf).repr().is_pos_zero(), "atan2_unit(+y, +inf) is +0");
        assert!(row(x("-1").repr(), &inf).repr().is_neg_zero(), "atan2_unit(−y, +inf) is −0");
        assert!(matches!(
            mode_ctx.atan2_unit::<10>(x("0").repr(), x("0").repr(), u, None),
            Err(FpError::OutOfDomain)
        ));

        // u = 0: the signed-zero limits
        assert!(mode_ctx
            .asin_unit::<10>(x("0.5").repr(), 0, None)
            .unwrap()
            .value()
            .repr()
            .significand()
            .is_zero());
        assert!(mode_ctx
            .acos_unit::<10>(x("0.5").repr(), 0, None)
            .unwrap()
            .value()
            .repr()
            .is_pos_zero());

        // domain errors
        assert!(matches!(
            mode_ctx.asin_unit::<10>(x("1.5").repr(), u, None),
            Err(FpError::OutOfDomain)
        ));
        assert!(matches!(
            mode_ctx.acos_unit::<10>(x("-1.5").repr(), u, None),
            Err(FpError::OutOfDomain)
        ));
        // ... and the domain error outranks the u = 0 limit (the limit of a function
        // that is undefined at this x for every u > 0 is not +0)
        assert!(matches!(
            mode_ctx.asin_unit::<10>(x("1.5").repr(), 0, None),
            Err(FpError::OutOfDomain)
        ));
        assert!(matches!(
            mode_ctx.acos_unit::<10>(x("-1.5").repr(), 0, None),
            Err(FpError::OutOfDomain)
        ));
    }

    for &p in &[20usize, 50, 100, 500] {
        check(&Context::<mode::HalfEven>::new(p));
        check(&Context::<mode::Down>::new(p));
    }

    // roundtrip: asin_unit(sin_unit(x)) ≈ x on the degrees scale, for x in the principal
    // range [−90°, 90°] (beyond it asin folds into the range)
    type HF = FBig<mode::HalfEven, 10>;
    let ctx = Context::<mode::HalfEven>::new(50);
    let tol = HF::from_parts(ibig!(1), -40);
    for deg in ["10", "30", "45", "89.9", "90", "-42.7"] {
        let x = HF::from_str(deg).unwrap().with_precision(50).value();
        let s = ctx.sin_unit::<10>(x.repr(), 360, None).unwrap().value();
        let back = ctx.asin_unit::<10>(s.repr(), 360, None).unwrap().value();
        assert!(
            (x.clone() - back).abs_cmp(&tol).is_le(),
            "asin_unit(sin_unit({deg}°)) roundtrip"
        );
    }
}

/// `acos` / `asin` of `1 − m·2^-k` held exactly, under a context much narrower than the
/// argument: at the first working precision `1 − x²` is all rounding error, which used to trip
/// a debug assertion in the ball square root (`x = 1 − 3·2^-77` at 26 bits).
#[test]
fn test_acos_asin_next_to_one_wide_argument() {
    let x = FBig::<mode::HalfAway>::from_parts((IBig::ONE << 77) - IBig::from(3u8), -77);
    let ctx = Context::<mode::HalfAway>::new(26);
    // acos(1 − δ) = √(2δ)·(1 + δ/12 + …) with δ = 3·2^-77
    let acos = ctx.acos(x.repr(), None).unwrap().value();
    let want = (6.0f64).sqrt() * (2.0f64).powf(-38.5);
    assert!((acos.to_f64().value() / want - 1.0).abs() < 1e-7, "acos = {acos:?}");
    let asin = ctx.asin(x.repr(), None).unwrap().value();
    assert!((asin.to_f64().value() - (core::f64::consts::FRAC_PI_2 - want)).abs() < 1e-7);

    // A small sweep against the same function at a precision that holds the argument exactly
    // (so the first attempt already takes the general path), rounded once more.
    for p in [20usize, 26, 50, 100] {
        for k in [p + 10, 2 * p + 1, 3 * p - 1] {
            for m in [1u8, 3, 5, 7] {
                let x = Repr::<2>::new((IBig::ONE << k) - IBig::from(m), -(k as isize));
                let wide = Context::<mode::HalfEven>::new(p + k + 80);
                let narrow = Context::<mode::HalfEven>::new(p);
                let acos = narrow.acos(&x, None).unwrap().value();
                let asin = narrow.asin(&x, None).unwrap().value();
                let acos_wide = wide.acos(&x, None).unwrap().value();
                let asin_wide = wide.asin(&x, None).unwrap().value();
                assert_eq!(acos, acos_wide.with_precision(p).value(), "acos p={p} k={k} m={m}");
                assert_eq!(asin, asin_wide.with_precision(p).value(), "asin p={p} k={k} m={m}");
                // and the mirror image at −1
                let neg = -x.clone();
                let asin_neg = narrow.asin(&neg, None).unwrap().value();
                assert_eq!(asin_neg, -asin, "asin(-x) p={p} k={k} m={m}");
            }
        }
    }
}

/// The fixed π-multiples `atan` / `atan2` return at infinite arguments and on the y axis are
/// rounded once, from a wider π — not derived from an already rounded π (which rounds twice:
/// `atan2(+inf, +inf)` at 10 digits used to be 0.7853981635, `atan(-inf)` under `Up` used to
/// round away from +∞).
#[test]
fn test_atan_atan2_pi_multiples_correctly_rounded() {
    // the reported cases
    let inf = DBig::from_repr(Repr::infinity(), Context::new(10));
    assert_eq!(inf.atan2(&inf).to_string(), "0.7853981634");
    let one = DBig::from_repr(Repr::one(), Context::new(10));
    assert_eq!(inf.atan2(&inf), one.atan2(&one));
    let ninf = FBig::<Up, 2>::from_repr(Repr::neg_infinity(), Context::new(4));
    assert_eq!(ninf.atan(), FBig::<Up, 2>::try_from(-1.5f64).unwrap());
    let pinf = FBig::<Up, 2>::from_repr(Repr::infinity(), Context::new(4));
    assert_eq!(pinf.atan(), FBig::<Up, 2>::try_from(1.625f64).unwrap());
    let inf2 = FBig::<HalfEven, 2>::from_repr(Repr::infinity(), Context::new(1));
    let ninf2 = FBig::<HalfEven, 2>::from_repr(Repr::neg_infinity(), Context::new(1));
    assert_eq!(inf2.atan2(&ninf2), FBig::<HalfEven, 2>::from(2u8));

    // Every special row against k·π/2^s formed exactly from a π that is 64 bits wider, then
    // rounded once under the mode (π is irrational: 64 spare bits settle these fixed cases).
    fn check<R: round::ErrorBounds>(p: usize) {
        let ctx = Context::<R>::new(p);
        let pi = Context::<HalfEven>::new(p + 64).pi::<2>(None).value();
        let want = |num: i32, shift: isize| {
            let exact = Repr::<2>::new(
                pi.repr().significand() * IBig::from(num),
                pi.repr().exponent() - shift,
            );
            FBig::<R, 2>::from_repr(exact, Context::new(0)).with_precision(p)
        };
        let (inf, ninf) = (Repr::<2>::infinity(), Repr::<2>::neg_infinity());
        let (one, mone) = (Repr::<2>::one(), Repr::<2>::neg_one());
        let zero = Repr::<2>::zero();

        assert_eq!(ctx.atan(&inf, None), Ok(want(1, 1)), "atan(+inf), p = {p}");
        assert_eq!(ctx.atan(&ninf, None), Ok(want(-1, 1)), "atan(-inf), p = {p}");
        for (y, x, num, shift) in [
            (&inf, &inf, 1, 2),
            (&inf, &ninf, 3, 2),
            (&ninf, &inf, -1, 2),
            (&ninf, &ninf, -3, 2),
            (&inf, &one, 1, 1),
            (&ninf, &mone, -1, 1),
            (&one, &ninf, 1, 0),
            (&mone, &ninf, -1, 0),
            (&one, &zero, 1, 1),
            (&mone, &zero, -1, 1),
        ] {
            assert_eq!(ctx.atan2(y, x, None), Ok(want(num, shift)), "atan2({y:?}, {x:?}), p = {p}");
        }
        // atan2(±finite, +inf) = ±0, exactly
        assert!(ctx
            .atan2(&one, &inf, None)
            .unwrap()
            .value()
            .repr()
            .is_pos_zero());
        assert!(ctx
            .atan2(&mone, &inf, None)
            .unwrap()
            .value()
            .repr()
            .is_neg_zero());
    }
    for p in [1usize, 2, 4, 20, 50, 100, 500] {
        check::<Zero>(p);
        check::<Away>(p);
        check::<Up>(p);
        check::<Down>(p);
        check::<HalfEven>(p);
        check::<HalfAway>(p);
    }
}

/// Exact results at zero do not need a precision to round to: a zero carrying unlimited
/// precision (`FBig::ZERO`) used to panic with "precision cannot be 0".
#[test]
fn test_exact_results_at_unlimited_precision_zero() {
    type F = FBig<HalfEven, 2>;
    // the unlimited-precision zeros (`try_from(0.0)` counts as one digit since #144)
    for zero in [F::ZERO, -F::ZERO] {
        assert_eq!(zero.precision(), 0);
        assert_eq!(zero.sin(), F::ZERO);
        assert_eq!(zero.cos(), F::ONE);
        assert_eq!(zero.sin_cos(), (F::ZERO, F::ONE));
        assert_eq!(zero.tan(), F::ZERO);
        assert_eq!(zero.asin(), F::ZERO);
        assert_eq!(zero.atan(), F::ZERO);
        assert_eq!(zero.sin_pi(), F::ZERO);
        assert_eq!(zero.cos_pi(), F::ONE);
        assert_eq!(zero.sin_cos_pi(), (F::ZERO, F::ONE));
        assert_eq!(zero.tan_pi(), F::ZERO);
        assert_eq!(zero.sin_unit(360), F::ZERO);
        assert_eq!(zero.cos_unit(360), F::ONE);
        assert_eq!(zero.tan_unit(360), F::ZERO);
        assert_eq!(zero.asin_unit(360), F::ZERO);
        assert_eq!(zero.atan_unit(360), F::ZERO);
    }
    // the sign of zero survives through the odd functions
    let neg_zero = F::try_from(-0.0f64).unwrap();
    assert!(neg_zero.sin().repr().is_neg_zero());
    assert!(neg_zero.tan().repr().is_neg_zero());
    assert!(neg_zero.asin().repr().is_neg_zero());
    assert!(neg_zero.atan().repr().is_neg_zero());
    assert!(neg_zero.sin_pi().repr().is_neg_zero());
    assert!(neg_zero.tan_unit(8).repr().is_neg_zero());
    // acos(1) = 0 is the one exact row of acos
    assert_eq!(F::ONE.acos(), F::ZERO);
}

/// The exact rows of the ×u family need no precision to round to either: `0`, `±1`, and the
/// table ratios (`u/4`, `u/12`, `±1/2`, …) wherever they have a finite expansion. On the
/// unlimited-precision constants `acos_unit` used to panic with "precision cannot be 0" where
/// `acos` returned its exact `0`.
#[test]
fn test_unit_exact_rows_at_unlimited_precision() {
    type F = FBig<HalfEven, 2>;
    let f = |sig: i32, exp: isize| F::from_parts(sig.into(), exp).with_precision(0).value();
    let half = f(1, -1);
    assert_eq!(F::ONE.precision(), 0);
    assert_eq!(half.precision(), 0);

    // inverse functions
    assert_eq!(F::ONE.acos_unit(360), F::ZERO);
    assert_eq!(F::ZERO.acos_unit(360), F::from(90));
    assert_eq!(F::NEG_ONE.acos_unit(360), F::from(180));
    assert_eq!(half.acos_unit(360), F::from(60));
    assert_eq!((-half.clone()).acos_unit(360), F::from(120));
    assert_eq!(F::ONE.asin_unit(360), F::from(90));
    assert_eq!(F::NEG_ONE.asin_unit(360), F::from(-90));
    assert_eq!(half.asin_unit(360), F::from(30));
    assert_eq!(F::ONE.atan_unit(360), F::from(45));
    assert_eq!(F::NEG_ONE.atan_unit(360), F::from(-45));
    assert_eq!(F::INFINITY.atan_unit(360), F::from(90));
    assert_eq!(F::ONE.atan2_unit(&F::ONE, 360), F::from(45));
    assert_eq!(F::ONE.atan2_unit(&F::NEG_ONE, 360), F::from(135));
    assert_eq!(F::ONE.atan2_unit(&F::ZERO, 360), F::from(90));
    assert_eq!(F::ZERO.atan2_unit(&F::NEG_ONE, 360), F::from(180));
    assert_eq!(F::ZERO.atan2_unit(&F::ONE, 360), F::ZERO);
    // a ratio that is a binary fraction: u/4 = 1/4, u/8 = 5/8
    assert_eq!(F::ZERO.acos_unit(1), f(1, -2));
    assert_eq!(F::ONE.atan_unit(5), f(5, -3));

    // forward functions
    assert_eq!(f(90, 0).sin_unit(360), F::ONE);
    assert_eq!(f(270, 0).sin_unit(360), F::NEG_ONE);
    assert_eq!(f(180, 0).sin_unit(360), F::ZERO);
    assert_eq!(f(30, 0).sin_unit(360), half);
    assert_eq!(f(180, 0).cos_unit(360), F::NEG_ONE);
    assert_eq!(f(90, 0).cos_unit(360), F::ZERO);
    assert_eq!(f(120, 0).cos_unit(360), -half.clone());
    assert_eq!(f(90, 0).sin_cos_unit(360), (F::ONE, F::ZERO));
    assert_eq!(f(45, 0).tan_unit(360), F::ONE);
    assert_eq!(f(135, 0).tan_unit(360), F::NEG_ONE);
    assert_eq!(half.sin_pi(), F::ONE);
    assert_eq!(F::ONE.cos_pi(), F::NEG_ONE);
    assert_eq!(f(1, -2).tan_pi(), F::ONE);
    assert_eq!(f(1, -2).tan_pi().precision(), 0);

    // base 10 has the same rows
    assert_eq!(DBig::ONE.acos_unit(360), DBig::ZERO);
    assert_eq!(DBig::ZERO.acos_unit(360), DBig::from(90));
    assert_eq!(DBig::ONE.asin_unit(2), DBig::from_str("0.5").unwrap());
}

/// A row whose ratio has no finite expansion is not exact, and an ordinary argument is not a
/// row at all: both still need a precision.
#[test]
fn test_unit_inexact_at_unlimited_precision_panics() {
    fn panics(f: impl FnOnce() + std::panic::UnwindSafe) -> bool {
        match std::panic::catch_unwind(f) {
            Ok(()) => false,
            Err(e) => e
                .downcast_ref::<&str>()
                .map(|s| s.to_string())
                .or_else(|| e.downcast_ref::<String>().cloned())
                .map_or(false, |s| s.contains("precision cannot be 0")),
        }
    }
    type F = FBig<HalfEven, 2>;
    type F3 = FBig<HalfEven, 3>;
    // 1/4 and 1/2 in base 3, 1/3 in base 2
    assert!(panics(|| drop(F3::ZERO.acos_unit(1))));
    assert!(panics(|| drop(F3::ONE.asin_unit(2))));
    let half = F::from_parts(1.into(), -1).with_precision(0).value();
    assert!(panics(|| drop(half.asin_unit(4))));
    // sin(1°), acos_unit(1/4)
    assert!(panics(|| drop(F::ONE.sin_unit(360))));
    assert!(panics(|| drop(F::ONE.tan_unit(360))));
    let quarter = F::from_parts(1.into(), -2).with_precision(0).value();
    assert!(panics(|| drop(quarter.acos_unit(360))));
    assert!(panics(|| drop(
        F::from_parts(3.into(), 0)
            .with_precision(0)
            .value()
            .atan_unit(360)
    )));
}

/// An argument within ~1e-24 of a multiple of π that carries more digits than the context:
/// the reduced argument cancels onto a zero midpoint at the first working precision, and its
/// radius used to be dropped — `sin` returned an exact `0` (π to 77 bits at 26 bits, 10π to 79
/// digits at 28 digits).
#[test]
fn test_sin_next_to_multiple_of_pi_is_not_zero() {
    // x = π rounded to 77 bits; sin(x) = sin(π − x) = (π − x)·(1 − O(1e-47))
    let m: IBig = "118686014801135580649625".parse().unwrap();
    let x = Repr::<2>::new(m, -75);
    let up = Context::<Up>::new(26).sin(&x, None).unwrap();
    assert_eq!(up, Inexact(FBig::from_parts(IBig::from(-27096191), -102), NoOp));

    fn check<R: round::ErrorBounds>(x: &Repr<2>, p: usize) {
        // oracle: π − x from a 400-bit π, exact subtraction, one rounding under the mode
        let pi = Context::<HalfEven>::new(400).pi::<2>(None).value();
        let exact = pi.with_precision(0).value() - FBig::from_repr(x.clone(), Context::new(0));
        let want = FBig::<R, 2>::from_repr(exact.into_repr(), Context::new(0)).with_precision(p);
        assert_eq!(Context::<R>::new(p).sin(x, None), Ok(want), "sin, p = {p}");
        // the other entry points share the reduction
        let (s, c) = Context::<R>::new(p).sin_cos(x, None);
        assert_eq!(s.unwrap().value(), Context::<R>::new(p).sin(x, None).unwrap().value());
        assert_eq!(c.unwrap().value(), Context::<R>::new(p).cos(x, None).unwrap().value());
        let t = Context::<R>::new(p).tan(x, None).unwrap().value();
        assert!(!t.repr().significand().is_zero(), "tan, p = {p}");
    }
    for p in [20usize, 26, 50, 53, 100] {
        check::<Up>(&x, p);
        check::<Down>(&x, p);
        check::<HalfEven>(&x, p);
        check::<Zero>(&x, p);
    }

    // base 10: 10π rounded to 79 digits
    let xd = DBig::from_str(
        "31.41592653589793238462643383279502884197169399375105820974944592307816406286209",
    )
    .unwrap();
    let r28 = Context::<Up>::new(28).sin(xd.repr(), None).unwrap().value();
    let r40 = Context::<Up>::new(40).sin(xd.repr(), None).unwrap().value();
    assert!(!r28.repr().significand().is_zero());
    // the 28-digit result is the 40-digit one rounded up once more
    assert_eq!(r28, r40.with_precision(28).value());
}

/// `cos(x) < 1` and `|sin(x)| < |x|` for every nonzero `x`: the result of a small argument is
/// never `Exact`, even when the working precision cannot tell it from `1` or `x`.
#[test]
fn test_sin_cos_small_argument_is_inexact() {
    type F = FBig<HalfEven, 2>;
    for (sig, exp) in [(5, -29), (1, -40), (1, -10), (1, -1)] {
        let x = Repr::<2>::new(IBig::from(sig), exp);
        for p in 1..=4 {
            let ctx = Context::<HalfEven>::new(p);
            let (s, c) = ctx.sin_cos(&x, None);
            for r in [ctx.sin(&x, None), ctx.cos(&x, None), s, c] {
                assert!(matches!(r, Ok(Inexact(..))), "{sig}·2^{exp} at {p} bits: {r:?}");
            }
        }
    }
    for (sig, exp) in [(1, -40), (5, -29)] {
        let x = Repr::<2>::new(IBig::from(sig), exp);
        for p in 1..=3 {
            let ctx = Context::<HalfEven>::new(p);
            assert_eq!(ctx.cos(&x, None), Ok(Inexact(F::ONE, AddOne)));
            assert_eq!(ctx.sin_cos(&x, None).1, Ok(Inexact(F::ONE, AddOne)));
        }
        // where x is representable, sin(x) rounds back up to it
        for p in 3..=4 {
            let want = F::from_parts(sig.into(), exp);
            assert_eq!(Context::<HalfEven>::new(p).sin(&x, None), Ok(Inexact(want, AddOne)));
        }
    }
    // 5·2^-29 = 101b·2^-29 at 1 bit: sin(x) is just below x, which truncates to 100b
    let x = Repr::<2>::new(IBig::from(5), -29);
    assert_eq!(
        Context::<HalfEven>::new(1).sin(&x, None),
        Ok(Inexact(F::from_parts(1.into(), -27), NoOp))
    );
}

/// A tiny argument under a directed mode: `sin(x)` is the float just inside `x` and `cos(x)`
/// the float just below `1`, decided without raising the working precision to `2·|log2 x|`
/// bits (which took seconds at `2^-1000000` and cannot finish at all further down).
#[test]
fn test_sin_cos_tiny_argument_directed() {
    let p = 53usize;
    let ones = (IBig::ONE << p) - IBig::ONE;
    for e in [
        -1000isize,
        -1_000_000,
        isize::MIN / 4,
        -(isize::MAX / 2) - 10,
    ] {
        let x = Repr::<2>::new(IBig::ONE, e);
        // the float just inside ±x: all ones, one binade down
        fn just_inside<R: round::Round>(ones: &IBig, neg: bool, exp: isize) -> FBig<R, 2> {
            FBig::from_parts(if neg { -ones.clone() } else { ones.clone() }, exp)
        }
        let inside = e - p as isize;
        let down = Context::<Down>::new(p);
        let up = Context::<Up>::new(p);
        assert_eq!(
            down.sin(&x, None),
            Ok(Inexact(just_inside(&ones, false, inside), NoOp)),
            "e = {e}"
        );
        assert_eq!(up.sin(&x, None), Ok(Inexact(FBig::from_parts(1.into(), e), AddOne)));
        assert_eq!(up.sin(&-x.clone(), None), Ok(Inexact(just_inside(&ones, true, inside), NoOp)));
        assert_eq!(
            down.sin(&-x.clone(), None),
            Ok(Inexact(FBig::from_parts((-1).into(), e), SubOne))
        );
        assert_eq!(up.cos(&x, None), Ok(Inexact(FBig::ONE, AddOne)));
        assert_eq!(
            down.cos(&x, None),
            Ok(Inexact(FBig::from_parts(ones.clone(), -(p as isize)), NoOp))
        );
        let (s, c) = down.sin_cos(&x, None);
        assert_eq!((s, c), (down.sin(&x, None), down.cos(&x, None)));
        // tan and asin move away from zero, atan towards it
        assert_eq!(down.tan(&x, None), Ok(Inexact(FBig::from_parts(1.into(), e), NoOp)));
        assert_eq!(down.asin(&x, None), Ok(Inexact(FBig::from_parts(1.into(), e), NoOp)));
        assert_eq!(down.atan(&x, None), Ok(Inexact(just_inside(&ones, false, inside), NoOp)));
        // atan2 with a power of the base for x is the same atan
        let four = Repr::<2>::new(IBig::ONE, 2);
        let quarter = Repr::<2>::new(IBig::ONE, e - 2);
        assert_eq!(down.atan2(&x, &four, None), down.atan(&quarter, None));
    }
}

/// A finite argument whose exponent is in the lower half of the `isize` range: `x²` is not
/// representable there, and the series kernels used to report its underflow as the result
/// (`cos`, `sin`, `tan`, `atan`, `asin` and `acos` all returned 0).
#[test]
fn test_trig_argument_with_exponent_near_half_isize_min() {
    let one = DBig::ONE.with_precision(10).value();
    let half_pi = DBig::ZERO.with_precision(10).value().acos();
    assert_eq!(half_pi.to_string(), "1.570796327");
    for e in [isize::MIN / 4, -(isize::MAX / 2) - 10, isize::MIN + 100] {
        for m in [1i64, -1, 123456789] {
            let x = DBig::from_parts(IBig::from(m), e)
                .with_precision(10)
                .value();
            assert_eq!(x.cos(), one, "cos({m}e{e})");
            assert_eq!(x.sin(), x, "sin({m}e{e})");
            assert_eq!(x.sin_cos(), (x.clone(), one.clone()));
            assert_eq!(x.tan(), x, "tan({m}e{e})");
            assert_eq!(x.atan(), x, "atan({m}e{e})");
            assert_eq!(x.asin(), x, "asin({m}e{e})");
            assert_eq!(x.acos(), half_pi, "acos({m}e{e})");
            assert_eq!(x.atan2(&one), x, "atan2({m}e{e}, 1)");
            // the ×u family: cos is 1, acos a quarter turn, and sin / tan / asin / atan scale
            // the argument by 2π/u or u/(2π) — the same digits as for an ordinary exponent
            assert_eq!(x.cos_unit(360), one, "cos_unit({m}e{e})");
            assert_eq!(x.acos_unit(360), DBig::from(90), "acos_unit({m}e{e})");
            let y = DBig::from_parts(IBig::from(m), -50)
                .with_precision(10)
                .value();
            let shift = e + 50;
            let scaled = |r: DBig| {
                let (sig, exp) = r.into_repr().into_parts();
                DBig::from_parts(sig, exp + shift)
            };
            assert_eq!(x.sin_unit(360), scaled(y.sin_unit(360)), "sin_unit({m}e{e})");
            assert_eq!(x.tan_unit(360), scaled(y.tan_unit(360)), "tan_unit({m}e{e})");
            assert_eq!(x.asin_unit(360), scaled(y.asin_unit(360)), "asin_unit({m}e{e})");
            assert_eq!(x.atan_unit(360), scaled(y.atan_unit(360)), "atan_unit({m}e{e})");
        }
    }
}

/// Right at the bottom of the exponent range the neighbours of `x` have no representable last
/// place, so the functions that return `x ± tiny` report an underflow (promptly, under every
/// mode) while `cos` is still the float next to 1.
#[test]
fn test_trig_argument_at_bottom_of_exponent_range() {
    let x = Repr::<2>::new(IBig::ONE, isize::MIN + 10);
    let neg = -x.clone();
    let down = Context::<Down>::new(53);
    let even = Context::<HalfEven>::new(53);
    assert_eq!(down.sin(&x, None), Err(FpError::Underflow(Sign::Positive)));
    assert_eq!(even.sin(&neg, None), Err(FpError::Underflow(Sign::Negative)));
    assert_eq!(down.tan(&x, None), Err(FpError::Underflow(Sign::Positive)));
    assert_eq!(down.asin(&neg, None), Err(FpError::Underflow(Sign::Negative)));
    assert_eq!(even.atan(&x, None), Err(FpError::Underflow(Sign::Positive)));
    assert_eq!(even.cos(&x, None), Ok(Inexact(FBig::ONE, AddOne)));
    let (s, c) = down.sin_cos(&x, None);
    assert_eq!(s, Err(FpError::Underflow(Sign::Positive)));
    assert!(matches!(c, Ok(Inexact(_, NoOp))));
}

/// The inverse ×u functions next to an axis: the angle is an exactly representable quarter
/// turn displaced by an amount far below the precision, on a known side. `acos_unit(2^-52, 3)`
/// at 1 bit is `0.75 − tiny` — below the midpoint of 0.5 and 1 — and used to come back as 1;
/// at 2 bits it is 0.75, but not exactly.
#[test]
fn test_inverse_unit_next_to_quarter_turn() {
    type F = FBig<HalfEven, 2>;
    for k in [10isize, 30, 52, 100, 1_000_000] {
        let x = Repr::<2>::new(IBig::ONE, -k);
        let (half, three_q) = (F::from_parts(1.into(), -1), F::from_parts(3.into(), -2));
        let one_bit = Context::<HalfEven>::new(1);
        let two_bits = Context::<HalfEven>::new(2);
        assert_eq!(one_bit.acos_unit(&x, 3, None), Ok(Inexact(half, NoOp)), "k = {k}");
        assert_eq!(two_bits.acos_unit(&x, 3, None), Ok(Inexact(three_q.clone(), AddOne)));
        // a negative argument sits just above 0.75
        let neg = -x;
        assert_eq!(one_bit.acos_unit(&neg, 3, None), Ok(Inexact(F::ONE, AddOne)));
        assert_eq!(two_bits.acos_unit(&neg, 3, None), Ok(Inexact(three_q, NoOp)));
    }

    // degrees, 10 digits, rounding down: just below / just above the axis
    let d = |s: &str| {
        FBig::<Down, 10>::from_str(s)
            .unwrap()
            .with_precision(10)
            .value()
    };
    let below_90 = d("89.99999999");
    for tiny in ["1e-30", "1e-1000000"] {
        assert_eq!(d(tiny).acos_unit(360), below_90);
        assert_eq!(d(&format!("-{tiny}")).acos_unit(360), d("90"));
        // atan2_unit: next to the y axis, and next to the negative x axis
        assert_eq!(d("1").atan2_unit(&d(tiny), 360), below_90);
        assert_eq!(d("1").atan2_unit(&d(&format!("-{tiny}")), 360), d("90"));
        assert_eq!(d("-1").atan2_unit(&d(tiny), 360), d("-90"));
        assert_eq!(d("-1").atan2_unit(&d(&format!("-{tiny}")), 360), d("-90.00000001"));
        assert_eq!(d(tiny).atan2_unit(&d("-1"), 360), d("179.9999999"));
        assert_eq!(d(&format!("-{tiny}")).atan2_unit(&d("-1"), 360), d("-180"));
    }
    for huge in ["1e30", "1e1000000"] {
        assert_eq!(d(huge).atan_unit(360), below_90);
        assert_eq!(d(&format!("-{huge}")).atan_unit(360), d("-90"));
    }
    // in an odd base a quarter turn of 2 has no finite expansion: nothing to hug, the Ziv
    // loop settles it — and the result is the plain rounding of 1/2
    let x = FBig::<HalfEven, 3>::from_parts(1.into(), -40)
        .with_precision(10)
        .value();
    let half = FBig::<HalfEven, 3>::ONE.with_precision(10).value() / 2;
    assert_eq!(x.acos_unit(2), half);
}

/// In an odd base every half-integer is the midpoint of two neighbouring floats (`1/2` is
/// `0.111…` in base 3), so an inverse ×u function next to an axis whose angle is a half-integer
/// is a near-tie under the round-to-nearest modes. The loop used to run forever once the
/// result was within `3^-129` ulps of the midpoint (`acos_unit(3^-140, 2)`; `3^-130` worked):
/// the half-ulp bound of an odd base is cut off there.
#[test]
fn test_inverse_unit_next_to_half_in_odd_base() {
    // the two neighbours of `q = k/2` (k odd) at `p` digits: (B^p ∓ 1)/2 · B^(e − p) for a
    // `q` whose leading digit has exponent `e − 1`
    fn neighbours<R: round::Round, const B: Word>(k: u32, p: usize) -> (FBig<R, B>, FBig<R, B>) {
        // k/2 = (k·B^s ∓ 1)/2 · B^-s, with s chosen so the significand has exactly p digits
        let base = IBig::from(B);
        let mut s = 0usize;
        while (IBig::from(k) * base.pow(s) - IBig::ONE) / IBig::from(2) < base.pow(p - 1) {
            s += 1;
        }
        let lo: IBig = (IBig::from(k) * base.pow(s) - IBig::ONE) / IBig::from(2);
        let exp = -(s as isize);
        (FBig::from_parts(lo.clone(), exp), FBig::from_parts(lo + IBig::ONE, exp))
    }
    fn check<R: round::ErrorBounds, const B: Word>(u: usize, p: usize, k: isize) {
        let ctx = Context::<R>::new(p);
        let (lo, hi) = neighbours::<R, B>(u as u32 / 2, p);
        let tiny = Repr::<B>::new(IBig::ONE, -k);
        let huge = Repr::<B>::new(IBig::ONE, k);
        let one = Repr::<B>::one();
        let tag = format!("base {B}, u = {u}, p = {p}, k = {k}");
        // u/4 − δ: the lower neighbour, a plain truncation
        let below = Ok(Inexact(lo.clone(), NoOp));
        // u/4 + δ: the upper neighbour
        let above = Ok(Inexact(hi.clone(), AddOne));
        assert_eq!(ctx.acos_unit(&tiny, u, None), below, "acos_unit, {tag}");
        assert_eq!(ctx.acos_unit(&-tiny.clone(), u, None), above, "acos_unit(-), {tag}");
        assert_eq!(ctx.atan_unit(&huge, u, None), below, "atan_unit, {tag}");
        assert_eq!(
            ctx.atan_unit(&-huge.clone(), u, None),
            Ok(Inexact(-lo.clone(), NoOp)),
            "atan_unit(-), {tag}"
        );
        assert_eq!(ctx.atan2_unit(&one, &tiny, u, None), below, "atan2_unit, {tag}");
        assert_eq!(ctx.atan2_unit(&one, &-tiny.clone(), u, None), above, "atan2_unit(-x), {tag}");
        assert_eq!(
            ctx.atan2_unit(&-one.clone(), &-tiny, u, None),
            Ok(Inexact(-hi, SubOne)),
            "atan2_unit(-y, -x), {tag}"
        );
    }
    // 10 is below the shortcut's reach (the loop decides), 140 is the reported case, and the
    // rest could never be reached by raising the working precision
    for k in [10isize, 16, 40, 130, 140, 1000, 1_000_000, isize::MAX / 4] {
        for p in [1usize, 10, 20, 50] {
            if k < p as isize + 6 {
                continue; // the displacement is not below the last place
            }
            check::<HalfEven, 3>(2, p, k); // next to 1/2
            check::<HalfAway, 3>(2, p, k);
            check::<HalfEven, 3>(6, p, k); // next to 3/2
            check::<HalfEven, 5>(2, p, k);
            check::<HalfAway, 7>(10, p, k); // next to 5/2
        }
    }

    // A quarter that is not a half-integer (1/4 in base 3 is 0.0202…) is no rounding boundary
    // at all: the result is the plain rounding of the quarter under every mode.
    fn check_plain<R: round::ErrorBounds>(p: usize, k: isize) {
        let ctx = Context::<R>::new(p);
        let quarter = ctx
            .div(&Repr::<3>::one(), &Repr::<3>::new(4.into(), 0))
            .unwrap()
            .value();
        let tiny = Repr::<3>::new(IBig::ONE, -k);
        assert_eq!(ctx.acos_unit(&tiny, 1, None).unwrap().value(), quarter, "p = {p}, k = {k}");
        assert_eq!(ctx.acos_unit(&-tiny, 1, None).unwrap().value(), quarter, "p = {p}, k = {k}");
    }
    for k in [60isize, 140, 1_000_000] {
        for p in [10usize, 20, 50] {
            check_plain::<HalfEven>(p, k);
            check_plain::<Up>(p, k);
            check_plain::<Down>(p, k);
        }
    }

    // the directed modes never saw a boundary at 1/2
    let tiny = Repr::<3>::new(IBig::ONE, -140);
    let (lo, _) = neighbours::<Down, 3>(1, 10);
    let down = Context::<Down>::new(10);
    assert_eq!(down.acos_unit(&tiny, 2, None), Ok(Inexact(lo.clone(), NoOp)));
    assert_eq!(down.acos_unit(&-tiny.clone(), 2, None), Ok(Inexact(lo, NoOp)));
    let (_, hi) = neighbours::<Up, 3>(1, 10);
    assert_eq!(Context::<Up>::new(10).acos_unit(&tiny, 2, None), Ok(Inexact(hi, AddOne)));
}

/// `atan2_unit` on the four diagonals: the angle is `±u/8` / `±3u/8` with the sign of `y`
/// and the quadrant of `x` (the two negative-`y` diagonals used to be swapped).
#[test]
fn test_atan2_unit_diagonals() {
    let d = |s: &str| DBig::from_str(s).unwrap();
    for (y, x, want) in [
        ("1.000", "1.000", 45),
        ("1.000", "-1.000", 135),
        ("-1.000", "1.000", -45),
        ("-1.000", "-1.000", -135),
        ("-2.50", "2.50", -45),
        ("-2.50", "-2.50", -135),
    ] {
        assert_eq!(d(y).atan2_unit(&d(x), 360), DBig::from(want), "atan2_unit({y}, {x}, 360)");
    }
    // the same rows in base 2, where k/8 is exact: u = 8 gives the octant index itself
    type F = FBig<HalfEven, 2>;
    for p in [20usize, 50, 100, 500] {
        let f = |v: i32| F::from(v).with_precision(p).value();
        for (y, x, want) in [(3, 3, 1), (3, -3, 3), (-3, 3, -1), (-3, -3, -3)] {
            assert_eq!(f(y).atan2_unit(&f(x), 8), F::from(want), "p = {p}, ({y}, {x})");
            // and the radian atan2 agrees on the sign
            assert_eq!(f(y).atan2(&f(x)).sign(), f(want).sign());
        }
    }
}

/// The `±1/2` exact row of `asin_unit` / `acos_unit` is matched exactly. In an odd base `1/2`
/// is not representable, and arguments such as 2/3 (base 3) or 2/5 (base 5) used to be
/// mistaken for it (a rounded `1/2` constant was compared instead).
#[test]
fn test_asin_acos_unit_half_row_is_exact() {
    fn check<R: round::ErrorBounds, const B: Word>(sig: i32, exp: isize) {
        let xf = sig as f64 * (B as f64).powi(exp as i32);
        for p in [10usize, 20, 50] {
            let x = FBig::<R, B>::from_parts(sig.into(), exp)
                .with_precision(p)
                .value();
            let a = x.asin_unit(360).to_f64().value();
            let c = x.acos_unit(360).to_f64().value();
            let (ea, ec) = (xf.asin().to_degrees(), xf.acos().to_degrees());
            // 10 base-B digits carry at least 10·log2(3) > 15 bits
            assert!((a - ea).abs() < 1e-2, "asin_unit({sig}·{B}^{exp}) = {a}, expected {ea}");
            assert!((c - ec).abs() < 1e-2, "acos_unit({sig}·{B}^{exp}) = {c}, expected {ec}");
        }
    }
    check::<HalfEven, 3>(2, -1); // 2/3
    check::<HalfEven, 3>(-2, -1);
    check::<HalfEven, 3>(7, -2); // 7/9
    check::<Down, 3>(1, -1); // 1/3
    check::<HalfEven, 5>(2, -1); // 2/5
    check::<Down, 5>(3, -1); // 3/5
    check::<HalfEven, 7>(3, -1);
    check::<HalfAway, 7>(4, -1);

    // the genuine 1/2 keeps resolving exactly in the even bases, whatever its spelling
    let half = DBig::from_str("0.5000").unwrap();
    assert_eq!(half.asin_unit(360), DBig::from(30));
    assert_eq!(half.acos_unit(360), DBig::from(60));
    assert_eq!((-half.clone()).asin_unit(360), DBig::from(-30));
    assert_eq!((-half).acos_unit(360), DBig::from(120));
    type F = FBig<HalfEven, 2>;
    for p in [20usize, 50, 100, 500] {
        let half = F::from_parts(1.into(), -1).with_precision(p).value();
        assert_eq!(half.asin_unit(12), F::ONE);
        assert_eq!(half.acos_unit(12), F::from(2));
        // a neighbour of 1/2 is not on the row
        let near = F::from_parts((IBig::ONE << (p - 1)) + IBig::ONE, -(p as isize))
            .with_precision(p)
            .value();
        assert!(near.asin_unit(12) > F::ONE);
        assert!(near.acos_unit(12) < F::from(2));
    }
}

/// `atan(x)` of a huge `|x|` is `±(π/2 − 1/|x|)` — the rounded `±π/2`, like `atan(±inf)`. Its
/// reciprocal series cubes `1/x`, which underflows once the exponent passes a third of the
/// range: `atan(3e3074457345618258583)` was `Err(Underflow)` (`0` through `FBig::atan`) where
/// one less in the exponent gave 1.570796327. `atan2` of a huge or tiny ratio shares the path.
#[test]
fn test_atan_of_huge_argument() {
    let ctx = Context::<HalfAway>::new(10);
    let half_pi = DBig::from_str("1.570796327").unwrap();
    for e in [
        isize::MAX / 3 - 20,
        isize::MAX / 3 - 19,
        isize::MAX / 2 + 10,
        isize::MAX - 100,
    ] {
        let x = Repr::<10>::new(3.into(), e);
        assert_eq!(ctx.atan(&x, None).unwrap().value(), half_pi, "atan(3e{e})");
        assert_eq!(ctx.atan(&-x.clone(), None).unwrap().value(), -half_pi.clone());
        assert_eq!(ctx.atan_unit(&x, 4, None).unwrap().value(), DBig::ONE);
        let f = DBig::from_parts(3.into(), e).with_precision(10).value();
        assert_eq!(f.atan(), half_pi);
    }
    for e in [-(isize::MAX / 3), -(isize::MAX / 3) - 1, isize::MIN + 100] {
        let x = Repr::<10>::new(3.into(), e);
        let one = Repr::<10>::one();
        assert_eq!(ctx.atan2(&one, &x, None).unwrap().value(), half_pi, "atan2(1, 3e{e})");
        assert_eq!(ctx.atan2(&-one, &x, None).unwrap().value(), -half_pi.clone());
        let f = DBig::from_parts(3.into(), e).with_precision(10).value();
        assert_eq!(DBig::ONE.with_precision(10).value().atan2(&f), half_pi);
    }

    // Every mode and precision: the same value and flag as at infinity. (π/2 is irrational,
    // so a displacement this small never crosses a rounding boundary.)
    fn check<R: round::ErrorBounds>(p: usize) {
        let ctx = Context::<R>::new(p);
        let pos = ctx.atan(&Repr::<2>::infinity(), None);
        let neg = ctx.atan(&Repr::<2>::neg_infinity(), None);
        assert!(matches!(pos, Ok(Inexact(..))));
        let one = Repr::<2>::one();
        for e in [
            1000isize,
            1_000_000,
            isize::MAX / 3 + 1,
            isize::MAX / 2 + 10,
            isize::MAX - 100,
        ] {
            let x = Repr::<2>::new(3.into(), e);
            assert_eq!(ctx.atan(&x, None), pos, "atan, p = {p}, e = {e}");
            assert_eq!(ctx.atan(&-x.clone(), None), neg, "atan(-), p = {p}, e = {e}");
            // a ratio of that size, on either side of the y axis
            let tiny = Repr::<2>::new(3.into(), -e);
            assert_eq!(ctx.atan2(&one, &tiny, None), pos, "atan2, p = {p}, e = {e}");
            assert_eq!(ctx.atan2(&one, &-tiny.clone(), None), pos);
            assert_eq!(ctx.atan2(&-one.clone(), &tiny, None), neg);
            assert_eq!(ctx.atan2(&-one.clone(), &-tiny, None), neg);
        }
        // a ratio beyond the exponent range in either direction
        let big = Repr::<2>::new(3.into(), isize::MAX / 2 + 10);
        let small = Repr::<2>::new(5.into(), -(isize::MAX / 2) - 10);
        assert_eq!(ctx.atan2(&big, &small, None), pos, "p = {p}");
        assert_eq!(ctx.atan2(&big, &-small.clone(), None), pos);
        assert_eq!(ctx.atan2(&-big.clone(), &small, None), neg);
        // next to the positive x axis the angle is the ratio itself, which underflows; next
        // to the negative one it is ±π
        assert_eq!(ctx.atan2(&small, &big, None), Err(FpError::Underflow(Sign::Positive)));
        assert_eq!(ctx.atan2(&-small.clone(), &big, None), Err(FpError::Underflow(Sign::Negative)));
        let pi = ctx.pi::<2>(None);
        assert_eq!(ctx.atan2(&small, &-big.clone(), None), Ok(pi), "p = {p}");
        // −π, rounded once under the mode from a wider π
        let wide = Context::<HalfEven>::new(p + 100).pi::<2>(None).value();
        let neg_pi = (-wide).with_rounding::<R>().with_precision(p);
        assert_eq!(ctx.atan2(&-small, &-big, None), Ok(neg_pi), "p = {p}");
    }
    for p in [20usize, 50, 100, 500] {
        check::<HalfEven>(p);
        check::<Up>(p);
        check::<Down>(p);
        check::<Zero>(p);
    }
}

/// `sin`/`tan` of `2π·x/u` and `asin`/`atan` scaled by `u/(2π)` are a constant times `x` for a
/// tiny `x`, so near the bottom of the exponent range the result is the same significand as
/// for an ordinary tiny `x`, at the exponent of the argument — or an underflow *with the sign
/// of the result* once that leaves the range. They used to form the product at the working
/// precision: an `x` within that many places of the bottom reported an underflow for a
/// representable result, and `sin_pi` / `tan_pi` computed on `|x|` reported it as positive
/// for a negative `x` (`FBig<Up>::sin_pi` then returned a positive number).
#[test]
fn test_unit_functions_at_bottom_of_exponent_range() {
    // the reported inputs: -2^(isize::MIN + k) at 10 bits; π·2^k = 201·2^(k − 6) there
    let ctx = Context::<HalfEven>::new(10);
    for off in [1isize, 2, 6, 7, 100, 1000] {
        for sign in [1, -1] {
            let x = Repr::<2>::new(IBig::from(sign), isize::MIN + off);
            let want = if off <= 6 {
                Err(FpError::Underflow(x.sign()))
            } else {
                let v = FBig::from_parts(IBig::from(201 * sign), isize::MIN + off - 6);
                Ok(Inexact(v, NoOp))
            };
            assert_eq!(ctx.sin_pi(&x, None), want, "sin_pi, off = {off}, sign = {sign}");
            assert_eq!(ctx.tan_pi(&x, None), want, "tan_pi, off = {off}, sign = {sign}");
            assert_eq!(ctx.sin_cos_pi(&x, None).0, want, "sin_cos_pi, off = {off}");
        }
    }
    // rounding a negative underflow up gives -0, never a positive number
    for off in [1isize, 100] {
        let x =
            FBig::<Up>::from_repr(Repr::new(IBig::from(-1), isize::MIN + off), Context::new(10));
        for v in [x.sin_pi(), x.tan_pi(), x.sin_unit(360), x.tan_unit(360)] {
            assert!(v.sign() == Sign::Negative, "off = {off}: {v:?}");
        }
    }

    // Against the same significand at an ordinary tiny exponent (where the function is the
    // same multiple of its argument to 4000 bits), on both sides of the exponent where the
    // direct scaling takes over.
    fn check<R: round::ErrorBounds>(p: usize) {
        let ctx = Context::<R>::new(p);
        let moved = |r: dashu_float::FpResult<FBig<R, 2>>, by: isize| {
            r.map(|a| {
                a.map(|v| {
                    let (sig, exp) = v.into_repr().into_parts();
                    FBig::<R, 2>::from_parts(sig, exp + by)
                })
            })
        };
        for e in [
            isize::MIN + 2 * p as isize + 100,
            isize::MIN + 3000,
            isize::MIN / 2,
            isize::MIN / 4 - 10,
            isize::MIN / 4 + 10,
        ] {
            for m in [1i32, -1, 12345, -7] {
                let x = Repr::<2>::new(IBig::from(m), e);
                let x0 = Repr::<2>::new(IBig::from(m), -2000);
                let by = e + 2000;
                for u in [2usize, 7, 360] {
                    let tag = format!("p = {p}, {m}·2^{e}, u = {u}");
                    assert_eq!(
                        ctx.sin_unit(&x, u, None),
                        moved(ctx.sin_unit(&x0, u, None), by),
                        "sin_unit, {tag}"
                    );
                    assert_eq!(
                        ctx.tan_unit(&x, u, None),
                        moved(ctx.tan_unit(&x0, u, None), by),
                        "tan_unit, {tag}"
                    );
                    assert_eq!(
                        ctx.asin_unit(&x, u, None),
                        moved(ctx.asin_unit(&x0, u, None), by),
                        "asin_unit, {tag}"
                    );
                    assert_eq!(
                        ctx.atan_unit(&x, u, None),
                        moved(ctx.atan_unit(&x0, u, None), by),
                        "atan_unit, {tag}"
                    );
                }
            }
        }
        // out of range: the sign of the result
        for m in [3i32, -3] {
            let x = Repr::<2>::new(IBig::from(m), isize::MIN + 1);
            let under = Err(FpError::Underflow(x.sign()));
            assert_eq!(ctx.sin_unit(&x, 360, None), under, "p = {p}");
            assert_eq!(ctx.tan_unit(&x, 360, None), under, "p = {p}");
            assert_eq!(ctx.asin_unit(&x, 2, None), under, "p = {p}");
            assert_eq!(ctx.atan_unit(&x, 2, None), under, "p = {p}");
        }
    }
    for p in [20usize, 50, 100, 500] {
        check::<HalfEven>(p);
        check::<Up>(p);
        check::<Down>(p);
        check::<Zero>(p);
    }
}

/// Next to an extremum the ×u sine and cosine are `±(1 − δ)` with `δ` of the order of the
/// squared distance — never exactly `±1`. With an argument that carries more places than the
/// context the approximation was exactly `±1` at the working precision and its `Exact` flag
/// was passed on: `cos_pi(2 − 10⁻⁴⁰)` and `sin_pi(0.5 + 10⁻⁴⁰)` at 10 places were `Exact(1)`
/// although `cos_pi(10⁻⁴⁰)` was `Inexact(1, AddOne)`.
#[test]
fn test_unit_next_to_extremum_is_inexact() {
    type D = FBig<HalfEven, 10>;
    let d = |s: &str| D::from_str(s).unwrap();
    let ctx = Context::<HalfEven>::new(10);
    let tiny = d("0.0000000000000000000000000000000000000001");
    let near_two = d("1.9999999999999999999999999999999999999999");
    let near_half = d("0.5000000000000000000000000000000000000001");
    let near_one = d("1.0000000000000000000000000000000000000001");
    let one_up = Ok(Inexact(D::ONE, AddOne));
    let neg_one_up = Ok(Inexact(D::NEG_ONE, SubOne));
    assert_eq!(ctx.cos_pi(tiny.repr(), None), one_up);
    assert_eq!(ctx.cos_pi(near_two.repr(), None), one_up);
    assert_eq!(ctx.sin_pi(near_half.repr(), None), one_up);
    assert_eq!(ctx.cos_pi(near_one.repr(), None), neg_one_up);
    assert_eq!(ctx.sin_pi((-near_half.clone()).repr(), None), neg_one_up);
    assert_eq!(ctx.sin_cos_pi(near_two.repr(), None).1, one_up);
    assert_eq!(ctx.sin_cos_pi(near_half.repr(), None).0, one_up);
    let (s, c) = ctx.sin_cos_pi(near_half.repr(), None);
    assert_eq!((s, c.clone()), (one_up.clone(), ctx.cos_pi(near_half.repr(), None)));
    assert!(matches!(c, Ok(Inexact(..))));
    // base 2: 2^64 − 1 in units of 2^63 is one unit short of two turns
    #[cfg(target_pointer_width = "64")]
    {
        let x = FBig::<HalfEven, 2>::from((1u128 << 64) - 1);
        assert_eq!(
            ctx.cos_unit(x.repr(), 1usize << 63, None),
            Ok(Inexact(FBig::<HalfEven, 2>::ONE, AddOne))
        );
    }
    // towards zero the value is the float just inside ±1
    let down = Context::<Down>::new(10);
    let nines = FBig::<Down, 10>::from_str("0.9999999999").unwrap();
    assert_eq!(down.cos_pi(near_two.repr(), None), Ok(Inexact(nines.clone(), NoOp)));
    assert_eq!(down.sin_pi(near_half.repr(), None), Ok(Inexact(nines, NoOp)));

    // Every quadrant, mode and precision, at three distances `2^-j` from the extremum: just
    // close enough for the result to round like `±(1 − tiny)` (the loop decides), and far
    // closer (rounded directly). The result is `±(1 − δ)` with `0 < δ < 2^(5 − 2j)`, below a
    // quarter of the last place, so it rounds like the exact `±(1 − 2^-(p + 5))`.
    fn check<R: round::ErrorBounds>(p: usize) {
        let ctx = Context::<R>::new(p);
        let hug = |negative: bool| {
            let sig = (IBig::ONE << (p + 5)) - IBig::ONE;
            let sig = if negative { -sig } else { sig };
            Ok(FBig::<R, 2>::from_parts(sig, -(p as isize) - 5).with_precision(p))
        };
        for j in [p / 2 + 4, p, 3 * p] {
            for half_turns in -4i32..=4 {
                for side in [1i32, -1] {
                    // cos_pi next to an integer n: (−1)^n
                    let sig = (IBig::from(half_turns) << j) + IBig::from(side);
                    let x = Repr::<2>::new(sig, -(j as isize));
                    let tag = format!("p = {p}, j = {j}, n = {half_turns}, side = {side}");
                    let odd = half_turns.rem_euclid(2) == 1;
                    assert_eq!(ctx.cos_pi(&x, None), hug(odd), "cos_pi, {tag}");
                    assert_eq!(ctx.sin_cos_pi(&x, None).1, hug(odd), "sin_cos_pi, {tag}");
                    // sin_pi next to n + 1/2: (−1)^n
                    let sig = (IBig::from(2 * half_turns + 1) << (j - 1)) + IBig::from(side);
                    let x = Repr::<2>::new(sig, -(j as isize));
                    assert_eq!(ctx.sin_pi(&x, None), hug(odd), "sin_pi, {tag}");
                    assert_eq!(ctx.sin_cos_pi(&x, None).0, hug(odd), "sin_cos_pi, {tag}");
                }
            }
        }
    }
    for p in [20usize, 50, 100, 500] {
        check::<HalfEven>(p);
        check::<HalfAway>(p);
        check::<Up>(p);
        check::<Down>(p);
        check::<Zero>(p);
    }
}

/// The `Rounding` flag says on which side of the returned value the true result lies, however
/// close the two are. None of these functions has a representable (or halfway) result off its
/// exact rows, so the loop goes on until it knows — it used to settle for the side of the
/// approximation at about twice the precision (at once below 34 places): `tan_pi(1/4 + 10⁻¹⁰⁰)`
/// at 10 places was `Exact(1)`, `sin_unit(30 + 10⁻¹⁰⁰, 360)` was `0.5` rounded *up*, and
/// `sin` of π/2 to 100 places was `Exact(1)`.
#[test]
fn test_flag_next_to_a_representable_value() {
    type D = FBig<HalfEven, 10>;
    let d = |s: String| D::from_str(&s).unwrap();
    let ctx = Context::<HalfEven>::new(10);
    let half = D::from_str("0.5").unwrap();
    for k in [40usize, 100, 300] {
        // 1/4 ± 10^-k: tan_pi = 1 ± 2π·10^-k
        let above = d(format!("0.25{}1", "0".repeat(k - 3)));
        let below = d(format!("0.24{}9", "9".repeat(k - 3)));
        assert_eq!(ctx.tan_pi(above.repr(), None), Ok(Inexact(D::ONE, NoOp)), "k = {k}");
        assert_eq!(ctx.tan_pi(below.repr(), None), Ok(Inexact(D::ONE, AddOne)), "k = {k}");
        assert_eq!(
            ctx.tan_pi((-above.clone()).repr(), None),
            Ok(Inexact(D::NEG_ONE, NoOp)),
            "k = {k}"
        );
        // 30° ± 10^-k: sin = 1/2 ± (√3/2)·(π/180)·10^-k, and cos of 60° ∓ 10^-k likewise
        let above = d(format!("30.{}1", "0".repeat(k - 1)));
        let below = d(format!("29.{}9", "9".repeat(k - 1)));
        assert_eq!(ctx.sin_unit(above.repr(), 360, None), Ok(Inexact(half.clone(), NoOp)));
        assert_eq!(ctx.sin_unit(below.repr(), 360, None), Ok(Inexact(half.clone(), AddOne)));
        let (s, _) = ctx.sin_cos_unit(above.repr(), 360, None);
        assert_eq!(s, Ok(Inexact(half.clone(), NoOp)), "k = {k}");
        let above = d(format!("60.{}1", "0".repeat(k - 1)));
        let below = d(format!("59.{}9", "9".repeat(k - 1)));
        assert_eq!(ctx.cos_unit(above.repr(), 360, None), Ok(Inexact(half.clone(), AddOne)));
        assert_eq!(ctx.cos_unit(below.repr(), 360, None), Ok(Inexact(half.clone(), NoOp)));
        // asin_unit(1/2 ± 10^-k) = 30° ± tiny
        let above = d(format!("0.5{}1", "0".repeat(k - 2)));
        let below = d(format!("0.4{}9", "9".repeat(k - 2)));
        let thirty = D::from(30);
        assert_eq!(ctx.asin_unit(above.repr(), 360, None), Ok(Inexact(thirty.clone(), NoOp)));
        assert_eq!(ctx.asin_unit(below.repr(), 360, None), Ok(Inexact(thirty.clone(), AddOne)));
        assert_eq!(
            ctx.acos_unit(above.repr(), 360, None),
            Ok(Inexact(D::from(60), AddOne)),
            "k = {k}"
        );
    }

    // the radian functions at an argument that is π/2 (or π) to far more places than the
    // context: sin = 1 − δ, cos = −1 + δ with δ ~ 10^-200
    for (p, wide) in [(10usize, 100usize), (10, 400), (40, 200)] {
        let ctx = Context::<HalfEven>::new(p);
        let pi = Context::<HalfEven>::new(wide).pi::<10>(None).value();
        let half_pi: FBig<HalfEven, 10> = pi.clone() / 2;
        let one = FBig::<HalfEven, 10>::ONE;
        assert_eq!(ctx.sin(half_pi.repr(), None), Ok(Inexact(one.clone(), AddOne)), "p = {p}");
        assert_eq!(ctx.cos(pi.repr(), None), Ok(Inexact(-one.clone(), SubOne)), "p = {p}");
        assert_eq!(ctx.sin_cos(half_pi.repr(), None).0, Ok(Inexact(one.clone(), AddOne)));
        assert_eq!(ctx.sin_cos(pi.repr(), None).1, Ok(Inexact(-one, SubOne)));
    }
}
