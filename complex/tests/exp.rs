//! Fixed and directed tests for complex exponential, `powi` and `powf`.

mod helpers;
use dashu_base::{Abs, AbsOrd, Sign};
use dashu_cmplx::{CBig, Context, FBig, FpError, Repr};
use dashu_float::round::mode;
use dashu_int::IBig;

type C = CBig<mode::HalfAway, 10>;
type F = FBig<mode::HalfAway, 10>;

#[test]
fn exp_zero_is_one() {
    assert!(C::ZERO.exp() == C::ONE);
}

#[test]
fn exp_one_is_e() {
    // exp(1+0i) = e ≈ 2.71828…; check 2 < e < 3 via the real part. Use a *limited*-precision
    // input — `exp` rejects unlimited precision (it would otherwise silently compute at the
    // fixed `EXP_GUARD`).
    let e = cbig!(1, 0).exp();
    let (re, _im) = e.into_parts();
    assert!(re > F::from(2));
    assert!(re < F::from(3));
}

#[test]
fn exp_pi_i_is_neg_one() {
    // exp(iπ) = -1 + i·0; use a π literal precise enough that sin(π_approx) ≈ 0
    let pi = F::from_parts(31415926535897932i64.into(), -16)
        .with_precision(60)
        .value();
    let z = CBig::from_parts(F::ZERO, pi);
    let (re, im) = z.exp().into_parts();
    let re_err = (re + F::ONE).abs();
    let tol = F::from_parts(1.into(), -12);
    assert!(re_err.abs_cmp(&tol).is_le());
    assert!(im.abs_cmp(&tol).is_le());
}

#[test]
fn exp_pos_infinity_is_riemann() {
    let inf = CBig::from(F::INFINITY);
    let r = inf.exp();
    assert!(r.re().is_infinite());
    assert!(r.im().is_pos_zero());
}

#[test]
fn powi_infinite_base_rejects() {
    let inf = CBig::from(F::INFINITY);
    let ctx = Context::new(53);
    // |n| >= 2 with an infinite base → Indeterminate (not the float layer's InfiniteInput).
    assert_eq!(ctx.powi(&inf, 2.into()), Err(FpError::Indeterminate));
    assert_eq!(ctx.powi(&inf, (-2).into()), Err(FpError::Indeterminate));
}

#[test]
fn exp_huge_real_overflows() {
    // exp of a huge real part overflows the isize exponent range. The error propagates from the
    // Ziv closure via `?` (no hoisted probe), and the convenience layer saturates it to +∞.
    let huge = F::from_parts(IBig::from(1) << 100, 0)
        .with_precision(53)
        .value();
    let z = CBig::from_parts(huge, F::from(0).with_precision(53).value());
    let e = z.exp();
    assert!(e.re().is_infinite());
    assert_eq!(e.re().sign(), Sign::Positive);
}

#[test]
fn powi_zero_is_one() {
    assert!(cbig!(3, 4).powi(0.into()) == C::ONE);
}

#[test]
fn powi_one_is_self() {
    let z = cbig!(3, 4);
    assert!(z.powi(1.into()) == z);
}

#[test]
fn powi_two_is_sqr() {
    let z = cbig!(1, 2);
    assert!(z.powi(2.into()) == z.sqr());
}

#[test]
fn powi_negative_is_inv() {
    // z^(-1) = inv(z); z · z^(-1) = 1
    let z = cbig!(3, 4);
    let r = z.powi((-1).into());
    let one = &z * &r;
    assert!(one == C::ONE);
}

#[test]
fn powf_zero_exponent_is_one() {
    // powf(z, 0) = 1, including powf(0, 0)
    assert!(cbig!(3, 4).powf(&C::ZERO) == C::ONE);
    assert!(C::ZERO.powf(&C::ZERO) == C::ONE);
}

#[test]
fn powf_one_exponent_is_self() {
    let z = cbig!(2, 1);
    assert!(z.powf(&C::ONE) == z);
}

// An exactly-representable zⁿ certifies under the outward modes through the chain's zero
// radius — (3+4i)² = −7+24i and (3+4i)⁻² = (−7−24i)/625 are exact rationals, and the
// one-sided preimages of exact results admit no nonzero radius.
#[test]
fn powi_exact_chain_certifies_directed() {
    macro_rules! check {
        ($mode:ty) => {{
            type C = CBig<$mode, 10>;
            type F = FBig<$mode, 10>;
            let mk = |v: i32| F::from(v).with_precision(30).value();
            let ctx = Context::<$mode>::new(30);
            let z = C::from_parts(mk(3), mk(4));
            let got = ctx.powi(&z, 2.into()).unwrap().value().clone();
            assert_eq!(got.re(), mk(-7).repr());
            assert_eq!(got.im(), mk(24).repr());
            let got = ctx.powi(&z, (-2).into()).unwrap().value().clone();
            // (3+4i)⁻² = (−7 − 24i)/625 = −0.0112 − 0.0384i: the reciprocal stays exact
            // because 25 divides 10², so the whole chain is exact at this precision
            let q = |v: i32| F::from_parts(IBig::from(v), -4).with_precision(30).value();
            assert_eq!(got.re(), q(-112).repr()); // −7/625 = −0.0112
            assert_eq!(got.im(), q(-384).repr()); // −24/625 = −0.0384
        }};
    }
    check!(mode::Up);
    check!(mode::Down);
    check!(mode::Zero);
    check!(mode::HalfEven);
}

// The diagonal shortcut's lattice magnitude is `2^((n−r)/2)` — a power of *two*, which is a
// bare exponent shift only in the binary base. Sizing it against the float base instead
// (`FBig::from_parts(v, k)`, whose value is `v·B^k`) silently mis-scaled every other base:
// base-10 `(1+i)⁴` came out as `−100`, and the base-2-only sweeps beside it never noticed.
// The exact lattice values are hand-written per base, and every mode is checked — the whole
// point of the shortcut is that an exactly-representable `zⁿ` certifies under the outward
// modes through its zero radius.
#[test]
fn powi_diagonal_lattice_scales_by_a_power_of_two() {
    macro_rules! check {
        ($mode:ty, $base:literal, $half:literal) => {{
            type C = CBig<$mode, $base>;
            type F = FBig<$mode, $base>;
            let mk = |s: i32, e: isize| F::from_parts(IBig::from(s), e).with_precision(30).value();
            for (n, want_re, want_im) in [
                (4i32, mk(-4, 0), mk(0, 0)),         // (1+i)⁴ = −4
                (3, mk(-2, 0), mk(2, 0)),            // (1+i)³ = −2 + 2i
                (1, mk(1, 0), mk(1, 0)),             // (1+i)¹ = 1 + i
                (-1, mk($half, -1), mk(-$half, -1)), // (1+i)⁻¹ = 1/2 − i/2
                (-2, mk(0, 0), mk(-$half, -1)),      // (1+i)⁻² = −i/2
            ] {
                let got = C::from_parts(mk(1, 0), mk(1, 0)).powi(IBig::from(n));
                assert_eq!(got.re(), want_re.repr(), "(1+i)^{n} re, base $base");
                assert_eq!(got.im(), want_im.repr(), "(1+i)^{n} im, base $base");
            }
        }};
    }
    // `1/2` is `5·10⁻¹` in base 10 and `8·16⁻¹` in base 16
    check!(mode::Up, 10, 5);
    check!(mode::Down, 10, 5);
    check!(mode::Zero, 10, 5);
    check!(mode::HalfEven, 10, 5);
    check!(mode::Up, 16, 8);
    check!(mode::Down, 16, 8);
    check!(mode::HalfEven, 16, 8);
}

// A z whose parts round onto the diagonal at the work precision (`a² − b²` collapses onto
// exact 0 there) used to certify `re = 0` through the wide ±ulp preimage of ±0 — while the
// true value (`7.6e-22` here) rounds to a *nonzero* 20-bit float, ~2⁶⁹ ulps from zero. The
// strict zero-candidate guard forces the retry that separates the squares, and the result
// is the fixed 20-bit value below. (Found by the directed `cbig_powi_fuzz`; its proptest
// shrink loop was also the mysterious multi-hour `cbig_powi` shard "tail".)
#[test]
fn powi_diagonal_collapse_certifies_nonzero() {
    type C = CBig<mode::Zero, 2>;
    let mk = |v: f64| FBig::<mode::Zero, 2>::try_from(v).unwrap();
    let z = C::from_parts(mk(-2.826), mk(-2.8259999999999996));
    let ctx = Context::<mode::Zero>::new(20);
    let got = ctx.powi(&z, (-10).into()).unwrap().value().clone();

    assert!(
        !got.re().significand().is_zero(),
        "diagonal-collapse re certified as exact zero; true value is ~7.6e-22"
    );
    // Fixed 20-bit anchor: re = 233903·2^-88, im = -66101·2^-36.
    assert_eq!(got.re(), &Repr::<2>::new(IBig::from(233903), -88));
    assert_eq!(got.im(), &Repr::<2>::new(IBig::from(-66101), -36));
}

// exp/powf on an unlimited-precision CBig must panic, not silently compute at the fixed guard
// precision (`C::ONE` / `C::ZERO` are unlimited-precision constants).
#[test]
#[should_panic(expected = "precision cannot be 0")]
fn complex_exp_unlimited_precision_panics() {
    let _ = C::ONE.exp();
}

#[test]
#[should_panic(expected = "precision cannot be 0")]
fn complex_powf_unlimited_precision_panics() {
    let _ = C::ONE.powf(&C::ONE);
}
