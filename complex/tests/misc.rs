//! Fixed tests for neg, conj, mul_i, proj, norm and arg.

mod helpers;
use dashu_base::Sign;
use dashu_cmplx::{CBig, Context, Repr};
use dashu_float::round::mode;
use dashu_float::FBig;

type C = CBig<mode::HalfAway, 10>;
type F = FBig<mode::HalfAway, 10>;

#[test]
fn neg_and_conj() {
    let z = cbig!(3, 4);
    let n = -&z; // Neg by reference (no inherent neg method)
    assert_eq!(n.re().significand(), &(-3i32).into());
    assert_eq!(n.im().significand(), &(-4i32).into());
    let c = z.conj();
    assert_eq!(c.re().significand(), &3.into());
    assert_eq!(c.im().significand(), &(-4i32).into());
}

#[test]
fn mul_i_rotation() {
    let z = cbig!(3, 4);
    // ×i: (3,4) -> (-4, 3)
    let zi = z.mul_i(false);
    assert_eq!(zi.re().significand(), &(-4i32).into());
    assert_eq!(zi.im().significand(), &3.into());
    // ×(-i): (3,4) -> (4, -3)
    let zni = z.mul_i(true);
    assert_eq!(zni.re().significand(), &4.into());
    assert_eq!(zni.im().significand(), &(-3i32).into());
    // mul_i^4 == identity
    let id = z.mul_i(false).mul_i(false).mul_i(false).mul_i(false);
    assert!(id == z);
}

#[test]
fn proj_finite_unchanged() {
    let z = cbig!(3, 4);
    assert!(z.proj() == z);
}

#[test]
fn proj_infinite_is_riemann_point() {
    let inf = C::new(Repr::infinity(), Repr::<10>::new(5.into(), 0), Context::new(53));
    let p = inf.proj();
    assert!(p.re().is_infinite());
    assert_eq!(p.re().sign(), Sign::Positive);
    assert!(p.im().is_pos_zero());
}

#[test]
fn norm_of_3_4_is_25() {
    // built at precision 53 so the 2-digit result 25 is exact
    let z = cbig!(3, 4);
    let n = z.norm();
    assert_eq!(n.repr().significand(), &25.into());
}

#[test]
fn arg_of_1_1_is_pi_quarter() {
    let z = cbig!(1, 1);
    let a = z.arg();
    // atan(1) = π/4 ≈ 0.7854, strictly between 0 and 1
    assert!(a > F::ZERO);
    assert!(a < F::ONE);
}

// abs on an unlimited-precision CBig must panic, not silently compute |z| at ABS_GUARD digits.
#[test]
#[should_panic(expected = "precision cannot be 0")]
fn complex_abs_unlimited_precision_panics() {
    let _ = C::ONE.abs();
}
