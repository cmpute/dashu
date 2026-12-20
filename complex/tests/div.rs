//! Fixed tests for complex division, reciprocal and scalar division.

mod helpers;
use dashu_base::Inverse;
use dashu_cmplx::{CBig, FBig};
use dashu_float::round::mode;
use dashu_float::Repr;

type C = CBig<mode::HalfAway, 10>;
type F = FBig<mode::HalfAway, 10>;

#[test]
fn div_inverse() {
    // z / z = 1 for z != 0
    let z = cbig!(3, 4);
    let q = &z / &z;
    assert_eq!(q.re().significand(), &1.into());
    assert!(q.im().significand().is_zero());
}

#[test]
fn div_basic() {
    // (6+8i)/(3+4i) = 2  (since 6+8i = 2·(3+4i))
    let z = cbig!(6, 8);
    let w = cbig!(3, 4);
    let q = &z / &w;
    assert_eq!(q.re().significand(), &2.into());
    assert!(q.im().significand().is_zero());
}

#[test]
fn inv_basic() {
    // 1/(3+4i) = (3-4i)/25 = 0.12 - 0.16i — use precision 53 for exact-ish
    let z = cbig!(3, 4);
    let r = (&z).inv();
    // (3-4i)/25: re = 3/25, im = -4/25
    assert_eq!(r.context().precision(), 53);
    // re ≈ 0.12, im ≈ -0.16; check via multiplying back: z·inv(z) = 1
    let one = &z * &r;
    assert_eq!(one.re().significand(), &1.into());
    assert!(one.im().significand().is_zero());
}

#[test]
fn scalar_div_by_real() {
    let z = cbig!(6, 8);
    let s = FBig::<mode::HalfAway, 10>::from(2);
    let q = &z / &s;
    assert_eq!(q.re().significand(), &3.into());
    assert_eq!(q.im().significand(), &4.into());
}

#[test]
fn div_real_by_negative_zero_matches_positive_zero() {
    // Dividing a nonzero complex by the scalar -0 must give the same Riemann infinity as +0,
    // not fall through to the general path (which would divide by -0 componentwise).
    let z = cbig!(3, 4);
    let fctx = dashu_float::Context::<mode::HalfAway>::new(z.context().precision());
    let neg_zero = F::from_repr(Repr::neg_zero(), fctx);
    let q_neg = &z / &neg_zero;
    let q_pos = &z / &F::ZERO;
    assert!(q_neg.is_infinite());
    assert!(q_neg == q_pos); // both are +∞ + i·0
}

// `div` at unlimited precision panics via the float layer (`work_context` → `self.float()` →
// float `div`, which rejects unlimited: a quotient isn't exactly representable in general).
#[test]
#[should_panic(expected = "precision cannot be 0")]
fn complex_div_unlimited_panics() {
    let one = C::ONE;
    let i = C::I;
    let _ = &one / &i; // 1/i at unlimited
}
