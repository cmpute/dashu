//! Fixed and directed tests for complex square root.

mod helpers;
use dashu_cmplx::{CBig, Context, FBig};
use dashu_float::round::mode;
use dashu_float::Repr;

type C = CBig<mode::HalfAway, 10>;

#[test]
fn sqrt_basic() {
    // sqrt(3+4i) = 2+i  (since (2+i)² = 3+4i)
    let z = cbig!(3, 4);
    let s = z.sqrt();
    let chk = &s * &s;
    assert!(chk == z);
}

#[test]
#[should_panic(expected = "arithmetic operations with the infinity are not allowed")]
fn sqrt_infinite_imaginary_dominates() {
    // ∞ is terminal: sqrt of any infinite input is rejected (matching dashu-float's `sqrt`),
    // regardless of which component is infinite.
    let ctx = Context::<mode::HalfAway>::new(53);
    let _ = C::new(Repr::infinity(), Repr::infinity(), ctx).sqrt();
}

#[test]
fn sqrt_real() {
    // sqrt(9+0i) = 3+0i
    let z = cbig!(9, 0);
    let s = z.sqrt();
    assert!(s == cbig!(3, 0));
}

#[test]
fn sqrt_negative_real_is_imaginary() {
    // sqrt(-4+0i) = 0+2i
    let z = cbig!(-4, 0);
    let s = z.sqrt();
    assert!(s.re().significand().is_zero());
    assert_eq!(s.im().significand(), &2.into());
}

#[test]
fn sqrt_conj_identity() {
    // sqrt(conj z) == conj(sqrt z)
    let z = cbig!(3, 4);
    let lhs = z.conj().sqrt();
    let rhs = z.sqrt().conj();
    assert!(lhs == rhs);
}

#[test]
fn sqrt_zero() {
    let s = C::ZERO.sqrt();
    assert!(s.is_zero());
}

#[test]
#[should_panic(expected = "arithmetic operations with the infinity are not allowed")]
fn sqrt_pos_infinity() {
    // ∞ is terminal: sqrt(+∞) is rejected (matching dashu-float's `sqrt`).
    let ctx = Context::<mode::HalfAway>::new(53);
    let inf = C::new(Repr::infinity(), Repr::zero(), ctx);
    let _ = inf.sqrt();
}

// `sqrt` at unlimited precision panics via `guard` (the special-value shortcut above only
// catches zero, so a finite nonzero input reaches the guard context).
#[test]
#[should_panic(expected = "precision cannot be 0")]
fn complex_sqrt_unlimited_panics() {
    let _ = C::I.sqrt();
}

// An exactly-representable result certifies under the outward modes through its zero
// radius — the hand-written `ulp·10` radius could never fit a one-sided preimage (it
// exhausted the Ziv retry budget instead).
#[test]
fn sqrt_exact_results_certify_directed() {
    macro_rules! check {
        ($mode:ty) => {{
            type C = CBig<$mode, 10>;
            type F = FBig<$mode, 10>;
            let mk = |v: i32| F::from(v).with_precision(30).value();
            let ctx = Context::<$mode>::new(30);
            // √4 = 2
            let got = ctx
                .sqrt(&C::from_parts(mk(4), mk(0)))
                .unwrap()
                .value()
                .clone();
            assert_eq!(got.re(), mk(2).repr());
            assert!(got.im().significand().is_zero());
            // √(−4) = 2i
            let got = ctx
                .sqrt(&C::from_parts(mk(-4), mk(0)))
                .unwrap()
                .value()
                .clone();
            assert!(got.re().significand().is_zero());
            assert_eq!(got.im(), mk(2).repr());
        }};
    }
    check!(mode::Up);
    check!(mode::Down);
    check!(mode::Zero);
    check!(mode::HalfEven);
}
