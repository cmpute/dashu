use super::*;

// A radius astronomically larger than the value is rejected from the magnitudes alone: the
// exact interval arithmetic would have to align the two across an impossible digit gap.
#[test]
fn contained_rejects_astronomical_radius() {
    let a = Repr::<2>::new(IBig::from(5), isize::MAX / 4);
    let e = Repr::<2>::new(IBig::from(3), isize::MAX / 2);
    for p in [1usize, 4, 53] {
        let y = FBig::<mode::Zero, 2>::new(a.clone(), Context::new(p));
        assert!(!Context::<mode::Zero>::contained(&a, &e, &y));
        let y = FBig::<mode::HalfEven, 2>::new(a.clone(), Context::new(p));
        assert!(!Context::<mode::HalfEven>::contained(&a, &e, &y));
    }
    // a radius just above the preimage is still decided exactly: 5·2^10 at 4 bits has an
    // ulp of 2^9, so a radius of 2^9 fits no preimage and one of 2^7 around the value does
    let a = Repr::<2>::new(IBig::from(5), 10);
    let y = FBig::<mode::HalfEven, 2>::new(a.clone(), Context::new(4));
    let r = |exp: isize| Repr::<2>::new(IBig::ONE, exp);
    assert!(!Context::<mode::HalfEven>::contained(&a, &r(9), &y));
    assert!(Context::<mode::HalfEven>::contained(&a, &r(7), &y));
}

// In an odd base the midpoint of two floats has no finite expansion, and `error_bounds`
// stops short of it; an interval inside that last sliver is still inside the preimage.
// 1/2 = 0.111…₃ lies halfway between 29524·3^-10 and 29525·3^-10.
#[test]
fn contained_next_to_a_midpoint_in_an_odd_base() {
    let three = UBig::from(3u8);
    let ctx = Context::<mode::HalfEven>::new(10);
    let below = FBig::<mode::HalfEven, 3>::new(Repr::new(29524.into(), -10), ctx);
    let above = FBig::<mode::HalfEven, 3>::new(Repr::new(29525.into(), -10), ctx);
    // 1/2 ∓ 3^-150, to 200 digits
    let half: IBig = ((three.pow(200) - UBig::ONE) >> 1).into();
    let a_lo = Repr::<3>::new(&half - IBig::from(three.pow(50)), -200);
    let a_hi = Repr::<3>::new(&half + IBig::from(three.pow(50)) + IBig::ONE, -200);
    let radius = |exp: isize| Repr::<3>::new(IBig::ONE, exp);
    assert!(Context::<mode::HalfEven>::contained(&a_lo, &radius(-190), &below));
    assert!(!Context::<mode::HalfEven>::contained(&a_lo, &radius(-190), &above));
    assert!(Context::<mode::HalfEven>::contained(&a_hi, &radius(-190), &above));
    assert!(!Context::<mode::HalfEven>::contained(&a_hi, &radius(-190), &below));
    // a radius that crosses the midpoint is contained in neither
    assert!(!Context::<mode::HalfEven>::contained(&a_lo, &radius(-140), &below));
    assert!(!Context::<mode::HalfEven>::contained(&a_hi, &radius(-140), &above));
}

// `round_near` rounds `v ± δ` for an offset too small to reach a rounding boundary, and
// declines when the bound on `δ` is not small enough.
#[test]
fn round_near_offsets() {
    let r = |sig: i32, exp: isize| Repr::<2>::new(sig.into(), exp);
    fn f<R: ErrorBounds>(sig: i32, exp: isize) -> FBig<R, 2> {
        FBig::from_parts(sig.into(), exp)
    }
    let up = Context::<mode::Up>::new(4);
    let down = Context::<mode::Down>::new(4);
    let even = Context::<mode::HalfEven>::new(4);
    // 1 − δ: the binade below 1 has spacing 2^-4
    assert_eq!(down.round_near(&r(1, 0), Sign::Negative, -6), Some(Inexact(f(15, -4), NoOp)));
    assert_eq!(up.round_near(&r(1, 0), Sign::Negative, -6), Some(Inexact(f(1, 0), AddOne)));
    assert_eq!(even.round_near(&r(1, 0), Sign::Negative, -6), Some(Inexact(f(1, 0), AddOne)));
    assert_eq!(down.round_near(&r(1, 0), Sign::Negative, -5), None);
    // 1 + δ
    assert_eq!(down.round_near(&r(1, 0), Sign::Positive, -6), Some(Inexact(f(1, 0), NoOp)));
    assert_eq!(up.round_near(&r(1, 0), Sign::Positive, -6), Some(Inexact(f(9, -3), AddOne)));
    // −5·2^-20 ± δ (3 of 4 digits used): the binade below its leading digit has spacing 2^-22
    assert_eq!(
        down.round_near(&r(-5, -20), Sign::Negative, -24),
        Some(Inexact(f(-11, -21), SubOne))
    );
    assert_eq!(
        down.round_near(&r(-5, -20), Sign::Positive, -24),
        Some(Inexact(f(-5, -20), SubOne))
    );
    assert_eq!(up.round_near(&r(-5, -20), Sign::Positive, -24), Some(Inexact(f(-9, -21), NoOp)));
    assert_eq!(down.round_near(&r(-5, -20), Sign::Positive, -23), None);
    // a value wider than the context: 37 = 100101b at 4 bits, its own last digit decides
    assert_eq!(even.round_near(&r(37, 0), Sign::Positive, -2), Some(Inexact(f(9, 2), NoOp)));
    assert_eq!(up.round_near(&r(37, 0), Sign::Negative, -2), Some(Inexact(f(5, 3), AddOne)));
    assert_eq!(up.round_near(&r(37, 0), Sign::Negative, -1), None);
    // unlimited precision has nothing to round to
    assert_eq!(Context::<mode::Up>::new(0).round_near(&r(1, 0), Sign::Negative, -100), None);
}
