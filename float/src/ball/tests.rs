use super::*;
use crate::round::mode;
use dashu_base::Sign;

type B2 = Ball<2>;

fn exact(sig: i64, exp: isize) -> B2 {
    Ball::exact(Repr::new(IBig::from(sig), exp))
}

fn assert_covers(ball: &B2, true_repr: &Repr<2>) {
    let rad = ball.rad.to_repr::<2>();
    let hi = &ball.mid + &rad;
    let lo = &ball.mid - &rad;
    assert!(
        hi.cmp(true_repr) != core::cmp::Ordering::Less
            && lo.cmp(true_repr) != core::cmp::Ordering::Greater
    );
}

#[test]
fn add_covers_exact_and_cancellation() {
    let p = 10;
    let sum = exact(1049, -3).add(&exact(-1000, -3), p).unwrap();
    assert_covers(&sum, &Repr::new(IBig::from(49), -3));
    assert!(sum.is_exact());
    let sum = exact(3, 0).add(&exact(4, 0), p).unwrap();
    assert_eq!(sum.mid, Repr::new(IBig::from(7), 0));
    assert!(sum.is_exact());
}

#[test]
fn mul_covers_exact_product() {
    let p = 10;
    let a = exact(12345, -4);
    let b = exact(6789, -4);
    assert_covers(&a.mul(&b, p).unwrap(), &(&a.mid * &b.mid));
    let exact_prod = exact(3, 0).mul(&exact(4, 0), p).unwrap();
    assert!(exact_prod.is_exact());
    assert_eq!(exact_prod.mid, Repr::new(IBig::from(12), 0));
    let x =
        Ball::from_rounded(Context::<mode::HalfEven>::new(p).repr_round(exact(1234567, 0).mid), p);
    let prod = x.mul(&exact(1, 0), p).unwrap();
    assert_covers(&prod, &exact(1234567, 0).mid);
}

#[test]
fn div_covers_and_zero_numerator() {
    let p = 10;
    let q = exact(1, 0).div(&exact(3, 0), p).unwrap();
    let three = Repr::new(IBig::from(3), 0);
    let rad3 = &q.rad.to_repr::<2>() * &three;
    let mid3 = &q.mid * &three;
    let one = Repr::new(IBig::ONE, 0);
    assert!((&mid3 - &rad3).cmp(&one) != core::cmp::Ordering::Greater);
    assert!((&mid3 + &rad3).cmp(&one) != core::cmp::Ordering::Less);
    let z = Ball {
        mid: Repr::zero(),
        rad: crate::mag::Mag::ONE.mul_pow2(-20),
    };
    let q = z.div(&exact(3, 0), p).unwrap();
    assert!(!q.rad.is_infinite());
    assert_covers(&q, &Repr::zero());
}

#[test]
fn sqr_covers_both_corners() {
    let p = 20;
    let ball = Ball {
        mid: Repr::new(IBig::ONE, 0),
        rad: crate::mag::Mag::ONE.mul_pow2(-10),
    };
    let sq = ball.sqr(p).unwrap();
    let hi_corner = Repr::new((IBig::ONE << 20) + (IBig::ONE << 11) + IBig::ONE, -20);
    let lo_corner = Repr::new((IBig::ONE << 20) - (IBig::ONE << 11) + IBig::ONE, -20);
    assert_covers(&sq, &hi_corner);
    assert_covers(&sq, &lo_corner);
    assert_eq!(sq.mid, Repr::new(IBig::ONE, 0));
}

#[test]
fn scale_int_exact_and_inexact() {
    let p = 10;
    let s = exact(3, 0).scale_int(&IBig::from(5), p).unwrap();
    assert!(s.is_exact());
    assert_eq!(s.mid, Repr::new(IBig::from(15), 0));
    let x = Ball::from_rounded(
        Context::<mode::HalfEven>::new(p).repr_round(Repr::<2>::new(IBig::from(1234567), 0)),
        p,
    );
    let s = x.scale_int(&IBig::from(-4), p).unwrap();
    assert_covers(&s, &Repr::new(IBig::from(-4938268), 0));
}

#[test]
fn shift_preserves_radius_and_zero_mid_sentinel() {
    let p = 10;
    let x = Ball::from_rounded(
        Context::<mode::HalfEven>::new(p).repr_round(Repr::<2>::new(IBig::from(1234567), 3)),
        p,
    );
    let s = x.shift(-5);
    assert_eq!(s.rad, x.rad.mul_pow2(-5));
    assert_eq!(&s.mid, &(&x.mid * &Repr::<2>::new(IBig::ONE, -5)));
    let z = Ball::exact(Repr::<2>::zero()).shift(7);
    assert_eq!(z.mid, Repr::zero());
}

#[test]
fn pow_tracks_chain() {
    let p = 20;
    let r = exact(5, 0).pow(&UBig::from(4u8), p).unwrap();
    assert!(r.is_exact());
    assert_eq!(r.mid, Repr::new(IBig::from(625), 0));
    let base = Ball::from_rounded(
        Context::<mode::HalfEven>::new(p).repr_round(Repr::<2>::new(IBig::from(257), -8)),
        p,
    );
    let r = base.pow(&UBig::from(1024u32), p + 8).unwrap();
    let hi = &r.mid + &r.rad.to_repr::<2>();
    assert!(hi.cmp(&Repr::new(IBig::from(128), 0)) == core::cmp::Ordering::Less);
    assert!(hi.cmp(&Repr::new(IBig::from(32), 0)) == core::cmp::Ordering::Greater);
}

#[test]
fn to_value_radius_returns_sound_bounds() {
    let p = 10;
    let ctx = Context::<mode::HalfEven>::new(p);
    let x = Ball::from_rounded(ctx.repr_round(Repr::<2>::new(IBig::from(1), -3)), p);
    let sq = x.mul(&x, p).unwrap();
    let (value, radius) = sq.to_value_radius::<mode::HalfEven>(&ctx);
    assert_eq!(value.context.precision, p);
    assert_eq!(radius.context.precision, 0);
    let rad = radius.repr.clone();
    let hi = &value.repr + &rad;
    let lo = &value.repr - &rad;
    let true_v = Repr::new(IBig::ONE, -3) * Repr::new(IBig::ONE, -3);
    assert!(hi.cmp(&true_v) != core::cmp::Ordering::Less);
    assert!(lo.cmp(&true_v) != core::cmp::Ordering::Greater);
    let (v, r) = exact(2, 0).to_value_radius::<mode::HalfEven>(&ctx);
    assert!(r.repr.significand().is_zero() && r.repr.exponent == 0);
    assert!(v.repr.sign() == Sign::Positive);
}

#[test]
fn mid_le_ulp_lb_matches_ulp_scale() {
    let p = 10;
    let ctx = Context::<mode::HalfEven>::new(p);
    let sum = Ball::from_rounded(ctx.repr_round(Repr::new(IBig::from(1023), -1)), p);
    assert!(exact(1, -13).mid_le_ulp_lb(&sum, p));
    assert!(!exact(1, -1).mid_le_ulp_lb(&sum, p));
}

mod sqrt;
