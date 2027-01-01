use super::*;

#[test]
fn sqrt_bounds_error() {
    let p = 10;
    let two = exact(2, 0);
    let r = two.sqrt(p).unwrap();
    let rad = r.rad.to_repr::<2>();
    let lo = &r.mid - &rad;
    let hi = &r.mid + &rad;
    assert!((&lo * &lo).cmp(&two.mid) != core::cmp::Ordering::Greater);
    assert!((&hi * &hi).cmp(&two.mid) != core::cmp::Ordering::Less);
    let r = exact(4, 0).sqrt(p).unwrap();
    assert!(r.is_exact());
    assert_eq!(r.mid, Repr::new(IBig::from(2), 0));
}

/// The root ball must cover the root of *both* ends of the input ball. The concave root
/// moves furthest at the lower end, which the midpoint slope `rad/(2√mid)` misses — by the
/// most when the midpoint's root is exact (no rounding ulp to hide behind) or the radius is
/// a large fraction of the midpoint.
#[test]
fn sqrt_covers_both_ends() {
    let ball = |sig: i64, exp: isize, rad_exp: i128| Ball {
        mid: Repr::<2>::new(IBig::from(sig), exp),
        rad: crate::mag::Mag::ONE.mul_pow2(rad_exp),
    };
    for (b, prec) in [
        (ball(2, 0, -8), 10), // inexact root, small radius
        (ball(1, 0, -8), 2),  // exact root, small radius
        (ball(1, 0, -30), 30),
        (ball(9, 0, -3), 4),
        (ball(1, 0, -1), 2), // rad = mid/2: the widest ball with a finite root radius
        (ball(5, -2, -1), 10),
        (ball(1, 0, 0), 2), // rad = mid: reaches the branch point
        (ball(2, 0, 0), 10),
        (ball(1, -74, -75), 76), // the `1 − x²` of acos(1 − 3·2^-77) at 76 bits
    ] {
        let r = b.sqrt(prec).unwrap();
        let two_rad = b.rad.mul2();
        if two_rad > crate::mag::Mag::from_repr_lower(&b.mid) {
            assert!(r.rad.is_infinite(), "{b:?} must ask for a retry");
            continue;
        }
        assert!(!r.rad.is_infinite(), "{b:?} has a finite root radius");
        // lo² ≤ mid − rad and mid + rad ≤ hi², exactly (lo ≥ 0 here)
        let rad_in = b.rad.to_repr::<2>();
        let rad_out = r.rad.to_repr::<2>();
        let (lo, hi) = (&r.mid - &rad_out, &r.mid + &rad_out);
        assert!(lo.sign() == Sign::Positive);
        assert!(
            (&lo * &lo).cmp(&(&b.mid - &rad_in)) != core::cmp::Ordering::Greater,
            "√ of {b:?} at {prec}: lower end {lo:?} is above √(mid − rad)"
        );
        assert!(
            (&hi * &hi).cmp(&(&b.mid + &rad_in)) != core::cmp::Ordering::Less,
            "√ of {b:?} at {prec}: upper end {hi:?} is below √(mid + rad)"
        );
    }
}
