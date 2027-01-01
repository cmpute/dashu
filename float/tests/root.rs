use dashu_base::Approximation::*;
use dashu_base::Sign;
use dashu_float::round::mode;
use dashu_float::round::{ErrorBounds, Round, Rounding::*};
use dashu_float::{
    ops::{CubicRoot, NthRoot},
    Context, DBig, FBig, Repr,
};
use dashu_int::{IBig, UBig};

mod helpers;

#[test]
#[rustfmt::skip::macros(fbig)]
fn test_sqrt_binary() {
    let exact_cases = [
        (fbig!(0), fbig!(0)),
        (fbig!(1), fbig!(1)),
        (fbig!(0x9), fbig!(0x3)),
        (fbig!(0x100), fbig!(0x10)),
    ];
    for (x, sqrt) in &exact_cases {
        assert_eq!(x.sqrt(), *sqrt);
        if let Ok(Exact(v)) = x.context().sqrt(x.repr()) {
            assert_eq!(v, *sqrt);
        } else {
            panic!("the result should be exact!")
        }
    }

    let inexact_cases = [
        (fbig!(0x3), fbig!(0xdp-3)),
        (fbig!(0x0003), fbig!(0xddb3p-15)),
        (fbig!(0x0000000000000003), fbig!(0xddb3d742c265539dp-63)),
        (
            fbig!(0x3).with_precision(200).value(),
            fbig!(0xddb3d742c265539d92ba16b83c5c1dc492ec1a6629ed23cc63p-199),
        ),
        (fbig!(0x3000), fbig!(0xddb3p-9)),
        (fbig!(0x3000000000000000), fbig!(0xddb3d742c265539dp-33)),
        (fbig!(0xf), fbig!(0xfp-2)),
        (fbig!(0xffff), fbig!(0xffffp-8)),
    ];

    for (x, root) in &inexact_cases {
        assert_eq!(x.sqrt(), *root);
        if let Ok(Inexact(v, e)) = x.context().sqrt(x.repr()) {
            assert_eq!(v, *root);
            assert_eq!(e, NoOp);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
fn test_sqrt_decimal() {
    let exact_cases = [
        (dbig!(0), dbig!(0)),
        (dbig!(1), dbig!(1)),
        (dbig!(9), dbig!(3)),
        (dbig!(6561), dbig!(81)),
    ];
    for (x, sqrt) in &exact_cases {
        assert_eq!(x.sqrt(), *sqrt);
        if let Ok(Exact(v)) = x.context().sqrt(x.repr()) {
            assert_eq!(v, *sqrt);
        } else {
            panic!("the result should be exact!")
        }
    }

    let inexact_cases = [
        (dbig!(3), dbig!(2), AddOne),
        (dbig!(0003), dbig!(1732e-3), NoOp),
        (dbig!(0000000000000003), dbig!(1732050807568877e-15), NoOp),
        (
            dbig!(3).with_precision(60).value(),
            dbig!(173205080756887729352744634150587236694280525381038062805581e-59),
            AddOne,
        ),
        (dbig!(3000), dbig!(5477e-2), NoOp),
        (dbig!(3000000000000000), dbig!(5477225575051661e-8), NoOp),
        (dbig!(9999), dbig!(9999e-2), NoOp),
        (dbig!(9999e-4), dbig!(9999e-4), NoOp),
    ];
    for (x, sqrt, rnd) in &inexact_cases {
        assert_eq!(x.sqrt(), *sqrt);
        if let Ok(Inexact(v, e)) = x.context().sqrt(x.repr()) {
            assert_eq!(v, *sqrt);
            assert_eq!(e, *rnd);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
#[rustfmt::skip::macros(fbig)]
fn test_cbrt_binary() {
    let exact_cases = [
        (fbig!(0), fbig!(0)),
        (fbig!(1), fbig!(1)),
        (fbig!(0x8), fbig!(0x2)),
        (fbig!(0x1000), fbig!(0x10)), // 4096 = 16^3
        (fbig!(0x8000), fbig!(0x20)), // 32768 = 32^3
    ];
    for (x, cbrt) in &exact_cases {
        assert_eq!(x.cbrt(), *cbrt);
        if let Ok(Exact(v)) = x.context().cbrt(x.repr()) {
            assert_eq!(v, *cbrt);
        } else {
            panic!("the result should be exact!")
        }
    }

    let inexact_cases = [
        (fbig!(0x3), fbig!(0xbp-3)),
        (fbig!(0x0003), fbig!(0xb89bp-15)),
        (fbig!(0x0000000000000003), fbig!(0xb89ba24891f7b2e6p-63)),
        (
            fbig!(0x3).with_precision(200).value(),
            fbig!(0xb89ba24891f7b2e6ef3f8b62b71933e050c4a6157ab766ccfap-199),
        ),
        (fbig!(0x300000), fbig!(0x9285ffp-16)),
        (fbig!(0x300000000000000000000000), fbig!(0x9285ff0d8417a7cdc6a6742ep-64)),
    ];
    for (x, root) in &inexact_cases {
        assert_eq!(x.cbrt(), *root);
        if let Ok(Inexact(v, e)) = x.context().cbrt(x.repr()) {
            assert_eq!(v, *root);
            assert_eq!(e, NoOp);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
fn test_cbrt_decimal() {
    let exact_cases = [
        (dbig!(0), dbig!(0)),
        (dbig!(1), dbig!(1)),
        (dbig!(8), dbig!(2)),
        (dbig!(27), dbig!(3)),
        (dbig!(1000), dbig!(10)),
        (dbig!(8000), dbig!(20)),
    ];
    for (x, cbrt) in &exact_cases {
        assert_eq!(x.cbrt(), *cbrt);
        if let Ok(Exact(v)) = x.context().cbrt(x.repr()) {
            assert_eq!(v, *cbrt);
        } else {
            panic!("the result should be exact!")
        }
    }

    let inexact_cases = [
        (dbig!(3), dbig!(1), NoOp),
        (dbig!(0003), dbig!(1442e-3), NoOp),
        (dbig!(0000000000000003), dbig!(1442249570307408e-15), NoOp),
        (
            dbig!(3).with_precision(60).value(),
            dbig!(144224957030740838232163831078010958839186925349935057754642e-59),
            AddOne,
        ),
        (dbig!(300000), dbig!(669433e-4), AddOne),
        (dbig!(300000000000000000000000), dbig!(669432950082169521882659e-16), NoOp),
        (dbig!(999999), dbig!(100), AddOne),
        (dbig!(999999e-6), dbig!(1.00000), AddOne),
    ];
    for (x, cbrt, rnd) in &inexact_cases {
        assert_eq!(x.cbrt(), *cbrt);
        if let Ok(Inexact(v, e)) = x.context().cbrt(x.repr()) {
            assert_eq!(v, *cbrt);
            assert_eq!(e, *rnd);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
fn test_nth_root_trait() {
    assert_eq!(NthRoot::nth_root(&dbig!(16), 4), dbig!(2));
    assert_eq!(NthRoot::nth_root(&fbig!(-0x8), 3), fbig!(-0x2));
    // The trait matches the inherent method on the same input.
    let x = dbig!(2).with_precision(50).value();
    assert_eq!(NthRoot::nth_root(&x, 7), x.nth_root(7));
}

#[test]
fn test_nth_root_exact_decimal() {
    // (input, n, expected)
    let cases: &[(DBig, usize, DBig)] = &[
        (dbig!(1), 7, dbig!(1)),
        (dbig!(4), 2, dbig!(2)),
        (dbig!(27), 3, dbig!(3)),
        (dbig!(16), 4, dbig!(2)),
        (dbig!(1024), 5, dbig!(4)),  // 4^5 = 1024
        (dbig!(2187), 7, dbig!(3)),  // 3^7 = 2187
        (dbig!(4096), 12, dbig!(2)), // 2^12 = 4096
    ];
    for (x, n, expected) in cases {
        assert_eq!(x.nth_root(*n), *expected, "nth_root({n}) of {x:?}");
        match x.context().nth_root(*n, x.repr()) {
            Ok(Exact(v)) => assert_eq!(v, *expected),
            _ => panic!("the result should be exact!"),
        }
        // the identity case returns the value unchanged
        assert_eq!(x.nth_root(1), *x);
    }

    let inexact_cases = [
        // 20 digits
        (dbig!(00000000000000000003), 4, dbig!(1.3160740129524924608), NoOp),
        (dbig!(00000000000000000003), 5, dbig!(1.2457309396155173260), AddOne),
        (dbig!(00000000000000000003), 6, dbig!(1.2009369551760027267), AddOne),
        (dbig!(00000000000000000003), 7, dbig!(1.1699308127586868865), AddOne),
        (dbig!(00000000000000000003), 8, dbig!(1.1472026904398770895), AddOne),
        (dbig!(00000000000000000003), 9, dbig!(1.1298309639097530326), NoOp),
        (dbig!(00000000000000000003), 10, dbig!(1.1161231740339044344), NoOp),
        (dbig!(00000000000000000003), 11, dbig!(1.1050315033964666965), NoOp),
        (dbig!(00000000000000000003), 10000, dbig!(1.0001098672638326159), NoOp),
    ];
    for (x, n, root, rnd) in &inexact_cases {
        assert_eq!(x.nth_root(*n), *root);
        if let Ok(Inexact(v, e)) = x.context().nth_root(*n, x.repr()) {
            assert_eq!(v, *root);
            assert_eq!(e, *rnd);
        } else {
            panic!("the result should be inexact!")
        }
    }
}

#[test]
fn test_cbrt_and_nth_root_negative() {
    // odd roots of negative numbers are real and negative
    assert_eq!(fbig!(-0x8).cbrt(), fbig!(-0x2));
    assert_eq!(dbig!(-27).cbrt(), dbig!(-3));
    assert_eq!(dbig!(-1).cbrt(), dbig!(-1));
    assert_eq!(dbig!(-8).nth_root(3), dbig!(-2));
    assert_eq!(dbig!(-32).nth_root(5), dbig!(-2)); // (-2)^5 = -32
    assert_eq!(dbig!(-1).nth_root(9), dbig!(-1));

    // cbrt(-x) == -cbrt(x)
    let x = dbig!(2);
    assert_eq!(dbig!(-2).cbrt(), -x.cbrt());
}

#[test]
#[rustfmt::skip::macros(fbig)]
fn test_nth_root_equals_sqrt() {
    // nth_root(2, x) must match sqrt(x) exactly (value and rounding flag),
    // which exercises the full general nth-root path against the trusted sqrt.
    let binary_cases = [
        fbig!(0x3),
        fbig!(0x3000),
        fbig!(0xf),
        fbig!(0xffff),
        fbig!(0xfeed),
        fbig!(0x3).with_precision(200).value(),
        fbig!(0x1234).with_precision(80).value(),
    ];
    for x in &binary_cases {
        let by_sqrt = x.context().sqrt(x.repr());
        let by_nth = x.context().nth_root(2, x.repr());
        assert_eq!(by_sqrt, by_nth, "nth_root(2) != sqrt for {x:?}");
    }

    let decimal_cases = [
        dbig!(3),
        dbig!(2),
        dbig!(3000),
        dbig!(9999),
        dbig!(3).with_precision(60).value(),
    ];
    for x in &decimal_cases {
        let by_sqrt = x.context().sqrt(x.repr());
        let by_nth = x.context().nth_root(2, x.repr());
        assert_eq!(by_sqrt, by_nth, "nth_root(2) != sqrt for {x:?}");
    }
}

/// For toward-zero rounding (the binary FBig default), the correctly rounded
/// nth root `r` satisfies `r^n <= x < (r + ulp(r))^n`. The powers are evaluated
/// at unlimited precision so the bracketing comparison is exact.
#[rustfmt::skip::macros(fbig)]
fn assert_root_bracketed_bin(x: FBig, n: usize) {
    let r = x.nth_root(n);
    let ulp = r.ulp();
    let r = r.with_precision(0).value();
    let ulp = ulp.with_precision(0).value();
    let x = x.with_precision(0).value();

    let lower = r.clone().powi(IBig::from(n));
    let upper = (r.clone() + ulp).powi(IBig::from(n));
    assert!(
        lower <= x && x < upper,
        "nth_root({n}) bracketing failed for input: expected {lower:?} <= x < {upper:?}"
    );
}

#[test]
#[rustfmt::skip::macros(fbig)]
fn test_nth_root_rounding_binary() {
    let inputs = [
        fbig!(0x2),
        fbig!(0x3),
        fbig!(0x5),
        fbig!(0x9),
        fbig!(0x100),
        fbig!(0x1ff),
        fbig!(0x3000),
        fbig!(0xfeed),
        fbig!(0xdeadbeef),
        fbig!(0x3).with_precision(100).value(),
        fbig!(0x2).with_precision(64).value(),
        fbig!(0xfeed).with_precision(37).value(),
    ];
    for x in &inputs {
        for n in [2usize, 3, 5, 7, 10, 13] {
            assert_root_bracketed_bin(x.clone(), n);
        }
    }
}

/// For nearest rounding (the decimal DBig default), the correctly rounded nth
/// root `r` lies within one ulp of the true root, so
/// `(r - ulp)^n < x < (r + ulp)^n`.
fn assert_root_within_ulp_dec(x: DBig, n: usize) {
    let r = x.nth_root(n);
    let ulp = r.ulp();
    let r = r.with_precision(0).value();
    let ulp = ulp.with_precision(0).value();
    let x = x.with_precision(0).value();

    let lower = (r.clone() - ulp.clone()).powi(IBig::from(n));
    let upper = (r + ulp).powi(IBig::from(n));
    assert!(
        lower < x && x < upper,
        "nth_root({n}) bracketing failed for input: expected {lower:?} < x < {upper:?}"
    );
}

#[test]
fn test_nth_root_rounding_decimal() {
    let inputs = [
        dbig!(2),
        dbig!(3),
        dbig!(10),
        dbig!(2000),
        dbig!(99999),
        dbig!(2).with_precision(50).value(),
        dbig!(123).with_precision(40).value(),
    ];
    for x in &inputs {
        for n in [2usize, 3, 5, 7] {
            assert_root_within_ulp_dec(x.clone(), n);
        }
    }
}

#[test]
#[should_panic]
fn test_sqrt_unlimited_precision() {
    let _ = dbig!(2).with_precision(0).value().sqrt();
}

#[test]
#[should_panic]
fn test_sqrt_inf() {
    let _ = DBig::INFINITY.sqrt();
}

#[test]
#[should_panic]
fn test_sqrt_negative() {
    let _ = DBig::NEG_ONE.sqrt();
}

#[test]
#[should_panic]
fn test_nth_root_zero_degree() {
    let _ = dbig!(8).nth_root(0);
}

#[test]
#[should_panic]
fn test_nth_root_even_of_negative() {
    let _ = dbig!(-4).nth_root(2);
}

#[test]
#[should_panic]
fn test_cbrt_inf() {
    let _ = DBig::INFINITY.cbrt();
}

#[test]
#[should_panic]
fn test_cbrt_unlimited_precision() {
    let _ = dbig!(2).with_precision(0).value().cbrt();
}

// ---- root/sqrt/hypot regressions moved from float/src/root.rs ----

fn r2(sig: i32, exp: isize) -> Repr<2> {
    Repr::new(sig.into(), exp)
}

fn check_hypot_exact_triples<R: ErrorBounds>(ctx: Context<R>) {
    let mk = |v: i32| Repr::<2>::new(v.into(), 0);
    // Pythagorean triples: the result is exactly representable, so under a directed mode it
    // sits on a one-sided preimage boundary. The closure must terminate (radius 0 from the
    // all-exact `sqrt(large²+small²)` chain) rather than infinite-retry.
    for (a, b, h) in [(3, 4, 5), (5, 12, 13), (8, 15, 17)] {
        let r = ctx.hypot(&mk(a), &mk(b)).unwrap().value();
        assert_eq!(r.repr().significand(), &h.into(), "hypot({a}, {b})");
    }
}

// sqrt under directed modes must bracket the true value (issue #99): for a positive
// non-square x, sqrt_down(x)² < x < sqrt_up(x)² and the two results differ. The inputs
// 6 = 3·2¹ and 24 = 3·2³ exercise the p+1-digit integer-root path (even digit count, odd
// exponent) whose sticky remainder the old code rounded the wrong way under Up/Away. Every
// input here has a non-square odd part, so x is never a perfect square at any exponent.
#[test]
fn test_sqrt_directed_modes_bracket() {
    for (x, exp) in [
        (3i32, 0isize),
        (5, -1),
        (6, 0),
        (7, 3),
        (10, -3),
        (24, 0),
        (30, 1),
    ] {
        let input = Repr::<2>::new(IBig::from(x), exp);
        for p in [20usize, 50, 100, 500] {
            let down = Context::<mode::Down>::new(p)
                .sqrt(&input)
                .unwrap()
                .value()
                .with_precision(0)
                .value();
            let up = Context::<mode::Up>::new(p)
                .sqrt(&input)
                .unwrap()
                .value()
                .with_precision(0)
                .value();
            let x = FBig::<mode::HalfEven>::from_repr(input.clone(), Context::new(0));
            // squares at unlimited precision are exact, so these comparisons are exact
            assert!(&down * &down < x, "sqrt({input:?}) @ p{p}: Down bound too high");
            assert!(&up * &up > x, "sqrt({input:?}) @ p{p}: Up bound too low");
            assert!(down < up, "sqrt({input:?}) @ p{p}: Down == Up on a non-square");
        }
    }
}

// Perfect squares are exact under every mode and yield identical Down/Up results.
#[test]
fn test_sqrt_perfect_square_is_exact() {
    for (input, root) in [
        (r2(1, 2), r2(1, 1)),
        (r2(9, -2), r2(3, -1)),
        (r2(25, -4), r2(5, -2)),
    ] {
        for p in [20usize, 50, 100, 500] {
            let r = Context::<mode::HalfEven>::new(p).sqrt(&input).unwrap();
            assert!(matches!(r, Exact(..)), "sqrt({input:?}) @ p{p} should be exact");
            assert_eq!(r.value().repr(), &root);
            assert_eq!(
                Context::<mode::Down>::new(p)
                    .sqrt(&input)
                    .unwrap()
                    .value()
                    .repr(),
                &root
            );
            assert_eq!(
                Context::<mode::Up>::new(p)
                    .sqrt(&input)
                    .unwrap()
                    .value()
                    .repr(),
                &root
            );
        }
    }
}

// The same class of bug at tiny precision: sqrt(1.75) = 1.3228… has the p+1-digit integer
// root 5 (= 5·2^-2 = 1.25), exactly the midpoint of the p2 neighbours 1 and 1.5 — but the
// inexact root's remainder puts the true value strictly above the midpoint, so HalfEven
// must round up to 1.5 (the old code tied down to 1.0).
#[test]
fn test_sqrt_p1_digit_root_midpoint() {
    let v = Context::<mode::HalfEven>::new(2)
        .sqrt(&r2(7, -2))
        .unwrap()
        .value();
    assert_eq!(v.repr(), &r2(3, -1));
    // the same input under Up/Down brackets 1.3228… correctly
    let up = Context::<mode::Up>::new(2)
        .sqrt(&r2(7, -2))
        .unwrap()
        .value();
    let down = Context::<mode::Down>::new(2)
        .sqrt(&r2(7, -2))
        .unwrap()
        .value();
    assert_eq!(up.repr(), &r2(3, -1));
    assert_eq!(down.repr(), &r2(1, 0));
}

// An exact p+1-digit root is rounded to the precision in one step: sqrt(1.5625) = 1.25 is
// exactly the midpoint of 1.0 and 1.5; ties to even picks the significand 10₂ -> 1.0. The
// result differs from the exact root, so the operation is still Inexact.
#[test]
fn test_sqrt_exact_p1_digit_root_ties_to_even() {
    let r = Context::<mode::HalfEven>::new(2).sqrt(&r2(25, -4)).unwrap();
    assert!(matches!(r, Inexact(..)));
    assert_eq!(r.value().repr(), &r2(1, 0));
}

// nth_root must round a precision+1-digit integer root in a single step (issue #100):
// the old code rounded the root to an integer first and re-rounded, which ties the wrong
// way exactly at midpoints of the coarse grid.
#[test]
fn test_nth_root_single_step_rounding() {
    // nth_root(2, 1.75) @ p2 HalfEven = 1.5 (see test_sqrt_p1_digit_root_midpoint)
    let v = Context::<mode::HalfEven>::new(2)
        .nth_root(2, &r2(7, -2))
        .unwrap()
        .value();
    assert_eq!(v.repr(), &r2(3, -1));

    // exact root one digit wider than the precision: nth_root(2, 2.25) = 1.5 @ p2
    let r = Context::<mode::HalfEven>::new(2)
        .nth_root(2, &r2(9, -2))
        .unwrap();
    assert!(matches!(r, Exact(..)));
    assert_eq!(r.value().repr(), &r2(3, -1));

    // directed modes bracket on the same input
    let up = Context::<mode::Up>::new(2)
        .nth_root(2, &r2(7, -2))
        .unwrap()
        .value();
    let down = Context::<mode::Down>::new(2)
        .nth_root(2, &r2(7, -2))
        .unwrap()
        .value();
    assert_eq!(up.repr(), &r2(3, -1));
    assert_eq!(down.repr(), &r2(1, 0));

    // agreement with sqrt on a perfect square: nth_root(2, 16) @ p5 = 4
    let v = Context::<mode::HalfEven>::new(5)
        .nth_root(2, &r2(1, 4))
        .unwrap()
        .value();
    assert_eq!(v.repr(), &r2(1, 2));
}

#[test]
#[should_panic]
fn test_fbig_sqrt_negative_panics() {
    // sqrt(-1) is out of domain; the FBig layer panics.
    let neg_one = FBig::<mode::HalfEven>::try_from(-1.0f64).unwrap();
    let _ = neg_one.sqrt();
}

#[test]
fn test_hypot_pythagorean() {
    let ctx = Context::<mode::HalfEven>::new(53);
    let mk = |v: i32| Repr::<2>::new(v.into(), 0);
    // hypot(3, 4) = 5
    let r = ctx.hypot(&mk(3), &mk(4)).unwrap().value();
    assert_eq!(r.repr().significand(), &5.into());
    // hypot(5, 0) = 5
    let r = ctx.hypot(&mk(5), &mk(0)).unwrap().value();
    assert_eq!(r.repr().significand(), &5.into());
    // hypot(0, 0) = 0
    let r = ctx.hypot(&mk(0), &mk(0)).unwrap().value();
    assert!(r.repr().is_pos_zero());
    // hypot(inf, x) = +inf
    let r = ctx.hypot(&Repr::infinity(), &mk(3)).unwrap().value();
    assert!(r.repr().is_infinite());
    assert_eq!(r.repr().sign(), Sign::Positive);
}

#[test]
fn test_hypot_exact_under_directed_rounding() {
    check_hypot_exact_triples(Context::<mode::Down>::new(53));
    check_hypot_exact_triples(Context::<mode::Up>::new(53));
    check_hypot_exact_triples(Context::<mode::Zero>::new(53));
}

#[test]
fn test_hypot_no_spurious_overflow() {
    // a value whose square would collide with the +inf sentinel exponent, but whose
    // hypot is itself representable: hypot(a, 0) = |a| must not overflow via a².
    let ctx = Context::<mode::HalfEven>::new(53);
    // exponent near isize::MAX/2 so that a² would overflow, but |a| is fine
    let a = Repr::<2>::new(ibig!(3), isize::MAX / 2);
    let r = ctx.hypot(&a, &Repr::<2>::zero()).unwrap().value();
    assert_eq!(r.repr().exponent(), isize::MAX / 2);
}

#[test]
fn test_hypot_extreme_exponents_rescale_both_operands() {
    // Both operands past the scale-down threshold (`k > 0`): the `B⁻ᵏ` rescale → square →
    // root → `B^k` scale-back chain must keep the value (the zero-operand test above never
    // exercises the shifted `small` operand). `4·2^e` normalizes to `1·2^(e+2)`, so the
    // *smaller* value carries the larger raw exponent — the regression: `k` was derived
    // from `large`'s exponent only, and the non-exact `hypot(7·2^e, 4·2^e)` died on
    // `Err(Overflow)` through small's square.
    let ctx = Context::<mode::HalfEven>::new(53);
    let e = isize::MAX / 2 + 10; // large enough that k > 0
    let a = Repr::<2>::new(ibig!(3), e);
    let b = Repr::<2>::new(ibig!(4), e);
    let r = ctx.hypot(&a, &b).unwrap().value();
    assert_eq!(r.repr().significand(), &5.into(), "hypot(3·B^e, 4·B^e) = 5·B^e");
    assert_eq!(r.repr().exponent(), e);
    // the non-exact value (√65 · 2^e): a power-of-two rescale of the moderate-exponent
    // result — same significand, exponent shifted by e
    let a7 = Repr::<2>::new(ibig!(7), e);
    let r = ctx.hypot(&a7, &b).unwrap().value();
    let base = ctx
        .hypot(&Repr::<2>::new(ibig!(7), 0), &Repr::<2>::new(ibig!(4), 0))
        .unwrap()
        .value();
    let expect = Repr::<2>::new(base.repr().significand().clone(), base.repr().exponent() + e);
    assert_eq!(r.repr(), &expect, "hypot(7·2^e, 4·2^e) = √65·2^e");
}

/// A perfect square in a *non-power-of-two* base must certify under every rounding mode,
/// the one-sided directed ones included.
///
/// Regression: `sqrt`'s Ziv closure reported a blanket `value.ulp()` radius, never zero, and
/// no `r > 0` fits inside `Down`'s preimage `[y, y+ulp)` — so an exactly-representable root
/// could not be certified at all. `sqrt(4)` in base 10 under `Down`/`Up`/`Zero` doubled its
/// working precision until the retry budget ran out (~10^8 digits) instead of returning `2`.
/// The root is now wrapped as a [`Ball`], so an exact result carries `rad == 0`.
#[test]
fn test_sqrt_exact_root_certifies_under_directed_rounding() {
    // (input, expected exact root) — perfect squares, and a non-square for contrast
    let cases: [(i64, isize, i64, isize, bool); 4] = [
        (4, 0, 2, 0, true),
        (100, 0, 10, 0, true),
        (9, 0, 3, 0, true),
        (25, -2, 5, -1, true), // 0.25 → 0.5
    ];
    macro_rules! check {
        ($m:ty, $name:expr) => {
            for (sig, exp, root_sig, root_exp, exact) in cases {
                let x = Repr::<10>::new(IBig::from(sig), exp);
                let r = Context::<$m>::new(10).sqrt::<10>(&x).unwrap();
                let want = Repr::<10>::new(IBig::from(root_sig), root_exp);
                assert_eq!(matches!(r, Exact(_)), exact, "{}: sqrt({sig}e{exp}) exactness", $name);
                assert_eq!(r.value().repr(), &want, "{}: sqrt({sig}e{exp})", $name);
            }
        };
    }
    check!(mode::Down, "Down");
    check!(mode::Up, "Up");
    check!(mode::Zero, "Zero");
    check!(mode::HalfEven, "HalfEven");
    check!(mode::HalfAway, "HalfAway");
}

#[test]
fn test_nth_root_odd_base() {
    // Odd bases take the exact midpoint-comparison path (the extra-digit trick is
    // only defined for even bases).
    type F3Zero = FBig<mode::Zero, 3>;

    // Exact roots in base 3: sqrt(9) = 3, cbrt(8) = 2, cbrt(-8) = -2.
    let ctx = Context::<mode::HalfEven>::new(5);
    let nine = Repr::<3>::new(IBig::from(9), 0);
    let r = ctx.nth_root(2, &nine).unwrap();
    assert!(matches!(r, Exact(_)));
    assert_eq!(r.value().repr(), &Repr::<3>::new(IBig::from(3), 0));

    let eight = Repr::<3>::new(IBig::from(8), 0);
    let r = Context::<mode::Zero>::new(5).nth_root(3, &eight).unwrap();
    assert!(matches!(r, Exact(_)));
    assert_eq!(r.value().repr(), &Repr::<3>::new(IBig::from(2), 0));

    let neg_eight = Repr::<3>::new(IBig::from(-8), 0);
    let r = Context::<mode::Zero>::new(5)
        .nth_root(3, &neg_eight)
        .unwrap();
    assert!(matches!(r, Exact(_)));
    assert_eq!(r.value().repr(), &Repr::<3>::new(IBig::from(-2), 0));

    // Directed rounding on a non-exact odd-base root: r^n <= x < (r + ulp)^n.
    for p in [3usize, 20] {
        for n in [2usize, 3, 5] {
            let x =
                F3Zero::from_repr(Repr::<3>::new(IBig::from(2), 0), Context::<mode::Zero>::new(p));
            let r = x.nth_root(n);
            let ulp = r.ulp();
            let r0 = r.with_precision(0).value();
            let ulp0 = ulp.with_precision(0).value();
            let x0 = x.with_precision(0).value();
            let lower = r0.clone().powi(IBig::from(n));
            let upper = (r0 + ulp0).powi(IBig::from(n));
            assert!(lower <= x0 && x0 < upper, "base-3 nth_root({n}) p={p} bracketing failed");
        }
    }
}

#[test]
fn test_nth_root_fast_path_decimal() {
    let x3 = dbig!(3).repr().clone();

    // Fixed p=100-digit, n=251 inexact anchor (100 * 251 >= 25_000, decimal fast path active).
    let expected = dbig!(1004386534187677185450877363759747695744254040861978414352772923595569523569808161798126351278806613e-99).repr().clone();
    match Context::<mode::HalfEven>::new(100).nth_root::<10>(251, &x3) {
        Ok(Inexact(v, NoOp)) => assert_eq!(v.repr(), &expected),
        other => panic!("decimal p=100, n=251 fast-path anchor mismatch: {other:?}"),
    }

    // Fast-path exactness shortcut for an exact decimal root at the same gate.
    fn assert_exact<R: Round>(x: &Repr<10>, n: usize, expected: &Repr<10>) {
        let r = Context::<R>::new(100).nth_root(n, x).unwrap();
        assert!(matches!(r, Exact(_)));
        assert_eq!(r.value().repr(), expected);
    }
    let three = dbig!(3).repr().clone();
    let neg_three = dbig!(-3).repr().clone();
    let x_exact = Repr::<10>::new(IBig::from(UBig::from(3u8).pow(251)), 0);
    let neg_x_exact = Repr::<10>::new(-IBig::from(UBig::from(3u8).pow(251)), 0);
    assert_exact::<mode::HalfEven>(&x_exact, 251, &three);
    assert_exact::<mode::HalfAway>(&x_exact, 251, &three);
    assert_exact::<mode::Zero>(&x_exact, 251, &three);
    assert_exact::<mode::Up>(&x_exact, 251, &three);
    assert_exact::<mode::Down>(&x_exact, 251, &three);
    assert_exact::<mode::HalfEven>(&neg_x_exact, 251, &neg_three);

    // Decimal midpoint at p=100 digits: m = 1 + 5e-100 lies between the p-digit
    // neighbours 1 and 1 + 1e-99. x = m^251 +/- 10^(249*100) / 10^(251*100)
    // puts the true root just above / below the midpoint, forcing guard growth.
    let p = 100usize;
    let n = 251usize;
    let m_num = UBig::from(10u8).pow(p) + UBig::from(5u8);
    let m_pow = m_num.pow(n);
    let delta = UBig::from(10u8).pow((n - 2) * p);
    let lower = dbig!(1).repr().clone();
    let upper =
        Repr::<10>::new(IBig::from(UBig::from(10u8).pow(p - 1) + UBig::ONE), -((p - 1) as isize));

    let above = Repr::<10>::new(IBig::from(&m_pow + &delta), -((n * p) as isize));
    let below = Repr::<10>::new(IBig::from(&m_pow - &delta), -((n * p) as isize));
    let r_above = Context::<mode::HalfEven>::new(p)
        .nth_root::<10>(n, &above)
        .unwrap();
    assert!(matches!(r_above, Inexact(..)));
    assert_eq!(r_above.value().repr(), &upper);
    let r_below = Context::<mode::HalfEven>::new(p)
        .nth_root::<10>(n, &below)
        .unwrap();
    assert!(matches!(r_below, Inexact(..)));
    assert_eq!(r_below.value().repr(), &lower);
    let r_up = Context::<mode::Up>::new(p)
        .nth_root::<10>(n, &below)
        .unwrap();
    assert_eq!(r_up.value().repr(), &upper);
    let r_down = Context::<mode::Down>::new(p)
        .nth_root::<10>(n, &above)
        .unwrap();
    assert_eq!(r_down.value().repr(), &lower);
}

#[test]
fn test_nth_root_decimal_extra_digit_rounding() {
    // Even non-binary base: sqrt(1.5625) = 1.25 is exactly the midpoint of the
    // p=2 decimal neighbours 1.2 and 1.3.
    let x = Repr::<10>::new(IBig::from(15625), -4);
    let r = Context::<mode::HalfEven>::new(2).nth_root(2, &x).unwrap();
    assert!(matches!(r, Inexact(..)));
    assert_eq!(r.value().repr(), &Repr::<10>::new(IBig::from(12), -1));

    let r = Context::<mode::HalfAway>::new(2).nth_root(2, &x).unwrap();
    assert!(matches!(r, Inexact(..)));
    assert_eq!(r.value().repr(), &Repr::<10>::new(IBig::from(13), -1));

    // Exact root with a zero dropped digit stays Exact at the target precision.
    let x = Repr::<10>::new(IBig::from(144), -2); // 1.44 = 1.2^2
    let r = Context::<mode::HalfEven>::new(2).nth_root(2, &x).unwrap();
    assert!(matches!(r, Exact(..)));
    assert_eq!(r.value().repr(), &Repr::<10>::new(IBig::from(12), -1));
}

#[test]
fn test_nth_root_fast_path_precision_sweep() {
    let x3 = fbig!(0x3).repr().clone();
    // Exercise the four mandated precision settings; p = 500 bits, n = 70 stays
    // on the exact path, while p = 500 bits, n = 101 engages the Newton/Ziv fast
    // path (checked below with a fixed anchor and its rounding flag).
    for p in [20usize, 50, 100, 500] {
        for n in [3usize, 7, 70] {
            let x =
                FBig::<mode::HalfEven>::from_repr(x3.clone(), Context::<mode::HalfEven>::new(p));
            let r = x.nth_root(n);
            let ulp = r.ulp();
            let r0 = r.with_precision(0).value();
            let ulp0 = ulp.with_precision(0).value();
            let x0 = x.with_precision(0).value();
            let lower = (r0.clone() - ulp0.clone()).powi(IBig::from(n));
            let upper = (r0 + ulp0).powi(IBig::from(n));
            assert!(lower < x0 && x0 < upper, "nth_root({n}) @ p={p} bracketing failed");
        }
    }

    // p = 500 bits, n = 101 passes the fast-path gate (500 * 101 >= 25_000).
    let expected = fbig!(0x81665fe174dcab52c5bbbaaff0ab231cf2488391a554efdae9e33e0fd915c144c949af6a8c965d26dd6c229c7aba8bcfb902318931fb63f6790ef703928ebp-499).repr().clone();
    match Context::<mode::HalfEven>::new(500).nth_root::<2>(101, &x3) {
        Ok(Inexact(v, NoOp)) => assert_eq!(v.repr(), &expected),
        other => panic!("p=500, n=101 fast-path anchor mismatch: {other:?}"),
    }
}

#[test]
fn test_nth_root_fast_path_exact_and_retry_binary() {
    fn assert_exact<R: Round>(x: &Repr<2>, n: usize, expected: &Repr<2>) {
        let r = Context::<R>::new(1000).nth_root(n, x).unwrap();
        assert!(matches!(r, Exact(_)));
        assert_eq!(r.value().repr(), expected);
    }
    // Fast-path exactness shortcut: 3^60 (even order) and (-3)^63 (odd order).
    let x60 = Repr::<2>::new(IBig::from(UBig::from(3u8).pow(60)), 0);
    let x63 = Repr::<2>::new(-IBig::from(UBig::from(3u8).pow(63)), 0);
    let three = fbig!(0x3).repr().clone();
    let neg_three = fbig!(-0x3).repr().clone();
    assert_exact::<mode::HalfEven>(&x60, 60, &three);
    assert_exact::<mode::HalfAway>(&x60, 60, &three);
    assert_exact::<mode::Zero>(&x60, 60, &three);
    assert_exact::<mode::Away>(&x60, 60, &three);
    assert_exact::<mode::Up>(&x60, 60, &three);
    assert_exact::<mode::Down>(&x60, 60, &three);
    assert_exact::<mode::HalfEven>(&x63, 63, &neg_three);

    // Midpoint at p bits: m = 1 + 2^-p lies between the p-bit neighbours
    // 1 and 1 + 2^-(p-1). x = m^7 +/- 2^((7-2)p) / 2^(7p) puts the true root
    // just above / below the midpoint, forcing the Ziv-style guard to grow.
    let p = 3600usize;
    let n = 7usize;
    let m_num = (UBig::ONE << p) + UBig::ONE;
    let m_pow = m_num.pow(n);
    let delta = UBig::ONE << ((n - 2) * p);
    let lower = fbig!(0x1).repr().clone();
    let upper = Repr::<2>::new(IBig::from((UBig::ONE << (p - 1)) + UBig::ONE), -((p - 1) as isize));

    let above = Repr::<2>::new(IBig::from(&m_pow + &delta), -((n * p) as isize));
    let below = Repr::<2>::new(IBig::from(&m_pow - &delta), -((n * p) as isize));
    let r_above = Context::<mode::HalfEven>::new(p)
        .nth_root(n, &above)
        .unwrap();
    assert!(matches!(r_above, Inexact(..)));
    assert_eq!(r_above.value().repr(), &upper);
    let r_below = Context::<mode::HalfEven>::new(p)
        .nth_root(n, &below)
        .unwrap();
    assert!(matches!(r_below, Inexact(..)));
    assert_eq!(r_below.value().repr(), &lower);
    let r_up = Context::<mode::Up>::new(p).nth_root(n, &below).unwrap();
    assert_eq!(r_up.value().repr(), &upper);
    let r_down = Context::<mode::Down>::new(p).nth_root(n, &above).unwrap();
    assert_eq!(r_down.value().repr(), &lower);

    // Exact root exactly on the midpoint with p+1 significand bits: the fast
    // path declines (root wider than p digits) and the exact path resolves the tie.
    let tie = Repr::<2>::new(IBig::from(m_pow), -((n * p) as isize));
    let r_even = Context::<mode::HalfEven>::new(p).nth_root(n, &tie).unwrap();
    assert!(matches!(r_even, Inexact(..)));
    assert_eq!(r_even.value().repr(), &lower);
    let r_away = Context::<mode::HalfAway>::new(p).nth_root(n, &tie).unwrap();
    assert!(matches!(r_away, Inexact(..)));
    assert_eq!(r_away.value().repr(), &upper);
}
