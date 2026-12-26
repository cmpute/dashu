//! Cache behavior and `CachedFBig` parity regressions (moved from the source crate).

mod helpers;

use core::cell::RefCell;
use std::rc::Rc;

use dashu_float::ops::NthRoot;
use dashu_float::round::mode;
use dashu_float::{CachedFBig, ConstCache, Context, FBig, Repr};

fn handle() -> Rc<RefCell<ConstCache>> {
    Rc::new(RefCell::new(ConstCache::new()))
}

/// An `FBig` with value `n` at the given precision (so inexact results match the
/// `CachedFBig` operands built at the same precision).
fn fbig(n: i32, prec: usize) -> FBig<mode::HalfAway, 10> {
    FBig::from_repr(Repr::new(n.into(), 0), Context::new(prec))
}

#[test]
fn test_pi_matches_fbig() {
    for &precision in &[10usize, 50, 100] {
        let h = handle();
        let cached = CachedFBig::<mode::HalfAway, 10>::pi(precision, &h).into_fbig();
        let direct = FBig::<mode::HalfAway, 10>::pi(precision);
        assert_eq!(cached, direct, "pi mismatch at precision {precision}");
    }
}

#[test]
fn test_transcendentals_match_fbig() {
    let x = CachedFBig::<mode::HalfAway, 10>::with_cache(
        dbig!(1.234).into_repr(), // 1.234
        Context::new(50),
    );
    let y = FBig::<mode::HalfAway, 10>::from_repr(dbig!(1.234).into_repr(), Context::new(50));

    assert_eq!(x.clone().ln().into_fbig(), y.clone().ln());
    assert_eq!(x.clone().exp().into_fbig(), y.clone().exp());
    assert_eq!(x.clone().sin().into_fbig(), y.clone().sin());
    assert_eq!(x.clone().cos().into_fbig(), y.clone().cos());
    assert_eq!(x.clone().exp_m1().into_fbig(), y.clone().exp_m1());
    assert_eq!(x.clone().ln_1p().into_fbig(), y.clone().ln_1p());
    assert_eq!(x.clone().log2().into_fbig(), y.clone().log2());
    assert_eq!(x.clone().log10().into_fbig(), y.clone().log10());
    assert_eq!(x.powf(&x.clone()).into_fbig(), y.clone().powf(&y));
}

#[test]
fn test_cache_extension_matches_scratch() {
    // Extending π 100 -> 1000 through one shared handle must equal a from-scratch compute.
    let h = handle();
    let _pi_100 = CachedFBig::<mode::HalfAway, 10>::pi(100, &h);
    let pi_1000 = CachedFBig::<mode::HalfAway, 10>::pi(1000, &h).into_fbig();
    let direct = Context::<mode::HalfAway>::new(1000).pi::<10>(None).value();
    assert_eq!(pi_1000, direct);
}

#[test]
fn test_cache_survives_arithmetic() {
    // a and b share one cache handle; the sum must keep it so the subsequent
    // ln() reuses the same shared cache.
    let h = handle();
    let a = CachedFBig::<mode::HalfAway, 10>::from_repr(
        dbig!(2).into_repr(),
        Context::new(30),
        h.clone(),
    );
    let b = CachedFBig::<mode::HalfAway, 10>::from_repr(
        dbig!(3).into_repr(),
        Context::new(30),
        h.clone(),
    );
    let sum_ln = (a.clone() + b.clone()).ln().into_fbig();
    let expected = (fbig(2, 30) + fbig(3, 30)).ln();
    assert_eq!(sum_ln, expected);
}

#[test]
fn test_arithmetic_matches_fbig() {
    let a = CachedFBig::<mode::HalfAway, 10>::with_cache(dbig!(2).into_repr(), Context::new(20));
    let b = CachedFBig::<mode::HalfAway, 10>::with_cache(dbig!(3).into_repr(), Context::new(20));

    assert_eq!((a.clone() + b.clone()).into_fbig(), fbig(2, 20) + fbig(3, 20));
    assert_eq!((a.clone() - b.clone()).into_fbig(), fbig(2, 20) - fbig(3, 20));
    assert_eq!((a.clone() * b.clone()).into_fbig(), fbig(2, 20) * fbig(3, 20));
    assert_eq!((a.clone() / b.clone()).into_fbig(), fbig(2, 20) / fbig(3, 20));
}

#[test]
fn test_debug_compiles() {
    let x =
        CachedFBig::<mode::HalfAway, 10>::with_cache(dbig!(1.234).into_repr(), Context::new(50));
    let s = format!("{:?}", x);
    assert!(s.contains("CachedFBig"));
}

#[test]
fn test_arithmetic_with_fbig() {
    let a = CachedFBig::<mode::HalfAway, 10>::with_cache(dbig!(2).into_repr(), Context::new(20));
    let b = fbig(3, 20);

    // CachedFBig op FBig — cache preserved (LHS)
    let c = a.clone() + b.clone();
    assert_eq!(c.into_fbig(), fbig(2, 20) + fbig(3, 20));

    // FBig op CachedFBig — cache preserved (RHS)
    let d = b.clone() + a.clone();
    assert_eq!(d.into_fbig(), fbig(3, 20) + fbig(2, 20));

    // Sub, Mul, Div
    assert_eq!((a.clone() - b.clone()).into_fbig(), fbig(2, 20) - fbig(3, 20));
    assert_eq!((a.clone() * b.clone()).into_fbig(), fbig(2, 20) * fbig(3, 20));
    assert_eq!((a.clone() / b.clone()).into_fbig(), fbig(2, 20) / fbig(3, 20));
}

#[test]
fn test_arithmetic_with_primitives() {
    let a = CachedFBig::<mode::HalfAway, 10>::with_cache(dbig!(2).into_repr(), Context::new(20));

    // CachedFBig op primitive
    assert_eq!((a.clone() + 3u8).into_fbig(), fbig(2, 20) + 3u8);
    assert_eq!((a.clone() - 3i32).into_fbig(), fbig(2, 20) - 3i32);
    assert_eq!((a.clone() * 4u64).into_fbig(), fbig(2, 20) * 4u64);

    // Primitive op CachedFBig
    assert_eq!((3u8 + a.clone()).into_fbig(), 3u8 + fbig(2, 20));
    assert_eq!((10i32 - a.clone()).into_fbig(), 10i32 - fbig(2, 20));
}

#[test]
fn test_cache_size() {
    // 12.345 (not 1.234): a unit-binade input needs no cached constant at all — the
    // reduction onto [1, 2) is exact and the reconstruction scale is zero — while a
    // two-digit integer part reconstructs through the cached ln(10).
    let x =
        CachedFBig::<mode::HalfAway, 10>::with_cache(dbig!(12.345).into_repr(), Context::new(50));
    let _ = x.ln();
    // After computing ln(1.234), the cache should have some state
    assert!(x.cache().total_terms() > 0);
    assert!(x.cache().total_words() > 0);
}

#[test]
fn test_cache_clear() {
    // 12.345, as in test_cache_size: the ln reconstruction consults the cache.
    let x =
        CachedFBig::<mode::HalfAway, 10>::with_cache(dbig!(12.345).into_repr(), Context::new(50));
    let before_clear = x.ln().into_fbig();
    assert!(x.cache().total_terms() > 0);

    x.clear_cache();
    assert_eq!(x.cache().total_terms(), 0);
    assert_eq!(x.cache().total_words(), 0);

    // After clearing, recomputation still produces the same result
    let after_clear = x.ln().into_fbig();
    assert_eq!(after_clear, before_clear);
}

#[test]
fn test_mirrored_methods_match_fbig() {
    let cached = CachedFBig::<mode::HalfAway, 10>::with_cache(
        dbig!(1.234).into_repr(), // 1.234
        Context::new(50),
    );
    let plain = cached.as_fbig().clone();

    // rounding / decomposition
    assert_eq!(cached.round().into_fbig(), plain.round());
    assert_eq!(cached.trunc().into_fbig(), plain.trunc());
    assert_eq!(cached.ceil().into_fbig(), plain.ceil());
    assert_eq!(cached.floor().into_fbig(), plain.floor());
    assert_eq!(cached.fract().into_fbig(), plain.fract());
    assert_eq!(cached.signum().into_fbig(), plain.signum());
    assert_eq!(cached.ulp_lb().into_fbig(), plain.ulp_lb());

    let (ci, cf) = cached.clone().split_at_point();
    let (pi, pf) = plain.clone().split_at_point();
    assert_eq!((ci.into_fbig(), cf.into_fbig()), (pi, pf));

    // roots / norms
    assert_eq!(cached.nth_root(2).into_fbig(), plain.nth_root(2));
    assert_eq!(NthRoot::nth_root(&cached, 2).into_fbig(), NthRoot::nth_root(&plain, 2));
    let other = CachedFBig::<mode::HalfAway, 10>::with_cache(
        dbig!(3.00).into_repr(), // 3.00
        Context::new(50),
    );
    assert_eq!(cached.hypot(&other).into_fbig(), plain.hypot(other.as_fbig()));

    // base conversion / quantize (types change, values agree)
    assert_eq!(cached.quantize(-1).value().into_fbig(), plain.quantize(-1).value());
    assert_eq!(cached.to_decimal().value().into_fbig(), plain.to_decimal().value());
    assert_eq!(cached.to_binary().value().into_fbig(), plain.to_binary().value());
    assert_eq!(
        cached.clone().with_base::<2>().value().into_fbig(),
        plain.clone().with_base::<2>().value()
    );
    assert_eq!(
        cached
            .clone()
            .with_base_and_precision::<2>(40)
            .value()
            .into_fbig(),
        plain.clone().with_base_and_precision::<2>(40).value()
    );
}

/// The ×u trig family must exist on the cached wrapper and agree with the `FBig`
/// originals — the mirror-API rule: code that compiles with `FBig` compiles unchanged
/// with `CachedFBig`. `u = 2` is deliberately absent: `tan_unit(0.5, 2)` is the `tan_pi`
/// pole, which would panic through `unwrap_fp`.
#[test]
fn test_trig_unit_family_matches_fbig() {
    let cached = CachedFBig::<mode::HalfAway, 10>::with_cache(
        dbig!(0.5000).into_repr(), // 0.5000
        Context::new(50),
    );
    let plain = cached.as_fbig().clone();
    for u in [3usize, 360, 4096] {
        assert_eq!(cached.sin_unit(u).into_fbig(), plain.sin_unit(u), "sin {u}");
        assert_eq!(cached.cos_unit(u).into_fbig(), plain.cos_unit(u), "cos {u}");
        assert_eq!(cached.tan_unit(u).into_fbig(), plain.tan_unit(u), "tan {u}");
        assert_eq!(cached.asin_unit(u).into_fbig(), plain.asin_unit(u), "asin {u}");
        assert_eq!(cached.acos_unit(u).into_fbig(), plain.acos_unit(u), "acos {u}");
        assert_eq!(cached.atan_unit(u).into_fbig(), plain.atan_unit(u), "atan {u}");
    }
}
