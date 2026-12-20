//! Public `ConstCache` behavior tests (moved from `float/src/math/cache.rs`).

use dashu_float::round::mode;
use dashu_float::{ConstCache, Context, DBig, FBig, Repr, Word};
use dashu_int::IBig;

#[test]
fn test_pi_matches_context() {
    // Cache miss must reproduce Context::pi exactly.
    for &precision in &[10usize, 50, 100] {
        let mut cache = ConstCache::new();
        let cached = cache.pi::<10, mode::HalfEven>(precision).value();
        let direct = Context::<mode::HalfEven>::new(precision)
            .pi::<10>(None)
            .value();
        assert_eq!(cached, direct, "pi mismatch at precision {precision}");
    }
}

#[test]
fn test_pi_lower_precision_reuses() {
    // Compute at high precision, then a lower-precision request must round
    // down from the cached state and still be correct.
    let mut cache = ConstCache::new();
    let _pi_high = cache.pi::<10, mode::HalfEven>(200).value();
    // the slot now holds >=200 terms; a 50-digit request reuses it
    let pi_50 = cache.pi::<10, mode::HalfEven>(50).value();
    let direct = Context::<mode::HalfEven>::new(50).pi::<10>(None).value();
    assert_eq!(pi_50, direct);
}

#[test]
fn test_pi_extension_matches_scratch() {
    // Extending 100 -> 1000 must be bit-identical to a from-scratch 1000-digit compute.
    let mut cache = ConstCache::new();
    let _pi_100 = cache.pi::<10, mode::HalfAway>(100).value();
    let pi_1000_extended = cache.pi::<10, mode::HalfAway>(1000).value();

    let direct = Context::<mode::HalfAway>::new(1000).pi::<10>(None).value();
    assert_eq!(pi_1000_extended, direct);
}

#[test]
fn test_iacoth_matches_context() {
    let mut cache = ConstCache::new();
    // ln2 / ln10 via cache must match ln(2)/ln(10) computed independently
    // through Context::ln (a different, atanh-based algorithm) at several precisions.
    for &precision in &[20usize, 45, 80] {
        let cached_ln2 = cache
            .ln2::<10, mode::Zero>(precision)
            .with_precision(precision)
            .value();
        let ln2_ctx = Context::<mode::Zero>::new(precision);
        let direct_ln2 = ln2_ctx.unwrap_fp(ln2_ctx.ln::<10>(&Repr::new(2.into(), 0), None));
        assert_eq!(cached_ln2, direct_ln2, "ln2 mismatch at precision {precision}");

        let cached_ln10 = cache
            .ln10::<10, mode::Zero>(precision)
            .with_precision(precision)
            .value();
        let ln10_ctx = Context::<mode::Zero>::new(precision);
        let direct_ln10 = ln10_ctx.unwrap_fp(ln10_ctx.ln::<10>(&Repr::new(10.into(), 0), None));
        assert_eq!(cached_ln10, direct_ln10, "ln10 mismatch at precision {precision}");
    }
}

#[test]
fn test_iacoth_extension_matches_scratch() {
    // Extend ln2 from low to high precision; result must match from-scratch.
    let mut cache = ConstCache::new();
    let _ln2_low = cache.ln2::<10, mode::HalfAway>(20);
    let ln2_high = cache.ln2::<10, mode::HalfAway>(120);

    let mut fresh = ConstCache::new();
    let direct = fresh.ln2::<10, mode::HalfAway>(120);
    assert_eq!(ln2_high, direct);
}

#[test]
fn test_ln_base() {
    // binary base: ln(base) == ln(2)
    let mut cache = ConstCache::new();
    let ln_base = cache.ln_base::<2, mode::HalfAway>(50);
    let ln2 = cache.ln2::<2, mode::HalfAway>(50);
    assert_eq!(ln_base, ln2);

    // power-of-two base: ln(8) = 3·ln(2)
    let ln8 = cache.ln_base::<8, mode::HalfAway>(50);
    let expected = 3u8 * cache.ln2::<8, mode::HalfAway>(50);
    assert_eq!(ln8.with_precision(50).value(), expected.with_precision(50).value());
}

#[test]
fn test_debug_shows_bigint_head_tail() {
    let mut cache = ConstCache::new();
    let _pi = cache.pi::<10, mode::HalfAway>(100); // populate the cache (value unused)
    let s = format!("{:?}", cache);
    assert!(s.contains("pi"));
    assert!(s.contains("num_terms"));
    // UBig/IBig Debug prints head..tail, so the output stays compact
    assert!(s.contains(".."), "Debug output should use head..tail truncation");
    assert!(s.len() < 512);
}

#[test]
fn test_sqrt_10005_cached_and_counted() {
    // Computing π caches the base-free √10005 isqrt; total_words counts it, and
    // clear() frees it.
    let mut cache = ConstCache::new();
    assert_eq!(cache.total_terms(), 0);
    assert_eq!(cache.total_words(), 0);

    let _pi = cache.pi::<10, mode::HalfAway>(200); // fills the cache (value unused)
                                                   // the isqrt is now cached (total_terms stays series-only; words include isqrt)
    assert!(cache.total_words() > 0);

    cache.clear();
    assert_eq!(cache.total_terms(), 0);
    assert_eq!(cache.total_words(), 0);

    // after clear, π recomputes from scratch and still matches the direct value
    let direct = Context::<mode::HalfAway>::new(50).pi::<10>(None).value();
    let after_clear = cache.pi::<10, mode::HalfAway>(50).value();
    assert_eq!(after_clear, direct);
}

#[test]
fn test_sqrt_10005_reuse_higher_precision() {
    // A high-precision π call caches a high-bit isqrt; a later lower-precision
    // call must reuse it (no recompute) and still be correct.
    let mut cache = ConstCache::new();
    let _high = cache.pi::<2, mode::HalfEven>(1000);
    let words_after_high = cache.total_words();

    let low = cache.pi::<2, mode::HalfEven>(100).value();
    // word count unchanged ⇒ isqrt (and series) were reused, not recomputed
    assert_eq!(cache.total_words(), words_after_high);

    let direct = Context::<mode::HalfEven>::new(100).pi::<2>(None).value();
    assert_eq!(low, direct);
}

/// `compute_e` (factorial binary splitting) and `exp(1)` (argument reduction,
/// Taylor series, and powering) are two independent algorithms for the same
/// value, so both must yield the identical correctly-rounded result.
#[test]
fn test_e_matches_exp_one() {
    fn check<const B: Word>(p: usize) {
        let ctx = Context::<mode::HalfAway>::new(p);
        let e_const = ctx.e::<B>().value();
        let exp_one = ctx
            .exp::<B>(&Repr::<B>::new(IBig::from(1), 0), None)
            .unwrap()
            .value();
        assert_eq!(e_const, exp_one, "e != exp(1) at precision {p}, base {B}");
    }
    for &p in &[1usize, 2, 5, 13, 50, 137, 500] {
        check::<10>(p);
        check::<2>(p);
    }
}

/// Ground-truth prefix of e (OEIS A001113), independent of the `exp` path.
/// The 45-decimal prefix is far from the precision-100 rounding boundary.
#[test]
fn test_e_known_decimal_prefix() {
    // e = 2.71828182845904523536028747135266249775724709369995957…
    let s = DBig::e(100).to_string();
    assert!(s.starts_with("2.718281828459045235360287471352662497757247093699"), "got {s}");
    // sanity: e is in (2, 3)
    let e = DBig::e(10);
    assert!(e > DBig::from(2u32));
    assert!(e < DBig::from(3u32));
}

/// π must round correctly at every precision — the Chudnovsky series accuracy
/// headroom must keep the truncation error well below 1 ulp.
#[test]
fn test_pi_no_off_by_one_ulp() {
    let pi_ref = FBig::<mode::Zero, 2>::pi(2048);
    for prec in 10..=1024 {
        let mid = Context::<mode::Zero>::new(prec).pi::<2>(None).value();
        let correct = pi_ref.clone().with_precision(prec).value();
        assert_eq!(mid.into_repr(), correct.into_repr(), "pi off by 1 ulp at prec={prec}");
    }
}
