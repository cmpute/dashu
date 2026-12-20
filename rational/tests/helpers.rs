//! Helpers shared by the integration-test files.
//!
//! Each integration-test target includes this file with `mod helpers;` and
//! uses only part of it, so unused items are expected in every target.
#![allow(dead_code)]

use dashu_int::{IBig, UBig};
use dashu_ratio::RBig;
use proptest::prelude::*;

/// Shared proptest configuration: `base_cases` is calibrated per block;
/// `DASHU_PROPTEST_SCALE` scales every block by
/// the same factor (default 1.0). Do not set `PROPTEST_CASES` in CI: the
/// proptest 1.7 macro contextualizes the supplied config and would overwrite
/// these cases with the absolute environment value.
pub fn proptest_config(base_cases: u32) -> proptest::test_runner::Config {
    let scale = std::env::var("DASHU_PROPTEST_SCALE")
        .ok()
        .and_then(|s| s.parse::<f64>().ok())
        .filter(|s| s.is_finite() && *s > 0.0)
        .unwrap_or(1.0);
    let cases = ((base_cases as f64) * scale).round().max(1.0) as u32;
    proptest::test_runner::Config {
        cases,
        max_shrink_iters: 1024,
        ..Default::default()
    }
}

/// Generate an arbitrary rational value with a nonzero denominator.
pub fn rbig_strategy() -> impl Strategy<Value = RBig> {
    (any::<i64>(), any::<u64>())
        .prop_filter("nonzero denominator", |(_, d)| *d != 0)
        .prop_map(|(n, d)| RBig::from_parts(IBig::from(n), UBig::from(d)))
}

/// Generate an arbitrary nonzero rational value.
pub fn nonzero_rbig_strategy() -> impl Strategy<Value = RBig> {
    rbig_strategy().prop_filter("nonzero value", |c| c.numerator() != &IBig::ZERO)
}

/// Generate a rational with a numerator in `-max_abs_num..=max_abs_num` and a
/// denominator in `1..=max_den`.
pub fn bounded_rbig_strategy(max_abs_num: i64, max_den: u64) -> impl Strategy<Value = RBig> {
    (-max_abs_num..=max_abs_num, 1..=max_den)
        .prop_map(|(n, d)| RBig::from_parts(IBig::from(n), UBig::from(d)))
}

/// A small rational paired with a radix in `2..=36`, for parse/format round trips.
pub fn parse_format_strategy() -> impl Strategy<Value = (RBig, u8)> {
    (bounded_rbig_strategy(64, 64), 2u8..=36)
}

/// All reduced fractions in `[-3, 3]` with denominator at most `limit`, sorted.
pub fn farey_fractions(limit: u32) -> Vec<RBig> {
    let mut farey = Vec::new();
    for den in 1..=limit {
        for num in -3 * den as i32..=3 * den as i32 {
            farey.push(RBig::from_parts(num.into(), den.into()));
        }
    }
    farey.sort();
    farey.dedup();
    farey
}

/// Cap on the denominator searched by [`simplest_in_by_search`].
pub const MAX_SEARCH_DEN: u32 = 64;

/// The simplest number of the open interval `(lower, upper)` found by enumeration.
///
/// The search is capped at [`MAX_SEARCH_DEN`] so malformed test inputs cannot loop
/// forever. The simplest rational between two fractions with denominators `b` and `d`
/// has a denominator of at most `b + d`, well below the cap for the bounded test inputs.
pub fn simplest_in_by_search(lower: &RBig, upper: &RBig) -> RBig {
    assert!(lower < upper, "search interval must be non-empty: ({lower}, {upper})");
    for den in 1..=MAX_SEARCH_DEN {
        // the candidates with this denominator, by increasing magnitude of the numerator
        let mut best: Option<RBig> = None;
        let lo = (lower * RBig::from(den)).floor();
        let hi = (upper * RBig::from(den)).ceil();
        let mut num = lo;
        while num <= hi {
            let candidate = RBig::from_parts(num.clone(), den.into());
            if candidate > *lower && candidate < *upper && candidate.denominator() == &den.into() {
                let better = match &best {
                    None => true,
                    Some(b) => candidate.is_simpler_than(b),
                };
                if better {
                    best = Some(candidate);
                }
            }
            num += IBig::ONE;
        }
        if let Some(best) = best {
            return best;
        }
    }
    panic!("no rational in ({lower}, {upper}) with denominator at most {MAX_SEARCH_DEN}");
}

#[macro_export]
macro_rules! ubig {
    ($val:tt) => {{
        const STR: &::core::primitive::str = ::core::stringify!($val);
        ::core::result::Result::expect(
            ::dashu_int::UBig::from_str_with_radix_prefix(STR),
            "invalid number",
        )
        .0
    }};
    ($val:tt base $radix:literal) => {{
        const STR: &::core::primitive::str = ::core::stringify!($val);
        let s =
            ::core::option::Option::unwrap_or(::core::primitive::str::strip_prefix(STR, "_"), STR);
        ::core::result::Result::expect(
            ::dashu_int::UBig::from_str_radix(s, $radix),
            "invalid number",
        )
    }};
}

#[macro_export]
macro_rules! ibig {
    (- $val:tt) => {
        - <::dashu_int::IBig as ::core::convert::From<::dashu_int::UBig>>::from($crate::ubig!($val))
    };
    (- $val:tt base $radix:literal) => {
        - <::dashu_int::IBig as ::core::convert::From<::dashu_int::UBig>>::from(
            $crate::ubig!($val base $radix)
        )
    };
    ($val:tt) => {
        <::dashu_int::IBig as ::core::convert::From<::dashu_int::UBig>>::from($crate::ubig!($val))
    };
    ($val:tt base $radix:literal) => {
        <::dashu_int::IBig as ::core::convert::From<::dashu_int::UBig>>::from(
            $crate::ubig!($val base $radix)
        )
    };
}

/// Create a RBig instance from literal
#[macro_export]
macro_rules! rbig {
    ($val:tt) => {
        ::dashu_ratio::RBig::from_parts($crate::ibig!($val), ::dashu_int::UBig::ONE)
    };
    (-$val:tt) => {
        ::dashu_ratio::RBig::from_parts($crate::ibig!(-$val), ::dashu_int::UBig::ONE)
    };
    ($num:tt / $den:tt) => {
        ::dashu_ratio::RBig::from_parts($crate::ibig!($num), $crate::ubig!($den))
    };
    (-$num:tt / $den:tt) => {
        ::dashu_ratio::RBig::from_parts($crate::ibig!(-$num), $crate::ubig!($den))
    };
    (~$val:tt) => {
        ::dashu_ratio::Relaxed::from_parts($crate::ibig!($val), ::dashu_int::UBig::ONE)
    };
    (~-$val:tt) => {
        ::dashu_ratio::Relaxed::from_parts($crate::ibig!(-$val), ::dashu_int::UBig::ONE)
    };
    (~$num:tt / $den:tt) => {
        ::dashu_ratio::Relaxed::from_parts($crate::ibig!($num), $crate::ubig!($den))
    };
    (~-$num:tt / $den:tt) => {
        ::dashu_ratio::Relaxed::from_parts($crate::ibig!(-$num), $crate::ubig!($den))
    };
}
