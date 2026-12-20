//! Helpers shared by the integration-test files.
//!
//! Each integration-test target includes this file with `mod helpers;` and
//! uses only part of it, so unused items are expected in every target.
#![allow(dead_code)]

use core::str::FromStr as _;
use dashu_base::{Abs, AbsOrd};
use dashu_cmplx::{CBig, FBig};
use dashu_float::round::mode::{HalfAway, HalfEven};
use dashu_float::round::Round;
use dashu_int::Word;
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

/// Precision used by the property-test strategies.
pub const P: usize = 53;

/// Shared base-2 `FBig` strategy for property tests.
pub fn fbig_strategy() -> impl Strategy<Value = FBig<HalfEven, 2>> {
    (-(1i64 << 20)..(1i64 << 20), -10isize..10isize).prop_map(|(sig, exp)| {
        if sig == 0 {
            FBig::<HalfEven, 2>::ZERO.with_precision(P).value()
        } else {
            FBig::<HalfEven, 2>::from_parts(sig.into(), exp)
                .with_precision(P)
                .value()
        }
    })
}

/// Shared base-2 `CBig` strategy built from [`fbig_strategy`].
pub fn cbig_strategy() -> impl Strategy<Value = CBig<HalfEven, 2>> {
    (fbig_strategy(), fbig_strategy()).prop_map(|(re, im)| CBig::from_parts(re, im))
}

/// Modest-magnitude base-2 complex strategy (each part roughly `[0.25, 1.75]`):
/// for trig identities where large `|im|` would make `cosh²`/`sinh²` cancel and
/// where `asin`'s `iz + sqrt(1-z²)` must stay well-conditioned.
pub fn small_strategy() -> impl Strategy<Value = CBig<HalfEven, 2>> {
    (1i64..8, 1i64..8).prop_map(|(re_num, im_num)| {
        let re = FBig::<HalfEven, 2>::from_parts(re_num.into(), -2)
            .with_precision(P)
            .value();
        let im = FBig::<HalfEven, 2>::from_parts(im_num.into(), -2)
            .with_precision(P)
            .value();
        CBig::from_parts(re, im)
    })
}

/// True when `a` and `b` agree to within `k` ulps of `a` (both must have
/// limited precision unless they are equal).
pub fn within_ulps<R: Round, const B: Word>(a: &FBig<R, B>, b: &FBig<R, B>, k: u32) -> bool {
    if a == b {
        return true;
    }
    let diff = (a.clone() - b.clone()).abs();
    let bound = a.ulp() * FBig::<R, B>::from(k);
    diff.abs_cmp(&bound).is_le()
}

/// A precision-53 base-10 `HalfAway` float from an integer.
pub fn f(v: i32) -> FBig<HalfAway, 10> {
    FBig::from(v).with_precision(P).value()
}

/// A precision-53 base-10 `HalfAway` complex number from dynamic integer parts.
pub fn c(re: i32, im: i32) -> CBig<HalfAway, 10> {
    CBig::from_parts(f(re), f(im))
}

fn parse_cbig_coeff(s: &str) -> FBig<HalfAway, 10> {
    FBig::<HalfAway, 10>::from_str(s.trim())
        .unwrap_or_else(|_| panic!("invalid complex literal coefficient: {s:?}"))
}

fn try_parse_cbig_imag(s: &str) -> Option<FBig<HalfAway, 10>> {
    match s.trim() {
        "" | "+" => Some(FBig::ONE),
        "-" => Some(FBig::NEG_ONE),
        other => FBig::<HalfAway, 10>::from_str(other).ok(),
    }
}

fn normalize_cbig_precision(z: CBig<HalfAway, 10>) -> CBig<HalfAway, 10> {
    let p = P.max(z.precision());
    let (re, im) = z.into_parts();
    CBig::from_parts(re.with_precision(p).value(), im.with_precision(p).value())
}

/// Parse a decimal complex literal in the subset of `dashu_macros::cbig!`
/// syntax used by these tests: algebraic `a + bi` / `a - bi` / `bi` / `i`
/// or pair form `a, b`. The resulting value uses the complex test suite's
/// standard `CBig<HalfAway, 10>` type at precision `P` (or the literal's own
/// precision when larger). Hex/binary/octal and `base N` forms are not
/// supported by this test-local subset.
pub fn cbig_literal(src: &str) -> CBig<HalfAway, 10> {
    // `stringify!` inserts spaces around operators; strip them so the
    // algebraic/pair grammar sees a compact literal.
    let src: String = src.chars().filter(|c| !c.is_whitespace()).collect();
    let src = src.as_str();
    let z = if let Some((re_s, im_s)) = src.split_once(',') {
        CBig::from_parts(parse_cbig_coeff(re_s), parse_cbig_coeff(im_s))
    } else if !src.contains('i') {
        CBig::from(parse_cbig_coeff(src))
    } else {
        if src.bytes().filter(|&b| b == b'i').count() != 1 || !src.ends_with('i') {
            panic!("invalid complex literal: {src:?}");
        }
        let prefix = &src[..src.len() - 1];
        let mut parsed = None;
        for (pos, _) in prefix.rmatch_indices(['+', '-']) {
            if pos == 0 {
                continue;
            }
            let (re_s, im_s) = prefix.split_at(pos);
            if let (Ok(re), Some(im)) =
                (FBig::<HalfAway, 10>::from_str(re_s.trim()), try_parse_cbig_imag(im_s))
            {
                parsed = Some(CBig::from_parts(re, im));
                break;
            }
        }
        match parsed {
            Some(z) => z,
            None => {
                let im = try_parse_cbig_imag(prefix)
                    .unwrap_or_else(|| panic!("invalid complex literal: {src:?}"));
                CBig::from_parts(FBig::<HalfAway, 10>::ZERO, im)
            }
        }
    };
    normalize_cbig_precision(z)
}

/// Test-local literal macro mirroring the syntax (a subset) of
/// `dashu_macros::cbig!` for the suite's `CBig<HalfAway, 10>` constants.
#[macro_export]
macro_rules! cbig {
    ($($tt:tt)*) => {{
        $crate::helpers::cbig_literal(::core::stringify!($($tt)*))
    }};
}
