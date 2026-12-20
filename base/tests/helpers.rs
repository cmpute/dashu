//! Helpers shared by the integration-test files.
//!
//! Each integration-test target includes this file with `mod helpers;` and
//! uses only part of it, so unused items are expected in every target.
#![allow(dead_code)]

/// Shared proptest configuration: `base_cases` is calibrated per block (see
/// the test migration notes); `DASHU_PROPTEST_SCALE` scales every block by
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
