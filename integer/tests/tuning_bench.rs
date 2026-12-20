//! Contract test for the hidden tuning harness router (no timing bodies run).

use dashu_int::tuning_bench;
use std::collections::BTreeSet;

#[test]
fn tuning_bench_entries_and_validation() {
    let entries = tuning_bench::entries();
    assert!(!entries.is_empty(), "the harness must list its entries");

    let mut seen = BTreeSet::new();
    for &name in entries {
        assert!(seen.insert(name), "duplicate tuning entry: {name}");
        match tuning_bench::validate(name) {
            Ok(()) => {}
            Err(err) => assert!(
                err.contains("unavailable"),
                "known entry {name} rejected without an availability reason: {err}"
            ),
        }
    }

    let err = tuning_bench::validate("definitely_not_a_tuning_entry").unwrap_err();
    assert!(err.contains("unknown"), "unknown name error: {err}");
    let err = tuning_bench::run("definitely_not_a_tuning_entry").unwrap_err();
    assert!(err.contains("unknown"), "unknown run error: {err}");
}
