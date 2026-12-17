//! Helpers shared by the integration-test files.

// Each integration-test target includes this file with `mod helpers;` and
// uses only part of it, so unused items are expected in every target.
#![allow(dead_code)]

use dashu_int::ops::PartialEuclid;
use dashu_int::{UBig, Word};

pub const WORD_BITS: usize = Word::BITS as usize;

/// Run `f` with the environment variables set, restoring the process
/// environment afterwards. The values are process-global: only one test per
/// binary may use this at a time.
pub fn with_env<T>(vars: &[(&str, &str)], f: impl FnOnce() -> T) -> T {
    for (name, value) in vars {
        std::env::set_var(name, value);
    }
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(f));
    for (name, _) in vars {
        std::env::remove_var(name);
    }
    match result {
        Ok(v) => v,
        Err(e) => {
            let message = e
                .downcast_ref::<String>()
                .map(String::as_str)
                .or_else(|| e.downcast_ref::<&str>().copied())
                .unwrap_or_default();
            panic!("panicked with {:?}: {}", vars, message)
        }
    }
}

/// `2^(p words) - 1` and `2^(q words) - 3`
pub fn operands(p: usize, q: usize) -> (UBig, UBig) {
    (
        (UBig::ONE << (WORD_BITS * p)) - UBig::ONE,
        (UBig::ONE << (WORD_BITS * q)) - UBig::from(3u8),
    )
}

/// `(2^P - 1)(2^Q - 3) = 2^(P+Q) - 3*2^P - 2^Q + 3`, with no big
/// multiplication involved (an independent oracle).
pub fn product(p: usize, q: usize) -> UBig {
    (UBig::ONE << (WORD_BITS * (p + q)))
        - (UBig::from(3u8) << (WORD_BITS * p))
        - (UBig::ONE << (WORD_BITS * q))
        + UBig::from(3u8)
}

/// `(2^P - 1)^2 = 2^(2P) - 2^(P+1) + 1`
pub fn square(p: usize) -> UBig {
    (UBig::ONE << (2 * WORD_BITS * p)) - (UBig::ONE << (WORD_BITS * p + 1)) + UBig::ONE
}

/// Walk the standard Euclid sequence of `(a, b)` (`a > b`) and return every
/// remainder starting from `b`, including the final zero.
pub fn euclid_sequence(a: &UBig, b: &UBig) -> Vec<UBig> {
    let mut seq = Vec::new();
    let (mut prev, mut curr) = (a.clone(), b.clone());
    loop {
        seq.push(curr.clone());
        if curr == UBig::ZERO {
            break;
        }
        let next = &prev % &curr;
        prev = curr;
        curr = next;
    }
    seq
}

/// Naive reference: walk the standard Euclid sequence of `(a, b)` and stop at
/// the first adjacent pair `(prev, curr)` with `curr <= bound`.
pub fn partial_euclid_ref(a: &UBig, b: &UBig, bound: &UBig) -> (UBig, UBig) {
    assert!(a > b, "reference requires a > b");
    let mut prev = a.clone();
    let mut curr = b.clone();
    while &curr > bound {
        let next = &prev % &curr;
        prev = curr;
        curr = next;
    }
    (prev, curr)
}

/// Check the partial Euclid result against the naive reference and the
/// postcondition `prev > bound >= curr`.
///
/// Plain asserts are used on purpose: panics from helpers are caught and
/// reported by proptest like failures raised inside the property itself.
pub fn check_partial_euclid(a: &UBig, b: &UBig, bound: &UBig) {
    let (prev, curr) = a.clone().partial_euclid(b.clone(), bound);
    let (ref_prev, ref_curr) = partial_euclid_ref(a, b, bound);
    assert_eq!(
        (&prev, &curr),
        (&ref_prev, &ref_curr),
        "partial_euclid(a={:?}, b={:?}, bound={:?})",
        a,
        b,
        bound
    );
    assert!(
        &prev > bound && &curr <= bound,
        "postcondition violated for (a={:?}, b={:?}, bound={:?})",
        a,
        b,
        bound
    );
}
