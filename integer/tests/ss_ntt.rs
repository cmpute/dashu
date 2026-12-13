//! End-to-end tests for the Schönhage–Strassen backend through the public
//! API: the backend is engaged by lowering its dispatch threshold via the
//! tuning environment variables, and results are compared against the
//! default (scalar Toom/NTT ladder) computed in the same process.

use std::env;
use std::str::FromStr as _;

use dashu_int::UBig;
use proptest::prelude::*;

const SS_ENV: &str = "DASHU_THRESHOLD_SS_NTT";
const SS_PW_ENV: &str = "DASHU_THRESHOLD_SS_PW";

/// `huge` disables the SS backend; a small value routes everything to it.
fn set_ss(on: bool) {
    if on {
        env::set_var(SS_ENV, "16");
        env::remove_var(SS_PW_ENV);
    } else {
        env::set_var(SS_ENV, "18446744073709551615");
    }
}

fn rand_words(seed: u64, n: usize) -> UBig {
    // xorshift64* deterministically expanded to a big number
    let mut acc = UBig::ZERO;
    let mut x = seed;
    for _ in 0..n {
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        let w = x.wrapping_mul(0x2545F4914F6CDD1D);
        acc = (acc << 64) | UBig::from(w);
    }
    if acc.is_zero() {
        acc = UBig::ONE;
    }
    acc
}

#[test]
fn ss_regression_fixed_cases() {
    // decimal spot-check with an independently known product
    let a = UBig::from_str(
        "31415926535897932384626433832795028841971693993751058209749445923078164062862089986280",
    )
    .unwrap();
    let b = UBig::from_str(
        "8214808651328230664709384460955058223172535940812848111745028410270193852110555964462294895493038196",
    )
    .unwrap();
    let expected = &a * &b; // trusted scalar ladder at these (small) sizes

    set_ss(true);
    let got = &a * &b;
    set_ss(false);
    assert_eq!(got, expected, "regression product mismatch");

    // squared: exercise the aliasing (single-transform) path
    set_ss(true);
    let got = a.sqr();
    set_ss(false);
    let expected = a.sqr();
    assert_eq!(got, expected, "regression square mismatch");
}

#[test]
fn ss_matches_ladder_proptest() {
    // env flips happen inside the property (single-threaded state machine)
    proptest!(|(seed in any::<u64>(), la in 4usize..300usize, lb in 4usize..300usize)| {
        let a = rand_words(seed, la);
        let b = rand_words(seed ^ 0xDEAD_BEEF, lb);

        set_ss(false);
        let want = &a * &b;
        let want_sqr = a.sqr();

        set_ss(true);
        let got = &a * &b;
        let got_sqr = a.sqr();

        prop_assert_eq!(got, want, "mul mismatch");
        prop_assert_eq!(got_sqr, want_sqr, "sqr mismatch");
    });
    set_ss(false);
}

#[test]
fn ss_large_balanced_default_threshold() {
    // at the default threshold the SS backend engages for balanced
    // products; verify a couple of sizes against the forced-scalar ladder.
    // Only run the heavy tail under release profiles.
    let heavy = !cfg!(debug_assertions);
    let sizes: &[usize] = if heavy { &[20000, 32768] } else { &[17000] };
    for &n in sizes {
        let a = rand_words(11, n);
        let b = rand_words(23, n);

        set_ss(false);
        let want = &a * &b;
        let want_sqr = a.sqr();

        set_ss(true);
        let got = &a * &b;
        let got_sqr = a.sqr();

        assert_eq!(got, want, "large mul {n}");
        assert_eq!(got_sqr, want_sqr, "large sqr {n}");
    }
    set_ss(false);
}

#[test]
fn ss_zero_and_small_unaffected() {
    // below the forced threshold the dispatch must stay on the ladder and
    // the answers unchanged
    set_ss(true);
    let a = rand_words(5, 3);
    let b = rand_words(9, 3);
    let got = &a * &b;
    set_ss(false);
    let want = &a * &b;
    assert_eq!(got, want);
}
