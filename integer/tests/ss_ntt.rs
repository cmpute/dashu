//! End-to-end tests for the Schönhage–Strassen backend through the public
//! API. On a 64-bit SS target with tuning enabled, compare the SS backend
//! against the Toom ladder by changing the dispatch threshold. Other
//! configurations run the same identities through their default backend.
//!
//! The checks set process-wide environment variables, so this file must
//! contain exactly one `#[test]` function.

mod helpers;
use std::env;
use std::str::FromStr as _;

use dashu_int::ops::{DivRem, Gcd};
use dashu_int::{UBig, Word};
use proptest::prelude::*;

const SS_ENV: &str = "DASHU_THRESHOLD_SS_NTT";
const FORCE_ENV: &str = "DASHU_SS_FORCE";

/// How the backend is dispatched.
#[derive(Clone, Copy)]
enum Dispatch {
    /// Every product stays on the Toom ladder.
    Off,
    /// The crate default: only very large balanced products.
    Default,
    /// Every large enough product, whatever the planner thinks of its shape.
    Always,
}

fn set_dispatch(d: Dispatch) {
    env::remove_var(FORCE_ENV);
    match d {
        Dispatch::Off => {
            env::set_var(SS_ENV, usize::MAX.to_string().as_str());
        }
        Dispatch::Default => {
            env::remove_var(SS_ENV);
        }
        Dispatch::Always => {
            env::set_var(SS_ENV, "16");
        }
    }
}

/// Runs `f` under the given dispatch, restoring the environment afterwards
/// (also on panic, so a failure cannot leak into the checks that follow).
fn with_dispatch<T>(d: Dispatch, f: impl FnOnce() -> T) -> T {
    set_dispatch(d);
    struct Reset;
    impl Drop for Reset {
        fn drop(&mut self) {
            set_dispatch(Dispatch::Off);
        }
    }
    let _reset = Reset;
    f()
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
fn ss_backend() {
    regression_fixed_cases();
    zero_and_small_unaffected();
    matches_ladder_proptest();
    default_threshold();
    large_balanced();
    power_windows();
    high_product_consumers();
    #[cfg(feature = "tuning")]
    forced_parameter_sweep();
    envelope_budget_consumers();
}

fn regression_fixed_cases() {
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
    let expected_sqr = a.sqr();

    let got = with_dispatch(Dispatch::Always, || (&a * &b, a.sqr()));
    assert_eq!(got.0, expected, "regression product mismatch");
    // squared: exercise the aliasing (single-transform) path
    assert_eq!(got.1, expected_sqr, "regression square mismatch");
}

fn zero_and_small_unaffected() {
    // below the forced threshold the dispatch must stay on the ladder and
    // the answers unchanged
    let a = rand_words(5, 3);
    let b = rand_words(9, 3);
    let got = with_dispatch(Dispatch::Always, || &a * &b);
    assert_eq!(got, &a * &b);
}

const BASE_CASES: u32 = 256;

fn matches_ladder_proptest() {
    proptest!(helpers::proptest_config(BASE_CASES), |(seed in any::<u64>(), la in 4usize..300usize, lb in 4usize..300usize)| {
        let a = rand_words(seed, la);
        let b = rand_words(seed ^ 0xDEAD_BEEF, lb);

        let want = with_dispatch(Dispatch::Off, || (&a * &b, a.sqr()));
        let got = with_dispatch(Dispatch::Always, || (&a * &b, a.sqr()));

        prop_assert_eq!(got, want, "mismatch at ({}, {}) words", la, lb);
    });
}

fn default_threshold() {
    // with no override in the environment, operands just past the default
    // threshold are served by the backend and operands below it are not;
    // both must agree with the ladder (equal lengths, so the product takes
    // the multiplication dispatcher rather than the squaring one)
    let cases = [(8_000, 5, 7), (17_000, 11, 23)];
    for (n, seed_a, seed_b) in cases {
        let a = rand_words(seed_a, n);
        let b = rand_words(seed_b, n);
        let got = with_dispatch(Dispatch::Default, || (&a * &b, a.sqr()));
        let want = with_dispatch(Dispatch::Off, || (&a * &b, a.sqr()));
        assert_eq!(got, want, "default threshold at {n} words");
    }
}

fn large_balanced() {
    // sizes whose spectra leave every cache level; only run the heavy tail
    // under release profiles
    let heavy = !cfg!(debug_assertions);
    let sizes: &[usize] = if heavy { &[20000, 32768] } else { &[17000] };
    for &n in sizes {
        let a = rand_words(11, n);
        let b = rand_words(23, n);

        let want = with_dispatch(Dispatch::Off, || (&a * &b, a.sqr()));
        let got = with_dispatch(Dispatch::Always, || (&a * &b, a.sqr()));

        assert_eq!(got, want, "large operands of {n} words");
    }
}

/// `UBig::pow` squares fixed-size windows of its result buffer, and the top
/// words of those windows are mostly zero: the windows of `10^n` are over
/// one percent longer than the value they hold. The backend must size its
/// product by the window, as the caller sizes the scratch, not by the
/// significant bits.
fn power_windows() {
    // Exponents whose windows pass the default threshold and whose
    // significant bits fall between two transform lengths (most exponents
    // round up to the window anyway, which hides a planner that goes by the
    // significant bits).
    let n = if cfg!(debug_assertions) {
        2_000_000
    } else {
        10_000_000
    };
    let base = UBig::from(10u32);
    // The half stays on the ladder, so its square is an independent
    // reference for the power.
    let half = with_dispatch(Dispatch::Off, || base.pow(n / 2));
    let want = with_dispatch(Dispatch::Off, || half.sqr() * base.pow(n % 2));
    let got = with_dispatch(Dispatch::Default, || base.pow(n));
    assert_eq!(got, want, "10^{n}");
}

/// Every transform length must give exact results, including those the
/// planner never picks for operands this small; a forced residue width
/// exercises the widening path of the planner.
#[cfg(feature = "tuning")]
fn forced_parameter_sweep() {
    // (operand words, transform lengths, forced width multiples). The
    // residue width is a multiple of K/64 words, so the longest transforms
    // need large operands to keep the scratch in proportion; those cases
    // only run under release profiles.
    let mut cases: Vec<(usize, std::ops::RangeInclusive<usize>, &[usize])> =
        vec![(1500, 7..=11, &[0, 9])];
    if !cfg!(debug_assertions) {
        cases[0].1 = 7..=13;
        cases.push((20_000, 14..=15, &[0]));
        // residues past the ladder threshold: the pointwise products leave
        // the Toom ladder, and the product `(2s, s)` becomes a shape the
        // dispatcher would route back to this backend
        cases.push((1500, 7..=7, &[2001]));
    }
    for (n, lengths, widths) in cases {
        let a = rand_words(11, n);
        let b = rand_words(23, n);
        let want = with_dispatch(Dispatch::Off, || (&a * &b, a.sqr()));

        with_dispatch(Dispatch::Always, || {
            for k_log in lengths {
                for &j in widths {
                    env::set_var(FORCE_ENV, format!("{k_log},{j}"));
                    assert_eq!(&a * &b, want.0, "mul with 2^{k_log} points, width multiple {j}");
                    assert_eq!(a.sqr(), want.1, "sqr with 2^{k_log} points, width multiple {j}");
                }
            }
        });
    }
}

fn high_product_consumers() {
    // `mul_high` and `sqr_high` multiply their top block through the
    // same-length entry, whose scratch comes from the same budget chain as
    // the dispatcher: with the backend engaged both must route alike, or the
    // kernel runs on scratch sized for another algorithm. The results are
    // checked against the certified bound of the high-product contract:
    // with the window clamped to `n` words,
    // `v <= (x * y) >> s < v + n + 2` for `s = W·(words(x) + words(y) - n)`.
    let n = if cfg!(debug_assertions) { 300 } else { 17_000 };
    let a = rand_words(11, n);
    let b = rand_words(23, n);
    let (full, square) = with_dispatch(Dispatch::Off, || (&a * &b, a.sqr()));

    // a window two words past the operands (of `n` 64-bit words each)
    let out_words = n * (64 / Word::BITS as usize) + 2;
    let got = with_dispatch(Dispatch::Always, || {
        (
            dashu_int::high::mul_high(&a, &b, out_words).0,
            dashu_int::high::sqr_high(&a, out_words).0,
        )
    });
    let bounded = |v: &UBig, full: &UBig, wx: usize, wy: usize, what: &str| {
        let window = out_words.min(wx.min(wy) + 2);
        let s = Word::BITS as usize * (wx + wy - window);
        let top = full >> s;
        assert!(v <= &top, "{what} over-estimates");
        assert!(&top - v < UBig::from(window + 2), "{what} exceeds its error bound");
    };
    let wa = a.as_words().len();
    let wb = b.as_words().len();
    bounded(&got.0, &full, wa, wb, "high product");
    bounded(&got.1, &square, wa, wa, "high square");
}

fn envelope_budget_consumers() {
    // The division and GCD recursions size their scratch through the
    // shape-agnostic envelope rather than the exact product shape. Their
    // recursive halves must exceed the threshold for the internal products
    // to go through the backend, so this needs big operands and only runs
    // under release profiles (division is verified by its defining
    // identity, the GCD through a planted common factor).
    if cfg!(debug_assertions) {
        return;
    }
    let (la, lb) = (140_000usize, 70_000);
    let a = rand_words(11, la);
    let b = rand_words(23, lb);
    let g = rand_words(5, lb);
    let x = rand_words(7, 97);
    let y = &x + UBig::from(1u8); // consecutive integers are coprime
    let (u, v) = (&g * &x, &g * &y);

    let got = with_dispatch(Dispatch::Always, || ((&a).div_rem(&b), u.gcd(&v)));
    let ((q, r), gcd) = got;
    assert!(r < b, "remainder bound");
    assert_eq!(&q * &b + r, a, "division identity");
    assert_eq!(gcd, g, "planted common factor");
}
