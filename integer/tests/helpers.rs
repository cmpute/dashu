//! Helpers shared by the integration-test files.

// Each integration-test target includes this file with `mod helpers;` and
// uses only part of it, so unused items are expected in every target.
#![allow(dead_code)]

use dashu_base::{Abs, BitTest, NthRoot};
use dashu_int::fast_div::ConstDivisor;
use dashu_int::monty::{Montgomery, MontgomeryRepr};
use dashu_int::ops::PartialEuclid;
use dashu_int::{IBig, UBig, Word};
use proptest::prelude::*;

pub const WORD_BITS: usize = Word::BITS as usize;

/// Fixed dense operand pattern (no generator state): the i-th word is
/// `(i+1)·step + i`, wrapping — distinct, carry-rich words, identical on
/// every run (and sharing their low bits across word sizes, since the
/// arithmetic is modular). The top word is kept nonzero so the operand
/// really spans `len` words.
pub fn pattern_words(len: usize, step: u64) -> Vec<Word> {
    (0..len)
        .map(|i| {
            let w = (i as u64 + 1).wrapping_mul(step).wrapping_add(i as u64) as Word;
            if i + 1 == len && w == 0 {
                1
            } else {
                w
            }
        })
        .collect()
}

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
        (UBig::ONE << (WORD_BITS * q)) - crate::ubig!(3),
    )
}

/// `(2^P - 1)(2^Q - 3) = 2^(P+Q) - 3*2^P - 2^Q + 3`, with no big
/// multiplication involved (an independent oracle).
pub fn product(p: usize, q: usize) -> UBig {
    (UBig::ONE << (WORD_BITS * (p + q)))
        - (crate::ubig!(3) << (WORD_BITS * p))
        - (UBig::ONE << (WORD_BITS * q))
        + crate::ubig!(3)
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

/// A number of `words` words from a deterministic walk seeded with `seed`, with
/// a nonzero top word: an arbitrary limb pattern for the large fixed cases.
pub fn pattern_number(words: usize, seed: u64) -> UBig {
    let mut x = seed | 1;
    let limbs: Vec<Word> = (0..words)
        .map(|i| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            if i + 1 == words {
                x as Word | (1 << (Word::BITS - 1))
            } else {
                x as Word
            }
        })
        .collect();
    UBig::from_words(&limbs)
}

/// The consecutive Fibonacci pair `(F(n+1), F(n))` by fast doubling.
pub fn fib_pair(n: usize) -> (UBig, UBig) {
    let (mut fa, mut fb) = (UBig::ZERO, UBig::ONE); // F(0), F(1)
    for bit in (0..usize::BITS - n.leading_zeros()).rev() {
        // (F(2k), F(2k+1)) = (F(k)*(2*F(k+1) - F(k)), F(k)^2 + F(k+1)^2)
        let t = &fb * 2u8 - &fa;
        let c = &fa * &t;
        let d = fa.sqr() + fb.sqr();
        if (n >> bit) & 1 == 0 {
            fa = c;
            fb = d;
        } else {
            fa = d.clone();
            fb = c + d;
        }
    }
    (fb, fa)
}

/// A Euclid sequence built backwards from its last pair `last = (p, q)` with
/// `p > q > 0`: the quotients are listed in the order the sequence divides
/// with them, and every one is at least 1. The result holds the remainders
/// `r_0 > r_1 > ... > r_k > r_{k+1}` with `(r_0, r_1)` the operands of the
/// sequence, `(r_k, r_{k+1}) = (p, q)`, and `r_(i-1) = qs[i-1] * r_i + r_(i+1)`
/// throughout; in particular the forward Euclid sequence of `(r_0, r_1)`
/// reproduces the remainders and quotients exactly, and
/// `gcd(r_0, r_1) = gcd(p, q)`.
pub fn euclid_backwards(quotients: &[UBig], last: (u64, u64)) -> Vec<UBig> {
    assert!(last.0 > last.1 && last.1 > 0);
    // the remainders from the last pair up to the first
    let mut reversed = vec![UBig::from(last.1), UBig::from(last.0)];
    for q in quotients.iter().rev() {
        assert!(*q > UBig::ZERO, "a zero quotient does not give a Euclid sequence");
        let next = &reversed[reversed.len() - 1] * q + &reversed[reversed.len() - 2];
        reversed.push(next);
    }
    reversed.reverse();
    reversed
}

/// The first adjacent pair `(prev, curr)` of the Euclid sequence of
/// `sequence[0], sequence[1]` with `curr <= bound`, knowing the remainders
/// already listed and continuing the sequence with exact steps when the pair
/// lies beyond them. `sequence` is a prefix of the sequence, strictly
/// decreasing, with at least two positive entries.
pub fn first_crossing(sequence: &[UBig], bound: &UBig) -> (UBig, UBig) {
    // the listed prefix is searched by reference: only the matching pair is cloned
    if let Some(pair) = sequence.windows(2).find(|pair| &pair[1] <= bound) {
        return (pair[0].clone(), pair[1].clone());
    }
    // beyond the prefix, the walk continues from its last two remainders
    let last = sequence.len() - 1;
    partial_euclid_ref(&sequence[last - 1], &sequence[last], bound)
}

/// The bounds a generated sequence is tested against: the pair of the half size (the shape
/// of Cornacchia's method), the last pairs (the word-sized steps), one unit around each, and
/// a value between two consecutive remainders (crossed one pair later).
pub fn oracle_bounds(sequence: &[UBig]) -> Vec<UBig> {
    let bits = sequence[0].bit_len();
    let half = sequence
        .iter()
        .position(|r| r.bit_len() <= bits / 2)
        .unwrap();
    let last = sequence.len() - 1;
    vec![
        UBig::ZERO,
        sequence[half].clone(),
        &sequence[half] + UBig::ONE,
        &sequence[half] - UBig::ONE,
        &sequence[half - 1] - UBig::ONE,
        (&sequence[half] + &sequence[half + 1]) >> 1,
        sequence[last].clone(),
        sequence[last - 1].clone(),
        &sequence[last - 1] - UBig::ONE,
        &sequence[last - 2] - UBig::ONE,
    ]
}

/// Check `partial_euclid` on an ordered pair whose remainders are listed (a prefix of its
/// sequence) against the first crossing of every bound, through `UBig` and `IBig`.
pub fn check_against_sequence(sequence: &[UBig], bounds: &[UBig]) {
    let (a, b) = (&sequence[0], &sequence[1]);
    let (ia, ib) = (IBig::from(a.clone()), IBig::from(b.clone()));
    for bound in bounds {
        let (prev, curr) = a.clone().partial_euclid(b.clone(), bound);
        let (expected_prev, expected_curr) = first_crossing(sequence, bound);
        assert_eq!(
            (&prev, &curr),
            (&expected_prev, &expected_curr),
            "partial_euclid with bound {bound:?} for sequence {:?}",
            &sequence[..4]
        );
        assert!(prev > *bound && curr <= *bound);
        let (signed_prev, signed_curr) = (&ia).partial_euclid(&ib, bound);
        assert_eq!((&signed_prev, &signed_curr), (&prev, &curr));
    }
}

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
}

#[macro_export]
macro_rules! ibig {
    (- $val:tt) => {
        -<::dashu_int::IBig as ::core::convert::From<::dashu_int::UBig>>::from($crate::ubig!($val))
    };
    ($val:tt) => {
        <::dashu_int::IBig as ::core::convert::From<::dashu_int::UBig>>::from($crate::ubig!($val))
    };
}

/// Check the nth-root contract: `r^n <= x < (r + 1)^n`.
pub fn check_nth_root(x: &UBig, n: usize) -> UBig {
    let r = NthRoot::nth_root(x, n);
    assert!(r.pow(n) <= *x, "root too large: n = {n}, x = {x:?}");
    assert!((&r + crate::ubig!(1)).pow(n) > *x, "root too small: n = {n}, x = {x:?}");
    r
}

/// Check the public short-division contract with an exact integer comparison:
/// `|q·denom·2^down − numer·2^up| <= E·denom·2^down` is precisely the documented
/// band `|q − (numer/denom)·2^sigma| <= E` scaled to integers.
pub fn check_div_high_case(
    numer: &[Word],
    denom: &[Word],
    n: usize,
) -> (dashu_int::IBig, dashu_int::IBig) {
    use dashu_int::{high::div_high, IBig};

    let (numer, denom) = (UBig::from_words(numer), UBig::from_words(denom));
    let q = div_high(&numer, &denom, n).expect("in-band inputs must be accepted");
    let sigma = n as isize * (Word::BITS as usize) as isize + denom.bit_len() as isize
        - numer.bit_len() as isize;
    let (up, down) = (sigma.max(0) as usize, (-sigma).max(0) as usize);
    let bound = IBig::from(2 * n as u64 + 2) * IBig::from(&denom << down);
    let diff = (IBig::from((&q * &denom) << down) - IBig::from(&numer << up)).abs();
    assert!(diff <= bound, "error bound violated: |diff|={diff:?} n={n} sigma={sigma}");
    (diff, bound)
}

/// Square roots through `Reduced`.
pub fn barrett_sqrt(ring: &ConstDivisor, a: &UBig) -> Option<UBig> {
    ring.reduce(a.clone()).sqrt().map(|r| r.residue())
}

/// Square roots through `Montgomery`.
pub fn monty_sqrt(ring: &MontgomeryRepr, a: &UBig) -> Option<UBig> {
    ring.reduce(a.clone()).sqrt().map(|r| r.residue())
}

/// Whether `root` is a square root of `a` modulo `n`, and not larger than its negation.
pub fn is_smaller_root(root: &UBig, a: &UBig, n: &UBig) -> bool {
    root.sqr() % n == *a && root + root <= *n
}

/// The Jacobi symbol `(a|n)` for an odd `n`, by the elementary recursion.
pub fn jacobi(mut a: u64, mut n: u64) -> i64 {
    let mut t = 1;
    a %= n;
    while a != 0 {
        while a % 2 == 0 {
            a /= 2;
            if n % 8 == 3 || n % 8 == 5 {
                t = -t;
            }
        }
        core::mem::swap(&mut a, &mut n);
        if a % 4 == 3 && n % 4 == 3 {
            t = -t;
        }
        a %= n;
    }
    if n == 1 {
        t
    } else {
        0
    }
}

/// Known primes, with the 2-adicity of `p - 1`.
pub fn large_primes() -> Vec<(UBig, usize)> {
    vec![
        ((UBig::ONE << 61) - UBig::ONE, 1),
        ((UBig::ONE << 127) - UBig::ONE, 1),
        (
            crate::ubig!(0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F),
            1,
        ),
        (
            crate::ubig!(0xFFFFFFFF00000001000000000000000000000000FFFFFFFFFFFFFFFFFFFFFFFF),
            1,
        ),
        ((UBig::ONE << 255) - crate::ubig!(19), 2),
        ((UBig::ONE << 64) - (UBig::ONE << 32) + UBig::ONE, 32),
        ((UBig::ONE << 16) + UBig::ONE, 16),
        (
            crate::ubig!(0x30644E72E131A029B85045B68181585D2833E84879B9709143E1F593F0000001),
            28,
        ),
        (
            crate::ubig!(0x73EDA753299D7D483339D80809A1D80553BDA402FFFE5BFEFFFFFFFF00000001),
            32,
        ),
    ]
}

/// A prime of the fixed list, and a random residue below it.
pub fn prime_and_residue() -> impl Strategy<Value = (UBig, UBig)> {
    (
        prop::sample::select(large_primes()),
        prop::collection::vec(any::<Word>(), 1..12),
    )
        .prop_map(|((p, _), words)| (p.clone(), UBig::from_words(&words) % &p))
}

/// A product of two or three small primes (possibly with repetitions), and a random residue
/// below it. The modulus fits a `u64`, for the reference Jacobi symbol.
pub fn composite_and_residue() -> impl Strategy<Value = (u64, UBig)> {
    const SMALL_PRIMES: [u64; 15] = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53];
    (
        prop::collection::vec(prop::sample::select(SMALL_PRIMES.to_vec()), 2..=3),
        any::<u64>(),
    )
        .prop_map(|(primes, a)| {
            let n = primes.iter().product();
            (n, UBig::from(a % n))
        })
}

/// Check that the plan of `n` answers `a` as `sqrt` does, through both backends.
pub fn plan_agrees_with_sqrt(
    n: &UBig,
    a: &UBig,
) -> Result<(), proptest::test_runner::TestCaseError> {
    let barrett = ConstDivisor::new(n.clone());
    let x = barrett.reduce(a.clone());
    prop_assert_eq!(
        barrett.sqrt_plan().sqrt(x.clone()).map(|r| r.residue()),
        x.sqrt().map(|r| r.residue()),
        "plan vs sqrt of {} mod {} (ConstDivisor)",
        a,
        n
    );
    let monty = MontgomeryRepr::new(n.clone());
    let x = monty.reduce(a.clone());
    prop_assert_eq!(
        monty.sqrt_plan().sqrt(x.clone()).map(|r| r.residue()),
        x.sqrt().map(|r| r.residue()),
        "plan vs sqrt of {} mod {} (Montgomery)",
        a,
        n
    );
    Ok(())
}

/// `(U, V, Q^k)` residues of a `Montgomery` triple.
pub fn monty_residues(res: (Montgomery<'_>, Montgomery<'_>, Montgomery<'_>)) -> (UBig, UBig, UBig) {
    (res.0.residue(), res.1.residue(), res.2.residue())
}

/// Independent `(U, V)` ladder built solely from the existing `Montgomery` value API.
pub fn lucas_by_value_api<'a>(
    ring: &'a MontgomeryRepr,
    p: i32,
    q: i32,
    k: &UBig,
) -> (Montgomery<'a>, Montgomery<'a>, Montgomery<'a>) {
    if k.is_zero() {
        return (ring.reduce(0u8), ring.reduce(2u8), ring.reduce(1u8));
    }
    if k.is_one() {
        return (ring.reduce(1u8), ring.reduce(p), ring.reduce(q));
    }
    let m = ring.reduce(1u8).modulus();
    let inv2 = ring.reduce((&m + UBig::ONE) >> 1usize);
    let pm = ring.reduce(p);
    let qm = ring.reduce(q);
    let dm = ring.reduce(p as i64 * p as i64 - 4 * q as i64);

    let (mut u, mut v, mut qk) = (ring.reduce(1u8), pm.clone(), qm.clone());
    for i in (0..k.bit_len() - 1).rev() {
        let u2 = &u * &v;
        let v2 = v.sqr() - qk.clone().dbl();
        qk = qk.sqr();
        u = u2;
        v = v2;
        if k.bit(i) {
            let u_next = &(&(&pm * &u) + &v) * &inv2;
            let v_next = &(&(&dm * &u) + &(&pm * &v)) * &inv2;
            u = u_next;
            v = v_next;
            qk = &qk * &qm;
        }
    }
    (u, v, qk)
}
