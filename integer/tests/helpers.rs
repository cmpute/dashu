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

/// Batch-invert `xs` in the Barrett ring of `m` and check every answer against the
/// per-element inverse and the exact gcd: an [`Inversion::Inverse`] must equal the
/// per-element inverse (and multiply with its element to the identity), and an
/// [`Inversion::NonInvertible`] must carry `gcd(x, m) > 1` where the per-element inverse
/// fails.
pub fn check_batch_barrett(m: &UBig, xs: &[UBig]) {
    use dashu_base::Gcd;
    use dashu_int::fast_div::ConstDivisor;
    use dashu_int::modular::Inversion;

    let ring = ConstDivisor::new(m.clone());
    let elems: Vec<_> = xs.iter().map(|x| ring.reduce(x.clone())).collect();
    let results = ring.invert_batch(&elems);
    assert_eq!(results.len(), xs.len(), "one answer per element modulo {m}");
    let one = ring.reduce(UBig::ONE);
    for (i, (x, result)) in xs.iter().zip(results.iter()).enumerate() {
        let elem = ring.reduce(x.clone());
        match result {
            Inversion::Inverse(v) => {
                assert_eq!(
                    Some(v.residue()),
                    elem.inv().map(|w| w.residue()),
                    "answer #{i} for {x} mod {m} must equal the per-element inverse"
                );
                assert_eq!(
                    (&elem * v).residue(),
                    one.residue(),
                    "answer #{i} for {x} mod {m} must multiply to the identity"
                );
            }
            Inversion::NonInvertible(g) => {
                assert!(elem.inv().is_none(), "{x} unexpectedly inverts modulo {m}");
                assert_eq!(g, &x.gcd(m), "gcd payload #{i} for {x} mod {m}");
                assert!(
                    *g > UBig::ONE,
                    "gcd payload #{i} for {x} mod {m} must be a proper divisor"
                );
            }
        }
    }
}

/// The Montgomery ring of an odd `m > 1` must answer the batch exactly as the Barrett ring
/// does, element by element. A no-op for other moduli, which are outside the Montgomery
/// domain.
pub fn cross_check_batch_monty(m: &UBig, xs: &[UBig]) {
    use dashu_int::fast_div::ConstDivisor;
    use dashu_int::modular::Inversion;
    use dashu_int::monty::MontgomeryRepr;

    if m <= &UBig::ONE || !(m & UBig::ONE).is_one() {
        return;
    }
    let barrett = ConstDivisor::new(m.clone());
    let monty = MontgomeryRepr::new(m.clone());
    let bxs: Vec<_> = xs.iter().map(|x| barrett.reduce(x.clone())).collect();
    let mxs: Vec<_> = xs.iter().map(|x| monty.reduce(x.clone())).collect();
    let bres = barrett.invert_batch(&bxs);
    let mres = monty.invert_batch(&mxs);
    for (i, ((b, r), x)) in bres.iter().zip(mres.iter()).zip(xs.iter()).enumerate() {
        match (b, r) {
            (Inversion::Inverse(bv), Inversion::Inverse(mv)) => {
                assert_eq!(bv.residue(), mv.residue(), "answer #{i} for {x} mod {m}");
            }
            (Inversion::NonInvertible(bg), Inversion::NonInvertible(mg)) => {
                assert_eq!(bg, mg, "gcd payload #{i} for {x} mod {m}");
            }
            _ => panic!("existence mismatch for {x} mod {m}"),
        }
    }
}
