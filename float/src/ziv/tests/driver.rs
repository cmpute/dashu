use super::*;

// Unlimited-precision context short-circuits to a single Exact call (counter untouched).
#[test]
fn ziv_unlimited_short_circuits() {
    let ctx: Context<mode::HalfEven> = Context::new(0);
    LAST_ZIV_RETRIES.with(|c| c.set(usize::MAX));
    let r = ctx.ziv(4, |_| Ok((F::from(7u8), F::ZERO)));
    assert!(matches!(r, Ok(Exact(_))));
    assert_eq!(LAST_ZIV_RETRIES.with(|c| c.get()), usize::MAX);
}

// A closure that overflows on the first attempt propagates the error immediately (no retries).
#[test]
fn ziv_propagates_closure_error() {
    let ctx: Context<mode::HalfEven> = Context::new(10);
    let r = ctx.ziv::<2>(4, |_| Err(FpError::OutOfDomain));
    assert_eq!(r, Err(FpError::OutOfDomain));
}

// An approximation whose error interval always straddles a rounding boundary (a radius-bound
// bug) exhausts the retry budget and reports `ZivRetryLimitExceeded` instead of silently
// returning a possibly-1-ULP-wrong best-effort value.
#[test]
fn ziv_reports_retry_limit_exceeded() {
    let ctx: Context<mode::HalfEven> = Context::new(4);
    // radius 10 >> 1 ulp at any working precision, so containment always fails.
    let r = ctx.ziv(2, |_| Ok((F::ONE, F::from(10u8))));
    assert_eq!(r, Err(FpError::ZivRetryLimitExceeded));
    // the pair variant reports it on both slots.
    let (r1, r2) = ctx.ziv_pair_irrational(2, |_| Ok(((F::ONE, F::from(10u8)), (F::ONE, F::ZERO))));
    assert_eq!(r1, Err(FpError::ZivRetryLimitExceeded));
    assert_eq!(r2, Err(FpError::ZivRetryLimitExceeded));
}

// ziv_pair accepts an exact pair (both radii 0) on the first attempt.
#[test]
fn ziv_pair_accepts_exact_first_attempt() {
    let ctx: Context<mode::HalfEven> = Context::new(10);
    LAST_ZIV_RETRIES.with(|c| c.set(usize::MAX));
    let (r1, r2) = ctx.ziv_pair_irrational(4, |_| Ok(((F::ONE, F::ZERO), (F::from(2u8), F::ZERO))));
    assert!(matches!(r1, Ok(Exact(_))));
    assert!(matches!(r2, Ok(Exact(_))));
    assert_eq!(LAST_ZIV_RETRIES.with(|c| c.get()), 0);
}

// ziv_pair retries while *either* value's interval straddles a boundary; here the second value
// carries the shrinking radius, so the pair must retry together.
#[test]
fn ziv_pair_retries_until_both_contained() {
    let ctx: Context<mode::HalfEven> = Context::new(4);
    let (r1, r2) = ctx.ziv_pair_irrational(2, |guard| {
        let radius = F::ONE >> guard as isize;
        Ok(((F::ONE, F::ZERO), (F::ONE + (F::ONE >> 10), radius)))
    });
    assert_eq!(r1, Ok(Exact(F::ONE)));
    assert_eq!(r2, Ok(Inexact(F::ONE, NoOp)));
    assert!(LAST_ZIV_RETRIES.with(|c| c.get()) >= 1);
}

// ziv_pair propagates a closure error to *both* slots on the first overflowing attempt.
#[test]
fn ziv_pair_propagates_closure_error() {
    let ctx: Context<mode::HalfEven> = Context::new(10);
    let (r1, r2) = ctx.ziv_pair_irrational::<2>(4, |_| Err(FpError::OutOfDomain));
    assert_eq!(r1, Err(FpError::OutOfDomain));
    assert_eq!(r2, Err(FpError::OutOfDomain));
}

// The guard-digit heuristic should let exp/ln converge in at most one retry for typical
// inputs. A single retry on a near-tie is by design (Ziv certifies correctness; the guard only
// controls the first-attempt hit rate). This catches gross guard mis-sizing (many retries),
// not the occasional near-tie retry.
#[test]
fn ziv_few_retries_for_typical_inputs() {
    let cases = [
        F::try_from(0.5f64).unwrap(),
        F::try_from(1.5f64).unwrap(),
        F::try_from(2.0f64).unwrap(),
        F::try_from(10.0f64).unwrap(),
        F::try_from(1000.0f64).unwrap(),
        F::try_from(1e-6f64).unwrap(),
    ];
    const MAX_RETRIES: usize = 1;
    for p in [10usize, 24, 53, 100, 200] {
        for x in &cases {
            let x = x.clone().with_precision(p).value();
            LAST_ZIV_RETRIES.with(|c| c.set(usize::MAX));
            let _ = x.ln();
            let ln_retries = LAST_ZIV_RETRIES.with(|c| c.get());
            assert!(
                ln_retries <= MAX_RETRIES,
                "ln({x}) at p={p} took {ln_retries} retries (expected <= {MAX_RETRIES})"
            );
            // (reset to 0: a tiny argument is rounded directly, without entering the loop)
            LAST_ZIV_RETRIES.with(|c| c.set(0));
            let _ = x.exp();
            let exp_retries = LAST_ZIV_RETRIES.with(|c| c.get());
            assert!(
                exp_retries <= MAX_RETRIES,
                "exp({x}) at p={p} took {exp_retries} retries (expected <= {MAX_RETRIES})"
            );
        }
    }
}
