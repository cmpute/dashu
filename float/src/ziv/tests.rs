use super::*;
use crate::round::{mode, Rounding::*};

type F = crate::FBig<mode::HalfEven>;

thread_local! {
    static TRACE_CALLS: core::cell::Cell<usize> = const { core::cell::Cell::new(0) };
}

// The trace hook fires once per attempt while installed, and restores silence on `None`.
#[test]
fn ziv_trace_hook_fires_per_attempt() {
    TRACE_CALLS.with(|c| c.set(0));
    ziv_set_trace_hook(Some(|_guard, _radius| {
        TRACE_CALLS.with(|c| c.set(c.get() + 1));
    }));
    let ctx: Context<mode::HalfEven> = Context::new(6);
    let x = Repr::<10>::new(1.into(), 100);
    let _ = ctx.ln::<10>(&x, None).unwrap();
    ziv_set_trace_hook(None);
    assert!(TRACE_CALLS.with(|c| c.get()) >= 1, "trace hook must fire on each attempt");

    // After uninstalling, the same computation leaves the counter untouched.
    TRACE_CALLS.with(|c| c.set(0));
    let _ = ctx.ln::<10>(&x, None).unwrap();
    assert_eq!(TRACE_CALLS.with(|c| c.get()), 0, "hook must stay uninstalled");
}

// An exact approximation (radius 0) is accepted on the first attempt as Exact.
#[test]
fn ziv_accepts_exact_first_attempt() {
    let ctx: Context<mode::HalfEven> = Context::new(10);
    LAST_ZIV_RETRIES.with(|c| c.set(usize::MAX));
    let r = ctx.ziv(4, |_| Ok((F::ONE, F::ZERO)));
    assert!(matches!(r, Ok(Exact(_))));
    assert_eq!(LAST_ZIV_RETRIES.with(|c| c.get()), 0);
}

// An approximation whose error interval straddles a rounding boundary must retry; once the
// shrinking radius makes the interval unambiguous, ziv accepts.
#[test]
fn ziv_retries_until_contained() {
    let ctx: Context<mode::HalfEven> = Context::new(4);
    let r = ctx.ziv(2, |guard| {
        // value 1 + 2^-10, radius 2^(-guard): large on the first attempt, tiny later.
        Ok((F::ONE + (F::ONE >> 10), F::ONE >> guard as isize))
    });
    assert_eq!(r, Ok(Inexact(F::ONE, NoOp)));
    assert!(LAST_ZIV_RETRIES.with(|c| c.get()) >= 1);
}

// An approximation that lands exactly on a representable value while its radius is nonzero
// is not certified as `Exact`: the true value is on one side of it, and both the flag and
// (under a directed mode) the value depend on which. Modelled on cos(2^-10) = 1 − 2^-21 at
// 4 bits, whose approximation is exactly 1 until the working precision reaches 21 bits.
#[test]
fn ziv_does_not_certify_exact_with_radius() {
    fn run<R: ErrorBounds>() -> FpResult<FBig<R, 2>> {
        let exact = FBig::<R, 2>::ONE - (FBig::<R, 2>::ONE >> 21);
        Context::<R>::new(4).ziv(2, |guard| {
            let wp = 4 + guard;
            let a = exact.clone().with_rounding::<mode::HalfEven>();
            let a = a.with_precision(wp).value().with_rounding::<R>();
            Ok((a, FBig::ONE >> wp as isize))
        })
    }
    fn one<R: ErrorBounds>(sig: u8, exp: isize) -> FBig<R, 2> {
        FBig::from_parts(sig.into(), exp)
    }
    assert_eq!(run::<mode::HalfEven>(), Ok(Inexact(one(1, 0), AddOne)));
    assert!(LAST_ZIV_RETRIES.with(|c| c.get()) >= 1);
    assert_eq!(run::<mode::Up>(), Ok(Inexact(one(1, 0), AddOne)));
    assert_eq!(run::<mode::Down>(), Ok(Inexact(one(15, -4), NoOp)));
    // an exact approximation (zero radius) is still reported as Exact
    let r = Context::<mode::Down>::new(4).ziv(2, |_| Ok((FBig::<_, 2>::ONE, FBig::ZERO)));
    assert_eq!(r, Ok(Exact(one(1, 0))));
}

// The same holds for an approximation on the other side of the returned value from the true
// result: 1 + 2^-21 approximated from below by 1 − 2^-wp rounds to 1 with `AddOne`, but the
// result's own flag is `NoOp`.
#[test]
fn ziv_resolves_the_side_of_the_result() {
    let ctx: Context<mode::HalfEven> = Context::new(4);
    let exact = F::ONE + (F::ONE >> 21);
    let r = ctx.ziv(2, |guard| {
        let wp = 4 + guard;
        let ulp = F::ONE >> wp as isize;
        let a = if wp < 21 {
            F::ONE - ulp.clone()
        } else {
            exact.clone()
        };
        Ok((a, ulp << 1))
    });
    assert_eq!(r, Ok(Inexact(F::ONE, NoOp)));
    assert!(LAST_ZIV_RETRIES.with(|c| c.get()) >= 1);
}

// A result that really is the representable value never separates from it. Under a nearest
// mode the loop stops pursuing the side at about twice the target precision and returns the
// (correct) value instead of running to its retry cap.
#[test]
fn ziv_gives_up_on_the_side_of_an_exact_result() {
    let ctx: Context<mode::HalfEven> = Context::new(4);
    let r = ctx.ziv(2, |guard| Ok((F::ONE, F::ONE >> (4 + guard) as isize)));
    assert_eq!(r.map(|v| v.value()), Ok(F::ONE));
    let retries = LAST_ZIV_RETRIES.with(|c| c.get());
    assert!((1..=5).contains(&retries), "{retries} retries");
}

// A caller that guarantees an irrational result gets the side resolved at any distance:
// 1 − 2^-200 at 4 bits, whose approximation is exactly 1 until the working precision
// reaches 200 bits. The bounded loop settles for the approximation's flag long before.
#[test]
fn ziv_irrational_resolves_the_side_at_any_distance() {
    let ctx: Context<mode::HalfEven> = Context::new(4);
    let exact = F::ONE - (F::ONE >> 200);
    let approx = |guard: usize| {
        let wp = 4 + guard;
        let a = if wp < 200 { F::ONE } else { exact.clone() };
        Ok((a, F::ONE >> wp as isize))
    };
    assert_eq!(ctx.ziv_irrational(2, approx), Ok(Inexact(F::ONE, AddOne)));
    assert!(LAST_ZIV_RETRIES.with(|c| c.get()) >= 6);
    assert_eq!(ctx.ziv(2, approx), Ok(Exact(F::ONE)));
    let (r1, r2) = ctx.ziv_pair_irrational(2, |guard| Ok((approx(guard)?, (F::ONE, F::ZERO))));
    assert_eq!(r1, Ok(Inexact(F::ONE, AddOne)));
    assert_eq!(r2, Ok(Exact(F::ONE)));
}

mod containment;
mod driver;
