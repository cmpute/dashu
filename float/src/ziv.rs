//! The Ziv retry loop — guaranteed-correct rounding for transcendentals.
//!
//! Transcendentals (`exp`, `ln`, …) cannot compute an exact result the way arithmetic can,
//! so they approximate at a working precision `p + guard` and round down. A single guard-digit
//! heuristic is only *near*-correct: for an input whose true value sits on a rounding boundary,
//! the rounded result can be off by one ULP. The Ziv loop closes that gap.
//!
//! Each transcendental reports its approximation together with a provable absolute error radius
//! `E` (a true upper bound on `|approx − true|`, built from the fact that every `+`/`-`/`*`/`/`
//! in the algorithm is itself correctly rounded). The driver rounds the approximation to the
//! target precision and checks whether the entire error interval `[ã − E, ã + E]` lies inside
//! the candidate's [`ErrorBounds`] preimage — the set of reals that round to it. If it does,
//! the rounded value is *guaranteed* correct; otherwise the driver retries with more guard
//! digits. The loop provably terminates (a true tie is resolved deterministically by the mode),
//! with a large sanity cap as an unreachable backstop.

use core::cmp::Ordering;

use dashu_base::{AbsOrd, Approximation::*, BitTest, EstimatedLog2, Sign, UnsignedAbs};

use crate::{
    error::{assert_limited_precision, FpError, FpResult},
    fbig::FBig,
    repr::{Context, Repr},
    round::{ErrorBounds, Rounded, Rounding::*},
    utils::{shl_digits, split_digits_ref},
};
use dashu_int::{IBig, UBig, Word};

/// Maximum number of Ziv retries before falling back to the best-effort rounded value.
///
/// This is a sanity backstop only — the loop converges as soon as the working precision is
/// large enough that the error interval no longer straddles a rounding boundary, which happens
/// in one attempt for essentially all inputs (the guard-digit heuristic is sized for that) and
/// in a handful of attempts only for inputs pathological close to a tie. The cap exists so a
/// bug in an error-radius bound can never produce an infinite loop.
const MAX_ZIV_RETRIES: usize = 32;

// A test-only retry counter, so tests can assert the loop converges on the first attempt for
// typical inputs (validating that the guard-digit heuristic wasn't over-tightened). Reads as
// the number of *extra* attempts beyond the first, i.e. `0` means first-attempt success.
#[cfg(any(all(test, feature = "std"), feature = "tuning"))]
thread_local! {
    pub(crate) static LAST_ZIV_RETRIES: core::cell::Cell<usize> = const { core::cell::Cell::new(0) };
}

// Reset/bump the retry counter, with no-op fallbacks when the `tuning` feature (or test mode)
// is absent — the Ziv loop body stays clean and ungated.
#[cfg(any(all(test, feature = "std"), feature = "tuning"))]
fn ziv_retries_reset_impl() {
    LAST_ZIV_RETRIES.with(|c| c.set(0));
}
#[cfg(not(any(all(test, feature = "std"), feature = "tuning")))]
fn ziv_retries_reset_impl() {}

#[cfg(any(all(test, feature = "std"), feature = "tuning"))]
fn ziv_retries_bump() {
    LAST_ZIV_RETRIES.with(|c| c.set(c.get().saturating_add(1)));
}
#[cfg(not(any(all(test, feature = "std"), feature = "tuning")))]
fn ziv_retries_bump() {}

/// Number of *extra* Ziv attempts beyond the first in the most recent Ziv loop (0 = first-attempt
/// success). Profiling only (via the `tuning` feature) — available when the `tuning` feature (or `cfg(test)`) is enabled.
#[cfg(any(all(test, feature = "std"), feature = "tuning"))]
pub fn ziv_retries() -> usize {
    LAST_ZIV_RETRIES.with(|c| c.get())
}

/// Reset the retry counter to 0 (before a measurement, so exact short-circuits that never enter a
/// Ziv loop report 0 rather than the previous call's count).
#[cfg(any(all(test, feature = "std"), feature = "tuning"))]
pub fn ziv_retries_reset() {
    LAST_ZIV_RETRIES.with(|c| c.set(0));
}

/// The signature of the per-attempt Ziv trace hook: `(guard, &radius)`. The radius formats
/// through [`core::fmt::Debug`] (the compact head‥tail form).
///
/// Not part of the stable API surface (`#[doc(hidden)]`) — a profiling hook, not a
/// typed-in-stone contract.
#[cfg(any(all(test, feature = "std"), feature = "tuning"))]
#[doc(hidden)]
pub type ZivTraceFn = fn(usize, &dyn core::fmt::Debug);

// Per-attempt Ziv trace hook: `Some(f)` makes every attempt of the single-value Ziv loop
// call `f(guard, &radius)`; `None` (the default) costs a single `Cell` read, so a `tuning`
// build stays usable for timing runs.
#[cfg(any(all(test, feature = "std"), feature = "tuning"))]
thread_local! {
    static ZIV_TRACE_HOOK: core::cell::Cell<Option<ZivTraceFn>> =
        const { core::cell::Cell::new(None) };
}

/// Install the per-attempt Ziv trace hook (`None` restores the silent default). Pairs with
/// [`ziv_retries`] when correlating traces with retry counts; a harness would typically pass a
/// capture-less closure, e.g.
/// `ziv_set_trace_hook(Some(|guard, radius| eprintln!("ZIV g={guard} r={radius:?}")))`.
///
/// Not part of the stable API surface (`#[doc(hidden)]`) — a profiling hook, not a
/// typed-in-stone contract.
#[cfg(any(all(test, feature = "std"), feature = "tuning"))]
#[doc(hidden)]
pub fn ziv_set_trace_hook(hook: Option<ZivTraceFn>) {
    ZIV_TRACE_HOOK.with(|h| h.set(hook));
}

impl<R: ErrorBounds> Context<R> {
    /// Correctly round a transcendental approximation to this context's precision using a Ziv
    /// retry loop.
    ///
    /// `approx(guard)` computes the function at working precision `self.precision + guard` and
    /// returns `Ok((value, error_radius))` — the value and a provable upper bound on its absolute
    /// error, both as [`FBig`]s at the working context — or an [`FpError`] when the computation
    /// over/underflows the finite range mid-attempt. The driver propagates that error immediately
    /// (on the first overflowing attempt), so a closure that can detect overflow *as it computes*
    /// (e.g. `powi`'s squaring chain, whose `sqr`/`mul` hit the `±isize::MAX` exponent sentinel)
    /// need not pre-probe; a closure that cannot overflow simply never returns `Err`. The closure is
    /// expected to capture and reborrow any [`ConstCache`](crate::ConstCache) from the enclosing
    /// scope; the driver calls it once per attempt and grows `guard` when the result cannot be
    /// certified.
    ///
    /// The loop preserves the [`Exact`]/[`Inexact`] flag from rounding the approximation to the
    /// target precision.
    pub(crate) fn ziv<const B: Word>(
        &self,
        initial_guard: usize,
        mut approx: impl FnMut(usize) -> Result<(FBig<R, B>, FBig<R, B>), FpError>,
    ) -> FpResult<FBig<R, B>> {
        // Unlimited precision: the approximation is exact, so report it as-is.
        if !self.is_limited() {
            let (value, _err) = approx(0)?;
            return Ok(Exact(value));
        }

        let mut guard = initial_guard;
        ziv_retries_reset_impl();
        for _ in 0..MAX_ZIV_RETRIES {
            let (a, e) = approx(guard)?;
            // Per-attempt trace hook — the diagnostic that pairs with `ziv_retries()` when
            // profiling why a function retries. `None` (the default) reads one `Cell`; install
            // a printer with `ziv_set_trace_hook` (see its docs).
            #[cfg(any(all(test, feature = "std"), feature = "tuning"))]
            if let Some(hook) = ZIV_TRACE_HOOK.with(|h| h.get()) {
                hook(guard, &e);
            }
            // `with_precision` consumes `a`, but the containment test still needs it, so round a
            // clone and keep the original for the interval check.
            let candidate = a.clone().with_precision(self.precision);
            if Self::contained::<B>(&a.repr, &e.repr, candidate.value_ref()) {
                return Ok(candidate);
            }

            // Grow the guard aggressively so a near-tie resolves in a couple of retries, while
            // the first attempt (with the heuristic guard) handles the common case. Cap it so
            // `guard` (and the closure's working precision `p + guard`) can't overflow `usize` —
            // reachable only if a radius-bound bug drives the loop to its retry cap.
            let step = core::cmp::max(guard, self.precision / 2).max(1);
            guard = guard.saturating_add(step).min(usize::MAX - self.precision);
            ziv_retries_bump();
        }

        // Unreachable in practice: a radius-bound bug would otherwise loop forever. Report it
        // instead of silently returning a possibly-1-ULP-wrong best-effort candidate.
        Err(FpError::ZivRetryLimitExceeded)
    }

    /// Directed-rounded endpoint for a value that equals `y + δ`, where `y` is a finite nonzero
    /// [`Repr`] and the residual `δ` has sign `res_sign` and a magnitude strictly smaller than
    /// every nonzero distance from `y` to a rounding boundary at `self.precision`:
    /// - when `y` fits in `self.precision` digits (`d ≤ p`), `|δ| < B^(y.exponent + d − p − 1) / 2`
    ///   (half the narrower gap next to `y`), so the result is `y` itself or its adjacent
    ///   representable value on the side `res_sign` points to;
    /// - when `y` has more than `self.precision` digits (`d > p`), `|δ| < B^(y.exponent) / 2`, so
    ///   `y + δ` stays strictly between the same two consecutive `p`-digit floats as `y` and `δ`
    ///   only breaks an exact midpoint tie.
    ///
    /// Returns `Err(FpError::Overflow/Underflow)` when the normalized `p`-digit result's exponent
    /// falls outside the finite range (`isize::MIN < exp < isize::MAX`).
    ///
    /// # Panics
    /// Panics at unlimited precision (the neighbor of `y` is undefined there) or on a non-finite
    /// or zero `y`.
    ///
    /// Not part of the stable API surface (`#[doc(hidden)]`) — shared with internal short-circuits
    /// (`exp_m1`, `sin`, `sinh`, and [`saturated_integer_endpoint`](Self::saturated_integer_endpoint))
    /// so the endpoint logic lives in one place.
    #[doc(hidden)]
    pub fn near_repr_endpoint<const B: Word>(
        &self,
        y: &Repr<B>,
        res_sign: Sign,
    ) -> FpResult<FBig<R, B>> {
        assert_limited_precision(self.precision);
        assert!(
            y.is_finite() && !y.significand.is_zero(),
            "near_repr_endpoint requires a finite nonzero repr"
        );
        let p = self.precision;
        let d = y.digits();
        let sign = y.sign();

        if d <= p {
            let verdict = R::round_low_part(&y.significand, res_sign, || Ordering::Less);
            if verdict == NoOp {
                y.check_finite_exponent()?;
                return Ok(Inexact(FBig::new(y.clone(), *self), NoOp));
            }

            // Step to the neighbor the verdict names in exact `i128` exponent arithmetic.
            // Away from zero: `(|m|·B^(p−d) + 1)·B^(e + d − p)`.
            // Toward zero: if `|y|` is a power of `B` (`|m| = 1`, `d = 1`), the predecessor
            // crosses the power-of-`B` boundary to `(B^p − 1)·B^(e − p)`; otherwise
            // `(|m|·B^(p−d) − 1)·B^(e + d − p)`.
            let away = (verdict == AddOne) == (sign == Sign::Positive);
            let e = y.exponent as i128;
            let (mag_next, exp_unnorm) = if away {
                let padded = shl_digits::<B>(&y.significand, p - d).unsigned_abs();
                (padded + UBig::ONE, e + (d as i128) - (p as i128))
            } else if y.significand.abs_cmp(&UBig::ONE).is_eq() {
                (shl_digits::<B>(&IBig::ONE, p).unsigned_abs() - UBig::ONE, e - (p as i128))
            } else {
                let padded = shl_digits::<B>(&y.significand, p - d).unsigned_abs();
                (padded - UBig::ONE, e + (d as i128) - (p as i128))
            };

            let mut norm = Repr::<B>::new(IBig::from_parts(sign, mag_next), 0);
            let norm_exp = exp_unnorm + norm.exponent as i128;
            if norm_exp >= isize::MAX as i128 {
                return Err(FpError::Overflow(sign));
            }
            if norm_exp <= isize::MIN as i128 {
                return Err(FpError::Underflow(sign));
            }
            norm.exponent = norm_exp as isize;
            return Ok(Inexact(FBig::new(norm, *self), verdict));
        }

        // `d > p`: split `y` into its top `p` digits and nonzero remainder `signif_lo`. Because
        // `|δ| < B^e / 2` and `1 ≤ |signif_lo| ≤ B^shift − 1`, the perturbed remainder
        // `rem = (signif_lo + δ/B^e) / B^shift` keeps the sign of `y`, satisfies `0 < |rem| < 1`,
        // and only differs from `|signif_lo| / B^shift` relative to `1/2` when `y` sits on an
        // exact midpoint (where `res_sign == sign` pushes it strictly above `1/2`, and
        // `res_sign != sign` pushes it strictly below).
        let shift = d - p;
        let (signif_hi, signif_lo) = split_digits_ref::<B>(&y.significand, shift);
        debug_assert!(!signif_lo.is_zero(), "normalized repr with d > p has nonzero remainder");
        let (_, fmag) = signif_lo.into_parts();
        let test = || {
            let cmp_lo = if B == 2 {
                let bl = fmag.bit_len();
                if bl < shift {
                    Ordering::Less
                } else if fmag.trailing_zeros() == Some(shift - 1) {
                    Ordering::Equal
                } else {
                    Ordering::Greater
                }
            } else {
                let (lb, ub) = fmag.log2_bounds();
                let (b_lb, b_ub) = B.log2_bounds();
                let s = shift as f64;
                let slack = 1e-6 * (s + 1.0);
                if (lb as f64) + 1.0 > (b_ub as f64) * s + slack {
                    Ordering::Greater
                } else if (ub as f64) + 1.0 < (b_lb as f64) * s - slack {
                    Ordering::Less
                } else {
                    (fmag << 1).cmp(&shl_digits::<B>(&IBig::ONE, shift).unsigned_abs())
                }
            };
            match cmp_lo {
                Ordering::Equal => {
                    if res_sign == sign {
                        Ordering::Greater
                    } else {
                        Ordering::Less
                    }
                }
                other => other,
            }
        };
        let adjust = R::round_low_part(&signif_hi, sign, test);
        let sig = signif_hi + adjust;
        let mut norm = Repr::<B>::new(sig, 0);
        let norm_exp = (y.exponent as i128) + (shift as i128) + (norm.exponent as i128);
        if norm_exp >= isize::MAX as i128 {
            return Err(FpError::Overflow(sign));
        }
        if norm_exp <= isize::MIN as i128 {
            return Err(FpError::Underflow(sign));
        }
        norm.exponent = norm_exp as isize;
        Ok(Inexact(FBig::new(norm, *self), adjust))
    }

    /// Directed-rounded endpoint for a value that equals `n + δ`, where `n` is a small nonzero
    /// integer (`±1` or `±2`) and the residual `δ` has the sign `res_sign` and a magnitude below
    /// half an ulp of `n`: the rounding is fully determined by the mode — the result is `n` itself,
    /// or its adjacent representable value on the side the residual points to.
    ///
    /// The Ziv loop cannot certify such a candidate: the working-precision mid collapses onto
    /// exactly `n`, which sits on the boundary of a directed rounding preimage (one-sided), so the
    /// containment test never resolves and the loop would run its retry cap at an astronomically
    /// large working precision.
    ///
    /// Callers reach this through [`near_one_endpoint`](Self::near_one_endpoint) (`exp_m1`,
    /// `tanh`, `erf`, dashu-cmplx's `tan`/`erf`), [`near_two_endpoint`](Self::near_two_endpoint)
    /// (`erfc`), or directly (`exp`, `cos`, `cosh`, complex `erf`).
    ///
    /// # Panics
    /// Panics at unlimited precision (the neighbor of `n` is undefined there).
    ///
    /// Not part of the stable API surface (`#[doc(hidden)]`) — shared with dashu-cmplx so the
    /// endpoint logic lives in one place, not a typed-in-stone contract.
    #[doc(hidden)]
    pub fn saturated_integer_endpoint<const B: Word>(
        &self,
        value: &IBig,
        res_sign: Sign,
    ) -> Rounded<FBig<R, B>> {
        debug_assert!(
            !value.is_zero() && value.unsigned_abs() <= UBig::from(2u8),
            "saturated_integer_endpoint supports the integers ±1 and ±2 only"
        );
        self.near_repr_endpoint::<B>(&Repr::new(value.clone(), 0), res_sign)
            .expect("±1 and ±2 neighbors sit well inside the exponent range")
    }

    /// Directed-rounded endpoint for a value that equals `sign·(1 − δ)` with `0 < δ` below half an
    /// ulp of `±1` — [`saturated_integer_endpoint`](Self::saturated_integer_endpoint) with the
    /// residual pulling toward zero (`res_sign = −sign`).
    ///
    /// Shared by `exp_m1` (whose value is `−1` plus a sub-representable positive residual once
    /// `exp(x)` has underflowed below the smallest representable FBig — the reduction quotient
    /// `s = floor(x/ln B)` overflows `isize`), `tanh` (whose value saturates at
    /// `sign(x)·(1 − 2e^{−2|x|})` for large `|x|`), `erf` (whose value saturates at
    /// `sign(x)·(1 − erfc|x|)`), and dashu-cmplx's complex `tan` (whose imaginary part saturates
    /// the same way for a large `|Im z|`; its `tanh` reaches it through `−i·tan(i·z)`).
    ///
    /// Not part of the stable API surface (`#[doc(hidden)]`) — shared with dashu-cmplx's `tan`
    /// saturation gate so the endpoint logic lives in one place, not a typed-in-stone contract.
    #[doc(hidden)]
    pub fn near_one_endpoint<const B: Word>(&self, sign: Sign) -> Rounded<FBig<R, B>> {
        self.saturated_integer_endpoint::<B>(&IBig::from_parts(sign, UBig::ONE), -sign)
    }

    /// Directed-rounded endpoint for a value that equals `2 − δ` with `0 < δ` below half an ulp
    /// of `2` — [`saturated_integer_endpoint`](Self::saturated_integer_endpoint) at `n = 2` with
    /// the residual pulling toward zero. Reached by `erfc` (`erfc(x) = 2 − erfc(−x)` saturates at
    /// `2` for `x → −∞`).
    ///
    /// Not part of the stable API surface (`#[doc(hidden)]`) — shared with dashu-cmplx's `erfc`
    /// saturation gate so the endpoint logic lives in one place.
    #[doc(hidden)]
    pub fn near_two_endpoint<const B: Word>(&self, res_sign: Sign) -> Rounded<FBig<R, B>> {
        self.saturated_integer_endpoint::<B>(&IBig::from(2u8), res_sign)
    }

    /// Pair variant of [`ziv`](Self::ziv) for functions that return two values (e.g. `sin_cos`,
    /// `sinh_cosh`). `approx(guard)` returns `Ok(((v1, e1), (v2, e2)))` — both values and their
    /// provable radii at the working context, sharing whatever computation is common — or an
    /// [`FpError`], propagated to both slots as `(Err(e), Err(e))`. The driver certifies **both**
    /// values: it retries while *either* containment test fails, and returns both only when both fit
    /// their rounding preimages. Shares the guard-growth loop and retry counter with [`ziv`](Self::ziv).
    pub(crate) fn ziv_pair<const B: Word>(
        &self,
        initial_guard: usize,
        mut approx: impl FnMut(
            usize,
        )
            -> Result<((FBig<R, B>, FBig<R, B>), (FBig<R, B>, FBig<R, B>)), FpError>,
    ) -> (FpResult<FBig<R, B>>, FpResult<FBig<R, B>>) {
        // Unlimited precision: both approximations are exact, report them as-is.
        if !self.is_limited() {
            let ((v1, _), (v2, _)) = match approx(0) {
                Ok(v) => v,
                Err(e) => return (Err(e), Err(e)),
            };
            return (Ok(Exact(v1)), Ok(Exact(v2)));
        }

        let mut guard = initial_guard;
        ziv_retries_reset_impl();
        for _ in 0..MAX_ZIV_RETRIES {
            let ((a1, e1), (a2, e2)) = match approx(guard) {
                Ok(v) => v,
                Err(e) => return (Err(e), Err(e)),
            };
            let c1 = a1.clone().with_precision(self.precision);
            let c2 = a2.clone().with_precision(self.precision);
            if Self::contained::<B>(&a1.repr, &e1.repr, c1.value_ref())
                && Self::contained::<B>(&a2.repr, &e2.repr, c2.value_ref())
            {
                return (Ok(c1), Ok(c2));
            }

            // Grow the guard aggressively so a near-tie resolves in a couple of retries. Cap it so
            // `guard` (and the closure's working precision `p + guard`) can't overflow `usize`.
            let step = core::cmp::max(guard, self.precision / 2).max(1);
            guard = guard.saturating_add(step).min(usize::MAX - self.precision);
            ziv_retries_bump();
        }

        // Unreachable in practice: a radius-bound bug would otherwise loop forever. Report it
        // instead of silently returning possibly-1-ULP-wrong best-effort candidates.
        (Err(FpError::ZivRetryLimitExceeded), Err(FpError::ZivRetryLimitExceeded))
    }

    /// Containment test: is the approximation's error interval `[a − e, a + e]` entirely inside
    /// the rounding preimage of `y` (every real in `[y − lb, y + rb]` rounds to `y` under `R`)?
    ///
    /// `a` and `e` are the working-precision approximation and its provable error radius; `y` is
    /// the candidate rounded to the target precision (kept as an [`FBig`] only because
    /// [`ErrorBounds::error_bounds`] is defined on [`FBig`]). The interval arithmetic runs on the
    /// raw [`Repr`]s, which carry no precision limit, so the additions are lossless — there is no
    /// rounding that could drop a guard digit and mis-decide (a wrong call here yields a wrong
    /// ULP). The old path promoted every value to unlimited precision via `with_precision(0)`;
    /// the [`Repr`]s are already exact, so that was a chain of no-op clones, now removed.
    ///
    /// The test compares sums rather than differences — algebraically identical for exact
    /// arithmetic, and it reads as a single shared inequality per endpoint:
    ///   `a − e ≥ y − lb  ⟺  a + lb ≥ y + e`
    ///   `a + e ≤ y + rb  ⟺  y + rb ≥ a + e`
    fn contained<const B: Word>(a: &Repr<B>, e: &Repr<B>, y: &FBig<R, B>) -> bool {
        // No nonzero real rounds to exactly zero (significant-digit rounding with unbounded
        // exponents keeps every nonzero magnitude), so a zero midpoint can only be certified
        // with a zero radius — the documented `error_bounds` interval for ±0 (±ulp) would
        // otherwise certify a cancellation that collapsed onto exact 0 while its radius still
        // covers nonzero neighbors (a wrong result, e.g. `log2` just above 1 at low precision).
        if y.repr.significand.is_zero() && !e.significand.is_zero() {
            return false;
        }
        // An unbounded radius — the `Mag::INFINITY` "unknown, retry at a higher guard" signal that
        // a degenerate denominator, a pole the ball straddles, or a root that rounded onto zero
        // exports — can never fit a finite preimage, so it is answered here rather than by the
        // arithmetic below (which asserts its operands finite, as `Repr` ops do).
        if e.is_infinite() {
            return false;
        }
        let (lb, rb, incl_l, incl_r) = R::error_bounds::<B>(y);

        let y = &y.repr;
        let lb = lb.into_repr();
        let rb = rb.into_repr();

        let left = (a + &lb).cmp(&(y + e));
        let right = (y + &rb).cmp(&(a + e));
        let left_ok = if incl_l {
            left != Ordering::Less
        } else {
            left == Ordering::Greater
        };
        let right_ok = if incl_r {
            right != Ordering::Less
        } else {
            right == Ordering::Greater
        };
        left_ok && right_ok
    }
}

// The tests read `LAST_ZIV_RETRIES` (a `thread_local`), which only exists under `std` — gating the
// module on `all(test, std)` (rather than just `test`) keeps no-std test builds compiling.
#[cfg(all(test, feature = "std"))]
mod tests {
    use super::*;
    use crate::round::mode;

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
            // value 1.0, radius 2^(-guard): large on the first attempt, tiny later.
            Ok((F::ONE, F::ONE >> guard as isize))
        });
        let _ = r.unwrap().value();
        assert!(LAST_ZIV_RETRIES.with(|c| c.get()) >= 1);
    }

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
        let (r1, r2) = ctx.ziv_pair(2, |_| Ok(((F::ONE, F::from(10u8)), (F::ONE, F::ZERO))));
        assert_eq!(r1, Err(FpError::ZivRetryLimitExceeded));
        assert_eq!(r2, Err(FpError::ZivRetryLimitExceeded));
    }

    // ziv_pair accepts an exact pair (both radii 0) on the first attempt.
    #[test]
    fn ziv_pair_accepts_exact_first_attempt() {
        let ctx: Context<mode::HalfEven> = Context::new(10);
        LAST_ZIV_RETRIES.with(|c| c.set(usize::MAX));
        let (r1, r2) = ctx.ziv_pair(4, |_| Ok(((F::ONE, F::ZERO), (F::from(2u8), F::ZERO))));
        assert!(matches!(r1, Ok(Exact(_))));
        assert!(matches!(r2, Ok(Exact(_))));
        assert_eq!(LAST_ZIV_RETRIES.with(|c| c.get()), 0);
    }

    // ziv_pair retries while *either* value's interval straddles a boundary; here the second value
    // carries the shrinking radius, so the pair must retry together.
    #[test]
    fn ziv_pair_retries_until_both_contained() {
        let ctx: Context<mode::HalfEven> = Context::new(4);
        let (r1, r2) = ctx.ziv_pair(2, |guard| {
            let radius = F::ONE >> guard as isize;
            Ok(((F::ONE, F::ZERO), (F::ONE, radius)))
        });
        let _ = (r1.unwrap().value(), r2.unwrap().value());
        assert!(LAST_ZIV_RETRIES.with(|c| c.get()) >= 1);
    }

    // ziv_pair propagates a closure error to *both* slots on the first overflowing attempt.
    #[test]
    fn ziv_pair_propagates_closure_error() {
        let ctx: Context<mode::HalfEven> = Context::new(10);
        let (r1, r2) = ctx.ziv_pair::<2>(4, |_| Err(FpError::OutOfDomain));
        assert_eq!(r1, Err(FpError::OutOfDomain));
        assert_eq!(r2, Err(FpError::OutOfDomain));
    }

    // The preimage of a candidate that is a power of the base stops one narrow gap short on the
    // side toward zero — the values below `B^e` are spaced `ulp/B` apart, not `ulp` — and half a
    // narrow gap short for the nearest modes. A ball reaching across that boundary may contain a
    // value that rounds to the predecessor, so it must not be certified. (The bounds used to be
    // `ulp` on both sides, which certified such balls.)
    #[test]
    fn contained_respects_the_narrow_gap_below_a_power_of_the_base() {
        use crate::round::mode;
        // `sig × 10^exp` as a raw representation
        let r = |sig: i64, exp: isize| Repr::<10>::new(IBig::from(sig), exp);
        // the three-digit candidate `sig × 10^exp`, and the containment verdict for the ball
        // `(a, e)` in mode `$mode`
        macro_rules! verdict {
            ($mode:ty, $y:expr, $a:expr, $e:expr) => {{
                let y = crate::FBig::<$mode, 10>::new($y.clone(), Context::new(3));
                Context::<$mode>::contained::<10>(&$a, &$e, &y)
            }};
        }
        // around 1.00 the floats are 0.99, 0.999, 1.00, 1.01: the gaps are 0.001 and 0.01
        let one = r(100, -2);
        let neg_one = r(-100, -2);

        // Up rounds (0.999, 1.00] to 1.00: a ball reaching the predecessor is not inside it …
        assert!(!verdict!(mode::Up, one, r(9994, -4), r(4, -4)));
        // … while one that stays above it is
        assert!(verdict!(mode::Up, one, r(9994, -4), r(2, -4)));
        // Down rounds [−1.00, −0.999) to −1.00, and Away takes the inward side of either sign
        assert!(!verdict!(mode::Down, neg_one, r(-995, -3), r(4, -3)));
        assert!(verdict!(mode::Down, neg_one, r(-9995, -4), r(4, -4)));
        assert!(!verdict!(mode::Away, one, r(9994, -4), r(4, -4)));
        assert!(verdict!(mode::Away, one, r(9994, -4), r(2, -4)));
        assert!(!verdict!(mode::Away, neg_one, r(-9992, -4), r(25, -5)));
        assert!(verdict!(mode::Away, neg_one, r(-9995, -4), r(4, -4)));

        // the nearest modes stop at the midpoints 0.9995 and −0.9995
        assert!(!verdict!(mode::HalfEven, one, r(99951, -5), r(2, -5)));
        assert!(verdict!(mode::HalfEven, one, r(99953, -5), r(2, -5)));
        assert!(!verdict!(mode::HalfEven, neg_one, r(-99951, -5), r(2, -5)));
        assert!(verdict!(mode::HalfEven, neg_one, r(-99953, -5), r(2, -5)));
        assert!(!verdict!(mode::HalfAway, one, r(99951, -5), r(2, -5)));
        assert!(verdict!(mode::HalfAway, one, r(99953, -5), r(2, -5)));
        assert!(!verdict!(mode::HalfAway, neg_one, r(-99951, -5), r(2, -5)));
        assert!(verdict!(mode::HalfAway, neg_one, r(-99953, -5), r(2, -5)));

        // Zero rounds toward zero, so its preimage was never affected: [1.00, 1.01)
        assert!(!verdict!(mode::Zero, one, r(1004, -3), r(5, -3)));
        assert!(verdict!(mode::Zero, one, r(1004, -3), r(4, -3)));

        // an ordinary candidate keeps the wide gaps on both sides: (1.00, 1.02) around 1.01
        let one_oh_one = r(101, -2);
        assert!(verdict!(mode::Up, one_oh_one, r(1004, -3), r(35, -4)));
        assert!(!verdict!(mode::Up, one_oh_one, r(1004, -3), r(45, -4)));

        // binary, three bits: 1.00₂ has the predecessor 0.11₂ = 224/256, one eighth below
        let r2 = |sig: i64, exp: isize| Repr::<2>::new(IBig::from(sig), exp);
        let y = crate::FBig::<mode::Up, 2>::new(r2(4, -2), Context::new(3));
        assert!(!Context::<mode::Up>::contained::<2>(&r2(219, -8), &r2(1, -8), &y));
        assert!(Context::<mode::Up>::contained::<2>(&r2(227, -8), &r2(2, -8), &y));

        // ternary, three digits: 1.00₃ = 9 has the predecessor 222₃/3 = 26/3, one third below
        let r3 = |sig: i64, exp: isize| Repr::<3>::new(IBig::from(sig), exp);
        let y = crate::FBig::<mode::Up, 3>::new(r3(9, 0), Context::new(3));
        assert!(!Context::<mode::Up>::contained::<3>(&r3(80, -2), &r3(2, -2), &y));
        assert!(Context::<mode::Up>::contained::<3>(&r3(80, -2), &r3(1, -2), &y));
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
                LAST_ZIV_RETRIES.with(|c| c.set(usize::MAX));
                let _ = x.exp();
                let exp_retries = LAST_ZIV_RETRIES.with(|c| c.get());
                if exp_retries == usize::MAX {
                    // the loop was never entered: exp resolves |x| < 2^(-p-4) from the mode alone
                    assert!(
                        x.log2_est() < -(p as f32 + 4.0),
                        "exp({x}) at p={p} skipped the Ziv loop above its cutoff"
                    );
                } else {
                    assert!(
                        exp_retries <= MAX_RETRIES,
                        "exp({x}) at p={p} took {exp_retries} retries (expected <= {MAX_RETRIES})"
                    );
                }
            }
        }
    }

    // The saturation endpoint resolves `n + δ` (|δ| below half an ulp) from the mode alone, on
    // either side of `n`: toward zero (`2 − δ` under Down/Zero) and away from zero (`1 + δ` under
    // Up — reached by the complex `erf`, whose residual `−erfc(z)` has a real part of either sign).
    #[test]
    fn saturated_integer_endpoint_steps_both_ways() {
        use crate::round::mode;

        fn d<M: crate::round::Round>(sig: i64, exp: isize) -> crate::FBig<M, 10> {
            crate::FBig::<M, 10>::new(Repr::<10>::new(IBig::from(sig), exp), Context::new(5))
        }
        let one = IBig::from(1u8);
        let neg_one = IBig::from(-1);
        let two = IBig::from(2u8);

        // `1 − δ`: stays at `1`, except under Down/Zero — one ulp toward zero, which across the
        // power-of-ten boundary is the narrower `10⁻⁵` spacing (`0.99999`).
        assert_eq!(
            Context::<mode::Up>::new(5).saturated_integer_endpoint::<10>(&one, Sign::Negative),
            Inexact(d::<mode::Up>(1, 0), NoOp)
        );
        assert_eq!(
            Context::<mode::Down>::new(5).saturated_integer_endpoint::<10>(&one, Sign::Negative),
            Inexact(d::<mode::Down>(99999, -5), SubOne)
        );
        assert_eq!(
            Context::<mode::Zero>::new(5).saturated_integer_endpoint::<10>(&one, Sign::Negative),
            Inexact(d::<mode::Zero>(99999, -5), SubOne)
        );
        assert_eq!(
            Context::<mode::HalfEven>::new(5)
                .saturated_integer_endpoint::<10>(&one, Sign::Negative),
            Inexact(d::<mode::HalfEven>(1, 0), NoOp)
        );

        // `1 + δ`: one ulp *away* from zero under Up — the wider `10⁻⁴` spacing (`1.0001`).
        assert_eq!(
            Context::<mode::Up>::new(5).saturated_integer_endpoint::<10>(&one, Sign::Positive),
            Inexact(d::<mode::Up>(10001, -4), AddOne)
        );
        assert_eq!(
            Context::<mode::Down>::new(5).saturated_integer_endpoint::<10>(&one, Sign::Positive),
            Inexact(d::<mode::Down>(1, 0), NoOp)
        );
        assert_eq!(
            Context::<mode::Zero>::new(5).saturated_integer_endpoint::<10>(&one, Sign::Positive),
            Inexact(d::<mode::Zero>(1, 0), NoOp)
        );

        // `−1 ± δ` mirrors both rows with the flags flipped.
        assert_eq!(
            Context::<mode::Up>::new(5).saturated_integer_endpoint::<10>(&neg_one, Sign::Positive),
            Inexact(d::<mode::Up>(-99999, -5), AddOne)
        );
        assert_eq!(
            Context::<mode::Down>::new(5)
                .saturated_integer_endpoint::<10>(&neg_one, Sign::Negative),
            Inexact(d::<mode::Down>(-10001, -4), SubOne)
        );
        assert_eq!(
            Context::<mode::Zero>::new(5)
                .saturated_integer_endpoint::<10>(&neg_one, Sign::Negative),
            Inexact(d::<mode::Zero>(-1, 0), NoOp)
        );

        // `erfc`'s saturation at `2`: an ordinary boundary in base 10, the same spacing both sides.
        assert_eq!(
            Context::<mode::Down>::new(5).near_two_endpoint::<10>(Sign::Negative),
            Inexact(d::<mode::Down>(19999, -4), SubOne)
        );
        assert_eq!(
            Context::<mode::Zero>::new(5).near_two_endpoint::<10>(Sign::Negative),
            Inexact(d::<mode::Zero>(19999, -4), SubOne)
        );
        assert_eq!(
            Context::<mode::HalfEven>::new(5).near_two_endpoint::<10>(Sign::Negative),
            Inexact(d::<mode::HalfEven>(2, 0), NoOp)
        );
        assert_eq!(
            Context::<mode::Up>::new(5).near_two_endpoint::<10>(Sign::Negative),
            Inexact(d::<mode::Up>(2, 0), NoOp)
        );
        assert_eq!(
            Context::<mode::Up>::new(5).saturated_integer_endpoint::<10>(&two, Sign::Positive),
            Inexact(d::<mode::Up>(20001, -4), AddOne)
        );
    }

    // In base 2 the integer `2` *is* a power of the base: its inner (toward-zero) spacing is the
    // narrow one — at 4 bits the predecessor of `1.000₂ × 2` is `1.111₂ = 1.875` (a `2⁻³` step,
    // against the `2⁻²` step up to `10.01₂ = 2.25`), just as `1 − δ` steps by `2⁻⁴` and `1 + δ`
    // by `2⁻³`.
    #[test]
    fn saturated_integer_endpoint_at_powers_of_the_base() {
        use crate::round::mode;

        fn b<M: crate::round::Round>(sig: i64, exp: isize) -> crate::FBig<M, 2> {
            crate::FBig::<M, 2>::new(Repr::<2>::new(IBig::from(sig), exp), Context::new(4))
        }
        assert_eq!(
            Context::<mode::Down>::new(4).near_two_endpoint::<2>(Sign::Negative),
            Inexact(b::<mode::Down>(15, -3), SubOne)
        );
        assert_eq!(
            Context::<mode::Up>::new(4)
                .saturated_integer_endpoint::<2>(&IBig::from(2u8), Sign::Positive),
            Inexact(b::<mode::Up>(9, -2), AddOne)
        );
        assert_eq!(
            Context::<mode::Down>::new(4).near_one_endpoint::<2>(Sign::Positive),
            Inexact(b::<mode::Down>(15, -4), SubOne)
        );
        assert_eq!(
            Context::<mode::Up>::new(4)
                .saturated_integer_endpoint::<2>(&IBig::from(1u8), Sign::Positive),
            Inexact(b::<mode::Up>(9, -3), AddOne)
        );
        // `near_one_endpoint` keeps its contract: the residual pulls toward zero.
        assert_eq!(
            Context::<mode::Up>::new(4).near_one_endpoint::<2>(Sign::Positive),
            Inexact(b::<mode::Up>(1, 0), NoOp)
        );
        assert_eq!(
            Context::<mode::Zero>::new(4).near_one_endpoint::<2>(Sign::Negative),
            Inexact(b::<mode::Zero>(-15, -4), AddOne)
        );
    }

    // The neighbor of an integer is undefined at unlimited precision.
    #[test]
    #[should_panic(expected = "precision cannot be 0")]
    fn saturated_integer_endpoint_rejects_unlimited_precision() {
        let ctx: Context<mode::HalfEven> = Context::new(0);
        drop(ctx.near_two_endpoint::<10>(Sign::Negative));
    }

    // `near_repr_endpoint` resolves `y + δ` for any finite nonzero repr: `d ≤ p` steps across
    // ordinary and power-of-base gaps (including carry-out to the next power of the base), `d > p`
    // breaks exact midpoint ties in the direction of `res_sign`, and neighbors past the exponent
    // range report `Overflow`/`Underflow`.
    #[test]
    fn near_repr_endpoint_covers_wide_inputs_and_exponent_edges() {
        use crate::round::mode;

        fn d<M: crate::round::Round>(p: usize, sig: i64, exp: isize) -> crate::FBig<M, 10> {
            crate::FBig::<M, 10>::new(Repr::<10>::new(IBig::from(sig), exp), Context::new(p))
        }
        fn b<M: crate::round::Round>(p: usize, sig: i64, exp: isize) -> crate::FBig<M, 2> {
            crate::FBig::<M, 2>::new(Repr::<2>::new(IBig::from(sig), exp), Context::new(p))
        }

        // `d == p` carry-out: `9.99 + δ` under Up steps to `10.0`, while `9.99 - δ` under Down
        // steps to `9.98`.
        let n999 = Repr::<10>::new(IBig::from(999), -2);
        assert_eq!(
            Context::<mode::Up>::new(3).near_repr_endpoint::<10>(&n999, Sign::Positive),
            Ok(Inexact(d::<mode::Up>(3, 1, 1), AddOne))
        );
        assert_eq!(
            Context::<mode::Down>::new(3).near_repr_endpoint::<10>(&n999, Sign::Negative),
            Ok(Inexact(d::<mode::Down>(3, 998, -2), SubOne))
        );

        // `d > p` exact midpoint in base 10: `1.45` (even top digits `14`) and `-1.55` (odd `-15`)
        // at precision 2 — the residual breaks the tie away from or toward zero.
        let pos_mid = Repr::<10>::new(IBig::from(145), -2);
        assert_eq!(
            Context::<mode::HalfEven>::new(2).near_repr_endpoint::<10>(&pos_mid, Sign::Positive),
            Ok(Inexact(d::<mode::HalfEven>(2, 15, -1), AddOne))
        );
        assert_eq!(
            Context::<mode::HalfAway>::new(2).near_repr_endpoint::<10>(&pos_mid, Sign::Negative),
            Ok(Inexact(d::<mode::HalfAway>(2, 14, -1), NoOp))
        );
        let neg_mid = Repr::<10>::new(IBig::from(-155), -2);
        assert_eq!(
            Context::<mode::HalfEven>::new(2).near_repr_endpoint::<10>(&neg_mid, Sign::Positive),
            Ok(Inexact(d::<mode::HalfEven>(2, -15, -1), NoOp))
        );
        assert_eq!(
            Context::<mode::HalfAway>::new(2).near_repr_endpoint::<10>(&neg_mid, Sign::Positive),
            Ok(Inexact(d::<mode::HalfAway>(2, -15, -1), NoOp))
        );
        assert_eq!(
            Context::<mode::HalfEven>::new(2).near_repr_endpoint::<10>(&neg_mid, Sign::Negative),
            Ok(Inexact(d::<mode::HalfEven>(2, -16, -1), SubOne))
        );

        // `d > p` exact midpoint in base 2: `10101₂ · 2^-4 = 21/16` (top 4 bits `1010₂`, even).
        let bin_mid = Repr::<2>::new(IBig::from(0b10101), -4);
        assert_eq!(
            Context::<mode::HalfEven>::new(4).near_repr_endpoint::<2>(&bin_mid, Sign::Positive),
            Ok(Inexact(b::<mode::HalfEven>(4, 0b1011, -3), AddOne))
        );
        assert_eq!(
            Context::<mode::HalfAway>::new(4).near_repr_endpoint::<2>(&bin_mid, Sign::Negative),
            Ok(Inexact(b::<mode::HalfAway>(4, 0b1010, -3), NoOp))
        );

        // Odd base (`B = 3`): `d > p` non-midpoint (`122₃ = 17` at precision 2 -> `12₃ = 5`, rem `2 > 3/2`).
        let tern = Repr::<3>::new(IBig::from(17), -2);
        assert_eq!(
            Context::<mode::HalfEven>::new(2).near_repr_endpoint::<3>(&tern, Sign::Negative),
            Ok(Inexact(
                crate::FBig::<mode::HalfEven, 3>::new(
                    Repr::<3>::new(IBig::from(2), 0),
                    Context::new(2),
                ),
                AddOne
            ))
        );

        // Exponent edges: `2^(isize::MIN + 10)` at 53 bits fits as-is, while its 53-bit successor
        // would need exponent `isize::MIN - 42` -> Underflow.
        let tiny = Repr::<2>::new(IBig::ONE, isize::MIN + 10);
        assert_eq!(
            Context::<mode::HalfEven>::new(53).near_repr_endpoint::<2>(&tiny, Sign::Positive),
            Ok(Inexact(
                crate::FBig::<mode::HalfEven, 2>::new(tiny.clone(), Context::new(53)),
                NoOp
            ))
        );
        assert_eq!(
            Context::<mode::Up>::new(53).near_repr_endpoint::<2>(&tiny, Sign::Positive),
            Err(FpError::Underflow(Sign::Positive))
        );
        // Overflow on carry-out at the top of the exponent range: `(2^4 − 1) · 2^(MAX − 4) + δ`.
        let top = Repr::<2>::new(IBig::from(15), isize::MAX - 4);
        assert_eq!(
            Context::<mode::Up>::new(4).near_repr_endpoint::<2>(&top, Sign::Positive),
            Err(FpError::Overflow(Sign::Positive))
        );
    }
}
