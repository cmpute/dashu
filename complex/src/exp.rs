//! Complex exponential and powers.
//!
//! * [`Context::exp`] / [`CBig::exp`]: `exp(x+iy) = e^x·(cos y + i sin y)`.
//! * [`Context::powi`] / [`CBig::powi`]: integer exponent via repeated squaring (branch-cut-free,
//!   cheaper than `exp(n·log z)`).
//! * [`Context::powf`] / [`CBig::powf`]: `exp(w·log z)` on the principal branch.
//!
//! Mirroring `dashu-float`, the power family lives alongside `exp` in a single module.

use crate::ball::CBall;
use crate::cbig::CBig;
use crate::repr::{combine_parts, exact, reborrow_cache, riemann, CfpResult, Context};
use dashu_base::Approximation::*;
use dashu_base::{BitTest, Sign};
use dashu_float::round::ErrorBounds;
use dashu_float::{Ball, Repr};
use dashu_float::{ConstCache, Context as FloatCtxt, FBig, FpError};
use dashu_int::{IBig, Word};

/// Guard digits (base-B) for `exp`. Composes a real `exp`, a `sin_cos`, and two products.
const EXP_GUARD: usize = 14;

/// Guard digits (base-B) for `powf`. Composes `log`, a complex product, and `exp` — the
/// cancellation-prone path, so a larger guard than the bare arithmetic ops.
const POWF_GUARD: usize = 22;

impl<R: ErrorBounds> Context<R> {
    /// Raise a complex number to an integer power under this context (context layer), correctly
    /// rounded via a Ziv loop over the binary-exponentiation (repeated-squaring) chain. No cache.
    ///
    /// `powi(z, 0) = 1`; a negative exponent computes `(1/z)^|n|` directly, so the
    /// sign-dependent overflow/underflow propagates from the closure with `?`. The chain runs on
    /// a `CBall`, so each squaring's compounding relative error joins the radius mechanically
    /// — and an all-exact chain keeps `rad == 0`, which is what certifies an
    /// exactly-representable `zⁿ` under the directed modes. A base with identical parts takes
    /// the exact `t·(1+i)` lattice shortcut instead (see the branch below).
    pub fn powi<const B: Word>(&self, z: &CBig<R, B>, exp: IBig) -> CfpResult<R, B> {
        let (sign, n) = exp.into_parts();
        if n.is_zero() {
            // z⁰ = 1 is exact at every precision, so the unlimited-precision constant is the
            // correctly rounded result under every mode
            return Ok(Exact(CBig::ONE));
        }
        let negative = sign == Sign::Negative;
        if z.is_infinite() {
            // |n| >= 2: an infinite base can't be raised to a higher power (the terminal-infinity
            // model rejects infinite operands); report Indeterminate like the other complex
            // transcendentals rather than leaking the float layer's InfiniteInput.
            return Err(FpError::Indeterminate);
        }

        let p = self.precision();
        let nlen = n.bit_len();

        // Diagonal shortcut: z = t·(1+i) with *identical exact parts* ⇒ `zⁿ = tⁿ·(1+i)ⁿ`, where
        // `(1+i)ⁿ` sits on the exact half-power-of-two lattice (magnitude `2^(n/2)` in steps of
        // √2, arguments in multiples of π/4), so both components are the one certified real
        // power `tⁿ` scaled by a power of two — and the zero component of an even power
        // is *exactly* zero. The generic squaring chain cannot certify that zero: its `a² − b²`
        // cancels onto exact 0 at every working precision (the parts are the same value), but
        // the tracked radius stays a division-rounding ε > 0, which the strict zero-candidate
        // certification (no nonzero real rounds to 0) correctly refuses — an endless retry. The
        // near-diagonal z (parts *rounding* together at low precision but distinct) deliberately
        // does not enter here: their true zero component is nonzero, and the retry that
        // separates the squares is the certification working.
        if z.re() == z.im() && !z.re().significand().is_zero() {
            let [re, im] = self.ziv(nlen + 6, |guard| {
                let pw = p + guard;
                let fctx = FloatCtxt::<R>::new(pw);
                let exp: IBig = if negative {
                    -IBig::from(n.clone())
                } else {
                    IBig::from(n.clone())
                };
                // `tⁿ`, certified by the real Ziv loop under this mode (negative `n` included)
                let tp =
                    Ball::from_rounded(fctx.powi(z.re(), exp.clone())?.map(FBig::into_repr), pw);
                // `(1+i)ⁿ = 2^((n−r)/2)·(±1, ±1)` on the exact lattice: `r = n mod 2`, and the
                // signs follow the angle `n·π/4` — `q = n mod 8` (floor) indexes the table.
                let eight = IBig::from(8);
                let q = ((&exp % &eight) + &eight) % &eight;
                let r = &q % 2u32;
                let k = (exp.clone() - r) / 2u32;
                let lattice: [(i32, i32); 8] = [
                    (1, 0),
                    (1, 1),
                    (0, 1),
                    (-1, 1),
                    (-1, 0),
                    (-1, -1),
                    (0, -1),
                    (1, -1),
                ];
                let (a, b) = lattice[usize::try_from(q).unwrap()];
                // The lattice magnitude `2^k`, evaluated by the float `powi` in *this* base and
                // certified by its own Ziv loop. For the binary base it is a bare exponent shift
                // (exact at every precision); above it, it is exact whenever `2^k` fits the
                // working precision — the common small-|k| case, and what keeps an
                // exactly-representable `zⁿ` certifiable under the directed modes.
                //
                // The magnitude must be built in *base 2*: `2^k = B^(k·log_B 2)` has no exact
                // `Repr<B>` form for a non-binary `B`, so reading the exponent against the base
                // (`FBig::from_parts(v, k)`, the natural-looking spelling) yields `v·B^k` — exact
                // only for `B = 2` and silently wrong everywhere else (base-10 `(1+i)⁴` came out
                // as `−100`). Here the ratio `log_B 2` is *computed*, so the conversion's own
                // rounding joins the radius like any other.
                let pow2 = Ball::from_rounded(
                    fctx.powi(&Repr::<B>::new(IBig::from(2u8), 0), k)?
                        .map(FBig::into_repr),
                    pw,
                );
                let part = |v: i32| -> Result<Ball<B>, FpError> {
                    if v == 0 {
                        return Ok(Ball::exact(Repr::<B>::zero()));
                    }
                    // the lattice factor is exact (or carries its conversion rounding): its
                    // product with `tⁿ` costs one rounding
                    let s = if v < 0 { -pow2.clone() } else { pow2.clone() };
                    s.mul(&tp, pw)
                };
                Ok([
                    part(a)?.to_value_radius::<R>(&fctx),
                    part(b)?.to_value_radius::<R>(&fctx),
                ])
            })?;
            return Ok(combine_parts(re, im));
        }

        // Initial guard scales with `nlen` (each squaring roughly doubles the relative error,
        // which the ball product rule tracks); sized so the first attempt certifies a non-tie
        // result.
        let initial_guard = nlen + 6;
        let [re, im] = self.ziv(initial_guard, |guard| {
            let pw = p + guard;
            let fctx = FloatCtxt::<R>::new(pw);
            // start from z (positive exponent, always exact) or its ball reciprocal (negative
            // exponent, exact only when 1/z is exactly representable — `rad == 0` knows).
            let entry = CBall::from_parts(z.re(), z.im(), pw);
            let start = if negative { entry.inv(pw)? } else { entry };
            // left-to-right binary exponentiation; every product's compounding rounding is
            // tracked, and an all-exact chain keeps `rad == 0` on both components — which is
            // what lets the directed rounding modes certify the exactly-representable zⁿ (the
            // hand-written radius carried the same special case as an `Exact`-flag counter).
            let mut acc = start.clone();
            for i in (0..nlen - 1).rev() {
                acc = acc.sqr(pw)?;
                if n.bit(i) {
                    acc = acc.mul(&start, pw)?;
                }
            }
            Ok(acc.to_parts_radius(&fctx))
        })?;
        Ok(combine_parts(re, im))
    }

    /// Complex exponential under this context (context layer). Computes `e^x·(cos y + i·sin y)`
    /// from `dashu-float`'s (correctly-rounded) `exp` and `sin_cos`, wrapped in a Ziv loop that
    /// certifies both parts; the cache is threaded into both (the convenience layer passes `None`).
    ///
    /// Special values: `exp(0) = 1`; `exp(+inf + i·finite) = +∞` (Riemann point);
    /// `exp(-inf + i·finite) = 0`; an infinite imaginary part makes the trig undefined
    /// (`Indeterminate`).
    pub fn exp<const B: Word>(
        &self,
        z: &CBig<R, B>,
        mut cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        if z.is_zero() {
            return Ok(exact(FBig::ONE, FBig::ZERO));
        }
        if z.is_infinite() {
            if z.im().is_infinite() {
                return Err(FpError::Indeterminate); // cos/sin(±inf) undefined
            }
            return if z.re().sign() == Sign::Positive {
                Ok(riemann(*self))
            } else {
                Ok(exact(FBig::ZERO, FBig::ZERO))
            };
        }

        // `e^x·(cos y + i·sin y)` through the ball composition (`CBall::exp`): the float
        // `exp`/`sin_cos` kernels run on the midpoints and the input radii (zero here — the
        // entry is exact) propagate mechanically through the two tracked products. The Ziv
        // driver asserts a limited context (the special-value shortcuts above are exact and
        // need no precision); overflow from a large real part propagates from the closure
        // with `?`.
        let p = self.precision();
        let [re, im] = self.ziv(EXP_GUARD, |guard| {
            let pw = p + guard;
            let gctx = FloatCtxt::<R>::new(pw);
            let out =
                CBall::from_parts(z.re(), z.im(), pw).exp(&gctx, pw, reborrow_cache(&mut cache))?;
            Ok(out.to_parts_radius(&gctx))
        })?;
        Ok(combine_parts(re, im))
    }

    /// Raise `base` to a complex power under this context (context layer): `exp(w·log base)` on the
    /// principal branch, correctly rounded via a Ziv loop. `powf(0, 0) = 1` (matching `FBig::powf`).
    ///
    /// The result's error is amplified by the exponent magnitude `‖w·log base‖`: the outer `exp`
    /// multiplies the error in `w·log base` by the result magnitude, so the per-part radius carries
    /// a data-dependent `‖w·log base‖` factor (mirroring `FBig::powf`). Overflow (a large exponent)
    /// propagates from the closure with `?`.
    pub fn powf<const B: Word>(
        &self,
        base: &CBig<R, B>,
        w: &CBig<R, B>,
        mut cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        if w.is_zero() {
            return Ok(Exact(CBig::ONE)); // powf(z, 0) = 1, incl. powf(0, 0)
        }
        // Through the ball compositions: `log` folds its kernels' input radii, the complex
        // product is tracked by the ball rule, and `exp`'s fold amplifies the radius of
        // `w·log base` by the result magnitude — the old hand-written `(|w·log z|₁+1)·16`
        // L1 factor, paid unconditionally on both parts, is replaced by the per-component,
        // relative-condition-correct mechanical fold.
        let p = self.precision();
        let [re, im] = self.ziv(POWF_GUARD, |guard| {
            let pw = p + guard;
            let fctx = FloatCtxt::<R>::new(pw);
            let lz = CBall::from_parts(base.re(), base.im(), pw).log(
                &fctx,
                pw,
                reborrow_cache(&mut cache),
            )?;
            let wlogz = CBall::from_parts(w.re(), w.im(), pw).mul(&lz, pw)?;
            let hi = wlogz.exp(&fctx, pw, reborrow_cache(&mut cache))?;
            Ok(hi.to_parts_radius(&fctx))
        })?;
        Ok(combine_parts(re, im))
    }
}

impl<R: ErrorBounds, const B: Word> CBig<R, B> {
    /// Integer power (convenience layer).
    ///
    /// # Panics
    ///
    /// Panics on an indeterminate / out-of-domain result (e.g. `0⁻¹`).
    #[inline]
    pub fn powi(&self, exp: IBig) -> Self {
        self.context().unwrap_cfp(self.context().powi(self, exp))
    }

    /// Complex exponential `e^z` (convenience layer).
    ///
    /// # Panics
    ///
    /// Panics if the precision is unlimited or on an indeterminate special value.
    #[inline]
    pub fn exp(&self) -> Self {
        self.context().unwrap_cfp(self.context().exp(self, None))
    }

    /// Complex power `self^w` (convenience layer).
    ///
    /// `powf(z, 0) = 1` (including `powf(0, 0) = 1`), matching `FBig::powf` and the real `0⁰ = 1`
    /// convention.
    #[inline]
    pub fn powf(&self, w: &Self) -> Self {
        self.context()
            .unwrap_cfp(self.context().powf(self, w, None))
    }
}
