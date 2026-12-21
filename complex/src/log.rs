//! Complex natural logarithm `log(z) = ln|z| + i·arg(z)` (principal branch; cut on `]−∞, 0]`).

use crate::ball::CBall;
use crate::cbig::CBig;
use crate::repr::{combine_parts, exact, reborrow_cache, CfpResult, Context};
use dashu_base::{Approximation, Sign};
use dashu_float::round::{ErrorBounds, Rounding};
use dashu_float::{ConstCache, Context as FloatCtxt, FBig, Repr};
use dashu_int::Word;

/// Guard digits (base-B) for `log`. Composes `hypot` (for `|z|`), `ln`, and `atan2`.
const LOG_GUARD: usize = 14;

impl<R: ErrorBounds> Context<R> {
    /// Complex natural logarithm under this context (context layer). `log z = ln|z| + i·arg(z)`,
    /// with the imaginary part in `]−π, π]`. The cache threads into `ln` and `atan2`.
    ///
    /// Special values: `log(0) = -∞ + i·0`; `log(±∞) = +∞`; the branch cut on `]−∞, 0]` is handled
    /// by the signed-zero `atan2` (so `log(-r ± i0) = ln r ± iπ`).
    pub fn log<const B: Word>(
        &self,
        z: &CBig<R, B>,
        mut cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        if z.is_zero() {
            let (re, im) = (z.re(), z.im());
            let neg_inf = FBig::from_repr(Repr::neg_infinity(), self.float());
            // log(±0 ± i·0) = -∞ + i·arg(±0 ± i·0), where arg is the signed-zero atan2:
            // atan2(±0, +0) = ±0 (exact) and atan2(±0, −0) = ±π (inexact), both carrying the
            // imaginary part's sign — so `clog(-0 ± i·0) = -∞ + i·±π`.
            if re.is_neg_zero() {
                if self.precision() == 0 {
                    // π isn't exactly representable at unlimited precision — keep the historical
                    // `+0` imaginary part (the zero shortcut bypasses the Ziv precision check).
                    return Ok(exact(
                        neg_inf,
                        FBig::from_repr(Repr::zero_with_sign(Sign::Positive), self.float()),
                    ));
                }
                let mut pi = self.float().pi::<B>(reborrow_cache(&mut cache));
                if im.is_neg_zero() {
                    // Negate π, flipping the rounding adjustment (`AddOne` ↔ `SubOne`): negating a
                    // value negates its significand, so the adjustment applied to the truncated
                    // significand flips sign (`Approximation::map` would keep the error unchanged).
                    pi = match pi {
                        Approximation::Exact(v) => Approximation::Exact(-v),
                        Approximation::Inexact(v, Rounding::AddOne) => {
                            Approximation::Inexact(-v, Rounding::SubOne)
                        }
                        Approximation::Inexact(v, Rounding::SubOne) => {
                            Approximation::Inexact(-v, Rounding::AddOne)
                        }
                        Approximation::Inexact(v, Rounding::NoOp) => {
                            Approximation::Inexact(-v, Rounding::NoOp)
                        }
                    };
                }
                return Ok(combine_parts(Approximation::Exact(neg_inf), pi));
            }
            return Ok(exact(
                neg_inf,
                FBig::from_repr(Repr::zero_with_sign(im.sign()), self.float()),
            ));
        }
        // An infinite input is a terminal value: it is not short-circuited here (the `log(0)`
        // shortcut above is exact and needs no precision) — it falls through and the float `hypot`
        // rejects it, panicking at the convenience layer.

        // `ln|z| + i·arg(z)` through the ball composition (`CBall::log`): the float
        // `hypot`/`ln`/`atan2` kernels run on the midpoints, and the input radii propagate
        // through the exact inequalities `|Δln r| ≤ (hi−lo)/lo` and `|Δarg| ≤ ‖δz‖/lo` — the
        // old hand-written `B^{1-pw}` term, which priced `hypot`'s propagation near `|z| = 1`
        // unconditionally, falls out of the fold at the same order there and far tighter
        // everywhere else. The Ziv driver asserts a limited context.
        let p = self.precision();
        let [re, im] = self.ziv(LOG_GUARD, |guard| {
            let pw = p + guard;
            let gctx = FloatCtxt::<R>::new(pw);
            let out =
                CBall::from_parts(z.re(), z.im(), pw).log(&gctx, pw, reborrow_cache(&mut cache))?;
            Ok(out.to_parts_radius(&gctx))
        })?;
        Ok(combine_parts(re, im))
    }
}

impl<R: ErrorBounds, const B: Word> CBig<R, B> {
    /// Complex natural logarithm (principal branch; convenience layer).
    ///
    /// # Panics
    ///
    /// Panics if the precision is unlimited.
    #[inline]
    pub fn ln(&self) -> Self {
        self.context().unwrap_cfp(self.context().log(self, None))
    }
}
