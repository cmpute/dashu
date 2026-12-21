//! Complex square root (principal branch; cut on `]−∞, 0]`).

use crate::ball::CBall;
use crate::cbig::CBig;
use crate::repr::{combine_parts, exact, CfpResult, Context};
use dashu_float::round::{ErrorBounds, Round};
use dashu_float::{Context as FloatCtxt, FBig};
use dashu_int::Word;

/// Guard digits (base-B) for `sqrt`. Composes `hypot` + two real `sqrt`s + adds; a modest fixed
/// guard absorbs the accumulated rounding.
const SQRT_GUARD: usize = 12;

impl<R: ErrorBounds> Context<R> {
    /// Principal square root of a complex number (context layer).
    ///
    /// The result has non-negative real part; when the real part is zero the imaginary part is
    /// non-negative. The branch cut lies on `]−∞, 0]`; `sqrt(conj z) == conj(sqrt z)` holds, which
    /// signed zero makes continuous across the cut.
    pub fn sqrt<const B: Word>(&self, z: &CBig<R, B>) -> CfpResult<R, B> {
        if let Some(special) = sqrt_special(z, *self) {
            return special;
        }

        // Principal sqrt through the cancellation-free form (`CBall::sqrt`: for x ≥ 0,
        // `a = sqrt((r+x)/2)`, `b = y/(2a)`; for x < 0 mirrored with `b` carrying the sign of
        // `y`), which avoids the near-cancellation in `r−x` when `|y| ≪ |x|`. Every composition
        // step is a tracked ball op, so the radius is mechanical: an exactly-representable
        // result (√4 = 2, √(3+4i) = 2+i, …) carries a zero radius — the only thing the directed
        // rounding modes can certify against their one-sided preimages. The Ziv driver asserts a
        // limited context (the special-value shortcut above is exact).
        let p = self.precision();
        let [re, im] = self.ziv(SQRT_GUARD, |guard| {
            let pw = p + guard;
            let gctx = FloatCtxt::<R>::new(pw);
            let out = CBall::from_parts(z.re(), z.im(), pw).sqrt(&gctx, pw)?;
            Ok(out.to_parts_radius(&gctx))
        })?;
        Ok(combine_parts(re, im))
    }
}

impl<R: ErrorBounds, const B: Word> CBig<R, B> {
    /// Principal square root (convenience layer).
    ///
    /// # Panics
    ///
    /// Panics if the precision is unlimited, or on an out-of-domain / indeterminate special value.
    #[inline]
    pub fn sqrt(&self) -> Self {
        self.context().unwrap_cfp(self.context().sqrt(self))
    }
}

/// `csqrt` special values for a zero input (preserving signed zeros). An infinite input is a
/// terminal value and is **not** short-circuited here — it returns `None` so the normal path runs
/// and the float `sqrt` rejects it (panicking at the convenience layer), matching `dashu-float`.
fn sqrt_special<R: Round, const B: Word>(
    z: &CBig<R, B>,
    ctx: Context<R>,
) -> Option<CfpResult<R, B>> {
    let f = ctx.float();
    // sqrt(±0 + i·0) = ±0 + i·0 (preserve the real sign of zero)
    if z.is_zero() {
        return Some(Ok(exact(
            FBig::from_repr(z.re().clone(), f),
            FBig::from_repr(z.im().clone(), f),
        )));
    }
    None
}
