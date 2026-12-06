//! Helpers shared by the `erf` integration tests (`erf.rs` and `erf_prop.rs`).

use dashu_base::{Abs, AbsOrd};
use dashu_cmplx::{CBig, Context, FBig, Repr, Word};
use dashu_float::round::{mode, ErrorBounds};
use dashu_float::Context as FloatCtxt;
use dashu_int::IBig;

pub const FUNCTIONS: [&str; 4] = ["erf", "erfc", "erfcx", "erfi"];

/// Evaluate `erf` (0), `erfc` (1), `erfcx` (2) or `erfi` (3) at the value's own context.
pub fn eval<M: ErrorBounds, const B: Word>(fun: usize, z: &CBig<M, B>) -> CBig<M, B> {
    let ctx = Context::<M>::new(z.context().precision());
    match fun {
        0 => ctx.erf::<B>(z, None),
        1 => ctx.erfc::<B>(z, None),
        2 => ctx.erfcx::<B>(z, None),
        _ => ctx.erfi::<B>(z, None),
    }
    .unwrap()
    .value()
}

/// The value of a representation at unlimited precision, in mode `M`.
pub fn val<M: ErrorBounds, const B: Word>(r: &Repr<B>) -> FBig<M, B> {
    FBig::<M, B>::from_repr(r.clone(), FloatCtxt::<M>::new(0))
}

/// The mode-`M` rounding of a value that is known to a higher precision: re-round it to `p`
/// digits. (Correct whenever the value is not within its own last ulp of a rounding boundary.)
pub fn reround<M: ErrorBounds, const B: Word>(v: &FBig<mode::HalfEven, B>, p: usize) -> FBig<M, B> {
    FBig::<M, B>::from_repr(v.repr().clone(), FloatCtxt::<M>::new(0))
        .with_precision(p)
        .value()
}

/// `|a − b|`, exactly.
pub fn diff<M: ErrorBounds, const B: Word>(a: &Repr<B>, b: &Repr<B>) -> FBig<M, B> {
    (val::<M, B>(a) - val::<M, B>(b)).abs()
}

/// `k` ulps of `v` at precision `p` (of `B^(−p)` when `v` is zero).
pub fn ulps<M: ErrorBounds, const B: Word>(v: &Repr<B>, p: usize, k: usize) -> FBig<M, B> {
    let lead = v.exponent() + v.digits() as isize;
    val(&Repr::<B>::new(IBig::from(k as u32), lead - p as isize))
}

/// Assert `|a − b| ≤ tol`, exactly.
pub fn within<M: ErrorBounds, const B: Word>(
    name: &str,
    a: &Repr<B>,
    b: &Repr<B>,
    tol: &FBig<M, B>,
) {
    assert!(
        diff::<M, B>(a, b).abs_cmp(tol).is_le(),
        "{name}: {a:?} vs {b:?}, tolerance {tol:?}"
    );
}
