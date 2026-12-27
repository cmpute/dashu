`dashu` provides the power, exponential, logarithmic, and root families for the integer, float, and complex types. For `FBig`/`DBig` and `CBig`, like all inexact operations, these come in [two layers](../types.md#two-layer-api) — a `Context` layer that returns the rounding result and a convenience layer that unwraps it.

## Integer powers and roots

The integer types provide the full power/root family (the root methods come from the `SquareRoot` / `SquareRootRem` / `CubicRoot` / `CubicRootRem` / `NthRoot` / `NthRootRem` traits in `dashu-base`):

- `pow(exp)` — exponentiation (`exp` is a `usize`).
- `sqr()` / `cubic()` — square / cube, cheaper than the explicit `x * x` / `x * x * x` forms.
- `sqrt()` / `sqrt_rem()`, `cbrt()` / `cbrt_rem()` — square / cube root, with the remainder variant
  returning `(root, remainder)` in one pass (for `sqrt_rem`, `root² ≤ self < (root+1)²`).
- `nth_root_rem(n)` — the n-th root together with the remainder, returned as `(root, remainder)`
  in one pass (`root^n ≤ self < (root+1)^n` for nonnegative inputs).
- `ilog(&base)` — the truncated base-`base` logarithm.

`UBig` and `IBig` also carry an inherent `nth_root(n)` returning `(root, exact)` — the floor
root (truncated toward zero) together with whether `root^n == self`, computed without
materializing the remainder or an extra power for composite orders. Like every inherent
method, it shadows `NthRoot::nth_root` in method-call position, so call the trait explicitly
when only the root is needed. On a negative `IBig`, the inherent `nth_root` (like the trait)
panics for an even `n`.

`IBig::sqrt` returns a `UBig` and panics on a negative value; an even `nth_root` of a negative
`IBig` also panics. `NthRoot` is implemented for both `UBig` and `IBig`; `NthRootRem` for `UBig`
and the primitive unsigned integers. `ilog` panics on zero or a base of 0 or 1.

```rust
use dashu::base::{CubicRoot, NthRoot, NthRootRem, SquareRoot, SquareRootRem};
use dashu::integer::{IBig, UBig};

let n = UBig::from(10u32);
assert_eq!(n.pow(3), UBig::from(1000u32));
assert_eq!(n.sqr(), UBig::from(100u32));
assert_eq!(n.cubic(), UBig::from(1000u32));
assert_eq!(UBig::from(1000u32).sqrt_rem(), (UBig::from(31u8), UBig::from(39u8)));
assert_eq!(UBig::from(27u8).cbrt(), UBig::from(3u8));
assert_eq!(UBig::from(1001u16).nth_root(3), (UBig::from(10u8), false));
assert_eq!(IBig::from(-1024).nth_root(5), (IBig::from(-4), true));
assert_eq!(NthRoot::nth_root(&UBig::from(1024u16), 5), UBig::from(4u8));
assert_eq!(
    NthRootRem::nth_root_rem(&UBig::from(1024u16), 5),
    (UBig::from(4u8), UBig::from(0u8))
);
```

## Real functions

- Exponential: `exp`, `exp_m1` ($e^x - 1$, accurate near zero).
- Logarithm: `ln`, `ln_1p` ($\ln(1+x)$, accurate near zero), plus the base-2 and base-10 logarithms `log2` and `log10` (correctly rounded; exact for exact powers of the base).
- Powers and roots: `powi(IBig)`, `powf(&FBig)`, `sqr`, `cubic`, `sqrt`, `cbrt`, `nth_root(&n)`, and `hypot(&other)` ($\sqrt{x^2+y^2}$, overflow-safe).
- Constants: `FBig::pi(precision)` for π and `FBig::e(precision)` for *e*. π benefits from reuse across calls via [`CachedFBig`](../float/cached.md); *e* is self-contained (it depends on no other constant) and is computed directly by binary splitting on `Σ 1/k!`, so it is not cached.

(`exp2`/`exp10` are deferred to a later release.)

## Complex functions

`CBig` mirrors the real set with `exp`, `ln`, `sqrt`, `powi`, and `powf`, built on the real implementations. The identities are

$$\exp(x+iy) = e^x(\cos y + i\sin y), \qquad \log z = \ln|z| + i\,\arg z,$$

with `ln`'s principal branch cut on $(-\infty, 0]$ — so the sign of an imaginary zero selects the side of the cut. See [Standards Compliance](../compliance.md) for the full C99 Annex G special-value and branch-cut tables.
