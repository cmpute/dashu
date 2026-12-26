# Changelog

## Unreleased

### Add
- `NthRoot` (math) and `NthRootRem` (ring) traits, mirroring `SquareRoot` and
  `SquareRootRem`/`CubicRootRem`: `fn nth_root(&self, n: usize) -> Self::Output`
  and `fn nth_root_rem(&self, n: usize) -> (Self::Output, Self)`. Implemented for
  the primitive unsigned integers `u8`–`u128` with floor semantics and
  `root^n + rem == self`, `0 <= rem < (root + 1)^n - root^n`.
- `SquareRootExact`, `CubicRootExact` and `NthRootExact` traits in `ring`, exposing
  `*_exact()` methods returning `(root, bool)` plus `is_square()`, `is_cube()` and
  `is_nth_power(n)` predicates. `NthRootExact::nth_root_exact` is deprecated for now:
  the next version is expected to rename it to `nth_root` and unify the
  exact-returning root interface for `sqrt`, `cbrt` and nth roots.
- `nth_root_approx(mantissa, exponent, n)`: a table-assisted (512 bytes),
  `no_std` fixed-width binary-float estimator for `(mantissa · 2^exponent)^(1/n)`
  with about 8 bits of relative accuracy, used as an initial root seed by
  `dashu-int`. The two 256-entry tables index the normalized significand and
  logarithm fraction, so they are independent of the root order and exponent.
- `PartialEuclid` trait with `partial_euclid(a, b, bound)`, generic over the right operand
  (the associated `Output` type holds the unsigned magnitude): runs the Euclidean algorithm on
  the absolute values of `(a, b)` and returns the adjacent remainder pair `(prev, curr)` at
  the first position of the sequence where `curr <= bound` (with `prev > bound >= curr`).
  This is the remainder oracle needed by Cornacchia's method for solving `x^2 + d*y^2 = m`.

### Change
- Move the public-API tests for `Approximation`, `DivRem`/`DivRemEuclid`, `Gcd`/`ExtendedGcd`,
  `SquareRootRem`/`CubicRootRem`, `EstimatedLog2`, `Signed`/`AbsOrd` and `FloatEncoding` out of
  inline test modules into `tests/` integration tests. The inline random root loops become
  bounded `tests/root_prop.rs` property tests, the cheap primitive-trait property checks moved
  from the fuzz crate to `tests/primitives_prop.rs` (proptest is now a dev-dependency), and only
  the private no-std `log2_fp8`/`ceil_log2_fp8` test stays inline.

## 0.6.2

### Fix
- `FloatEncoding::encode` (the `f32`/`f64` encoder) rounds the magnitude once, at the unit in the
  last place of the result (clamped at the smallest subnormal), so that every discarded bit takes
  part in the rounding decision. It used to round a truncated significand first: a sticky bit was
  ignored for wide mantissas, results in `(2^-150, 2^-149)` were flushed to zero, subnormals were
  misrounded, and the minimum mantissa shifted past the word width.
- `Abs::abs` on primitive floats returns `+0.0` for `-0.0` and clears the sign bit of a NaN
  (payload preserved), like IEEE `abs` and the standard `f64::abs` (it used to return the operand
  unchanged).
- `AbsOrd::abs_cmp` on signed integers no longer panics for `iN::MIN` (the absolute value used
  to overflow).
- `log2_est` of a `u128` near `u128::MAX` returns a finite estimate again (the estimate used to
  overflow to infinity), and the no-std `log2_bounds` for primitive floats always return an
  interval that contains the true value.
- Documentation: the bound of `CubicRoot::cbrt_rem`'s remainder is stated as inclusive
  (`rem <= 3 * root^2 + 3 * root`), as the code treats it.

## 0.6.1

- No changes to this crate (published in the coordinated 0.6.1 release train).

## 0.6.0

### Add
- **`DivExact` / `DivExactAssign` re-exported from `num-modular`** — dashu-base now exposes the exact
  division traits (new in v0.6). They carry a `Precompute` parameter; dashu's integer impls use the
  empty precomputation `()`, so call sites pass `&()` (`n.div_exact(d, &())`).
- `Approximation::value_with_exact()` — the value together with an `is_exact` flag (used by the float
  Ball exact-tracking ops).
- `ParseError::InvalidSyntax` — for structurally malformed input (breaking for exhaustive matches).

## 0.5.1

### Fix
- `BitTest::bit` on signed integers now reports the sign-bit position correctly. The masked
  value `self & (1 << position)` was compared with `> 0`, which is always false at the sign-bit
  position (`BITS-1`) because `1 << (BITS-1)` is `iN::MIN` (negative); it now compares with
  `!= 0`, so e.g. `(-18i32).bit(31)` correctly returns `true`. (Found by the `fuzz/tests/base`
  differential.)
- `FloatEncoding::encode` no longer produces `NaN` for very large positive exponents. The
  overflow-routing bound `top_bit = (BITS - leading_zeros) + exponent` was computed in `i16`,
  which wrapped for huge exponents and misrouted them away from the overflow branch (e.g.
  `f64::encode(256, 32759)` returned `NaN`); it is now computed in `i32` and correctly returns
  `Inexact(±INFINITY, …)`. (Found by the `fuzz/tests/base` differential.)

## 0.5.0

### Remove
- `AbsEq` trait (folded into `AbsOrd`; use `.abs_cmp(..).is_eq()`).

### Improve
- Documented all previously-undocumented public items (associated types/methods on the arithmetic
  traits `DivRem`/`DivRemEuclid`/`Gcd`/`ExtendedGcd`/`SquareRootRem`/`CubicRootRem`, `Abs`/
  `UnsignedAbs`/`AbsOrd`/`Signed`/`Inverse`/`SquareRoot`/`CubicRoot`, the `Approximation` methods,
  the `FloatEncoding` associated types, and the `Sign` variants) and enabled `#![deny(missing_docs)]`
  together with `clippy::dbg_macro`, `clippy::undocumented_unsafe_blocks`, and
  `clippy::let_underscore_must_use` as crate-level denies.

## 0.4.3

### Add
- `Sign::as_sign_str` helper for rendering a sign as `+`/`-`/`` (empty), used by the formatting traits.
- Fast path for integer `sqrt` using native `f64::sqrt` on small inputs (requires `std` feature).

## 0.4.2

- Fix `log2_bounds` to return strictly enclosing bounds.
- Bump MSRV from 1.61 to 1.68.

## 0.4.1

- Mark `AbsEq` as deprecated.
- Re-implement functions `next_up` and `next_down`, and expose them through the `utils` module.

## 0.4.0

### Add

- Add `is_positive()` and `is_negative()` to the `Signed` trait.

### Change

- `SquareRoot` and `CubicRoot` are moved to `dashu_base::math`.
- `AbsCmp` is renamed to `AbsOrd`.
- `FBig::square` and `Context::square` are renamed to `sqr`.

## 0.3.1

- Add trait `Inverse`.
- Implement `AbsCmp` and `AbsEq` for primitive types.

## 0.3.0

### Add

- Add trait `AbsCmp` and `AbsEq`
- Add trait `FloatEncoding` and implement it for `f32` and `f64`
- Add trait `Signed` and implement it for all signed primitive types
- Add conversion between `Sign` and `bool`
- Implement `Abs` for `f32` and `f64`
- Add types `error::{ConversionError, ParseError}` (originates from `dashu-int`)
- Add trait `SquareRoot`, `SquareRootRem`, `CubicRoot`, `CubicRootRem`
- Implement `EstimatedLog2` for `f32`, `f64` and signed integers

### Change

- `trailing_zeros` has been removed from the `BitTest` trait
- The definition of `BitTest::bit_len` has changed, and `BitTest` is now implemented for signed integers.

### Remove

- `Root` and `RootRem` are removed (use `SquareRoot`, `SquareRootRem`, etc. instead)

## 0.2.1

- Implement `RootRem` for `u8`, `u16`, `u32`
- Add trait `Root` and implement it for `u8`, `u16`, `u32`, `u64`, `u128`

## 0.2.0

- Add traits `Approximation`, `Sign` and `EstimatedLog2`.

## 0.1.1

- Fix the bug of the GCD algorithm.

## 0.1.0 (Initial release)

- including several common trait definitions.
