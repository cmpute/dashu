# Changelog

## Unreleased

### Fix
- `NumOrd` orders a zero rational correctly against small positive floats (a zero used to rank
  above every positive float below 1/2, because the magnitude estimate read its empty
  significand as the value 1).
- `log2_bounds` rounds the subtraction of the numerator's and denominator's bounds outwards, so
  the returned interval always contains the true value (the plain `f32` subtraction used to be
  able to round a bound past the true logarithm).
- `NumHash` of a `Relaxed` value whose numerator and denominator share the hash modulus
  `2^127 - 1` as a common factor matches the hash of its reduced value (the denominator inverse
  used to be taken as 1 for a zero residue without reducing the numerator first).
- `num_traits::Signed::abs_sub` for `RBig`/`Relaxed` returns the positive difference
  `max(a - b, 0)`, as the trait documents, instead of the magnitude `|a - b|`.
- `num_traits::Pow<usize>` panics for an exponent above `isize::MAX` instead of wrapping it
  into a negative one (which wrongly took the reciprocal path and computed a reciprocal).

- Expanded-form literals (`from_str_expanded`) handle huge exponents: the exact value is built
  for any representable exponent, and an exponent whose power-of-two part cannot be counted by
  a `usize` panics (the value is too large to be represented) instead of wrapping to `1` in
  release builds (`16^(usize::MAX / 4 + 1)` used to be read as `1`).
- `RBig::to_float` / `Relaxed::to_float` no longer round twice. The quotient used to be rounded to
  an integer first and to the requested precision afterwards; whenever the first rounding landed
  on, or crossed, a midpoint of the second, the two compounded into an error of one unit in the
  last digit (and a wrong `Rounding` flag). For example
  `RBig::from_parts(6.into(), 11u8.into()).to_float::<HalfEven, 10>(16)` returned
  `0.5454545454545454` instead of the correctly rounded `0.5454545454545455`. Both `HalfEven`
  (for values just above a midpoint) and `HalfAway` — the `DBig` mode (for values just below one)
  were affected, in every base: in a sample of random rationals with six-digit operands at 16
  digits, 2.6% came out wrong, and the result even depended on whether the value was stored
  reduced. The digits dropped from the quotient and the remainder now take part in a single
  rounding step, for numerators of any width. The directed modes (`Zero`, `Away`, `Up`, `Down`)
  were not affected.
- `to_float` is also much faster when the numerator has far more digits than the requested
  precision (up to about 100 times in base 2 in measurements): only the digits that can be kept
  are divided, instead of the whole quotient.

### Change
- `RBig::to_float` / `Relaxed::to_float` now delegate to the float crate's division kernel (the
  new `Context::div_int`) instead of carrying a copy of it; the results are unchanged.

## 0.6.0

### Change
- **(breaking) `RBig::pow` / `Relaxed::pow` now take an `isize` exponent** (was `usize`). Negative
  exponents reciprocate first (`x.pow(-n) == 1/x^n`); a zero base with a negative exponent panics.
  Non-negative exponents behave as before; call sites passing a `usize` variable need an `as isize`
  cast.
- Removed the `rustversion` dependency; the unversioned `rand` / `rkyv` feature aliases now select the
  newest versions (`rand_v010` / `rkyv_v08`).

### Add
- rkyv 0.7 / 0.8 support (`rkyv_v07`/`rkyv_v08`) — derive-based archive.

### Fix
- `from_str` / `from_str_expanded` reject malformed input (multiple `/` separators, a bad repetend)
  with `ParseError::InvalidSyntax` instead of `InvalidDigit`.

## 0.5.1

### Add
- `RBig::from_str_expanded` / `Relaxed::from_str_expanded`: parse a positional-expansion
  string in any base 2–36 into a rational — the full inverse of `in_expanded(radix)`. Accepts
  fixed-point (`1.5`, `-.25`, `3.`), scientific, and repeating notation with the repetend
  parenthesized after the radix point (`0.1(6)` = 1/6, `0.(3)` = 1/3). The scientific marker is
  `e`/`E` for base 10 and `@` for every other base (`e`/`E` are themselves digits once the base
  reaches 15). Underscore separators are allowed in any digit run, and digits above 9 are
  case-insensitive `a`–`z`/`A`–`Z`. Terminating expansions round-trip through
  `format!("{:.N}", x.in_expanded(radix))`, and every rational (including repeating expansions)
  round-trips exactly through `format!("{:#}", x.in_expanded(radix))`. Structurally malformed
  input (an unclosed or empty repetend, or a repetend with no preceding radix point) returns
  `ParseError::InvalidDigit`; `radix` outside 2–36 panics, matching `in_expanded`.
- `RBig::from_str_decimal` / `Relaxed::from_str_decimal` are retained as convenience aliases
  for `from_str_expanded(src, 10)`.
- `num_traits::Pow<isize>` is now implemented for `RBig` and `Relaxed` (and their
  references). Negative exponents reciprocate first, so e.g. `(2/3).pow(-1isize) == 3/2`;
  a zero base raised to a negative power panics with divide-by-zero. The native
  `RBig::pow` / `Relaxed::pow` keep an unsigned (`usize`) exponent for now — widening them
  to `isize` is a planned v1.0 breaking change (see V1-ROADMAP).

### Fix
- Constructing or reducing an `RBig` with two large, similarly-sized operands no longer aborts with
  "internal error: not enough memory allocated". The underlying integer GCD scratchpad is now sized
  for the worst-case division reachable during reduction (see the `dashu-int` changelog).

## 0.5.0

### Fix
- `UBig::try_from(RBig)` (and `TryFrom<Repr> for UBig`) now tests the reduced denominator (a value is
  an integer iff its denominator is 1) instead of the numerator magnitude. Previously it returned
  `Ok(1)` for any value with numerator ±1 (e.g. `1/2` → `Ok(1)`) and `Err(LossOfPrecision)` for every
  integer whose magnitude wasn't 1 (e.g. `5` → `Err`); it now converts integers correctly and rejects
  non-integers.
- Fixed a broken intra-doc link to `Display` in `InRadix`'s docs (`core::fmt::Display`), surfaced by
  `cargo doc -D warnings`.
- (internal) The `in_expanded` formatting unit tests failed to compile under `no_std` (`cargo test --no-default-features`) because the `format!` macro was not imported; the test module now imports `alloc::format`.

### Change
- **(breaking)** `From<Repr> for FBig`, `From<RBig> for FBig`, and `From<Relaxed> for FBig` are now `TryFrom`. The conversion succeeds only when the value is exactly representable in the target base (every prime factor of the reduced denominator divides the base), otherwise it returns `ConversionError::LossOfPrecision`. For a correctly-rounded conversion use `RBig::to_float` / `Relaxed::to_float`.
- `in_radix`/`from_str_with_radix_prefix` now use `u8` for the radix (was `u32`), matching `dashu-int`.
- (internal) Expanded-position formatting is faster: the integer part uses `dashu_int::UBig::to_digits`, and the non-repetend fractional path now extracts digits in batches through a precomputed `dashu_int::fast_div::ConstDivisor` (one big-int division per word of digits, instead of one division per digit).

### Improve
- Documented the `fmt` and `fmt::expanded` modules and enabled `#![deny(missing_docs)]` together
  with `clippy::dbg_macro`, `clippy::undocumented_unsafe_blocks`, and `clippy::let_underscore_must_use`
  as crate-level denies.
- Trimmed the `RBig` rustdoc to a concise summary with a pointer to the user guide (and fixed an
  "an rational" → "a rational" typo).

## 0.4.4

### Fix

- Fix `RBig::to_f32` and `RBig::to_f64` to avoid double rounding when converting rationals to native floats.

## 0.4.3

### Add

- Implement `Binary`, `Octal`, `LowerHex`, and `UpperHex` formatting for `RBig` and `Relaxed`.
- Add `RBig::in_radix` and `Relaxed::in_radix` methods for formatting in arbitrary radices (2-36).
- Add `RBig::in_expanded` and `Relaxed::in_expanded` methods for printing the positional expansion of a rational number, with support for precision control, repetend display (`#` flag), and scientific notation (`e`/`E`).
- Optional `rand_v09` (rand 0.9, MSRV 1.63) and `rand_v010` (rand 0.10, MSRV 1.85) features mirroring `rand_v08`. The default `rand` feature still maps to `rand_v08`.
- The random-rational distributions (`Uniform01`, `UniformRBig`) and their sampling now live once in the version-agnostic `dashu_rational::rand` module. The per-version modules are now private trait bindings.

## 0.4.2

- Implement `Div<RBig>` and `Div<Relaxed>` for `UBig`/`IBig`.
- Bugfix of division between big rational and big integers.
- Bump MSRV from 1.61 to 1.68.

## 0.4.1

- Implement `AbsOrd` between `RBig`/`Relaxed` and `UBig`/`IBig`/`FBig`.
- Implement `NumOrd` between `RBig`/`Relaxed` and primitive integers / floats.
- Add `RBig::as_relaxed` to use an `RBig` as an `Relaxed` instance.
- Method `RBig::to_float` now will enforce the precision of the output even for zero ([#45](https://github.com/cmpute/dashu/issues/45)).

## 0.4.0

### Add

- Add `is_int` to `RBig`
- Implement `num-order::NumOrd` between `RBig`/`Relaxed` and `UBig`/`IBig`/`FBig`.
- Implement `num-order::NumHash` for `RBig` and `Relaxed`
- Implement `simpliest_from_float` for `RBig`.

### Change

- Now feature `num-traits` and `rand` are not enabled by default, feature `num-order` is enabled instead.
- Fix the bug in `is_one` of `RBig` and `Relaxed`.
- `RBig::square` and `Relaxed::square` are renamed to `sqr`

### Remove

- `PartialOrd` is no longer implemented between `RBig` and `Relaxed`. Please use `num-order::NumOrd` instead.

## 0.3.2

Fix the Bug in multiplication between `RBig` and `IBig`.

## 0.3.1

- Implement `Sum` and `Product` traits for `RBig` and `Relaxed`.
- Implement `Rem` trait for `RBig` and `Relaxed`.
- Implement `dashu_base::{Abs, Inverse, DivEuclid, RemEuclid, DivRemEuclid, EstimatedLog2}` traits for `RBig` and `Relaxed`.
- Implement `rand::distributions::uniform::SampleUniform` for `RBig`.
- Implement `serde::{Serialize, Deserialize}` for `RBig` and `Relaxed`
- Implement `num_traits::{Zero, One, Num, Signed, FromPrimitive, ToPrimitive, Pow, Euclid}` for `RBig` and `Relaxed`
- Add `cubic()`, `pow()` for `RBig` and `Relaxed`.
- Add `round()` for `RBig` and `Relaxed`.
- Add support of random rational numbers generation through `Uniform01` and `UniformRBig`.
- Add `rand_v08` and `num-traits_v02` feature flags to prevent breaking changes due to dependency updates in future 
- Fix the bug in number comparison.
- Re-export operation traits through the `ops` module.

## 0.3.0 (Initial release)

- Support basic arithmetic operations and numeric conversion.
- Support Diophatine approximations.
