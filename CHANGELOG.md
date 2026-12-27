# Changelog

This changelog aggregates the releases of every dashu crate — `dashu`, `dashu-base`,
`dashu-int`, `dashu-float`, `dashu-ratio`, `dashu-cmplx`, `dashu-macros`, and the
`dashu-python` binding. Each entry is tagged with the crate and minor version it belongs
to; see the per-crate `CHANGELOG.md` in each subdirectory (`base/`, `integer/`, …) for
full detail.

## 0.6.5 — dashu-int / dashu (dashu-base 0.6.3 / dashu-float 0.6.4 / dashu-ratio 0.6.3 / dashu-cmplx 0.6.3 / dashu-macros 0.6.2)

### Add
- **dashu-base**: `NthRoot` (math) and `NthRootRem` (ring) traits for the primitive unsigned
  integers, the `PartialEuclid` trait — the Euclidean algorithm with an early stop at a
  remainder bound, the remainder oracle for Cornacchia's method — and `utils::nth_root_approx`,
  a `no_std` fixed-width binary-float nth-root estimator with relative error below 0.8%.
- **dashu-int**: `NthRoot`/`NthRootRem` for `UBig`/`IBig` (the inherent `UBig::nth_root`/
  `IBig::nth_root` are deprecated in favour of the trait), `UBig::nth_root_with_exact` — the
  floor root together with its exactness flag, without an extra power —, `PartialEuclid`
  implementations backed by the Lehmer gcd machinery with a certified first-crossing pair, and
  `ConstDivisor::sqrt_plan`/`MontgomeryRepr::sqrt_plan` — the modulus-only precomputation for
  many modular square roots under one prime, which drops the per-element cost to a single power
  (0.95 → 0.32 ms at 1024-bit Montgomery rings).

### Change
- **dashu-int**: performance — the SS FFT halves its residue-width alignment with a √2 twist
  (`K | 2N` instead of `K | N`; 1.01–1.22x over the old planner's picks at 8k–545k words);
  nth-root precision lifting runs as a single doubling loop seeded by `nth_root_approx`
  (2.15M-bit order-70 root 41 → 27 ms) with size- and order-aware small-factor decomposition;
  the multi-prime FMA-NTT pipelines take squares as well as products — calibrated squares now
  cost 0.74–0.81x the product of the same size — and the eight-prime squaring path exports its
  CRT-scaled residues correctly, fixing wrong answers that waited behind a multiplication-only
  gate since the pipeline landed (#199); the fused REDC processes four quotient words per pass
  (reductions 1.2x faster, Fermat-shaped modular exponentiation 9–12% faster) and re-tunes its
  route boundary; multiply-accumulate sweeps and the basecase square run in x86-64 BMI2/ADX
  inline assembly on capable CPUs (runtime-probed, portable fallback), 1.2–2.2x faster sweeps
  and 1.2–1.7x faster basecase squaring (#201).
- **dashu-float**: a result no longer gets unlimited precision because of its value — an exact
  zero or one from a transcendental carries the operand's precision like any other result
  (previously the next transcendental on it panicked), rounding/fract/base-conversion results
  derive a precision of at least one digit, and only an unlimited-precision operand yields an
  unlimited-precision result; `Context::nth_root` decides rounding without extra midpoint
  powers (up to ~1.9x faster). The optional PostgreSQL client moved behind a test-only
  `postgres-tests` feature and is no longer compiled into default test builds.
- **dashu-ratio**: with the alternate flag, `in_expanded` without a precision prints the exact
  expansion (finite in full, repeating with the repetend in parentheses); the `+`/`0` flags,
  width, fill and alignment apply to the number as a whole (`{:+}` of 1/2 is `+1/2`, it was
  `+1/+2`); `RBig::simplest_from_float` locates the rounding interval by probing instead of
  taking it from `ErrorBounds`.
- **dashu-macros**: (breaking) `static_fbig!`/`static_dbig!` give the number the precision of
  its digits, as documented (short literals previously got unlimited precision
  inconsistently), and zero float literals have the precision of their digits.
- **dashu-cmplx**: no user-facing changes (test-suite reorganization only).

### Fix
- **dashu-float**: `from_parts_const` honors `min_precision` for zero significands and infers
  the same precision as `from_parts`; `try_from(0.0)` from `f32`/`f64` gives precision 1;
  `with_base` (and so `to_decimal`/`to_binary`) derives a precision of at least one digit;
  `Repr::new_const` saturates the exponent instead of overflowing.
- **dashu-ratio**: parsing rejects zero denominators, misplaced signs and degenerate repetends,
  and no longer runs out of memory on a huge-exponent zero literal; `in_expanded` rounds
  correctly in odd radices and formats the zero exponent marker, flag padding and budget-exact
  repetends correctly; `f32::try_from`/`f64::try_from` no longer panic from 2^31/2^63 and
  `to_f32_fast`/`to_f64_fast` stay within one ulp of the correctly rounded result; integer
  conversions of a non-lowest-terms integer succeed; `inv` of zero panics like every division
  by zero; `Zeroize` keeps the valid zero `0/1`; `is_simpler_than` applies its criteria in
  order.
- **dashu-macros**: `cbig!` converts decimal/octal coefficients exactly and accepts a signed
  exponent in the imaginary coefficient; float literals keep the sign of a negative zero;
  `rbig!` accepts `base N` without a denominator and rejects malformed separators and repeated
  signs; `ibig!`/`ubig!` reject repeated signs and base markers.

## 0.6.4 — dashu-int only

### Add
- **dashu-int**: experimental `fma-ntt` feature — a SIMD multiplication/squaring backend for
  64-bit words running NTTs over Proth primes with the modular arithmetic done exactly on
  `f64` FMA lanes (two/three/four/eight-prime pipelines, two-prime squarings, chunked heavily
  unbalanced products, planned by a cost model). Requires Rust ≥ 1.90 (`wide` pinned to
  exactly 1.8.0) and a target with genuinely fused `f64::mul_add` (x86 `fma`, aarch64 NEON);
  a no-op elsewhere. 17–40% faster than the tiers it replaces in its measured bands (up to 4×
  on AVX2 shapes past the two-prime capacity).
- **dashu-int**: Schönhage–Strassen FFT multiplication — exact products through a
  multiplication-free negacyclic convolution over `Z/(2^N+1)`; the transform tier's engine
  wherever the FMA-NTT is not built (smaller operand ≥ 2500 words; balanced shapes in one
  transform, ≥ 3× unbalanced ones chunked against the short operand's prepared spectrum).
  1.6–2.4× faster than the modular transform it replaces, 1.9–2.1× than chunked Toom-4.
- **dashu-int**: `ConstDivisor::new_with_reciprocal` (#147) — divisors of ≥ 760 words store a
  truncated reciprocal, so `%`/`div_rem`/`reduce` of longer dividends run through fixed chains
  of multiplications (up to 2.1× faster); `MontgomeryRepr::new_with_spectra` — precomputed
  REDC spectra, ~1.3× faster ring reductions in the transform band; `MontgomeryRepr::lucas_uv`
  — Lucas sequence `(U_k, V_k, Q^k)` in Montgomery form, 1.9–3.0× faster than the value-API
  ladder; `high::mul_low`/`high::sqr_low` — exact low windows of `a·b`/`a²` with an
  above-window flag; `num_modular::ModularSymbols` for `IBig`.

### Change
- **dashu-int**: non-power-of-two radix formatting divides each power of the radix through a
  truncated reciprocal prepared once per conversion — decimal conversion of `fib(10^8)`
  (20.9M digits) 11.1 → 6.4 s (2.98 s with `fma-ntt`); large Montgomery rings reduce with a
  mul_low-based REDC above 640 words (up to ~37× faster at 64k-word moduli); decimal
  `to_string` extracts two digits per division (1.07–1.33×); schoolbook sweep kernels unrolled
  8 words per iteration (10–12% faster per word); primitive-divisor `Rem`/`DivRem`/
  `DivRemAssign` dispatch straight to the word/double-word kernels (`&UBig % u64` at 1–4
  words 12.6–32.9 ns → 1.8–16.2 ns).

### Fix
- **dashu-int**: `UBig::checked_legendre` returns `None` for `n <= 1` and even composites
  `n >= 4` (it underflowed on `n = 0`), and the parity answers for `n = 2`.

### Remove
- **dashu-int**: the modular multi-prime NTT backend (the former `mul::ntt`) and its
  `DASHU_THRESHOLD_NTT_*` tuning knobs — superseded by the Schönhage–Strassen FFT.

## 0.6.3 — dashu-int / dashu-float / dashu (dashu-base / dashu-ratio 0.6.2)

### Add
- **dashu-int**: modular `sqrt()`/`is_zero()` on `Reduced`/`Montgomery` (`sqrt` is complete for
  a prime modulus; otherwise it returns a certified root or `None`); the `high` kernels —
  high-part products (`mul_high`/`sqr_high`) and short division (`div_high`) with certified
  error bounds, the basis of the new float fast paths; Toom-Cook-4 balanced multiplication and
  squaring, Toom-4x2 for 1.5:1–2.5:1 operand ratios, chunked NTT for ≥6:1 unbalanced products,
  and volume-based NTT packing-width selection with two-prime transforms on 64- and 32-bit
  targets.
- **dashu-float**: `Context::div_int(numerator, denominator)` — the correctly rounded quotient
  of an integer by a positive integer, without converting the operands to floats first.

### Change
- **dashu-int**: `nth_root` runs on the word kernels — never slower, up to 5× faster with about
  a quarter of the allocations on large numbers; large orders peel the factors 2/3/5/7 and
  search bit by bit.
- **dashu-float**: `mul`/`sqr`/`cubic`/`div`/`inv` decide the rounding from a certified high
  window of the exact result, falling back to the exact path whenever the bound cannot certify
  it (results, rounding flags and exactness indicators unchanged; roughly half the work at
  medium and large precisions); the exact division path bounds the dividend before dividing
  (up to 35× faster for a far narrower divisor); short powers of ten multiply in one step.
- **dashu-ratio**: `to_float` delegates to the float crate's division kernel (results
  unchanged).

### Fix
- **dashu-base**: the `f32`/`f64` encoder rounds once at the result's ulp (sticky bits,
  subnormals and results near the underflow boundary were misrounded); `abs` on primitive
  floats normalizes `-0.0` to `+0.0` and clears a NaN's sign; `abs_cmp` no longer panics for
  `iN::MIN`; `log2_est` no longer overflows near `u128::MAX`.
- **dashu-int**: num-integer edge cases (`gcd`/`extended_gcd` at zero, mixed-sign `lcm`,
  opposite-sign `div_floor` with a zero quotient, #126); `IBig::cbrt` of negative numbers;
  `trailing_ones` past two words; NTT residue accumulation with piecewise splitting beyond the
  supported transform size; modular scratch budgets and `gcd_ext` cofactors; `pow` wrapping
  past `usize` bits; `try_from(f32/f64)` truncation towards zero; `from_chunks` allocation
  sizing; string parsing (digit-less input, unsupported radix); the Toom-4x2 split-edge panic;
  split-range scratch-envelope bounds; tuning-threshold clamping.
- **dashu-float**: `log2_bounds` for exponents past 2^24 and of infinities; cross-base `NumOrd`
  no longer builds the powers of the bases; add/sub with exponent gaps beyond `isize::MAX`;
  `atan2_unit` lower diagonals; `div` overflow/underflow misjudgment near the exponent-range
  limits; short-division error-band rescaling; short-product scaling for non-word-divisible
  power-of-two bases; exponent saturation reports `FpError::Overflow`/`Underflow` instead of
  panicking or wrapping.
- **dashu-ratio**: `to_float` rounds once instead of twice (the double rounding could be off by
  one ulp) and is up to ~100× faster for wide numerators; zero ordering in `NumOrd`;
  `log2_bounds` outward rounding; `NumHash` of unreduced `Relaxed` values; `abs_sub`; huge
  exponents in `Pow` and expanded-form literals.

## 0.6.2 — dashu-int / dashu-float / dashu-cmplx / dashu / dashu-python

### Add
- **dashu-int**: `IBig::from_sign_words(sign, words)` — the sign-preserving inverse of
  `as_sign_words`, also adopted by the rkyv v0.7/v0.8 deserializers; `num_modular::Reducer<UBig>`
  for `MontgomeryRepr` (odd moduli via Montgomery multiplication) and `num_modular::ModularSymbols`
  (Jacobi/Legendre/Kronecker) for `UBig`, making `UBig` usable as the base integer of
  carried-modulus types in the `num-modular` ecosystem; `Pow<u32>` for `UBig`/`IBig`;
  `Clone` for `ConstDivisor`/`MontgomeryRepr`/`Montgomery` and `Debug` for `MontgomeryRepr`.

### Change
- **dashu-float**: **(behavior change, patch-level)** the remainder operator (`%` / `RemAssign` /
  `Context::rem`) now rounds the quotient with the rounding mode attached to the type instead of
  a fixed nearest-ties-away rule (issues #110, #111) — no API signature changes;
  `DBig`/`FBig<HalfAway>` results are unchanged, while the default `FBig<Zero>` returns the
  truncated dividend-signed remainder (fmod semantics), `FBig<HalfEven>` follows the IEEE 754
  `remainder` rule, and `Down`/`Up` round the quotient floor/ceil-style; `RemEuclid` is unchanged.
- **dashu-python**: `IBig.to_words`/`from_words` are renamed to `to_sign_words`/`from_sign_words`
  so the sign survives the roundtrip; the `dashu.pyi` stub now matches the runtime (`PySign`)
  and parses again (malformed `zeroize()` declaration repaired).
- **dashu-float** / **dashu-cmplx**: (internal) the shared `Mag` error-radius type is specialized
  (dedicated ×2 scaling, idiomatic constructors) and pruned to the live subset; bit-identical
  results on every path.

### Fix
- **dashu-int**: `num_integer::Integer::mod_floor` for `UBig` computed a bitwise AND instead of
  the remainder.
- **dashu-float**: `tanh` no longer stalls on large `|x|` (the Ziv working precision could climb
  toward `~2|x|/ln 2`); inputs past the saturation threshold short-circuit to the mode-aware
  `±1` endpoint.
- **dashu-cmplx**: `tan` (and `tanh` through `−i·tan(i·z)`) no longer stalls on a large
  `|Im z|`; the saturated component is pinned to the mode-aware `±1` endpoint.

## 0.6.1 — coordinated release

### Add
- **dashu-float**: the ×u and ×π trig families — `sin_unit`/`cos_unit`/`tan_unit`/
  `sin_cos_unit` and inverses of `2π·x/u` (`u = 360` gives degrees), the `u = 2` wrappers
  `sin_pi`/`cos_pi`/`tan_pi`/`sin_cos_pi`, and `sinh_pi`/`cosh_pi`/`sinh_cosh_pi`; on
  `Context`, `FBig` and `CachedFBig`.
- **dashu-cmplx**: the complex ×π circular family — `sin_pi`/`cos_pi`/`tan_pi`/`sin_cos_pi`,
  on `Context`, `CBig` and `CachedCBig`.
- **dashu-float** (`tuning`): `ziv_set_trace_hook` — the per-attempt Ziv radius trace is a
  settable `#[doc(hidden)]` hook instead of an unconditional `eprintln!` (the print cost
  ~3–4 µs per attempt and silently poisoned timing runs).

### Change
- **dashu-int**: fast paths for `Clone` and for equality/ordering of small operands —
  inline values move or compare as a word/double-word, heap values by length then words
  (cloning a small integer is ~4–5× faster; comparisons ~20–30%); 128-bit `ones()` now
  builds the canonical inline representation.
- **dashu-float**: **(rendering)** `-0` now prints as `-0` (all format paths) and parses back
  as negative zero, matching `f64`; `(-0) + (-0)` is `-0` and a mixed-sign zero sum is `+0`
  (or `-0` under roundTowardNegative), per IEEE 754 §6.3 — the same for summation (`Sum`).
- **dashu-float**: (internal) the Ziv error radius is now a value-space magnitude with
  precision-aware propagation through every transcendental; the operand error of the
  *input* is folded into the certified radius mechanically instead of per-function hand
  estimates; the ×u reduction's modular exponentiation delegates to `dashu-int`; digit
  bookkeeping in division no longer builds a base power.
- **dashu-cmplx**: **(breaking)** `powi(z, ±1)` now respects the context precision — it
  rounds like every other precision-taking op, and on an unlimited-precision input it
  panics like the rest of the family (previously returned the input and `Ok`).
- **dashu-cmplx**: transcendental error radii are now propagated mechanically through a
  complex ball over `dashu-float`'s `#[doc(hidden)]` radius substrate (crates released in
  lockstep), so exactly-representable results certify under the directed modes;
  `CBig`'s `Debug` renders its parts as raw `Repr`s (a base-2 part printed as decimal
  garbage before); a `-0` component renders with its sign and parses back.

### Fix
- **dashu-float**: directed rounding and exact flags of `sqrt`/`div`/`nth_root`/`with_base`
  (#99, #100); `asin` of an argument that merely rounds onto `±1`; `ln`/`log2`/`log10` of
  huge-exponent arguments (#103, previously unbounded memory); hyperbolic input-error
  folding at cancellation points (#102); IEEE 754 §6.3 zero-sign conformance for
  `x + (-0)`, zero sums and `Sum`; OOM on astronomically large exponent gaps; the radius
  type's exponent widened to `i128` so huge finite results no longer stall the Ziv loop;
  wrong `log₂ BASE` on 32-bit `Word` targets; MSRV and no-std build fixes.
- **dashu-float**: performance — `nth_root` 10–45% faster, division bookkeeping cheaper,
  and the radius-migration regressions eliminated (`ln` of exact powers of two, `exp`
  powering chains, the base-10 radius export).
- **dashu-cmplx**: `tan`/`tan_pi` near the real-axis poles no longer error or panic;
  exactly-zero result parts and the axis cases of `atan` certify under the directed modes;
  the zero candidate of `powi`'s diagonal lattice is strictly certified.

## 0.6.0-rc.3 — coordinated release

### Add
- **dashu-base**: `Approximation::value_with_exact()` — the value together with an `is_exact` flag
  (feeds dashu-float's exact-tracking Ball ops and `hypot`).
- **dashu-int**: rkyv 0.7 (`rkyv_v07`) and rkyv 0.8 (`rkyv_v08`) support — `UBig`/`IBig` archive
  as their native word vectors (zero-copy).
- **dashu-float**: `tuning` feature + `ziv_retries()`/`ziv_retries_reset()` — per-Ziv-loop retry
  counter for profiling how tight each transcendental's error radius is.
- **dashu-float**: rkyv 0.7/0.8 support for `Repr`/`Context`/`FBig`; `Repr::zero_with_sign` is
  now public.
- **dashu-ratio**: rkyv 0.7/0.8 support for `RBig`/`Relaxed`.
- **dashu-cmplx**: `serde` and `zeroize` support for `CBig`; rkyv 0.7/0.8 support; signed-zero
  preservation on exact-zero `sin_cos`/`sqr`/`log`.
- **dashu-python**: CI wheel/sdist build workflow (`.github/workflows/python-wheels.yml`).

### Change
- **dashu-int** / **dashu-float** / **dashu-ratio** / **dashu-cmplx**: unversioned `rand`/`rkyv`
  feature aliases now select rand 0.10 / rkyv 0.8 (pin `rand_v08`/`rkyv_v07` to keep the old).
- **dashu-float**: `log2`'s error radius now derived by Ball arithmetic instead of directed
  intervals (precision-aware propagation; public behavior unchanged, performance at parity).
- **dashu-float**: `exp`/`exp_m1`, the hyperbolic and trigonometric families, `powi`, and `hypot`
  migrated to the same Ball error-propagation engine.
- **dashu-ratio**: **(breaking)** `RBig::pow`/`Relaxed::pow` take `isize` (was `usize`); negative
  exponents reciprocate.
- **dashu-cmplx**: **(breaking)** complex infinity is now a terminal value — no arithmetic accepts
  an infinite operand anymore (rejects with `FpError::InfiniteInput`).
- **dashu-macros**: version-aligned to rc.3 (no functional changes; skipped rc.2).

### Fix
- **dashu-float**: `powf`/`powi` wrongly rounded for large `|y·ln x|` (input-error inflation
  omitted the result-significand factor).
- **dashu-float**: `sqrt`-based radius under-bound in `asin`/`asinh`/`acosh`/`hypot`.
- **dashu-float**: `atanh(x)` for `x < 0` near the pole returned wrongly-rounded values.
- **dashu-float**: `powf` of a base `< 1` no longer hangs in the Ziv loop (`scale_int` →
  exact-tracking `scale_int_tracking`).
- **dashu-float**: `cargo test --no-default-features` compiles again (Ziv counter gated on `std`).
- **dashu-cmplx**: dangling intra-doc link in the `fma` docs.

## 0.6.0-rc.2 — dashu-float only

### Change
- Unified `f32`/`f64` range detection: `into_f32_internal`/`into_f64_internal` now return
  `FpResult`, so the range decision lives in one place.
- `Context::exp` of an astronomically large negative value now returns `Err(Underflow)`.
- Ziv driver takes fallible closures; hoisted overflow probes removed.

### Fix
- Directed overflow/underflow of `FBig` results now saturate to the **mode-aware** endpoint
  (`Context::unwrap_fp`), so `Up ≥ Down` holds on both ends.
- Directed overflow/underflow of `FBig → f32`/`f64` (range detection delegated to `encode`).
- `TryFrom<FBig> for f32`/`f64` error variant is now mode-independent.
- Directed `ln`/`log2` of `x ∈ [1, B)` and of `x` just above 1 (radius under-estimates).
- `exp`/`exp_m1` extreme-negative endpoint carried precision 0; `ulp()`/`ulp_lb()` panic on an
  extreme exponent (saturating arithmetic); `exp_m1` of large negative input short-circuits.
- `exp` overflow probe could disagree with the computation; `exp` range reduction for large `|x|`.
- `FBig → f32`/`f64` subnormal mis-round (convert at `width + 24` bits); underflow of a
  catastrophically tiny source short-circuits before conversion.
- `powi` memory exhaustion / hang on extreme exponents (margined guard + `exp(y·ln x)` fallback);
  panic at the exact exponent ceiling; `Repr::cmp` overflow near the exponent ceiling.

## 0.6.0-rc.1 — coordinated release

### Add
- **dashu-base**: `ParseError::InvalidSyntax` variant for structurally malformed input (breaking
  for exhaustive `ParseError` matches).
- **dashu-float**: exact `Add`/`Sub`/`Mul` operators for `Repr` (lossless intermediates).
- **dashu-float**: guaranteed-correct rounding for `exp`/`exp_m1`/`ln`/`ln_1p`, the trig family,
  and the hyperbolic family via a Ziv retry loop.
- **dashu-float**: `hypot`, `powf`, and `powi` now correctly rounded via Ziv (with exactness
  tracking for `hypot`); `Repr::is_int` is now `const`.
- **dashu-cmplx**: correct rounding for the complex transcendentals (`exp`, `ln`, `powf`, `powi`,
  trig family, `abs`, `arg`, `sqrt`) via a complex Ziv driver.

### Change
- **dashu-float**: **(breaking, bound)** Ziv-backed transcendentals now require `R: ErrorBounds`
  instead of `R: Round`.
- **dashu-float**: `FBig::log2` now correctly rounded via Ziv (was near-correct).
- **dashu-cmplx**: **(breaking, bound)** complex transcendentals now require `R: ErrorBounds`;
  `powi` correctly rounded via its own Ziv loop.
- **dashu-cmplx**: `FromStr` returns `ParseError::InvalidSyntax` for malformed input.
- **dashu-ratio**: `from_str_radix`/`from_str_with_radix_prefix` reject multiple `/` separators
  with `ParseError::InvalidSyntax`.
- **dashu-macros**: literal macros surface the new `ParseError::InvalidSyntax` with a dedicated
  panic message.

### Fix
- **dashu-int**: NTT squaring/multiplication of an all-zero operand no longer panics (the crash
  behind dashu-float's `hypot(3,4)` under directed rounding).
- **dashu-float**: directed-rounding hang on exactly-representable results (`acos(±1)`, `asin(0)`,
  exact `hypot`); `tan` pole check removed (~2× cost); `no_std` build of the Ziv retry counter.
- **dashu-cmplx**: `Sum` for `CBig` now correctly rounded; unlimited-precision arithmetic correct;
  `no_std` build of the Ziv retry counter.

## 0.5.x

*crates: dashu-base, dashu-int, dashu-float, dashu-ratio, dashu-cmplx, dashu-macros, dashu-python*

- **dashu-float** (0.5.2): Add `FBig::e` (Euler's constant, exact binary splitting), `FBig::fma`
  (fused multiply–add, one rounding), `FBig::ulp_lb`, `Context::addsub_vv/vr/rv/rr` kernels;
  `x ± 0` now rounds to the context precision; `mul`/`sqr`/`cubic` strictly correctly rounded.
- **dashu-base** (0.5.1): Fix `BitTest::bit` at the sign-bit position; `FloatEncoding::encode` no
  longer returns `NaN` for huge exponents.
- **dashu-int** (0.5.1): Fix `to_f64` exactness at `DoubleWord::MAX`; GCD of large similarly-sized
  integers no longer aborts.
- **dashu-float** (0.5.1): Add `Repr::new_const`, correctly-rounded `FBig::log2`; fix spurious
  `powi` overflow for base ≈ 1; single-rounding `to_f64`/`to_f32`.
- **dashu-ratio** (0.5.1): Add `from_str_expanded`/`from_str_decimal` (repeating notation),
  `num_traits::Pow<isize>`; fix GCD memory abort, `UBig::try_from(RBig)` denominator check.
- **dashu-cmplx** (0.5.1): Add `CBig::from_parts_const` (const `cbig!`).
- **dashu-macros** (0.5.1): `cbig!` in `const` position for `DoubleWord`-fitting coefficients.
- **dashu-base** (0.5.0): Remove `AbsEq` (use `AbsOrd`); full docs + `#![deny(missing_docs)]`.
- **dashu-int** (0.5.0): Add `to_digits`/`from_digits`; breaking serde format → two's-complement
  LE bytes, `in_radix` radix → `u8`; fix `nth_root(0)`; full docs.
- **dashu-float** (0.5.0): IEEE-754 signed zero; `FpError`/`FpResult` error model;
  `ConstCache`/`CachedFBig`; hyperbolic functions; `hypot`; `sinh_cosh`; breaking `is_zero` →
  `is_pos_zero`, correctly-rounded `Sum`, serde precision padding, `Context` returns `FpResult`;
  remove public `from_str_native`.
- **dashu-ratio** (0.5.0): breaking `From<RBig/Repr> for FBig` → `TryFrom` (exactness in the
  target base); `in_radix` radix → `u8`; fix `UBig::try_from(RBig)`.
- **dashu-cmplx** (0.5.0): **initial release** — two-layer `Context`/`CBig` API, field arithmetic,
  `powi`/`powf`, transcendentals, `CachedCBig`, `cbig!`/`static_cbig!`, rand, `num-complex` interop.
- **dashu-macros** (0.5.0): `cbig!`/`static_cbig!`; `#![deny(missing_docs)]`.
- **dashu-python** (0.5.0): **initial release of dashu-rs on PyPI** — six types, panic-free
  transcendentals, module `math` API, optional serde/rand/rkyv/zeroize.

## 0.4.x

*crates: dashu-base, dashu-int, dashu-float, dashu-ratio, dashu-macros*

- **dashu-float** (0.4.5): Add `quantize`, `cbrt`/`nth_root`, trig functions + π (Chudnovsky,
  binary splitting), `FpResult`, `rand_v09`/`rand_v010`; fix `to_f32`/`to_f64` rounding,
  add/sub rounding bugs.
- **dashu-float** (0.4.4): Bump MSRV to 1.68.
- **dashu-ratio** (0.4.4): Fix `to_f32`/`to_f64` double rounding.
- **dashu-base** (0.4.3): Add `Sign::as_sign_str`; fast integer `sqrt` via native `f64::sqrt`.
- **dashu-int** (0.4.3): Add NTT multiplication, asymmetric NTT, `monty` module, specialized
  squaring, const `from_u64`/`from_i64`, `rand_v09`/`rand_v010`, version-agnostic rand module;
  double-word mul kernels, runtime threshold tuning (`DASHU_THRESHOLD_*`); assorted fixes.
- **dashu-float** (0.4.3): Deprecate `from_str_native`; `TryFrom` for primitive ints/floats;
  formatting trait impls.
- **dashu-ratio** (0.4.3): Add `Binary`/`Octal`/`LowerHex`/`UpperHex`, `in_radix`/`in_expanded`,
  `rand_v09`/`rand_v010`, version-agnostic rand module.
- **dashu-base** (0.4.2): `log2_bounds` strictly enclosing; MSRV bump.
- **dashu-int** (0.4.2): Add `ones`/`as_ubig`/`from_chunks`/`to_chunks`, `TryFrom<f32/f64>`,
  `IBig` byte conversions, mixed bit ops; fixes; MSRV bump.
- **dashu-float** (0.4.2): `Repr::from_static_words`; `FBig::from_repr_const`; `NumOrd`/`AbsOrd`
  with ints; `Debug` no longer shows the rounding mode.
- **dashu-ratio** (0.4.2): `Div<RBig>`/`Div<Relaxed>` for `UBig`/`IBig`; division bug fix;
  MSRV bump.
- **dashu-macros** (0.4.2): Replace `paste` with `pastey`; MSRV bump.
- **dashu-base** (0.4.1): Deprecate `AbsEq`; re-implement `next_up`/`next_down`.
- **dashu-int** (0.4.1): `AbsEq`/`AbsOrd`; `from_static_words` (static macros); `is_multiple_of`;
  const `trailing_zeros`/`trailing_ones`; `trailing_ones` fix.
- **dashu-float** (0.4.1): Fix `ln`/`exp` series termination; `powf` no longer panics on base 0.
- **dashu-ratio** (0.4.1): `AbsOrd`/`NumOrd` with ints/floats; `as_relaxed`; `to_float` enforces
  precision on zero.
- **dashu-macros** (0.4.1): `static_ubig!`/`static_ibig!`/`static_fbig!`/`static_rbig!`.
- **dashu-base** (0.4.0): `is_positive`/`is_negative`; trait moves (`SquareRoot`/`CubicRoot` →
  `math`, `AbsCmp` → `AbsOrd`, `square` → `sqr`).
- **dashu-int** (0.4.0): `ConstDivisor`; `as_ibig`; `NumOrd`; serde format → LE byte sequence;
  `IntoRing` refactor; `Modulo` → `Reduced`; remove `PartialOrd`/`PartialEq` between
  `UBig`/`IBig`.
- **dashu-float** (0.4.0): `NumOrd`/`NumHash`; `ErrorBounds`; feature defaults (`num-order` on);
  `Repr::BASE` → `UBig`; `sqrt` via the `SquareRoot` trait.
- **dashu-ratio** (0.4.0): `is_int`; `NumOrd`/`NumHash`; `simplest_from_float`; feature defaults;
  remove `PartialOrd` between `RBig`/`Relaxed`.
- **dashu-macros** (0.4.0): Remove the `embedded` feature.

## 0.3.x

*crates: dashu-base, dashu-int, dashu-float, dashu-ratio, dashu-macros*

- **dashu-float** (0.3.2): Default precision from the actual digits of integer conversions.
- **dashu-ratio** (0.3.2): Multiplication bug fix.
- **dashu-base** (0.3.1): `Inverse` trait; `AbsCmp`/`AbsEq` for primitives.
- **dashu-int** (0.3.1): `UniformBits`; `count_ones`/`count_zeros`; `cubic`; `rand_v08`/
  `num-traits_v02` feature flags.
- **dashu-float** (0.3.1): `num_traits`/rand/serde/diesel/postgres impls; `Uniform01`/
  `UniformFBig`; `to_f32`/`to_f64`; `round`; `rand_v08`/`num-traits_v02`.
- **dashu-ratio** (0.3.1): `Sum`/`Product`/`Rem`/`num_traits`/rand/serde impls; `cubic`/`pow`/
  `round`; `rand_v08`/`num-traits_v02`.
- **dashu-macros** (0.3.1): Fix `ibig`/`rbig` macros using incorrect crate names.
- **dashu-base** (0.3.0): `AbsCmp`/`AbsEq`/`FloatEncoding`/`Signed`/`SquareRoot`/`CubicRoot`/
  `EstimatedLog2`; error types moved from int; `BitTest` rework.
- **dashu-int** (0.3.0): `gcd`/`gcd_ext`/`div_rem` between `UBig`/`IBig`; `BitTest` for `IBig`;
  `TryFrom<f32/f64>`; trait-only exposure; `to_le_bytes` → `Box<[u8]>`.
- **dashu-float** (0.3.0): Subnormal `f32`/`f64` conversion; `split_at_point`.
- **dashu-ratio** (0.3.0): **initial release** — basic arithmetic, numeric conversion,
  Diophantine approximations.
- **dashu-macros** (0.3.0): Const context limited to `u32`-fitting literals; `embedded` feature.

## 0.2.x

*crates: dashu-base, dashu-int, dashu-float, dashu-macros*

- **dashu-base** (0.2.1): `RootRem`/`Root` for unsigned primitives.
- **dashu-int** (0.2.1): `sqrt`/`sqrt_rem`/`nth_root`; `Sum`/`Product`; `num_traits`/
  `num_integer`/`num_order`/`zeroize` impls; serde `is_human_readable`.
- **dashu-float** (0.2.1): `Sum`/`Product`; `powf`; `sqrt`.
- **dashu-base** (0.2.0): `Approximation`, `Sign`, `EstimatedLog2`.
- **dashu-int** (0.2.0): Expose `Sign`/`DoubleWord`/`as_words`; const constructors;
  `split_bits`/`clear_high_bits`; `ilog`/`log2_bounds`; macros moved to a separate `dashu-macro`
  crate; `ZERO`/`ONE`/`NEG_ONE`; `pow` speed-up.
- **dashu-float** (0.2.0): **initial release** — basic arithmetic (`add`/`sub`/`mul`/`div`/
  `exp`/`ln`) and base conversion.
- **dashu-macros** (0.2.0): **initial release** — integer and float literal macros.

## 0.1.x

*crates: dashu-base, dashu-int*

- **dashu-base** (0.1.1): GCD algorithm bug fix.
- **dashu-int** (0.1.1): Modular inverse; `gcd`/`extended_gcd`.
- **dashu-base** (0.1.0): **initial release** — common trait definitions.
- **dashu-int** (0.1.0): **initial release** — ported from `ibig @ 0.3.5` with modifications
  (see `integer/NOTICE.md`).
