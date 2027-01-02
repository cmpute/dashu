## Overview

dashu is a library set of arbitrary precision numbers implemented in pure Rust, aiming to be a Rust-native alternative to GNU GMP + MPFR.

**MSRV is a hard constraint for core crates only.** Core crates are the `dashu` meta-crate and its direct dependencies: `dashu-base`, `dashu-int`, `dashu-float`, `dashu-ratio`, `dashu-macros`, `dashu-cmplx`. The current MSRV is maintained in each crate's `Cargo.toml` and the top-level `README.md`. When modifying code in core crates, ensure it remains MSRV-compatible.

Secondary crates (`dashu-python`, `benchmark/`, `dashu-lints`, fuzz tests) are **not** bounded by the workspace MSRV policy. They may use newer Rust versions and dependency versions as needed. `dashu-lints` uses its own pinned nightly toolchain.

## Workspace structure

| Crate | Directory | Description |
|---|---|---|
| `dashu-base` | `base/` | Common trait definitions and utilities |
| `dashu-int` | `integer/` | Arbitrary precision integers (`UBig`, `IBig`) |
| `dashu-float` | `float/` | Arbitrary precision floats (`FBig`, `DBig`, `CachedFBig`) |
| `dashu-ratio` | `rational/` | Arbitrary precision rationals (`RBig`, `Relaxed`) |
| `dashu-macros` | `macros/` | Procedural macros for literal big numbers |
| `dashu-cmplx` | `complex/` | Arbitrary precision complex numbers (`CBig`) |
| `dashu-python` | `python/` | PyO3 Python bindings (not in default members) |
| *(benchmark)* | `benchmark/` | Profiling scratchpad, not a comprehensive benchmark suite |
| *(lints)* | `lint/` | Standalone Dylint house lints (crate `dashu-lints`), using a pinned nightly |

The `dashu` crate at the root is a meta-crate that re-exports all types from the sub-crates as nested modules (`dashu::base`, `dashu::integer`, etc.).

## Build & test

```sh
# Check (matches CI for stable)
cargo check --all-features --tests

# Test (for local testing, differ from CI)
cargo test --workspace --exclude dashu-python

# Lint (warnings are errors)
cargo clippy --all-features --all-targets --workspace --exclude dashu-python -- -D warnings

# Format check
cargo fmt --all -- --check

# House lints (nightly must match lint/rust-toolchain and its clippy_utils revision)
DYLINT_RUSTFLAGS="-D warnings" cargo +nightly-2026-04-16 dylint --all -- --workspace --exclude dashu-python --all-features --all-targets

# Lint UI tests (run in lint/ so its toolchain/config are selected)
cd lint && cargo test --lib --locked
```

Note: always `--exclude dashu-python` when running workspace-wide commands, since `dashu-python` is in early development.

## Code style

- Rust edition 2021
- `rustfmt.toml`: `fn_call_width = 80` (only config)
- Every crate supports `no_std` via `#![cfg_attr(not(feature = "std"), no_std)]` — avoid using `std` APIs in default code paths
- Doc comments use `# Examples` sections with runnable code — every public function on primitive number types must include a usage example
- Modules are organized by operation (add, div, mul, cmp, convert, etc.)
- Inline single-expression functions: a function whose body is one expression, that carries no attribute (`#[inline]`, `#[must_use]`, a lint allowance, …) and that has fewer than four call sites is written out at its call sites instead; when the expression needs a name to be clear, say it in a short comment at the call site. A name is worth the indirection only when it is used often enough.
- Third-party trait implementations go in a `third_party/` module per crate, feature-gated
- When borrowing an algorithm idea from GMP (or any other library), do **not** reference its function names in our docstrings or comments. Describe the algorithm in our own terms and use our own function names (e.g. write `add_mul_dword_same_len_in_place`, never `addmul_2` / `mpn_addmul_2`). External function names must not appear anywhere in the repo.
- Organize tests by validation scope and cost as described in [Test organization](#test-organization).
- When debugging or writing test assertions, use `{:?}` (or `{:#?}` for the verbose form with digit/bit counts) to inspect arbitrary precision values. The [`Debug`] format prints a compact head‥tail representation (most significant digits `..` least significant digits) instead of dumping the entire number, making it readable even for thousand-digit integers.

## Test organization

Tests are layered by validation scope and cost (issue #146):

- **Implementation-local unit tests** (`#[cfg(test)] mod tests` at the bottom of the source file): keep tests small and focused, using fixed, explicit inputs to verify private helpers, boundary conditions, carry/borrow behavior, and internal algorithm selection or fallback. The inline admission test is: *can the assertion be reproduced outside the module using only public API and numeric literals?* If yes, it belongs in `tests/`. Inline tests must not contain oracle sweeps, multi-precision sweeps, public-API tables, parse/format roundtrips, or random inputs (random input generation is reserved for testing the `rand` integration itself). Keep each inline test module under roughly 200 lines; a legitimately large private kernel tree needs submodules or trimming.
- **Each crate's `tests/` directory**: the routine per-PR correctness gate — complex algorithm validation, error-bound checks, exact or high-precision oracle comparisons, parameter sweeps, and public-API tests. Use fixed regression cases alongside bounded `proptest` strategies. These tests must stay fast and self-contained (no `rug`); external-service integration tests must be feature-gated and `#[ignore]`d by default, with a dedicated CI job (e.g. the float `postgres-tests` tests).
- **Root `fuzz/` crate**: reserve this workspace-excluded crate for independent-reference differentials (GMP/MPFR/MPC), expensive stress campaigns, and large randomized campaigns. It is the sole owner of bit-exact/ulp correctness claims against external references. Ordinary crate tests must not depend on the fuzz crate or its native reference dependencies; cheap self-contained consistency props belong in crate `tests/`.
- **Benches/examples**: CI benchmark files never host correctness tests; remove assertions from benchmark closures and validate in tests instead. Criterion benches cover stable public shapes; private-kernel tuning tools live behind the existing `tuning` feature (see below). The workspace-excluded `benchmark/` scratchpad is a manual profiling tool, not a CI correctness layer, and is outside this contract.

### Integration-test structure

- Organize files by operation or public behavior, such as `div.rs` and `convert.rs`. Split substantial property-test suites into `<operation>_prop.rs`; small suites can stay in the operation's existing test file. Cross-cutting minimums per numeric crate include `convert.rs`, `io.rs`, `cmp.rs`, `num_order.rs`, `serde.rs`, `rkyv.rs`, `random.rs`, and `num_traits.rs` where the feature exists.
- Put helpers shared by multiple integration-test files in **`tests/helpers.rs`**, imported with `mod helpers;`. Do not create a separate helpers directory or a `helper_macros.rs` file. Keep helpers used by only one test file local, and share only reusable construction, strategies, or assertions.
- Do not expose private implementation details solely for integration tests. Retain small implementation-local tests that directly verify fast-path selection and fallback: public-result comparisons alone can pass even when a fast path never engages.
- Keep fuzz-specific reference conversions, strategies, and run configuration in `fuzz/src/lib.rs`; do not make ordinary integration tests depend on them.
- Memory-contract tests are separate `<op>_alloc.rs` binaries with a custom `GlobalAlloc` counter/peak. Assert exact zero where guaranteed by design, or relative bounds (a constant multiple of result size / `Word::BITS` scaling); never exact non-zero allocation counts.
- **Test literal macros:** when defining fixed numeric constants in a crate's `tests/`, use the test-local literal macros from that crate's `tests/helpers.rs` instead of raw constructors: `ubig!` / `ibig!` in `integer`, `fbig!` / `dbig!` in `float`, `rbig!` in `rational`, and `cbig!` in `complex`. Tests specifically exercising string parsing/formatting or `FromStr` conversion may use strings or direct constructors so the conversion under test stays explicit. These helper macros are a deliberate subset of `dashu-macros`: they need not accept every form (`0x`/base prefixes, static variants, etc.), but any form they accept must use the same syntax as the corresponding `dashu-macros` macro so test cases also serve as macro usage examples. Inline `#[cfg(test)]` modules cannot include `tests/helpers.rs`; this rule applies to crate `tests/` where the helper macros are available.

### Property tests, oracles, and execution

- Construct valid inputs directly; bound cases, operand sizes, and shrinking. Explicitly cover required precisions and critical boundaries.
- Shared proptest configuration lives in `tests/helpers.rs` as `proptest_config(base_cases: u32)`. Every `proptest!` block declares a calibrated `BASE_CASES` and uses `helpers::proptest_config(BASE_CASES)` (the `#![proptest_config(...)]` attribute form, or the inline `proptest!(config, ...)` form in a single-test target that must own process-global environment, as in `integer/tests/ss_ntt.rs`); `DASHU_PROPTEST_SCALE` (default 1.0) scales all blocks together (`cases = max(1, round(BASE_CASES * scale))`). Calibrate block bases so default runs have comparable wall time and keep a coarse target; do not use hard-coded per-block case exceptions. Do **not** set proptest's `PROPTEST_CASES` in CI: proptest 1.7's macro contextualizes the supplied config and would overwrite the calibrated counts. `PROPTEST_CASES` remains a manual absolute override and takes precedence over the scale.
- Fix failures promptly; do not commit generated failure-regression files. Add important counterexamples as fixed tests alongside the fix, under `fuzz/` if they require external references.
- Higher-precision self-comparisons check consistency, not independent correctness. Prefer exact or certified references near rounding boundaries and delete copy-pasted `p+60`/`2p` self-oracle sweeps (correctness is owned by `fuzz/`); keep directed exact anchors. When a fixed regression needs a value beyond an exact construction, record the expected value as a fixed anchor instead of re-deriving it with a `p+60` self-comparison in the test. Keep one fixed regression per bug and retain exact constructions at critical rounding boundaries. Never weaken tolerances to hide failures.
- Run crate tests per PR and relevant fuzz suites for algorithm changes; reserve larger campaigns for release or periodic runs. Record failure seeds and configuration for reproduction.

### Feature-gated tuning harness

Private-kernel timing/crossover tools are not tests and do not live in `#[cfg(test)]`. Reuse the existing `integer` `tuning` feature (`tuning = ["std"]`, already forwarded by the root crate): co-locate each timing body as a descendant `#[cfg(feature = "tuning")]` child module of its host module so private kernels stay accessible without widening visibility, and expose one `#[doc(hidden)] pub mod tuning_bench` router (`entries()`, `validate(name)`, `run(name)`) invoked by `integer/benches/tuning.rs`. Default builds compile none of it; `--features tuning`/`--all-features` must compile it warning-free, and `cargo test` must not execute timing bodies. Do not add a new `tuning-bench` feature or widen existing kernel visibility; criterion benches must not duplicate dispatcher crossover measurements.

## Feature flags

Feature flags are defined in each crate's `Cargo.toml` — read them directly for the current list. The top-level `dashu` crate forwards features to sub-crates.

When adding a new feature that integrates a third-party crate, support each major version as a separate feature with a versioned suffix (e.g. `rand_v08` for rand 0.8.x, `num-traits_v02` for num-traits 0.2.x). Add an unversioned alias feature that points to the default/latest version. Update all relevant crate Cargo.tomls and the top-level `Cargo.toml`.

## Changelog

Each sub-crate has its own `CHANGELOG.md` (e.g. `integer/CHANGELOG.md`). **Every change must be documented** in the `## Unreleased` section of the affected crate's changelog as part of the same commit.

Format:

```markdown
## Unreleased

### Add
- Description of new feature

### Fix
- Description of bug fix

## 0.4.2
- Change descriptions (older entries use flat lists)
```

Keep the `## Unreleased` section updated as you go. 

## dashu-float internals

- Estimating the number of digits can be costly — prefer using `log2_bounds` and `repr.digits_ub`/`digits_lb` instead of computing exact digit counts.
- The number of digits in an `FBig` significand is at most the context precision (when limited). During internal calculations the bound can be violated more freely; use the methods on `Context` instead of the public API in that case.
- **An infinity is `Inexact` when it stands in for a finite result, and `Exact` when it is the result.** Overflow and underflow — the mathematical result is finite but outside the exponent range — return the saturated value as `Approximation::Inexact` (an `FpError::Overflow`/`Underflow` at the `Context` layer first). An infinity that is the mathematically exact result — `1/0`, `powi(0, -1)`, `ln(0)`, `atanh(1)`, a limit at an infinite operand — is returned `Exact`, in `dashu-float` as in `dashu-cmplx`. Converting an infinite value to `f32`/`f64` or another base is the exception: it returns `Inexact(∞, Rounding::NoOp)`. Infinities are terminal as operands: arithmetic on an infinite operand fails with `FpError::InfiniteInput` (panics at the `FBig` layer) instead of passing the infinity on.
- **`dashu-float` and `dashu-cmplx` are expected to be correctly rounded.** The enforcement lives in the `fuzz/` differentials, and its strength is per suite: the float directed fuzz tests (`fuzz/tests/float_transcendental.rs`, `fuzz/tests/float_trig_random.rs`) assert **bit-exact** agreement with MPFR for the directed modes (`Up`, `Down`, `Zero`) and nearest `HalfEven` for the operations they cover; the complex tests (`fuzz/tests/cmplx_transcendental.rs`) assert bit-exact per-component agreement with MPC for the families covered by directed checks, and keep a documented ulp tolerance (`CLOSE_K`) where a bit-exact oracle is unavailable (the ×π family has no MPC entry; MPC's `pow` is not guaranteed correctly rounded). Every nearest-mode test that is not directed shares the same tolerance — `fuzz::CLOSE_K` = 2 ulps for float transcendentals and per component for complex — so the two suites stay equally strict. When a fuzz run finds a discrepancy, **fix the implementation, not the fuzz test** — relaxing a tolerance to hide a failure is a regression.

## Testing precision for `FBig` and `CBig`

When modifying an `FBig` or `CBig` implementation (arithmetic, conversion, transcendentals, rounding, …), test it under **at least** these base-2 precision settings — each exercises a distinct code path / significand width, and bugs often surface at only one of them:

- **20 bits** — within the `f32` significand range (exercises the narrow-precision and f32-conversion paths).
- **50 bits** — within the `f64` significand range (exercises the f64-conversion paths).
- **100 bits** — significand fits in a `u128` (exercises the double-word / multi-word-but-small fast paths).
- **500 bits** — well into the arbitrary-precision `bigint` range (exercises the general multi-word kernels and large-significand edge cases).

Prefer an exact oracle when practical; otherwise use a higher-precision result (e.g. compute at `p + 60` under `HalfEven`, then re-round to `p` under the mode under test) as a temporary verification reference. Extra precision alone does not guarantee that the rounding decision is resolved: use exact constructions or certified bounds for midpoint and other ambiguous boundary cases, and record a committed regression case as a fixed expected value rather than a runtime `p + 60` self-comparison.

Keep oracle comparisons and multi-parameter sweeps in `tests/`, using fixed regression cases and bounded proptest strategies as appropriate (see [Test organization](#test-organization)). Explicitly cover all four precision settings above. When a fast path requires larger operands or precision, also test its engagement range and retain small implementation-local tests that directly verify selection and fallback.

## Cached wrappers (`CachedFBig`, `CachedCBig`)

**`CachedFBig` is a drop-in replacement for `FBig`, and `CachedCBig` for `CBig`.** Each cached wrapper must mirror the full public API and trait surface of its non-cached counterpart, delegating every impl to the inner value. **Whenever you add or change a trait impl on `FBig` or `CBig`, mirror it on `CachedFBig` / `CachedCBig` in the same change** — otherwise the `FastReal` / `FastDecimal` / `FastComplex` aliases regress: code that compiles with `FBig`/`CBig` must compile unchanged with `CachedFBig`/`CachedCBig`. The only intentional divergences are that the cached type's transcendental ops thread the shared `ConstCache`, it is `!Send + !Sync`, construction takes a cache handle, `CachedCBig::into_parts` returns `(CachedFBig, CachedFBig)` sharing the handle (not `CBig`'s `(FBig, FBig)`), and **third-party crate traits (serde, num-traits, num-order, rand, zeroize, postgres/diesel) are intentionally not mirrored** — reach them through `.as_fbig()` / `.as_cbig()`.

## dashu-int internals

When implementing algorithms that manipulate word arrays (`&[Word]`), prefer the existing `Buffer` type over `Vec<Word>`. `Buffer` provides in-place operations like `erase_front`, `push_zeros_front`, `truncate`, and works with `MemoryAllocation` for scratch space — all without `std` or extra allocations. If you find yourself reaching for `Vec<Word>`, consider whether `Buffer` or `MemoryAllocation` would be a better fit.

**Double-word is a first-class citizen** in this crate. The `DoubleWord` type (from `dashu-base`) and `_dword` operation suffix (e.g. `add_dword_in_place`, `split_dword`, `div_rem_dword`) are treated as peer primitives to single-word ones, not special cases. Whenever planning a new feature or algorithm, actively consider a double-word variant from the start — many operations have a meaningfully faster path when the operand fits in two words, and the crate is structured to expose those paths as first-class APIs.

**Algorithm thresholds** are named `THRESHOLD_<NAME>_DEFAULT` (e.g. `mul::THRESHOLD_SIMPLE_DEFAULT`, `div::THRESHOLD_SIMPLE_DEFAULT`, `THRESHOLD_DIV_EXACT_DEFAULT`) and are tunable at runtime via a matching `DASHU_THRESHOLD_<NAME>` environment variable, behind the `tuning` feature. Follow the pattern in `mul::threshold` / `div::threshold`: a `mod threshold` with an accessor that checks the env var (only under `#[cfg(feature = "tuning")]`) and falls back to the `THRESHOLD_<NAME>_DEFAULT` constant.

## Bilingual documentation

The README and the user guide each have a Simplified-Chinese mirror — **update both languages in the same change** so they never drift:

| English | Chinese mirror |
|---|---|
| `README.md` | `README-zh.md` |
| `guide/` (mdBook) | `guide-zh/` (mdBook, `language = "zh"`) |
| `python/USAGE.md` | `python/USAGE-zh.md` (included by both guides' `python.md`) |

- `guide-zh/src/assets` is a **symlink** to `guide/src/assets` — images are shared, don't duplicate them.
- The two READMEs cross-link each other; the two guides cross-link `https://zyxin.xyz/dashu/` ↔ `https://zyxin.xyz/dashu-zh/`.
- **mdBook anchor gotcha:** mdBook 0.5 (comrak) keeps CJK characters in auto-generated heading IDs, so translating or renaming a heading in `guide-zh/` changes its `#fragment`. Update every `[text](page.md#anchor)` cross-reference to the new slug — mdBook does **not** error on a dangling fragment, so a stale anchor breaks silently. Verify with `mdbook build guide` + `mdbook build guide-zh` (see `.github/workflows/guide.yml` for the pinned mdBook + mdbook-katex toolchain).

## Common pitfalls

- **`debug_assert!` and `debug_assert_eq!` compile their whole expression out in release builds** — never place a side-effecting call inside them, or the logic silently disappears from optimized builds (state changes skipped, results wrong, even hangs). Bind the result first, then assert: `let borrow = add::sub_same_len_in_place(...); debug_assert!(!borrow);`. The house macro **`debug_assert_zero!` (integer/src/helper_macros.rs) is the exception: it always evaluates its expression, including in release** — only the zero check is debug-only — so side-effecting calls are safe inside it (its usual use is asserting the carry/borrow returned by an in-place shift).
- **dashu-python is excluded** from workspace tests and clippy — always add `--exclude dashu-python`
- **diesel has two major versions** in the dependency tree — use `diesel@2` (not `diesel` or `diesel@2.x.y`) when pinning in CI
- **MSRV compatibility** — for core crates only: if you add a new dependency to a core crate, check whether it supports the current MSRV; if not, it may need to be stripped for MSRV builds. Secondary crates (dashu-python, benchmarks, fuzz tests) are exempt from this check.
- **Pointer-width portability in tests** — the suite runs with 16/32/64-bit words and on 32-bit pointers. Values in `isize`/`usize` positions (e.g. `Repr` exponents, sizes) must stay within the intersection of the target ranges: write `isize::MAX / 8`, not `1 << 40` — oversized arithmetic trips the `arithmetic_overflow` deny lint on 32-bit targets, or overflows at runtime. Larger magnitudes belong in explicitly wide-typed locals (`u64`/`i64`/`IBig`); a whole test that inherently needs a 64-bit word is gated with `#[cfg(target_pointer_width = "64")]` (see `integer/tests/convert.rs`).
- **Sub-crate versions can differ** in minor/patch (e.g. `dashu-int` 0.4.2, `dashu-float` 0.4.4) — keep them in sync when making cross-crate changes
