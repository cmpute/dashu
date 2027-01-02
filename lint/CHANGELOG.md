# Changelog

## Unreleased

### Add
- Add a house-lint job to the Lints CI workflow that rejects warnings across all workspace
  features and targets (excluding dashu-python). Run both lint jobs on PR opening,
  reopening, and commit updates, plus manual dispatch; remove push triggers.
- Add `manual_sign_from_bool`, `manual_sign_arithmetic`, `manual_is_multiple_of`,
  `manual_bit_test`, `manual_div_rem`, `manual_div_exact`, `redundant_abs`, and
  `prefer_sqr_cubic`.
- Add opt-in `unfused_mul_add` advice, explicitly documenting its changed rounding semantics.
- Add `redundant_big_conversion`: a computed primitive integer that is converted to a Dashu
  integer only to be the right operand of `+`, `-`, `*` or `/`. Literals, tests, and the
  operators whose result is the primitive are excluded.
- Add `redundant_signed_conversion`: a `UBig` that is converted to an `IBig` only to be an
  operand of an operator taking the `UBig` directly (the mixing `+`, `-`, `*`, `/` and bit
  operators, `%` with the `IBig` on the left, and the compound assignments of an `IBig`).
  Operators whose both operands are converted, comparisons, and tests are excluded.
- Add UI snapshots and negative cases for type matching, const contexts, side effects,
  shadowing, and independent arithmetic tests; run UI tests in CI.
- Initial `dashu-lints` crate (not a workspace member; builds against a pinned nightly, see
  `lint/README.md`) with the `if_sign_mul` lint: flags `if`/`else` expressions that select
  between a value and its negation based on a `dashu_base::Sign` (e.g.
  `if sign == Sign::Negative { -v } else { v }`, including the `Sign::Positive` and `!=` mirrors)
  and suggests `v * sign`.

### Change
- Rename the crate directory from `dashu-lints/` to `lint/` (package name unchanged); update
  the workspace Dylint library path, CI working directories, and documentation links.
- Pin Dylint 6.3.2 (CI install and `dylint_linting`/`dylint_testing` requirements) so the
  Dylint driver clones rust-clippy via its renamed default branch `main`; 6.1.0 still checked
  out `master` and failed to build since the branch was renamed.

### Fix
- Refresh `lint/Cargo.lock` for the released versions of the path dependencies (`dashu-base`
  0.6.2, `dashu-int` and `dashu-float` 0.6.3, `dashu-ratio` 0.6.2). The release bump left it
  stale, so the `Dylint` CI job (`cargo test --lib --locked`) failed on every pull request.
- Keep example UI tests and lint implementation checks in their own CI job, separately
  verifying that the library builds, loads, and emits the expected diagnostics.
- Fix CI toolchain installation by passing a separate `--component` for each component.
- Install Dylint 6.1.0 with the pinned nightly and its lockfile to avoid tool/dependency drift.
- Preserve clones in `if_sign_mul` suggestions, use right-hand sign multiplication for
  rational numbers, and skip types without a known multiplication implementation.
