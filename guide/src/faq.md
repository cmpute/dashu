## Why is the library called `dashu`?

`dashu` is the pinyin romanization of 大数 ("dà shù"), Chinese for *big number*.

<p align="center">
  <img src="./assets/dashu-logo.png" alt="The dashu logo: a stylized banyan tree" width="200">
</p>

The logo is a stylized **banyan tree** 🌳 — an archetypal *big tree* (大树, also "dà shù"). It's a
bilingual pun: 大树 (*big tree*) and 大数 (*big number*, the library's namesake) are homophones in
Mandarin, so a grand tree stands in visually for the "big number" behind the name. The downward
strokes are the banyan's signature [aerial roots](https://en.wikipedia.org/wiki/Aerial_root).

## Why to use `dashu`?

`dashu` aims to be a Rust-native, ergonomic alternative to GNU GMP + MPFR + MPC: arbitrary-precision integers, floats, rationals, and complex numbers, all in pure Rust with full `no_std` support and arbitrary-base floats.

Compared with other Rust crates:

| Crate | Pure Rust | Full `no_std` | Int | Float | Ratio | Complex |
|-------|-----------|---------------|-----|-------|-------|---------|
| **dashu** | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| `num-bigint` | ✓ | ✗ | ✓ | ✗ | ✗ | ✗ |
| `ibig` | ✓ | ✓ | ✓ | ✗ | ✗ | ✗ |
| `rug` | ✗ (C/GMP) | ✗ | ✓ | ✓ | ✓ | ✓ |

`malachite` also offers pure-Rust integers and rationals with a performance focus, but is `std`-oriented and does not cover arbitrary-precision floats or complex numbers. Unlike `rug`, `dashu` has no C dependency — it builds and runs anywhere Rust does, including `no_std` targets.

## Known limitations

- **No NaN.** Invalid operations panic at the convenience layer and return `Err(FpError)` at the context layer. Infinities are terminal values, not operands — see [Standards Compliance](./compliance.md).
- **Correctly-rounded transcendentals.** The real transcendentals — `exp`, `exp_m1`, `ln`, `ln_1p`, the trigonometric and hyperbolic families, `hypot`, `powi`, and `powf` — are guaranteed-correctly rounded via a Ziv retry loop. `dashu-cmplx`'s complex transcendentals (`exp`, `log`, `powf`, `powi`, `sin`/`cos`/`tan`/`sin_cos`, `asin`/`acos`/`atan`, `sqrt`) are correctly rounded via their own Ziv loop that certifies both parts; `tan` uses the cancellation-free double-angle form (accurate for all finite `|Im z|`), and `asin`/`acos` use the factored $1-z^2=(1-z)(1+z)$ (accurate right up to $z = \pm 1$).
- **Complex surface.** `CBig` ships field arithmetic, `fma`, and the full elementary and hyperbolic transcendental families (the hyperbolics reuse the circular ones through the exact rotation identities, sharing their rounding certification).
- **No ball/interval arithmetic.** Unlike MPC's experimental `mpcb_t` (complex balls), `dashu`
  does not provide interval or ball types. This is a deliberate scope choice: ball arithmetic is
  still experimental upstream, and if/when it stabilizes it is better provided by a **separate
  crate** layered on `dashu-float`/`dashu-cmplx` than coupled to the core types.
## MSRV and feature policy

The current MSRV is **1.68**. This is the MSRV of the **default build** (no optional features
enabled); an optional feature may require a newer Rust version. For example, `rkyv_v08` needs Rust
≥ 1.81 (rkyv 0.8's MSRV), so it is excluded from the 1.68 MSRV CI build and only available on newer
toolchains. The `simd` feature of `dashu-int` goes further: it needs Rust ≥ 1.89 (stabilized AVX-512
intrinsics and its `wide` dependency) and 64-bit words. Like all of the crate's SIMD backends,
`simd` never probes the CPU at runtime: which engine — and which ISA variant — runs is fixed at
build time from the enabled target features (x86 `fma` or aarch64 NEON for the FMA engine,
`avx512ifma` + `avx512f` or `avxifma` + `avx2` on x86-64 for the IFMA engines). Baseline builds
keep every SIMD engine inert and the integer algorithms handle every product; builds compiled
with the features enabled require a matching CPU at runtime. On other targets `simd` compiles
to nothing. Third-party integrations follow a versioned-feature convention: stable dependencies use
`xxx_vYY` (e.g. `rand_v08`) with an unversioned `xxx` alias pinned to one version, while unstable
dependencies alias `xxx` to the newest. See [Cargo Features](./index.md#cargo-features) for the full
explanation.
