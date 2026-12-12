# The `postgres-types` / `diesel` optional features in `dashu-float`
# pull `postgres-types-0.2.13`, `diesel-2.3.9`, `digest-0.11.3`, etc.
# via `postgres-protocol`. The latest versions of those all bump
# their MSRV above ours (some require edition = "2024" -> Rust 1.85,
# `diesel-2.3.9` requires 1.86). They aren't core surface, so the
# MSRV check drops them. Stable still exercises them via `--all-features`.
#
# Also removes `criterion` and `postgres` dev-deps, whose transitive
# dependencies are incompatible with older Cargo's dependency resolver.
#
# `--fma-only` strips just the `fma-ntt` feature and its `wide` dependency
# (rust-version 1.89), for intermediate toolchain jobs (1.85) that are past
# the 1.68 dependency rot but still below the FMA engine's requirement.

import re
import shutil
import sys

fma_only = '--fma-only' in sys.argv

if not fma_only:
    # Strip criterion from dev-dependencies and postgres from float's dev-deps.
    for manifest in ['base/Cargo.toml', 'integer/Cargo.toml', 'rational/Cargo.toml']:
        text = open(manifest).read()
        text = re.sub(r'\n*criterion = \{.*\n', '\n', text)
        open(manifest, 'w').write(text)

    text = open('float/Cargo.toml').read()
    text = re.sub(r'\n*criterion = \{.*\n', '\n', text)
    text = re.sub(r'\n*postgres = \{.*\n', '\n', text)
    open('float/Cargo.toml', 'w').write(text)

    # Strip the postgres/diesel feature flags + optional deps from
    # float's manifest, and the `[[test]] name = "postgres"` entry.
    text = open('float/Cargo.toml').read()
    for pat in [
        r'^diesel = \["diesel_v2"\]\n',
        r'^postgres-types = \["postgres-types_v02"\]\n',
        r'^postgres-types_v02 = \["dep:postgres-types_v02".*\n',
        r'^diesel_v1 = \{ optional = true,.*\n',
        r'^diesel_v2 = \{ optional = true,.*\n',
        r'^_bytes = \{ optional = true,.*\n',
        r'^postgres-types_v02 = \{ optional = true,.*\n',
    ]:
        text = re.sub(pat, '', text, flags=re.MULTILINE)
    text = re.sub(
        r'\[\[test\]\]\nname = "postgres"\nrequired-features = .*\n',
        '', text)
    open('float/Cargo.toml', 'w').write(text)

    # Strip the `decimal-extras` meta feature.
    text = open('Cargo.toml').read()
    text = re.sub(
        r'\n# this feature enables.*\ndecimal-extras = .*\n',
        '', text)
    open('Cargo.toml', 'w').write(text)

    # Strip rand 0.9 / 0.10: rand 0.10 requires Rust 1.85, and its feature
    # table (getrandom as an optional dep with the `dep:` syntax) breaks the
    # resolver under the 1.68 build. The unversioned `rand` alias points at the
    # newest version (rand_v010), which is exactly the one being dropped — so
    # re-point it at rand_v08, the surviving 1.68-compatible version. rand_v09 /
    # rand_v010 are covered by the stable / 1.85 `--all-features` jobs.
    for manifest in ['Cargo.toml', 'integer/Cargo.toml', 'float/Cargo.toml', 'rational/Cargo.toml', 'complex/Cargo.toml']:
        text = open(manifest).read()
        text = re.sub(r'^rand_v09 = .*\n', '', text, flags=re.MULTILINE)
        text = re.sub(r'^rand_v010 = .*\n', '', text, flags=re.MULTILINE)
        text = re.sub(r'^rand = \["rand_v010"\]\n', 'rand = ["rand_v08"]\n', text, flags=re.MULTILINE)
        open(manifest, 'w').write(text)

    # Strip rkyv 0.8: it declares rust-version 1.81 (> our 1.68 MSRV), so even an
    # un-enabled optional dep (or its dev-dependency twin) fails the 1.68 resolver.
    # As with `rand`, re-point the unversioned `rkyv` alias at rkyv_v07 (the surviving
    # version); rkyv_v08 is covered by the stable / 1.85 `--all-features` jobs.
    for manifest in ['Cargo.toml', 'integer/Cargo.toml', 'float/Cargo.toml', 'rational/Cargo.toml', 'complex/Cargo.toml']:
        text = open(manifest).read()
        text = re.sub(r'^rkyv_v08 = .*\n', '', text, flags=re.MULTILINE)
        text = re.sub(r'^rkyv = \["rkyv_v08"\]\n', 'rkyv = ["rkyv_v07"]\n', text, flags=re.MULTILINE)
        open(manifest, 'w').write(text)

# Strip `wide` and the `fma-ntt` feature: wide 1.7.1 declares rust-version
# 1.89 and uses edition = "2024", so (like rand 0.10 / rkyv 0.8) even the
# un-enabled optional dep breaks the 1.68 resolver. The feature stays
# disabled by default, so no alias re-pointing is needed; the whole backend
# is cfg-gated on the feature and compiles out with it. The feature build is
# covered by the stable jobs.
for manifest in ['Cargo.toml', 'integer/Cargo.toml']:
    text = open(manifest).read()
    text = re.sub(r'^# SIMD-accelerated FMA-NTT.*\n', '', text, flags=re.MULTILINE)
    text = re.sub(r'^fma-ntt = \[".*\n', '', text, flags=re.MULTILINE)
    text = re.sub(r'^wide = \{ optional = true,.*\n', '', text, flags=re.MULTILINE)
    open(manifest, 'w').write(text)

# Strip the `ifma-ntt` feature: it has no dependencies, but its backend uses
# IFMA intrinsics that only stabilized in Rust 1.89, so the `--all-features`
# job of the 1.85 toolchain cannot compile it (the 1.68 job checks an
# explicit feature list without `ifma-ntt`; the strip below covers it
# anyway). Like `fma-ntt`, the feature stays disabled by default and the
# whole backend is cfg-gated on it; the feature build is covered by the
# stable jobs.
for manifest in ['Cargo.toml', 'integer/Cargo.toml']:
    text = open(manifest).read()
    text = re.sub(
        r'^# SIMD-accelerated IFMA-NTT.*\n(?:^#.*\n)*^ifma-ntt = \[.*\n',
        '', text, flags=re.MULTILINE)
    text = re.sub(
        r'^# SIMD-accelerated 8-lane Montgomery.*\n(?:^#.*\n)*^ifma-monty = \[.*\n',
        '', text, flags=re.MULTILINE)
    open(manifest, 'w').write(text)

if not fma_only:
    # Drop the postgres submodule (its cfg-gated children reference
    # the features we just removed).
    text = open('float/src/third_party/mod.rs').read()
    text = re.sub(
        r'\n#\[cfg\(any\(\n[^)]+\bdiesel_v1[^)]+\)\)\]\nmod postgres;\n',
        '', text)
    open('float/src/third_party/mod.rs', 'w').write(text)

    shutil.rmtree('float/tests/postgres.rs', ignore_errors=True)
    shutil.rmtree('float/src/third_party/postgres', ignore_errors=True)
