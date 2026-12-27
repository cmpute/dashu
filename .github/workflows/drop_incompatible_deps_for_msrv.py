# The `postgres-types` / `diesel` optional features in `dashu-float`
# pull `postgres-types-0.2.13`, `diesel-2.3.9`, `digest-0.11.3`, etc.
# via `postgres-protocol`. The latest versions of those all bump
# their MSRV above ours (some require edition = "2024" -> Rust 1.85,
# `diesel-2.3.9` requires 1.86). They aren't core surface, so the
# MSRV check drops them. Stable still exercises them via `--all-features`.
#
# Also removes `criterion` dev-deps and the optional postgres/diesel
# integration dependencies, whose transitive dependencies are incompatible
# with older Cargo's dependency resolver.
#
# `--fma-only` strips just the `fma-ntt` feature and its `fearless_simd`
# dependency (rust-version 1.89), for intermediate toolchain jobs (1.85) that
# are past the 1.68 dependency rot but still below the FMA engine's requirement.

import os
import re
import shutil
import sys

fma_only = '--fma-only' in sys.argv

if not fma_only:
    # Strip criterion dev-dependencies and the optional postgres/diesel
    # integration dependencies.
    for manifest in ['base/Cargo.toml', 'integer/Cargo.toml', 'rational/Cargo.toml', 'complex/Cargo.toml']:
        text = open(manifest).read()
        text = re.sub(r'\n*criterion = \{.*\n', '\n', text)
        open(manifest, 'w').write(text)

    text = open('float/Cargo.toml').read()
    text = re.sub(r'\n*criterion = \{.*\n', '\n', text)
    text = re.sub(
        r'\n*(?:# test-only external-service client; keep out of default builds\n)?postgres = \{.*\n',
        '\n', text)
    open('float/Cargo.toml', 'w').write(text)

    # Strip the postgres/diesel feature flags + optional deps from
    # float's manifest, and the `[[test]] name = "postgres"` entry.
    # The `postgres-tests` gate is multi-line and references the removed
    # `dep:postgres`/diesel features, so it must be stripped as a block.
    text = open('float/Cargo.toml').read()
    text = re.sub(
        r'^# Test-only gate for the external PostgreSQL.*\n'
        r'(?:^#.*\n)*'
        r'^postgres-tests = \[\n'
        r'(?:^[ \t]+.*\n)*'
        r'^\]\n',
        '', text, flags=re.MULTILINE)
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

# Strip `fearless_simd` and the `fma-ntt` feature: fearless_simd 1.4 declares
# rust-version 1.89 and uses edition = "2024", so (like rand 0.10 / rkyv 0.8)
# even the un-enabled optional dep breaks the 1.68 resolver. The feature stays
# disabled by default, so no alias re-pointing is needed; the whole backend is
# cfg-gated on the feature and compiles out with it. `std` forwards to the
# dependency, so that reference goes too. The feature build is covered by the
# stable jobs.
for manifest in ['Cargo.toml', 'integer/Cargo.toml']:
    text = open(manifest).read()
    text = re.sub(r'^# SIMD-accelerated FMA-NTT.*\n', '', text, flags=re.MULTILINE)
    text = re.sub(r'^fma-ntt = \[".*\n', '', text, flags=re.MULTILINE)
    text = re.sub(r'^fearless_simd = \{ optional = true,.*\n', '', text, flags=re.MULTILINE)
    text = text.replace('std = ["dashu-base/std", "fearless_simd?/std"]', 'std = ["dashu-base/std"]')
    open(manifest, 'w').write(text)

if not fma_only:
    # Drop the postgres submodule (its cfg-gated children reference
    # the features we just removed).
    text = open('float/src/third_party/mod.rs').read()
    text = re.sub(
        r'\n#\[cfg\(any\(\n[^)]+\bdiesel_v1[^)]+\)\)\]\nmod postgres;\n',
        '', text)
    open('float/src/third_party/mod.rs', 'w').write(text)

    if os.path.exists('float/tests/postgres.rs'):
        os.remove('float/tests/postgres.rs')
    shutil.rmtree('float/src/third_party/postgres', ignore_errors=True)
