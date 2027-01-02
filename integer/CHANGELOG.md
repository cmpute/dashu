# Changelog

## Unreleased

### Add
- `UBig::bit_len()` / `IBig::bit_len()` as inherent `const` methods (the `BitTest` trait
  counterpart can not be `const`). `dashu-float` uses the bit length for the const digit-count
  check of `FBig::from_repr_const`.
- A criterion bench for the GCD family (`cargo bench -p dashu-int --features rand --bench gcd`):
  `gcd` and `gcd_ext` on random, Fibonacci and unbalanced operands, and `partial_euclid`
  in the Cornacchia shape, from 256 bits to one million bits.
- (tuning feature) The `crossover_half_gcd` entry of the tuning bench times the Lehmer
  rounds against the recursive half reduction of the GCD family over the leaf cutoffs
  and the entry sizes, and checks that their results agree bit for bit;
  `DASHU_THRESHOLD_HALF_GCD` overrides the leaf cutoff of the recursion in words
  (default 64, clamped up to 2) and `DASHU_THRESHOLD_HALF_GCD_ENTRY` its entry size
  (default 8,192 words, clamped up to twice the leaf cutoff).

### Change
- The three multi-word GCD kernels — `gcd`, `gcd_ext` and the
  bound-stopping `partial_euclid` — advance the Euclid sequence with a recursive half
  reduction once the larger operand has at least 8,192 words (512k bits on a 64-bit
  target): a child level reduces the top half of the pair to a 2x2 matrix, which is
  applied to the full pair through the multiplication kernels, so the descent costs
  O(M(n) log n) instead of quadratic time. A level of the recursion runs the Lehmer
  rounds below 128 words, and below the entry size the drivers run them as before, so
  nothing changes for smaller operands; a pair whose smaller operand has at most half
  the size takes one exact division step first, so unbalanced pairs enter the recursion
  from twice the size. Every level carries a certified stop rule (`floor`, `mult`) that
  keeps the composed remainders above the bound of `partial_euclid`, so the exact first
  crossing pair and the Bézout conventions of `gcd_ext` are preserved; the results are
  identical to the Lehmer rounds bit for bit. The word-sized matrices of the Lehmer
  rounds of a level accumulate in a small pending matrix and are composed into the
  matrix of the level in bulk, so a round costs about its own step again. The scratch
  block of the drivers grows from about 9 words per operand word (22 for the extended
  gcd) to 28 (32) when the operands reach the entry size and the pair is balanced
  enough to recurse; the allocation counts are unchanged. Measured against the Lehmer
  rounds on a Ryzen 5 7535U: at 512k bits `gcd` 62.6 ms → 43.1 ms, `gcd_ext` 138 ms →
  101 ms and the Cornacchia-shaped `partial_euclid` 55.0 ms → 27.4 ms; at one million
  bits `gcd` 243 ms → 130 ms (Fibonacci operands 246 ms → 134 ms, unbalanced
  operands 69.5 ms → 49.9 ms), `gcd_ext` 525 ms → 329 ms and `partial_euclid`
  216 ms → 73 ms. The recursion already wins at 256k bits on this machine, but an
  Apple Silicon machine still measured it behind the Lehmer rounds there, so the
  default entry sits one doubling above. Resolves [#213].
- **(breaking)** Remove the deprecated inherent `UBig::nth_root` / `IBig::nth_root`
  (deprecated in 0.6.5); use the `NthRoot` trait from `dashu_base`.
- **(breaking)** `UBig::nth_root_with_exact` is renamed to `nth_root`, and `IBig` gains the
  same inherent `nth_root(n) -> (Self, bool)`: the floor root (truncating toward zero)
  together with whether `root^n == self`. The inherent methods shadow `NthRoot::nth_root`
  (which returns the root only) in method-call position; call the trait explicitly for the
  plain root. `NthRootRem::nth_root_rem` is unchanged, and the rule is documented in the
  guide.

### Fix
- The Lehmer rounds certified the second sub-step of a round against the error bound of
  the wrong remainder (`xbar - c` instead of `xbar - b`), which admitted a sub-step whose
  true quotient differed from the simulated one whenever `c < b`. The gcd results were
  not affected (the drivers re-order the pair and the stop margin of the partial gcd was
  checked separately), but the composed pair was then not an adjacent pair of the Euclid
  sequence; a brute force over 6-bit truncated operands with 3-bit errors finds 652 such
  cases out of 182,784, none with the corrected bound.

[#213]: https://github.com/cmpute/dashu/issues/213

## 0.6.5

### Add
- Implement `NthRoot` for `UBig` and `IBig`, and `NthRootRem` for `UBig`
  (`dashu_base` traits). The `UBig::nth_root` / `IBig::nth_root` inherent methods
  are deprecated in favour of `NthRoot::nth_root`.
- `UBig::nth_root_with_exact(&self, n) -> (UBig, bool)`: the floor nth root together
  with whether it is exact (`root^n == self`). Composite orders accumulate the
  exactness flag across the small-factor chain, so callers that only need the
  exactness (such as `dashu-float`'s correctly rounded root rounding) avoid an
  extra `root^n` power.
- `NthRootRem for UBig`: `nth_root_rem(&self, n) -> (UBig, UBig)` returns the floor
  nth root together with the remainder, satisfying `root^n + rem = self` with
  `0 <= rem < (root + 1)^n - root^n`. It uses the same automatic decomposition as
  `nth_root`: when no small factor is peeled off the remainder comes directly from
  the root kernel's final stage, while orders reduced by the small-factor chain
  compute the remainder with one power.
- Implement `PartialEuclid::partial_euclid` for `UBig` and `IBig` (owned and borrowed
  operands, plus the mixed unsigned/signed combinations): the Euclidean algorithm with an
  early stop, returning the adjacent remainder pair `(prev, curr)` at the first position of
  the standard sequence where `curr <= bound`. `IBig` runs the sequence on the absolute
  values and returns unsigned remainders. The multi-word kernel reuses the Lehmer machinery of
  the gcd kernels; the composed guesses carry a certified bound margin so that the returned
  pair is the exact first crossing pair (required by Cornacchia's method).
- `ConstDivisor::sqrt_plan()` and `MontgomeryRepr::sqrt_plan()`: a `SqrtPlan` holding the part
  of the modular square root that depends on the modulus only, for many roots under one
  modulus. Its `sqrt` answers exactly as `Reduced::sqrt` and `Montgomery::sqrt` do (the smaller
  of a verified root and its negation, or `None`), but raises each element to one power. For a
  prime `p ≡ 1 (mod 8)` the quadratic non-residue and its power `z^q` are computed once instead
  of for every element, and the Tonelli–Shanks ladder gets by without the power `x^q`: three
  powers per element become one. For `p ≡ 5 (mod 8)` a root of −1 is shared, so the second
  candidate costs a multiplication instead of a power: two become one. The plan costs one power
  to build (none for `p ≡ 3 (mod 4)`), which the first element repays for `p ≡ 1 (mod 8)` and
  the second for `p ≡ 5 (mod 8)`; it borrows the ring and is `Send + Sync`. Per element for
  `p ≡ 1 (mod 8)` on a Ryzen 5 7535U, before → after: at 1024 bits 0.95 ms → 0.32 ms
  (Montgomery) and 1.36 ms → 0.47 ms (Barrett); at 4096 bits 48.6 ms → 16.2 ms and
  56.7 ms → 19.0 ms. ([#151])

[#151]: https://github.com/cmpute/dashu/issues/151

### Change
- The SS FFT halves its residue-width alignment with a square-root-of-two
  twist: the input twist root is `θ = ρ^(2N/K)` where `ρ = 2^(3N/4) − 2^(N/4)`
  is a square root of two in `Z/(2^N+1)` (`ρ² ≡ 2`), so the modulus bit width
  `N = s·W` only needs `K | 2N` instead of `K | N`. Odd twist exponents multiply
  by `ρ` as the sum of two rotations (new `sqrt2_mul_pow2` and
  `add_mod_in_place` residue helpers); even exponents keep the plain power of
  two. The planner's pointwise estimate recalibrates its cost weights (a
  smaller fixed per-step cost and a linear-in-residue term) so the finer
  candidate grid keeps choosing measured winners at both small and large sizes
  (4.5k and 10k words keep the lower-residue K=512/s=40 and K=1024/s=48
  choices; 20k words takes K=2048/s=48; at 136k words K=2048/s=272 beats
  K=4096/s=160, 31.5 ms vs 36.6 ms). On the calibration
  machine (AMD Ryzen 5 7535U, 64-bit words, native codegen), the forced-parameter
  sweep improves 1.01-1.22x over the old planner's picks across 8k-545k words
  (squares), and the product stage breakdown is 1.14x faster at 136k words
  (63.7 ms vs 73.7 ms) and 1.17x faster at 545k words (365.9 ms vs 439.0 ms).
- Added the `crossover_nth_root_decomp` tuning entry (behind the existing `tuning`
  feature) comparing direct, 2/3-only, full 2/3/5/7 and automatic nth-root
  decomposition plans across bit sizes and composite orders (including odd multiples
  of 3) to calibrate the small-factor crossover.
- Small-factor decomposition is now size- and order-aware: below `2^21` reduced input
  bits (`THRESHOLD_NTH_ROOT_DECOMPOSE_5_7_DEFAULT`, calibrated by
  `crossover_nth_root_decomp`; tunable via
  `DASHU_THRESHOLD_NTH_ROOT_DECOMPOSE_5_7` under `tuning`) only powers of 2 and 3
  are peeled off; at larger sizes 5/7 are split only for orders whose remaining
  direct binary powering profile has a large multiply-by-S step (repeated 5/7
  factors, or even orders with more than one factor 2, stay direct).
  `nth_root_rem` uses the same automatic decomposition as `nth_root` and takes the
  remainder directly from the kernel when no factor is peeled off, avoiding the extra
  `root^n` power there; chained plans form the remainder with one power.
- `nth_root` on large integers now lifts the root precision in a single doubling loop
  seeded by `dashu_base::utils::nth_root_approx`, instead of recursing over Newton
  iterations that rebuild the `(n-1)`th power and do a
  full-width division at every level. Progress per stage uses the residual of the previous
  approximation and divides only by the already-computed `n·S^(n-1)`. On a 2.15M-bit
  input with order 70 the root drops from ~41 ms to ~27 ms on this machine; odd-composite
  orders improve similarly while powers of two keep their square-root chain.
- Centralize the dense `pattern_words` operand builder in `test_utils::pattern_words`
  (now compiled for `test` and `tuning`): the duplicate copies in the
  high-product, Toom, SS and FMA-NTT test and tuning modules import the shared
  helper (the sweep tests' kind-based helper delegates its dense case to it),
  and the integration-test copies consolidate in `tests/helpers.rs`.
- The FMA-NTT squaring-pipelines tuning entry covers the larger sizes its
  calibration verdict cites (1536, 1900-8000, 11314-16384, 22627 words), and its
  model column asks the dispatcher's selector instead of ranking raw pipeline
  plans, so the admission windows' thresholds and floors are applied. The two
  multi-prime squaring threshold environment variables are listed in the
  squaring threshold documentation and in the tuning contract test's variable
  list.
- Reorganize the test suite by validation layer: public-API cases moved from inline
  `src` test modules to integration files (`convert`, `remove`, `sqrt`, `num_integer`,
  `modular_symbols`, `div_exact`, `const_div`, `mul`, `reducer`, `rkyv`, and the new split
  property files including `div_exact_prop.rs`),
  private kernel/selection tests stay inline with fixed boundary vectors instead of random
  loops, and the hidden `tuning` harness now hosts the crossover/timing tools (`tuning_bench`
  module with `entries()`/`validate()`/`run()`, the `tuning` bench caller, and the
  `tuning_bench` contract test) behind the existing `tuning` feature. The
  `probe_chunked_3_schoolbook` self-check of the probe-only three/four-prime executors now
  also runs through that harness rather than the regular test suite (it is a tuning-tool
  self-check, not a production correctness gate). Criterion benches keep only stable public
  micro-shapes, and the several-GiB multiplication campaign moved to
  `fuzz/tests/integer_stress.rs`. Fixed literal constants in `tests/` use the
  `ubig!`/`ibig!` helper macros where expressible, and the large private FMA-NTT/SS
  kernel test trees were split into submodules under the inline size cap, retaining
  fixed boundary/layout/routing coverage, fixed oracle vectors, and the residue/high-window
  boundary scans (no random loops; duplicate fixed-vector tests removed).
- The three-prime, four-prime and eight-prime pipelines take squares as well as
  products: the windows thread the operation through to their floors (new square
  floors `THRESHOLD_FMA_NTT_THREE_PRIME_SQR_DEFAULT` and
  `THRESHOLD_FMA_NTT_EIGHT_PRIME_SQR_DEFAULT`, both 500 words; the four-prime
  window keeps the multiplication floor), and the existing cost model ranks the
  admitted pipelines per shape. A square packs one operand and runs one forward
  transform fewer per prime, so the multi-prime pipelines pay off far earlier for
  squares than for products: on the calibration machine (AMD Ryzen 5 7535U, AVX2,
  native codegen) the two-prime squaring window's declined shapes — the bands
  where the square cost up to 3.8x the product of the same size on x86-64/AVX-512
  (issue #199) — run 20-25% faster through the eight-prime square pipeline than
  through the product pipeline, and the shapes its window admits re-rank onto a
  multi-prime pipeline wherever that wins (1536 words: -35%, 11300-16400:
  -28-38%). Every calibrated square now costs 0.74-0.81x the product of the same
  size end to end. The calibration table is runnable via the new
  `crossover_fma_ntt_sqr_pipelines` tuning entry.
- Fix the eight-prime squaring path: `square_into_zeroed` exported unscaled
  residues where the direct CRT consumes `r * C_i mod p_i` — it was gated to
  multiplication only ("the squaring table is not calibrated"), which the wrong
  answers had been waiting behind since the eight-prime pipeline landed. The
  export now folds the CRT constant in as the product path does, and the
  pipeline is covered by forced schoolbook tests and the large-shape stress
  identities.
  ([#199])

[#199]: https://github.com/cmpute/dashu/issues/199

- The fused REDC of the Montgomery machinery processes four quotient words per pass:
  the ring carries a four-word negated inverse `n0_qword` (the low four words of
  its full-width `neg_mod_inv`), and each pass computes its quotient
  as the low window of `t * n0_qword` before the four product rows fold through a
  single carry chain per column (a new `add_mul_qword_same_len_in_place` sweep
  kernel; narrower-word targets fold their tails through the double-word and
  single-word passes as before). With a pass's quotient words known upfront, the
  sweep rides four independent product chains — on the calibration machine (AMD
  Ryzen 5 7535U, AVX2) the reduction runs 1.2x faster, and Fermat-shaped modular
  exponentiations at 8k-32k bits (the prover hot path, issue #201) run 9-12%
  faster: 16384 bits 2.16x -> 1.93x GMP's modular exponentiation, 32768 bits
  2.86x -> 2.53x.
  The fused/mul_low route boundary moves 640 -> 704 words accordingly
  (`crossover_redc_mul_low` now also prints the single-word quotient route and the
  fused/mul_low and fused/single ratios for reference). ([#201])
- The x86-64 multiply-accumulate sweeps run in inline assembly on CPUs with BMI2 and
  ADX (`mulx`, `adcx`, `adox`): the single-word add and sub sweeps (sixteen columns per
  pass, then four, then one), the two-word ones (two row sweeps plus the composition of
  their carries) and the four-word one (a column kernel that folds its four product rows
  through two carry chains per column and touches the accumulator word once). A column
  is two one-cycle lines, so a sweep runs at the multiplier's throughput instead of the
  serialized multiply-add-carry. The features are probed once at runtime, so a baseline
  binary takes the assembly on modern CPUs and the portable loops elsewhere; a build
  that enables `adx` and `bmi2` at compile time needs no `std` for them. On the
  calibration machine (AMD Ryzen 5 7535U, Zen 3) the single-word add sweep runs
  1.3-2.2x faster than the portable one from 4 words on (2.2x at 256 words), the sub
  sweep 1.3-1.7x, the two-word add sweep 1.1-1.6x from 8 words, the two-word sub sweep
  1.1-1.3x from 16 words and the four-word sweep 1.2-1.3x from 10 words (see the new
  `crossover_adx_sweeps` tuning entry). Every caller of the sweeps benefits: Toom-Cook
  interpolation, division, high and low products, and REDC. The portable sweep
  bodies and basecase square live in `arch::generic::{mul,sqr}`, the generic
  counterparts of the ADX kernels; the x86-64 BMI2 and ADX feature probes are
  shared in `arch::features` and cached in one atomic bit mask. Queries whose
  features are all enabled at compile time fold to a constant without touching the
  cache.
- The basecase square takes the same assembly on those CPUs: the off-diagonal half is
  accumulated by strips of four rows against the words above them, each strip running the
  four-word column kernel (its first three columns, which have one to three rows, through
  three short one-word sweeps), and a final pass doubles the half and adds the diagonal
  squares. The basecase runs 1.2-1.7x faster than the portable one from 5 words on (1.20x
  at 5 words, 1.42x at 16, 1.62x at 32, 1.71x at 96; `crossover_adx_sqr`), public
  `UBig::sqr` 1.2-1.5x at 8-256 words, and with the faster basecase the basecase threshold
  of the squaring recursion rises from 30 to 48 words there. Modular exponentiation
  (issue #201) on the calibration machine, before → after: 1024 bits 0.32 → 0.29 ms,
  2048 bits 2.12 → 1.82 ms, 4096 bits 14.2 → 12.4 ms, 8192 bits 94.7 → 85.2 ms,
  16384 bits 657 → 600 ms, now 1.2-1.55x GMP 6.3.0's. ([#201])
- The x86-64 assembly kernels live under `arch::adx` (`arch/x86_64/adx/`), gated on
  64-bit words and pointers (the x32 ABI keeps the portable kernels). The four-word
  sweep and the basecase square use XMM registers for loop bounds, so they are compiled
  and dispatched only on targets with SSE2 (one shared `has_xmm_kernels` check also
  gates the thresholds tuned for them), while the single- and two-word sweeps use only
  general registers. The two ADX crossover tuning entries call the portable and
  assembly backends directly, so both columns are timed at every length and the table
  covers both sides of each threshold. The ADX threshold constants are defined on
  every target and allowed unused where the kernels are compiled out. The inline kernel
  tests report the failing length or operands in their assertions, and the subtraction
  reference helper spells out its borrow propagation.
- Fix the doc links flagged by current rustdoc (the SS parameter/entry links and the
  high-module re-export) and split the radix ASCII const assertion into two assertions
  to keep current Clippy clean.
- With the assembly in place one quotient word per pass is the faster quadratic REDC
  from 48 words of modulus on (the sweep costs the same per multiply either way, so the
  four-word pass keeps only its extra quotient product and carry handling): the
  reduction takes that route there, while the fused four-word pass stays the choice
  below 48 words and on the portable kernels. On the assembly kernels the
  quadratic/mul_low boundary moves 704 -> 544 words: measured end to end on two builds
  that differ only in the constant, the routes are even at 544 words and the
  mul_low-based one is 1.05-1.19x faster at 576-768 words, the same with and without
  the `fma-ntt` feature; the portable kernels keep the 704-word boundary of the fused
  pass. The `crossover_redc_mul_low` entry now warms the core first and takes the best
  of nine batches; its small rows still carry the per-dispatch environment lookups of
  the `tuning` build, so confirm small-size decisions end to end. Fermat-shaped modular
  exponentiations (issue #201) on the same machine, with the `fma-ntt` feature and
  native codegen (a default-codegen build with runtime detection measures the same):
  2048 bits 2.41 ms -> 2.11 ms, 4096 bits 16.8 ms -> 14.0 ms, 8192 bits 122 ms -> 95 ms,
  16384 bits 869 ms -> 655 ms, 32768 bits 6248 ms -> 4520 ms (-12% to -28%), which is
  1.4x, 1.3x, 1.5x, 1.7x and 2.1x GMP's modular exponentiation. ([#201])

[#201]: https://github.com/cmpute/dashu/issues/201

## 0.6.4

### Add
- Experimental `fma-ntt` feature: a SIMD multiplication and squaring backend for 64-bit words.
  It runs number-theoretic transforms over Proth primes near 2^50 with the modular arithmetic
  performed exactly on `f64` lanes (fused multiply-add, eight lanes at a time). Each
  multiplication is planned over two, three, four or eight primes (digit widths of 40–45, 64,
  92 and 192 bits) with transform lengths of `2^k` or `3·2^k`, squarings run the two-prime
  pipeline, and heavily unbalanced products are chunked against the short operand's prepared
  spectrum. Measured shape windows and a cost model pick the pipeline. Where the backend is
  built it owns the transform tier; its thresholds are tunable under the `tuning` feature
  (`DASHU_THRESHOLD_FMA_NTT_MUL`, `_BALANCED`, `_SQR`, `_CHUNKED`, `_THREE_PRIME`,
  `_FOUR_PRIME`, `_EIGHT_PRIME`, `_EIGHT_PRIME_BAND`). The feature requires Rust ≥ 1.90 (its
  `wide` dependency is pinned to exactly 1.8.0, so a downstream crate needing another `wide`
  1.x version will conflict) and takes effect only on targets whose `f64::mul_add` is genuinely
  fused — x86 with the `fma` feature (e.g. `-C target-cpu=native`) and aarch64 (NEON);
  elsewhere it is a no-op and every product runs the existing dispatch. Measured end to end on
  Apple M1 (NEON): products above the Toom-4x2 band with a moderately-filled transform run
  24–40% faster than the chunked Toom-4 tier from 700 words of the smaller operand, balanced
  products from 1300 words and squares from 1340 words 17–34% faster than the Toom-4 ladder,
  and heavily unbalanced shapes 3–68% faster (19 of 20 measured shapes). On AMD Ryzen 5 7535U
  (AVX2) the eight-prime pipeline is 7–34% faster than the two-, three- and four-prime
  pipelines and 34–75% than the Toom-4 ladder, and the balanced shapes past the two-prime
  capacity run 2.2–4× faster than the ladder that took them before.
- Schönhage–Strassen FFT multiplication backend: exact products through a negacyclic
  convolution over `Z/(2^N+1)` whose butterflies perform no multiplications (shifts, additions
  and subtractions only). It is the transform tier's engine wherever the FMA-NTT is not built
  (32-bit words, targets without a fused multiply-add, builds without the `fma-ntt` feature;
  compiled out on 16-bit words): every product whose smaller operand is at least 2500 words
  routes to it. Balanced shapes run in one transform; heavily unbalanced ones (long operand at
  least 3× the short one) multiply the long operand in chunks against the short operand's
  prepared spectrum, so the transform work over it is linear in its length. Transform length
  and residue width are chosen per shape by a fitted cost model, and the transform levels run
  in a cache-blocked order. It is 1.6–2.4× faster than the modular transform it replaces
  across its balanced band and 1.9–2.1× faster than chunked Toom-4 in the unbalanced band.
  Tuning knobs (under the `tuning` feature): `DASHU_THRESHOLD_SS_NTT` for the threshold,
  `DASHU_SS_FORCE` to pin the transform parameters for calibration sweeps.
- `ConstDivisor::new_with_reciprocal(n)`: like `new`, but a multi-word divisor of at least 760
  words (with 64-bit words; `DASHU_THRESHOLD_BARRETT_PREPARE` under the `tuning` feature)
  additionally stores a truncated reciprocal of the divisor. `%`, `div_rem` and `reduce` by it
  are substantially faster whenever the dividend is longer than the divisor (batch trial
  division, remainder trees, ECPP-style primality proving): the quotient is produced one block
  at a time through a fixed chain of multiplications instead of the divide-and-conquer
  recursion. A dividend of twice a 4040-word divisor is reduced in 2.1× less time than by the
  plain divisor (1.9× at 32 times its length), with a 1520-word divisor in 1.5× and a
  1010-word divisor in 1.3×. Construction costs one extra regular division (2.5 ms at 4040
  words), repaid by two to four reductions. Shorter divisors — and every divisor on narrower
  words, where the threshold is not calibrated — behave exactly as with `ConstDivisor::new`;
  the results are identical. ([#147])
- `MontgomeryRepr::new_with_spectra(m)`: like `new`, but a multi-word ring additionally packs
  the forward spectra of the mul_low-based REDC's two fixed multipliers at construction (about
  `O(m)` words of memory), so that each reduction transforms only the varying sides (about
  1.3× faster in the transform band). The spectra are prepared only when the ring's products
  dispatch to the transform kernels; below that band the request is a no-op.
- `MontgomeryRepr::lucas_uv(p, q, k)`: `(U_k, V_k, Q^k)` of the Lucas sequence with
  parameters `P = p`, `Q = q` modulo the ring's modulus, in Montgomery form. A V-chain runs
  when the discriminant `P² − 4Q` is a unit modulo the modulus, an `(U, V)` ladder otherwise.
  Single- and double-word rings do not allocate, and multi-word rings make a fixed four
  allocations regardless of the index. On a Selfridge strong-Lucas corpus it is 1.9–3.0× faster
  than the value-API ladder from 128 to 4096 bits.
- `high::mul_low(a, b, out_words)` and `high::sqr_low(a, out_words)`: the **exact** low
  `out_words` words of `a·b` and of `a²` (dropped terms never influence the kept columns,
  unlike `mul_high`), with a flag reporting whether any content lies above the window. Below
  about 256 words of window `mul_low` sweeps the product triangle at about half the cost of a
  schoolbook multiplication (2.4× at 40 words); above that it falls back to the subquadratic
  full product of the window-trimmed operands, which is also what `sqr_low` always computes (a
  windowed square sweep measured break-even at best, so it ships for the exact-window API, not
  a speedup).
- `num_modular::ModularSymbols` (`checked_legendre`, `checked_jacobi`, `kronecker`) for `IBig`,
  with both `&IBig` and `&UBig` moduli.

### Change
- Formatting in a non-power-of-two radix divides by each power of the radix through a truncated
  reciprocal prepared once per conversion (for powers of 2000 words and up with 64-bit words,
  1000 with 32-bit words; `DASHU_THRESHOLD_BARRETT_SPLIT` under the `tuning` feature, `0` to
  disable), so every quotient block is a fixed chain of multiplications instead of a fresh
  recursive division. Decimal conversion on a Ryzen 5 7535U, before → after: 8300 words
  14.1 → 13.2 ms, 33300 words 107 → 86 ms, 266000 words 1786 → 1146 ms, and `fib(10^8)`
  (20 898 764 digits) 11.12 → 6.35 s (with the `fma-ntt` feature 5.63 → 2.98 s; with 32-bit
  words 26.0 → 14.2 s). Numbers up to 4100 words (64-bit) are unchanged.
- Large Montgomery rings (`MontgomeryRepr` with multi-word moduli) reduce with a mul_low-based
  REDC instead of the quadratic per-limb loop above 640 words (`DASHU_THRESHOLD_REDC_MUL_LOW`
  under the `tuning` feature): the ring precomputes `-m^{-1} mod 2^(WORD_BITS·s)` by Hensel
  doubling, and each reduction cancels the low half of the product with one exact low-window
  multiplication, so it rides the same subquadratic multiplication kernels as the operands.
  Ring multiplications measure 1.8× faster at 1k words, 2.4× at 2k, 7.5× at 16k and ~37× at
  64k (4M-bit moduli: 3.48 s → 95 ms; squarings 2.8 s → 81 ms). The scratch budgets grow
  accordingly, only on the rings whose size selects the route.
- Decimal `to_string` extracts two digits per division through a pair table in the medium and
  large paths (1.33× faster at 16 words, 1.19× at 256, 1.07× at 4000), and the schoolbook
  division's multiply-subtract kernel uses a wrap-around borrow chain (1.16× at 16 words,
  1.07× at 256).
- The schoolbook sweep kernels are manually unrolled 8 words per iteration: 10–12% faster per
  word from their break-even up, so big × small products take 10–11% less time, balanced
  products 4–6% from 24 words up, and division with 32-word divisors 13% (x86-64, default
  build).
- `Rem`, `DivRem` and `DivRemAssign` with primitive divisors on `UBig` and `IBig` dispatch
  directly to the word and double-word kernels (no intermediate big integers or `TryFrom`
  checks) with a single-word fast path for inline dividends, and `Repr::drop` is `#[inline]`.
  `&UBig % u64` with 1–4 words goes from 12.6–32.9 ns to 1.8–16.2 ns.

### Fix
- `UBig::checked_legendre` returns `None` for `n <= 1` and for even composites `n >= 4` (it
  underflowed on `n = 0`), and `Some(0)` / `Some(1)` by parity for `n = 2`.

### Remove
- The modular multi-prime transform backend (three Proth-prime NTTs with CRT reconstruction,
  the former `mul::ntt`) and its squaring counterpart: the Schönhage–Strassen FFT takes its
  place as the transform tier's engine wherever the FMA-NTT is not built, and the environment
  knobs `DASHU_THRESHOLD_NTT_MUL`, `DASHU_THRESHOLD_NTT_SQR`,
  `DASHU_THRESHOLD_NTT_ASYM_MIN` and `DASHU_THRESHOLD_NTT_ASYM_RATIO` are gone with it.

[#147]: https://github.com/cmpute/dashu/issues/147

## 0.6.3

### Change
- `nth_root` runs Newton's iteration on the word kernels: a number that fits in a double word
  has its root taken on machine words without allocating, all steps share one memory
  reservation, the estimate's factor of two is peeled off the number instead of being powered,
  and the bit-by-bit search for a short root keeps its candidates in machine words, settling
  most of them by length and comparing the rest through the shift and comparison kernels.
  Roots of large orders peel the factors 2, 3, 5 and 7 off the order one at a time and find a
  root of at most `log2(n) + 2` bits bit by bit instead of iterating. Taking a root is never
  slower than before and up to 5× faster, with about a quarter of the allocations on large
  numbers.
- The exact-division guards in the Toom-4/4x2 interpolation (the /3, /6, /45 divisions) are
  always-on `assert_eq!` checks like Toom-3's, so a wrong interpolation constant fails loudly
  in release builds too.
- `MontgomeryRepr`'s `Reducer::is_zero` tests the target with `UBig::is_zero`, as
  `ConstDivisor`'s does.
- Sign conversions, dedicated square/cube operations, divisibility checks and bit tests are
  used consistently with the house lints, preserving integer arithmetic behavior.
- Routine randomized arithmetic tests are bounded to 10,000 bits with a size-controlled GCD
  budget; the 100,000- and 1,000,000-bit campaigns moved to the opt-in fuzz stress suite, and
  the kernel test fixtures were consolidated.

### Fix
- num-integer traits on `UBig`/`IBig`: `gcd(0, 0)` and `extended_gcd(0, 0)` return the zero
  identities instead of panicking, `lcm` is non-negative for mixed-sign operands,
  `is_multiple_of` with a zero divisor returns `self.is_zero()`, and `div_floor` decides the
  adjustment from the operand signs when the truncated quotient is zero (`-1 / 2` returned `0`
  instead of `-1`, also fixing `div_mod_floor`, `div_ceil` and the ordering/rounding of
  `num_rational::Ratio<IBig>` in `(-1, 0)` (#126)). The `UBig` `extended_gcd` panic on coprime
  inputs is documented as inherent to the unsigned coefficients, and the `num-integer` feature
  now enables `num-traits` (enabling `num-integer` alone failed to compile).
- `num_traits::Signed::abs_sub` for `IBig` returns the positive difference `max(a - b, 0)` as
  the trait documents, instead of the magnitude `|a - b|`.
- `NumOrd` between big integers and primitive floats: a zero integer compares correctly against
  small positive floats below 1/2 (it used to rank above them), and infinite floats are ordered
  consistently in every direction.
- `IBig::cbrt` computes the cubic root of a negative number instead of panicking (an odd root
  of a negative number is real).
- `trailing_ones` returns the correct count for values whose words are all ones beyond the
  second word (it used to index past the buffer).
- Transform-based multiplication no longer loses carries when accumulating its per-prime
  residues into the product, and operands beyond the largest supported transform size are split
  and multiplied piecewise instead of hitting `unreachable!` (reachable with 32-bit words at
  ~2^26 words).
- `mul_high`/`sqr_high` set the exactness (sticky) flag for every dropped contribution (the
  low-by-middle cross products and the recursive path's guard columns): rounded results could
  be off by one ulp, and a `false` flag could accompany a non-exact window.
- `div_high` returns `None` when the window's bit size does not fit `usize` (it used to panic
  in debug builds and take a wrong code path in release), and its tuning clamp accepts a
  minimum recursive window of 15, not 12 (`DASHU_THRESHOLD_DIVHIGH_SIMPLE` values of 12–14
  could run a broken split).
- Modular arithmetic: short-residue multiplication and squaring (`Reduced`, plain and
  Montgomery) reserve enough scratch memory; `gcd_ext` reserves the full scratch for its
  coefficient update (it could panic on a large common factor, drop a coefficient word, or
  return cofactors violating the Bézout identity); reducing a double-word value by a
  single-word normalized `ConstDivisor` no longer breaks the division's precondition;
  `Reducer<UBig>::check` rejects the modulus itself and unnormalized values for large moduli;
  `add`/`dbl` reduce the sum properly (they returned the modulus instead of `0`); and
  `Reduced::pow(0)` returns a valid residue in the ring modulo 1.
- `UBig::pow`/`IBig::pow` no longer wrap in release builds when the result's bit length
  exceeds `usize` (`16.pow(1 << 62)` used to be `1`).
- `UBig::try_from(f32/f64)` (and `num_traits` `FromPrimitive`) truncate towards zero like the
  primitive unsigned integers: values in `(-1, 0]` convert to `0` instead of erroring, and
  only values at or below `-1` are out of range.
- `UBig::from_chunks` sizes its allocation from the chunk count (it used to allocate ~64× too
  much and could run out of memory) and panics on a zero chunk size or an unrepresentable
  result, as documented.
- `to_f32`/`to_f64` report an honest `Exact` flag on 32-bit words (a rounded value used to be
  labelled exact).
- `ilog` rejects a zero self and a zero base with a panic instead of returning a meaningless
  value.
- Parsing rejects digit-less strings (a string of only underscores used to parse as `0`), and
  `from_str_with_radix_default` returns `ParseError::UnsupportedRadix` for an unsupported
  default radix instead of ignoring it.
- Exact division and divisibility checks handle zero with multi-word divisors, including
  borrowed receivers, assignment and signed integers.
- Toom-4x2 placement no longer panics on the structural split edge `xs = 3*ceil(ys/2) + 1`
  with an odd smaller operand (the z3 window is clamped to the product end).
- The scratch budgets use a split-range envelope bounding every operand split instead of
  assuming monotonicity in the split (under 16-bit words, division could panic with "not
  enough memory allocated"), the chunk-tail term takes the maximum of the sequential kernels
  instead of their sum (scratch for moderately unbalanced Toom-band products drops 1.2–2×),
  the Toom-4x2 dispatch gates avoid reservations for inactive kernels at small sizes, and
  NTT-only helpers are excluded on 16-bit targets.
- With the `tuning` feature, `DASHU_THRESHOLD_*` values outside the range the kernels support
  are clamped (out-of-range values used to make multiplication, squaring and
  `mul_high`/`sqr_high` panic).
- Documentation: the bound of `CubicRoot::cbrt_rem`'s remainder is stated as inclusive
  (`rem <= 3 * root^2 + 3 * root`), as the code treats it, and the short-division example's
  error-bound scaling is corrected.

### Add
- `sqrt()` on `modular::Reduced` and `monty::Montgomery`: a square root of the element, the
  smaller of the root and its negation, or `None`; the algorithm always terminates. For a
  prime modulus the answer is complete; for any other odd modulus a returned root is always
  a true root, and `None` rules out a root only when the Jacobi symbol is -1. `Reduced`
  answers an even modulus only for 0 and 1.
- `is_zero()` on `modular::Reduced` and `monty::Montgomery`: it checks the stored
  representation, so it doesn't compute the residue.
- `high::mul_high` / `high::sqr_high`: high-part (truncated) products with a certified
  one-sided error bound and a sticky flag. Given `out_words`, the returned value `v` satisfies
  `v <= (a * b) >> s < v + (out_words + 2)` (ulps of `v`'s last word), never over-estimating,
  and a `false` flag means the value is exact — roughly half the work of a full product for
  the sizes where floating-point arithmetic only needs the leading words. Small (inline)
  operands take an exact double-word path; larger windows compose an exact high block (through
  the regular multiplication dispatch, so Karatsuba/Toom/NTT apply) with two recursive cross
  windows.
- `high::div_high`: short (truncated) division with a certified two-sided error bound. Given
  `out_words = n`, the high `n + 1` words of the quotient `q` satisfy
  `q - (2n + 2) <= (numer/denom) * 2^sigma < q + (2n + 2)` (ulps of `q`'s last word, `sigma` a
  small documented scale). Small windows are divided exactly; larger ones compose an exact
  high block (through the regular division dispatch) with a short-product cross window and a
  recursive short division — following Harvey & Zimmermann, "Short Division of Long Integers"
  (ARITH-20).
- Toom-Cook-4 balanced multiplication and squaring (`toom44`, 7 evaluation points at
  0, ±1, ±2, 1/2 and infinity) for operands of 1000..4000 words, replacing Toom-3 at the top
  of the pre-NTT ladder. New tuning knobs `DASHU_THRESHOLD_TOOM4_MUL` /
  `DASHU_THRESHOLD_TOOM4_SQR` (behind the `tuning` feature).
- Toom-Cook 4x2 unbalanced multiplication for operand pairs between 1.5:1 and 2.5:1 (5
  evaluation points at -1, 0, 1, 2 and infinity), dispatched when the smaller operand is at
  least 96 words; division and modular-arithmetic inner products of these shapes benefit
  directly. New tuning knob `DASHU_THRESHOLD_TOOM42_MIN` (behind the `tuning` feature).
- Chunked NTT multiplication for heavily unbalanced products (operand ratio 6:1 or more,
  smaller operand at least 2500 words): the smaller operand is transformed once and its
  spectrum is reused across chunks of the larger operand. The single-chunk entry moved from
  `a > 2b` to `a >= 3b`. New tuning knobs `DASHU_THRESHOLD_NTT_ASYM_MIN` /
  `DASHU_THRESHOLD_NTT_ASYM_RATIO` (behind the `tuning` feature).
- Volume-based NTT packing-width selection: 64-bit targets gain word-crossing 56- and 48-bit
  widths enabling two-prime transforms (roughly a third less transform work), the selector
  estimates per-candidate transform/pointwise/CRT cost and picks the cheapest with a 5%
  hysteresis margin, and the provably dead 32/16-bit (64-bit) and 16/8-bit (32-bit) widths are
  removed. The NTT scratch budget now accounts for its caches explicitly — the worst-case
  allocation per NTT multiplication drops up to ~2x and is never larger.
- 32-bit targets gain a word-crossing 20-bit packing width enabling two-prime NTT transforms:
  on size buckets where the power-of-two transform size does not grow (about 38% of each
  bucket), −32% per multiplication measured at 4352–5120 words; beyond the headroom the
  selector falls back to the 32-bit three-prime width automatically.

## 0.6.2

### Add
- Add `IBig::from_sign_words(sign, words)`, the inverse of `IBig::as_sign_words`: it builds an
  `IBig` directly from a sign and a little-endian sequence of magnitude words. Leading zero
  words are trimmed, and the sign of zero is normalized to positive (consistent with
  `IBig::sign`). The rkyv deserializers now use it to reconstruct `IBig` in one step.
- Implement `num_modular::Reducer<UBig>` for `MontgomeryRepr` (always available;
  the `num-modular` dependency is unconditional). Odd moduli get Montgomery
  multiplication (with the multi-word REDC kernel), which is the fastest
  reduction for repeated modular multiplication workloads in the 256–4096-bit
  range. Together with the existing `Reducer<UBig>` for `ConstDivisor` and the
  `ModularSymbols` implementation below, `UBig` can now serve as the base
  integer for carried-modulus types in the `num-modular` ecosystem (e.g.
  num-prime's `Mint`).
- Implement `num_modular::ModularSymbols` (Jacobi/Legendre/Kronecker symbols)
  for `UBig` (always available, like the rest of the `num-modular`
  integrations).
- Implement `num_traits::Pow<u32>` for `UBig` and `IBig` (previously only
  `Pow<usize>` was available).
- `ConstDivisor`, `MontgomeryRepr` and `Montgomery` now implement `Clone`; `MontgomeryRepr` also implements `Debug`.

### Fix
- `num_integer::Integer::mod_floor` for `UBig` incorrectly performed a bitwise
  AND instead of computing the remainder.

## 0.6.1

### Change
- `Repr::clone` copies inline (single/double word) values directly (union +
  signed capacity) instead of round-tripping through `sign_capacity` +
  `with_sign`; the heap path is split into a `#[inline(never)]` `clone_heap`
  that keeps allocating through `Buffer` and applies the capacity sign in
  place. `clone_from` is unchanged. Clone of small integers is roughly
  4–5× faster in microbenchmarks; heap clones unchanged.
- Equality on `UBig`/`IBig` dispatches on the capacity scale: inline values are
  compared as a single word or a single double-word, heap values as word slices,
  with sign and scale mismatches short-circuiting to unequal — instead of
  materializing slices through `as_sign_slice`. `Repr::ones` now returns the
  canonical inline form directly for 128-bit values (it previously produced a
  non-canonical two-word heap representation).
- Order comparisons on `UBig`/`IBig` (`cmp`, and `min`/`max` built on it) bypass
  the typed-representation dispatch chain: inline values compare as a single
  word or double-word, heap values by length then words in reverse order.
  Roughly 20–30% faster on small operands.

## 0.6.0

### Add
- **`DivExact` / `DivExactAssign` exact division** (re-exported through `dashu-base` from
  `num-modular`, empty precomputation `()`) for `UBig`/`IBig` and every primitive divisor, built on new
  **Hensel (2-adic) kernels** per divisor width (single/double/multi-word, with a threshold fallback to
  the general division). `is_multiple_of` reuses the Hensel probes; a `ConstDivisor`-precomputed
  variant is provided.
- **`UBig::remove_word`** — single-word specialization of `remove`, sharing the Hensel division.
- **rkyv 0.7 / 0.8 support** (`rkyv_v07`/`rkyv_v08`) — native word-vector archive.

### Change
- Removed the `rustversion` dependency (MSRV is 1.68); the unversioned `rand` / `rkyv` feature aliases
  now select the newest versions (`rand_v010` / `rkyv_v08`).

### Fix
- NTT squaring/multiplication of an all-zero operand panicked (debug) / indexed out of bounds
  (release); it now short-circuits.

## 0.5.1

### Fix
- `to_f64` of a magnitude at `DoubleWord::MAX` (e.g. `IBig::from(-(2^128 - 1)).to_f64()` on 64-bit
  targets) reported the inexact conversion as `Approximation::Exact`. The exactness test used a
  saturating `f as DoubleWord` round-trip, which clamps back to `DoubleWord::MAX` when the value
  rounds up to `2^BITS`; that saturation case is now detected before the comparison. The same guard
  is applied to the 16/32-bit `RefLarge` → f64 fast path.
- GCD of two large, similarly-sized integers no longer aborts with "internal error: not enough memory
  allocated" when a later euclidean step takes the Burnikel-Ziegler path. The scratchpad was reserved
  once from the *initial* operand lengths, but each step's division dispatches on the *current*
  lengths; it is now sized for the worst case reachable during reduction (`mul::memory_requirement_up_to(rhs_len, rhs_len/2)`).

## 0.5.0

### Add
- `UBig::to_digits` / `UBig::from_digits`: convert to and from a sequence of base-`B` digits (base `2..=Word::MAX`, digits stored as `Word`, most-significant first). Complements [`UBig::in_radix`] which is limited to base 2..=36.

### Fix
- Fixed a broken intra-doc link in `MontgomeryRepr`'s docs (a `[...](self)` link that resolved to a
  private item is removed), surfaced by `cargo doc -D warnings`.
- `UBig::nth_root` / `IBig::nth_root` (and `cbrt`) of `0` returned `1` instead of `0`: the `bits <= n`
  shortcut fired for the zero input (bit length 0). Found by the new `fuzz/` `rug::Integer` oracle.

### Change
- **(breaking)** `IBig`'s serde non-human-readable format switched from the custom byte-length-parity encoding to standard two's complement little-endian bytes (matching [`IBig::to_le_bytes`]), for interop robustness. Previously serialized data is not compatible.
- **(breaking)** `UBig::in_radix` and `IBig::in_radix` now take `radix: u8` (was `u32`); the internal `Digit` type alias is now `u8`. `from_str_with_radix_prefix` / `from_str_with_radix_default` now expose the detected/default radix as `u8` (was `u32`). `from_str_radix` keeps its `u32` argument for `std` parity.

### Improve
- Documented the previously-undocumented public items on `ConstDivisor` and the `IntoRing`/
  `IntoMontgomeryRing` traits, and enabled `#![deny(missing_docs)]` together with
  `clippy::dbg_macro`, `clippy::undocumented_unsafe_blocks`, and `clippy::let_underscore_must_use`
  as crate-level denies (resolving the `v0.5` lint TODOs in `lib.rs`).
- Migrated the verbose `UBig`/`IBig` type prose (construction, parsing/printing, memory layout) out
  of the rustdoc and into the user guide, leaving a concise summary plus a guide link (resolving the
  `TODO(v0.5)` in `ubig.rs`). The runnable `# Examples` are kept verbatim.

## 0.4.3

### Add
- NTT-based multiplication using Proth primes (`K·2^N + 1`) combined via Garner CRT, with 64-bit transform coefficients. Enabled on both 64-bit and 32-bit `Word` targets; activates above ~4 000 words (~256 kbits). Auto-selects `K_eff = 2` primes when headroom allows.
- Asymmetric NTT: when one operand is much larger than the other, the shorter operand is forward-transformed once and reused across chunks.
- `monty` module: Montgomery modular arithmetic for odd moduli. `MontgomeryRepr` (precomputed constants) and `Montgomery` (values in Montgomery form) support multiplication, squaring, addition, subtraction, negation, doubling, exponentiation, and inversion.
- Specialized squaring paths for Karatsuba, Toom-Cook-3, and NTT (recursive squarings instead of multiplications / a single forward transform), with separately tunable thresholds.
- `UBig::from_u64` and `IBig::from_i64` const constructors (on 32-bit and 64-bit targets).
- Optional `rand_v09` (rand 0.9, MSRV 1.63) and `rand_v010` (rand 0.10, MSRV 1.85) features mirroring `rand_v08`. The default `rand` feature still maps to `rand_v08`.
- The random-integer distributions (`UniformBits`, `UniformBelow`, `UniformUBig`, `UniformIBig`) and their sampling now live once in the version-agnostic `dashu_int::rand` module, which exposes a `BitRng` trait and `bridge_v08` / `bridge_v09` / `bridge_v010` constructors. The per-version modules are now private trait bindings.

### Improve
- Basecase (schoolbook) multiplication and squaring now use a double-word addmul inner kernel, roughly halving accumulator memory traffic; on x86-64 with `std` it dispatches to a BMI2 build lowered to `mulx`.
- Addition and subtraction carry/borrow propagation now uses `Word` instead of `bool`, eliminating conversions in the inner loops.
- Lowered the Karatsuba→Toom-3 multiplication threshold from 192 to 96 words (~6 000 bits instead of ~12 000 bits).
- `UBig::nth_root` for large composite `n` decomposes into a chain of smaller roots via small-prime factor reduction, avoiding the prohibitively expensive Newton term.
- Integer logarithm for very large values uses power-sequence decomposition instead of iterative single-step multiplication.
- Non-power-of-2 radix formatting preallocates its conversion buffers instead of growing them incrementally, and optimizes single-digit writes.
- Multiplication, squaring, and division thresholds can be overridden at runtime via `DASHU_THRESHOLD_*` environment variables (requires `tuning` feature): `DASHU_THRESHOLD_{SIMPLE,KARATSUBA,NTT}_MUL`, `DASHU_THRESHOLD_{SIMPLE,KARATSUBA,NTT}_SQR`, and `DASHU_THRESHOLD_SIMPLE_DIV`.

### Fix
- Fix modular exponentiation and `Reduced::sqr` under-allocating scratch for squaring, which could exhaust the scratch allocator mid-recursion for moduli in the Karatsuba band.
- Fix a panic in the extended GCD when one operand divides the other.
- Fix `IBig::{to_le_bytes, to_be_bytes}` for negative powers of two.
- Fix `IBig >> n` (shift by `n >= bit length`) on `DoubleWord`-magnitude values.
- Fix the 32-bit `Word` build: the NTT pack code, test literals, and unused-import warnings on targets where the NTT arm is compiled out.

## 0.4.2

- Add `UBig::ones`.
- Add `IBig::as_ubig`.
- Add `UBig::from_chunks` and `UBig::to_chunks`.
- Implement `TryFrom<UBig>` and `TryFrom<IBig>` for `f32`/`f64`.
- Implement `IBig::{from_le_bytes, from_be_bytes}` and `IBig::{to_le_bytes, to_be_bytes}`.
- The alterative `Debug` output of `UBig` and `IBig` will include `(digits: x, bits: y)` instead of `(x digits, y bits)`.
- Implement bit operations (`BitAnd`, `BitOr`, `BitXor`) between `UBig` and `IBig`, and between `IBig` and unsigned primitive integers.
- Fix a bug in `UBig::split_bits` and `UBig::clear_high_bits`.
- Reduce unsafe code ([#52](https://github.com/cmpute/dashu/pull/52) thanks to @eduardosm).
- Fix `words_to_chunks` panic on 32-bit `Word` targets. ([#63](https://github.com/cmpute/dashu/pull/63)).
- FIx bugs in `to_f64` and `sqrt_rem_large` ([#64](https://github.com/cmpute/dashu/pull/64)).
- Bump MSRV from 1.61 to 1.68.

## 0.4.1

- Implement `AbsEq` and `AbsOrd` for `UBig` and `IBig`.
- Add `UBig::from_static_words` and `IBig::from_static_words` (both Rust 1.64+) to support the `static_ubig!` and `static_ibig!` macros.
- Add `is_multiple_of` and `is_multiple_of_const` (Rust 1.64+) for `UBig`/`IBig`
- Constify `trailing_zeros` and `trailing_ones` of `UBig`/`IBig` (Rust 1.64+).
- `IBig::trailing_ones` bug fixed.

## 0.4.0

### Add

- Add a `ConstDivisor` type that supports faster division when you have an invariant number as the divisor.
- Add `as_ibig` method to `UBig`.
- Implement `num_order::NumOrd` trait between `UBig` and `IBig`
- Implement `num_modular::Reducer` trait for `ConstDivisor`

### Change

- The serialization format with `serde` for `UBig` and `IBig` has been changed. Now both types will be serialize as a sequence of little-endian bytes.
- Now feature `num-traits` and `rand` are not enabled by default, feature `num-order` is enabled instead.
- The `IntoModule` trait is refactored into the `IntoRing` trait, which has an additional type parameter for the ring. This is used for potential Montgomery implementation in future.
- The `IntoRing` trait is no longer implemented for reference types `&UBig` and `&IBig` to make the copying explicit.
- The `Modulo` type is renamed to `Reduced` to prevent confusion.
- `From<&UBig>` implementation for `IBig` and `TryFrom<&IBig>` for `UBig` are removed to prevent implicit cloning.
- `BitAnd` for `UBig` and other primitive integer types now will always return the result with primitive integer type.

### Remove

- The comparison traits `PartialOrd` and `PartialEq` are no longer implemented between `UBig` and `IBig`. Use `num_order::NumOrd` instead.

## 0.3.1

- Add struct `crate::rand::UniformBits` for generating random integers with given bit lenght limit.
- Add `count_ones()` and `count_zeros()` for `UBig`
- Add `cubic()` for `UBig` and `IBig`
- Add `rand_v08` and `num-traits_v02` feature flags to prevent breaking changes due to dependency updates in future 

## 0.3.0

### Add

- Implement `Gcd::gcd` and `ExtendedGcd::gcd_ext` between `UBig` and `IBig`
- Implement `DivRem::div_rem` between `UBig` and `IBig`
- Implement `dashu_base::BitTest` for `IBig`
- Implement `Div` and `DivAssign` for `Modulo`
- Add `trailing_ones` for `UBig` and `IBig`
- Implement `TryFrom<f32>` and `TryFrom<f64>` for `UBig` and `IBig`
- Implement `num_order::{NumOrd<f32>, NumOrd<f64>` for `UBig` and `IBig`

### Change

- `sqrt_rem` is only exposed through the `dashu_base::RootRem` trait now.
- `abs_cmp` is only exposed throught the `dashu_base::AbsCmp` trait now.
- `abs_eq` is only exposed throught the `dashu_base::AbsEq` trait now.
- `bit_len` and `bit` are only exposed throught the `dashu_base::BitTest` trait now.
- `Modulo::inv` now takes the reference of a `Modulo`.
- `to_le_bytes` and `to_be_bytes` now return a boxed array `Box<[u8]>` instead of a `Vec<u8>`
- `IBig::square()` now returns `UBig` instead of `IBig`

### Remove

- `error::{OutOfBoundsError, ParseError}` are removed, related error types are added to `dashu-base`
- `PartialOrd` and `PartialEq` is not implemented for primitive integers any more. Please use `num_order::NumOrd`
  for comparison. (See [`num-bigint`#150](https://github.com/rust-num/num-bigint/issues/150))
- `num-integer` feature is not enabled by default now.

## 0.2.1

- Add `sqrt`, `sqrt_rem`, `nth_root` for `UBig` and `IBig`
- Implement `core::iter::{Sum, Product}` for `UBig` and `IBig`
- Implement `num_traits::{Euclid, ToPrimitive, FromPrimitive}` for `UBig` and `IBig`
- Implement `num_integer::{Integer, Roots}` for `UBig` and `IBig`
- Implement `num_order::{NumHash, NumOrd}` for `UBig` and `IBig`
- Implement `zeroize::Zeroize` for `UBig`, `IBig` and internal types
- `serde` se/derialization now supports the `is_human_readable()` flag

## 0.2.0

### Add

- Expose the `Sign` enum and related operations with `UBig` and `IBig`
- Expose `DoubleWord` for easier operation with `Word`
- Add a public API `as_words` and `as_sign_words` to access internal representation of `UBig` and `IBig` respectively.
- Add const constructors `from_word`, `from_dword` and a direct constructor `from_words` for `UBig`.
- Add a const constructor `from_parts_const` and a director constructor `from_parts` for `IBig`
- Add `split_bits` and `clear_high_bits` for `UBig`.
- Add `remove` for `UBig`
- Add `abs_cmp`, `abs_eq` for `IBig`.
- Implement `Mul` between `Sign` and `UBig`/`IBig`.
- Implement `DivRemAssign` for `UBig` and `IBig`, and `DivRemAssign` is re-exported in the `ops` module.
- Implement integer logarithm `ilog` and approximated bounds of base 2 logarithm `log2_bounds`.

### Remove
- Remove `ubig!` and `ibig!` macros from the crate, more powerful versions of them will be included in a separate `dashu-macro` crate.

### Change

- Function `zero()`, `one()`, `neg_one()` are changed to associated constants `ZERO`, `ONE`, `NEG_ONE`.
- Function `gcd()` and `extended_gcd()` of `UBig` and `IBig` are changed to be associated functions of `Gcd` and `ExtendedGCD`.
- Parsing a string with unsupported radix will now return an Err instead of `panic!`.
- `from_str_with_radix_prefix` now also return the radix.
- Due to the requirement of `dashu-float`, the MSRV is now 1.61. Rust versions from 1.57 to 1.60 are still working for `dashu-int` in this version, but it won't be ensured in future releases.

### Improve
- Parsing integers from string support underscore separater.
- Improve speed for power function `pow()`

## 0.1.1

- Implemented modular inverse for the `Modulo` type.
- Implemented `gcd` and `extended_gcd` for `UBig` and `IBig`.

## 0.1.0

The code for big integer is ported from `ibig @ 0.3.5` with modifications stated in the [NOTICE](./NOTICE.md), the current MSRV for `dashu-int` is 1.57.
