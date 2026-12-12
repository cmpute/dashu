# Changelog

## Unreleased

### Add
- `monty::Montgomery8x`: a batched Montgomery type holding eight independent residues of one
  ring (one per AVX-512 lane), driven by one operation per batch — `reduce8`/`one8` to enter the ring,
  `mul`/`sqr`/`pow` in place, `residues` to leave it. The backend behind the experimental
  `simd` feature runs a column-wise Montgomery multiplication with the reduction fused into
  the column sweep over radix-2^52 limb-major SoA lanes (zero cross-lane shuffles: the SIMD
  dimension runs across the eight independent values, never across the limbs of one value), plus
  a masked MSB ladder that shares one instruction stream across eight independent exponents. Each
  modular multiplication costs `4*S^2 + S` IFMA instructions for all eight lanes (`3*S^2 + 2S` for
  squarings), the CIOS minimum. Measured end-to-end on the reference IFMA hardware (Xeon 6462C,
  batched powm with full-size independent exponents vs eight scalar `Montgomery::pow` calls):
  2.5x at 413 bits, 2.8x at 517, 2.4x at 1037 and 1.6x at 2077 bits (the ring radix constants are
  precomputed once at ring construction and shared read-only by every batch). The type is always
  compiled: without the feature, without the `avx512ifma`/`avx512f` target features enabled at
  build time, or outside the unrolled limb shapes (about 155..=2077-bit moduli) every batch
  transparently runs eight scalar lanes with identical results. Requires Rust >= 1.89 for the SIMD
  path; the ISA selection is fixed at build time from the enabled target features (`avx512ifma` +
  `avx512f`) — such binaries require an IFMA-capable CPU, and baseline builds keep the SIMD path
  inert.
- Experimental `simd` feature — FMA-NTT backend: a single-threaded multiplication/squaring backend for 64-bit
  words that runs two radix-2 NTTs over Proth primes near 2⁵⁰ with the modular arithmetic
  performed exactly on `f64` lanes (fused multiply-add, eight lanes at a time via `wide::f64x8`).
  Digit packing and the coefficient write-back are shared with the existing integer
  NTT; the two-prime Garner reconstruction, the shape planner and the scratch budget are new. The
  backend requires Rust ≥ 1.89 (the `wide` dependency, pinned to exactly 1.7.1 because a later
  snapshot miscompiles under bare `avx512f` targets — a downstream crate needing a different
  `wide` 1.x patch will conflict) and compiles only for targets whose
  `f64::mul_add` is genuinely fused — x86 with the `fma` feature (e.g. `-C target-cpu=native`)
  and aarch64 (NEON). `wide`'s generic `mul_add` fallback is an unfused `(a * b) + c`, whose
  double rounding would break the mulmod error budget, so on other targets the feature is a
  no-op and the integer ladder handles every product unchanged.
  The dispatch enables it inside shape windows measured end-to-end on Apple M1 (NEON, native
  codegen, including a vectorized twiddle generator, interleaved dual-operand butterfly sweeps
  and a lane-arithmetic Garner reconstruction): products above the Toom-4x2 band (2.5:1 to just
  under 3:1) with a moderately-filled transform from 700 words of the smaller operand (24-40%
  faster than the chunked Toom-4 tier they replace), band products from 1300 words even with a
  low-utilization transform (11-37%), and balanced near-full-transform products from 1300 words
  and squares from 1340 words (17-34% faster than the Toom-4/NTT tiers; above 4000 words the
  backend also beats the integer NTT by 16-17%). Everything outside the windows measured slower
  and stays on the existing dispatch; the balanced/squaring thresholds are floored above the
  Toom recursion children (the 1300-word default lands at 1335 words after the clamp, the
  squaring default at 1340), and all three can be re-tuned per machine via
  `DASHU_THRESHOLD_FMA_NTT_MUL` / `DASHU_THRESHOLD_FMA_NTT_BALANCED` / `DASHU_THRESHOLD_FMA_NTT_SQR`.
  The forward transform now runs as a Gentleman-Sande decimation-in-frequency sweep and the
  inverse as a Cooley-Tukey decimation-in-time sweep, so their bit-reversed orders cancel around
  the pointwise product and the pipeline runs no explicit bit-reversal pass (another 28-30% off
  the transform-heavy shapes; it also exposed and fixed a latent twiddle-table state dependency
  where the first stage relied on a previous stage having written W[0] = 1).
  Mixed-radix transform lengths `3 * 2^k` (both primes carry the factor 3 in `p - 1`) remove
  most transform-length doublings: the planner enumerates `{2^j} ∪ {3·2^j}` and scores both
  families, so shapes that previously straddled a length cliff (up to 87% wasted transform)
  now pick a 1.5x-granular length. The radix-3 stage needs an order-3 root per prime (banked
  alongside the order-2^32 roots); mixed lengths carry a higher utilization floor (13/16) in
  the multiplication window, while the squaring window keeps 7/10 and measured the FMA engine
  ahead of its ladder replacement on every admitted mixed shape.
  A chunked pipeline for heavily unbalanced products (the short operand's spectra transformed
  once per prime and reused across the long operand's chunks) is enabled from 1000 words of the
  smaller operand. Its planner chooses the transform length and the chunk size jointly (the
  widest feasible digit width, then the best of the fixed, full-capacity and aligned no-tail
  chunkings per candidate length, scored by chunk-transform butterflies plus a calibrated tail
  estimate) instead of inheriting the integer NTT's fixed chunking, and its per-stage twiddle
  tables are built once per call instead of per transform. With that, the chunked backend beats
  the previous dispatch end to end on 19 of 20 measured shapes (short side 1000-8000 words,
  ratios 3:1 to 20:1, by 3-68%); the one measured loss (4:1 with a short side above the
  Toom-4x2 band, where the integer NTT's per-shape 48-bit packing fits the same transform
  length in fewer coefficients) is excluded from the window. The threshold is tunable via
  `DASHU_THRESHOLD_FMA_NTT_CHUNKED`. A three-prime variant (third and fourth Proth primes
  banked with full root/CRT constants, 150/200-bit capacity) was implemented and benchmarked
  for the balanced regime: at the length-cliff shapes where its half-length transform applies,
  the integer NTT running the same three primes measured 7-8% faster, so it is not selected;
  the k-parameterized pipeline and the three-prime Garner remain banked (the scalar
  reconstruction is covered by unit tests; the lane write-back has no pipeline wiring yet).
  The scratch budgets that reserve once for a loop's largest square (the root and power
  recursions square at decreasing sizes; the modular loops trim leading zero words) consume
  the squaring budget through a monotone range bound
  (`sqr::memory_requirement_envelope`), so tuned thresholds cannot under-reserve their loops.
- Experimental `simd` feature — IFMA-NTT backend: a single-threaded multiplication/squaring backend for x86-64
  64-bit words that runs two NTTs (radix-2, plus a radix-3 stage for the mixed `3 * 2^k`
  transform lengths) over the same two Proth primes near 2⁵⁰ as the
  `fma-ntt` backend, with the modular arithmetic performed on the `VPMADD52LUQ/HUQ` (AVX-IFMA)
  lane kernels: 52-bit operand truncation, twiddle factors held in the Montgomery domain so
  they act on plain values through the same kernel, and the pointwise stage through a
  subtraction-form Montgomery reduction, all over the ring base 2⁵² with canonical residues
  throughout (no lazy reduction). The kernels are compiled for both instruction encodings —
  VEX.256 (`avxifma`) and EVEX.512 (`avx512ifma`), four or eight 64-bit lanes per vector
  (the ymm-width EVEX encoding is skipped on purpose: every `avx512ifma` processor also
  implements `avx512f`, so the 512-bit path always wins the selection) — and the selection is
  fixed at build time from the enabled target features, mirroring the crate's other SIMD
  backends: builds compiled with `avx512ifma` + `avx512f` (or `avxifma` + `avx2` for the VEX.256
  path) route to the engine and require an IFMA-capable CPU at runtime, while baseline builds
  keep the backend inert and the dispatch falls through unchanged. Inside the balanced windows
  the engine is consulted before the FMA-NTT in builds that enable both. The transform lengths
  come from the families `{2^j}` and `{3 * 2^k}` — a radix-3 stage over the three contiguous
  sub-transforms serves the mixed family, lifting shapes that used to sit below the
  utilization floors over them (a 1900-word square: 66% of len 8192 → 88% of len 6144; the
  1000x6000 product: 62% of len 16384 → 83% of len 12288, now inside the single-shot window)
  and cutting transform points ~25% whenever `t` lands in the lower half of a length doubling.
  Measured on the reference IFMA hardware: at 2048 words the engine is now 40% ahead of the
  Toom-4 tier it replaces (was 12% over the integer NTT); at 2896 and 4000 words 35-56%
  ahead of the tiers it newly claims; at 8192/16384 words it ties the chunked FMA-NTT while
  staying 2-3x ahead of the integer tiers. The backend requires
  Rust ≥ 1.89 (the intrinsics stabilized there; the default build keeps the crate's 1.68 MSRV)
  and, like `fma-ntt`, has no dependencies. The pipeline packs `40..=45`-bit digits directly
  into the transform arrays, transforms both spectra per prime as a Gentleman-Sande DIF /
  Cooley-Tukey DIT pair whose bit-reversed orders cancel around the pointwise product, removes
  the single scaling factor (`R * len⁻¹`, always the exact power of two `2^(52 − log₂len)`
  reduced below `p`) with one Shoup pass over the first `t` coefficients, and reconstructs the
  convolution by two-prime Garner written back at the digit bit offsets with carry ripple
  (shared `add_shifted_bits` primitive); squaring transforms one operand only. This first
  version produces pure power-of-two transform lengths only (no radix-3 stage yet) and runs
  the two prime passes sequentially in one scratch block of `(la + lb) + t + 2.5·len + 64` words
  (`+ t + 1.5·len + 64` for squares). The twiddle factors are stored in Montgomery form and
  every per-stage table is generated through the IFMA kernel itself in blocked vector steps
  (a `W`-entry mini-vector of seed powers times a scalar chain of block bases) — no exact
  division anywhere on the pipeline; the cold per-stage seeds and the two scaling constants
  come from `num_modular`'s `powm`/`mulm`/`invm`. The shape windows mirror the FMA-NTT's
  measured ones (utilization floors 5/8 multiplication, 7/10 squaring, the same Toom-4x2 band
  exclusion, thresholds floored above the Toom recursion children exactly like the FMA ones).
  Balanced multiplication and squaring are enabled from 2048 words of the smaller operand,
  where the crossover bench on the reference IFMA hardware (Xeon 6462C, EVEX.512 path;
  interleaved best-of-5, every engine alternating one run per round so shared-machine
  drift cannot skew the columns) measured continuous end-to-end wins over the previous
  dispatch —
  multiplication 2048 words: 12% over the integer NTT, 2500-32000 words: 21-48% (32000 words
  8.35ms vs 15.93ms); squaring 2048 words: 36%, 2500-32000 words: 42-51% (32000 words 5.70ms
  vs 11.55ms). Head to head against the FMA-NTT engine on the same machine (both forced,
  window predicates aside), the IFMA lanes win at every measured shape: multiplication
  15-26% (2800 words 0.53ms vs 0.72ms, 32000 words 8.35ms vs 10.42ms), squaring 14-27%
  (2800 words 0.39ms vs 0.51ms, 32000 words 5.70ms vs 7.66ms) — so on IFMA-capable hardware
  the tier consults this engine before the FMA-NTT inside the balanced windows —
  while everything below measured slower and stays on the ladder (the
  utilization floors keep the losing just-below-cliff shapes out; the one non-continuous
  1340-word point stays out too). The asymmetry regimes are routed to this engine as
  well, on measured windows: the above-band stretch (2.5:1 to just under 3:1) and the
  chunked territory (ratio >= 3) up to a measured 20:1 bound, from a 1000-word short
  side (`THRESHOLD_IFMA_NTT_MUL`), all at the 5/8 utilization floor — the raw
  single-shot engine measured ahead of both chunked pipelines across the whole window
  (3:1: +4-9%; 4:1: +28-42% — 4000x16000 2.04ms vs the chunked FMA-NTT's 3.50ms;
  10:1: +31-39%; 20:1: +20-28%), while its two measured losses are excluded
  structurally: the 1000x6000 transform-length cliff by the utilization floor (the
  chunked pipelines' adaptive chunking exists precisely for those), and the extreme
  ratios by the 20:1 bound (at 50:1 the chunked FMA-NTT measured 26% ahead, and its
  advantage grows with the ratio as the single-shot working set outgrows the cache —
  the chunked engines keep serving beyond the bound; a chunked IFMA pipeline remains
  the identified niche follow-up). The Toom-4x2 band (1.5:1-2.5:1) keeps its current
  engine: the measured verdict is mixed (Toom-4x2 ahead at 2:1 with a 1000-word short
  side, the IFMA engine ahead by 22-43% from a 2000-word short side — enabling it
  there needs a short-side floor of its own). All windows are re-tunable per machine
  via `DASHU_THRESHOLD_IFMA_NTT_MUL` / `DASHU_THRESHOLD_IFMA_NTT_BALANCED` /
  `DASHU_THRESHOLD_IFMA_NTT_SQR`, and `crossover_ifma_ntt_asymmetric` is the
  measurement bench for the asymmetric regimes (interleaved timing, like the balanced
  bench). The exact per-plan scratch budget and the monotone envelope
  participate in the same dispatch/budget/envelope agreement the other engines are held to,
  with the ISA detection and the threshold floors gating the envelope terms so non-engaged
  configurations do not over-reserve.
- The `ifma-ntt` backend grows the chunked pipeline for heavily unbalanced
  products (ratio >= 3) that the single-shot windows exclude: the
  transform-length cliffs (1000x6000, where one big convolution lands at 62%
  utilization and measured -5%) and the extreme ratios beyond the measured
  20:1 bound (at 50:1 the chunked FMA-NTT measured 26% ahead of the
  single-shot IFMA engine, growing with the ratio as its working set
  outgrows the cache). Mirroring the chunked FMA-NTT's structure: the short
  operand's spectra transformed once per prime and reused across every
  chunk, persistent per-prime stage twiddle tables built once per call
  through the IFMA kernel (still no exact division anywhere), and the
  adaptive planner choosing the chunk size and transform length jointly
  from three chunkings (integer scheme, full capacity, aligned no-tail)
  scored by butterfly counts plus a calibrated tail re-dispatch cost —
  power-of-two lengths only in this first version. The window takes the
  same shapes the chunked FMA-NTT did (short side >= 1000 words, ratio >= 3,
  its 4:1-5:1 hole mirrored until measured) and consults before the chunked
  FMA-NTT in the tier, with the exact chunked budget and envelope wired
  through the same dispatch/budget/envelope agreement.
- Implement `num_modular::ModularSymbols` (`checked_legendre`, `checked_jacobi`, `kronecker`)
  for `IBig` with both `&IBig` and `&UBig` moduli.
- `MontgomeryRepr::lucas_uv(p: i32, q: i32, k: &UBig)` computes `(U_k, V_k, Q^k)` of a Lucas
  sequence modulo the ring's modulus in Montgomery form. When the discriminant `D = P² − 4Q` is a
  unit modulo the modulus it runs a V-chain over consecutive `V`-terms (with `Q^k` tracked
  without squaring for `Q ∈ {-1, 0, 1}`, plain scalar multiplication for general `P` and `Q`,
  fused product-minus-subtrahend reduction, and a single scratch allocation reused across the
  whole loop) and recovers `U_k` from `D⁻¹`; otherwise it falls back to the `(U, V)` ladder with
  in-place halving. Single- and double-word rings do not allocate, and multi-word rings make a
  fixed four allocations regardless of the index. On a Selfridge strong-Lucas corpus it is 2.7×
  faster than the value-API ladder at 128 bits, 3.0× at 256, 2.3× at 512, 2.5× at 1024, 1.9× at
  2048 and 2.0× at 4096.
- `ConstDivisor::new_with_full_preinv`: a divisor that additionally stores a divisor-sized
  reciprocal, making `%`, `div_rem` and `reduce` substantially faster when the dividend is
  at least twice as long as the divisor (batch trial division, remainder trees, ECPP-style
  primality proving). A long dividend is reduced one divisor-length block at a time with two
  multiplications per block instead of a divide-and-conquer recursion of twice the cost: on
  a 64-bit x86 machine, reducing 48 Mbit by a 4 Mbit modulus drops from 1.79 s to 0.94 s,
  16 Mbit by 4 Mbit from 0.49 s to 0.26 s, and 48 Mbit by 1.2 Mbit from 1.36 s to 0.91 s.
  Construction costs one extra division at twice the divisor's length (~168 ms at 4 Mbit)
  and the reciprocal adds one word per divisor word; divisors made with plain
  `ConstDivisor::new` behave exactly as before. ([#147])

### Change
- The x86-64 schoolbook `mulx` kernel is now gated at build time instead of runtime: builds
  with the `bmi2` target feature enabled (e.g. `-C target-cpu=native` or
  `RUSTFLAGS=-C target-feature=+bmi2`) keep the `mulx` lowering, baseline builds run the same
  arithmetic with plain `mul`. The crate no longer probes the CPU at runtime anywhere; all
  SIMD/ISA dispatch is fixed at build time from the enabled target features (see the `simd`
  feature entry above).
- The experimental SIMD backends (`fma-ntt`, `ifma-ntt`, and the `Montgomery8x` arithmetic)
  are now enabled by a single `simd` feature instead of three separate ones; enabling it
  raises the build's effective MSRV to Rust 1.89, and which engine (FMA vs IFMA) and ISA
  variant runs is fixed at build time from the enabled target features: baseline builds keep
  every SIMD engine inert, while builds compiled with `avx512ifma` + `avx512f` (or `avxifma` +
  `avx2` for the VEX.256 IFMA path, or `fma`/NEON for the FMA-NTT) route to the corresponding
  engine and require a matching CPU at runtime.
- Large Montgomery rings (`MontgomeryRepr` with multi-word moduli) reduce with a mul_low-based REDC
  instead of the quadratic fused per-limb loop above a threshold of 640 words (tunable via
  `DASHU_THRESHOLD_REDC_MUL_LOW` under the `tuning` feature; below it the fused loop is unchanged).
  The ring precomputes the full-width constant `-m^{-1} mod 2^(WORD_BITS·s)` by Hensel doubling;
  each reduction then cancels the low half of the product with one exact low-window
  multiplication (`high::mul_low`), recovers the reduced value from one full product (the carry
  of the cancellation is `[low half ≠ 0]`, known without reading it back), and canonicalizes as
  before — so the reduction rides the same subquadratic multiplication dispatches as the operand
  product. End-to-end ring multiplications measure 1.8× at 1k words (65k bits), 2.4× at 2k words,
  7.5× at 16k words and ~37× at 64k words (4M-bit moduli: 3.48s → 95ms); squarings are similar
  (2.8s → 81ms at 4M bits). Memory budgets grow accordingly, only on the rings whose size selects
  the route (scratch for the two products); smaller rings are unchanged. When
  the products dispatch to the transform kernels, `MontgomeryRepr::new_with_spectra` additionally
  caches the two fixed multipliers' forward spectra in the ring (see the `### Add` entry above). The same packing
  serves the constant-divisor block kernel: `ConstDivisor::new_with_full_preinv` caches the
  divisor's and the reciprocal's spectra once per divisor instead of re-preparing them for every
  reduction, roughly halving the transform count of reductions whose dividend spans only a couple
  of blocks — the shape every `a·b mod d` reduction takes (a 4M-bit divisor reducing its own
  2-block dividend measures 1.4×; dividends spanning many blocks already amortized the per-call
  preparation and stay unchanged).
- Mark `Repr::drop` as `#[inline]` so inline-sized `UBig`/`IBig` temporaries eliminate cross-crate
  drop calls.
- Specialize `Rem`, `DivRem`, and `DivRemAssign` with primitive divisors on `UBig` and `IBig` to
  dispatch directly to word/double-word kernels without constructing intermediate `UBig`/`IBig`
  values or `TryFrom` checks, and add a single-word fast path for inline dividends.
- Behavior-preserving refactors of the multiplication internals ahead of the `fma-ntt` backend:
  the NTT coefficient packing is generic over a `PackedCoeff` element trait (the integer lane
  types are unchanged, `f64` is added), digit write-back goes through the shared
  `add_shifted_bits` helper, the chunk-split helper takes `FnMut` closures, and squaring
  dispatches through the same `mul::transform` engine tier as multiplication.

### Fix
- `UBig::checked_legendre` now returns `None` for `n <= 1` and even composites `n >= 4` (avoiding
  an underflow panic on `n = 0`) and returns `Some(0)` / `Some(1)` by parity for `n = 2`.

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
