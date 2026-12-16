# Changelog

## Unreleased

### Internal
- Represent each FMA-NTT digit width and reconstruction scheme together.
  The two whole-word pipelines now have distinct plans even at the same width.
- Split FMA-NTT planning, selection, cost estimation, scratch layout,
  digit packing, reconstruction and chunk execution into focused modules.
  Multiplication and squaring share one operation type.
- Separate FMA-NTT benchmarks, experimental chunked pipelines and
  private correctness tests from the production kernels.

### Fixed
- Document the reciprocal preparation threshold, block size and cost.
  The examples now exercise the 64-bit preparation path.
- Correct the quotient-error proof for biased FMA butterfly inputs and
  exercise the full input range against integer remainders on all eight primes.
- Cover the last Toom square before the SS threshold and the four-prime
  whole-word FMA-NTT fallback in scratch bounds. Chunked products reuse
  their spectrum storage for the tail and reserve only reachable chunk sizes.
- Keep the cyclic product parameters of a prepared divisor across SS tuning
  changes and exclude zero padding when folding wide residues. This fixes
  incorrect remainders and a slice panic with `DASHU_SS_FORCE`.
- Budget both products of a short final reciprocal-division block. A shorter
  quotient estimate can select a larger FMA-NTT and exhaust the scratch
  space of `ConstDivisor::new_with_reciprocal`.
- With the FMA-NTT engine, a product in the Toom-4x2 band (1.5:1 to
  2.5:1) past the band kernel's edge could fall through every window of
  the transform tier and land on the Toom-4 ladder, whose recursion never
  reaches a transform: the two-prime planner's widest feasible width
  under its fill floors, the eight-prime pipeline past its capacity, and
  the three- and four-prime windows exempting the band. Every 2:1 shape
  with a power-of-two short side of 262144 words or more is such a shape
  (it fills exactly 0.800 of its mixed length, under the two-prime
  window's 13/16); on Ryzen 5 7535U, 524288x262144 words measured 812 ms
  against 80 ms through the three-prime pipeline, and 2000000x1000000
  5549 ms against 352 ms. Where no window admits such a shape, the
  cheaper of the three- and four-prime plans (each behind its own
  window's floor) now fills in; no shape a window admits changes route.
- The two-prime chunked pipeline's tail re-dispatch estimate weighted a
  tail's fresh multiply at a flat 5/2 per-butterfly surcharge, which is
  right for tails that re-enter the sub-transform ladder but underpriced
  transform-tier tails 1.5-3.5x (measured directly on tail-sized
  multiplies). Large heavily-unbalanced shapes consequently planned one
  oversized chunk plus a misaligned tail where whole-divisor alignments
  were far faster: 108000x24000 words measured 42.5 ms through a
  62016-word chunk plus a 45984-word tail against 20.3 ms through three
  aligned 36000-word chunks (-52%), and 96000x24000 (-30%),
  84000x12000 (-36%) and 48000x12000 (-21%) similar. The weight is now
  two-tier: tails at or above the transform tier's floor (whichever of
  the FMA-NTT/SS thresholds gates the build) carry 7/2, ladder tails
  keep 5/2 (the calibrated 600x100 reference shape still prefers its
  chunk+tail plan, by 14%). The calibrated 20-shape chunked matrix
  plans are unchanged.
- The FMA-NTT's `pack92` could emit non-canonical residues: the low 50
  bits of a 92-bit slice are whole-word-sourced and can already reach `p`
  (up to ~2.4e-4 of digits on the second prime), and the sum with the
  unreduced high-half remainder reaches `~2.06p` — past what the single
  trailing conditional subtraction canonicalizes. The low half is reduced
  first, keeping the post-add sum under `2p`; the deterministic
  counterexample (high half `p / d`, low half `2^50 - 1`) is pinned by a
  unit test alongside a random sweep against the per-digit oracle.
- The FMA-NTT's `pack64` could emit non-canonical residues: the double
  fold's second pass lands in `[p, 2p)` for a sliver of words — the high
  half at the top of a length window, or a whole-word digit whose low 50
  bits already reach `p` (measured rate ~1e-5 per word on the second
  prime) — and the DIF butterflies' biased difference then goes negative
  on such an input. The second fold's result now takes one conditional
  subtraction (its `[0, 2p)` bound covers every prime in the set),
  matching `pack92`'s reducer.
- `to_string` in base 10 extracts two digits per division via a pair table in
  the medium/large formatting paths (was one serial division per digit), and
  the schoolbook division's multiply-subtract kernel uses a wrap-around
  borrow chain instead of a double-word offset-carry chain.
- `UBig::checked_legendre` now returns `None` for `n <= 1` and even composites `n >= 4` (avoiding
  an underflow panic on `n = 0`) and returns `Some(0)` / `Some(1)` by parity for `n = 2`.
- The scratch budgets of the windowed product kernels (`mul_high` / `mul_low`) cover the SS
  pipeline that a product against a prepared spectrum actually runs — the per-block products
  of the constant-divisor block reduction and of the mul_low-based Montgomery reduction. They
  priced it with the budget of a product of the window's short side by itself (the same call
  twice over), which is the prepared pipeline's budget only by chance: that pipeline
  transforms the longer side, under the longer side's parameters. The plain `high::mul_high` /
  `high::mul_low` keep their own, smaller budgets.
- The intra-doc links of the SS FFT backend's module doc, of the squaring entry's and of the
  Toom-4x2 budget resolve again, so `cargo doc` passes with `-D warnings`.
- The `no_std` FMA-NTT test build (`--no-default-features --features fma-ntt
  --tests`, the aarch64 cross-check) compiles again: a coefficient-bound
  test carried a stray debug `println!`, and four probe-only helpers of
  the `#[ignore]`d `std`-gated crossover tests turned into dead-code
  errors there. The print is removed and the helpers are gated on `std`
  like the tests that use them.

### Add
- The radix formatter splits its chunks through prepared reciprocals
  (`div::barrett`). Formatting a large number in a non-power-of-two radix
  divides it by powers of the radix down a binary tree of chunks, and the
  regular division recurses for every quotient block of every one of those
  divisions, afresh each time. Each power the chunks are divided by now
  gets one truncated reciprocal per conversion, and a division through it
  is a fixed chain of multiplications: every quotient block is estimated
  from the top of the partial remainder times the reciprocal, the
  estimate's product with the power is subtracted, and a few conditional
  subtractions recover what the estimate left out. The reciprocal is sized
  by the quotient (half its length), so a block costs two products of
  half-length operands and one of a block by the power; where the
  multiplication backend has a cyclic product, the last one runs modulo
  `2^(W·wrap) − 1` at about the width of the power — the SS engine's
  transform is already cyclic, only its input twist makes it negacyclic, so
  `mul::ss::mul_wrapped` drops the twist and folds the recovered
  coefficients (`WRAPPED_PRODUCTS`; the FMA-NTT build keeps whole
  products). Every power of the radix from
  `THRESHOLD_BARRETT_SPLIT_DEFAULT` (2000 words with 64-bit words, 1000
  words with 32-bit words; `DASHU_THRESHOLD_BARRETT_SPLIT` under the
  `tuning` feature, `0` to disable; not enabled for 16-bit words) up that
  the chunks are divided by gets a reciprocal, the highest dividing power
  included: its single division is the largest of the conversion and comes
  out 4–5 % ahead on its own. The powers below keep the regular division —
  a reciprocal costs one regular division of half its power's length,
  which the shorter powers do not repay (with the 1010-word power included,
  a 2050-word number converts 4–6 % slower). Decimal conversion of random
  words on a Ryzen 5 7535U, best of 3, before → after: 8300 words
  14.1 → 13.2 ms, 16600 words 39.6 → 34.7 ms, 33300 words 107 → 86 ms,
  66600 words 285 → 214 ms, 133000 words 704 → 484 ms, 266000 words
  1786 → 1146 ms, and `fib(10^8)` (20 898 764 digits) 11.12 → 6.35 s; with
  the `fma-ntt` feature 8300 words 11.9 → 10.4 ms, 16600 words
  30.8 → 24.5 ms, 33300 words 76.7 → 56.4 ms, 266000 words 1002 → 570 ms,
  `fib(10^8)` 5.63 → 2.98 s; with 32-bit words 4100 words 14.3 → 13.6 ms,
  8300 words 40.1 → 35.4 ms, 33300 words 276 → 204 ms, 266000 words
  4325 → 2542 ms, `fib(10^8)` 26.0 → 14.2 s. Numbers up to 4100 words
  (64-bit) are unchanged.
- Schönhage–Strassen integer-FFT multiplication backend (`mul::ss`): exact
  products via a negacyclic convolution over `Z/(2^N+1)` whose butterflies
  perform no multiplications (shifts, additions, subtractions only). It is
  the transform tier's engine wherever the FMA-NTT is not built (32-bit
  words, targets without a fused multiply-add, builds without the
  `fma-ntt` feature): every product whose smaller operand is above
  `THRESHOLD_SS_NTT` (default 2500 words, tunable via
  `DASHU_THRESHOLD_SS_NTT` under the `tuning` feature) routes to it —
  balanced shapes in a single transform, heavily unbalanced ones chunked
  against the short operand's prepared spectrum. The transform length and
  the residue width are chosen per product shape by a fitted cost model
  (`DASHU_SS_FORCE=k_log,j` pins them under the `tuning` feature, for
  calibration sweeps). Each butterfly is a
  single pass over its two residues that steps four words at a time and runs
  the carry chains of a block one after another, so that each carry stays in
  the carry flag for the whole block; the input twist and the inverse rescale
  are single-output rotation kernels (one borrow chain per word), and the
  transform levels run in a cache-blocked order (transform cost no longer
  grows once the spectra leave the caches); the pointwise products stay below
  the FFT range and run on the Toom ladder (squares on the squaring ladder),
  and squarings reuse one forward transform.
- Heavily unbalanced products (long operand ≥ 3× the short one, short side above the
  transform threshold) multiply by chunking the long operand into pieces of twice the short
  side's length, each against the short operand's prepared transform spectrum — the transform
  work over the long operand is linear in its length.
- Prepared operands: the fixed multipliers of the transform band (a constant divisor's block
  reduction, a Montgomery ring's REDC constants, prepared high/low products) hold the
  operand's twisted forward spectrum, transforming only the varying side of each product.
- `MontgomeryRepr::new_with_spectra(m)`: like `new`, but a multi-word ring additionally
  packs the forward spectra of the mul_low-based REDC's two fixed multipliers at
  construction (about `O(m)` words of memory), so each reduction transforms only the
  varying sides (~1.3× further in the transform band). Spectra are prepared only when
  the products dispatch to the transform kernels; below that band the request is a no-op.
- `high::mul_low(a, b, out_words)` computes the low `out_words` words of a product
  **exactly** (dropped terms never influence the kept columns, unlike `high::mul_high`),
  with a flag reporting whether any product content lies above the window. Below ~256
  words of window it sweeps the product triangle at about half the cost of a full
  schoolbook multiplication (2.4× at 40 words); above that it falls back to the
  subquadratic full multiplication of the window-trimmed operands.
- `high::sqr_low(a, out_words)`: the squaring counterpart — the exact low `out_words`
  words of `a²` with the same sticky flag. Unlike `mul_low` it ships without a
  windowed sweep band: squaring already exploits its symmetric triangle recursively
  (Karatsuba/Toom square cheaper than the equivalent multiply), and a quarter-square
  windowed sweep measured break-even at best against the dispatching `sqr`, so the
  kernel computes the full square of the window-trimmed operand and keeps the low
  words; the value here is the exact-window API, not a speedup.
- The constant-divisor block kernel (`ConstDivisor::new_with_full_preinv`) recovers the
  exact residual of each block from the low `n + 1` words of `q̂·d` through `mul_low`
  instead of multiplying the full product, halving that step for divisors up to ~256
  words (block reductions with e.g. 200-word divisors measure ~3% faster end to end;
  larger divisors are unchanged — they were already bound by the high-half product and
  the transform-range multiplication).
- In the transform range (divisors of more than 2 500 words) the block kernel pre-transforms
  its two fixed multipliers — the divisor and the reciprocal's high words — and reuses the
  spectra across all blocks of a reduction. This drops one of the three transforms of
  every per-block transform multiplication: the 48M/4M-bit reduction measures 0.87s → 0.77s
  (~12% faster end to end), exactness unchanged. (Within this same release the spectra
  moved to the divisor itself — packed once per divisor at construction, see the
  `new_with_full_preinv` change below — and the per-call entry point was removed.)
- Experimental `fma-ntt` feature: a single-threaded multiplication/squaring backend for 64-bit
  words that runs two radix-2 NTTs over Proth primes near 2⁵⁰ with the modular arithmetic
  performed exactly on `f64` lanes (fused multiply-add, eight lanes at a time via `wide::f64x8`).
  Digit packing and the coefficient write-back are shared with the integer NTT
  this release removes (the packing now lives in `arch::pack`); the two-prime
  Garner reconstruction, the shape planner and the scratch budget are new. The
  backend requires Rust ≥ 1.89 (the `wide` dependency, pinned to exactly 1.7.1 because a later
  snapshot miscompiles under bare `avx512f` targets — a downstream crate needing a different
  `wide` 1.x patch will conflict) and compiles only for targets whose
  `f64::mul_add` is genuinely fused — x86 with the `fma` feature (e.g. `-C target-cpu=native`)
  and aarch64 (NEON). `wide`'s generic `mul_add` fallback is an unfused `(a * b) + c`, whose
  double rounding would break the mulmod error budget, so on other targets the feature is a
  no-op and the existing dispatch (the Schönhage–Strassen FFT above its threshold, the Toom
  ladder below) handles every product unchanged. Where it is built it owns the transform tier
  in the SS FFT's place: the shapes its windows leave stay on the Toom-4x2 band (up to 4000
  words of the smaller operand, the removed engine's threshold) and on the Toom ladder.
  The dispatch enables it inside shape windows measured end-to-end on Apple M1 (NEON, native
  codegen, including a vectorized twiddle generator, interleaved dual-operand butterfly sweeps
  and a lane-arithmetic Garner reconstruction): products above the Toom-4x2 band (2.5:1 to just
  under 3:1) with a moderately-filled transform from 700 words of the smaller operand (24-40%
  faster than the chunked Toom-4 tier they replace), band products from 1300 words even with a
  low-utilization transform (11-37%), and balanced near-full-transform products from 1300 words
  and squares from 1340 words (17-34% faster than the Toom-4 tier they replace). Everything
  outside the windows measured slower and stays on the existing dispatch; the balanced/squaring
  thresholds are floored above the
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
  Balanced products from 11000 words of the smaller operand that the two-prime window declines
  gain a three-prime window: the convolution runs over three Proth primes (`P0·P1·P2 ~ 2^150`)
  with one whole 64-bit word packed per digit through the `p = 2^50 − d` fold, and the
  reconstruction extends to a three-prime Garner (lane-arithmetic, three-limb write-back). The
  window fires where the transform fills at least 5/8 — shapes the Toom-4 ladder takes otherwise,
  and there the `f64` engine measures 2.2-4x faster (55-75% less time at 11500², 13000², 22000²,
  26000² and 49200² words; AMD Ryzen 5 7535U, AVX2 with a fused multiply-add, best of 5). The
  two-prime window keeps every shape it claims (the third pipeline measured up to 43% slower right
  after a length doubling on that machine), chunked products keep the chunked pipeline, and
  squares keep the two-prime window (their table is not calibrated); the window floor is tunable
  via `DASHU_THRESHOLD_FMA_NTT_THREE_PRIME`. The three-prime budgets are covered by the existing
  FMA envelope (its narrowest-digit sizing already dominates the whole-word digit counts), so
  tuned thresholds cannot under-reserve them either.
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
- The carry-flag debug assertions of the in-place kernels use the
  `debug_assert_zero!` macro instead of binding the flag and asserting it with
  `debug_assert!` (`let overflow = …; debug_assert!(!overflow);`). The two forms
  are equivalent; the macro is the house style and keeps the side-effecting call
  explicit in one line. No behavioral change.
- Prepared const divisors (`ConstDivisor::new_with_full_preinv`) prepare the
  quotient-sized reciprocal (`div::barrett`) for divisors of 760 words and
  up with 64-bit words (`DASHU_THRESHOLD_BARRETT_PREPARE` under the
  `tuning` feature). The quotient then runs in blocks of the divisor's
  length against the reciprocal at every dividend ratio: reducing a dividend
  of twice a 4040-word divisor takes 2.1× less than the plain divisor (1.9×
  at 32 times the length), a 1520-word divisor 1.5×, and a 1010-word divisor
  1.3×. Below 760 words no reciprocal is prepared at all — the divisor-sized
  reciprocal that the constructor prepared before measured level with the
  plain kernels there and up to 27% slower at a 130-word divisor — so that
  path and the `div::preinv` block kernel are gone. Below 64-bit words the
  threshold is not calibrated and every prepared divisor keeps the plain
  kernels. The construction costs one regular division (2.5 ms at 4040
  words) and is repaid by two to four reductions. Results are identical.
  The constructor is renamed from `new_with_full_preinv`, which named the
  deleted engine; the new name says what is prepared rather than how. The
  old name stays for now as a deprecated alias routing to the new one.
- The FMA-NTT's `banked` constants module is flattened into `field`: all
  eight primes are routed pipelines now, so `P2..P7`, their roots,
  inverses and CRT constants live beside `P0`/`P1` and the module no
  longer carries `#[allow(dead_code)]`.
- An eight-prime 8x192 FMA-NTT pipeline joins the default dispatch. The
  primes `p4..p7` = (261906/261855/261837/261825)·2³² + 1 extend the
  screened set (all carry `3 | p − 1`, screen-pinned like the rest;
  selection notes and bit patterns in `mul::fma_ntt::field`). 192-bit
  digits (three whole words) pack through four exact 48-bit halves; the
  400-bit capacity (65166 digits = 195498-word short side) covers every
  allocatable shape. The pack runs eight digits per block through the
  `f64` lanes (the fold constants computed once per call, the
  integer-to-lane conversion by bit pattern, one unreduced sum `< 4p`
  and two conditional subtractions); the reconstruction is a direct CRT
  with the per-prime constants folded into the vector residue export, a
  column-wise `u128` accumulation of `Σ u_i·Q_i`, a quotient estimate
  that never overestimates and is at most one short (one conditional
  subtraction of `P`), and a rolling three-word carry; the chunked
  variant takes whole-divisor chunk widths only. Routing is by a cost
  model, not a size threshold: the pipeline is admitted from
  `THRESHOLD_FMA_NTT_EIGHT_PRIME_DEFAULT` (800 words on the smaller side,
  tunable via `DASHU_THRESHOLD_FMA_NTT_EIGHT_PRIME`), multiplication only,
  and takes a shape from another pipeline only where its whole-pipeline
  time estimate (transforms, pack, export and reconstruction, calibrated
  on the kernel micro-benchmarks) comes out 5% below; chunked shapes
  score the two-prime and eight-prime plans on the planner's one scale
  under the same margin. Measured end to end on Ryzen 5 7535U (AVX2,
  96 shapes with the routing off and on): 86 move to the pipeline and
  none regresses (worst +1.8%, a tie) — 7-34% faster than the two-, three-
  and four-prime pipelines at their shapes, 34-75% than the Toom-4 ladder
  where that stood in (9.5% at the 800-word floor), 46-67% than the
  chunked Toom-4 tier for short sides below the two-prime chunked window.
  The window admits the Toom-4x2 band (1.5:1 to 2.5:1) as well, from a
  lower floor there (`THRESHOLD_FMA_NTT_EIGHT_PRIME_BAND_DEFAULT`, 600
  words, `DASHU_THRESHOLD_FMA_NTT_EIGHT_PRIME_BAND`): 17 band shapes at
  600-750 words measured 19-45% faster than that kernel, 18 shapes from
  800 words up 39-70%, and the band shapes past the kernel's edge 78-91%.
  The two-prime window admits the band too, from its balanced floor with
  the fill floors unchanged (22-62% faster than the kernel from an
  800-word smaller side); on the calibration machine the eight-prime
  pipeline still takes every such shape through the cost model. The band
  admissions are untested on other targets.
- The FMA-NTT's last three transform stages (8, 4 and 2 points) run fused
  SIMD kernels: one pass takes two adjacent 8-point blocks through all
  three stages in registers, regathering the lanes before each stage. As
  scalar kernels those stages were the bottleneck of every pipeline on
  x86: each scalar butterfly's data-dependent corrections compile to
  branches that mispredict about half the time (8.8 ns per butterfly
  against 0.4 for the vectorized stages), and the three stages were about
  85% of a convolution's time. The fused kernels are bit-identical to the
  scalar stages (pinned over both directions and every length family) and
  cut a 36000²-word multiplication from 12.1 to 5.3 ms on the four-prime
  pipeline and from 8.6 to 3.8 ms on the eight-prime one (Ryzen 5 7535U,
  AVX2); the dispatch thresholds calibrated before the change are
  conservative on x86. Three- and four-prime chunked variants (b = 64 /
  b = 92, whole-divisor) measured at parity with the two-prime plan or
  behind before the fused kernels; they stay unrouted.
- The FMA-NTT's third and fourth primes are re-selected by an exhaustive
  screen (`p = k * 2^32 + 1`, `2^49 < p < 2^50`, `3 | k`, candidates in
  descending `p`, each screened by the rounding error of its binary64
  reciprocal — the conservative quotient-error bounds are pinned in a unit
  test, and the selection notes live with the constants in
  `mul::fma_ntt::field`). The fourth prime moves from `261963 * 2^32 + 1`
  (fails the screen at 0.9926) to `261912 * 2^32 + 1`; the third prime
  keeps `262080 * 2^32 + 1 = 2^50 - 2^38 + 1`. All four primes now carry
  the factor 3 in `p - 1`, so the three- and four-prime pipelines plan the
  mixed-radix lengths `3 * 2^j` alongside pure powers of two (the length
  families the two-prime pipeline already runs), with an order-3 root per
  prime for the radix-3 stage.
- The FMA-NTT's radix-3 butterflies fold their two internal `omega3`
  multiplies into one via `omega3^2 = -1 - omega3`: with
  `t = omega3 * (x1 - x2)` the triad outputs `x0 + x1 + x2`, `x0 - x2 + t`,
  `x0 - x1 - t` — the same field elements as the textbook form (bit-exact,
  pinned by a probe test), at one `mulmod` per triad instead of four. The
  mixed-length DIF stage drops from six to three multiplies per triad
  including the fractional twiddles, the DIT combine from seven to four.
  Same-binary A/B on the stage kernels: 24-29% faster end to end on mixed
  lengths (1536 and 49152 points, both new primes); the shared `t`'s
  dependency chain does not offset the saved multiplies.
- The FMA-NTT's transform-tier cost model charges mixed-radix lengths a
  1.1x surcharge on top of the continuous log (the radix-3 stage and the
  fractional-twiddle table cost more per point than the depth credit; the
  crossover matrix ranks identically anywhere in the 1.03..1.2 range the
  probes bracket), and the four-prime window's smaller-operand floor drops
  from 33000 to 16000 words — with mixed lengths available to every
  pipeline, the four-prime win bands start at 16385^2 (measured 21-26%
  faster than the three-prime route at 16385^2, 32800^2 and 65600^2, the
  shapes where the 92-bit digits halve the length the others cannot),
  while the three-prime pipeline keeps the shapes whose pure lengths hold
  (16384^2, 32768^2, 64000^2, 65536^2: 27% over the two-prime route;
  56000^2: 3%).
- The FMA-NTT gains a four-prime pipeline (`k = 4`) with two packing
  widths: 92-bit slices for the win band (operand words up to 94090, the
  92-bit capacity), and whole 64-bit words as the capacity fallback past
  it — the 200-bit capacity `P0*P1*P2*P3` then covers every allocatable
  shape, removing the 33.5 MB operand ceiling where multiplication fell
  to the Toom-4 ladder. The transform-tier candidate table sweeps the
  four-prime pipeline alongside the two- and three-prime ones; its widths
  halve the transform length past the other pipelines' length doublings
  (26-32% faster than the previous routed winner at 45000^2 and 47000^2
  words — a tie against the three-prime pipeline since its mixed lengths
  landed, see above; same-binary A/B probes, Ryzen 5 7535U, best of 5; the
  `crossover_fma_ntt_window` bench pins all three pipelines per shape).
  The fourth prime and its Garner constants were already banked; the
  92-bit digits pack through the prime's own fold constant (one exact u128
  remainder per digit — 92 bits exceed binary64's exact range), and the
  200-bit CRT reconstruction stays scalar in four limbs. Note `pack64` now
  folds twice (`v = lo50 + hi14 * d`, then the same fold on the folded
  value): the fourth prime's fold constant is `~2^40`, so the single-fold
  value reaches `~15p` — beyond what conditional subtractions can
  canonicalize; the second fold brings every prime's residue under `2p`,
  and one conditional subtraction canonicalizes (see the `Fixed` entry).
- The FMA-NTT's transform tier picks between its two-prime and three-prime
  pipelines with a cost model (`k * (L/2) * log2(L)`, continuous log: the
  radix-3 stage of a mixed length counts as one extra level) instead of
  always preferring the two-prime pipeline. Where both windows admit the
  shape, the three-prime pipeline's halved transform length now buys back
  its extra prime: measured 25-26% faster at 16384^2, 32768^2, 64000^2 and
  65536^2 words and 7-9% faster at 13700^2, 16000^2, 30000^2, 32000^2 and
  56000^2 (same-binary A/B probes, Ryzen 5 7535U, best of 5; the new
  `crossover_fma_ntt_window` bench pins the pairs). At the equally-filled
  same-length shape 11000^2 the second prime still wins and the admission
  windows (the ladder-facing thresholds and utilization floors) are
  unchanged — only the choice among admitted pipelines is new.
- The FMA-NTT's modular product rounds its quotient with one fused
  multiply-add against the binary64 integer boundary `2^52` instead of a
  rounding instruction: `fma(h, 1/p, 2^52) − 2^52` is exactly
  `round_ties_even(h · 1/p)` because the sum lies where the ulp is 1, and
  it rounds the *exact* product (the old form pre-rounded it first), which
  also tightens the mulmod error budget (worst quotient deviation
  0.6875 instead of 0.8125). Measured 8% faster per fused-multiply-add
  primitive in isolation and codegen-neutral in the butterfly sweeps
  (whose bound lies elsewhere); AVX2 codegen no longer contains the
  microcoded `vroundpd`.
- The DIF butterflies bias their difference by `p` (`u − v + p ∈ (0, 2p)`)
  and pass it as `mulmod`'s first operand, whose budget admits a `2p` value
  (`|q − a·b/p| < 3/4` and the biased sum stays under `2^53`): the
  difference's reduction rides inside the product instead of paying its own
  compare-plus-blend, so the DIF stage loop runs two `vblendvpd` per
  butterfly pair instead of three. Bit-exact (the DIF butterfly stays
  self-canonical; the DIT butterfly cannot do the same — its difference is
  taken after the multiply, and a biased upper half would re-enter the next
  stage's `addmod` through the even sub-block). Measured 0-5% faster on the
  sweep itself; a documented sweep-interleaving experiment (both primes in
  one loop) measured slower and is recorded in the transform module docs.
- Manually unroll the schoolbook sweep kernels (`add/sub_mul_dword_same_len_in_place`,
  `add/sub_mul_word_same_len_in_place`) 8 words per iteration via `chunks_exact` with a
  scalar remainder, shortening the plain one-word-per-iteration loops that LLVM leaves
  unrolled in the shipped (baseline and runtime-BMI2) builds. Each kernel keeps a scalar
  loop below its measured break-even (`add` dword: 12 words, `sub` dword: 8, single-word:
  32) and all sweep variants share one `#[inline(always)]` word step so scalar, chunk and
  tail loops stay arithmetically identical. In-process kernel sweeps measure 10–12% faster
  per word from the break-even up (unchanged below it); end to end on x86-64 (default
  build, runtime BMI2 dispatch): big × small products −10..−11%, balanced products −4..−6%
  from 24 words up, division with 32-word divisors −13%.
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
- A squaring routed to the Schönhage–Strassen FFT reserves one transform spectrum instead of
  two (it transforms its operand once): about 40% less scratch at every size (3.5M instead of
  5.8M words when squaring 545 000 words). Squaring has an explicit entry into the backend,
  and `a * a` is a plain product there as it is on the rest of the ladder (it used to take
  the squaring pipeline when both operands were the same buffer).
- `arch::pack` and `arch::shift_add` are compiled wherever words are at least 32 bits wide
  again, as before the FMA-NTT became their only consumer.
- Specialize `Rem`, `DivRem`, and `DivRemAssign` with primitive divisors on `UBig` and `IBig` to
  dispatch directly to word/double-word kernels without constructing intermediate `UBig`/`IBig`
  values or `TryFrom` checks, and add a single-word fast path for inline dividends.
- Behavior-preserving refactors of the multiplication internals ahead of the `fma-ntt` backend:
  the NTT coefficient packing is generic over a `PackedCoeff` element trait (the integer lane
  types are unchanged, `f64` is added), digit write-back goes through the shared
  `add_shifted_bits` helper, the chunk-split helper takes `FnMut` closures, and squaring
  dispatches through the same `mul::transform` engine tier as multiplication.

### Remove
- The modular multi-prime transform backend (three Proth-prime NTTs with CRT
  reconstruction, the former `mul::ntt`) and its squaring counterpart. The
  Schönhage–Strassen FFT takes its place as the transform tier's engine
  wherever the FMA-NTT is not built: every product above
  `DASHU_THRESHOLD_SS_NTT`, which is also the Toom-4x2 band's upper edge
  there, as the removed engine's threshold used to be. Where the FMA-NTT is
  built the tier is that engine's alone and the SS FFT is compiled out; the
  band there keeps the removed engine's upper edge. The FFT measured
  1.6–2.4× faster than the modular transform across its whole balanced band
  and 1.9–2.1× faster than chunked Toom-4 in the unbalanced band, and serves
  the fixed-multiplier spectra the modular pipeline used to prepare. The
  environment knobs `DASHU_THRESHOLD_NTT_MUL`, `DASHU_THRESHOLD_NTT_SQR`,
  `DASHU_THRESHOLD_NTT_ASYM_MIN` and `DASHU_THRESHOLD_NTT_ASYM_RATIO` are gone
  with it.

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
