//! Schönhage–Strassen integer-FFT multiplication.
//!
//! Exact large multiplication via a negacyclic convolution over the ring
//! `Z/(2^N + 1)`. A single modulus suffices (no prime search, no CRT):
//! every residue operation is a shift, an addition or a subtraction — the
//! transform butterflies perform no multiplications at all. The formulation
//! follows Brent & Zimmermann, Modern Computer Arithmetic §2.3
//! (ForwardFFT / BackwardFFT / FFTMulMod), adapted to word arrays.
//!
//! Pipeline: split each operand into `K = 2^k` blocks of `m` words, evaluate
//! both spectra at the `K`-th roots of unity of `Z/(2^N+1)`, multiply the
//! spectra pointwise modulo `2^N+1` using the multiplication kernels
//! below the transform tier,
//! inverse-transform, recover the signed negacyclic coefficients (each
//! differs from its residue by at most one subtraction of `2^N+1`), and
//! accumulate them at their word offsets into the two's-complement product.
//!
//! The ring arithmetic on the residues (butterflies and rotations) lives in
//! the `residue` module, the two transform sweeps in `transform`, and the
//! helpers shared by their unit tests in `testing`.
//!
//! # Parameter constraints
//!
//! The transform's roots are powers of `2^{2N/K}`, and the input twist is
//! `θ = ρ^{2N/K}` where `ρ = 2^(3N/4) − 2^(N/4)` is a square root of two in
//! `Z/(2^N+1)` (`ρ² ≡ 2`), so `K | 2N` and `4 | N` suffice; when `K | N`
//! the twist reduces to a power of two. See [`Params::select`].

mod residue;
#[cfg(any(test, feature = "tuning"))]
mod testing;
mod transform;

use alloc::alloc::Layout;
use alloc::boxed::Box;
use dashu_base::math::SquareRoot as _;
use dashu_base::ring::Gcd as _;

use crate::add;
use crate::arch::add::sub_with_borrow;
use crate::arch::word::{SignedWord, Word};
use crate::helper_macros::debug_assert_zero;
use crate::memory::{self, Memory, MemoryAllocation};
use crate::mul::helpers::{self, is_zero};
use crate::mul::transform::{Op, CHUNKING_RATIO};
use crate::mul::{self, threshold};
use crate::sqr;
use crate::Sign;

/// Smallest transform length (log2). The cost model never goes below this
/// for operand sizes the backend is dispatched to; shorter transforms only
/// inflate the shape-agnostic scratch envelope.
const MIN_LOG_K: usize = 7;
/// Largest transform length (log2); bounds butterfly overhead and scratch.
const MAX_LOG_K: usize = 16;

/// Fixed cost of one pointwise step relative to its `s·√s` term in
/// [`Params::estimate`] (zero-filling the product, the fold, the dispatch).
/// Together with [`PRODUCT_LINEAR_COST`] it was recalibrated for the
/// half-alignment grid: the old weights preferred the lower-`K` side at small
/// sizes (4.5k words: K=256, s=74 loses to K=512, s=40) and the doubled-`K`
/// side at large ones (136k words: K=4096, s=160 runs 36.6 ms against
/// 31.5 ms for K=2048, s=272).
const PRODUCT_OVERHEAD: u64 = 24;
/// Linear cost per pointwise word in the same unit; see
/// [`PRODUCT_OVERHEAD`] for the recalibration.
const PRODUCT_LINEAR_COST: u64 = 6;
/// Cost of one butterfly word relative to the same unit, as a fraction.
const BUTTERFLY_WORD_NUM: u64 = 2;
const BUTTERFLY_WORD_DEN: u64 = 5;
/// Blocks narrower than this (in words) let the per-product overhead
/// dominate; such transform lengths are candidates only when nothing wider
/// fits the product.
const MIN_BLOCK_WORDS: u64 = 16;
/// Words per block of consecutive residues (and per group of strided ones)
/// of the transforms at most; see `transform::fuse_levels`. About half of
/// a 1 MiB L2 cache with 64-bit words.
const BLOCK_WORDS: usize = 1 << 16;
/// A residue at most this multiple of the narrowest one that covers the
/// product: poorly aligned transform lengths are not candidates.
const MAX_RESIDUE_SLACK: u64 = 2;

/// Selected transform parameters for one multiplication.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Params {
    /// Transform length is `2^k_log`.
    pub(super) k_log: usize,
    /// Transform length `K = 2^k_log`.
    pub(super) k: usize,
    /// Coefficient block width in words (operands split into `K` blocks).
    pub(super) m: usize,
    /// Residue width in words; the modulus is `2^(s·W) + 1`.
    pub(super) s: usize,
}

impl Params {
    /// Selects parameters for multiplying operands of `a_words` and
    /// `b_words` words.
    ///
    /// The lengths are the full ones, leading zero words included: the
    /// operands are not always normalized (exponentiation squares fixed-size
    /// windows), and the scratch budgets are sized from the same numbers, so
    /// the product must cover every word of the result buffer.
    ///
    /// The transform must represent the PRODUCT: with the negacyclic wrap the
    /// result is AB mod (2^(mK·W) + 1), exact iff `m·K·W ≥ a_bits + b_bits + 1`
    /// (AB < 2^(a_bits+b_bits+1)); `total` counts that many words. Every
    /// transform length offers one narrowest candidate that covers `total`
    /// ([`Params::candidate`]); the cheapest by [`Params::estimate`] wins.
    fn select(a_words: usize, b_words: usize) -> Params {
        Params::select_total(a_words + b_words + 1)
    }

    /// [`Params::select`] for a result that must cover `total` words: the
    /// product pipeline passes `a_words + b_words + 1`, a cyclic product the
    /// minimum width of its ring (see [`WrappedPlan`]).
    fn select_total(total: usize) -> Params {
        #[cfg(feature = "tuning")]
        let (min_log, max_log) = match threshold::ss_force() {
            Some((k_log, _)) => {
                let k_log = k_log.clamp(MIN_LOG_K, MAX_LOG_K);
                (k_log, k_log)
            }
            None => (MIN_LOG_K, MAX_LOG_K),
        };
        #[cfg(not(feature = "tuning"))]
        let (min_log, max_log) = (MIN_LOG_K, MAX_LOG_K);

        // well-fitting lengths first; tiny products, for which no block is
        // wide enough, fall back to every length
        let mut best = Params::cheapest(min_log, max_log, total, true);
        if best.is_none() {
            best = Params::cheapest(min_log, max_log, total, false);
        }
        let (_, p) = best.expect("at least the shortest transform is a candidate");
        debug_assert!(p.k * p.m >= total, "the blocks must cover the product");
        p
    }

    /// The least expensive candidate in `min_log..=max_log`, optionally only
    /// those with blocks of at least [`MIN_BLOCK_WORDS`] words.
    fn cheapest(
        min_log: usize,
        max_log: usize,
        total: usize,
        wide_blocks: bool,
    ) -> Option<(u64, Params)> {
        let mut best: Option<(u64, Params)> = None;
        for k_log in min_log..=max_log {
            let p = match Params::candidate(k_log, total) {
                Some(p) => p,
                None => continue,
            };
            if wide_blocks && (p.m as u64) < MIN_BLOCK_WORDS {
                continue;
            }
            let cost = p.estimate();
            if best.map_or(true, |(c, _)| cost < c) {
                best = Some((cost, p));
            }
        }
        best
    }

    /// The narrowest parameters for transform length `2^k_log` that cover
    /// `total` words, unless the length fits poorly: the alignment of the
    /// residue width may at most double it ([`MAX_RESIDUE_SLACK`]).
    ///
    /// The twist root `θ = ρ^(2N/K)` (`ρ² ≡ 2`) only needs `K | 2N`, so with
    /// `N = s·W` the residue width `s` must be a multiple of
    /// `K / gcd(K, 2W)` — half the alignment the plain power-of-two root
    /// `θ = 2^(N/K)` would need. The operands are cut
    /// into `K` blocks of `m = ceil(total / k)` words, and the residue must
    /// keep the signed coefficients unambiguous: they are bounded by
    /// `(j+1)·(2^(mW) − 1)² ≤ K·2^(2mW)`, hence `s·W ≥ 2·m·W + k_log + 1`.
    fn candidate(k_log: usize, total: usize) -> Option<Params> {
        let w = Word::BITS as u64;
        let k = 1u64 << k_log;
        let step = k / k.gcd(2 * w);

        // blocks of m = ceil(total / k) words cover the product; the residue
        // must hold 2·m·W + k_log + 1 bits for the coefficient bound above
        let m = (total as u64 + k - 1) / k;
        let narrow = 2 * m + (k_log as u64 + w) / w;

        // a forced multiple `j` of the transform length widens the residues
        // (and lifts the fit requirement below: the user asked for it)
        #[cfg(feature = "tuning")]
        let (s_min, forced) = match threshold::ss_force() {
            Some((forced_log, j)) if forced_log == k_log => {
                let j = j.max(1) as u64;
                let forced_width = narrow.max((j * k + w - 1) / w);
                // round up to the next multiple of `step`
                ((forced_width + step - 1) / step * step, true)
            }
            _ => ((narrow + step - 1) / step * step, false),
        };
        // the alignment may round the narrowest width up to the next
        // multiple of `step`
        #[cfg(not(feature = "tuning"))]
        let (s_min, forced) = ((narrow + step - 1) / step * step, false);

        // poorly aligned: the rounded-up residue is far wider than needed
        if !forced && s_min > MAX_RESIDUE_SLACK * (2 * m + 1) {
            return None;
        }
        Some(Params {
            k_log,
            k: k as usize,
            m: m as usize,
            s: s_min as usize,
        })
    }

    /// The narrowest covering parameters for transform length `2^k_log`,
    /// regardless of fit (the calibration sweep wants every length).
    #[cfg(feature = "tuning")]
    fn covering(k_log: usize, total: usize) -> Params {
        let w = Word::BITS as u64;
        let k = 1u64 << k_log;
        let step = k / k.gcd(2 * w);
        let m = (total as u64 + k - 1) / k;
        let s_min = 2 * m + (k_log as u64 + w) / w;
        Params {
            k_log,
            k: k as usize,
            m: m as usize,
            s: ((s_min + step - 1) / step * step) as usize,
        }
    }

    /// Rough cost of one multiplication with these parameters, in units of
    /// one `s·√s`: `K` pointwise products of `s` words (each about `s·√s`
    /// for the Toom ladder, plus a fixed part) and `3·K/2·k_log` butterflies
    /// over `s` words each, `2/5` of a unit per word.
    ///
    /// The constants were fitted against a forced-parameter sweep on one
    /// machine (64-bit words, AVX2): a pointwise step cost about
    /// `4.3 ns·s·√s + 0.3 µs`, a butterfly word 1.1 ns with the spectra in
    /// the caches and about 1.4 ns beyond. Neighbouring candidates usually
    /// differ by far more than the fit error, so the ranking is robust.
    fn estimate(&self) -> u64 {
        let s = self.s as u64;
        let product = PRODUCT_OVERHEAD + s * (u64::from(s.sqrt()) + PRODUCT_LINEAR_COST);
        let butterflies = BUTTERFLY_WORD_NUM * self.k_log as u64 * s;
        self.k as u64 * (BUTTERFLY_WORD_DEN * product + butterflies)
    }

    /// Bit length of the modulus: `N = s·W`.
    fn modulus_bits(&self) -> u64 {
        (self.s as u64) * (Word::BITS as u64)
    }

    /// Bit exponent of the twist root `θ = ρ^(2N/K)` (`ρ² ≡ 2`): `K | 2N`
    /// makes it integral, and it is even exactly when `K | N`, in which case
    /// the twists are plain powers of two.
    fn twist_step(&self) -> u64 {
        let step = 2 * self.modulus_bits() / self.k as u64;
        debug_assert_eq!(step * self.k as u64, 2 * self.modulus_bits());
        step
    }

    /// The planner's choice for these operand lengths, as `(K, residue words)`,
    /// for the threshold calibration benches.
    // the calibration benches that read it only run where the SS FFT is the
    // transform tier's engine
    #[cfg(all(
        feature = "tuning",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        )),
        not(all(
            feature = "fma-ntt",
            any(
                target_feature = "fma",
                all(target_arch = "aarch64", target_feature = "neon")
            )
        ))
    ))]
    pub(crate) fn selected_params(a_words: usize, b_words: usize) -> (usize, usize) {
        let p = Params::select(a_words, b_words);
        (p.k, p.s)
    }
}

/// Scratch for one pointwise step: the exact product of two `s`-word low
/// parts (or the square of one), whichever needs more. Both run below this
/// backend, and so must their budgets: with a lowered threshold the product
/// `(2s, s)` is itself a shape the dispatcher would route here.
fn pointwise_budget(s: usize) -> Layout {
    memory::max_layout(
        mul::memory_requirement_exact_below_fft(2 * s, s),
        sqr::memory_requirement_exact_below_fft(s),
    )
}

/// Scratch layout for one pipeline with these parameters: `spectra`
/// transformed operands held in the scratch (two for a product; one for a
/// square, or beside a prepared operand that owns the other), the temps, the
/// pointwise product, the product accumulator `K·m + s + 8` words, and the
/// pointwise dispatch scratch (recursive).
fn pipeline_scratch_words(p: &Params, spectra: usize) -> Layout {
    let stride = p.s + 1;
    let temps = 3 * stride; // butterfly output, sentinel stand-in, scale buffer
    let pw_product = 2 * p.s + 2;
    let product = p.k * p.m + p.s + 8;
    memory::add_layout(
        memory::array_layout::<Word>(spectra * p.k * stride + temps + pw_product + product + 8),
        pointwise_budget(p.s),
    )
}

/// Scratch required for multiplying the exact operands (`a_len ≥ b_len`): the
/// budget of the very parameters [`add_signed_mul`] runs with.
pub(crate) fn memory_requirement_exact(a_len: usize, b_len: usize) -> Layout {
    pipeline_scratch_words(&Params::select(a_len, b_len), 2)
}

/// Scratch required for squaring `len` words ([`add_signed_sqr_same_len`]):
/// one spectrum, the square transforming its operand once.
pub(crate) fn memory_requirement_sqr(len: usize) -> Layout {
    pipeline_scratch_words(&Params::select(len, len), 1)
}

/// Scratch required for a product of `a_len` by `b_len` words against a
/// prepared operand ([`add_signed_mul_with_prepared`]): one spectrum, the
/// prepared one being owned by its [`PackedOperand`].
pub(crate) fn memory_requirement_prepared(a_len: usize, b_len: usize) -> Layout {
    pipeline_scratch_words(&Params::select(a_len, b_len), 1)
}

/// Scratch covering every product or square of operation `op` routed here
/// with total `≤ total_cap`; monotone in `total_cap`.
///
/// The planner only sees `a + b + 1` words, so the bound does not depend
/// on how the total splits between the operands. The candidates of a
/// smaller total are a subset of the candidates here (a longer total only
/// widens blocks and residues, and a fit that was acceptable stays so),
/// so the widest of them bounds every planner choice.
pub(crate) fn memory_requirement_up_to(total_cap: usize, op: Op) -> Layout {
    // The threshold can read `usize::MAX` (16-bit words, or a tuned gate that
    // turns the backend off entirely), so the doubling saturates.
    if total_cap < threshold::ss().saturating_mul(2) {
        return memory::zero_layout();
    }
    // +1: the slack word of the planner's `total`
    let l = total_cap.saturating_add(1);
    let spectra = match op {
        Op::Mul => 2,
        Op::Sqr => 1,
    };
    let mut best = memory::zero_layout();
    for k_log in MIN_LOG_K..=MAX_LOG_K {
        if let Some(p) = Params::candidate(k_log, l) {
            best = memory::max_layout(best, pipeline_scratch_words(&p, spectra));
        }
    }
    best
}

/// `c += sign·a·b` via the integer FFT.
///
/// Returns the carry into a hypothetical word above `c`.
#[must_use]
pub(crate) fn add_signed_mul(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    memory: &mut Memory,
) -> SignedWord {
    debug_assert!(a.len() >= b.len() && c.len() == a.len() + b.len());
    if is_zero(a) || is_zero(b) {
        // Either operand is zero: the product contributes nothing.
        return 0;
    }

    // By word lengths, as the caller's scratch budget was: the parameters of
    // the significant bits could need more scratch than was allocated.
    mul_with(c, sign, a, b, &Params::select(a.len(), b.len()), false, memory)
}

/// `c += sign·a²` with `a.len() == c.len()/2`: the product pipeline with the
/// operand aliasing itself — one forward transform instead of two, and the
/// pointwise products square through the squaring dispatcher.
///
/// Returns the carry into a hypothetical word above `c`.
#[must_use]
pub(crate) fn add_signed_sqr_same_len(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    memory: &mut Memory,
) -> SignedWord {
    debug_assert!(c.len() == 2 * a.len());
    if is_zero(a) {
        return 0;
    }
    mul_with(c, sign, a, a, &Params::select(a.len(), a.len()), true, memory)
}

/// The pipeline proper, with the parameters already chosen. `square` runs
/// it as [`add_signed_sqr_same_len`] does (`a` and `b` one slice): a single
/// spectrum, and pointwise squares.
fn mul_with(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    p: &Params,
    square: bool,
    memory: &mut Memory,
) -> SignedWord {
    let stride = p.s + 1;

    let spec_len = p.k * stride;
    let prod_len = p.k * p.m + p.s + 8;
    let buf_len = spec_len * if square { 1 } else { 2 }
        + 3 * stride // butterfly output, sentinel stand-in, scale buffer
        + (2 * p.s + 2) // pointwise product
        + prod_len; // two's-complement product accumulator
    let (buf, mut mem) = memory.allocate_slice_fill::<Word>(buf_len, 0);

    let (a_t, rest) = buf.split_at_mut(spec_len);
    let (mut b_t, rest) = match square {
        true => (None, rest),
        false => {
            let (b_t, rest) = rest.split_at_mut(spec_len);
            (Some(b_t), rest)
        }
    };
    let (tmp, rest) = rest.split_at_mut(stride);
    let (unit, rest) = rest.split_at_mut(stride);
    let (scaled, rest) = rest.split_at_mut(stride);
    let (pw, rest) = rest.split_at_mut(2 * p.s + 2);

    // The pointwise products re-enter the regular dispatcher: the remainder
    // of the caller's allocation beyond this function's own buffers is
    // exactly the dispatcher's scratch budget for one (2s, s) product.

    load_twisted(a_t, a, p, tmp, unit);
    if let Some(b_t) = &mut b_t {
        load_twisted(b_t, b, p, tmp, unit);
    }

    transform::forward_transform(a_t, p, tmp, unit);
    if let Some(b_t) = &mut b_t {
        transform::forward_transform(b_t, p, tmp, unit);
    }
    pointwise_mul(a_t, b_t.as_deref(), p, pw, &mut mem);
    transform::inverse_transform(a_t, p, tmp, unit);

    let (prod, _spare) = rest.split_at_mut(prod_len);
    // the blocks cover `a` and `b` word for word, product buffer and all
    debug_assert!(prod_len >= c.len());
    unwrap_and_accumulate(a_t, p, prod, scaled, tmp, unit);
    add::add_signed_in_place(c, sign, &prod[..c.len()])
}

/// The pipeline for one product of `a` against an **already transformed**
/// spectrum `b_t`, under the parameters `p` both spectra were built with.
///
/// Serves the prepared ([`add_signed_mul_with_prepared`]) and the chunked
/// ([`add_signed_mul_chunked`]) entries, whose fixed side arrives
/// transformed. [`mul_with`] keeps its own body instead of delegating here:
/// a squaring runs the pointwise products as squares through the `None`
/// path, which this function cannot express.
fn mul_with_spectrum(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b_t: &[Word],
    p: &Params,
    memory: &mut Memory,
) -> SignedWord {
    if is_zero(a) {
        return 0;
    }
    let stride = p.s + 1;
    let spec_len = p.k * stride;
    let prod_len = p.k * p.m + p.s + 8;
    let buf_len = spec_len
        + 3 * stride // butterfly output, sentinel stand-in, scale buffer
        + (2 * p.s + 2) // pointwise product
        + prod_len; // two's-complement product accumulator
    let (buf, mut mem) = memory.allocate_slice_fill::<Word>(buf_len, 0);

    let (a_t, rest) = buf.split_at_mut(spec_len);
    let (tmp, rest) = rest.split_at_mut(stride);
    let (unit, rest) = rest.split_at_mut(stride);
    let (scaled, rest) = rest.split_at_mut(stride);
    let (pw, rest) = rest.split_at_mut(2 * p.s + 2);

    // The pointwise products re-enter the regular dispatcher: the remainder
    // of the caller's allocation beyond this function's own buffers is
    // exactly the dispatcher's scratch budget for one (2s, s) product.

    load_twisted(a_t, a, p, tmp, unit);
    transform::forward_transform(a_t, p, tmp, unit);
    pointwise_mul(a_t, Some(b_t), p, pw, &mut mem);
    transform::inverse_transform(a_t, p, tmp, unit);

    let (prod, _spare) = rest.split_at_mut(prod_len);
    debug_assert!(prod_len >= c.len(), "the blocks cover the result buffer");
    unwrap_and_accumulate(a_t, p, prod, scaled, tmp, unit);
    add::add_signed_in_place(c, sign, &prod[..c.len()])
}

/// Chunks the long operand into pieces of twice the short one's length and
/// multiplies every piece against the short operand's transform spectrum,
/// which is prepared once and shared by all chunks: the transform work over
/// the long operand is linear in its length instead of `a·log b`.
///
/// Returns the carry into a hypothetical word above `c`.
pub(crate) fn add_signed_mul_chunked(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    memory: &mut Memory,
) -> SignedWord {
    debug_assert!(a.len() >= b.len() && c.len() == a.len() + b.len());
    debug_assert!(a.len() >= CHUNKING_RATIO * b.len());

    let chunk_len = 2 * b.len();
    let p = Params::select(chunk_len, b.len());

    // The short operand's spectrum, prepared once and shared by all chunks.
    let stride = p.s + 1;
    let (b_t, mut mem) = memory.allocate_slice_fill::<Word>(p.k * stride, 0);
    {
        // twist and forward scratch (butterfly output and unit stand-in)
        let (scratch, _) = mem.allocate_slice_fill::<Word>(2 * stride, 0);
        let (tmp, unit) = scratch.split_at_mut(stride);
        load_twisted(b_t, b, &p, tmp, unit);
        transform::forward_transform(b_t, &p, tmp, unit);
    }

    // Let the tail reuse the spectrum storage once all full chunks finish.
    let full = a.len() - a.len() % chunk_len;
    let carry = helpers::add_signed_mul_split_into_chunks(
        &mut c[..full + b.len()],
        sign,
        &a[..full],
        b,
        chunk_len,
        &mut mem,
        false,
        |c_slice, sign, a_chunk, _b, mem| mul_with_spectrum(c_slice, sign, a_chunk, b_t, &p, mem),
    );
    helpers::add_signed_mul_tail(&mut c[full..], sign, &a[full..], b, carry, memory, false)
}

/// The full chunks (including the shared spectrum) and the remaining
/// tail use the same region in successive phases.
pub(crate) fn memory_requirement_chunked(a_len: usize, b_len: usize) -> Layout {
    debug_assert!(a_len >= b_len);
    let chunk_len = 2 * b_len;
    let own = memory_requirement_exact(chunk_len, b_len);
    let tail = a_len % chunk_len;
    if tail == 0 {
        return own;
    }
    memory::max_layout(own, mul::memory_chain_budget(b_len.max(tail), b_len.min(tail)))
}

/// Whether a fixed operand of `n` words earns a prepared spectrum
/// ([`PackedOperand`]) for its repeated products: only where the per-call
/// product would reach this backend, i.e. with `n` at or above [`threshold::ss`]
/// words.
///
/// A kernel handed a prepared operand runs the pipeline directly, past the
/// transform tier's dispatch, so this is also the exact condition under
/// which the windowed kernels' budgets have to cover the prepared
/// pipeline's scratch ([`memory_requirement_prepared`]).
pub(crate) fn packs(n: usize) -> bool {
    n >= threshold::ss()
}

/// An operand pre-transformed for repeated products against varying sides of
/// one length: the twisted forward spectrum (see [`load_twisted`] and
/// [`transform::forward_transform`]) in owned storage, with the parameters it
/// was prepared under.
///
/// This is what a fixed multiplier of many products becomes instead of a
/// per-call transform: a constant divisor's block reduction, a modular
/// ring's reduction constants, the fixed side of prepared high products.
#[derive(Clone, Debug)]
pub(crate) struct PackedOperand {
    spectrum: Box<[Word]>,
    p: Params,
    /// Word length of the prepared operand.
    b_len: usize,
    /// Word length of the varying side the parameters were selected for.
    a_len: usize,
}

impl PackedOperand {
    /// Prepare `b` for repeated products against varying sides of exactly
    /// `a_len` words, in owned storage.
    ///
    /// Callers pack only what [`packs`] admits: a kernel handed a prepared
    /// operand bypasses the transform tier, and the windowed kernels budget
    /// its pipeline exactly there and no lower (see
    /// `high::mul::memory_requirement_up_to`).
    pub(crate) fn pack(a_len: usize, b: &[Word]) -> Self {
        let p = Params::select(a_len, b.len());
        let stride = p.s + 1;
        let mut spectrum = alloc::vec![0 as Word; p.k * stride].into_boxed_slice();
        // twist and forward scratch (butterfly output and unit stand-in)
        let mut allocation = MemoryAllocation::new(memory::array_layout::<Word>(2 * stride));
        let mut mem = allocation.memory();
        let (scratch, _) = mem.allocate_slice_fill::<Word>(2 * stride, 0);
        let (tmp, unit) = scratch.split_at_mut(stride);
        load_twisted(&mut spectrum, b, &p, tmp, unit);
        transform::forward_transform(&mut spectrum, &p, tmp, unit);
        Self {
            spectrum,
            p,
            b_len: b.len(),
            a_len,
        }
    }

    /// A per-call view over the prepared spectrum (the pipeline only reads
    /// it; preparation is the sole writer).
    pub(crate) fn prepared(&self) -> PreparedOperand<'_> {
        PreparedOperand {
            spectrum: &self.spectrum,
            p: self.p,
            b_len: self.b_len,
            a_len: self.a_len,
        }
    }
}

/// Borrowed view over a [`PackedOperand`] for one call.
pub(crate) struct PreparedOperand<'a> {
    spectrum: &'a [Word],
    p: Params,
    /// Word length of the prepared operand.
    b_len: usize,
    /// Word length of the varying side the parameters were selected for.
    a_len: usize,
}

impl PreparedOperand<'_> {
    /// Word length of the prepared operand.
    pub(crate) fn b_len(&self) -> usize {
        self.b_len
    }

    /// Word length of the varying side the parameters were selected for; a
    /// prepared operand may only be paired with a varying side of exactly
    /// this length.
    pub(crate) fn a_len(&self) -> usize {
        self.a_len
    }
}

/// `c += sign·a·prepared` for a varying side `a` of exactly the length the
/// operand was prepared for.
///
/// Returns the carry into a hypothetical word above `c`.
#[must_use]
pub(crate) fn add_signed_mul_with_prepared(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    prepared: &PreparedOperand<'_>,
    memory: &mut Memory,
) -> SignedWord {
    debug_assert_eq!(a.len(), prepared.a_len, "varying side must match the prepared geometry");
    mul_with_spectrum(c, sign, a, prepared.spectrum, &prepared.p, memory)
}

/// [`super::add_signed_mul_same_len`] with a prepared operand.
///
/// Returns carry.
#[must_use]
pub(crate) fn add_signed_mul_same_len_with_prepared(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    prepared: &PreparedOperand<'_>,
    memory: &mut Memory,
) -> SignedWord {
    let n = a.len();
    debug_assert!(prepared.b_len == n && c.len() == 2 * n);
    add_signed_mul_with_prepared(c, sign, a, prepared, memory)
}

/// Copies the operand into `K` coefficient blocks of `m` words, each held as
/// a zero-extended canonical residue (top word 0 ⇒ value `< 2^N`), applying
/// the SS input twist `block_j ← θ^j·block_j (mod 2^N+1)` so the wrapped
/// convolution terms acquire the negacyclic sign (`θ^K ≡ −1`).
///
/// `θ = ρ^e` with `e = 2N/K` and `ρ² ≡ 2`: for a twist exponent `t = j·e`,
/// even `t` gives `2^(t/2)` and odd `t` gives `ρ·2^((t−1)/2)` (passed as the
/// integer quotient `t/2`), the latter via [`residue::sqrt2_mul_pow2`].
fn load_twisted(spec: &mut [Word], x: &[Word], p: &Params, aux: &mut [Word], unit: &mut [Word]) {
    let stride = p.s + 1;
    let theta_step = p.twist_step();
    for (j, slot) in spec.chunks_exact_mut(stride).enumerate() {
        let start = j * p.m;
        if start >= x.len() {
            // coefficients beyond the operand stay zero-filled
            break;
        }
        let end = (start + p.m).min(x.len());
        let block = &x[start..end];
        if j == 0 {
            slot.fill(0);
            slot[..block.len()].copy_from_slice(block);
        } else {
            let t = (j as u64) * theta_step;
            match t % 2 {
                0 => residue::mul_pow2(slot, block, t / 2, unit),
                _ => residue::sqrt2_mul_pow2(slot, block, t / 2, aux, unit),
            }
        }
    }
}

/// Copies the operand into `K` coefficient blocks of `m` words as plain
/// zero-extended canonical residues, untwisted: with no input twist the
/// transform is a cyclic convolution, whose recovered coefficients are the
/// wrapped product's blocks directly (the negacyclic sign is `load_twisted`'s
/// doing, not the transform's — its root `θ²` has order `K`).
fn load_plain(spec: &mut [Word], x: &[Word], p: &Params) {
    let stride = p.s + 1;
    for (j, slot) in spec.chunks_exact_mut(stride).enumerate() {
        let start = j * p.m;
        if start >= x.len() {
            // coefficients beyond the operand stay zero-filled
            break;
        }
        let end = (start + p.m).min(x.len());
        slot.fill(0);
        slot[..end - start].copy_from_slice(&x[start..end]);
    }
}

/// A cyclic product modulo `2^(W·width) − 1`. The ring width, scratch
/// and transform must use the same parameters throughout a divisor's
/// lifetime, even when the tuning overrides change between calls.
#[derive(Clone, Copy, Debug)]
pub(crate) struct WrappedPlan(Params);

impl WrappedPlan {
    pub(crate) fn new(min_words: usize) -> Self {
        Self(Params::select_total(min_words))
    }

    pub(crate) fn width(&self) -> usize {
        self.0.k * self.0.m
    }

    pub(crate) fn memory_requirement(&self) -> Layout {
        pipeline_scratch_words(&self.0, 2)
    }

    /// Multiply without the input twist and fold at the planned width.
    /// Both operands must fit the ring.
    pub(crate) fn mul(&self, out: &mut [Word], a: &[Word], b: &[Word], memory: &mut Memory) {
        debug_assert_eq!(out.len(), self.width());
        debug_assert!(a.len() <= out.len() && b.len() <= out.len());
        let p = &self.0;
        if is_zero(a) || is_zero(b) {
            out.fill(0);
            return;
        }

        let stride = p.s + 1;
        let spec_len = p.k * stride;
        let prod_len = p.k * p.m + p.s + 8;
        // Two spectra, three temporary residues, pointwise product and accumulator.
        let buf_len = 2 * spec_len + 3 * stride + (2 * p.s + 2) + prod_len;
        let (buf, mut mem) = memory.allocate_slice_fill::<Word>(buf_len, 0);

        let (a_t, rest) = buf.split_at_mut(spec_len);
        let (b_t, rest) = rest.split_at_mut(spec_len);
        let (tmp, rest) = rest.split_at_mut(stride);
        let (unit, rest) = rest.split_at_mut(stride);
        let (scaled, rest) = rest.split_at_mut(stride);
        let (pw, rest) = rest.split_at_mut(2 * p.s + 2);

        load_plain(a_t, a, p);
        load_plain(b_t, b, p);
        transform::forward_transform(a_t, p, tmp, unit);
        transform::forward_transform(b_t, p, tmp, unit);
        pointwise_mul(a_t, Some(b_t), p, pw, &mut mem);
        transform::inverse_transform(a_t, p, tmp, unit);

        let (prod, _spare) = rest.split_at_mut(prod_len);
        unwrap_cyclic(a_t, p, prod, scaled, unit);

        // Cyclic convolution moves high terms down by a ring width. Its
        // nonnegative accumulator is bounded by the full product, hence by
        // two widths. Very wide residues can leave extra zero padding.
        let (low, high) = prod.split_at(out.len());
        let (high, padding) = high.split_at(high.len().min(out.len()));
        debug_assert!(padding.iter().all(|&x| x == 0));
        out.copy_from_slice(low);
        // One turn around the ring contributes one unit at the bottom.
        if add::add_in_place(out, high) {
            debug_assert_zero!(add::add_one_in_place(out));
        }
    }
}

/// Recovers the cyclic product's coefficients from the inverse spectrum:
/// the signed reduction of [`unwrap_and_accumulate`] without the
/// per-coefficient twist removal (the inputs were not twisted), each
/// `s+1`-word coefficient folded into the linear accumulator at its block
/// offset. A cyclic coefficient is a sum of at most `K` block products —
/// the negacyclic bound at its last term — for every `j`.
fn unwrap_cyclic(
    spec: &mut [Word],
    p: &Params,
    prod: &mut [Word],
    scaled: &mut [Word],
    unit: &mut [Word],
) {
    let stride = p.s + 1;
    let s = p.s;
    let two_m = 2 * p.m;
    let n = p.modulus_bits();
    debug_assert!(two_m <= s);
    for j in 0..p.k {
        // coeff_j = e_j·2^(−k_log): the factor `K` alone rides the inverse
        let e = p.k_log as u64;
        residue::mul_pow2(scaled, &spec[j * stride..(j + 1) * stride], 2 * n - e, unit);
        let need_sub = hi_nonzero_ge(&scaled[two_m..s + 1], p.k as Word);

        let top: SignedWord = if need_sub {
            // r ← r − (2^N+1), as an `s+1`-word two's-complement negative
            if scaled[..s].iter().all(|&x| x == 0) {
                // r == 2^N ⇒ −1
                scaled[..s].fill(!0);
            } else {
                let borrow = add::sub_one_in_place(&mut scaled[..s]);
                debug_assert!(!borrow, "r_low ≠ 0 excludes an underflow");
            }
            -1
        } else {
            0
        };
        scaled[s] = top as Word;
        // the sign is remembered in the (now dead) spectrum slot for the
        // deferred sign-extension pass below
        spec[j * stride + s] = top as Word;

        let off = j * p.m;
        let carry = add::add_in_place(&mut prod[off..], &scaled[..s + 1]);
        debug_assert!(!carry, "the accumulator window absorbs every carry");
    }
    // deferred sign extensions, as in [`unwrap_and_accumulate`]
    for j in (0..p.k).rev() {
        if (spec[j * stride + s] as SignedWord) < 0 {
            let floor = j * p.m + s + 1;
            debug_assert!(floor < prod.len(), "the last floor lies inside the accumulator");
            let mut idx = floor;
            loop {
                let word = &mut prod[idx];
                if *word == 0 {
                    *word = !0;
                    idx += 1;
                } else {
                    *word -= 1;
                    break;
                }
            }
        }
    }
}

/// Pointwise products `c̃_j = ã_j·b̃_j (mod 2^N+1)`, in place over `a_t`.
///
/// `b` is `None` when squaring (`b_t` aliases `a_t`): the square goes
/// through the squaring dispatcher. Sentinel residues (value `2^N`, i.e. −1)
/// are special-cased; ordinary products compute the exact `2s`-word product
/// through the regular dispatcher and fold it modulo `2^N+1`.
fn pointwise_mul(
    a_t: &mut [Word],
    b: Option<&[Word]>,
    p: &Params,
    pw: &mut [Word],
    pw_mem: &mut Memory,
) {
    let stride = p.s + 1;
    let s = p.s;
    for j in 0..p.k {
        let j0 = j * stride;
        let (r_sentinel, r_zero) = classify(&a_t[j0..j0 + stride], s);
        let (o_sentinel, o_zero) = match b {
            Some(bt) => classify(&bt[j0..j0 + stride], s),
            None => (r_sentinel, r_zero),
        };

        let r = &mut a_t[j0..j0 + stride];
        if r_zero || o_zero {
            r.fill(0);
        } else if r_sentinel && o_sentinel {
            // (−1)·(−1) = 1
            r.fill(0);
            r[0] = 1;
        } else if r_sentinel || o_sentinel {
            // (−1)·v = −v
            if r_sentinel {
                if let Some(bt) = b {
                    r.copy_from_slice(&bt[j0..j0 + stride]);
                }
            }
            residue::negate_in_place(r);
        } else {
            pw[..2 * s].fill(0);
            // below the transform backends by construction: a product must
            // not re-enter the transform that is producing it
            match b {
                Some(bt) => {
                    let carry = mul::add_signed_mul_below_fft(
                        &mut pw[..2 * s],
                        Sign::Positive,
                        &r[..s],
                        &bt[j0..j0 + s],
                        pw_mem,
                    );
                    debug_assert_eq!(carry, 0, "the product fits the 2s-word buffer");
                }
                None => sqr::sqr_below_fft(&mut pw[..2 * s], &r[..s], pw_mem),
            }
            fold_product(r, &pw[..2 * s], s);
        }
    }
}

/// (sentinel, zero) classification of a canonical residue.
fn classify(r: &[Word], s: usize) -> (bool, bool) {
    let lo_zero = r[..s].iter().all(|&v| v == 0);
    (r[s] == 1 && lo_zero, r[s] == 0 && lo_zero)
}

/// Folds the exact `2s`-word `product` into the canonical residue
/// `product mod (2^N+1)`: `product = lo + hi·2^N ≡ lo − hi`.
fn fold_product(r: &mut [Word], product: &[Word], s: usize) {
    let (lo, hi) = product.split_at(s);
    let mut borrow = 0;
    for ((o, &l), &h) in r[..s].iter_mut().zip(lo).zip(hi) {
        let (x, b) = sub_with_borrow(l, h, borrow);
        borrow = b;
        *o = x;
    }
    if borrow != 0 {
        // lo − hi ∈ (−2^N, 0): adding the modulus leaves the wrapped low
        // part plus one, the carry marking exactly 2^N
        r[s] = add::add_one_in_place(&mut r[..s]) as Word;
    } else {
        r[s] = 0;
    }
}

/// Recovers the signed negacyclic coefficients from the inverse-transformed
/// residues and accumulates them into the two's-complement product.
///
/// Each coefficient is `e_j·θ^(−j)/K`. With `ρ² = 2`, `θ = ρ^(2N/K)` and
/// `θ^K = −1`, the multiplier is `θ^(2K−j)·2^(2N−k_log) = ρ^t` where
/// `t = (2K − j)·(2N/K) + 2·(2N − k_log)` reduced modulo `4N` (the period
/// of `ρ`): `2^(t/2)` for even `t` and `ρ·2^((t−1)/2)` for odd `t` (passed
/// as the integer quotient `t/2`).
/// The true coefficient `v_j` (bounded by
/// `(j+1)·2^(2mW)`) satisfies `v_j ≡ r_j (mod 2^N+1)`; the representative is
/// `r_j` when the words at and above bit position `2mW` are `< j+1`, and
/// `r_j − (2^N+1)` (negative, two's complement) otherwise.
fn unwrap_and_accumulate(
    spec: &mut [Word],
    p: &Params,
    prod: &mut [Word],
    scaled: &mut [Word],
    aux: &mut [Word],
    unit: &mut [Word],
) {
    let stride = p.s + 1;
    let s = p.s;
    let two_m = 2 * p.m;
    let n = p.modulus_bits();
    let theta_step = p.twist_step();
    debug_assert!(two_m <= s);
    for j in 0..p.k {
        // coeff_j = e_j·θ^(−j)/K: a ρ-rotation by t (see above)
        let period = 4 * n;
        let t = ((2 * p.k as u64 - j as u64) * theta_step + 2 * (2 * n - p.k_log as u64)) % period;
        let spec_j = &spec[j * stride..(j + 1) * stride];
        match t % 2 {
            0 => residue::mul_pow2(scaled, spec_j, t / 2, unit),
            _ => residue::sqrt2_mul_pow2(scaled, spec_j, t / 2, aux, unit),
        }
        let need_sub = hi_nonzero_ge(&scaled[two_m..s + 1], (j + 1) as Word);

        let top: SignedWord = if need_sub {
            // r ← r − (2^N+1), as an `s+1`-word two's-complement negative
            if scaled[..s].iter().all(|&x| x == 0) {
                // r == 2^N ⇒ −1
                scaled[..s].fill(!0);
            } else {
                let borrow = add::sub_one_in_place(&mut scaled[..s]);
                debug_assert!(!borrow, "r_low ≠ 0 excludes an underflow");
            }
            -1
        } else {
            0
        };
        scaled[s] = top as Word;
        // the sign is remembered in the (now dead) spectrum slot for the
        // deferred sign-extension pass below
        spec[j * stride + s] = top as Word;

        let off = j * p.m;
        let carry = add::add_in_place(&mut prod[off..], &scaled[..s + 1]);
        debug_assert!(!carry, "the accumulator window absorbs every carry");
    }
    // deferred sign extensions: the sign extension of a negative coefficient
    // (−1 from its floor `j·m + s + 1` upward) is applied here instead of per
    // coefficient. The floors are visited highest first, so every ripple
    // terminates at the next mark or a nonzero accumulator word and the
    // total work stays linear in the product.
    for j in (0..p.k).rev() {
        if (spec[j * stride + s] as SignedWord) < 0 {
            let floor = j * p.m + s + 1;
            debug_assert!(floor < prod.len(), "the last floor lies inside the accumulator");
            let mut idx = floor;
            loop {
                let word = &mut prod[idx];
                if *word == 0 {
                    *word = !0;
                    idx += 1;
                } else {
                    *word -= 1;
                    break;
                }
            }
        }
    }
}

/// Whether the integer formed by `hi` (little-endian) is ≥ `bound`
/// (`1 ≤ bound < 2^W`).
fn hi_nonzero_ge(hi: &[Word], bound: Word) -> bool {
    for (i, &word) in hi.iter().enumerate().rev() {
        if word != 0 {
            if i > 0 {
                // hi ≥ 2^W > bound
                return true;
            }
            return word >= bound;
        }
    }
    false
}

#[cfg(test)]
mod tests;

#[cfg(feature = "tuning")]
pub(crate) mod tuning {
    use super::*;
    use crate::arch::word::Word;
    use crate::mul::ss::testing::{clock_hz, scratch, TestRng};
    use crate::Sign::Positive;
    use alloc::vec;
    use alloc::vec::Vec;

    /// Forced-parameter sweep for calibrating `Params::estimate`. Run with:
    ///   cargo bench -p dashu-int --features tuning --bench tuning -- bench_planner_sweep
    #[allow(clippy::let_underscore_must_use)]
    fn bench_planner_sweep() {
        let sizes: &[usize] = &[8_000, 17_000, 34_000, 68_000, 136_000, 272_000, 545_000];
        let reps = 3;
        // one operand set per size shared by all candidates
        let mut rng = TestRng(0x5EED);
        let operands: Vec<Vec<Word>> = sizes.iter().map(|&n| rng.words(n)).collect();
        // the widest budget covers every candidate
        let layout = sizes
            .iter()
            .map(|&n| {
                let total = 2 * n + 1;
                (MIN_LOG_K..=MAX_LOG_K)
                    .map(|k_log| pipeline_scratch_words(&Params::covering(k_log, total), 2))
                    .max_by_key(|l| l.size())
                    .unwrap()
            })
            .max_by_key(|l| l.size())
            .unwrap();
        let mut alloc = crate::memory::MemoryAllocation::new(layout);
        println!("sweep scratch: {} MiB", layout.size() >> 20);
        for (a, &n) in operands.iter().zip(sizes) {
            let total = 2 * n + 1;
            // independent oracle: the Toom-4 ladder (the public dispatcher
            // would route these sizes through the backend under test)
            let want = {
                let mut want = vec![0 as Word; 2 * n];
                let mut alloc = crate::memory::MemoryAllocation::new(
                    crate::mul::toom_4::memory_requirement_up_to(n),
                );
                let mut mem = alloc.memory();
                assert_eq!(
                    crate::mul::toom_4::add_signed_mul_same_len(
                        &mut want, Positive, a, a, &mut mem
                    ),
                    0
                );
                want
            };
            // every candidate once per round, the best round in cycles, so
            // that a drifting clock rate weighs on all of them alike
            let mut best = [f64::MAX; MAX_LOG_K + 1];
            let mut best_ms = [f64::MAX; MAX_LOG_K + 1];
            for _ in 0..reps {
                for k_log in MIN_LOG_K..=13 {
                    let p = Params::covering(k_log, total);
                    let mut got = vec![0 as Word; 2 * n];
                    let mut mem = alloc.memory();
                    let t = std::time::Instant::now();
                    let carry = mul_with(&mut got, Sign::Positive, a, a, &p, true, &mut mem);
                    let ms = t.elapsed().as_secs_f64() * 1e3;
                    let cycles = ms * 1e-3 * clock_hz(); // in Mcycles at run time

                    assert_eq!(carry, 0);
                    assert_eq!(got, want, "sweep mismatch at n={n} k_log={k_log}");
                    if cycles < best[k_log] {
                        best[k_log] = cycles;
                        best_ms[k_log] = ms;
                    }
                }
            }
            let mut line = String::new();
            for k_log in MIN_LOG_K..=13 {
                let p = Params::covering(k_log, total);
                line.push_str(&format!(
                    "  K={}:s={}:m={}: {:.1}Mcyc ({:.3}ms)/est{:.1}",
                    p.k,
                    p.s,
                    p.m,
                    best[k_log] / 1e6,
                    best_ms[k_log],
                    p.estimate() as f64 / 1e6
                ));
            }
            println!("n={n}:{line}");
        }
    }

    /// Stage timing of one multiplication. Run with:
    ///   cargo bench -p dashu-int --features tuning --bench tuning -- bench_stage_breakdown
    #[allow(clippy::let_underscore_must_use)]
    fn bench_stage_breakdown() {
        for la in [136_000usize, 545_000] {
            let p = Params::select(la, la);
            let stride = p.s + 1;
            let (k, m, s) = (p.k, p.m, p.s);
            let mut rng = TestRng(0x5EED);
            let a = rng.words(la);
            let b = rng.words(la);

            let mut a_t = vec![0 as Word; k * stride];
            let mut b_t = vec![0 as Word; k * stride];
            let (mut tmp, mut unit) = scratch(s);
            let mut scaled = vec![0 as Word; stride];
            let now = || std::time::Instant::now();
            let ms = |t: std::time::Duration| t.as_secs_f64() * 1e3;

            let t0 = now();
            load_twisted(&mut a_t, &a, &p, &mut tmp, &mut unit);
            load_twisted(&mut b_t, &b, &p, &mut tmp, &mut unit);
            let load = ms(t0.elapsed());

            let t1 = now();
            transform::forward_transform(&mut a_t, &p, &mut tmp, &mut unit);
            transform::forward_transform(&mut b_t, &p, &mut tmp, &mut unit);
            let fwd = ms(t1.elapsed());

            let mut pw = vec![0 as Word; 2 * s + 2];
            let pw_scratch = pointwise_budget(s).size() / core::mem::size_of::<Word>();
            let mut alloc =
                crate::memory::MemoryAllocation::new(memory::array_layout::<Word>(pw_scratch + 16));
            let mut pw_mem = alloc.memory();
            let t2 = now();
            pointwise_mul(&mut a_t, Some(&b_t), &p, &mut pw, &mut pw_mem);
            let pw_time = ms(t2.elapsed());

            let mut a_sq = vec![0 as Word; k * stride];
            load_twisted(&mut a_sq, &a, &p, &mut tmp, &mut unit);
            transform::forward_transform(&mut a_sq, &p, &mut tmp, &mut unit);
            let t3 = now();
            pointwise_mul(&mut a_sq, None, &p, &mut pw, &mut pw_mem);
            let pw_sqr = ms(t3.elapsed());

            let t4 = now();
            transform::inverse_transform(&mut a_t, &p, &mut tmp, &mut unit);
            let inv = ms(t4.elapsed());

            let mut prod = vec![0 as Word; k * m + s + 8];
            let t5 = now();
            unwrap_and_accumulate(&mut a_t, &p, &mut prod, &mut scaled, &mut tmp, &mut unit);
            let unw = ms(t5.elapsed());

            println!(
                "la={la} k_log={} K={k} m={m} s={s} | load+twist {load:.1}ms fwd×2 {fwd:.1}ms pointwise {pw_time:.1}ms (sqr {pw_sqr:.1}ms) inv {inv:.1}ms unwrap {unw:.1}ms",
                p.k_log
            );
        }
    }

    pub(crate) fn run(name: &str) -> Result<(), String> {
        match name {
            "bench_planner_sweep" => bench_planner_sweep(),
            "bench_stage_breakdown" => bench_stage_breakdown(),
            _ => return Err(format!("{name} is unavailable on this target or feature set")),
        }
        Ok(())
    }
}

#[cfg(feature = "tuning")]
pub(crate) use transform::tuning as transform_tuning;
