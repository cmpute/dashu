//! NTT-based multiplication for very large integers.
//!
//! Uses Number Theoretic Transforms over Proth primes of the form
//! `K * 2^N + 1` combined with the Chinese Remainder Theorem (CRT).

use crate::memory::MemoryAllocation;
use crate::{
    add,
    arch::word::{SignedWord, Word},
    memory::{self, Memory},
    Sign::{self, *},
};
use alloc::{alloc::Layout, boxed::Box, vec::Vec};
use core::mem;

pub mod crt;
pub mod pack;
pub mod transform;

use crate::arch::ntt::{
    B_PACK_CANDIDATES, B_PACK_MIN, CRT_INV_IJ, K, MAX_LOG_N, MODULI, OMEGA_MAX, P0, P1, P2,
};
use crate::mul::ntt::crt::{garner_combine, CrtAccum};
use num_modular::Reducer;

/// Minimum smaller-operand length (in words) for the NTT path.
///
/// Crossover with Toom-3 lies at ~3 200 words; chosen at 4 000 where
/// NTT is a clear 30%+ faster.
pub const THRESHOLD_NTT: usize = 4_000;

/// Largest operand length (in words) such that any two operands within it can be
/// multiplied by a single convolution.
///
/// The transform length is a power of two bounded by the 2-adic order of the primes
/// (`2^MAX_LOG_N` points). With one word per coefficient (the widest packing, which
/// yields the fewest coefficients) the product of operands of `la` and `lb` words has
/// `la + lb - 1` coefficients, so a convolution exists if and only if
/// `la + lb - 1 <= 2^MAX_LOG_N` (see [`fits`]). Larger products are split into pieces
/// of this length by the dispatcher.
///
/// With 64-bit words the bound is far beyond any addressable operand; with 32-bit words
/// it is `2^25` words (1 Gibit) per operand.
pub const MAX_OPERAND_LEN: usize = {
    let len = 1u64 << (MAX_LOG_N - 1);
    if len > (usize::MAX / 2) as u64 {
        usize::MAX / 2
    } else {
        len as usize
    }
};

/// Whether [`add_signed_mul`] can multiply operands of `a_len >= b_len` words: the
/// convolution it would run (of one chunk of the long operand when [`is_chunked`], of the
/// whole operands otherwise) must fit the largest transform, see [`MAX_OPERAND_LEN`].
#[inline]
pub fn fits(a_len: usize, b_len: usize) -> bool {
    let conv_a_len = if is_chunked(a_len, b_len) {
        2 * b_len as u64
    } else {
        a_len as u64
    };
    (conv_a_len + b_len as u64).saturating_sub(1) <= 1u64 << MAX_LOG_N
}

/// Select NTT parameters for operands with the given word lengths.
///
/// The operands must satisfy [`fits`].
///
/// Candidates are scored by estimated transform + pointwise + CRT work
/// (`k·n·log n` plus `k²·coeffs`), and the cheapest wins — except that a
/// candidate whose coefficients cross word boundaries (56/48 bits on 64-bit
/// targets, 20 bits on 32-bit targets, which pack through the bit-shift
/// path and can enable a two-prime transform) must beat the widest
/// feasible candidate by a 5% margin, because the score does not capture
/// its higher packing cost.
///
/// Returns `(b_pack, N, K_eff)`.
pub fn select_params(la_words: usize, lb_words: usize) -> (u32, usize, usize) {
    let word_bits = Word::BITS;
    let la_bits = la_words as u64 * word_bits as u64;
    let lb_bits = lb_words as u64 * word_bits as u64;
    let prod_2 = (MODULI[0] as u128) * (MODULI[1] as u128);

    let mut best: Option<(u32, usize, usize, f64)> = None;
    for &b_pack in B_PACK_CANDIDATES {
        let coeffs_a = (la_bits + b_pack as u64 - 1) / b_pack as u64;
        let coeffs_b = (lb_bits + b_pack as u64 - 1) / b_pack as u64;
        let total_coeffs = (coeffs_a + coeffs_b - 1) as usize;
        let n = total_coeffs.next_power_of_two().max(2);

        if (n.trailing_zeros()) > MAX_LOG_N {
            continue;
        }

        // Compute max coefficient value, guarding against u128 overflow for
        // b_pack = 64 where (2^64−1)² ≈ 2^128 and n/2 can push it past 2^128.
        let coeff_max = (1u128 << b_pack) - 1;
        let max_coeff = coeff_max
            .checked_mul(coeff_max)
            .and_then(|sq| (n as u128 / 2).checked_mul(sq));

        let k_eff = match max_coeff {
            Some(mc) if mc < prod_2 => 2,
            _ => K,
        };

        // Estimated work: k forward/inverse passes plus pointwise products
        // scale with k·n·log n; the CRT reconstruction with k²·coeffs.
        let log_n = n.trailing_zeros() as f64 + 8.0;
        let score = k_eff as f64 * n as f64 * log_n + (k_eff * k_eff) as f64 * total_coeffs as f64;

        // Candidates whose width crosses word boundaries pay a packing cost
        // the score does not model — require a clear win to displace the
        // current best.
        let crosses_words = b_pack % word_bits != 0;
        let takes = match best {
            None => true,
            Some((_, _, _, best_score)) => {
                score
                    < if crosses_words {
                        best_score * 0.95
                    } else {
                        best_score
                    }
            }
        };
        if takes {
            best = Some((b_pack, n, k_eff, score));
        }
    }

    let (b_pack, n, k_eff, _) = best.unwrap_or_else(|| {
        unreachable!(
            "operands of {} and {} words exceed the largest transform, \
            the dispatcher splits them into pieces",
            la_words, lb_words
        )
    });
    (b_pack, n, k_eff)
}

/// Estimate bit length from a word slice (excludes leading zeros).
pub fn bit_len(words: &[Word]) -> u64 {
    let leading_zeros = words.iter().rev().take_while(|&&w| w == 0).count();
    let used = words.len() - leading_zeros;
    if used == 0 {
        return 0;
    }
    let hi_word = words[used - 1];
    let hi_bits = Word::BITS - hi_word.leading_zeros();
    (used as u64 - 1) * Word::BITS as u64 + hi_bits as u64
}

/// Count number of coefficients needed for a given bit length.
pub fn coeff_count(bit_len: u64, b_pack: u32) -> usize {
    ((bit_len + b_pack as u64 - 1) / b_pack as u64) as usize
}

/// Worst-case scratch memory bound.
pub fn memory_requirement_up_to(total_len: usize, _smaller_len: usize) -> Layout {
    use crate::arch::ntt::Lane;

    let word_bits = Word::BITS;
    let max_coeffs =
        (total_len as u64 * word_bits as u64 + B_PACK_MIN as u64 - 1) / B_PACK_MIN as u64;
    let n_max = ((max_coeffs + 1) as usize).next_power_of_two().max(2);

    // Components at the widest selectable view (per prime: forward-transformed
    // b-hat, pointwise lanes, residues; plus the twiddle tables and the
    // product itself). With `n_max` bounded below by the transform size of
    // every selectable width, 12 * n_max covers the transform-side peak and
    // the +64 margin absorbs rounding.
    let b_hat = K * n_max;
    let lanes = 2 * n_max;
    let residues = K * n_max;
    // b-hat forward+inverse tables (2 * K/2 * n_max) and the pipeline's own
    // forward+inverse tables (2 * n_max/2).
    let twiddles = 4 * n_max;
    let product = total_len;

    let lane_bytes = mem::size_of::<Lane>();
    let word_bytes = mem::size_of::<Word>();

    let b_hat_words = b_hat * lane_bytes / word_bytes;
    let lanes_words = lanes * lane_bytes / word_bytes;
    let residues_words = residues * lane_bytes / word_bytes;
    let twiddles_words = twiddles * lane_bytes / word_bytes;
    let total_words = product + b_hat_words + lanes_words + residues_words + twiddles_words + 64;

    memory::array_layout::<Word>(total_words)
}

/// `c += sign * a * b` with equal-length operands.
///
/// Returns carry.
#[must_use]
#[inline]
pub fn add_signed_mul_same_len(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    memory: &mut Memory,
) -> SignedWord {
    let n = a.len();
    debug_assert!(b.len() == n && c.len() == 2 * n);
    add_signed_mul_conv(c, sign, a, b, memory)
}

/// `c += sign * a * b` (general, a may be longer than b).
///
/// When `a ≫ b` the implementation forks:
/// - If `b` is below [`THRESHOLD_NTT`], dispatch already routes to
///   `toom_3::add_signed_mul` (which uses
///   `add_signed_mul_split_into_chunks` from
///   [`helpers`](crate::mul::helpers)).
/// - If `b` is above [`THRESHOLD_NTT`], this function pre-transforms
///   `b` once per prime and reuses `b̂` across chunks of `a` via
///   [`add_signed_mul_chunked`].
///
/// Returns carry.
#[must_use]
#[inline]
pub fn add_signed_mul(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    memory: &mut Memory,
) -> SignedWord {
    debug_assert!(a.len() >= b.len() && c.len() == a.len() + b.len());
    if is_chunked(a.len(), b.len()) {
        return add_signed_mul_chunked(c, sign, a, b, memory);
    }
    add_signed_mul_conv(c, sign, a, b, memory)
}

/// The long operand is processed in chunks from this ratio of the operand lengths.
///
/// Up to a ratio of ~3.1 a single full-length convolution measures faster (the chunked
/// path would pay the b-hat and twiddle setup twice — once for the chunks, once in the
/// tail's own convolution), while from ~3.1 upward reusing b-hat across chunks wins and
/// the gap widens with the ratio.
pub const CHUNKING_RATIO: usize = 3;

/// Whether [`add_signed_mul`] processes the long operand (`a_len` words) in chunks,
/// re-dispatching the tail, rather than in a single convolution.
#[inline]
pub fn is_chunked(a_len: usize, b_len: usize) -> bool {
    a_len >= CHUNKING_RATIO * b_len
}

/// NTT multiplication with asymmetric chunking.
///
/// When `la > 2 * lb`, transform `b` once and reuse `b̂` across chunks
/// of `a`, reducing total transform work from O((la+lb)·log(la+lb))
/// to O(la + lb·log(lb)).
fn add_signed_mul_chunked(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    memory: &mut Memory,
) -> SignedWord {
    use crate::arch::ntt::Lane;
    use crate::mul::helpers::add_signed_mul_split_into_chunks;

    let lb = b.len();
    let chunk_len = lb * 2;

    // Parameters for chunk-sized transforms.
    let (b_pack, nn_chunk, k_eff) = select_params(chunk_len, lb); // a_chunk ≈ 2*lb

    // ---- Allocate long-lived buffers ----

    // Per-prime forward-transformed b̂ and cached twiddles (fwd + inv).
    // Twiddles depend only on (pi, nn_chunk, omega_max) — precompute
    // once so the per-chunk closure can copy instead of recomputing.
    let b_hat_len = k_eff * nn_chunk;
    let twiddle_len = k_eff * (nn_chunk / 2);
    let (b_hat, mut mem) = memory.allocate_slice_fill::<Lane>(b_hat_len, 0);
    let (fwd_tw_cache, mut mem) = mem.allocate_slice_fill::<Lane>(twiddle_len, 0);
    let (inv_tw_cache, mut mem) = mem.allocate_slice_fill::<Lane>(twiddle_len, 0);

    // ---- Transform b once per prime; also precompute twiddles ----
    let geom = NttGeometry {
        nn: nn_chunk,
        b_pack,
        k_eff,
        output_coeffs: 0, // unused by prepare_b_hat_and_twiddles
    };
    prepare_b_hat_and_twiddles(b_hat, fwd_tw_cache, inv_tw_cache, b, &geom, &mut mem);

    // ---- Setup for the closure ----
    let lb_bits = bit_len(b);
    let coeffs_b = coeff_count(lb_bits, b_pack);

    // ---- Chunked multiply ----
    add_signed_mul_split_into_chunks(
        c,
        sign,
        a,
        b,
        chunk_len,
        &mut mem,
        |c_slice, sign, a_chunk, b, mem| {
            let a_bits = bit_len(a_chunk);
            if a_bits == 0 {
                return 0;
            }
            let coeffs_a = coeff_count(a_bits, b_pack);
            let output_coeffs = coeffs_a + coeffs_b - 1;
            let out_words = a_chunk.len() + b.len();

            let geom = NttGeometry {
                nn: nn_chunk,
                b_pack,
                k_eff,
                output_coeffs,
            };
            run_ntt_pipeline(
                a_chunk,
                b_hat,
                fwd_tw_cache,
                inv_tw_cache,
                &geom,
                out_words,
                c_slice,
                sign,
                mem,
            )
        },
    )
}

/// Run the full NTT pipeline: allocate → per-prime transform → CRT → fold into `c_out`.
///
/// `b_hat`, `fwd_tw_cache`, and `inv_tw_cache` must have been precomputed by the
/// caller (pack + Montgomery convert + bit-reverse + forward-transform for `b_hat`;
/// forward/inverse twiddle tables for the caches).  See `transform_b_forward` and
/// `transform::precompute_twiddles`.
///
/// Shared body of `add_signed_mul_conv` and the per-chunk callback in
/// `add_signed_mul_chunked`.
#[allow(clippy::too_many_arguments)]
fn run_ntt_pipeline(
    a: &[Word],
    b_hat: &[crate::arch::ntt::Lane],
    fwd_tw_cache: &[crate::arch::ntt::Lane],
    inv_tw_cache: &[crate::arch::ntt::Lane],
    geom: &NttGeometry,
    out_words: usize,
    c_out: &mut [Word],
    sign: Sign,
    mem: &mut Memory,
) -> SignedWord {
    use crate::arch::ntt::Lane;

    let nn = geom.nn;
    let k_eff = geom.k_eff;

    let (prod, mut m) = mem.allocate_slice_fill::<Word>(out_words, 0);
    let (residues, mut m) = m.allocate_slice_fill::<Lane>(k_eff * nn, 0);
    let (a_lane, mut m) = m.allocate_slice_fill::<Lane>(nn, 0);
    let (b_lane, mut m) = m.allocate_slice_fill::<Lane>(nn, 0);
    let (fwd_twiddles, mut m) = m.allocate_slice_fill::<Lane>(nn / 2, 0);
    let (inv_twiddles, _) = m.allocate_slice_fill::<Lane>(nn / 2, 0);

    let mut ctx = TransformCtx {
        a_lane,
        b_lane,
        fwd_twiddles,
        inv_twiddles,
        geom: NttGeometry { ..*geom },
    };

    for pi in 0..k_eff {
        let tw_off = pi * (nn / 2);
        ctx.fwd_twiddles
            .copy_from_slice(&fwd_tw_cache[tw_off..tw_off + nn / 2]);
        ctx.inv_twiddles
            .copy_from_slice(&inv_tw_cache[tw_off..tw_off + nn / 2]);

        let b_hat_slice = &b_hat[pi * nn..(pi + 1) * nn];

        match pi {
            0 => process_prime(a, b_hat_slice, &mut ctx, residues, pi, &P0),
            1 => process_prime(a, b_hat_slice, &mut ctx, residues, pi, &P1),
            2 => process_prime(a, b_hat_slice, &mut ctx, residues, pi, &P2),
            _ => unreachable!(),
        }
    }

    do_crt::<crate::arch::word::TripleWord>(prod, residues, &ctx.geom, &MODULI, &CRT_INV_IJ);

    match sign {
        Positive => add::add_signed_in_place(&mut c_out[..out_words], Positive, &prod[..out_words]),
        Negative => add::add_signed_in_place(&mut c_out[..out_words], Negative, &prod[..out_words]),
    }
}

/// Core implementation: c += sign * a * b.
///
/// Does a single NTT convolution of the full operands (no chunking).
fn add_signed_mul_conv(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    memory: &mut Memory,
) -> SignedWord {
    use crate::arch::ntt::Lane;

    let la = a.len();
    let lb = b.len();

    debug_assert!(la > 0 && lb > 0);
    let la_bits = bit_len(a);
    let lb_bits = bit_len(b);
    if la_bits == 0 || lb_bits == 0 {
        // Either operand is all-zero, so `a·b = 0` and `c += sign·a·b` is a no-op (carry 0, `c`
        // unchanged). Reachable from `div_rem` multiplying a zero partial quotient/operand.
        return 0;
    }
    let (b_pack, nn, k_eff) = select_params(la, lb);

    let coeffs_a = coeff_count(la_bits, b_pack);
    let coeffs_b = coeff_count(lb_bits, b_pack);
    let output_coeffs = coeffs_a + coeffs_b - 1;

    // Pre-transform b and precompute twiddles.
    let b_hat_len = k_eff * nn;
    let twiddle_len = k_eff * (nn / 2);
    let (b_hat, mut mem) = memory.allocate_slice_fill::<Lane>(b_hat_len, 0);
    let (fwd_tw_cache, mut mem) = mem.allocate_slice_fill::<Lane>(twiddle_len, 0);
    let (inv_tw_cache, mut mem) = mem.allocate_slice_fill::<Lane>(twiddle_len, 0);

    let geom = NttGeometry {
        nn,
        b_pack,
        k_eff,
        output_coeffs,
    };
    prepare_b_hat_and_twiddles(b_hat, fwd_tw_cache, inv_tw_cache, b, &geom, &mut mem);
    run_ntt_pipeline(a, b_hat, fwd_tw_cache, inv_tw_cache, &geom, la + lb, c, sign, &mut mem)
}

/// An operand pre-transformed for the NTT pipeline (per-prime forward spectra
/// plus the forward/inverse twiddle caches for the geometry it was prepared
/// with), so that repeated multiplications involving the same operand — for
/// example the fixed divisor of a block reduction — pay its transform once
/// instead of once per multiplication.
///
/// Created by [`prepare_operand`] (over per-call memory) or
/// [`PackedOperand::prepared`] (over owned packed spectra); consumed by
/// [`add_signed_mul_with_prepared`] and
/// [`add_signed_mul_same_len_with_prepared`]. The spectra live in memory
/// handed out by the caller's `Memory` allocation and
/// borrow it.
pub struct PreparedOperand<'a> {
    b_hat: &'a [crate::arch::ntt::Lane],
    fwd_tw_cache: &'a [crate::arch::ntt::Lane],
    inv_tw_cache: &'a [crate::arch::ntt::Lane],
    b_pack: u32,
    nn: usize,
    k_eff: usize,
    /// Bit length of the prepared operand at preparation time.
    b_bits: u64,
    /// Word length of the prepared operand.
    b_len: usize,
    /// Word length of the varying side the geometry was selected for.
    a_len: usize,
}

impl PreparedOperand<'_> {
    /// Word length of the prepared operand.
    pub fn b_len(&self) -> usize {
        self.b_len
    }

    /// Word length of the varying side the geometry was selected for; a
    /// prepared operand may only be paired with a varying side of exactly
    /// this length.
    pub fn a_len(&self) -> usize {
        self.a_len
    }
}

/// Split one contiguous spectra region (see [`PackedOperand`]) into the three
/// prepared views.
fn split_spectra(
    cache: &mut [crate::arch::ntt::Lane],
    k_eff: usize,
    nn: usize,
) -> (
    &mut [crate::arch::ntt::Lane],
    &mut [crate::arch::ntt::Lane],
    &mut [crate::arch::ntt::Lane],
) {
    let (b_hat, rest) = cache.split_at_mut(k_eff * nn);
    let (fwd_tw_cache, inv_tw_cache) = rest.split_at_mut(k_eff * (nn / 2));
    (b_hat, fwd_tw_cache, inv_tw_cache)
}

/// Transform `b`'s spectra and the pipeline twiddles into the three views of a
/// contiguous `2 * k_eff * nn`-lane region ([`split_spectra`]).
fn prepare_spectra_into(
    b_hat: &mut [crate::arch::ntt::Lane],
    fwd_tw_cache: &mut [crate::arch::ntt::Lane],
    inv_tw_cache: &mut [crate::arch::ntt::Lane],
    b_pack: u32,
    nn: usize,
    k_eff: usize,
    b: &[Word],
) {
    let geom = NttGeometry {
        nn,
        b_pack,
        k_eff,
        output_coeffs: 0, // unused by prepare_b_hat_and_twiddles
    };
    // The preparation's temporary lanes live in their own short-lived
    // allocation: the cache slices above borrow the caller's memory for 'a and
    // cannot lend it out again.
    let mut scratch_allocation =
        MemoryAllocation::new(memory::array_layout::<crate::arch::ntt::Lane>(2 * nn));
    prepare_b_hat_and_twiddles(
        b_hat,
        fwd_tw_cache,
        inv_tw_cache,
        b,
        &geom,
        &mut scratch_allocation.memory(),
    );
}

/// An operand pre-transformed for the NTT pipeline, in **owned** storage.
///
/// The [`PreparedOperand`] borrows the caller's per-call `Memory`, which ties
/// it to one call; callers that keep a fixed multiplier across calls (a
/// modular ring's constants, for example) hold a `PackedOperand` instead and
/// construct a per-call [`PreparedOperand`] view with
/// [`PackedOperand::prepared`] — the transform pipeline only reads through it.
#[derive(Clone, Debug)]
pub struct PackedOperand {
    packed: Box<[crate::arch::ntt::Lane]>,
    b_pack: u32,
    nn: usize,
    k_eff: usize,
    /// Bit length of the prepared operand at preparation time.
    b_bits: u64,
    /// Word length of the prepared operand.
    b_len: usize,
    /// Word length of the varying side the geometry was selected for.
    a_len: usize,
}

impl PackedOperand {
    /// Pre-transform `b` for repeated use as the fixed side against varying
    /// sides of exactly `a_len` words, in owned storage.
    pub fn pack(a_len: usize, b: &[Word]) -> Self {
        use crate::arch::ntt::Lane;

        let lb = b.len();
        let (b_pack, nn, k_eff) = select_params(a_len, lb);
        let mut allocation = MemoryAllocation::new(memory::array_layout::<Lane>(2 * k_eff * nn));
        let mut mem = allocation.memory();
        let (cache, _) = mem.allocate_slice_fill::<Lane>(2 * k_eff * nn, 0);
        let (b_hat, fwd_tw_cache, inv_tw_cache) = split_spectra(&mut *cache, k_eff, nn);
        prepare_spectra_into(b_hat, fwd_tw_cache, inv_tw_cache, b_pack, nn, k_eff, b);
        Self {
            packed: Vec::from(&*cache).into_boxed_slice(),
            b_pack,
            nn,
            k_eff,
            b_bits: bit_len(b),
            b_len: lb,
            a_len,
        }
    }

    /// A per-call view over the packed spectra, borrowing `self` (the
    /// pipeline reads the caches; only preparation writes them).
    pub fn prepared(&self) -> PreparedOperand<'_> {
        let (b_hat, rest) = self.packed.split_at(self.k_eff * self.nn);
        let (fwd_tw_cache, inv_tw_cache) = rest.split_at(self.k_eff * (self.nn / 2));
        PreparedOperand {
            b_hat,
            fwd_tw_cache,
            inv_tw_cache,
            b_pack: self.b_pack,
            nn: self.nn,
            k_eff: self.k_eff,
            b_bits: self.b_bits,
            b_len: self.b_len,
            a_len: self.a_len,
        }
    }
}

/// Pre-transform an operand for repeated use with
/// [`add_signed_mul_with_prepared`].
///
/// The convolution geometry is selected for the shape `(a_len, b.len())` where
/// `a_len` is the length of the varying side the caller intends to pair with
/// this operand; every later call must pass a varying side of exactly
/// `a_len` words.
pub fn prepare_operand<'a>(
    a_len: usize,
    b: &[Word],
    memory: &'a mut Memory<'a>,
) -> PreparedOperand<'a> {
    use crate::arch::ntt::Lane;

    let lb = b.len();
    let lb_bits = bit_len(b);
    let (b_pack, nn, k_eff) = select_params(a_len, lb);

    // One contiguous region for the spectra and both twiddle caches, split into
    // the three views (a single chained allocation could not lend the slices for
    // 'a).
    let (cache, _): (&'a mut [Lane], Memory<'a>) =
        memory.allocate_slice_fill::<Lane>(2 * k_eff * nn, 0);
    let (b_hat, fwd_tw_cache, inv_tw_cache) = split_spectra(cache, k_eff, nn);
    prepare_spectra_into(b_hat, fwd_tw_cache, inv_tw_cache, b_pack, nn, k_eff, b);

    PreparedOperand {
        b_hat,
        fwd_tw_cache,
        inv_tw_cache,
        b_pack,
        nn,
        k_eff,
        b_bits: lb_bits,
        b_len: lb,
        a_len,
    }
}

/// `c += sign * a * prepared` for a caller-chosen varying side `a` of exactly
/// the length the operand was prepared for.
///
/// Returns carry.
#[must_use]
pub fn add_signed_mul_with_prepared(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    prepared: &PreparedOperand<'_>,
    memory: &mut Memory<'_>,
) -> SignedWord {
    let a_bits = bit_len(a);
    if a_bits == 0 || prepared.b_bits == 0 {
        return 0;
    }
    let coeffs_a = coeff_count(a_bits, prepared.b_pack);
    let coeffs_b = coeff_count(prepared.b_bits, prepared.b_pack);
    let output_coeffs = coeffs_a + coeffs_b - 1;
    let out_words = a.len() + prepared.b_len;

    let geom = NttGeometry {
        nn: prepared.nn,
        b_pack: prepared.b_pack,
        k_eff: prepared.k_eff,
        output_coeffs,
    };
    run_ntt_pipeline(
        a,
        prepared.b_hat,
        prepared.fwd_tw_cache,
        prepared.inv_tw_cache,
        &geom,
        out_words,
        c,
        sign,
        memory,
    )
}

/// [`add_signed_mul_same_len`] with a pre-transformed operand.
///
/// Returns carry.
#[must_use]
#[inline]
pub fn add_signed_mul_same_len_with_prepared(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    prepared: &PreparedOperand<'_>,
    memory: &mut Memory<'_>,
) -> SignedWord {
    let n = a.len();
    debug_assert!(prepared.b_len == n && c.len() == 2 * n);
    add_signed_mul_with_prepared(c, sign, a, prepared, memory)
}

/// CRT + accumulate, generic over the accumulator type.
pub fn do_crt<A: CrtAccum>(
    prod: &mut [Word],
    residues: &[A::Lane],
    geom: &NttGeometry,
    primes: &[A::Lane; K],
    crt_inv: &[[A::Lane; K]; K],
) {
    let g = geom;
    for k in 0..g.output_coeffs {
        let mut coeff_residues = [A::Lane::default(); 3];
        #[allow(clippy::needless_range_loop)]
        for pi in 0..g.k_eff {
            coeff_residues[pi] = residues[pi * g.nn + k];
        }
        let crt_val = garner_combine::<A>(&coeff_residues[..g.k_eff], crt_inv, primes);
        let mut crt_buf = [Word::default(); 6];
        let crt_n = crt_val.write_words(&mut crt_buf);
        add_shifted_to_prod(prod, &crt_buf[..crt_n as usize], k, g.b_pack);
    }
}

/// Geometry constants for an NTT pipeline invocation.
pub struct NttGeometry {
    pub nn: usize,
    pub b_pack: u32,
    pub k_eff: usize,
    pub output_coeffs: usize,
}

/// Scratch buffers and geometry for the per-prime NTT pipeline.
struct TransformCtx<'a> {
    a_lane: &'a mut [crate::arch::ntt::Lane],
    b_lane: &'a mut [crate::arch::ntt::Lane],
    fwd_twiddles: &'a mut [crate::arch::ntt::Lane],
    inv_twiddles: &'a mut [crate::arch::ntt::Lane],
    geom: NttGeometry,
}

/// Transform `b` and leave the result in `b_lane` (forward-transformed,
/// Montgomery form).  `fwd_twiddles` must already be precomputed.
fn transform_b_forward<R: Reducer<crate::arch::ntt::Lane>>(
    b_lane: &mut [crate::arch::ntt::Lane],
    b: &[Word],
    nn: usize,
    b_pack: u32,
    fwd_twiddles: &[crate::arch::ntt::Lane],
    r: &R,
) {
    pack::pack(b_lane, b, b_pack, nn);
    for c in b_lane[..nn].iter_mut() {
        *c = r.transform(*c);
    }
    transform::bit_reverse(&mut b_lane[..nn]);
    transform::forward(&mut b_lane[..nn], fwd_twiddles, r);
}

/// Pre-transform `b` and precompute twiddles, storing results into the
/// pre-allocated cache slices.
///
/// `b_hat` must have length `geom.k_eff * geom.nn`, `fwd_tw_cache` and
/// `inv_tw_cache` each `geom.k_eff * (geom.nn / 2)`.
fn prepare_b_hat_and_twiddles(
    b_hat: &mut [crate::arch::ntt::Lane],
    fwd_tw_cache: &mut [crate::arch::ntt::Lane],
    inv_tw_cache: &mut [crate::arch::ntt::Lane],
    b: &[Word],
    geom: &NttGeometry,
    mem: &mut Memory,
) {
    use crate::arch::ntt::Lane;

    let nn = geom.nn;
    let b_pack = geom.b_pack;
    let k_eff = geom.k_eff;

    for (pi, &omega) in OMEGA_MAX.iter().enumerate().take(k_eff) {
        let (b_lane, mut rest) = mem.allocate_slice_fill::<Lane>(nn, 0);
        let (fwd_tw, mut rest) = rest.allocate_slice_fill::<Lane>(nn / 2, 0);
        let (inv_tw, _) = rest.allocate_slice_fill::<Lane>(nn / 2, 0);

        match pi {
            0 => {
                transform::precompute_twiddles(fwd_tw, nn, omega, false, &P0);
                transform::precompute_twiddles(inv_tw, nn, omega, true, &P0);
                transform_b_forward(b_lane, b, nn, b_pack, fwd_tw, &P0);
            }
            1 => {
                transform::precompute_twiddles(fwd_tw, nn, omega, false, &P1);
                transform::precompute_twiddles(inv_tw, nn, omega, true, &P1);
                transform_b_forward(b_lane, b, nn, b_pack, fwd_tw, &P1);
            }
            2 => {
                transform::precompute_twiddles(fwd_tw, nn, omega, false, &P2);
                transform::precompute_twiddles(inv_tw, nn, omega, true, &P2);
                transform_b_forward(b_lane, b, nn, b_pack, fwd_tw, &P2);
            }
            _ => unreachable!(),
        }

        let b_off = pi * nn;
        let tw_off = pi * (nn / 2);
        b_hat[b_off..b_off + nn].copy_from_slice(b_lane);
        fwd_tw_cache[tw_off..tw_off + nn / 2].copy_from_slice(fwd_tw);
        inv_tw_cache[tw_off..tw_off + nn / 2].copy_from_slice(inv_tw);
    }
}

/// Per-prime NTT pipeline.
///
/// `b_hat_slice` must already be forward-transformed (packed, Montgomery
/// form, bit-reversed).  `ctx.fwd_twiddles` and `ctx.inv_twiddles` must
/// already be precomputed.
fn process_prime<R: Reducer<crate::arch::ntt::Lane>>(
    a: &[Word],
    b_hat_slice: &[crate::arch::ntt::Lane],
    ctx: &mut TransformCtx<'_>,
    residues: &mut [crate::arch::ntt::Lane],
    pi: usize,
    r: &R,
) {
    let nn = ctx.geom.nn;
    let b_pack = ctx.geom.b_pack;

    // Transform a
    pack::pack(ctx.a_lane, a, b_pack, nn);
    for c in ctx.a_lane[..nn].iter_mut() {
        *c = r.transform(*c);
    }
    transform::bit_reverse(&mut ctx.a_lane[..nn]);
    transform::forward(&mut ctx.a_lane[..nn], ctx.fwd_twiddles, r);

    // Copy pre-transformed b
    ctx.b_lane[..nn].copy_from_slice(b_hat_slice);

    transform::pointwise_mul(&mut ctx.a_lane[..nn], &ctx.b_lane[..nn], r);
    transform::inverse(&mut ctx.a_lane[..nn], ctx.inv_twiddles, r);
    for c in ctx.a_lane[..nn].iter_mut() {
        *c = r.residue(*c);
    }

    let offset = pi * nn;
    residues[offset..offset + nn].copy_from_slice(&ctx.a_lane[..nn]);
}

/// Add a CRT value (as `Word`-sized limbs) to `prod`, shifted left by
/// `k * b_pack` bits.
///
/// Words of the shifted value that lie beyond the end of `prod` are dropped (they are zero
/// whenever the full product fits in `prod`).
pub fn add_shifted_to_prod(prod: &mut [Word], words: &[Word], k: usize, b_pack: u32) {
    let shift_bits = k as u64 * b_pack as u64;
    let start_idx = (shift_bits / Word::BITS as u64) as usize;
    let bit_shift = (shift_bits % Word::BITS as u64) as u32;
    if start_idx >= prod.len() {
        return;
    }

    // Add the shifted value limb by limb. `spill` holds the bits of the previous word that were
    // shifted across the word boundary, and `carry` is the carry of the previous limb addition:
    // both belong to the current position.
    let mut spill: Word = 0;
    let mut carry = false;
    let mut dest = prod[start_idx..].iter_mut();
    for &word in words {
        let limb = (word << bit_shift) | spill;
        spill = if bit_shift == 0 {
            0
        } else {
            word >> (Word::BITS - bit_shift)
        };
        let slot = match dest.next() {
            Some(slot) => slot,
            None => return,
        };
        let (sum, c1) = slot.overflowing_add(limb);
        let (sum, c2) = sum.overflowing_add(Word::from(carry));
        *slot = sum;
        carry = c1 | c2;
    }

    // The spilled top bits and the carry, then the carry alone, ripple through the higher words.
    let mut pending = spill;
    for slot in dest {
        if pending == 0 && !carry {
            break;
        }
        let (sum, c1) = slot.overflowing_add(pending);
        let (sum, c2) = sum.overflowing_add(Word::from(carry));
        *slot = sum;
        carry = c1 | c2;
        pending = 0;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[cfg(not(feature = "std"))]
    use alloc::vec;
    #[cfg(not(feature = "std"))]
    use alloc::vec::Vec;

    #[test]
    fn test_select_params_small() {
        let (b_pack, n, k_eff) = select_params(10, 10);
        assert!(b_pack >= B_PACK_MIN);
        assert!(n >= 2 && n.is_power_of_two());
        assert!((2..=K).contains(&k_eff));
    }

    #[test]
    fn test_select_params_large() {
        let (b_pack, n, _k_eff) = select_params(THRESHOLD_NTT, THRESHOLD_NTT);
        assert!(b_pack >= B_PACK_MIN);
        assert!(n.is_power_of_two());
        let coeffs_a =
            (THRESHOLD_NTT * Word::BITS as usize + b_pack as usize - 1) / b_pack as usize;
        let coeffs_b = coeffs_a;
        let min_n = (coeffs_a + coeffs_b).next_power_of_two().max(2);
        assert!(n >= min_n, "n={n} < min_n={min_n}");
    }

    #[test]
    fn test_select_params_true_headroom() {
        // For two-prime selections, verify the tighter true bound (min
        // coefficient count per output) fits the two-prime product. Three-
        // prime selections are statically safe: the bound is bounded by
        // 2^(MAX_LOG_N + 2*Word::BITS) < p0*p1*p2.
        for la in [1000, 4096, 10000, 16384, 40000] {
            for lb in [la, la / 2, la / 8] {
                let (b_pack, n, k_eff) = select_params(la, lb);
                assert!(n.is_power_of_two());
                assert!((2..=K).contains(&k_eff));
                if k_eff == 2 {
                    let prod_2: u128 = MODULI[0] as u128 * MODULI[1] as u128;
                    let bits_a = la as u64 * Word::BITS as u64;
                    let bits_b = lb as u64 * Word::BITS as u64;
                    let ca = (bits_a + b_pack as u64 - 1) / b_pack as u64;
                    let cb = (bits_b + b_pack as u64 - 1) / b_pack as u64;
                    let coeff_max_sq = ((1u128 << b_pack) - 1).pow(2);
                    let min_count = ca.min(cb) as u128;
                    assert!(
                        min_count.saturating_mul(coeff_max_sq) < prod_2,
                        "headroom violated: la={la} lb={lb} b_pack={b_pack}"
                    );
                } else {
                    assert!(n.trailing_zeros() <= MAX_LOG_N);
                }
            }
        }
    }

    // Word-crossing candidates (56/48 bits on 64-bit, 20 bits on 32-bit
    // targets) are the only widths that can select a two-prime transform.
    #[test]
    #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
    fn test_select_params_exercises_two_primes() {
        // Somewhere in the practical size range the volume-based selection
        // must pick a word-crossing width with k_eff = 2, so the two-prime
        // CRT path stays exercised by the regular differential tests. The
        // 4608/5000/8600 points land in the buckets where the crossing
        // width keeps the power-of-two transform size (the winning case).
        let mut found = false;
        for la in [
            64, 128, 256, 512, 1000, 2000, 3000, 4000, 4608, 5000, 6000, 8000, 8600,
        ] {
            let (_, _, k_eff) = select_params(la, la);
            if k_eff == 2 {
                found = true;
            }
        }
        assert!(found, "no two-prime selection found in the size sweep");
    }

    #[test]
    fn test_select_params_covers_all_widths() {
        // Every candidate width must be the winner somewhere in the sweep
        // (the aligned width wins where a crossing width would need a
        // larger transform, and vice versa), and every selection must be
        // structurally valid.
        let mut seen = vec![false; B_PACK_CANDIDATES.len()];
        for la in (64..16384).step_by(64) {
            let (b_pack, n, k_eff) = select_params(la, la);
            let pos = B_PACK_CANDIDATES
                .iter()
                .position(|&w| w == b_pack)
                .expect("selected width must be a candidate");
            assert!(n.is_power_of_two() && n >= 2);
            assert!((2..=K).contains(&k_eff));
            seen[pos] = true;
        }
        assert!(seen.iter().all(|&s| s), "some packing width is never selected");
    }

    #[test]
    fn test_add_shifted_to_prod_carries() {
        // Reference: add `value << shift` bit by bit.
        fn reference(prod: &mut [Word], words: &[Word], shift: usize) {
            for (i, &w) in words.iter().enumerate() {
                for bit in 0..Word::BITS as usize {
                    if w >> bit & 1 == 0 {
                        continue;
                    }
                    let pos = shift + i * Word::BITS as usize + bit;
                    let mut idx = pos / Word::BITS as usize;
                    let mut add: Word = 1 << (pos % Word::BITS as usize);
                    while add != 0 && idx < prod.len() {
                        let (sum, c) = prod[idx].overflowing_add(add);
                        prod[idx] = sum;
                        add = Word::from(c);
                        idx += 1;
                    }
                }
            }
        }

        let values: [&[Word]; 6] = [
            &[1],
            &[Word::MAX],
            &[Word::MAX, Word::MAX],
            &[Word::MAX, Word::MAX, Word::MAX],
            &[0, Word::MAX, 1],
            &[1 << (Word::BITS - 1), 0, Word::MAX],
        ];
        let fills: [Word; 3] = [0, Word::MAX, Word::MAX - 1];
        for b_pack in [Word::BITS, Word::BITS - 8, Word::BITS - 12, B_PACK_MIN] {
            for k in 0..6 {
                for words in values {
                    for fill in fills {
                        for low in [0, 1, Word::MAX] {
                            let mut prod = [fill; 12];
                            prod[0] = low;
                            prod[11] = 0;
                            let mut expected = prod;
                            reference(&mut expected, words, k * b_pack as usize);
                            add_shifted_to_prod(&mut prod, words, k, b_pack);
                            assert_eq!(
                                prod, expected,
                                "b_pack = {b_pack}, k = {k}, words = {words:?}, fill = {fill}"
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn test_bit_len() {
        assert_eq!(bit_len(&[]), 0);
        assert_eq!(bit_len(&[0]), 0);
        assert_eq!(bit_len(&[1]), 1);
    }

    #[test]
    fn test_ntt_sign_negative() {
        let a: Vec<Word> = (0..30).map(|i| (i as Word + 1) * 100).collect();
        let b: Vec<Word> = (0..30).map(|i| (i as Word + 1) * 200).collect();

        let mut c = vec![0u64 as Word; a.len() + b.len()];
        let layout = memory_requirement_up_to(c.len(), b.len());
        let mut alloc = crate::memory::MemoryAllocation::new(layout);
        let mut memory = alloc.memory();
        let _ = add_signed_mul_conv(&mut c, Positive, &a, &b, &mut memory);

        let layout2 = memory_requirement_up_to(c.len(), b.len());
        let mut alloc2 = crate::memory::MemoryAllocation::new(layout2);
        let mut memory2 = alloc2.memory();
        let _ = add_signed_mul_conv(&mut c, Negative, &a, &b, &mut memory2);

        assert!(c.iter().all(|&w| w == 0));
    }

    /// Naive schoolbook multiplication for comparison.
    fn schoolbook_mul(a: &[Word], b: &[Word]) -> Vec<Word> {
        let mut c = vec![0u64 as Word; a.len() + b.len()];
        for (i, &ai) in a.iter().enumerate() {
            let mut carry: u128 = 0;
            for (j, &bj) in b.iter().enumerate() {
                let idx = i + j;
                let prod = (ai as u128) * (bj as u128) + (c[idx] as u128) + carry;
                c[idx] = prod as Word;
                carry = prod >> Word::BITS;
            }
            let mut k = i + b.len();
            while carry != 0 {
                let sum = (c[k] as u128) + carry;
                c[k] = sum as Word;
                carry = sum >> Word::BITS;
                k += 1;
            }
        }
        c
    }

    fn run_ntt_vs_schoolbook(la: usize, lb: usize) {
        let a: Vec<Word> = (0..la)
            .map(|i| (i as Word + 1).wrapping_mul(0x9E3779B97F4A7C15u64 as Word))
            .collect();
        let b: Vec<Word> = (0..lb)
            .map(|i| (i as Word + 1).wrapping_mul(0xC6A4A7935BD1E995u64 as Word))
            .collect();
        let expected = schoolbook_mul(&a, &b);

        let mut c = vec![0u64 as Word; a.len() + b.len()];
        let layout = memory_requirement_up_to(c.len(), b.len());
        let mut alloc = crate::memory::MemoryAllocation::new(layout);
        let mut memory = alloc.memory();
        let carry = add_signed_mul_conv(&mut c, Positive, &a, &b, &mut memory);
        assert_eq!(carry, 0, "carry should be 0");
        assert_eq!(&c[..], &expected[..], "NTT mismatch: la={la}, lb={lb}");
    }

    #[test]
    fn test_ntt_vs_schoolbook_equal() {
        for &len in &[20, 30, 50, 64, 100, 128] {
            run_ntt_vs_schoolbook(len, len);
        }
    }

    #[test]
    fn test_ntt_vs_schoolbook_unequal() {
        for &(la, lb) in &[(30, 20), (50, 30), (100, 50), (128, 64), (100, 20)] {
            run_ntt_vs_schoolbook(la, lb);
        }
    }

    #[test]
    fn test_ntt_vs_schoolbook_asymmetric() {
        for &(la, lb) in &[(200, 30), (150, 20)] {
            run_ntt_vs_schoolbook(la, lb);
        }
    }

    #[test]
    fn test_ntt_all_ones() {
        for &len in &[20, 50] {
            let a = vec![Word::MAX; len];
            let b = vec![Word::MAX; len];
            let expected = schoolbook_mul(&a, &b);

            let mut c = vec![0u64 as Word; a.len() + b.len()];
            let layout = memory_requirement_up_to(c.len(), b.len());
            let mut alloc = crate::memory::MemoryAllocation::new(layout);
            let mut memory = alloc.memory();
            add_signed_mul_conv(&mut c, Positive, &a, &b, &mut memory);
            assert_eq!(&c[..], &expected[..], "all-ones mismatch len={len}");
        }
    }

    #[test]
    fn test_ntt_high_low_zero_limbs() {
        let mut a = vec![0u64 as Word; 80];
        let mut b = vec![0u64 as Word; 80];
        for i in 20..60 {
            a[i] = (i as Word + 1).wrapping_mul(0xDEADBEEF);
            b[i] = (i as Word + 1).wrapping_mul(0xCAFEBABE);
        }
        let expected = schoolbook_mul(&a, &b);

        let mut c = vec![0u64 as Word; a.len() + b.len()];
        let layout = memory_requirement_up_to(c.len(), b.len());
        let mut alloc = crate::memory::MemoryAllocation::new(layout);
        let mut memory = alloc.memory();
        add_signed_mul_conv(&mut c, Positive, &a, &b, &mut memory);
        assert_eq!(&c[..], &expected[..], "sparse operand mismatch");
    }
}

#[cfg(all(test, feature = "std"))]
mod prepared_tests {
    use super::*;
    use crate::memory::MemoryAllocation;
    use crate::test_utils::pattern_words;
    use alloc::vec;

    /// The prepared variants must produce bit-identical results to the
    /// plain convolutions for every shape they are used with.
    #[test]
    fn prepared_matches_plain() {
        for &(a_len, b_len) in &[
            (4_100usize, 4_100),
            (5_400, 4_100),
            (5_400, 4_200),
            // the exact step-2 shapes of the block kernel: (n+1) x n with an
            // all-ones divisor (the wrap-around-friendly worst case) and a
            // small top word on the varying side (the carry word of the estimate)
            (5337, 5336),
            (4202, 4201),
        ] {
            let (a, b) = if b_len == a_len - 1 {
                // step-2 shape: b = all ones (worst-case divisor), a's top word tiny
                let mut a_ = pattern_words(a_len, 0x1111_2222_3333_4445);
                a_[a_len - 1] = 1;
                let b_ = vec![Word::MAX; b_len];
                (a_, b_)
            } else {
                (
                    pattern_words(a_len, 0x0123_4567_89ab_cdef),
                    pattern_words(b_len, 0xfedc_ba98_7654_3211),
                )
            };

            // plain conv
            let mut c_plain = vec![0 as Word; a_len + b_len];
            let layout = memory_requirement_up_to(a_len + b_len, b_len);
            let mut allocation = MemoryAllocation::new(layout);
            let _carry = add_signed_mul(&mut c_plain, Positive, &a, &b, &mut allocation.memory());

            // prepared conv (prepared side = b, varying side = a)
            let mut prepared_alloc =
                MemoryAllocation::new(memory::array_layout::<crate::arch::ntt::Lane>(
                    2 * select_params(a_len, b_len).2 * select_params(a_len, b_len).1,
                ));
            let mem = &mut prepared_alloc.memory();
            let prepared = prepare_operand(a_len, &b, mem);
            let mut c_prepared = vec![0 as Word; a_len + b_len];
            let mut allocation = MemoryAllocation::new(layout);
            let _carry = add_signed_mul_with_prepared(
                &mut c_prepared,
                Positive,
                &a,
                &prepared,
                &mut allocation.memory(),
            );
            assert_eq!(c_plain, c_prepared, "a={a_len} b={b_len}");

            // same_len prepared
            if a_len == b_len {
                let mut c_plain2 = vec![0 as Word; 2 * a_len];
                let mut allocation = MemoryAllocation::new(layout);
                let _carry2 = add_signed_mul_same_len(
                    &mut c_plain2,
                    Positive,
                    &a,
                    &b,
                    &mut allocation.memory(),
                );
                let mut c_prepared2 = vec![0 as Word; 2 * a_len];
                let mut allocation = MemoryAllocation::new(layout);
                let _carry2 = add_signed_mul_same_len_with_prepared(
                    &mut c_prepared2,
                    Positive,
                    &a,
                    &prepared,
                    &mut allocation.memory(),
                );
                assert_eq!(c_plain2, c_prepared2);
            }
        }
    }
}
