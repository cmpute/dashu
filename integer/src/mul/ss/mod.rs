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
//! spectra pointwise modulo `2^N+1` (each product re-enters the regular
//! multiplication dispatcher — Toom ladders or a recursive FFT serve it),
//! inverse-transform, recover the signed negacyclic coefficients (each
//! differs from its residue by at most one subtraction of `2^N+1`), and
//! accumulate them at their word offsets into the two's-complement product.
//!
//! # Residues modulo `2^N + 1`
//!
//! With `N = s·W` bits (`W = Word::BITS`), every residue is kept as exactly
//! `s + 1` words holding a value in `[0, 2^N]`: the value `2^N` (which
//! represents −1) is stored as a single 1 in the top word. Since
//! `2^N ≡ −1 (mod 2^N+1)`, addition/subtraction of canonical residues is an
//! `s`-word add/sub plus a tiny integer correction, and twiddle products are
//! cyclic bit rotations.
//!
//! # Butterflies
//!
//! A butterfly combines two residues as `(u, v) ← (u + x, u − x)` with
//! `x = v·2^t`. Writing the twiddle product as `lo + hi·2^N` (so that
//! `x ≡ lo − hi`), both outputs are accumulated in a single pass over the
//! words of `u` and `v`, with `lo` and `hi` produced on the fly as two shift
//! streams of `v`. The pass steps a block of words at a time and runs the
//! carry chains of a block one after another, so that each carry stays in
//! the carry flag for a whole block. All modular reduction is deferred to
//! the end of the pass, where the carries reduce to adding an integer in
//! `[−1, 2]`. An exponent in `[N, 2N)` negates the twiddle; that negation is
//! free — it merely swaps the two outputs.
//!
//! # Memory traffic
//!
//! A level of a transform streams the whole spectrum, so once the spectra
//! outgrow the caches every level would cost a pass through main memory. The
//! levels are therefore visited in a cache-blocked order ([`fuse_levels`]):
//! those pairing residues from all over the spectrum run on groups that stay
//! cached, the others on blocks of neighbours.
//!
//! # Parameter constraints
//!
//! The transform needs `K | N` (so the root `θ = 2^(N/K)` has an integral
//! bit exponent). See [`Params::select`].

use alloc::alloc::Layout;

use crate::add;
use crate::arch::add::{add_with_carry, sub_with_borrow};
use crate::arch::word::{SignedWord, Word};
use crate::memory::{self, Memory};
use crate::mul::ntt::bit_len;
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
const PRODUCT_OVERHEAD: u64 = 64;
/// Cost of one butterfly word relative to the same unit, as a fraction.
const BUTTERFLY_WORD_NUM: u64 = 2;
const BUTTERFLY_WORD_DEN: u64 = 5;
/// Blocks narrower than this (in words) let the per-product overhead
/// dominate; such transform lengths are candidates only when nothing wider
/// fits the product.
const MIN_BLOCK_WORDS: u64 = 16;
/// Words per block of consecutive residues (and per group of strided ones)
/// of the transforms at most; see [`fuse_levels`]. About half of a 1 MiB L2
/// cache with 64-bit words.
const BLOCK_WORDS: usize = 1 << 16;
/// A residue at most this multiple of the narrowest one that covers the
/// product: poorly aligned transform lengths are not candidates.
const MAX_RESIDUE_SLACK: u64 = 2;

/// Selected transform parameters for one multiplication.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Params {
    /// Transform length is `2^k_log`.
    k_log: usize,
    /// Transform length `K = 2^k_log`.
    k: usize,
    /// Coefficient block width in words (operands split into `K` blocks).
    m: usize,
    /// Residue width in words; the modulus is `2^(s·W) + 1`.
    s: usize,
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
        let total = a_words + b_words + 1;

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
    /// The root `θ = 2^(N/K)` needs `K | N`, so with `N = s·W` the residue
    /// width `s` must be a multiple of `K / gcd(K, W)`. The operands are cut
    /// into `K` blocks of `m = ceil(total / k)` words, and the residue must
    /// keep the signed coefficients unambiguous: they are bounded by
    /// `(j+1)·(2^(mW) − 1)² ≤ K·2^(2mW)`, hence `s·W ≥ 2·m·W + k_log + 1`.
    fn candidate(k_log: usize, total: usize) -> Option<Params> {
        let w = Word::BITS as u64;
        let k = 1u64 << k_log;
        let step = k / gcd(k, w);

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
                (round_up(narrow.max((j * k + w - 1) / w), step), true)
            }
            _ => (round_up(narrow, step), false),
        };
        // the alignment may round the narrowest width up to the next
        // multiple of `step`
        #[cfg(not(feature = "tuning"))]
        let (s_min, forced) = (round_up(narrow, step), false);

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
    #[cfg(test)]
    fn covering(k_log: usize, total: usize) -> Params {
        let w = Word::BITS as u64;
        let k = 1u64 << k_log;
        let step = k / gcd(k, w);
        let m = (total as u64 + k - 1) / k;
        let s_min = 2 * m + (k_log as u64 + w) / w;
        Params {
            k_log,
            k: k as usize,
            m: m as usize,
            s: round_up(s_min, step) as usize,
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
        let product = PRODUCT_OVERHEAD + s * isqrt(s);
        let butterflies = BUTTERFLY_WORD_NUM * self.k_log as u64 * s;
        self.k as u64 * (BUTTERFLY_WORD_DEN * product + butterflies)
    }

    /// Bit length of the modulus: `N = s·W`.
    fn modulus_bits(&self) -> u64 {
        (self.s as u64) * (Word::BITS as u64)
    }
}

/// `n` rounded up to the next multiple of `step`.
fn round_up(n: u64, step: u64) -> u64 {
    (n + step - 1) / step * step
}

/// Floor of the square root.
fn isqrt(n: u64) -> u64 {
    // digit-by-digit method, two bits of the radicand per step
    let mut bit = 1u64 << 62; // greatest power of four below 2^64
    while bit > n {
        bit >>= 2;
    }
    let (mut root, mut rem) = (0, n);
    while bit != 0 {
        if rem >= root + bit {
            rem -= root + bit;
            root = (root >> 1) + bit;
        } else {
            root >>= 1;
        }
        bit >>= 2;
    }
    root
}

fn gcd(a: u64, b: u64) -> u64 {
    if b == 0 {
        a
    } else {
        gcd(b, a % b)
    }
}

/// Scratch for one pointwise step: the exact product of two `s`-word low
/// parts (or the square of one), whichever needs more. Both run below this
/// backend, and so must their budgets: with a lowered threshold the product
/// `(2s, s)` is itself a shape the dispatcher would route here.
fn pointwise_budget(s: usize) -> Layout {
    memory::max_layout(
        mul::memory_requirement_exact_below_ss(2 * s, s),
        sqr::memory_requirement_exact_below_ss(s),
    )
}

/// Scratch layout for one multiplication with these parameters (product
/// accumulator `K·m + s + 8` words, pointwise dispatch scratch recursive).
fn ss_scratch_words(p: &Params) -> Layout {
    let stride = p.s + 1;
    let spectra = p.k * stride * 2;
    let temps = 3 * stride; // butterfly output, sentinel stand-in, scale buffer
    let pw_product = 2 * p.s + 2;
    let product = p.k * p.m + p.s + 8;
    memory::add_layout(
        memory::array_layout::<Word>(spectra + temps + pw_product + product + 8),
        pointwise_budget(p.s),
    )
}

/// Scratch required for the exact operands (`a_len ≥ b_len`): the budget of
/// the very parameters [`add_signed_mul`] runs with.
pub(crate) fn memory_requirement_exact(a_len: usize, b_len: usize) -> Layout {
    ss_scratch_words(&Params::select(a_len, b_len))
}

/// Scratch covering every multiplication routed here with total `≤ total_cap`
/// (both operands at least [`threshold::ss`] words); monotone in `total_cap`.
///
/// The planner only sees `a + b + 1` words, so the bound does not depend
/// on how the total splits between the operands. The candidates of a
/// smaller total are a subset of the candidates here (a longer total only
/// widens blocks and residues, and a fit that was acceptable stays so),
/// so the widest of them bounds every planner choice.
pub(crate) fn memory_requirement_up_to(total_cap: usize) -> Layout {
    if total_cap < 2 * threshold::ss() {
        return memory::zero_layout();
    }
    // +1: the slack word of the planner's `total`
    let l = total_cap + 1;
    let mut best = memory::zero_layout();
    for k_log in MIN_LOG_K..=MAX_LOG_K {
        if let Some(p) = Params::candidate(k_log, l) {
            best = memory::max_layout(best, ss_scratch_words(&p));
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
    if bit_len(a) == 0 || bit_len(b) == 0 {
        // Either operand is zero: the product contributes nothing.
        return 0;
    }

    let same = core::ptr::eq(a, b);
    // By word lengths, as the caller's scratch budget was: the parameters of
    // the significant bits could need more scratch than was allocated.
    mul_with(c, sign, a, b, &Params::select(a.len(), b.len()), same, memory)
}

/// The pipeline proper, with the parameters already chosen.
fn mul_with(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    p: &Params,
    same: bool,
    memory: &mut Memory,
) -> SignedWord {
    let stride = p.s + 1;

    let spec_len = p.k * stride;
    let prod_len = p.k * p.m + p.s + 8;
    let buf_len = spec_len * if same { 1 } else { 2 }
        + 3 * stride // butterfly output, sentinel stand-in, scale buffer
        + (2 * p.s + 2) // pointwise product
        + prod_len; // two's-complement product accumulator
    let (buf, mut mem) = memory.allocate_slice_fill::<Word>(buf_len, 0);

    let (a_t, rest) = buf.split_at_mut(spec_len);
    let (mut b_t, rest) = match same {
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

    load_twisted(a_t, a, p, unit);
    if let Some(b_t) = &mut b_t {
        load_twisted(b_t, b, p, unit);
    }

    forward_transform(a_t, p, tmp, unit);
    if let Some(b_t) = &mut b_t {
        forward_transform(b_t, p, tmp, unit);
    }
    pointwise_mul(a_t, b_t.as_deref(), p, pw, &mut mem);
    inverse_transform(a_t, p, tmp, unit);

    let (prod, _spare) = rest.split_at_mut(prod_len);
    // the blocks cover `a` and `b` word for word, product buffer and all
    debug_assert!(prod_len >= c.len());
    unwrap_and_accumulate(a_t, p, prod, scaled, unit);
    add::add_signed_in_place(c, sign, &prod[..c.len()])
}

/// Carries out of the two accumulations of one [`fused`] pass.
#[derive(Clone, Copy, Default)]
struct Carries {
    /// carry out of `U + lo`
    c1: Word,
    /// borrow out of the `− hi` that follows it
    b1: Word,
    /// borrow out of `U − lo`
    b2: Word,
    /// carry out of the `+ hi` that follows it
    c2: Word,
}

#[inline(always)]
fn put<const A_IS_P: bool>(a: &mut Word, b: &mut Word, p: Word, q: Word) {
    if A_IS_P {
        *a = p;
        *b = q;
    } else {
        *a = q;
        *b = p;
    }
}

/// `P = U − w` (borrow into `b1`), `Q = U + w` (carry into `c2`).
#[inline(always)]
fn step_diff_at<const A_IS_P: bool>(c: &mut Carries, a: &mut Word, b: &mut Word, w: Word) {
    let ui = *a;
    let (p, borrow) = sub_with_borrow(ui, w, c.b1);
    c.b1 = borrow;
    let (q, carry) = add_with_carry(ui, w, c.c2);
    c.c2 = carry;
    put::<A_IS_P>(a, b, p, q);
}

/// `P = U + w` (carry into `c1`), `Q = U − w` (borrow into `b2`); the `hi`
/// chains are idle here (their flags are frozen, see [`fused`]).
#[inline(always)]
fn step_sum_at<const A_IS_P: bool>(c: &mut Carries, a: &mut Word, b: &mut Word, w: Word) {
    let ui = *a;
    let (p, carry) = add_with_carry(ui, w, c.c1);
    c.c1 = carry;
    let (q, borrow) = sub_with_borrow(ui, w, c.b2);
    c.b2 = borrow;
    put::<A_IS_P>(a, b, p, q);
}

/// `P = (U + lo) − hi`, `Q = (U − lo) + hi`.
#[inline(always)]
fn step_both_at<const A_IS_P: bool>(
    c: &mut Carries,
    a: &mut Word,
    b: &mut Word,
    lo: Word,
    hi: Word,
) {
    let ui = *a;
    let (x, carry) = add_with_carry(ui, lo, c.c1);
    c.c1 = carry;
    let (p, borrow) = sub_with_borrow(x, hi, c.b1);
    c.b1 = borrow;
    let (y, borrow) = sub_with_borrow(ui, lo, c.b2);
    c.b2 = borrow;
    let (q, carry) = add_with_carry(y, hi, c.c2);
    c.c2 = carry;
    put::<A_IS_P>(a, b, p, q);
}

/// Words per block of [`fused`]. The two carry chains of a block run one
/// after another, so a target with a carry flag can keep each carry there
/// for the whole block instead of saving and reloading it around every
/// single word.
const BLOCK: usize = 4;

/// The first [`BLOCK`] words of `xs` as an array.
#[inline(always)]
fn block_mut(xs: &mut [Word]) -> &mut [Word; BLOCK] {
    xs.try_into().unwrap()
}

/// The stream words of a block from its `BLOCK + 1` window of `v`: each word
/// shifted up over its predecessor, or alone for a whole-word twiddle.
#[inline(always)]
fn stream_block<const BS0: bool>(w: &[Word], bs: u32, inv: u32) -> [Word; BLOCK] {
    let mut st = [0 as Word; BLOCK];
    if BS0 {
        st.copy_from_slice(&w[1..BLOCK + 1]);
    } else {
        for j in 0..BLOCK {
            st[j] = w[j + 1] << bs;
        }
        for j in 0..BLOCK {
            st[j] |= w[j] >> inv;
        }
    }
    st
}

/// [`step_diff_at`] over a block with stream words `hi`: `Q = U + hi` with
/// carry `c2` and `P = U − hi` with borrow `b1`. The chain landing in `b`
/// runs first (it reads `U` from `a`), then the one updating `a`.
#[inline(always)]
fn block_diff_at<const A_IS_P: bool>(
    mut c2: Word,
    mut b1: Word,
    a: &mut [Word; BLOCK],
    b: &mut [Word; BLOCK],
    hi: &[Word; BLOCK],
) -> (Word, Word) {
    if A_IS_P {
        for j in 0..BLOCK {
            let (q, carry) = add_with_carry(a[j], hi[j], c2);
            c2 = carry;
            b[j] = q;
        }
        for j in 0..BLOCK {
            let (p, borrow) = sub_with_borrow(a[j], hi[j], b1);
            b1 = borrow;
            a[j] = p;
        }
    } else {
        for j in 0..BLOCK {
            let (p, borrow) = sub_with_borrow(a[j], hi[j], b1);
            b1 = borrow;
            b[j] = p;
        }
        for j in 0..BLOCK {
            let (q, carry) = add_with_carry(a[j], hi[j], c2);
            c2 = carry;
            a[j] = q;
        }
    }
    (c2, b1)
}

/// [`step_sum_at`] over a block with stream words `lo`: `Q = U − lo` with
/// borrow `b2` and `P = U + lo` with carry `c1`; same order as
/// [`block_diff_at`].
#[inline(always)]
fn block_sum_at<const A_IS_P: bool>(
    mut c1: Word,
    mut b2: Word,
    a: &mut [Word; BLOCK],
    b: &mut [Word; BLOCK],
    lo: &[Word; BLOCK],
) -> (Word, Word) {
    if A_IS_P {
        for j in 0..BLOCK {
            let (q, borrow) = sub_with_borrow(a[j], lo[j], b2);
            b2 = borrow;
            b[j] = q;
        }
        for j in 0..BLOCK {
            let (p, carry) = add_with_carry(a[j], lo[j], c1);
            c1 = carry;
            a[j] = p;
        }
    } else {
        for j in 0..BLOCK {
            let (p, carry) = add_with_carry(a[j], lo[j], c1);
            c1 = carry;
            b[j] = p;
        }
        for j in 0..BLOCK {
            let (q, borrow) = sub_with_borrow(a[j], lo[j], b2);
            b2 = borrow;
            a[j] = q;
        }
    }
    (c1, b2)
}

/// The whole blocks of a region: [`block_diff_at`] with the stream read from
/// successive `BLOCK + 1` windows of `v`. Kept out of line so that the loop
/// owns the registers; the carries go in and out by value for the same
/// reason.
#[inline(never)]
fn diff_blocks<const A_IS_P: bool, const BS0: bool>(
    mut c2: Word,
    mut b1: Word,
    a: &mut [Word],
    b: &mut [Word],
    v: &[Word],
    bs: u32,
) -> (Word, Word) {
    let inv = Word::BITS - bs;
    for ((x, y), w) in a
        .chunks_exact_mut(BLOCK)
        .zip(b.chunks_exact_mut(BLOCK))
        .zip(v.windows(BLOCK + 1).step_by(BLOCK))
    {
        let st = stream_block::<BS0>(w, bs, inv);
        let (c, d) = block_diff_at::<A_IS_P>(c2, b1, block_mut(x), block_mut(y), &st);
        c2 = c;
        b1 = d;
    }
    (c2, b1)
}

/// The whole blocks of a region: [`block_sum_at`] with the stream read from
/// successive `BLOCK + 1` windows of `v`; see [`diff_blocks`].
#[inline(never)]
fn sum_blocks<const A_IS_P: bool, const BS0: bool>(
    mut c1: Word,
    mut b2: Word,
    a: &mut [Word],
    b: &mut [Word],
    v: &[Word],
    bs: u32,
) -> (Word, Word) {
    let inv = Word::BITS - bs;
    for ((x, y), w) in a
        .chunks_exact_mut(BLOCK)
        .zip(b.chunks_exact_mut(BLOCK))
        .zip(v.windows(BLOCK + 1).step_by(BLOCK))
    {
        let st = stream_block::<BS0>(w, bs, inv);
        let (c, d) = block_sum_at::<A_IS_P>(c1, b2, block_mut(x), block_mut(y), &st);
        c1 = c;
        b2 = d;
    }
    (c1, b2)
}

/// One pass over `a` (holding the `s` low words of `U`) and the `l ≤ s+1`
/// words of `v`, writing the low words of
///
/// * `P = U + lo − hi` and
/// * `Q = U − lo + hi`,
///
/// where `lo` and `hi` are the low part and the wrapped high part of the
/// twiddle product `v·2^(64·ds + bs)`: word `i` of `lo` pairs with word
/// `s + i` of the product as `hi_i`, so that the product is `lo + hi·2^N`
/// and `P`, `Q` are the two butterfly outputs for the twiddle `2^(64·ds+bs)`.
///
/// `P` lands in `a` (in place) and `Q` in `b`, or the other way round when
/// `A_IS_P` is false — the twiddle product negated. The pass only tracks
/// carries, a block of [`BLOCK`] words at a time; the caller completes the
/// reduction modulo `2^N+1` with [`finish_mod`].
#[inline]
fn fused<const A_IS_P: bool, const BS0: bool>(
    a: &mut [Word],
    b: &mut [Word],
    v: &[Word],
    ds: usize,
    bs: u32,
) -> Carries {
    let s = a.len() - 1;
    debug_assert_eq!(b.len(), s + 1);
    debug_assert!(v.len() <= s + 1 && ds < s && bs < Word::BITS);
    let l = v.len();
    let mut c = Carries::default();

    if l == 0 || ds >= s {
        // nothing to add (or a caller outside the contract): P = Q = U
        for (x, y) in a[..s].iter_mut().zip(&mut b[..s]) {
            *y = *x;
        }
        return c;
    }

    // `hi_i` can be nonzero only while word `s + i − ds` of `v` (plus, with a
    // bit shift, its predecessor) exists; `lo_i` from `i = ds` on, up to the
    // word past the end of `v` when a bit shift moves bits into it.
    let shifted = usize::from(!BS0);
    let hi_end = (l + ds + shifted).saturating_sub(s).min(s);
    let lo_end = (ds + l + shifted).min(s);
    let ra = ds.min(hi_end);
    let inv = Word::BITS - bs;
    let lo = |cur: Word, prev: Word| {
        if BS0 {
            cur
        } else {
            (cur << bs) | (prev >> inv)
        }
    };

    // Word `k` of `v` beyond its end reads as zero.
    let at = |k: usize| if k < l { v[k] } else { 0 };

    // `hi` only. `hi_i` pairs `v[s + i − ds]` with its predecessor; whole
    // blocks cover the words whose pair lies inside `v`.
    if ra > 0 {
        let n = ra.min(l.saturating_sub(s - ds)) / BLOCK * BLOCK;
        let k = s - ds; // `hi_i` reads `v[k + i]` and its predecessor
        if n > 0 {
            let (c2, b1) = diff_blocks::<A_IS_P, BS0>(
                c.c2,
                c.b1,
                &mut a[..n],
                &mut b[..n],
                &v[k - 1..k + n],
                bs,
            );
            c.c2 = c2;
            c.b1 = b1;
        }
        for i in n..ra {
            step_diff_at::<A_IS_P>(&mut c, &mut a[i], &mut b[i], lo(at(k + i), at(k + i - 1)));
        }
    }

    // neither (short operands only)
    for (x, y) in a[ra..ds].iter_mut().zip(&mut b[ra..ds]) {
        step_both_at::<A_IS_P>(&mut c, x, y, 0, 0);
    }

    // `lo` begins; `hi` may still be live
    let top = if s < l { v[s] } else { 0 };
    let hi = if ds < hi_end { lo(top, v[s - 1]) } else { 0 };
    let first = if BS0 { v[0] } else { v[0] << bs };
    step_both_at::<A_IS_P>(&mut c, &mut a[ds], &mut b[ds], first, hi);

    // `lo` only (two carry chains; the idle `hi` chains are frozen here and
    // completed below). `lo_i` pairs `v[i − ds]` with its predecessor; block
    // `m` reads `v[m·BLOCK + 1 .. m·BLOCK + BLOCK + 1]` and its left
    // neighbour.
    let n = lo_end - (ds + 1);
    if n > 0 {
        let full = n.min(l - 1) / BLOCK * BLOCK;
        if full > 0 {
            let (c1, b2) = sum_blocks::<A_IS_P, BS0>(
                c.c1,
                c.b2,
                &mut a[ds + 1..ds + 1 + full],
                &mut b[ds + 1..ds + 1 + full],
                &v[..full + 1],
                bs,
            );
            c.c1 = c1;
            c.b2 = b2;
        }
        for i in ds + 1 + full..lo_end {
            step_sum_at::<A_IS_P>(&mut c, &mut a[i], &mut b[i], lo(at(i - ds), at(i - ds - 1)));
        }
    }

    // A borrow out of the last live `− hi` (a carry out of the last live
    // `+ hi`) continues into the following word of P (of Q). It is applied
    // after the pass with an early-exit ripple, which stops at the first
    // word that absorbs it; running past the `lo` words means the flag is
    // still pending for what follows.
    if c.b1 != 0 && ds + 1 < lo_end {
        let p = if A_IS_P { &mut a[..] } else { &mut b[..] };
        if !add::sub_one_in_place(&mut p[ds + 1..lo_end]) {
            c.b1 = 0;
        }
    }
    if c.c2 != 0 && ds + 1 < lo_end {
        let q = if A_IS_P { &mut b[..] } else { &mut a[..] };
        if !add::add_one_in_place(&mut q[ds + 1..lo_end]) {
            c.c2 = 0;
        }
    }

    // neither again (short operands only)
    for (x, y) in a[lo_end..s].iter_mut().zip(&mut b[lo_end..s]) {
        step_both_at::<A_IS_P>(&mut c, x, y, 0, 0);
    }
    c
}

/// [`fused`] with the bit shift specialized: a whole-word twiddle needs no
/// shift at all.
#[inline]
fn fused_exec<const A_IS_P: bool>(
    a: &mut [Word],
    b: &mut [Word],
    v: &[Word],
    ds: usize,
    bs: u32,
) -> Carries {
    if bs == 0 {
        fused::<A_IS_P, true>(a, b, v, ds, 0)
    } else {
        fused::<A_IS_P, false>(a, b, v, ds, bs)
    }
}

/// Reduces a twiddle exponent to `[0, N)`, reporting whether the twiddle is
/// negated (`2^(t+N) = −2^t`).
fn reduce_exp(t: u64, n: u64) -> (u64, bool) {
    let t = t % (2 * n);
    if t >= n {
        (t - n, true)
    } else {
        (t, false)
    }
}

/// `j` with its low `bits` bits reversed (`0 < bits < usize::BITS`).
#[inline]
fn bitrev(j: usize, bits: u32) -> usize {
    debug_assert!(bits > 0);
    j.reverse_bits() >> (usize::BITS - bits)
}

/// Fused butterfly `(u, v) ← (u + x, u − x)` with `x = v·2^t (mod 2^N+1)` for
/// canonical `s+1`-word residues and any `t`. `tmp` and `unit` are `s+1`-word
/// scratch buffers disjoint from `u` and `v`.
fn butterfly(u: &mut [Word], v: &mut [Word], t: u64, tmp: &mut [Word], unit: &mut [Word]) {
    let s = u.len() - 1;
    debug_assert_eq!(v.len(), s + 1);
    let (t, mut swap) = reduce_exp(t, (s as u64) * Word::BITS as u64);
    let ds = (t / Word::BITS as u64) as usize;
    let bs = (t % Word::BITS as u64) as u32;
    let top_u = u[s];

    let x: &[Word] = if v[s] == 1 {
        // v ≡ −1: the twiddle product is −2^t·(−1)^swap, i.e. the butterfly
        // against the plain value 1 with the sign flipped
        debug_assert!(v[..s].iter().all(|&w| w == 0));
        unit.fill(0);
        unit[0] = 1;
        swap = !swap;
        &unit[..]
    } else {
        &v[..]
    };

    let c = if swap {
        // u ← Q = U + hi − lo, tmp ← P = U − hi + lo  (i.e. u ∓ (lo − hi))
        fused_exec::<false>(u, tmp, x, ds, bs)
    } else {
        fused_exec::<true>(u, tmp, x, ds, bs)
    };
    let (dp, dq) = (
        top_u as i64 + c.c1 as i64 - c.b1 as i64,
        top_u as i64 + c.c2 as i64 - c.b2 as i64,
    );
    if swap {
        u[s] = finish_mod(&mut u[..s], dq);
        tmp[s] = finish_mod(&mut tmp[..s], dp);
    } else {
        u[s] = finish_mod(&mut u[..s], dp);
        tmp[s] = finish_mod(&mut tmp[..s], dq);
    }
    v.copy_from_slice(&tmp[..s + 1]);
}

/// [`butterfly`] on the residues at the word offsets `iu < iv`.
#[inline]
fn butterfly_at(
    spec: &mut [Word],
    stride: usize,
    iu: usize,
    iv: usize,
    t: u64,
    tmp: &mut [Word],
    unit: &mut [Word],
) {
    let (left, right) = spec.split_at_mut(iv);
    butterfly(&mut left[iu..iu + stride], &mut right[..stride], t, tmp, unit);
}

/// One [`rotate`] word: `out ← A − B − borrow` for `(A, B) = (lo, hi)`, or
/// `(hi, lo)` with `SWAP`.
#[inline(always)]
fn step_rotate<const SWAP: bool>(out: &mut Word, borrow: &mut Word, lo: Word, hi: Word) {
    let (a, b) = if SWAP { (hi, lo) } else { (lo, hi) };
    let (x, b) = sub_with_borrow(a, b, *borrow);
    *out = x;
    *borrow = b;
}

/// The rotation kernel: one pass writing the `s` low words of `lo − hi` (or
/// `hi − lo` with `SWAP`, the negated rotation) and returning the borrow out
/// of the last word. `lo`, `hi`, `ds`, `bs` and the regions of the pass are
/// those of [`fused`].
///
/// A rotation has one output where a butterfly has two, so a single borrow
/// chain runs through the whole pass where [`fused`] juggles four: a word
/// costs about one carry flag move instead of four.
fn rotate<const SWAP: bool, const BS0: bool>(
    out: &mut [Word],
    v: &[Word],
    ds: usize,
    bs: u32,
) -> Word {
    let s = out.len() - 1;
    debug_assert!(v.len() <= s + 1 && ds < s && bs < Word::BITS);
    let l = v.len();
    let mut borrow = 0 as Word;
    if l == 0 || ds >= s {
        // nothing to rotate (or a caller outside the contract)
        out[..s].fill(0);
        return borrow;
    }

    let shifted = usize::from(!BS0);
    let hi_end = (l + ds + shifted).saturating_sub(s).min(s);
    let lo_end = (ds + l + shifted).min(s);
    let ra = ds.min(hi_end);
    let inv = Word::BITS - bs;
    let lo = |cur: Word, prev: Word| {
        if BS0 {
            cur
        } else {
            (cur << bs) | (prev >> inv)
        }
    };

    // `hi` only
    if ra > 0 {
        if BS0 {
            for (o, &hi) in out[..ra].iter_mut().zip(&v[s - ds..s - ds + ra]) {
                step_rotate::<SWAP>(o, &mut borrow, 0, hi);
            }
        } else {
            let j0 = s - ds; // first word of `v` contributing to `hi` (≥ 1)
            let vh = &v[j0 - 1..(j0 + ra).min(l)];
            let n = vh.len() - 1;
            for (o, w) in out[..n].iter_mut().zip(vh.windows(2)) {
                step_rotate::<SWAP>(o, &mut borrow, 0, lo(w[1], w[0]));
            }
            if n < ra {
                // word `l` of `v` is past its end: only the bits shifted out of `v[l − 1]`
                let hi = v[l - 1] >> inv;
                step_rotate::<SWAP>(&mut out[n], &mut borrow, 0, hi);
            }
        }
    }

    // neither (short operands only): the borrow ripples through
    for o in &mut out[ra..ds] {
        step_rotate::<SWAP>(o, &mut borrow, 0, 0);
    }

    // `lo` begins; `hi` may still be live
    let top = if s < l { v[s] } else { 0 };
    let hi = if ds < hi_end { lo(top, v[s - 1]) } else { 0 };
    let first = if BS0 { v[0] } else { v[0] << bs };
    step_rotate::<SWAP>(&mut out[ds], &mut borrow, first, hi);

    // `lo` only
    let n = lo_end - (ds + 1);
    if n > 0 {
        let oo = &mut out[ds + 1..lo_end];
        if BS0 {
            for (o, &w) in oo.iter_mut().zip(&v[1..1 + n]) {
                step_rotate::<SWAP>(o, &mut borrow, w, 0);
            }
        } else {
            let vl = &v[..(1 + n).min(l)];
            let mut done = 0;
            for (o, w) in oo.iter_mut().zip(vl.windows(2)) {
                step_rotate::<SWAP>(o, &mut borrow, lo(w[1], w[0]), 0);
                done += 1;
            }
            if done < n {
                // word `l` of `v` is past its end: only the bits shifted out of `v[l − 1]`
                let w = v[l - 1] >> inv;
                step_rotate::<SWAP>(&mut oo[done], &mut borrow, w, 0);
            }
        }
    }

    // neither again (short operands only)
    for o in &mut out[lo_end..s] {
        step_rotate::<SWAP>(o, &mut borrow, 0, 0);
    }
    borrow
}

/// `out ← v·2^t (mod 2^N+1)` (canonical) for a residue, or for a short
/// operand block of at most `s+1` implicitly zero-extended words. `unit` is
/// an `s+1`-word scratch buffer disjoint from `out` and `v`.
///
/// With `v·2^t = lo + hi·2^N`, the value is `lo − hi`: a negative difference
/// leaves the borrow out of [`rotate`], and `−2^N ≡ +1` turns it into an
/// increment (which yields the sentinel `2^N` for `2^N − 1 + 1`).
fn mul_pow2(out: &mut [Word], v: &[Word], t: u64, unit: &mut [Word]) {
    let s = out.len() - 1;
    debug_assert!(v.len() <= s + 1 && unit.len() == s + 1);
    let (t, swap) = reduce_exp(t, (s as u64) * Word::BITS as u64);
    let ds = (t / Word::BITS as u64) as usize;
    let bs = (t % Word::BITS as u64) as u32;

    let (v, swap) = if v.len() == s + 1 && v[s] == 1 {
        // v ≡ −1: the product is the plain rotation of 1, negated
        debug_assert!(v[..s].iter().all(|&x| x == 0));
        unit.fill(0);
        unit[0] = 1;
        (&unit[..], !swap)
    } else {
        (v, swap)
    };

    let borrow = match (swap, bs == 0) {
        (false, true) => rotate::<false, true>(out, v, ds, 0),
        (false, false) => rotate::<false, false>(out, v, ds, bs),
        (true, true) => rotate::<true, true>(out, v, ds, 0),
        (true, false) => rotate::<true, false>(out, v, ds, bs),
    };
    out[s] = if borrow != 0 {
        add::add_one_in_place(&mut out[..s]) as Word
    } else {
        0
    };
}

/// Canonical top word for `value ≡ low − t (mod 2^N+1)` where `low` is the
/// `s`-word little-endian array (updated in place) and `t ∈ [−3, 3]`.
/// Returns the top word (0, 1, or all-ones for a negative coefficient).
fn finish_mod(low: &mut [Word], t: i64) -> Word {
    if t == 0 {
        return 0;
    }
    if t > 0 {
        // result = low − t
        if low_ge_t(low, t as Word) {
            let borrow = add::sub_word_in_place(low, t as Word);
            debug_assert!(!borrow, "low ≥ t excludes an underflow");
            0
        } else {
            // low < t ≤ 3: result = 2^N + 1 − (t − low) ∈ {2^N−2 … 2^N}
            let low_val = low[0];
            let d = t - low_val as i64;
            if d == 1 {
                low.fill(0);
                1
            } else {
                small_negative_into(low, (d - 1) as u64);
                0
            }
        }
    } else {
        // result = low + |t|
        let carry = add::add_word_in_place(low, (-t) as Word);
        if carry {
            // overflowed `s` words: value ≡ low_new + 2^N ≡ low_new − 1
            if low.iter().all(|&v| v == 0) {
                // −1 ≡ 2^N
                1
            } else {
                let borrow = add::sub_one_in_place(low);
                debug_assert!(!borrow, "low ≠ 0 excludes an underflow");
                0
            }
        } else {
            0
        }
    }
}

/// Whether the `s`-word integer is ≥ `t` (tiny `t ≥ 1`).
fn low_ge_t(low: &[Word], t: Word) -> bool {
    if low[1..].iter().any(|&v| v != 0) {
        return true;
    }
    low[0] >= t
}

/// Writes `2^N − d` (small `d ≥ 1`) into the `s`-word array.
fn small_negative_into(low: &mut [Word], d: u64) {
    low[1..].fill(!0);
    low[0] = Word::MAX.wrapping_sub((d - 1) as Word);
}

/// `x ← −x (mod 2^N+1)` for a canonical nonzero residue.
fn negate_in_place(x: &mut [Word]) {
    let s = x.len() - 1;
    debug_assert!(x[s] != 0 || x[..s].iter().any(|&v| v != 0), "cannot negate zero");
    if x[s] == 1 && x[..s].iter().all(|&v| v == 0) {
        // −2^N ≡ 1
        x[..s].fill(0);
        x[0] = 1;
        x[s] = 0;
        return;
    }
    // −low = 2^N − low for low ≥ 1: two's-complement negation of the low
    // words (bit flip + 1), then +1 for the modulus' trailing 1. The second
    // carry means low == 1 and the result is exactly 2^N.
    for w in &mut x[..s] {
        *w = !*w;
    }
    let wrap = add::add_one_in_place(&mut x[..s]);
    debug_assert!(!wrap, "negating a nonzero low never wraps the two's complement");
    let carry = add::add_one_in_place(&mut x[..s]);
    x[s] = carry as Word;
}

/// Copies the operand into `K` coefficient blocks of `m` words, each held as
/// a zero-extended canonical residue (top word 0 ⇒ value `< 2^N`), applying
/// the SS input twist `block_j ← θ^j·block_j (mod 2^N+1)` so the wrapped
/// convolution terms acquire the negacyclic sign (`θ^K ≡ −1`).
fn load_twisted(spec: &mut [Word], x: &[Word], p: &Params, unit: &mut [Word]) {
    let stride = p.s + 1;
    let theta_step = p.modulus_bits() / p.k as u64;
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
            mul_pow2(slot, block, (j as u64) * theta_step, unit);
        }
    }
}

/// Forward transform: natural order in, bit-reversed order out. Level `ℓ`
/// pairs residues `K/2^ℓ` apart; the pair indexed `j` within its sub-transform
/// is combined as `(u, v) ← (u + v·ω^bitrev(j), u − v·ω^bitrev(j))`, so the
/// first level (half of all butterflies) has unit twiddles.
///
/// The levels run in two passes over the spectrum ([`fuse_levels`]): the
/// strided ones visit groups of residues spread over the whole spectrum,
/// the others blocks of neighbours.
fn forward_transform(spec: &mut [Word], p: &Params, tmp: &mut [Word], unit: &mut [Word]) {
    forward_transform_with(spec, p, tmp, unit, fuse_levels(p));
}

/// [`forward_transform`] with an explicit number of strided levels.
fn forward_transform_with(
    spec: &mut [Word],
    p: &Params,
    tmp: &mut [Word],
    unit: &mut [Word],
    fuse: usize,
) {
    let stride = p.s + 1;
    let two_n = 2 * p.modulus_bits();
    debug_assert!(fuse <= p.k_log);
    let groups = p.k >> fuse; // number of groups, and residues per block

    // strided levels first: group `start` holds the residues
    // `start + j·groups`. The pairs of level `ℓ` open at `i ≡ start` with
    // `i mod 2·dist < dist`, i.e. at `start + (q·2·dist + r·groups)` for
    // `r < dist/groups`, and their index within the sub-transform is `q`.
    for start in 0..groups {
        for level in 1..=fuse {
            let dist = p.k >> level;
            let sub = 2 * dist; // sub-transform length
            for q in 0..p.k / sub {
                let t = forward_twiddle(two_n, level, q);
                for r in 0..dist / groups {
                    let iu = (start + q * sub + r * groups) * stride;
                    butterfly_at(spec, stride, iu, iu + dist * stride, t, tmp, unit);
                }
            }
        }
    }

    // The remaining levels pair residues less than `groups` apart, which
    // puts every pair inside one block `[b·groups, (b+1)·groups)` of
    // consecutive residues.
    for b in 0..(1 << fuse) {
        let lo = b * groups;
        for level in fuse + 1..=p.k_log {
            let dist = p.k >> level;
            let sub = 2 * dist; // sub-transform length
            for x in 0..groups / sub {
                let t = forward_twiddle(two_n, level, lo / sub + x);
                for start in 0..dist {
                    let iu = (lo + x * sub + start) * stride;
                    butterfly_at(spec, stride, iu, iu + dist * stride, t, tmp, unit);
                }
            }
        }
    }
}

/// Twiddle exponent of pair `j` at forward level `level`: `bitrev(j)` steps
/// of `2N/2^level`. The first level has unit twiddles.
#[inline]
fn forward_twiddle(two_n: u64, level: usize, j: usize) -> u64 {
    if level == 1 {
        0
    } else {
        (two_n >> level) * bitrev(j, (level - 1) as u32) as u64
    }
}

/// Inverse transform, decimation in time: bit-reversed order in (matching the
/// forward transform's output), natural order out. Butterfly:
/// `(u, v) ← (u + v·ω^(−j·K/len), u − v·ω^(−j·K/len))`.
/// The result carries a factor `K` and the `θ^j` negacyclic twist, both
/// removed while the coefficients are recovered (see
/// [`unwrap_and_accumulate`]).
///
/// Mirrors the forward transform: levels whose sub-transforms fit a block of
/// consecutive residues come first, the strided ones last
/// ([`fuse_levels`]).
fn inverse_transform(spec: &mut [Word], p: &Params, tmp: &mut [Word], unit: &mut [Word]) {
    inverse_transform_with(spec, p, tmp, unit, fuse_levels(p));
}

/// [`inverse_transform`] with an explicit number of strided levels.
fn inverse_transform_with(
    spec: &mut [Word],
    p: &Params,
    tmp: &mut [Word],
    unit: &mut [Word],
    fuse: usize,
) {
    let stride = p.s + 1;
    let two_n = 2 * p.modulus_bits();
    debug_assert!(fuse <= p.k_log);
    let groups = p.k >> fuse;
    let nested = p.k_log - fuse; // levels whose sub-transforms fit a block

    for b in 0..(1 << fuse) {
        for level in 1..=nested {
            let len = 1 << level;
            let half = len / 2;
            let j_step = two_n >> level;
            for y in 0..groups / len {
                let base = (b * groups + y * len) * stride;
                for j in 0..half {
                    // inverse twiddle: ω^(−j·K/len) = 2^(2N − j·2N/len)
                    let iu = base + j * stride;
                    butterfly_at(
                        spec,
                        stride,
                        iu,
                        iu + half * stride,
                        two_n - (j as u64) * j_step,
                        tmp,
                        unit,
                    );
                }
            }
        }
    }

    // strided levels last: group `start` holds the residues `start + j·groups`.
    // The pairs of a level with sub-transforms of `len` residues open at
    // `start + (q·len + r·groups)` for `r < len/2/groups`, and their index
    // within the sub-transform is `start + r·groups`.
    for start in 0..groups {
        for level in nested + 1..=p.k_log {
            let len = 1 << level;
            let half = len / 2;
            let j_step = two_n >> level;
            for r in 0..half / groups {
                // inverse twiddle: ω^(−j·K/len) = 2^(2N − j·2N/len)
                let j = start + r * groups;
                let t = two_n - (j as u64) * j_step;
                for q in 0..p.k / len {
                    let iu = (start + q * len + r * groups) * stride;
                    butterfly_at(spec, stride, iu, iu + half * stride, t, tmp, unit);
                }
            }
        }
    }
}

/// Levels of the transforms processed per group of residues spread over the
/// whole spectrum, so that a pass over the spectrum — which streams it from
/// main memory once it outgrows the caches — wraps work that stays cached:
///
/// * the forward transform starts with them, the inverse ends with them;
/// * a group holds `2^fuse` residues `K/2^fuse` apart and is closed under
///   those levels, so it is read and written once;
/// * every pair of the other levels is `K/2^(fuse+1)` apart at most, hence
///   inside one block of `K/2^fuse` consecutive residues, and the levels run
///   per block.
///
/// `fuse` is the smallest count that fits a block into [`BLOCK_WORDS`].
fn fuse_levels(p: &Params) -> usize {
    let stride = p.s + 1;
    let mut fuse = 0;
    while fuse < p.k_log && (p.k >> fuse) * stride > BLOCK_WORDS {
        fuse += 1;
    }
    fuse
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
            negate_in_place(r);
        } else {
            pw[..2 * s].fill(0);
            // below the transform backends by construction: a product must
            // not re-enter the transform that is producing it
            match b {
                Some(bt) => {
                    let carry = mul::add_signed_mul_below_ss(
                        &mut pw[..2 * s],
                        Sign::Positive,
                        &r[..s],
                        &bt[j0..j0 + s],
                        pw_mem,
                    );
                    debug_assert_eq!(carry, 0, "the product fits the 2s-word buffer");
                }
                None => sqr::sqr_below_ss(&mut pw[..2 * s], &r[..s], pw_mem),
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
/// Each coefficient is `e_j·θ^(−j)/K = e_j·2^(−(j·N/K + k_log))`, i.e. one
/// rotation by `2N − (j·N/K + k_log)`. The true coefficient `v_j` (bounded by
/// `(j+1)·2^(2mW)`) satisfies `v_j ≡ r_j (mod 2^N+1)`; the representative is
/// `r_j` when the words at and above bit position `2mW` are `< j+1`, and
/// `r_j − (2^N+1)` (negative, two's complement) otherwise.
fn unwrap_and_accumulate(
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
        // coeff_j = e_j·2^(−(j·N/K + k_log)): a rotation by 2N − (j·N/K + k_log)
        let e = ((j as u64) * n) / (p.k as u64) + p.k_log as u64;
        mul_pow2(scaled, &spec[j * stride..(j + 1) * stride], 2 * n - e, unit);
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
mod tests {
    use alloc::vec;
    use alloc::vec::Vec;

    use super::*;
    use crate::Sign::*;
    use crate::UBig;

    /// Bits per word, as `usize` and as `u64` (the tests run with every
    /// word width).
    const WORD_BITS: usize = Word::BITS as usize;
    const W: u64 = Word::BITS as u64;

    /// Reference arithmetic via `UBig` on the modulus `2^(s·W) + 1`.
    struct Ref {
        s: usize,
        m: UBig,
    }

    impl Ref {
        fn new(s: usize) -> Self {
            Ref {
                s,
                m: (UBig::ONE << (s * WORD_BITS)) + UBig::from(1u8),
            }
        }
        fn pack(&self, v: &UBig) -> Vec<Word> {
            let mut out = vec![0 as Word; self.s + 1];
            if v == &(&self.m - UBig::from(1u8)) {
                // sentinel: value 2^N
                out[self.s] = 1;
                return out;
            }
            let words = v.as_words();
            debug_assert!(
                words.len() <= self.s,
                "pack overflow: v={v} s={} len={}",
                self.s,
                words.len()
            );
            out[..words.len()].copy_from_slice(words);
            out
        }
        fn unpack(&self, x: &[Word]) -> UBig {
            let mut v = UBig::from_words(&x[..self.s]);
            if x[self.s] == 1 {
                v += UBig::ONE << (self.s * WORD_BITS);
            }
            v
        }
        fn rot(&self, v: &UBig, t: u64) -> UBig {
            (v << (t as usize)) % &self.m
        }
    }

    /// xorshift64* for deterministic test operands
    struct TestRng(u64);
    impl TestRng {
        fn next(&mut self) -> u64 {
            let mut x = self.0;
            x ^= x >> 12;
            x ^= x << 25;
            x ^= x >> 27;
            self.0 = x;
            x.wrapping_mul(0x2545F4914F6CDD1D)
        }
        fn words(&mut self, n: usize) -> Vec<Word> {
            (0..n).map(|_| self.next() as Word).collect()
        }
        fn below(&mut self, bound: u64) -> u64 {
            self.next() % bound
        }
    }

    /// A canonical residue: mostly random, sometimes 0, ±1, ±2 or the
    /// top-biased values that exercise the carry/borrow corrections.
    fn random_residue(rng: &mut TestRng, r: &Ref) -> Vec<Word> {
        let s = r.s;
        let v = match rng.below(12) {
            0 => UBig::from(0u8),
            1 => UBig::from(1u8),
            2 => &r.m - UBig::from(1u8),
            3 => &r.m - UBig::from(2u8),
            4 => UBig::from(2u8),
            _ => {
                let mut w = rng.words(s);
                w[s - 1] %= 1 << 20;
                if rng.below(4) == 0 {
                    w[s - 1] = Word::MAX - rng.below(3) as Word;
                }
                UBig::from_words(&w)
            }
        };
        let v = v % &r.m;
        r.pack(&v)
    }

    /// Scratch pair (`tmp`, `unit`) for residues of `s + 1` words.
    fn scratch(s: usize) -> (Vec<Word>, Vec<Word>) {
        (vec![0 as Word; s + 1], vec![0 as Word; s + 1])
    }

    #[test]
    fn test_negate_mod() {
        for s in [2usize, 5] {
            let r = Ref::new(s);
            let mut rng = TestRng(0xA11CE);
            let mut cases: Vec<UBig> = (0..200)
                .map(|_| r.unpack(&random_residue(&mut rng, &r)))
                .collect();
            cases.push(UBig::from(0u8));
            for a in &cases {
                if a.is_zero() {
                    continue;
                }
                let mut out = r.pack(a);
                negate_in_place(&mut out);
                assert_eq!(r.unpack(&out), &(&r.m - a) % &r.m, "neg {a} (s={s})");
            }
        }
    }

    #[test]
    fn test_mul_pow2() {
        for s in [2usize, 3, 5, 9] {
            let r = Ref::new(s);
            let n = (s as u64) * W;
            let mut rng = TestRng(0xB0B);
            let exponents: Vec<u64> = [
                0,
                1,
                2,
                7,
                W - 1,
                W,
                W + 1,
                2 * W - 1,
                2 * W,
                2 * W + 1,
                n / 2,
                n / 2 + 1,
                n - W - 1,
                n - W,
                n - 1,
                n,
                n + 1,
                n + W - 1,
                n + W,
                2 * n - W,
                2 * n - 1,
                2 * n,
                2 * n + 1,
                3 * n + 17,
            ]
            .into_iter()
            .chain((0..40).map(|_| rng.below(4 * n)))
            .collect();

            // full residues
            for _ in 0..60 {
                let res = random_residue(&mut rng, &r);
                let v = r.unpack(&res);
                for &t in &exponents {
                    let mut out = vec![0xCD as Word; s + 1];
                    let (mut unit, _) = scratch(s);
                    mul_pow2(&mut out, &res, t, &mut unit);
                    assert_eq!(r.unpack(&out), r.rot(&v, t), "mul_pow2 v={v} t={t} (s={s})");
                }
            }

            // short operand blocks (zero-extended)
            for _ in 0..60 {
                let l = 1 + rng.below(s as u64 - 1) as usize;
                let w = rng.words(l);
                let v = UBig::from_words(&w);
                for &t in &exponents {
                    let mut out = vec![0xCD as Word; s + 1];
                    let (mut unit, _) = scratch(s);
                    mul_pow2(&mut out, &w, t, &mut unit);
                    assert_eq!(r.unpack(&out), r.rot(&v, t), "mul_pow2 block v={v} t={t} (s={s})");
                }
            }
        }
    }

    #[test]
    fn test_butterfly() {
        for s in [2usize, 3, 5, 9] {
            let r = Ref::new(s);
            let n = (s as u64) * W;
            let mut rng = TestRng(0xF00D);
            let mut exponents: Vec<u64> = [
                0,
                1,
                63,
                W,
                65,
                n / 2,
                n / 2 + 1,
                n - 1,
                n,
                n + 1,
                2 * n - 1,
                2 * n,
                2 * n + 1,
                4 * n + 5,
            ]
            .to_vec();
            exponents.extend((0..60).map(|_| rng.below(4 * n)));

            for _ in 0..150 {
                let mut u = random_residue(&mut rng, &r);
                let mut v = random_residue(&mut rng, &r);
                let (uv, vv) = (r.unpack(&u), r.unpack(&v));
                for &t in &exponents {
                    let (mut tmp, mut unit) = scratch(s);
                    tmp.fill(0xAB);
                    let (u0, v0) = (u.clone(), v.clone());
                    butterfly(&mut u, &mut v, t, &mut tmp, &mut unit);
                    let x = r.rot(&vv, t);
                    let want_u = (&uv + &x) % &r.m;
                    let want_v = (&uv + &r.m - &x) % &r.m;
                    assert_eq!(r.unpack(&u), want_u, "u' u={uv} v={vv} t={t} (s={s})");
                    assert_eq!(r.unpack(&v), want_v, "v' u={uv} v={vv} t={t} (s={s})");
                    // the inputs are consumed: restore for the next exponent
                    u = u0;
                    v = v0;
                }
            }
        }
    }

    /// Every exponent at widths straddling [`BLOCK`]: the shape of the pass
    /// follows `t mod W` (word shift and bit shift), and `s` decides where
    /// the block loops end and the word-at-a-time tails begin.
    #[test]
    fn test_butterfly_exponent_sweep() {
        for s in [3usize, 4, 5, 8, 9, 12] {
            let r = Ref::new(s);
            let n = (s as u64) * W;
            let mut rng = TestRng(0xB10C);
            let one = UBig::from(1u8);
            let operands = [
                UBig::from(0u8),
                one.clone(),
                &r.m - &one,
                // top-biased: the additions carry out of the low words
                (&r.m >> 1) + one.clone(),
                r.unpack(&random_residue(&mut rng, &r)),
            ];
            for b in &operands {
                let v = r.pack(b);
                for t in 0..2 * n {
                    let x = r.rot(b, t);
                    for a in &operands {
                        let (mut u, mut v) = (r.pack(a), v.clone());
                        let (mut tmp, mut unit) = scratch(s);
                        butterfly(&mut u, &mut v, t, &mut tmp, &mut unit);
                        let want_u = (a + &x) % &r.m;
                        let want_v = (a + &r.m - &x) % &r.m;
                        assert_eq!(r.unpack(&u), want_u, "u' a={a} b={b} t={t} (s={s})");
                        assert_eq!(r.unpack(&v), want_v, "v' a={a} b={b} t={t} (s={s})");
                    }
                }
            }
        }
    }

    #[test]
    fn test_forward_matches_dft() {
        // the spectrum is the naive DFT in bit-reversed order; covers whole-word
        // and bit-granular twiddles, unit twiddles and negated ones
        for (k_log, s) in [(1usize, 3usize), (2, 5), (3, 7), (4, 12), (5, 20)] {
            let p = Params {
                k_log,
                k: 1 << k_log,
                m: 4,
                s,
            };
            let r = Ref::new(s);
            let stride = s + 1;
            let mut rng = TestRng(0x5EED_1234);
            let x: Vec<UBig> = (0..p.k)
                .map(|_| r.unpack(&random_residue(&mut rng, &r)))
                .collect();
            let mut spec: Vec<Word> = Vec::new();
            for v in &x {
                spec.extend_from_slice(&r.pack(v));
            }
            let w_bits = 2 * s as u64 * W / p.k as u64; // 2N/K
            let bitrev = |mut v: usize| -> usize {
                let mut out = 0;
                for _ in 0..k_log {
                    out = (out << 1) | (v & 1);
                    v >>= 1;
                }
                out
            };
            let expected: Vec<UBig> = (0..p.k)
                .map(|j| {
                    let mut acc = UBig::from(0u8);
                    for (i, v) in x.iter().enumerate() {
                        let e = (w_bits * i as u64 * j as u64) % (2 * s as u64 * W);
                        acc += (v << (e as usize)) % &r.m;
                    }
                    acc % &r.m
                })
                .collect();
            let (mut tmp, mut unit) = scratch(s);
            let input = spec.clone();
            // every split of the levels into strided and blocked ones
            for fuse in 0..=k_log {
                spec.copy_from_slice(&input);
                forward_transform_with(&mut spec, &p, &mut tmp, &mut unit, fuse);
                for chunk in spec.chunks_exact(stride) {
                    assert!(chunk[s] <= 1, "canonical top word");
                }
                for (j, want) in expected.iter().enumerate() {
                    let got = r.unpack(&spec[bitrev(j) * stride..(bitrev(j) + 1) * stride]);
                    assert_eq!(got, *want, "DFT k_log={k_log} s={s} fuse={fuse} j={j}");
                }
            }
        }
    }

    #[test]
    fn test_forward_inverse_roundtrip() {
        // inverse ∘ forward = K·diag(θ^(−j)) on pseudo-random canonical residues
        for (k_log, s) in [(1usize, 3usize), (2, 5), (3, 7), (4, 12), (5, 20), (6, 24)] {
            let p = Params {
                k_log,
                k: 1 << k_log,
                m: 4,
                s,
            };
            let r = Ref::new(s);
            let stride = s + 1;
            let mut rng = TestRng(0x5EED_1234);
            let mut spec: Vec<Word> = Vec::new();
            let mut original: Vec<UBig> = Vec::new();
            for _ in 0..p.k {
                let res = random_residue(&mut rng, &r);
                original.push(r.unpack(&res));
                spec.extend_from_slice(&res);
            }
            let (mut tmp, mut unit) = scratch(s);
            let input = spec.clone();
            // the two transforms choose their split independently
            for fuse_fwd in 0..=k_log {
                for fuse_inv in 0..=k_log {
                    spec.copy_from_slice(&input);
                    forward_transform_with(&mut spec, &p, &mut tmp, &mut unit, fuse_fwd);
                    inverse_transform_with(&mut spec, &p, &mut tmp, &mut unit, fuse_inv);
                    for (j, (got, want)) in
                        spec.chunks_exact(stride).zip(original.iter()).enumerate()
                    {
                        // the inverse transform is the unnormalized inverse DFT: K·x_j
                        let expected = (want * UBig::from(p.k as u64)) % &r.m;
                        assert_eq!(
                            r.unpack(got),
                            expected,
                            "roundtrip k_log={k_log} s={s} fuse=({fuse_fwd}, {fuse_inv}) at j={j}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn test_pointwise_matches_ref() {
        // random canonical spectra; pointwise must equal ã·b̃ (and ã²) mod (2^N+1)
        for square in [false, true] {
            let p = Params {
                k_log: 2,
                k: 4,
                m: 2,
                s: 6,
            };
            let r = Ref::new(p.s);
            let stride = p.s + 1;
            let mut rng = TestRng(0xD1B5);
            let mut a_t: Vec<Word> = Vec::new();
            let mut b_t: Vec<Word> = Vec::new();
            let mut av: Vec<UBig> = Vec::new();
            let mut bv: Vec<UBig> = Vec::new();
            // make sure sentinels and zeros take part too
            let mut residues: Vec<Vec<Word>> =
                (0..p.k).map(|_| random_residue(&mut rng, &r)).collect();
            residues[1] = r.pack(&(&r.m - UBig::from(1u8)));
            let mut residues_b: Vec<Vec<Word>> =
                (0..p.k).map(|_| random_residue(&mut rng, &r)).collect();
            residues_b[2] = r.pack(&UBig::from(0u8));
            residues_b[3] = r.pack(&(&r.m - UBig::from(1u8)));
            for j in 0..p.k {
                av.push(r.unpack(&residues[j]));
                bv.push(if square {
                    av[j].clone()
                } else {
                    r.unpack(&residues_b[j])
                });
                a_t.extend_from_slice(&residues[j]);
                if square {
                    b_t.extend_from_slice(&residues[j]);
                } else {
                    b_t.extend_from_slice(&residues_b[j]);
                }
            }
            let mut pw = vec![0 as Word; 2 * p.s + 2];
            let pw_scratch = pointwise_budget(p.s).size() / core::mem::size_of::<Word>();
            let mut alloc =
                crate::memory::MemoryAllocation::new(memory::array_layout::<Word>(pw_scratch + 16));
            let mut pw_mem = alloc.memory();
            let b_ref: Option<&[Word]> = if square { None } else { Some(&b_t) };
            pointwise_mul(&mut a_t, b_ref, &p, &mut pw, &mut pw_mem);
            for j in 0..p.k {
                let want = (&av[j] * &bv[j]) % &r.m;
                let got = r.unpack(&a_t[j * stride..(j + 1) * stride]);
                assert_eq!(got, want, "pointwise j={j} (a={} b={}) square={square}", av[j], bv[j]);
            }
        }
    }

    #[test]
    fn test_fold_product() {
        // the lo − hi fold against the reference reduction
        for s in [2usize, 5, 9] {
            let r = Ref::new(s);
            let mut rng = TestRng(0xF01D);
            for _ in 0..300 {
                let a = UBig::from_words(&rng.words(s));
                let b = UBig::from_words(&rng.words(s));
                let product = &a * &b;
                let mut pw = vec![0 as Word; 2 * s];
                let w = product.as_words();
                pw[..w.len()].copy_from_slice(w); // leading zeros stay zero-filled
                let mut out = vec![0xCD as Word; s + 1];
                fold_product(&mut out, &pw, s);
                assert_eq!(r.unpack(&out), &product % &r.m, "fold s={s}");
            }
        }
    }

    #[test]
    fn test_params_constraints() {
        // a spread of operand sizes: check the structural invariants
        for &l in &[
            100u64,
            1 << 10,
            (1 << 10) + 1,
            1 << 11,
            1 << 14,
            1 << 16,
            (1 << 20) + 123,
            1 << 21,
        ] {
            let p = Params::select(l as usize, l as usize);
            let w = WORD_BITS;
            assert_eq!((p.s * w) % p.k, 0usize, "K | N for l={l}");
            assert!(p.s > 2 * p.m, "s bound for l={l}");
            assert!(p.k * p.m >= l as usize, "covers l for l={l}");
            assert!(p.k_log >= MIN_LOG_K && p.k_log <= MAX_LOG_K);
        }
    }

    #[test]
    fn test_fuse_levels() {
        // the split is the smallest that fits a block, and never needs more
        // levels than the transform has
        for (k_log, s) in [
            (7usize, 12usize),
            (9, 136),
            (10, 160),
            (11, 320),
            (12, 576),
            (13, 640),
            (16, 1024),
        ] {
            let p = Params {
                k_log,
                k: 1 << k_log,
                m: 16,
                s,
            };
            let fuse = fuse_levels(&p);
            let block = |fuse: usize| (p.k >> fuse) * (p.s + 1);
            assert!(
                fuse == p.k_log || block(fuse) <= BLOCK_WORDS,
                "k_log={k_log} s={s}: block of {} words",
                block(fuse)
            );
            assert!(
                fuse == 0 || block(fuse - 1) > BLOCK_WORDS,
                "k_log={k_log} s={s}: {fuse} strided levels are not the fewest"
            );
        }
    }

    #[test]
    fn test_isqrt() {
        for n in [
            0u64,
            1,
            2,
            3,
            4,
            5,
            8,
            9,
            15,
            16,
            24,
            575,
            576,
            577,
            1 << 40,
            u64::MAX,
        ] {
            let r = isqrt(n);
            let r = u128::from(r);
            let n = u128::from(n);
            assert!(r * r <= n && n < (r + 1) * (r + 1), "isqrt({n}) = {r}");
        }
    }

    #[test]
    fn test_candidate_constraints() {
        // every candidate must cover the product and keep the signed
        // coefficients inside the residue; and the shortest transform is
        // always available
        for &total in &[81usize, 1000, 34001, 136001, 545001, 1 << 20, 1 << 24] {
            let mut count = 0;
            for k_log in MIN_LOG_K..=MAX_LOG_K {
                let p = match Params::candidate(k_log, total) {
                    Some(p) => p,
                    None => continue,
                };
                count += 1;
                assert_eq!((p.s * WORD_BITS) % p.k, 0, "K | N (total={total}, k_log={k_log})");
                assert!(p.k * p.m >= total, "coverage (total={total}, k_log={k_log})");
                assert!(
                    2 * p.m * WORD_BITS + k_log < p.s * WORD_BITS,
                    "coefficient bound (total={total}, k_log={k_log})"
                );
                assert!(
                    p.s as u64 <= MAX_RESIDUE_SLACK * (2 * p.m as u64 + 1),
                    "residue slack (total={total}, k_log={k_log})"
                );
                // narrowest: one alignment step less must break the bound
                let step = p.k / gcd(p.k as u64, W) as usize;
                if p.s > step {
                    assert!(
                        2 * p.m * WORD_BITS + k_log + 1 > (p.s - step) * WORD_BITS,
                        "narrower would do (total={total}, k_log={k_log})"
                    );
                }
            }
            assert!(count >= 1, "candidates at total={total}");
        }
        // wide enough products only take blocks of at least MIN_BLOCK_WORDS
        for &words in &[2_048usize, 34_000, 545_000] {
            let p = Params::select(words, words);
            assert!(p.m as u64 >= MIN_BLOCK_WORDS, "block floor at {words}: m={}", p.m);
        }
        // the scratch bound covers the planner's choice, tightly
        for &words in &[16_400usize, 68_000, 545_000] {
            let p = Params::select(words, words);
            let bound = memory_requirement_up_to(2 * words + 1).size();
            let need = ss_scratch_words(&p).size();
            assert!(bound >= need, "bound {bound} < need {need} at {words}");
            assert!(bound <= 4 * need, "bound {bound} is loose at {words} (need {need})");
        }
    }

    #[test]
    fn test_planner_choices() {
        if W != 64 {
            // pinned for 64-bit words only
            return;
        }
        // the choices that a forced-parameter sweep measured fastest on the
        // calibration machine (64-bit words; one point per sweep size); pin
        // them so that a change to the model or the kernel ladder shows up
        // as a diff
        let pick = |words: usize| {
            let p = Params::select(words, words);
            (p.k, p.s)
        };
        let expected: &[(usize, usize, usize)] = &[
            (8_000, 512, 72),
            (17_000, 1024, 80),
            (34_000, 1024, 144),
            (68_000, 2048, 160),
            (136_000, 2048, 288),
            (272_000, 4096, 320),
            (545_000, 4096, 576),
        ];
        for &(words, k, s) in expected {
            assert_eq!(pick(words), (k, s), "planner choice at {words} words");
        }
    }

    #[test]
    fn test_envelope_covers_exact() {
        // the shape-agnostic envelope must dominate the exact budget of every
        // routed shape it covers, whichever way the total splits
        let shapes: Vec<(usize, usize)> = [
            (20_000usize, 20_000usize),
            (40_000, 20_000),
            (32_769, 16_385),
            (32_768, 16_384),
            (17_000, 16_500),
            (100_000, 50_000),
            (70_000, 70_000),
            (140_000, 47_000),
            (16_400, 16_384),
            (49_150, 16_384),
            (300_000, 100_000),
        ]
        .into_iter()
        .filter(|&(a, b)| a < crate::mul::ntt::CHUNKING_RATIO * b)
        .collect();
        for (a, b) in shapes {
            // the backend's own share of the envelope, checked in isolation
            let bound = memory_requirement_up_to(a + b).size();
            let need = ss_scratch_words(&Params::select(a, b)).size();
            assert!(bound >= need, "({a}, {b}): bound {bound} < need {need}");
            assert!(bound <= 2 * need, "({a}, {b}): bound {bound} is loose (need {need})");

            let envelope = mul::memory_chain_budget_envelope(a + b, b).size();
            let exact = memory_requirement_exact(a, b).size();
            assert!(envelope >= exact, "({a}, {b}): envelope {envelope} < exact {exact}");
        }
    }

    #[test]
    fn test_squaring_budget_covers_shorter_operands() {
        // One allocation sized by `sqr::memory_requirement_up_to(len)` serves
        // every operand of at most `len` words, as exponentiation needs it.
        // The exact budget cannot stand in: this backend's planner is not
        // monotone in the length — some lengths pick a transform whose
        // scratch is wider than a longer operand's.
        let ss = threshold::ss();
        let mut lens: Vec<usize> = (ss..ss + 6_000).collect();
        lens.extend((ss + 6_000..ss + 60_000).step_by(13));
        let mut widest = 0;
        for len in lens {
            let need = memory_requirement_exact(len, len).size();
            widest = widest.max(need);
            let up_to = sqr::memory_requirement_up_to(len).size();
            assert!(up_to >= need, "squaring {len} words");
            assert!(up_to >= widest, "a shorter operand than {len} words");
        }
    }

    #[test]
    fn test_pointwise_budget_below_backend() {
        // Residues at or past the threshold make the pointwise product
        // `(2s, s)` a shape the dispatcher would route back to the backend.
        // Its budget must come from the kernels below: asking the dispatcher
        // for it recursed without end.
        let ss = threshold::ss();
        for s in [ss - 1, ss, ss + 1, 2 * ss] {
            let budget = pointwise_budget(s).size();
            let product = mul::memory_requirement_exact_below_ss(2 * s, s).size();
            let square = sqr::memory_requirement_exact_below_ss(s).size();
            assert_eq!(budget, product.max(square), "residue of {s} words");
        }
    }

    #[test]
    fn test_ss_mul_matches_scalar() {
        // Direct kernel comparison against the schoolbook backend: sizes
        // across the K-selection steps (K = 8 … 64), odd lengths, unequal
        // operands within the balanced window, and bit-trimmed tops.
        let sizes: &[(usize, usize)] = &[
            (40, 40),
            (41, 40),
            (100, 100),
            (333, 333),
            (1000, 1000),
            (2561, 2561),
            (5000, 5000),
            (5000, 4000),
            (10000, 9000),
            (12001, 12000),
        ];
        let mut rng = TestRng(0x5EED_1234);
        for &(la, lb) in sizes {
            let mut a = rng.words(la);
            let mut b = rng.words(lb);
            // trim top words so bit lengths are not always word-aligned
            a[la - 1] %= 1 << (Word::BITS - 7);
            b[lb - 1] %= 1 << (Word::BITS - 7);
            if a[la - 1] == 0 {
                a[la - 1] = 1;
            }
            if b[lb - 1] == 0 {
                b[lb - 1] = 1;
            }

            let mut want = vec![0 as Word; la + lb];
            {
                // sizes here stay below the default SS threshold, so the
                // dispatcher itself is an independent oracle
                let mut alloc = crate::memory::MemoryAllocation::new(
                    mul::memory_requirement_exact(la + lb, lb),
                );
                let mut mem = alloc.memory();
                mul::multiply(&mut want, &a, &b, &mut mem);
            }

            let mut got = vec![0 as Word; la + lb];
            let mut alloc = crate::memory::MemoryAllocation::new(memory_requirement_exact(la, lb));
            let mut mem = alloc.memory();
            let carry = add_signed_mul(&mut got, crate::Sign::Positive, &a, &b, &mut mem);
            debug_assert!(carry == 0, "the product fits the result buffer");
            assert_eq!(got, want, "ss mul {la}×{lb}");
        }
    }

    #[test]
    fn test_ss_sqr_matches_scalar() {
        // the squaring path (b aliases a): one forward transform and a
        // squaring kernel in every pointwise step
        let sizes = [40usize, 41, 333, 2561, 8000];
        let mut rng = TestRng(0xD00D);
        for &n in &sizes {
            let mut a = rng.words(n);
            a[n - 1] %= 1 << (Word::BITS - 5);
            if a[n - 1] == 0 {
                a[n - 1] = 1;
            }
            let mut want = vec![0 as Word; 2 * n];
            {
                // sizes here stay below the default SS threshold, so the
                // dispatcher itself is an independent oracle
                let mut alloc =
                    crate::memory::MemoryAllocation::new(mul::memory_requirement_exact(2 * n, n));
                let mut mem = alloc.memory();
                mul::multiply(&mut want, &a, &a, &mut mem);
            }
            let mut got = vec![0 as Word; 2 * n];
            let mut alloc = crate::memory::MemoryAllocation::new(memory_requirement_exact(n, n));
            let mut mem = alloc.memory();
            let carry = add_signed_mul(&mut got, crate::Sign::Positive, &a, &a, &mut mem);
            debug_assert!(carry == 0, "the product fits the result buffer");
            assert_eq!(got, want, "ss sqr {n}");
        }
    }

    #[test]
    fn test_ss_zero_operands() {
        let mut rng = TestRng(7);
        let a = rng.words(100);
        let zero = vec![0 as Word; 100];
        let mut alloc = crate::memory::MemoryAllocation::new(memory_requirement_exact(100, 100));
        let mut mem = alloc.memory();
        let mut got = vec![9 as Word; 200]; // non-zero fill: must stay untouched
        let carry = add_signed_mul(&mut got, crate::Sign::Positive, &a, &zero, &mut mem);
        assert_eq!(carry, 0);
        assert!(got.iter().all(|&v| v == 9));
        let carry = add_signed_mul(&mut got, crate::Sign::Positive, &zero, &zero, &mut mem);
        assert_eq!(carry, 0);
        assert!(got.iter().all(|&v| v == 9));
    }

    #[test]
    fn test_ss_leading_zero_words() {
        // Operands are not always normalized: exponentiation squares
        // fixed-size windows of a result buffer whose top words are zero.
        // The parameters follow the word lengths, as the scratch budgets do,
        // so the product covers the result buffer even when the significant
        // bits would fit fewer blocks.
        let cases: &[(usize, usize, usize)] = &[
            // (words of a, words of b, leading zero words of each)
            (1000, 1000, 1),
            (5000, 4000, 7),
            (12001, 12000, 300),
        ];
        let mut rng = TestRng(0x1EAD_0000);
        for &(la, lb, zeros) in cases {
            let mut a = rng.words(la);
            let mut b = rng.words(lb);
            a[la - zeros..].fill(0);
            b[lb - zeros..].fill(0);

            // the dispatcher is the oracle: these sizes stay below the
            // default SS threshold
            let mut want = vec![0 as Word; la + lb];
            {
                let mut alloc = crate::memory::MemoryAllocation::new(
                    mul::memory_requirement_exact(la + lb, lb),
                );
                let mut mem = alloc.memory();
                mul::multiply(&mut want, &a, &b, &mut mem);
            }
            let mut want_sqr = vec![0 as Word; 2 * la];
            {
                let mut alloc =
                    crate::memory::MemoryAllocation::new(mul::memory_requirement_exact(2 * la, la));
                let mut mem = alloc.memory();
                mul::multiply(&mut want_sqr, &a, &a, &mut mem);
            }

            // the scratch exactly as a caller sizes it, from the word lengths
            let mut alloc = crate::memory::MemoryAllocation::new(memory_requirement_exact(la, lb));
            let mut mem = alloc.memory();
            let mut got = vec![0 as Word; la + lb];
            let carry = add_signed_mul(&mut got, crate::Sign::Positive, &a, &b, &mut mem);
            assert_eq!((carry, got), (0, want), "ss mul {la}×{lb} with {zeros} leading zero words");

            let mut alloc = crate::memory::MemoryAllocation::new(memory_requirement_exact(la, la));
            let mut mem = alloc.memory();
            let mut got = vec![0 as Word; 2 * la];
            let carry = add_signed_mul(&mut got, crate::Sign::Positive, &a, &a, &mut mem);
            assert_eq!((carry, got), (0, want_sqr), "ss sqr {la} with {zeros} leading zero words");
        }
    }

    /// Clock rate estimated from a squaring dependency chain: one multiply
    /// of three cycles latency per link on the common x86-64 and AArch64
    /// cores, and (unlike a product by a constant) no closed form the
    /// compiler could replace the loop by. Powersave governors scale the
    /// rate with the load, so the calibration benches compare cycles rather
    /// than time.
    #[cfg(feature = "std")]
    fn clock_hz() -> f64 {
        let links = 20_000_000;
        let mut x = 3u64; // odd, so the squares never vanish
        let t = std::time::Instant::now();
        for _ in 0..links {
            x = x.wrapping_mul(x);
        }
        assert_ne!(x, 0);
        3.0 * links as f64 / t.elapsed().as_secs_f64()
    }

    /// Forced-parameter sweep for calibrating [`Params::estimate`]; run with
    /// `--ignored --nocapture` (release profile). For every size each
    /// transform length is timed with its narrowest covering residues.
    #[test]
    #[ignore]
    #[cfg(feature = "std")]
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
                    .map(|k_log| ss_scratch_words(&Params::covering(k_log, total)))
                    .max_by_key(|l| l.size())
                    .unwrap()
            })
            .max_by_key(|l| l.size())
            .unwrap();
        let mut alloc = crate::memory::MemoryAllocation::new(layout);
        println!("sweep scratch: {} MiB", layout.size() >> 20);
        for (a, &n) in operands.iter().zip(sizes) {
            let total = 2 * n + 1;
            // independent oracle: the modular NTT (the public dispatcher would
            // route these sizes through the backend under test)
            let want = {
                let mut want = vec![0 as Word; 2 * n];
                let mut alloc = crate::memory::MemoryAllocation::new(
                    crate::mul::ntt::memory_requirement_up_to(2 * n, n),
                );
                let mut mem = alloc.memory();
                assert_eq!(crate::mul::ntt::add_signed_mul(&mut want, Positive, a, a, &mut mem), 0);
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

    /// Stage timing of one multiplication; run with
    /// `--ignored --nocapture` (release profile) to see where time goes.
    #[test]
    #[ignore]
    #[cfg(feature = "std")]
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
            load_twisted(&mut a_t, &a, &p, &mut unit);
            load_twisted(&mut b_t, &b, &p, &mut unit);
            let load = ms(t0.elapsed());

            let t1 = now();
            forward_transform(&mut a_t, &p, &mut tmp, &mut unit);
            forward_transform(&mut b_t, &p, &mut tmp, &mut unit);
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
            load_twisted(&mut a_sq, &a, &p, &mut unit);
            forward_transform(&mut a_sq, &p, &mut tmp, &mut unit);
            let t3 = now();
            pointwise_mul(&mut a_sq, None, &p, &mut pw, &mut pw_mem);
            let pw_sqr = ms(t3.elapsed());

            let t4 = now();
            inverse_transform(&mut a_t, &p, &mut tmp, &mut unit);
            let inv = ms(t4.elapsed());

            let mut prod = vec![0 as Word; k * m + s + 8];
            let t5 = now();
            unwrap_and_accumulate(&mut a_t, &p, &mut prod, &mut scaled, &mut unit);
            let unw = ms(t5.elapsed());

            println!(
                "la={la} k_log={} K={k} m={m} s={s} | load+twist {load:.1}ms fwd×2 {fwd:.1}ms pointwise {pw_time:.1}ms (sqr {pw_sqr:.1}ms) inv {inv:.1}ms unwrap {unw:.1}ms",
                p.k_log
            );
        }
    }

    /// Transform timing per split of the levels, in cycles per residue
    /// word; run with `--ignored --nocapture` (release profile). Best of
    /// several runs.
    #[test]
    #[ignore]
    #[cfg(feature = "std")]
    fn bench_transform_split() {
        let now = || std::time::Instant::now();
        let ms = |t: std::time::Duration| t.as_secs_f64() * 1e3;
        println!("estimated clock: {:.2} GHz", clock_hz() / 1e9);
        for la in [17_000usize, 34_000, 68_000, 136_000, 272_000, 545_000] {
            let p = Params::select(la, la);
            let r = Ref::new(p.s);
            let mut rng = TestRng(0x5EED);
            let mut spec: Vec<Word> = Vec::new();
            for _ in 0..p.k {
                spec.extend_from_slice(&random_residue(&mut rng, &r));
            }
            let (mut tmp, mut unit) = scratch(p.s);
            let mut work = spec.clone();
            let splits = [
                0,
                fuse_levels(&p).max(1),
                fuse_levels(&p),
                fuse_levels(&p) + 2,
            ];
            for fuse in splits {
                // (cycles, time) of the best run of each transform
                let mut best = ((f64::MAX, f64::MAX), (f64::MAX, f64::MAX));
                for _ in 0..5 {
                    work.copy_from_slice(&spec);
                    let t0 = now();
                    forward_transform_with(&mut work, &p, &mut tmp, &mut unit, fuse);
                    let fwd = ms(t0.elapsed());
                    // the clock rate right after the run
                    let scale = clock_hz() / 1e9;
                    work.copy_from_slice(&spec);
                    let t1 = now();
                    inverse_transform_with(&mut work, &p, &mut tmp, &mut unit, fuse);
                    let inv = ms(t1.elapsed());
                    best.0 = if fwd * scale < best.0 .0 {
                        (fwd * scale, fwd)
                    } else {
                        best.0
                    };
                    best.1 = if inv * scale < best.1 .0 {
                        (inv * scale, inv)
                    } else {
                        best.1
                    };
                }
                let words = (p.k / 2 * p.k_log * p.s) as f64;
                let ((fwd_cycles, fwd), (inv_cycles, inv)) = best;
                println!(
                    "la={la} K={} s={} fuse={fuse} | fwd {:.2}ms ({:.2} cyc/word) inv {:.2}ms ({:.2} cyc/word)",
                    p.k,
                    p.s,
                    fwd,
                    fwd_cycles * 1e6 / words,
                    inv,
                    inv_cycles * 1e6 / words
                );
            }
        }
    }
}
