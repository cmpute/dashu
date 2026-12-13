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
//! # Parameter constraints
//!
//! The transform needs `K | N` (so the root `θ = 2^(N/K)` has an integral
//! bit exponent) and, when the padding is acceptable, `K | 2s` (so `ω`
//! rotations are whole-word shifts); otherwise the butterflies rotate
//! bit-granularly. See [`Params::select`].

use alloc::alloc::Layout;

use crate::add;
use crate::arch::word::{SignedWord, Word};
use crate::memory::{self, Memory};
use crate::mul::ntt::bit_len;
use crate::mul::{self, threshold};
use crate::Sign;

/// Smallest transform length (log2); below this the Toom ladders win.
const MIN_LOG_K: usize = 3;
/// Largest transform length (log2); bounds butterfly overhead and scratch.
const MAX_LOG_K: usize = 14;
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
    /// Selects parameters for multiplying operands whose longer side has
    /// `a_words` words / `a_bits` bits and whose shorter side has `b_bits`.
    fn select(a_bits: u64, b_bits: u64) -> Params {
        let w = Word::BITS as usize;
        let a_padded = ((a_bits as usize) + w - 1) / w;
        let b_padded = ((b_bits as usize) + w - 1) / w;
        // The transform must represent the PRODUCT: with the negacyclic
        // wrap the result is AB mod (2^(mK·W) + 1), exact iff
        // m·K·W ≥ a_bits + b_bits + 1 (AB < 2^(a_bits+b_bits+1)).
        let total = a_padded + b_padded + 1;

        // Smallest transform covering `total` in blocks of at most
        // `TARGET_M_WORDS` words.
        let mut k_log = MIN_LOG_K;
        while k_log < MAX_LOG_K && (total + (1usize << k_log) - 1) >> k_log > threshold::ss_pw() {
            k_log += 1;
        }
        let k = 1usize << k_log;
        let m = (total + k - 1) / k;

        // Negacyclic coefficients are bounded by `(j+1)·(2^(mW) − 1)² ≤
        // K·2^(2mW)`, so `s·W ≥ 2mW + k_log + 1` keeps every signed
        // coefficient strictly inside `(−(2^N+1)/2, (2^N+1)/2)` and the
        // residue→signed correction unambiguous.
        let s0 = 2 * m + (k_log + 2 + w - 1) / w;

        // Alignment: enforce only `K | sW` (so `θ` exists); `ω` rotations
        // are bit-granular and handled by [`rot_in_place`].
        let step = k / gcd(k, w);
        let s = (s0 + step - 1) / step * step;
        debug_assert_eq!((s * w) % k, 0, "K must divide N");
        debug_assert!(s > 2 * m, "signed coefficients must fit the residue");
        Params { k_log, k, m, s }
    }

    /// Bit step of one `ω` multiple: `ω^j = 2^(j·2N/K)` rotates by
    /// `j·2N/K` bits (integral since `K | s·W`).
    fn omega_step_bits(&self) -> u64 {
        (2 * self.s as u64) * (Word::BITS as u64) / self.k as u64
    }

    /// Bit length of the modulus: `N = s·W`.
    fn modulus_bits(&self) -> u64 {
        (self.s as u64) * (Word::BITS as u64)
    }
}

fn gcd(a: usize, b: usize) -> usize {
    if b == 0 {
        a
    } else {
        gcd(b, a % b)
    }
}

/// Scratch layout for one multiplication with these parameters (product
/// accumulator `la + lb + 8` words, pointwise dispatch scratch recursive).
fn ss_scratch_words(p: &Params) -> Layout {
    let stride = p.s + 1;
    let spectra = p.k * stride * 2;
    let temps = stride + 2 * p.s + 3; // butterfly u/w copies + rotation scratch
    let pw_product = 2 * p.s + 2;
    let pw_scratch = mul::memory_requirement_exact(2 * p.s, p.s);
    let product = p.k * p.m + p.s + 8;
    memory::add_layout(
        memory::array_layout::<Word>(spectra + temps + pw_product + product + 8),
        pw_scratch,
    )
}

/// Scratch required for the exact operands (`a_len ≥ b_len`).
pub(crate) fn memory_requirement_exact(a_len: usize, b_len: usize) -> Layout {
    let w = Word::BITS as u64;
    let p = Params::select((a_len as u64) * w, (b_len as u64) * w);
    ss_scratch_words(&p)
}

/// Scratch covering every multiplication routed here with total `≤ total_cap`
/// (both operands at least [`threshold::ss`] words); monotone in `total_cap`.
///
/// For routed shapes the longer operand has at most `total − floor` words, so
/// the padded coefficient length `l` is bounded by exactly that.
pub(crate) fn memory_requirement_up_to(total_cap: usize) -> Layout {
    let floor = threshold::ss();
    if total_cap < 2 * floor {
        return memory::zero_layout();
    }
    // worst routed shape: smaller side exactly the floor, total == total_cap
    // (plus the +1 slack word of the parameter selection)
    let l = total_cap + 1 - floor;
    let w = Word::BITS;
    let mut best = memory::zero_layout();
    for k_log in MIN_LOG_K..=MAX_LOG_K {
        let k = 1usize << k_log;
        let m = (l + k - 1) / k;
        let s0 = 2 * m + (k_log + 2 + w as usize - 1) / w as usize;
        let theta_step = k / gcd(k, w as usize);
        let s = (s0 + theta_step - 1) / theta_step * theta_step;
        let p = Params { k_log, k, m, s };
        best = memory::max_layout(best, ss_scratch_words(&p));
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
    let la_bits = bit_len(a);
    let lb_bits = bit_len(b);
    if la_bits == 0 || lb_bits == 0 {
        // Either operand is zero: the product contributes nothing.
        return 0;
    }

    let same = core::ptr::eq(a, b);
    let p = Params::select(la_bits, lb_bits);
    let stride = p.s + 1;
    let s = p.s;

    let spec_len = p.k * stride;
    let prod_len = p.k * p.m + p.s + 8;
    let buf_len = spec_len * if same { 1 } else { 2 }
        + stride              // butterfly u copy
        + 2 * s + 3           // rotation scratch
        + 2 * s + 2           // pointwise product
        + prod_len; // two's-complement product accumulator
    let (buf, mut mem) = memory.allocate_slice_fill::<Word>(buf_len, 0);

    let (a_t, mut b_t, rest) = if same {
        let (a_t, rest) = buf.split_at_mut(spec_len);
        (a_t, None, rest)
    } else {
        let (a_t, rest) = buf.split_at_mut(spec_len);
        let (b_t, rest) = rest.split_at_mut(spec_len);
        (a_t, Some(b_t), rest)
    };
    let (u_tmp, rest) = rest.split_at_mut(stride);
    let (rot_tmp, rest) = rest.split_at_mut(2 * s + 3);
    let (pw, rest) = rest.split_at_mut(2 * s + 2);

    // The pointwise products re-enter the regular dispatcher: the remainder
    // of the caller's allocation beyond this function's own buffers is
    // exactly the dispatcher's scratch budget for one (2s, s) product.

    load_coefficients(a_t, a, p.m, stride);
    if let Some(b_t) = &mut b_t {
        load_coefficients(b_t, b, p.m, stride);
    }
    // negacyclic input twist: a_j ← θ^j·a_j (θ^K ≡ −1 turns the wrapped
    // convolution terms negative after the inverse transform's θ^(−j) undo)
    let theta_step_bits = p.modulus_bits() / p.k as u64;
    twist_inputs(a_t, stride, theta_step_bits, rot_tmp);
    if let Some(b_t) = &mut b_t {
        twist_inputs(b_t, stride, theta_step_bits, rot_tmp);
    }

    forward_transform(a_t, &p, u_tmp, rot_tmp);
    if let Some(b_t) = &mut b_t {
        forward_transform(b_t, &p, u_tmp, rot_tmp);
    }
    pointwise_mul(a_t, b_t.as_deref(), &p, pw, &mut mem, same);
    inverse_transform(a_t, &p, u_tmp, rot_tmp);

    let (prod, _spare) = rest.split_at_mut(prod_len);
    unwrap_and_accumulate(a_t, &p, prod);
    add::add_signed_in_place(c, sign, &prod[..c.len()])
}

/// Copies the operand into `K` coefficient blocks of `m` words, each held as
/// a zero-extended canonical residue (top word 0 ⇒ value `< 2^N`).
/// Applies the SS input twist `block_j ← θ^j·block_j (mod 2^N+1)` so the
/// wrapped convolution terms acquire the negacyclic sign (`θ^K ≡ −1`).
fn twist_inputs(spec: &mut [Word], stride: usize, theta_step_bits: u64, rot_tmp: &mut [Word]) {
    for (j, block) in spec.chunks_exact_mut(stride).enumerate() {
        if j != 0 {
            rot_in_place(block, (j as u64) * theta_step_bits, rot_tmp);
        }
    }
}

fn load_coefficients(spec: &mut [Word], x: &[Word], m: usize, stride: usize) {
    for (j, block) in spec.chunks_exact_mut(stride).enumerate() {
        let start = j * m;
        if start >= x.len() {
            // coefficients beyond the operand stay zero-filled
            break;
        }
        let end = (start + m).min(x.len());
        block[..end - start].copy_from_slice(&x[start..end]);
        // Words above `m` are already zero-filled.
    }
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
        let carry = add::add_word_in_place(low, (-(t)) as Word);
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

/// `out += b (mod 2^N+1)`; both canonical `s+1`-word residues, `out ≠ b`.
fn add_mod_into(out: &mut [Word], b: &[Word]) {
    let s = out.len() - 1;
    let tb = b[s];
    let carry = add::add_same_len_in_place(&mut out[..s], &b[..s]);
    let t = (carry as i64) + (out[s] as i64) + (tb as i64);
    out[s] = finish_mod(&mut out[..s], t);
}

/// `out −= y (mod 2^N+1)`; both canonical `s+1`-word residues, `out ≠ y`.
fn sub_mod_into(out: &mut [Word], y: &[Word]) {
    let s = out.len() - 1;
    let ty = y[s];
    let borrow = add::sub_same_len_in_place(&mut out[..s], &y[..s]);
    let t = (out[s] as i64) - (ty as i64) - (borrow as i64); // ∈ [−2, 1]
    out[s] = finish_mod(&mut out[..s], t);
}

/// `out ← y − out (mod 2^N+1)`; canonical residues, `out ≠ y`.
fn sub_swapped_into(y: &[Word], out: &mut [Word]) {
    let s = out.len() - 1;
    let ty = y[s];
    let to = out[s];
    let borrow = add::sub_same_len_in_place(&mut out[..s], &y[..s]);
    // y − out = −(out − y) = −(out_lo_new − borrow·2^N) ≡ −out_lo_new − borrow
    //   (mod 2^N+1). The negated low pattern represents −out_lo_new only up
    //   to a +2^N wrap (present iff out_lo_new ≠ 0), and −2^N ≡ +1, so the
    //   correction carries a data-dependent −c with c = (low ≠ 0) = !wrap
    //   (the +1 wraps exactly when out_lo_new is zero).
    for w in &mut out[..s] {
        *w = !*w;
    }
    let wrap = add::add_one_in_place(&mut out[..s]);
    let t = (borrow as i64) + (ty as i64) - (to as i64) - 1 + (wrap as i64);
    out[s] = finish_mod(&mut out[..s], t);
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

/// `x ← x·2^t (mod 2^N+1)` for `0 ≤ t < 2N`, `x` canonical.
/// Since `2^N ≡ −1`, exponents in `[N, 2N)` carry one negation.
/// `tmp` (`2s+3` words) must be disjoint from `x`.
fn rot_in_place(x: &mut [Word], t: u64, tmp: &mut [Word]) {
    let s = x.len() - 1;
    let w = Word::BITS as u64;
    let n = (s as u64) * w;
    let t = t % (2 * n);
    let negate = t >= n;
    let t = if negate { t - n } else { t };
    if negate && !x.iter().all(|&v| v == 0) {
        negate_in_place(x);
    }
    if t == 0 {
        return;
    }
    let word_shift = (t / w) as usize;
    let bit_shift = (t % w) as u32;
    tmp[..2 * s + 2].fill(0);
    if bit_shift == 0 {
        tmp[word_shift..word_shift + s + 1].copy_from_slice(x);
    } else {
        let mut carry = 0;
        for (i, &v) in x.iter().enumerate() {
            let (hi, lo) = shift_pair(v, bit_shift);
            tmp[word_shift + i] = lo | carry;
            carry = hi;
        }
        tmp[word_shift + s + 1] = carry;
    }
    // x·2^t = low + high·2^N ≡ low − high (mod 2^N+1), with
    // high ≤ 2^(N−1) (since t < N and x ≤ 2^N), so the difference lies in
    // (−2^N, 2^N) and one conditional addition of the modulus canonicalizes.
    x[..s].copy_from_slice(&tmp[..s]);
    x[s] = 0;
    debug_assert!(tmp[2 * s..2 * s + 2].iter().all(|&v| v == 0));
    let borrow = add::sub_same_len_in_place(&mut x[..s], &tmp[s..2 * s]);
    if borrow {
        // true value = low_wrapped − 2^N; adding the modulus gives
        // low_wrapped + 1 ∈ [1, 2^N], with the carry marking exactly 2^N
        let carry = add::add_one_in_place(&mut x[..s]);
        x[s] = carry as Word;
    }
}

/// `(hi, lo) = x << sh` split at the word boundary (`0 < sh < W`).
#[inline]
fn shift_pair(x: Word, sh: u32) -> (Word, Word) {
    (x.wrapping_shr(Word::BITS - sh), x.wrapping_shl(sh))
}

/// Forward transform, decimation in frequency: natural order in, bit-reversed
/// order out. Butterfly: `(u, v) → (u + v, (u − v)·ω^(j·K/len))`.
fn forward_transform(spec: &mut [Word], p: &Params, u_tmp: &mut [Word], rot_tmp: &mut [Word]) {
    let stride = p.s + 1;
    let k = p.k;
    let step = p.omega_step_bits();
    let mut len = k;
    while len > 1 {
        let half = len / 2;
        let j_step = step * (k as u64 / len as u64);
        for block in 0..k / len {
            let base = block * len * stride;
            for j in 0..half {
                let iu = base + j * stride;
                let iv = base + (j + half) * stride;
                u_tmp[..stride].copy_from_slice(&spec[iu..iu + stride]);
                let (left, right) = spec.split_at_mut(iv);
                // left holds `u` (a copy of it lives in `u_tmp`), right holds `v`
                add_mod_into(&mut left[iu..iu + stride], &right[..stride]);
                // right ← u − v
                sub_swapped_into(&u_tmp[..stride], &mut right[..stride]);
                let t = (j as u64) * j_step;
                if t != 0 {
                    rot_in_place(&mut right[..stride], t, rot_tmp);
                }
            }
        }
        len /= 2;
    }
}

/// Inverse transform, decimation in time: bit-reversed order in (matching the
/// forward transform's output), natural order out. Butterfly:
/// `(u, v) → (u + v·ω^(−j·K/len), u − v·ω^(−j·K/len))`.
/// The result carries a factor `K` and the `θ^j` negacyclic twist, both
/// removed by [`scale_inverse_output`].
fn inverse_transform(spec: &mut [Word], p: &Params, u_tmp: &mut [Word], rot_tmp: &mut [Word]) {
    let stride = p.s + 1;
    let k = p.k;
    let step = p.omega_step_bits();
    let n = p.modulus_bits();
    let mut len = 2;
    while len <= k {
        let half = len / 2;
        let j_step = step * (k as u64 / len as u64);
        for block in 0..k / len {
            let base = block * len * stride;
            for j in 0..half {
                // inverse twiddle: ω^(−j·K/len) = 2^(−t_raw) = 2^(2N−t_raw)
                let t = (2 * n - (j as u64) * j_step) % (2 * n);
                let iu = base + j * stride;
                let iv = base + (j + half) * stride;
                if t != 0 {
                    rot_in_place(&mut spec[iv..iv + stride], t, rot_tmp);
                }
                u_tmp[..stride].copy_from_slice(&spec[iv..iv + stride]);
                let (left, right) = spec.split_at_mut(iv);
                // right ← u − v ; left[iu] += v
                right[..stride].copy_from_slice(&left[iu..iu + stride]);
                sub_mod_into(&mut right[..stride], &u_tmp[..stride]);
                add_mod_into(&mut left[iu..iu + stride], &u_tmp[..stride]);
            }
        }
        len *= 2;
    }
    scale_inverse_output(spec, p, rot_tmp);
}

/// Removes the inverse transform's `K` factor and `θ^j` twist:
/// `coeff_j = e_j·θ^(−j)·K^(−1) = e_j·2^(−(j·N/K + k))`, a single rotation
/// by `2N − (j·N/K + k)` (full-range; its implicit negation is handled by
/// [`rot_in_place`]).
fn scale_inverse_output(spec: &mut [Word], p: &Params, rot_tmp: &mut [Word]) {
    let stride = p.s + 1;
    let n = p.modulus_bits();
    let two_n = 2 * n;
    for j in 0..p.k {
        let r = &mut spec[j * stride..(j + 1) * stride];
        if r.iter().all(|&x| x == 0) {
            continue;
        }
        let e = ((j as u64) * n) / (p.k as u64) + p.k_log as u64;
        let t = (two_n - e) % two_n;
        if t != 0 {
            rot_in_place(r, t, rot_tmp);
        }
    }
}

/// Pointwise products `c̃_j = ã_j·b̃_j (mod 2^N+1)`, in place over `a_t`.
///
/// `b` is `None` when squaring (`b_t` aliases `a_t`). Sentinel residues
/// (value `2^N`, i.e. −1) are special-cased; ordinary products compute the
/// exact `2s`-word product through the regular dispatcher and fold
/// `lo − high (mod 2^N+1)`.
fn pointwise_mul(
    a_t: &mut [Word],
    b: Option<&[Word]>,
    p: &Params,
    pw: &mut [Word],
    pw_mem: &mut Memory,
    _same: bool,
) {
    let stride = p.s + 1;
    let s = p.s;
    for j in 0..p.k {
        // classify both residues (immutable reads only)
        let (r_sentinel, r_zero) = classify(&a_t[j * stride..(j + 1) * stride], s);
        let (o_sentinel, o_zero) = match b {
            Some(bt) => classify(&bt[j * stride..(j + 1) * stride], s),
            None => (r_sentinel, r_zero),
        };

        if r_zero || o_zero {
            a_t[j * stride..(j + 1) * stride].fill(0);
        } else if r_sentinel && o_sentinel {
            // (−1)·(−1) = 1
            a_t[j * stride..(j + 1) * stride].fill(0);
            a_t[j * stride] = 1;
        } else if r_sentinel {
            // (−1)·v = −v
            let j0 = j * stride;
            match b {
                Some(bt) => {
                    a_t[j0..j0 + stride].copy_from_slice(&bt[j0..j0 + stride]);
                    negate_in_place(&mut a_t[j0..j0 + stride]);
                }
                None => {
                    negate_in_place(&mut a_t[j0..j0 + stride]);
                }
            }
        } else if o_sentinel {
            // v·(−1) = −v
            negate_in_place(&mut a_t[j * stride..(j + 1) * stride]);
        } else {
            // exact product of the two `s`-word low parts through the
            // dispatcher, then fold: p = lo + high·2^N ≡ lo − high
            pw[..2 * s].fill(0);
            {
                let r_lo: &[Word] = &a_t[j * stride..j * stride + s];
                let o_lo: &[Word] = match b {
                    Some(bt) => &bt[j * stride..j * stride + s],
                    None => r_lo,
                };
                mul::multiply(&mut pw[..2 * s], r_lo, o_lo, pw_mem);
            }
            let (plo, phi) = pw[..2 * s].split_at(s);
            let r = &mut a_t[j * stride..(j + 1) * stride];
            r[..s].copy_from_slice(plo);
            r[s] = 0;
            let borrow = add::sub_same_len_in_place(&mut r[..s], phi);
            if borrow {
                // lo − hi ∈ (−2^N, 0): +modulus ⇒ lo_wrapped + 1, with the
                // carry marking exactly 2^N
                let carry = add::add_one_in_place(&mut r[..s]);
                r[s] = carry as Word;
            }
        }
    }
}

/// (sentinel, zero) classification of a canonical residue.
fn classify(r: &[Word], s: usize) -> (bool, bool) {
    let lo_zero = r[..s].iter().all(|&v| v == 0);
    (r[s] == 1 && lo_zero, r[s] == 0 && lo_zero)
}

/// Recovers the signed negacyclic coefficients from the inverse-transformed
/// residues and accumulates them into the two's-complement product.
///
/// The true coefficient `v_j` (bounded by `(j+1)·2^(2mW)`) satisfies
/// `v_j ≡ r_j (mod 2^N+1)`; the representative is `r_j` when the words at
/// and above bit position `2mW` are `< j+1`, and `r_j − (2^N+1)` (negative,
/// two's complement) otherwise.
fn unwrap_and_accumulate(spec: &mut [Word], p: &Params, prod: &mut [Word]) {
    let stride = p.s + 1;
    let s = p.s;
    let two_m = 2 * p.m;
    debug_assert!(two_m <= s);
    for j in 0..p.k {
        let need_sub = {
            let r = &spec[j * stride..(j + 1) * stride];
            hi_nonzero_ge(&r[two_m..s + 1], (j + 1) as u64)
        };
        let r = &mut spec[j * stride..(j + 1) * stride];
        if need_sub {
            // r ← r − (2^N+1), as an `s+1`-word two's-complement negative.
            if r[..s].iter().all(|&x| x == 0) {
                // r == 2^N ⇒ −1
                r[..s].fill(!0);
                r[s] = r[s].wrapping_sub(2);
            } else {
                let borrow = add::sub_one_in_place(&mut r[..s]);
                debug_assert!(!borrow, "r_low ≠ 0 excludes an underflow");
                r[s] = r[s].wrapping_sub(1);
            }
        }
        let off = j * p.m;
        let carry = add::add_in_place(&mut prod[off..], r);
        debug_assert!(!carry, "the accumulator window absorbs every carry");
        // the sign extension of a negative coefficient (−1 from its floor
        // `off + s+1` upward) is deferred: the floors are recorded implicitly
        // by the still-negative top words and applied after the loop, where
        // the ripple costs are amortized over the whole accumulator instead
        // of sweeping the (mostly zero) tail per coefficient.
    }
    // deferred sign extensions: subtract 1 at each negative coefficient's
    // floor, highest floor first (each floor is distinct and the sum of the
    // unit subtractions equals the total correction exactly)
    for j in (0..p.k).rev() {
        if (spec[j * stride + s] as i64) < 0 {
            let floor = j * p.m + s + 1;
            debug_assert!(floor < prod.len(), "the last floor lies inside the accumulator");
            // subtract 1 at `floor`, rippling upward through zero words; the
            // marks are visited highest-first so the ripples stay amortized
            // over the accumulator instead of sweeping the zero tail per
            // coefficient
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
/// (`1 ≤ bound ≤ 2^W`).
fn hi_nonzero_ge(hi: &[Word], bound: u64) -> bool {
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
    use crate::mul::{karatsuba, toom_3};
    use crate::UBig;

    /// Reference arithmetic via `UBig` on the modulus `2^(s·64) + 1`.
    struct Ref {
        s: usize,
        m: UBig,
    }

    impl Ref {
        fn new(s: usize) -> Self {
            Ref {
                s,
                m: (UBig::ONE << (s * 64)) + UBig::from(1u8),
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
                v += UBig::ONE << (self.s * 64);
            }
            v
        }
        fn rot(&self, v: &UBig, t: u64) -> UBig {
            (v << (t as usize)) % &self.m
        }
    }

    #[test]
    fn test_add_sub_neg_mod() {
        let r = Ref::new(2);
        let cases = [
            UBig::from(0u8),
            UBig::from(1u8),
            UBig::from(2u8),
            UBig::from(3u8),
            UBig::ONE << 64,
            (UBig::ONE << 127) | 1u8,
            r.m.clone() - UBig::from(1u8),
            r.m.clone() - UBig::from(2u8),
        ];
        for a in &cases {
            for b in &cases {
                let (va, vb) = (a % &r.m, b % &r.m);

                let mut out = r.pack(&va);
                add_mod_into(&mut out, &r.pack(&vb));
                assert_eq!(r.unpack(&out), &(&va + &vb) % &r.m, "add {va} + {vb}");

                let mut out = r.pack(&va);
                sub_mod_into(&mut out, &r.pack(&vb));
                assert_eq!(r.unpack(&out), &(&va + &r.m - &vb) % &r.m, "sub {va} − {vb}");

                if !va.is_zero() {
                    let mut out = r.pack(&va);
                    negate_in_place(&mut out);
                    assert_eq!(r.unpack(&out), &(&r.m - &va) % &r.m, "neg {va}");
                }
            }
        }
    }

    #[test]
    fn test_rot() {
        let r = Ref::new(2);
        let vals = [
            UBig::from(1u8),
            UBig::from(2u8),
            UBig::ONE << 64,
            (UBig::ONE << 127) | 3u8,
            r.m.clone() - UBig::from(2u8),
        ];
        for v in &vals {
            for t in [0u64, 1, 63, 64, 65, 127, 129, 200, 255] {
                let vv = v % &r.m;
                let mut out = r.pack(&vv);
                let mut tmp = vec![0 as Word; 2 * r.s + 3];
                rot_in_place(&mut out, t, &mut tmp);
                assert_eq!(r.unpack(&out), r.rot(&vv, t), "rot {v} << {t}");
            }
        }
    }

    #[test]
    fn test_forward_inverse_roundtrip() {
        // inverse ⚬ forward = K·identity on pseudo-random canonical residues
        for k_log in 1..=5 {
            let p = Params {
                k_log,
                k: 1 << k_log,
                m: 4,
                s: 12,
            };
            let r = Ref::new(p.s);
            let stride = p.s + 1;
            let mut spec: Vec<Word> = (0..p.k * stride)
                .map(|i| ((i as u64).wrapping_mul(0x9E3779B97F4A7C15) >> 17) as Word)
                .collect();
            for chunk in spec.chunks_exact_mut(stride) {
                chunk[p.s] %= 2;
                if chunk[p.s] == 1 {
                    chunk[..p.s].fill(0);
                }
            }
            let original = spec.clone();
            let mut u_tmp = vec![0 as Word; stride];
            let mut rot_tmp = vec![0 as Word; 2 * p.s + 3];
            forward_transform(&mut spec, &p, &mut u_tmp, &mut rot_tmp);
            if k_log == 2 {
                let k_log_scan = k_log;
                // naive cyclic DFT reference, compared in bit-reversed order:
                // spec[bitrev(j)] = Σ_i x_i·ω^(ij)
                let w_bits = p.omega_step_bits() as usize; // 2N/K
                let bitrev = |v: usize| -> usize {
                    let mut v = v;
                    let mut out = 0usize;
                    for _ in 0..k_log_scan {
                        out = (out << 1) | (v & 1);
                        v >>= 1;
                    }
                    out
                };
                for j in 0..p.k {
                    let mut acc = UBig::from(0u8);
                    for (i, chunk) in original.chunks_exact(stride).enumerate() {
                        let x = r.unpack(chunk);
                        let e = (w_bits * i * j) % (2 * (p.s * 64));
                        acc += (x << e) % &r.m;
                    }
                    acc %= &r.m;
                    let got = r.unpack(&spec[bitrev(j) * stride..(bitrev(j) + 1) * stride]);
                    println!("k_log=2 DFT j={j}: full-match={}", got == acc);
                }
            }
            // run DIT without the final scaling to see both stages
            {
                let stride2 = stride;
                let k = p.k;
                let step = p.omega_step_bits();
                let n = p.modulus_bits();
                let mut len = 2;
                while len <= k {
                    let half = len / 2;
                    let j_step = step * (k as u64 / len as u64);
                    for block in 0..k / len {
                        let base = block * len * stride2;
                        for j in 0..half {
                            let t_raw = (j as u64) * j_step;
                            let t = (2 * n - t_raw) % (2 * n);
                            let iu = base + j * stride2;
                            let iv = base + (j + half) * stride2;
                            if t != 0 {
                                rot_in_place(&mut spec[iv..iv + stride2], t, &mut rot_tmp);
                            }
                            u_tmp[..stride2].copy_from_slice(&spec[iv..iv + stride2]);
                            let (left, right) = spec.split_at_mut(iv);
                            right[..stride2].copy_from_slice(&left[iu..iu + stride2]);
                            sub_mod_into(&mut right[..stride2], &u_tmp[..stride2]);
                            add_mod_into(&mut left[iu..iu + stride2], &u_tmp[..stride2]);
                        }
                    }
                    len *= 2;
                }
            }
            scale_inverse_output(&mut spec, &p, &mut rot_tmp);
            for (j, (got, want)) in spec
                .chunks_exact(stride)
                .zip(original.chunks_exact(stride))
                .enumerate()
            {
                // composite = K·diag(θ^(−j)): expected = want·2^(k_log)·2^(2N − jN/K)
                let want_v = r.unpack(want);
                let n = p.modulus_bits();
                let expected = (&want_v
                    << (((2 * n - (j as u64) * n / (p.k as u64)) % (2 * n)) as usize))
                    % &r.m;
                assert_eq!(r.unpack(got), expected, "roundtrip k_log={k_log} at {j}");
            }
        }
        let p = Params {
            k_log: 3,
            k: 8,
            m: 4,
            s: 12,
        };
        let r = Ref::new(p.s);
        let stride = p.s + 1;
        let mut spec: Vec<Word> = (0..p.k * stride)
            .map(|i| ((i as u64).wrapping_mul(0x9E3779B97F4A7C15) >> 17) as Word)
            .collect();
        for chunk in spec.chunks_exact_mut(stride) {
            chunk[p.s] %= 2;
            if chunk[p.s] == 1 {
                chunk[..p.s].fill(0); // canonical sentinel values allowed too
            }
        }
        let original = spec.clone();
        let mut u_tmp = vec![0 as Word; stride];
        let mut rot_tmp = vec![0 as Word; 2 * p.s + 3];
        forward_transform(&mut spec, &p, &mut u_tmp, &mut rot_tmp);
        inverse_transform(&mut spec, &p, &mut u_tmp, &mut rot_tmp);
        for (j, (got, want)) in spec
            .chunks_exact(stride)
            .zip(original.chunks_exact(stride))
            .enumerate()
        {
            let want_v = r.unpack(want);
            let n = p.modulus_bits();
            let expected =
                (&want_v << (((2 * n - (j as u64) * n / (p.k as u64)) % (2 * n)) as usize)) % &r.m;
            assert_eq!(r.unpack(got), expected, "roundtrip at {j}");
        }
    }

    #[test]
    fn test_pointwise_matches_ref() {
        // random canonical spectra; pointwise must equal ã·b̃ mod (2^N+1)
        let p = Params {
            k_log: 2,
            k: 4,
            m: 2,
            s: 6,
        };
        let r = Ref::new(p.s);
        let stride = p.s + 1;
        let mut a_t: Vec<Word> = (0..p.k * stride)
            .map(|i| ((i as u64).wrapping_mul(0x9E3779B97F4A7C15) >> 17) as Word)
            .collect();
        let b_t: Vec<Word> = (0..p.k * stride)
            .map(|i| ((i as u64).wrapping_mul(0xD1B54A32D192ED03) >> 23) as Word)
            .collect();
        for chunk_idx in 0..p.k {
            let c = &mut a_t[chunk_idx * stride..(chunk_idx + 1) * stride];
            c[p.s] %= 2;
            if c[p.s] == 1 {
                c[..p.s].fill(0);
            }
        }
        let a_orig = a_t.clone();
        let mut pw = vec![0 as Word; 2 * p.s + 2];
        let pw_scratch =
            mul::memory_requirement_exact(2 * p.s, p.s).size() / core::mem::size_of::<Word>();
        let mut alloc =
            crate::memory::MemoryAllocation::new(memory::array_layout::<Word>(pw_scratch + 16));
        let mut mem = alloc.memory();
        pointwise_mul(&mut a_t, Some(&b_t), &p, &mut pw, &mut mem, false);
        for j in 0..p.k {
            let av = r.unpack(&a_orig[j * stride..(j + 1) * stride]);
            let bv = r.unpack(&b_t[j * stride..(j + 1) * stride]);
            let want = (&av * &bv) % &r.m;
            let got = r.unpack(&a_t[j * stride..(j + 1) * stride]);
            assert_eq!(got, want, "pointwise j={j} (a={av} b={bv})");
        }
    }

    #[test]
    fn test_pipeline_stage_by_stage() {
        // The previously failing 40×40 shape, verified stage by stage against
        // brute-force UBig arithmetic over the coefficient blocks.
        let p = Params::select(40 * 64, 40 * 64);
        let r = Ref::new(p.s);
        let stride = p.s + 1;
        let (k, m, s) = (p.k, p.m, p.s);
        println!("pipeline params: k_log={} k={} m={} s={}", p.k_log, k, m, s);
        let mut rng = TestRng(0x5EED_1234);
        let mut a = rng.words(40);
        let mut b = rng.words(40);
        a[39] %= 1 << (Word::BITS - 7);
        b[39] %= 1 << (Word::BITS - 7);
        if a[39] == 0 {
            a[39] = 1;
        }
        if b[39] == 0 {
            b[39] = 1;
        }

        let mut a_t = vec![0 as Word; k * stride];
        let mut b_t = vec![0 as Word; k * stride];
        load_coefficients(&mut a_t, &a, m, stride);
        load_coefficients(&mut b_t, &b, m, stride);
        let mut u = vec![0 as Word; stride];
        let mut rot = vec![0 as Word; 2 * s + 3];
        let theta_bits = p.modulus_bits() / k as u64;
        twist_inputs(a_t.as_mut_slice(), stride, theta_bits, &mut rot);
        twist_inputs(b_t.as_mut_slice(), stride, theta_bits, &mut rot);
        let canon = |label: &str, spec: &[Word]| {
            for (j, c) in spec.chunks_exact(stride).enumerate() {
                let top = c[s];
                assert!(top <= 1, "{label} j={j} top={top}");
                assert!(top == 0 || c[..s].iter().all(|&v| v == 0), "{label} j={j} top=1 low!=0");
            }
        };
        canon("after-twist a", &a_t);
        canon("after-twist b", &b_t);

        // forward spectra vs the naive DFT of the twisted blocks
        forward_transform(&mut a_t, &p, &mut u, &mut rot);
        forward_transform(&mut b_t, &p, &mut u, &mut rot);
        canon("after-fwd a", &a_t);
        canon("after-fwd b", &b_t);
        let a_t_spec = a_t.clone();
        let w_bits = p.omega_step_bits() as usize;
        let block = |x: &[Word], i: usize| -> UBig {
            let start = i * m;
            if start >= x.len() {
                return UBig::from_words(&[] as &[Word]);
            }
            let end = (start + m).min(x.len());
            let mut w = x[start..end].to_vec();
            w.resize(m, 0);
            UBig::from_words(&w)
        };
        let bitrev = |mut v: usize| -> usize {
            let mut out = 0usize;
            for _ in 0..p.k_log {
                out = (out << 1) | (v & 1);
                v >>= 1;
            }
            out
        };
        for j in 0..k {
            let mut acc = UBig::from(0u8);
            for i in 0..k {
                let mut x = block(&a, i);
                // input twist θ^i
                x = (&x << ((theta_bits * i as u64) as usize)) % &r.m;
                let e = (w_bits * i * j) % (2 * s * 64);
                acc += (x << e) % &r.m;
            }
            acc %= &r.m;
            let bj = bitrev(j);
            let got = r.unpack(&a_t[bj * stride..(bj + 1) * stride]);
            assert_eq!(got, acc, "forward spectrum j={j}");
        }

        let pw_scratch =
            mul::memory_requirement_exact(2 * s, s).size() / core::mem::size_of::<Word>();
        let mut pw = vec![0 as Word; 2 * s + 2];
        let mut alloc =
            crate::memory::MemoryAllocation::new(memory::array_layout::<Word>(pw_scratch + 16));
        let mut pw_mem = alloc.memory();
        pointwise_mul(&mut a_t, Some(&b_t), &p, &mut pw, &mut pw_mem, false);

        canon("after-pw a", &a_t);
        canon("after-pw a", &a_t);
        // pointwise check: c̃_j = ã_j·b̃_j
        for j in 0..k {
            let av = r.unpack(&a_t_spec[j * stride..(j + 1) * stride]);
            let bv = r.unpack(&b_t[j * stride..(j + 1) * stride]);
            let want = (&av * &bv) % &r.m;
            let got = r.unpack(&a_t[j * stride..(j + 1) * stride]);
            assert_eq!(got, want, "pointwise-in-pipeline j={j}");
        }
        // DIT without the final scale: e_j = K·θ^j·d_j
        {
            let step = p.omega_step_bits();
            let n2 = p.modulus_bits();
            let mut len = 2;
            while len <= k {
                let half = len / 2;
                let j_step = step * (k as u64 / len as u64);
                for blk in 0..k / len {
                    let base = blk * len * stride;
                    for jj in 0..half {
                        let t_raw = (jj as u64) * j_step;
                        let t = (2 * n2 - t_raw) % (2 * n2);
                        let iu = base + jj * stride;
                        let iv = base + (jj + half) * stride;
                        if t != 0 {
                            let (xr, _) = a_t.split_at_mut(iv + stride);
                            let (_, x) = xr.split_at_mut(iv);
                            rot_in_place(x, t, &mut rot);
                        }
                        u[..stride].copy_from_slice(&a_t[iv..iv + stride]);
                        let (left, right) = a_t.split_at_mut(iv);
                        right[..stride].copy_from_slice(&left[iu..iu + stride]);
                        sub_mod_into(&mut right[..stride], &u[..stride]);
                        add_mod_into(&mut left[iu..iu + stride], &u[..stride]);
                    }
                }
                len *= 2;
            }
            let big_k = UBig::from(k as u64);
            for j in 0..k {
                let mut d = UBig::from(0u8);
                for i in 0..k {
                    let t = (j + k - i) % k;
                    let prod = block(&a, i) * block(&b, t);
                    if i + t >= k {
                        d += &r.m - (prod % &r.m);
                    } else {
                        d += prod % &r.m;
                    }
                }
                d %= &r.m;
                let tw = UBig::ONE << ((j as u64 * theta_bits) as usize);
                let want = ((&d * &tw) * &big_k) % &r.m;
                let got = r.unpack(&a_t[j * stride..(j + 1) * stride]);
                assert_eq!(got, want, "DIT e_j j={j}");
            }
        }
        scale_inverse_output(&mut a_t, &p, &mut rot);
        // after the inverse+scale, r_j holds the negacyclic coefficient mod m
        for j in 0..k {
            let mut acc = UBig::from(0u8);
            for i in 0..k {
                // wrap index and negacyclic sign via θ^K ≡ −1
                let (jj, wrapped) = {
                    let t = (j + k - i) % k;
                    (t, i + t >= k)
                };
                let prod = block(&a, i) * block(&b, jj);
                if wrapped {
                    acc += &r.m - (prod % &r.m);
                } else {
                    acc += prod % &r.m;
                }
            }
            acc %= &r.m;
            let got = r.unpack(&a_t[j * stride..(j + 1) * stride]);
            assert_eq!(got, acc, "negacyclic coefficient j={j}");
        }
    }

    #[test]
    #[ignore]
    fn bench_pointwise_paths() {
        // compare per-product cost: full dispatch vs direct kernel calls
        let s = 576usize; // the m=267 params' residue width
        let mut rng = TestRng(42);
        let x = rng.words(s);
        let y = rng.words(s);
        let n_iter = 4096; // K in the 545k-word case

        let budget_dispatch = mul::memory_requirement_exact(2 * s, s);
        let mut alloc1 = crate::memory::MemoryAllocation::new(budget_dispatch);
        let mut mem1 = alloc1.memory();
        let mut c = vec![0 as Word; 2 * s];

        let t0 = std::time::Instant::now();
        for _ in 0..n_iter {
            c[..2 * s].fill(0);
            mul::multiply(&mut c[..2 * s], &x, &y, &mut mem1);
        }
        let via_dispatch = t0.elapsed().as_millis();

        // direct toom-3 (the arm the dispatch would pick at s=576)
        let budget_toom3 = toom_3::memory_requirement_up_to(s);
        let mut alloc2 = crate::memory::MemoryAllocation::new(budget_toom3);
        let mut mem2 = alloc2.memory();
        let t1 = std::time::Instant::now();
        for _ in 0..n_iter {
            c[..2 * s].fill(0);
            let carry =
                toom_3::add_signed_mul(&mut c[..2 * s], crate::Sign::Positive, &x, &y, &mut mem2);
            debug_assert!(carry == 0, "fresh zeroed buffer absorbs the product");
        }
        let via_toom3 = t1.elapsed().as_millis();

        // direct karatsuba for reference at a smaller size
        let s2 = 80usize;
        let x2 = rng.words(s2);
        let y2 = rng.words(s2);
        let budget_k = karatsuba::memory_requirement_up_to(s2);
        let mut alloc3 = crate::memory::MemoryAllocation::new(budget_k);
        let mut mem3 = alloc3.memory();
        let mut c2 = vec![0 as Word; 2 * s2];
        let t2 = std::time::Instant::now();
        for _ in 0..n_iter {
            c2[..2 * s2].fill(0);
            let carry = karatsuba::add_signed_mul(
                &mut c2[..2 * s2],
                crate::Sign::Positive,
                &x2,
                &y2,
                &mut mem3,
            );
            debug_assert!(carry == 0, "fresh zeroed buffer absorbs the product");
        }
        let via_kara = t2.elapsed().as_millis();
        let t3 = std::time::Instant::now();
        for _ in 0..n_iter {
            c2[..2 * s2].fill(0);
            mul::multiply(&mut c2[..2 * s2], &x2, &y2, &mut mem3);
        }
        let kara_dispatch = t3.elapsed().as_millis();

        println!(
            "s={s}: dispatch={via_dispatch}ms direct-toom3={via_toom3}ms | s={s2}: dispatch={kara_dispatch}ms direct-karatsuba={via_kara}ms"
        );
    }

    #[test]
    #[ignore]
    fn bench_stage_breakdown() {
        // 545k×545k-word operands: where does the time go?
        let la = 545000usize;
        let p = Params::select((la as u64) * 64, (la as u64) * 64);
        let stride = p.s + 1;
        let (k, m, s) = (p.k, p.m, p.s);
        println!(
            "params: k_log={} K={} m={} s={} stride={} butterflies/transform={}",
            p.k_log,
            k,
            m,
            s,
            stride,
            k * p.k_log / 2
        );
        let mut rng = TestRng(0x5EED);
        let a = rng.words(la);
        let mut a_t = vec![0 as Word; k * stride];
        let mut u = vec![0 as Word; stride];
        let mut rot = vec![0 as Word; 2 * s + 3];
        let theta_bits = p.modulus_bits() / k as u64;

        let t0 = std::time::Instant::now();
        load_coefficients(&mut a_t, &a, m, stride);
        let load = t0.elapsed().as_millis();

        let t1 = std::time::Instant::now();
        twist_inputs(&mut a_t, stride, theta_bits, &mut rot);
        let twist = t1.elapsed().as_millis();

        let t2 = std::time::Instant::now();
        forward_transform(&mut a_t, &p, &mut u, &mut rot);
        let fwd = t2.elapsed().as_millis();

        let t3 = std::time::Instant::now();
        forward_transform(&mut a_t, &p, &mut u, &mut rot);
        let fwd2 = t3.elapsed().as_millis();

        // isolate the rotation cost: time K·k_log/2 rotations directly
        let mut probe = vec![0 as Word; stride];
        probe[stride - 1] = 1;
        let n_rot = k * p.k_log / 2;
        let t4 = std::time::Instant::now();
        for i in 0..n_rot {
            rot_in_place(&mut probe, (i as u64 * theta_bits) % (2 * s as u64 * 64), &mut rot);
        }
        let rot_only = t4.elapsed().as_millis();

        let pw_scratch =
            mul::memory_requirement_exact(2 * s, s).size() / core::mem::size_of::<Word>();
        let mut alloc =
            crate::memory::MemoryAllocation::new(memory::array_layout::<Word>(pw_scratch + 16));
        let mut pw_mem = alloc.memory();
        let mut pw = vec![0 as Word; 2 * s + 2];
        let mut b_t = vec![0 as Word; k * stride];
        load_coefficients(&mut b_t, &b_of(&a), m, stride);
        forward_transform(&mut b_t, &p, &mut u, &mut rot);

        let t5 = std::time::Instant::now();
        pointwise_mul(&mut a_t, Some(&b_t), &p, &mut pw, &mut pw_mem, false);
        let pw_time = t5.elapsed().as_millis();

        let t6 = std::time::Instant::now();
        inverse_transform(&mut a_t, &p, &mut u, &mut rot);
        let inv = t6.elapsed().as_millis();

        let mut prod = vec![0 as Word; k * m + s + 8];
        let t7 = std::time::Instant::now();
        unwrap_and_accumulate(&mut a_t, &p, &mut prod);
        let unw = t7.elapsed().as_millis();
        let _ = (load, twist, fwd2, rot_only, pw_time, inv, unw, &mut prod);
        println!(
            "load={load}ms twist={twist}ms fwd={fwd}ms fwd2={fwd2}ms pointwise={pw_time}ms inv={inv}ms unwrap={unw}ms | rot-only {n_rot} rotations={rot_only}ms"
        );
    }

    fn b_of(a: &[Word]) -> Vec<Word> {
        a.to_vec()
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
            let bits = l * 64;
            let p = Params::select(bits, bits);
            let w = 64usize;
            assert_eq!((p.s * w) % p.k, 0usize, "K | N for l={l}");
            assert!(p.s > 2 * p.m, "s bound for l={l}");
            assert!(p.k * p.m >= l as usize, "covers l for l={l}");
            assert!(p.k_log >= MIN_LOG_K && p.k_log <= MAX_LOG_K);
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
            (0..n).map(|_| self.next()).collect()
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
        // the squaring path (b aliases a): one forward transform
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
}
