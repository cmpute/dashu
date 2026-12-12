//! The AVX-512 IFMA backend of [`Montgomery8x`](super::Montgomery8x): eight
//! independent residues (one per 512-bit lane, radix 2^52, the same odd
//! modulus) driven by column-wise Montgomery multiplication with the
//! reduction fused into the column sweep.
//!
//! The SIMD dimension runs across the eight independent lanes — never across
//! the limbs of one value — so the schoolbook dot products need no
//! cross-lane shuffles: every `_mm512_madd52lo/hi_epu64` multiplies limb `i`
//! of all eight lanes at once. Column sums accumulate lo and hi halves in
//! 64-bit lanes; the 12 spare bits above each 52-bit digit let a whole
//! column of products accumulate without normalization, and the reduction
//! coefficient `m_k = acc_k * (-1/N) mod 2^52` reads only the low 52 bits of
//! the column, so `acc_k` never needs normalizing before use. One modulus
//! sweep emits `4*S^2 + S` IFMA instructions for all eight products
//! (`3*S^2 + 2S` for squarings), the CIOS minimum.
//!
//! The exponentiation ladder is MSB-first square-and-multiply from the
//! Montgomery one, with a per-lane masked multiply (each lane's multiplier
//! is its own base where its exponent bit is set and the Montgomery one
//! elsewhere — multiplying by the Montgomery one is the in-domain
//! identity), so eight independent exponents share one instruction stream.
//!
//! Values are kept canonically reduced (`< N`) after every operation: a
//! masked conditional subtraction per call keeps the REDC outputs inside
//! `S` limbs (the ring sizing leaves at least 3 spare bits between the
//! modulus and `R = 2^(52*S)`).
//!
//! The kernel intrinsics stabilized in Rust 1.89 while the crate MSRV stays
//! at 1.68; the module is feature-gated off for MSRV builds (see the drop
//! script and the feature doc in `Cargo.toml`).
#![allow(clippy::incompatible_msrv)]

use alloc::{boxed::Box, vec::Vec};
use core::arch::x86_64::*;
use core::mem;

use dashu_base::BitTest;

use crate::{buffer::Buffer, repr::Repr, ubig::UBig};

use super::{VecCtx, LANES};

const M52: u64 = (1u64 << 52) - 1;

/// Whether this machine (and build) can execute the kernel.
#[cfg(feature = "std")]
pub(crate) fn supported() -> bool {
    std::is_x86_feature_detected!("avx512ifma") && std::is_x86_feature_detected!("avx512f")
}

/// Compile-time-only selection, mirroring `ifma_ntt::isa`: a `no_std` build
/// cannot probe the CPU, so the kernel stays inert unless the target enables
/// the full feature set.
#[cfg(not(feature = "std"))]
pub(crate) fn supported() -> bool {
    cfg!(all(target_feature = "avx512ifma", target_feature = "avx512f"))
}

/// Whether `s` 52-bit limbs have a fully unrolled kernel instantiation.
/// The table covers moduli from ~155 to ~2077 bits; sizes outside it run on
/// the scalar fallback.
pub(crate) fn fits(s: usize) -> bool {
    matches!(s, 4 | 5 | 6 | 7 | 8 | 10 | 12 | 16 | 20 | 24 | 32 | 40)
}

/// Number of 52-bit limbs for a modulus of `nbits` bits: the 3 spare bits
/// keep `N < R/8` even in the tightest rounding case, so every REDC output
/// fits back into `s` limbs.
fn limbs_for(nbits: usize) -> usize {
    (nbits + 3 + 51) / 52
}

// ---------------------------------------------------------------------------
// radix conversion (serial, outside the hot loop)
// ---------------------------------------------------------------------------

fn pack_words(words: &[u64], nd: usize) -> Vec<u64> {
    let mut out = alloc::vec![0u64; nd];
    let mut acc: u128 = 0;
    let mut bits = 0u32;
    let mut oi = 0;
    for &w in words {
        acc |= (w as u128) << bits;
        bits += 64;
        while bits >= 52 && oi < nd {
            out[oi] = (acc & M52 as u128) as u64;
            acc >>= 52;
            bits -= 52;
            oi += 1;
        }
    }
    while bits > 0 && oi < nd {
        out[oi] = (acc & M52 as u128) as u64;
        acc >>= 52;
        bits -= 52;
        oi += 1;
    }
    out
}

/// limb-major SoA: `soa[limb * LANES + lane]`
fn pack8(lanes: &[&[u64]; LANES], s: usize) -> Box<[u64]> {
    let mut soa = alloc::vec![0u64; s * LANES];
    for (lane, words) in lanes.iter().enumerate() {
        let digits = pack_words(words, s);
        for (i, &d) in digits.iter().enumerate() {
            soa[i * LANES + lane] = d;
        }
    }
    soa.into_boxed_slice()
}

fn unpack_words(digits: &[u64]) -> Vec<u64> {
    let mut out = alloc::vec![0u64; (digits.len() * 52 + 63) / 64];
    let mut acc: u128 = 0;
    let mut bits = 0u32;
    let mut wi = 0;
    for &d in digits {
        acc |= (d as u128) << bits;
        bits += 52;
        while bits >= 64 && wi < out.len() {
            out[wi] = (acc & u64::MAX as u128) as u64;
            acc >>= 64;
            bits -= 64;
            wi += 1;
        }
    }
    if bits > 0 && wi < out.len() {
        out[wi] = (acc & u64::MAX as u128) as u64;
    }
    out
}

fn unpack8(soa: &[u64], s: usize) -> [UBig; LANES] {
    let mut out: [UBig; LANES] = core::array::from_fn(|_| UBig::ZERO);
    for (lane, slot) in out.iter_mut().enumerate() {
        let digits = unpack_words(&(0..s).map(|i| soa[i * LANES + lane]).collect::<Vec<u64>>());
        // `from_buffer` normalizes the leading zero words away, so the
        // reconstructed value is the canonical little-endian integer of the
        // lane's digits (each < 2^52).
        *slot = UBig(Repr::from_buffer(Buffer::from(&digits[..])));
    }
    out
}

/// `x = N0^{-1} * (-1) mod 2^52`, the add-form REDC constant.
fn n0inv(n0: u64) -> u64 {
    let mut x = 1u64;
    for _ in 0..6 {
        x = x.wrapping_mul(2u64.wrapping_sub(n0.wrapping_mul(x)));
    }
    x.wrapping_neg() & M52
}

// ---------------------------------------------------------------------------
// kernels
// ---------------------------------------------------------------------------

#[target_feature(enable = "avx512f,avx512ifma")]
unsafe fn vec_mulmod<const S: usize>(
    a: *const u64,
    b: *const u64,
    n: *const u64,
    inv: u64,
    out: *mut u64,
) {
    let zero = _mm512_setzero_si512();
    let mask52 = _mm512_set1_epi64(M52 as i64);
    let invv = _mm512_set1_epi64(inv as i64);
    let ld = |p: *const u64, i: usize| _mm512_loadu_si512(p.add(i * LANES).cast::<__m512i>());
    let st = |p: *mut u64, i: usize, v: __m512i| {
        _mm512_storeu_si512(p.add(i * LANES).cast::<__m512i>(), v);
    };

    let mut carry = zero;
    let mut hi_prev = zero; // ha + hm of column k-1, lands in column k
    let mut m = [zero; S];

    for k in 0..2 * S - 1 {
        let ilo = k.saturating_sub(S - 1);
        let ihi = if k < S - 1 { k } else { S - 1 };

        let mut la = zero;
        let mut ha = zero;
        let mut i = ilo;
        while i <= ihi {
            let av = ld(a, i);
            let bv = ld(b, k - i);
            la = _mm512_madd52lo_epu64(la, av, bv);
            ha = _mm512_madd52hi_epu64(ha, av, bv);
            i += 1;
        }

        // m_i * N_{k-i} for i < k feeds column k (lo) and column k+1 (hi);
        // pairs with i+j >= S land in the high half and must not be skipped
        let mut lm = zero;
        let mut hm = zero;
        {
            let i2hi = if k < S { k } else { S };
            let mut i2 = ilo;
            while i2 < i2hi {
                let mv = m[i2];
                let nv = ld(n, k - i2);
                lm = _mm512_madd52lo_epu64(lm, mv, nv);
                hm = _mm512_madd52hi_epu64(hm, mv, nv);
                i2 += 1;
            }
        }

        let total;
        if k < S {
            // m_k from the low 52 bits of the column value so far
            let t = _mm512_add_epi64(_mm512_add_epi64(la, hi_prev), _mm512_add_epi64(carry, lm));
            let mk = _mm512_and_si512(_mm512_mullo_epi64(invv, t), mask52);
            m[k] = mk;
            // m_k * N_0 closes column k; its hi goes to column k+1 only
            let mut xlo = zero;
            let mut xhi = zero;
            let n0v = ld(n, 0);
            xlo = _mm512_madd52lo_epu64(xlo, mk, n0v);
            xhi = _mm512_madd52hi_epu64(xhi, mk, n0v);
            total = _mm512_add_epi64(t, xlo);
            hi_prev = _mm512_add_epi64(ha, _mm512_add_epi64(hm, xhi));
        } else {
            // hm belongs to column k+1
            total = _mm512_add_epi64(_mm512_add_epi64(la, hi_prev), _mm512_add_epi64(carry, lm));
            hi_prev = _mm512_add_epi64(ha, hm);
        }

        carry = _mm512_srli_epi64(total, 52);
        if k >= S {
            st(out, k - S, _mm512_and_si512(total, mask52));
        }
    }
    let tail = _mm512_add_epi64(carry, hi_prev);
    st(out, S - 1, _mm512_and_si512(tail, mask52));
}

/// Column-wise Montgomery squaring: unordered limb pairs accumulate once and
/// double at the column finalize (the diagonal is not doubled), so the
/// instruction count is ~`3*S^2 + 2S` IFMAs against `4*S^2 + S` for `mul`.
#[target_feature(enable = "avx512f,avx512ifma")]
unsafe fn vec_sqrmod<const S: usize>(a: *const u64, n: *const u64, inv: u64, out: *mut u64) {
    let zero = _mm512_setzero_si512();
    let mask52 = _mm512_set1_epi64(M52 as i64);
    let invv = _mm512_set1_epi64(inv as i64);
    let ld = |p: *const u64, i: usize| _mm512_loadu_si512(p.add(i * LANES).cast::<__m512i>());
    let st = |p: *mut u64, i: usize, v: __m512i| {
        _mm512_storeu_si512(p.add(i * LANES).cast::<__m512i>(), v);
    };

    let mut carry = zero;
    let mut hi_a = zero; // doubled hi sums of the a*a pairs (diag once)
    let mut hi_m = zero; // hi sums of the m*N products (not doubled)
    let mut m = [zero; S];

    for k in 0..2 * S - 1 {
        let ilo = k.saturating_sub(S - 1);
        let ihi = if k < S - 1 { k } else { S - 1 };
        let imax = if ihi < k / 2 { ihi } else { k / 2 };

        let mut la = zero;
        let mut ha = zero;
        let mut ldg = zero;
        let mut hdg = zero;
        let mut i = ilo;
        while i <= imax {
            let av = ld(a, i);
            let bv = ld(a, k - i);
            if 2 * i == k {
                ldg = _mm512_madd52lo_epu64(ldg, av, bv);
                hdg = _mm512_madd52hi_epu64(hdg, av, bv);
            } else {
                la = _mm512_madd52lo_epu64(la, av, bv);
                ha = _mm512_madd52hi_epu64(ha, av, bv);
            }
            i += 1;
        }
        let la2 = _mm512_add_epi64(_mm512_add_epi64(la, la), ldg);
        let ha2 = _mm512_add_epi64(_mm512_add_epi64(ha, ha), hdg);

        let mut lm = zero;
        let mut hm = zero;
        {
            let i2hi = if k < S { k } else { S };
            let mut i2 = ilo;
            while i2 < i2hi {
                let mv = m[i2];
                let nv = ld(n, k - i2);
                lm = _mm512_madd52lo_epu64(lm, mv, nv);
                hm = _mm512_madd52hi_epu64(hm, mv, nv);
                i2 += 1;
            }
        }

        let total;
        if k < S {
            let t = _mm512_add_epi64(
                _mm512_add_epi64(la2, _mm512_add_epi64(hi_a, hi_m)),
                _mm512_add_epi64(carry, lm),
            );
            let mk = _mm512_and_si512(_mm512_mullo_epi64(invv, t), mask52);
            m[k] = mk;
            let mut xlo = zero;
            let mut xhi = zero;
            let n0v = ld(n, 0);
            xlo = _mm512_madd52lo_epu64(xlo, mk, n0v);
            xhi = _mm512_madd52hi_epu64(xhi, mk, n0v);
            total = _mm512_add_epi64(t, xlo);
            hi_m = _mm512_add_epi64(hm, xhi);
        } else {
            total = _mm512_add_epi64(
                _mm512_add_epi64(la2, _mm512_add_epi64(hi_a, hi_m)),
                _mm512_add_epi64(carry, lm),
            );
            hi_m = hm;
        }

        hi_a = ha2;
        carry = _mm512_srli_epi64(total, 52);
        if k >= S {
            st(out, k - S, _mm512_and_si512(total, mask52));
        }
    }
    let tail = _mm512_add_epi64(carry, _mm512_add_epi64(hi_a, hi_m));
    st(out, S - 1, _mm512_and_si512(tail, mask52));
}

/// Masked conditional subtract: lane <- lane - N where the lane value >= N.
#[target_feature(enable = "avx512f")]
unsafe fn vec_final_sub<const S: usize>(io: *mut u64, n: *const u64) {
    let mask52 = _mm512_set1_epi64(M52 as i64);
    let ld = |p: *const u64, i: usize| _mm512_loadu_si512(p.add(i * LANES).cast::<__m512i>());

    // A lane needs the subtract iff its value >= N; the decision is made at
    // the most significant differing limb.
    let mut decided = 0u8;
    let mut flag = 0u8;
    for j in (0..S).rev() {
        let rj = ld(io, j);
        let nj = ld(n, j);
        let gt = _mm512_cmpgt_epu64_mask(rj, nj);
        let lt = _mm512_cmplt_epu64_mask(rj, nj);
        flag |= gt & !decided;
        decided |= gt | lt;
    }
    if flag == 0 {
        return;
    }

    let mut borrow = _mm512_setzero_si512();
    for j in 0..S {
        let rj = ld(io, j);
        let nj = ld(n, j);
        let t = _mm512_sub_epi64(rj, nj);
        let br1 = _mm512_cmplt_epu64_mask(rj, nj);
        let t2 = _mm512_sub_epi64(t, borrow);
        let br2 = _mm512_cmplt_epu64_mask(t, borrow);
        let need = br1 | br2;
        borrow = _mm512_maskz_set1_epi64(need, 1i64);
        let t3 = _mm512_and_si512(t2, mask52);
        _mm512_mask_storeu_epi64(io.add(j * LANES).cast::<i64>(), flag, t3);
    }
}

/// Masked ladder: eight independent exponents, one instruction stream.
// the pointer bundle is the kernel's calling convention: lanes stay in
// registers and the alternative (a params struct) would force a spill.
#[allow(clippy::too_many_arguments)]
/// On return every lane holds `base_lane^exp_lane` in Montgomery form
/// (canonically `< N`) — the caller extracts through `residues`.
#[target_feature(enable = "avx512f,avx512ifma")]
unsafe fn vec_powm<const S: usize>(
    base: *const u64, // 8 bases in Montgomery form
    one: *const u64,  // 8 copies of the Montgomery one (in-domain identity)
    n: *const u64,
    inv: u64,
    masks: &[u8], // masks[step]: lane j exponent bit `step` (LSB = step 0)
    data: *mut u64,
    r: *mut u64,
    t: *mut u64,
    sel: *mut u64,
) {
    // r <- one (Montgomery one for every lane)
    for j in 0..S {
        _mm512_storeu_si512(
            r.add(j * LANES).cast::<__m512i>(),
            _mm512_loadu_si512(one.add(j * LANES).cast::<__m512i>()),
        );
    }
    let (mut src, mut dst) = (r, t);
    let mut step = masks.len();
    while step > 0 {
        step -= 1;
        vec_sqrmod::<S>(src, n, inv, dst);
        vec_final_sub::<S>(dst, n);
        mem::swap(&mut src, &mut dst);
        let mk = masks[step];
        if mk != 0 {
            // sel limb j = base limb j where the lane bit is set, else that
            // lane's own Montgomery-one limb j (the in-domain identity).
            // A limb-0 broadcast would corrupt every mask-off lane.
            for j in 0..S {
                let one_j = _mm512_loadu_si512(one.add(j * LANES).cast::<__m512i>());
                let sv = _mm512_mask_loadu_epi64(one_j, mk, base.add(j * LANES).cast::<i64>());
                _mm512_storeu_si512(sel.add(j * LANES).cast::<__m512i>(), sv);
            }
            vec_mulmod::<S>(src, sel, n, inv, dst);
            vec_final_sub::<S>(dst, n);
            mem::swap(&mut src, &mut dst);
        }
    }
    // stay in Montgomery form: the loop leaves the result in `src`
    if src != data {
        for j in 0..S {
            _mm512_storeu_si512(
                data.add(j * LANES).cast::<__m512i>(),
                _mm512_loadu_si512(src.add(j * LANES).cast::<__m512i>()),
            );
        }
    }
}

// ---------------------------------------------------------------------------
// dispatch
// ---------------------------------------------------------------------------

unsafe fn dispatch_mul(
    s: usize,
    a: *const u64,
    b: *const u64,
    n: *const u64,
    inv: u64,
    out: *mut u64,
) {
    match s {
        4 => vec_mulmod::<4>(a, b, n, inv, out),
        5 => vec_mulmod::<5>(a, b, n, inv, out),
        6 => vec_mulmod::<6>(a, b, n, inv, out),
        7 => vec_mulmod::<7>(a, b, n, inv, out),
        8 => vec_mulmod::<8>(a, b, n, inv, out),
        10 => vec_mulmod::<10>(a, b, n, inv, out),
        12 => vec_mulmod::<12>(a, b, n, inv, out),
        16 => vec_mulmod::<16>(a, b, n, inv, out),
        20 => vec_mulmod::<20>(a, b, n, inv, out),
        24 => vec_mulmod::<24>(a, b, n, inv, out),
        32 => vec_mulmod::<32>(a, b, n, inv, out),
        40 => vec_mulmod::<40>(a, b, n, inv, out),
        _ => unreachable!("dispatch table guarantees S in {{4..8,10,12,16,20,24,32,40}}"),
    }
}

unsafe fn dispatch_sqr(s: usize, a: *const u64, n: *const u64, inv: u64, out: *mut u64) {
    match s {
        4 => vec_sqrmod::<4>(a, n, inv, out),
        5 => vec_sqrmod::<5>(a, n, inv, out),
        6 => vec_sqrmod::<6>(a, n, inv, out),
        7 => vec_sqrmod::<7>(a, n, inv, out),
        8 => vec_sqrmod::<8>(a, n, inv, out),
        10 => vec_sqrmod::<10>(a, n, inv, out),
        12 => vec_sqrmod::<12>(a, n, inv, out),
        16 => vec_sqrmod::<16>(a, n, inv, out),
        20 => vec_sqrmod::<20>(a, n, inv, out),
        24 => vec_sqrmod::<24>(a, n, inv, out),
        32 => vec_sqrmod::<32>(a, n, inv, out),
        40 => vec_sqrmod::<40>(a, n, inv, out),
        _ => unreachable!("dispatch table guarantees S in {{4..8,10,12,16,20,24,32,40}}"),
    }
}

unsafe fn dispatch_sub(s: usize, io: *mut u64, n: *const u64) {
    match s {
        4 => vec_final_sub::<4>(io, n),
        5 => vec_final_sub::<5>(io, n),
        6 => vec_final_sub::<6>(io, n),
        7 => vec_final_sub::<7>(io, n),
        8 => vec_final_sub::<8>(io, n),
        10 => vec_final_sub::<10>(io, n),
        12 => vec_final_sub::<12>(io, n),
        16 => vec_final_sub::<16>(io, n),
        20 => vec_final_sub::<20>(io, n),
        24 => vec_final_sub::<24>(io, n),
        32 => vec_final_sub::<32>(io, n),
        40 => vec_final_sub::<40>(io, n),
        _ => unreachable!("dispatch table guarantees S in {{4..8,10,12,16,20,24,32,40}}"),
    }
}

#[allow(clippy::too_many_arguments)]
unsafe fn dispatch_powm(
    s: usize,
    base: *const u64,
    one: *const u64,
    n: *const u64,
    inv: u64,
    masks: &[u8],
    data: *mut u64,
    r: *mut u64,
    t: *mut u64,
    sel: *mut u64,
) {
    match s {
        4 => vec_powm::<4>(base, one, n, inv, masks, data, r, t, sel),
        5 => vec_powm::<5>(base, one, n, inv, masks, data, r, t, sel),
        6 => vec_powm::<6>(base, one, n, inv, masks, data, r, t, sel),
        7 => vec_powm::<7>(base, one, n, inv, masks, data, r, t, sel),
        8 => vec_powm::<8>(base, one, n, inv, masks, data, r, t, sel),
        10 => vec_powm::<10>(base, one, n, inv, masks, data, r, t, sel),
        12 => vec_powm::<12>(base, one, n, inv, masks, data, r, t, sel),
        16 => vec_powm::<16>(base, one, n, inv, masks, data, r, t, sel),
        20 => vec_powm::<20>(base, one, n, inv, masks, data, r, t, sel),
        24 => vec_powm::<24>(base, one, n, inv, masks, data, r, t, sel),
        32 => vec_powm::<32>(base, one, n, inv, masks, data, r, t, sel),
        40 => vec_powm::<40>(base, one, n, inv, masks, data, r, t, sel),
        _ => unreachable!("dispatch table guarantees S in {{4..8,10,12,16,20,24,32,40}}"),
    }
}

// ---------------------------------------------------------------------------
// lane state
// ---------------------------------------------------------------------------

/// The batched lane state on the IFMA path: a read-only view of the ring's
/// precomputed radix constants ([`VecCtx`], shared by every batch of the
/// ring) plus this batch's values and ladder scratch, all in limb-major SoA
/// layout over `s` 52-bit limbs.
#[derive(Clone)]
pub(crate) struct Lane8<'a> {
    ctx: &'a VecCtx,
    data: Box<[u64]>,
    t: Box<[u64]>,
    sel: Box<[u64]>,
}

impl<'a> Lane8<'a> {
    /// Bring `xs` into Montgomery form on the shared ring constants (each
    /// input is reduced modulo the modulus first). `ctx` is `None` when the
    /// ring carries no kernel constants (the CPU lacks IFMA or the modulus
    /// size has no kernel instantiation).
    pub(crate) fn from_residues(ctx: Option<&'a VecCtx>, xs: [&UBig; LANES]) -> Option<Self> {
        let ctx = ctx?;
        Some(Lane8 {
            ctx,
            data: Self::to_montgomery(ctx, xs),
            t: Self::scratch(ctx),
            sel: Self::scratch(ctx),
        })
    }

    /// A batch whose lanes all hold the Montgomery one.
    pub(crate) fn one(ctx: Option<&'a VecCtx>) -> Option<Self> {
        let ctx = ctx?;
        Some(Lane8 {
            ctx,
            data: ctx.one_soa.clone(),
            t: Self::scratch(ctx),
            sel: Self::scratch(ctx),
        })
    }

    fn scratch(ctx: &VecCtx) -> Box<[u64]> {
        alloc::vec![0u64; ctx.s * LANES].into_boxed_slice()
    }

    /// Bring plain residues into Montgomery form: REDC(x * R^2) per lane,
    /// reducing each input modulo the modulus first.
    fn to_montgomery(ctx: &VecCtx, xs: [&UBig; LANES]) -> Box<[u64]> {
        let owned: Vec<Box<[u64]>> = xs
            .iter()
            .map(|x| {
                // Plain arithmetic: the remainder keeps every lane < N, so
                // all packed digits are < 2^52.
                let r = *x % &ctx.n_ub;
                r.as_words().to_vec().into_boxed_slice()
            })
            .collect();
        let refs: [&[u64]; LANES] = core::array::from_fn(|i| owned[i].as_ref());
        let a = pack8(&refs, ctx.s);
        let mut out = alloc::vec![0u64; ctx.s * LANES];
        // SAFETY: dispatch-table size; buffers sized `s * LANES`.
        unsafe {
            dispatch_mul(
                ctx.s,
                a.as_ptr(),
                ctx.r2_soa.as_ptr(),
                ctx.n_soa.as_ptr(),
                ctx.inv,
                out.as_mut_ptr(),
            );
            dispatch_sub(ctx.s, out.as_mut_ptr(), ctx.n_soa.as_ptr());
        }
        out.into_boxed_slice()
    }

    /// In-place batched Montgomery multiplication, `data *= other` per lane.
    pub(crate) fn mul(&mut self, other: &Self) {
        debug_assert_eq!(self.ctx.s, other.ctx.s);
        // SAFETY: dispatch-table size; both operands are `s * LANES` SoA
        // buffers; the product writes into scratch `t` and swaps back.
        unsafe {
            dispatch_mul(
                self.ctx.s,
                self.data.as_ptr(),
                other.data.as_ptr(),
                self.ctx.n_soa.as_ptr(),
                self.ctx.inv,
                self.t.as_mut_ptr(),
            );
            dispatch_sub(self.ctx.s, self.t.as_mut_ptr(), self.ctx.n_soa.as_ptr());
        }
        mem::swap(&mut self.data, &mut self.t);
    }

    /// In-place batched Montgomery squaring, `data = data^2` per lane.
    pub(crate) fn sqr(&mut self) {
        // SAFETY: dispatch-table size; buffers sized `s * LANES`.
        unsafe {
            dispatch_sqr(
                self.ctx.s,
                self.data.as_ptr(),
                self.ctx.n_soa.as_ptr(),
                self.ctx.inv,
                self.t.as_mut_ptr(),
            );
            dispatch_sub(self.ctx.s, self.t.as_mut_ptr(), self.ctx.n_soa.as_ptr());
        }
        mem::swap(&mut self.data, &mut self.t);
    }

    /// In-place batched exponentiation with independent per-lane exponents.
    /// The result stays in Montgomery form, canonically `< N`; chain further
    /// operations or call [`residues`](Self::residues) to leave the ring.
    pub(crate) fn pow(&mut self, exps: [&UBig; LANES]) {
        let max_bits = exps.iter().map(|e| e.bit_len()).max().unwrap_or(1).max(1);
        let mut masks = alloc::vec![0u8; max_bits];
        for (step, mk) in masks.iter_mut().enumerate() {
            let mut b = 0u8;
            for (lane, e) in exps.iter().enumerate() {
                let word = e.as_words().get(step / 64).copied().unwrap_or(0);
                let bit = (word >> (step % 64)) & 1;
                b |= (bit as u8) << lane;
            }
            *mk = b;
        }
        let mut data = self.data.clone();
        // SAFETY: dispatch-table size; `data`/`t`/`sel` are `s * LANES`
        // buffers owned by this lane set; `vec_powm` leaves the canonical
        // result in `data`.
        unsafe {
            dispatch_powm(
                self.ctx.s,
                self.data.as_ptr(),
                self.ctx.one_soa.as_ptr(),
                self.ctx.n_soa.as_ptr(),
                self.ctx.inv,
                &masks,
                data.as_mut_ptr(),
                data.as_mut_ptr(),
                self.t.as_mut_ptr(),
                self.sel.as_mut_ptr(),
            );
        }
        self.data = data;
    }

    /// Leave the Montgomery domain: REDC(data * 1) per lane.
    pub(crate) fn residues(&self) -> [UBig; LANES] {
        let mut tmp = alloc::vec![0u64; self.ctx.s * LANES];
        // SAFETY: dispatch-table size; buffers sized `s * LANES`.
        unsafe {
            dispatch_mul(
                self.ctx.s,
                self.data.as_ptr(),
                self.ctx.one_int_soa.as_ptr(),
                self.ctx.n_soa.as_ptr(),
                self.ctx.inv,
                tmp.as_mut_ptr(),
            );
            dispatch_sub(self.ctx.s, tmp.as_mut_ptr(), self.ctx.n_soa.as_ptr());
        }
        unpack8(&tmp, self.ctx.s)
    }
}

/// Precompute the ring's radix constants for the batched kernel: the packed
/// modulus, the negated inverse of its low digit, `R^2 mod N` (radix
/// `R = 2^(52*s)`) and the Montgomery one. Returns `None` when the CPU
/// lacks IFMA or the modulus size has no kernel instantiation; the result
/// is read-only and shared by every batch of the ring.
pub(crate) fn large_ctx_new(n_ub: &UBig) -> Option<Box<VecCtx>> {
    if !supported() {
        return None;
    }
    let s = limbs_for(n_ub.bit_len());
    if !fits(s) {
        return None;
    }
    let n_owned = n_ub.as_words().to_vec();
    let n_soa = pack8(&[n_owned.as_slice(); LANES], s);
    let inv = n0inv(n_soa[0]);
    let r2_ub = UBig::from(2u8).pow(104 * s) % n_ub;
    let r2_owned = r2_ub.as_words().to_vec();
    let r2_soa = pack8(&[r2_owned.as_slice(); LANES], s);
    // one = REDC(1 * R^2) = R mod N, computed once by the kernel itself
    let one_words = [1u64];
    let one_digits = pack8(&[one_words.as_slice(); LANES], s);
    let mut one_soa = alloc::vec![0u64; s * LANES];
    // SAFETY: `s` is a dispatch-table size and all buffers are `s * LANES`
    // words of SoA state of the ring constants.
    unsafe {
        dispatch_mul(
            s,
            one_digits.as_ptr(),
            r2_soa.as_ptr(),
            n_soa.as_ptr(),
            inv,
            one_soa.as_mut_ptr(),
        );
        dispatch_sub(s, one_soa.as_mut_ptr(), n_soa.as_ptr());
    }
    let one_int_soa = {
        let words = [1u64];
        pack8(&[words.as_slice(); LANES], s)
    };
    Some(Box::new(VecCtx {
        n_ub: n_ub.clone(),
        n_soa,
        one_soa: one_soa.into_boxed_slice(),
        one_int_soa,
        r2_soa,
        inv,
        s,
    }))
}
