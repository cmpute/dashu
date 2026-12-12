//! Radix-2 transform drivers for the IFMA lanes.
//!
//! Forward: Gentleman-Sande DIF (natural order in, bit-reversed out);
//! inverse: Cooley-Tukey DIT (bit-reversed in, natural order out). The two
//! bit-reversal permutations cancel around the pointwise stage, so no
//! explicit permutation ever runs — the same scheme as the FMA-NTT and the
//! integer NTT backends.
//!
//! Every stage of a `len`-point transform has exactly `len / 2`
//! butterflies. Stages with a block half-length `H = M/2 >= W` run on the
//! vector kernels: within a block, `W` consecutive butterflies share one
//! contiguous twiddle load, and the `u`/`v` halves of each block are two
//! contiguous windows, so the hot loop needs no shuffles. The shortest
//! stages (`H < W`, at most `log2(2*W) - 1` of them) run on the scalar
//! twins of the same butterflies.
//!
//! Twiddle factors are stored **in Montgomery form** (`w * R mod p`), and
//! every stage's table is generated through the Montgomery kernel itself —
//! no exact division anywhere on the path. Two properties make the shapes
//! work out:
//! * applied to a plain-domain value, an in-domain twiddle multiplies
//!   plainly: `mont(x, w*R) = x*w*R/R = x*w`, so the butterflies keep the
//!   spectra in the plain domain (the Montgomery form acts exactly like a
//!   Shoup pair, minus the quotient column);
//! * [`super::field`]`::mont` is closed on two in-domain operands,
//!   so the table generator advances through the domain as well.
//!
//! The generation is *blocked* to break the scalar dependency chain: a
//! per-stage mini-table of the first `W` seed powers (one vector) and a
//! scalar chain of block bases let every `W`-entry rung of the table be
//! produced by a single vector Montgomery multiplication. The per-stage
//! tables live in caller-provided scratch of `len / 2` slots, one column
//! wide (the Shoup quotient column of the previous design is gone).
//!
//! The pointwise stage and the final scaling both run through the same
//! kernel: the pointwise product carries the pipeline's single `R^-1`
//! factor (`mont(x, y) = x*y/R`), and the caller's scaling constant
//! `c = R^2 * len^-1 mod p` undoes it together with the unnormalized
//! inverse transform's `len` (see `scale`).

use super::field::{Prime, R};
// the scalar model functions below call the field kernels directly
#[cfg(test)]
use super::field::{addmod_scalar, mont_scalar, submod_scalar};
use crate::mul::ifma_ntt::isa::Isa;
use num_modular::{ModularCoreOps, ModularPow};

/// Exponent of the per-stage twiddle seed: `omega^(2^32 / M)` for the
/// stage of block length `M` (a power of two not exceeding `2^32`).
#[inline]
fn stage_seed_exponent(m: usize) -> u64 {
    debug_assert!(m <= 1usize << 32 && m.is_power_of_two());
    (1u64 << 32) / m as u64
}

/// The forward stage seed in Montgomery form: `omega^(2^32/M) * R mod p`.
/// Cold path (two exact modular operations per stage, via `num_modular`).
fn forward_stage_seed_mont(prime: Prime, m: usize) -> u64 {
    prime
        .omega
        .powm(stage_seed_exponent(m), &prime.p)
        .mulm(&R, &prime.p)
}

/// The inverse stage seed in Montgomery form, from the inverse root.
fn inverse_stage_seed_mont(prime: Prime, m: usize) -> u64 {
    prime
        .omega_inv
        .powm(stage_seed_exponent(m), &prime.p)
        .mulm(&R, &prime.p)
}

// The three per-ISA driver modules. One macro body, three instantiations;
// each wraps the matching lane-kernel module of `field`.
macro_rules! drivers {
    ($name:ident, $lanes:ident, $tf:literal, $doc:literal) => {
        #[doc = $doc]
        pub(crate) mod $name {
            // The lanes modules and these driver modules share their names
            // (one pair per instruction set), so the field side must be
            // reached by its absolute path.
            use crate::mul::ifma_ntt::field::$lanes as l;
            use crate::mul::ifma_ntt::field::{self, Prime, R};
            use l::Reg;

            /// The per-transform register constants, splatted once instead
            /// of threaded through every sweep call.
            struct StageRegs {
                p: Reg,
                pm1: Reg,
                pinv: Reg,
            }

            impl StageRegs {
                /// SAFETY: the CPU must support this module's instruction
                /// set.
                unsafe fn splat(prime: Prime) -> Self {
                    StageRegs {
                        p: l::splat(prime.p as i64),
                        pm1: l::splat((prime.p - 1) as i64),
                        pinv: l::splat(prime.pinv as i64),
                    }
                }
            }

            /// Build the stage's twiddle table of `h` entries in Montgomery
            /// form: blocked generation, `h/W` scalar chain steps plus
            /// `h/W` vector multiplications, no exact division anywhere.
            ///
            /// SAFETY: the CPU must support this module's instruction set
            /// (guaranteed by the dispatch in [`super::forward_pair`]).
            #[target_feature(enable = $tf)]
            unsafe fn build_stage_table(tw: &mut [u64], h: usize, seed_m: u64, prime: Prime) {
                // One in Montgomery form is `R mod p`; `mini[i]` holds
                // `seed^i` in the domain for `i < W` (exactly one vector).
                let one_m = R % prime.p;
                let mut mini = [0u64; l::W];
                let mut acc = one_m;
                for slot in mini.iter_mut() {
                    *slot = acc;
                    acc = field::mont_scalar(prime.p, prime.pinv, acc, seed_m);
                }
                // After the loop `acc` is `seed^W` in the domain: the
                // factor that advances the block bases.
                let pv = l::splat(prime.p as i64);
                let pinvv = l::splat(prime.pinv as i64);
                let mut base = one_m;
                let mut k = 0;
                while k + l::W <= h {
                    // SAFETY: `k + W <= h <= tw.len()` and `mini` is `W`
                    // long.
                    let bv = l::splat(base as i64);
                    let mv = l::load(&mini, 0);
                    l::store(tw, k, l::mont(bv, mv, pv, pinvv));
                    base = field::mont_scalar(prime.p, prime.pinv, base, acc);
                    k += l::W;
                }
                for i in 0..h - k {
                    tw[k + i] = field::mont_scalar(prime.p, prime.pinv, base, mini[i]);
                }
            }

            /// One vectorized DIF sweep over every block of length `m`.
            ///
            /// SAFETY: as `build_stage_table`; the block geometry must
            /// match the current stage (`h = m/2 >= W`, `m <= len`).
            #[target_feature(enable = $tf)]
            unsafe fn sweep_dif(
                data: &mut [u64],
                len: usize,
                m: usize,
                h: usize,
                tw: &[u64],
                regs: &StageRegs,
            ) {
                let mut base = 0;
                while base < len {
                    let mut j = 0;
                    while j < h {
                        // SAFETY: `j + W <= h <= tw.len()`, and
                        // `base + h + j + W <= base + m <= len`.
                        let wv = l::load(tw, j);
                        let u = l::load(data, base + j);
                        let v = l::load(data, base + h + j);
                        let s = l::addmod(u, v, regs.p, regs.pm1);
                        let d = l::submod(u, v, regs.p);
                        let dd = l::mont(d, wv, regs.p, regs.pinv);
                        l::store(data, base + j, s);
                        l::store(data, base + h + j, dd);
                        j += l::W;
                    }
                    base += m;
                }
            }

            /// One scalar DIF sweep (the shortest stages, `h < W`).
            ///
            /// SAFETY: as `build_stage_table`.
            #[target_feature(enable = $tf)]
            unsafe fn sweep_dif_scalar(
                data: &mut [u64],
                len: usize,
                m: usize,
                h: usize,
                tw: &[u64],
                prime: Prime,
            ) {
                let mut base = 0;
                while base < len {
                    for j in 0..h {
                        let u = data[base + j];
                        let v = data[base + h + j];
                        data[base + j] = field::addmod_scalar(prime.p, u, v);
                        data[base + h + j] = field::mont_scalar(
                            prime.p,
                            prime.pinv,
                            field::submod_scalar(prime.p, u, v),
                            tw[j],
                        );
                    }
                    base += m;
                }
            }

            /// Forward transform of both operands, stage by stage: the
            /// per-stage table is built once and applied to `a` and `b`
            /// back to back. Natural order in, bit-reversed order out.
            ///
            /// SAFETY: the CPU must support this module's instruction set.
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn forward_pair(
                a: &mut [u64],
                b: &mut [u64],
                log_len: u32,
                prime: Prime,
                tw: &mut [u64],
            ) {
                let len = 1usize << log_len;
                // SAFETY: `isa` comes from the runtime detection.
                let regs = StageRegs::splat(prime);
                let mut m = len;
                while m >= 2 {
                    let h = m >> 1;
                    let seed_m = super::forward_stage_seed_mont(prime, m);
                    build_stage_table(tw, h, seed_m, prime);
                    if m >= 2 * l::W {
                        // SAFETY: as above.
                        sweep_dif(a, len, m, h, tw, &regs);
                        sweep_dif(b, len, m, h, tw, &regs);
                    } else {
                        // SAFETY: as above.
                        sweep_dif_scalar(a, len, m, h, tw, prime);
                        sweep_dif_scalar(b, len, m, h, tw, prime);
                    }
                    m >>= 1;
                }
            }

            /// Forward transform of one operand ([`forward_pair`]'s
            /// squaring twin).
            ///
            /// SAFETY: the CPU must support this module's instruction set.
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn forward(
                data: &mut [u64],
                log_len: u32,
                prime: Prime,
                tw: &mut [u64],
            ) {
                let len = 1usize << log_len;
                // SAFETY: `isa` comes from the runtime detection.
                let regs = StageRegs::splat(prime);
                let mut m = len;
                while m >= 2 {
                    let h = m >> 1;
                    let seed_m = super::forward_stage_seed_mont(prime, m);
                    build_stage_table(tw, h, seed_m, prime);
                    if m >= 2 * l::W {
                        // SAFETY: as above.
                        sweep_dif(data, len, m, h, tw, &regs);
                    } else {
                        // SAFETY: as above.
                        sweep_dif_scalar(data, len, m, h, tw, prime);
                    }
                    m >>= 1;
                }
            }

            /// One vectorized DIT sweep over every block of length `m`:
            /// `out[j] = u + v*w^-1`, `out[j+h] = u - v*w^-1`.
            ///
            /// SAFETY: as `build_stage_table`.
            #[target_feature(enable = $tf)]
            unsafe fn sweep_dit(
                data: &mut [u64],
                len: usize,
                m: usize,
                h: usize,
                tw: &[u64],
                regs: &StageRegs,
            ) {
                let mut base = 0;
                while base < len {
                    let mut j = 0;
                    while j < h {
                        // SAFETY: as in `sweep_dif`.
                        let wv = l::load(tw, j);
                        let u = l::load(data, base + j);
                        let v = l::load(data, base + h + j);
                        let vs = l::mont(v, wv, regs.p, regs.pinv);
                        let s = l::addmod(u, vs, regs.p, regs.pm1);
                        let d = l::submod(u, vs, regs.p);
                        l::store(data, base + j, s);
                        l::store(data, base + h + j, d);
                        j += l::W;
                    }
                    base += m;
                }
            }

            /// One scalar DIT sweep (the shortest stages, `h < W`).
            ///
            /// SAFETY: as `build_stage_table`.
            #[target_feature(enable = $tf)]
            unsafe fn sweep_dit_scalar(
                data: &mut [u64],
                len: usize,
                m: usize,
                h: usize,
                tw: &[u64],
                prime: Prime,
            ) {
                let mut base = 0;
                while base < len {
                    for j in 0..h {
                        let u = data[base + j];
                        let v = data[base + h + j];
                        let vs = field::mont_scalar(prime.p, prime.pinv, v, tw[j]);
                        data[base + j] = field::addmod_scalar(prime.p, u, vs);
                        data[base + h + j] = field::submod_scalar(prime.p, u, vs);
                    }
                    base += m;
                }
            }

            /// Build the persistent stage-major twiddle tables for a
            /// transform of `log_len` points: `len - 1` entries per
            /// direction, stage `m`'s `H = m/2` factors at offset
            /// `len - m`. Built once and reused across every transform of
            /// a chunked pipeline (the balanced path regenerates per call
            /// instead — the tables cost nothing to rebuild, but the
            /// chunk loop amortizes them anyway).
            ///
            /// SAFETY: the CPU must support this module's instruction set.
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn build_stage_tables(
                fwd: &mut [u64],
                inv: &mut [u64],
                log_len: u32,
                prime: Prime,
            ) {
                let len = 1usize << log_len;
                let mut m = len;
                while m >= 2 {
                    let h = m >> 1;
                    let off = len - m;
                    debug_assert!(off + h <= fwd.len() && off + h <= inv.len());
                    let f_seed = super::forward_stage_seed_mont(prime, m);
                    build_stage_table(&mut fwd[off..off + h], h, f_seed, prime);
                    let i_seed = super::inverse_stage_seed_mont(prime, m);
                    build_stage_table(&mut inv[off..off + h], h, i_seed, prime);
                    m >>= 1;
                }
            }

            /// Forward transform from persistent stage-major tables (the
            /// chunked pipeline's per-chunk sweeps): same butterflies as
            /// [`forward`], tables pre-built by [`build_stage_tables`].
            ///
            /// SAFETY: the CPU must support this module's instruction set;
            /// `fwd` must have been built for this `log_len` and prime.
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn forward_with_table(
                data: &mut [u64],
                log_len: u32,
                prime: Prime,
                fwd: &[u64],
            ) {
                let len = 1usize << log_len;
                // SAFETY: `isa` comes from the runtime detection.
                let regs = StageRegs::splat(prime);
                let mut m = len;
                while m >= 2 {
                    let h = m >> 1;
                    let off = len - m;
                    if m >= 2 * l::W {
                        // SAFETY: as above.
                        sweep_dif(data, len, m, h, &fwd[off..off + h], &regs);
                    } else {
                        // SAFETY: as above.
                        sweep_dif_scalar(data, len, m, h, &fwd[off..off + h], prime);
                    }
                    m >>= 1;
                }
            }

            /// Inverse transform from persistent stage-major tables (the
            /// chunked pipeline's per-chunk sweeps).
            ///
            /// SAFETY: as [`forward_with_table`], for the inverse tables.
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn inverse_with_table(
                data: &mut [u64],
                log_len: u32,
                prime: Prime,
                inv: &[u64],
            ) {
                let len = 1usize << log_len;
                // SAFETY: `isa` comes from the runtime detection.
                let regs = StageRegs::splat(prime);
                let mut m = 2;
                while m <= len {
                    let h = m >> 1;
                    let off = len - m;
                    if m >= 2 * l::W {
                        // SAFETY: as above.
                        sweep_dit(data, len, m, h, &inv[off..off + h], &regs);
                    } else {
                        // SAFETY: as above.
                        sweep_dit_scalar(data, len, m, h, &inv[off..off + h], prime);
                    }
                    m <<= 1;
                }
            }

            /// Inverse transform, Cooley-Tukey DIT: bit-reversed order in,
            /// natural order out (unnormalized: the result carries the
            /// factor `len`, and — like the pointwise stage — the pipeline
            /// factor `R^-1`, which the caller's scaling constant removes).
            ///
            /// SAFETY: the CPU must support this module's instruction set.
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn inverse_dit(
                data: &mut [u64],
                log_len: u32,
                prime: Prime,
                tw: &mut [u64],
            ) {
                let len = 1usize << log_len;
                // SAFETY: `isa` comes from the runtime detection.
                let regs = StageRegs::splat(prime);
                let mut m = 2;
                while m <= len {
                    let h = m >> 1;
                    let seed_m = super::inverse_stage_seed_mont(prime, m);
                    build_stage_table(tw, h, seed_m, prime);
                    if m >= 2 * l::W {
                        // SAFETY: as above.
                        sweep_dit(data, len, m, h, tw, &regs);
                    } else {
                        // SAFETY: as above.
                        sweep_dit_scalar(data, len, m, h, tw, prime);
                    }
                    m <<= 1;
                }
            }

            /// Pointwise Montgomery product `data[i] *= other[i] / R`.
            ///
            /// SAFETY: the CPU must support this module's instruction set.
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn pointwise_mul(data: &mut [u64], other: &[u64], prime: Prime) {
                debug_assert_eq!(other.len(), data.len(), "pointwise operands must match");
                let len = data.len();
                let p = l::splat(prime.p as i64);
                let pinv = l::splat(prime.pinv as i64);
                let mut i = 0;
                while i + l::W <= len {
                    // SAFETY: `i + W <= len` on both slices.
                    let x = l::load(data, i);
                    let y = l::load(other, i);
                    l::store(data, i, l::mont(x, y, p, pinv));
                    i += l::W;
                }
                while i < len {
                    data[i] = field::mont_scalar(prime.p, prime.pinv, data[i], other[i]);
                    i += 1;
                }
            }

            /// Pointwise Montgomery square `data[i] *= data[i] / R`.
            ///
            /// SAFETY: the CPU must support this module's instruction set.
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn pointwise_sqr(data: &mut [u64], prime: Prime) {
                let len = data.len();
                let p = l::splat(prime.p as i64);
                let pinv = l::splat(prime.pinv as i64);
                let mut i = 0;
                while i + l::W <= len {
                    // SAFETY: `i + W <= len`.
                    let x = l::load(data, i);
                    l::store(data, i, l::mont(x, x, p, pinv));
                    i += l::W;
                }
                while i < len {
                    data[i] = field::mont_scalar(prime.p, prime.pinv, data[i], data[i]);
                    i += 1;
                }
            }

            /// Scale the first `t` coefficients by the Montgomery constant
            /// `c` — for this pipeline always
            /// `c = R^2 * len^-1 mod p` (see the caller).
            ///
            /// SAFETY: the CPU must support this module's instruction set.
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn scale(data: &mut [u64], t: usize, c: u64, prime: Prime) {
                let p = l::splat(prime.p as i64);
                let pinv = l::splat(prime.pinv as i64);
                let cv = l::splat(c as i64);
                let mut i = 0;
                while i + l::W <= t {
                    // SAFETY: `i + W <= t <= data.len()`.
                    let x = l::load(data, i);
                    l::store(data, i, l::mont(x, cv, p, pinv));
                    i += l::W;
                }
                while i < t {
                    data[i] = field::mont_scalar(prime.p, prime.pinv, data[i], c);
                    i += 1;
                }
            }
        }
    };
}

drivers!(vex256, vex256, "avx2,avxifma", "Transform drivers on the VEX.256 lane kernels.");
drivers!(
    evex512,
    evex512,
    "avx512ifma,avx512f",
    "Transform drivers on the EVEX.512 lane kernels."
);

/// Forward transforms of both operands, stage by stage with a shared
/// per-stage table: natural order in, bit-reversed out.
pub(crate) fn forward_pair(
    a: &mut [u64],
    b: &mut [u64],
    log_len: u32,
    prime: Prime,
    isa: Isa,
    tw: &mut [u64],
) {
    match isa {
        Isa::Vex256 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            vex256::forward_pair(a, b, log_len, prime, tw)
        },
        Isa::Evex512 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            evex512::forward_pair(a, b, log_len, prime, tw)
        },
    }
}

/// Forward transform of one operand (the squaring twin of
/// [`forward_pair`]).
pub(crate) fn forward(data: &mut [u64], log_len: u32, prime: Prime, isa: Isa, tw: &mut [u64]) {
    match isa {
        Isa::Vex256 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            vex256::forward(data, log_len, prime, tw)
        },
        Isa::Evex512 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            evex512::forward(data, log_len, prime, tw)
        },
    }
}

/// Inverse transform dispatch: bit-reversed in, natural order out
/// (unnormalized, carrying the factors `len` and `R^-1`).
pub(crate) fn inverse_dit(data: &mut [u64], log_len: u32, prime: Prime, isa: Isa, tw: &mut [u64]) {
    match isa {
        Isa::Vex256 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            vex256::inverse_dit(data, log_len, prime, tw)
        },
        Isa::Evex512 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            evex512::inverse_dit(data, log_len, prime, tw)
        },
    }
}

/// Pointwise Montgomery product dispatch.
pub(crate) fn pointwise_mul(data: &mut [u64], other: &[u64], prime: Prime, isa: Isa) {
    match isa {
        Isa::Vex256 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            vex256::pointwise_mul(data, other, prime)
        },
        Isa::Evex512 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            evex512::pointwise_mul(data, other, prime)
        },
    }
}

/// Pointwise Montgomery square dispatch.
pub(crate) fn pointwise_sqr(data: &mut [u64], prime: Prime, isa: Isa) {
    match isa {
        Isa::Vex256 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            vex256::pointwise_sqr(data, prime)
        },
        Isa::Evex512 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            evex512::pointwise_sqr(data, prime)
        },
    }
}

/// Build the persistent stage-major twiddle tables for both directions
/// (the chunked pipeline's per-prime pair).
pub(crate) fn build_stage_tables(
    fwd: &mut [u64],
    inv: &mut [u64],
    log_len: u32,
    prime: Prime,
    isa: Isa,
) {
    match isa {
        Isa::Vex256 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            vex256::build_stage_tables(fwd, inv, log_len, prime)
        },
        Isa::Evex512 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            evex512::build_stage_tables(fwd, inv, log_len, prime)
        },
    }
}

/// Forward transform from persistent stage-major tables.
pub(crate) fn forward_with_table(
    data: &mut [u64],
    log_len: u32,
    prime: Prime,
    isa: Isa,
    fwd: &[u64],
) {
    match isa {
        Isa::Vex256 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            vex256::forward_with_table(data, log_len, prime, fwd)
        },
        Isa::Evex512 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            evex512::forward_with_table(data, log_len, prime, fwd)
        },
    }
}

/// Inverse transform from persistent stage-major tables.
pub(crate) fn inverse_with_table(
    data: &mut [u64],
    log_len: u32,
    prime: Prime,
    isa: Isa,
    inv: &[u64],
) {
    match isa {
        Isa::Vex256 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            vex256::inverse_with_table(data, log_len, prime, inv)
        },
        Isa::Evex512 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            evex512::inverse_with_table(data, log_len, prime, inv)
        },
    }
}

/// Scale the first `t` coefficients back to plain residues. The pipeline's
/// single fixed-constant multiplication with `c = R^2 * len^-1 mod p`:
/// the pointwise stage carried `R^-1` and the unnormalized inverse DIT
/// carried `len`, so `array = len * conv / R` and
/// `mont(array, c) = array * c / R = conv`. `c < p` (canonical, as
/// `num_modular` produces it) satisfies the kernel's operand contract.
pub(crate) fn scale(data: &mut [u64], t: usize, c: u64, prime: Prime, isa: Isa) {
    debug_assert!(c < prime.p);
    match isa {
        Isa::Vex256 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            vex256::scale(data, t, c, prime)
        },
        Isa::Evex512 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            evex512::scale(data, t, c, prime)
        },
    }
}

// ---- scalar model of the whole transform layer (hardware-independent;
// compiled only for tests, where the pipeline-level tests drive it).
// The table walks a plain scalar chain — slower than the blocked
// vector generator, but the entries are identical values.

/// Scalar model of the forward transform.
#[cfg(test)]
pub(crate) fn forward_dif_model(data: &mut [u64], log_len: u32, prime: Prime, tw: &mut [u64]) {
    let len = 1usize << log_len;
    let mut m = len;
    while m >= 2 {
        let h = m >> 1;
        let seed_m = forward_stage_seed_mont(prime, m);
        let mut w = R % prime.p;
        for slot in tw[..h].iter_mut() {
            *slot = w;
            w = mont_scalar(prime.p, prime.pinv, w, seed_m);
        }
        let mut base = 0;
        while base < len {
            for j in 0..h {
                let u = data[base + j];
                let v = data[base + h + j];
                data[base + j] = addmod_scalar(prime.p, u, v);
                data[base + h + j] =
                    mont_scalar(prime.p, prime.pinv, submod_scalar(prime.p, u, v), tw[j]);
            }
            base += m;
        }
        m >>= 1;
    }
}

/// Scalar model of the inverse transform.
#[cfg(test)]
pub(crate) fn inverse_dit_model(data: &mut [u64], log_len: u32, prime: Prime, tw: &mut [u64]) {
    let len = 1usize << log_len;
    let mut m = 2;
    while m <= len {
        let h = m >> 1;
        let seed_m = inverse_stage_seed_mont(prime, m);
        let mut w = R % prime.p;
        for slot in tw[..h].iter_mut() {
            *slot = w;
            w = mont_scalar(prime.p, prime.pinv, w, seed_m);
        }
        let mut base = 0;
        while base < len {
            for j in 0..h {
                let u = data[base + j];
                let v = data[base + h + j];
                let vs = mont_scalar(prime.p, prime.pinv, v, tw[j]);
                data[base + j] = addmod_scalar(prime.p, u, vs);
                data[base + h + j] = submod_scalar(prime.p, u, vs);
            }
            base += m;
        }
        m <<= 1;
    }
}

/// Scalar model of [`pointwise_mul`].
#[cfg(test)]
pub(crate) fn pointwise_mul_model(data: &mut [u64], other: &[u64], prime: Prime) {
    for (x, &y) in data.iter_mut().zip(other) {
        *x = mont_scalar(prime.p, prime.pinv, *x, y);
    }
}

/// Scalar model of [`pointwise_sqr`].
#[cfg(test)]
pub(crate) fn pointwise_sqr_model(data: &mut [u64], prime: Prime) {
    for x in data.iter_mut() {
        *x = mont_scalar(prime.p, prime.pinv, *x, *x);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mul::ifma_ntt::field::{Prime, PRIMES, R};
    use alloc::vec::Vec;
    use num_modular::{ModularCoreOps, ModularPow, ModularUnaryOps};

    /// Deterministic pseudo-random generator (no external dependencies).
    fn lcg(state: &mut u64) -> u64 {
        *state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        *state >> 16
    }

    /// `rev(j)` over `bits` bits.
    fn bit_reverse(j: usize, bits: u32) -> usize {
        usize::reverse_bits(j) >> (usize::BITS - bits)
    }

    /// Naive quadratic DFT, `X_j = sum_i d_i * omega^(i*j) mod p`.
    fn naive_dft(data: &[u64], prime: Prime) -> Vec<u64> {
        let len = data.len();
        let omega = prime.omega.powm((1u64 << 32) / len as u64, &prime.p);
        let mut out = Vec::with_capacity(len);
        for j in 0..len {
            // the running factor advances by omega^j per term
            let step = omega.powm(j as u64, &prime.p);
            let mut acc = 0u64;
            let mut w = 1u64;
            for &d in data {
                acc = acc.addm(&d.mulm(&w, &prime.p), &prime.p);
                w = w.mulm(&step, &prime.p);
            }
            out.push(acc);
        }
        out
    }

    fn random_canonical(len: usize, p: u64, state: &mut u64) -> Vec<u64> {
        (0..len).map(|_| lcg(state) % p).collect()
    }

    #[test]
    fn test_forward_model_matches_naive_dft_bitreversed() {
        let mut tw = [0u64; 128];
        let mut state = 0xdead_beef_cafe_babeu64;
        for prime in PRIMES {
            for log_len in 1..=8u32 {
                let len = 1usize << log_len;
                let data = random_canonical(len, prime.p, &mut state);
                let mut work = data.clone();
                forward_dif_model(&mut work, log_len, prime, &mut tw);
                let dft = naive_dft(&data, prime);
                // DIF emits the spectrum in bit-reversed order; the
                // Montgomery-form twiddles keep the values plain.
                for (j, &x) in dft.iter().enumerate() {
                    assert_eq!(work[bit_reverse(j, log_len)], x);
                }
            }
        }
    }

    #[test]
    fn test_inverse_model_undoes_forward_up_to_len() {
        let mut tw = [0u64; 256];
        let mut state = 0x0123_4567_89ab_cdefu64;
        for prime in PRIMES {
            for log_len in 1..=8u32 {
                let len = 1usize << log_len;
                let data = random_canonical(len, prime.p, &mut state);
                let mut work = data.clone();
                forward_dif_model(&mut work, log_len, prime, &mut tw);
                inverse_dit_model(&mut work, log_len, prime, &mut tw);
                // The twiddle-only round trip meets no Montgomery
                // multiplication (the pointwise stage is absent and the
                // twiddles act plainly), so the unnormalized inverse
                // reproduces exactly `len * d`.
                for (i, &d) in data.iter().enumerate() {
                    let expected = (len as u64).mulm(&d, &prime.p);
                    assert_eq!(work[i], expected, "len {} index {}", len, i);
                }
            }
        }
    }

    /// The vector drivers must agree with the scalar model lane for lane.
    /// Skipped on machines without an IFMA path.
    #[test]
    fn test_vector_drivers_match_model() {
        let Some(isa) = crate::mul::ifma_ntt::supported() else {
            return;
        };
        let mut tw = [0u64; 256];
        let mut tw2 = [0u64; 256];
        let mut state = 0xfeed_face_dead_10ccu64;
        for prime in PRIMES {
            for log_len in 1..=8u32 {
                let len = 1usize << log_len;
                let data = random_canonical(len, prime.p, &mut state);
                let other = random_canonical(len, prime.p, &mut state);

                let mut vec_data = data.clone();
                let mut model_data = data.clone();
                forward(&mut vec_data, log_len, prime, isa, &mut tw);
                forward_dif_model(&mut model_data, log_len, prime, &mut tw2);
                assert_eq!(vec_data, model_data);

                let vec_other = other.clone();
                pointwise_mul(&mut vec_data, &vec_other, prime, isa);
                pointwise_mul_model(&mut model_data, &other, prime);
                assert_eq!(vec_data, model_data);

                inverse_dit(&mut vec_data, log_len, prime, isa, &mut tw);
                inverse_dit_model(&mut model_data, log_len, prime, &mut tw2);
                assert_eq!(vec_data, model_data);

                // The pipeline's scaling constant: R^2 * len^-1.
                let linv = (len as u64).invm(&prime.p).expect("invertible");
                let c = R.mulm(&R, &prime.p).mulm(&linv, &prime.p);
                scale(&mut vec_data, len, c, prime, isa);
                for x in model_data.iter_mut() {
                    *x = mont_scalar(prime.p, prime.pinv, *x, c);
                }
                assert_eq!(vec_data, model_data);
            }
        }
    }
}
