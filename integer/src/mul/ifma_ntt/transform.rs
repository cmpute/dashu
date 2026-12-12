//! Radix-2/radix-3 transform drivers for the IFMA lanes, over pure `2^k`
//! and mixed `3 * 2^k` lengths.
//!
//! Forward: Gentleman-Sande DIF (natural order in, bit-reversed out);
//! inverse: Cooley-Tukey DIT (bit-reversed in, natural order out). The two
//! bit-reversal permutations cancel around the pointwise stage, so no
//! explicit permutation ever runs — the same scheme as the FMA-NTT and the
//! integer NTT backends.
//!
//! Mixed `3 * 2^k` lengths (same length family the FMA-NTT supports) run
//! one radix-3 stage on the three contiguous `2^k`-point blocks first
//! (forward) or last (inverse), with the three sub-transforms reusing the
//! radix-2 machinery unchanged: the sub-transform root is the cube of the
//! full-length root, whose per-stage factors are the standard seeds with
//! the exponent tripled (`omega^(3 * 2^32 / m)`). The radix-3 butterflies
//! and their fractional twiddle regions (`w^n`, `w^2n` for `n < 2^k`,
//! `w` the full-length root) go through the same Montgomery-form kernels;
//! no normalization is folded into them (the pipeline scales once at the
//! end, unlike the FMA tables which carry `1/len` in the fractions).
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

/// The exponent of a mixed sub-transform's stage seed: the full-length
/// root's cube is the `2^k`-point root, whose block-`m` stage factor
/// carries the exponent `3 * 2^32 / m`.
#[inline]
fn sub_stage_seed_exponent(m: usize) -> u64 {
    debug_assert!(m <= 1usize << 31 && m.is_power_of_two());
    3 * (1u64 << 32) / m as u64
}

/// The forward sub-transform stage seed in Montgomery form.
fn forward_sub_stage_seed_mont(prime: Prime, m: usize) -> u64 {
    prime
        .omega
        .powm(sub_stage_seed_exponent(m), &prime.p)
        .mulm(&R, &prime.p)
}

/// The inverse sub-transform stage seed in Montgomery form.
fn inverse_sub_stage_seed_mont(prime: Prime, m: usize) -> u64 {
    prime
        .omega_inv
        .powm(sub_stage_seed_exponent(m), &prime.p)
        .mulm(&R, &prime.p)
}

/// Montgomery-form seeds of a mixed `len = 3 * 2^k` forward transform:
/// the full-length root `w = omega^(2^(32-k)) * omega3` and its square
/// (the two fractional regions), plus `w^s` and `w^2s` in Montgomery
/// form — the radix-3 butterfly weights (the stage's order-3 root is
/// `w^s = omega3^(2^k mod 3)`, which alternates between `omega3` and
/// `omega3^2` with the parity of `k`). Cold path.
fn forward_mixed_seeds_mont(prime: Prime, s: usize) -> (u64, u64, u64, u64) {
    let k = s.trailing_zeros();
    let lenroot = prime.omega.powm(1u64 << (32 - k), &prime.p);
    let ws_plain = prime.omega3.powm(s as u64, &prime.p);
    let ws2_plain = ws_plain.mulm(&ws_plain, &prime.p);
    let wsm = ws_plain.mulm(&R, &prime.p);
    let ws2m = ws2_plain.mulm(&R, &prime.p);
    let w_plain = lenroot.mulm(&prime.omega3, &prime.p);
    let w2_plain = w_plain.mulm(&w_plain, &prime.p);
    (w_plain.mulm(&R, &prime.p), w2_plain.mulm(&R, &prime.p), wsm, ws2m)
}

/// Montgomery-form seeds of a mixed inverse transform: the inverse
/// full-length root `w^-1 = omega_inv^(2^(32-k)) * omega3^-1` and its
/// square. `omega3^-1 = omega3^2` pairs with the forward root by the
/// parity of `k` (see the DIT combine). Cold path.
fn inverse_mixed_seeds_mont(prime: Prime, s: usize) -> (u64, u64) {
    let k = s.trailing_zeros();
    let lenroot = prime.omega_inv.powm(1u64 << (32 - k), &prime.p);
    let w3inv_plain = prime.omega3.mulm(&prime.omega3, &prime.p);
    let wi_plain = lenroot.mulm(&w3inv_plain, &prime.p);
    let wi2_plain = wi_plain.mulm(&wi_plain, &prime.p);
    (wi_plain.mulm(&R, &prime.p), wi2_plain.mulm(&R, &prime.p))
}

/// The Montgomery-form order-3 root and its square (the radix-3 weights).
#[inline]
fn omega3_weights_mont(prime: Prime) -> (u64, u64) {
    let w3m = prime.omega3.mulm(&R, &prime.p);
    let w3sq_plain = prime.omega3.mulm(&prime.omega3, &prime.p);
    let w3sqm = w3sq_plain.mulm(&R, &prime.p);
    (w3m, w3sqm)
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
                len: usize,
                prime: Prime,
                tw: &mut [u64],
            ) {
                if len % 3 == 0 {
                    let s = len / 3;
                    debug_assert!(tw.len() >= 2 * s + s / 2);
                    let (w_m, w2_m, w3_m, w3sq_m) = super::forward_mixed_seeds_mont(prime, s);
                    build_stage_table(&mut tw[..s], s, w_m, prime);
                    build_stage_table(&mut tw[s..2 * s], s, w2_m, prime);
                    // SAFETY: `isa` comes from the build-time selection.
                    let regs = StageRegs::splat(prime);
                    r3_dif_stage(a, s, &tw[..s], &tw[s..2 * s], w3_m, w3sq_m, &regs, prime);
                    r3_dif_stage(b, s, &tw[..s], &tw[s..2 * s], w3_m, w3sq_m, &regs, prime);
                    let mut m = s;
                    while m >= 2 {
                        let h = m >> 1;
                        let seed_m = super::forward_sub_stage_seed_mont(prime, m);
                        build_stage_table(&mut tw[2 * s..2 * s + h], h, seed_m, prime);
                        for r in 0..3 {
                            let lo = r * s;
                            if m >= 2 * l::W {
                                // SAFETY: as above.
                                sweep_dif(
                                    &mut a[lo..lo + s],
                                    s,
                                    m,
                                    h,
                                    &tw[2 * s..2 * s + h],
                                    &regs,
                                );
                                sweep_dif(
                                    &mut b[lo..lo + s],
                                    s,
                                    m,
                                    h,
                                    &tw[2 * s..2 * s + h],
                                    &regs,
                                );
                            } else {
                                // SAFETY: as above.
                                sweep_dif_scalar(
                                    &mut a[lo..lo + s],
                                    s,
                                    m,
                                    h,
                                    &tw[2 * s..2 * s + h],
                                    prime,
                                );
                                sweep_dif_scalar(
                                    &mut b[lo..lo + s],
                                    s,
                                    m,
                                    h,
                                    &tw[2 * s..2 * s + h],
                                    prime,
                                );
                            }
                        }
                        m >>= 1;
                    }
                    return;
                }
                debug_assert!(tw.len() >= len / 2);
                // SAFETY: `isa` comes from the build-time selection.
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
                len: usize,
                prime: Prime,
                tw: &mut [u64],
            ) {
                if len % 3 == 0 {
                    let s = len / 3;
                    debug_assert!(tw.len() >= 2 * s + s / 2);
                    let (w_m, w2_m, w3_m, w3sq_m) = super::forward_mixed_seeds_mont(prime, s);
                    build_stage_table(&mut tw[..s], s, w_m, prime);
                    build_stage_table(&mut tw[s..2 * s], s, w2_m, prime);
                    // SAFETY: `isa` comes from the build-time selection.
                    let regs = StageRegs::splat(prime);
                    r3_dif_stage(data, s, &tw[..s], &tw[s..2 * s], w3_m, w3sq_m, &regs, prime);
                    let mut m = s;
                    while m >= 2 {
                        let h = m >> 1;
                        let seed_m = super::forward_sub_stage_seed_mont(prime, m);
                        build_stage_table(&mut tw[2 * s..2 * s + h], h, seed_m, prime);
                        for r in 0..3 {
                            let lo = r * s;
                            if m >= 2 * l::W {
                                // SAFETY: as above.
                                sweep_dif(
                                    &mut data[lo..lo + s],
                                    s,
                                    m,
                                    h,
                                    &tw[2 * s..2 * s + h],
                                    &regs,
                                );
                            } else {
                                // SAFETY: as above.
                                sweep_dif_scalar(
                                    &mut data[lo..lo + s],
                                    s,
                                    m,
                                    h,
                                    &tw[2 * s..2 * s + h],
                                    prime,
                                );
                            }
                        }
                        m >>= 1;
                    }
                    return;
                }
                debug_assert!(tw.len() >= len / 2);
                // SAFETY: `isa` comes from the build-time selection.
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

            /// One radix-3 DIF stage over the three contiguous `s`-point
            /// blocks: per triad, the three-point transform with the
            /// order-3 weights, then the fractional twiddles `w^n1` /
            /// `w^2n1` (`frac1`/`frac2`, the full-length root's powers).
            ///
            /// SAFETY: the CPU must support this module's instruction set.
            #[target_feature(enable = $tf)]
            #[allow(clippy::too_many_arguments)] // one hot inlined kernel
            unsafe fn r3_dif_stage(
                data: &mut [u64],
                s: usize,
                frac1: &[u64],
                frac2: &[u64],
                w3m: u64,
                w3sqm: u64,
                regs: &StageRegs,
                prime: Prime,
            ) {
                if s < l::W {
                    for n1 in 0..s {
                        let x0 = data[n1];
                        let x1 = data[s + n1];
                        let x2 = data[2 * s + n1];
                        let v0 = field::addmod_scalar(
                            prime.p,
                            field::addmod_scalar(prime.p, x0, x1),
                            x2,
                        );
                        let v1 = field::addmod_scalar(
                            prime.p,
                            field::addmod_scalar(
                                prime.p,
                                x0,
                                field::mont_scalar(prime.p, prime.pinv, x1, w3m),
                            ),
                            field::mont_scalar(prime.p, prime.pinv, x2, w3sqm),
                        );
                        let v2 = field::addmod_scalar(
                            prime.p,
                            field::addmod_scalar(
                                prime.p,
                                x0,
                                field::mont_scalar(prime.p, prime.pinv, x2, w3m),
                            ),
                            field::mont_scalar(prime.p, prime.pinv, x1, w3sqm),
                        );
                        data[n1] = v0;
                        data[s + n1] = field::mont_scalar(prime.p, prime.pinv, v1, frac1[n1]);
                        data[2 * s + n1] = field::mont_scalar(prime.p, prime.pinv, v2, frac2[n1]);
                    }
                    return;
                }
                let w3v = l::splat(w3m as i64);
                let w3sqv = l::splat(w3sqm as i64);
                let mut n1 = 0;
                while n1 + l::W <= s {
                    // SAFETY: `n1 + W <= s`, and the `s + n1` / `2s + n1`
                    // windows stay inside `data`.
                    let x0 = l::load(data, n1);
                    let x1 = l::load(data, s + n1);
                    let x2 = l::load(data, 2 * s + n1);
                    let v0 = l::addmod(l::addmod(x0, x1, regs.p, regs.pm1), x2, regs.p, regs.pm1);
                    let v1 = l::addmod(
                        l::addmod(x0, l::mont(x1, w3v, regs.p, regs.pinv), regs.p, regs.pm1),
                        l::mont(x2, w3sqv, regs.p, regs.pinv),
                        regs.p,
                        regs.pm1,
                    );
                    let v2 = l::addmod(
                        l::addmod(x0, l::mont(x2, w3v, regs.p, regs.pinv), regs.p, regs.pm1),
                        l::mont(x1, w3sqv, regs.p, regs.pinv),
                        regs.p,
                        regs.pm1,
                    );
                    let o1 = l::mont(v1, l::load(frac1, n1), regs.p, regs.pinv);
                    let o2 = l::mont(v2, l::load(frac2, n1), regs.p, regs.pinv);
                    l::store(data, n1, v0);
                    l::store(data, s + n1, o1);
                    l::store(data, 2 * s + n1, o2);
                    n1 += l::W;
                }
                for i in n1..s {
                    let x0 = data[i];
                    let x1 = data[s + i];
                    let x2 = data[2 * s + i];
                    let v0 =
                        field::addmod_scalar(prime.p, field::addmod_scalar(prime.p, x0, x1), x2);
                    let v1 = field::addmod_scalar(
                        prime.p,
                        field::addmod_scalar(
                            prime.p,
                            x0,
                            field::mont_scalar(prime.p, prime.pinv, x1, w3m),
                        ),
                        field::mont_scalar(prime.p, prime.pinv, x2, w3sqm),
                    );
                    let v2 = field::addmod_scalar(
                        prime.p,
                        field::addmod_scalar(
                            prime.p,
                            x0,
                            field::mont_scalar(prime.p, prime.pinv, x2, w3m),
                        ),
                        field::mont_scalar(prime.p, prime.pinv, x1, w3sqm),
                    );
                    data[i] = v0;
                    data[s + i] = field::mont_scalar(prime.p, prime.pinv, v1, frac1[i]);
                    data[2 * s + i] = field::mont_scalar(prime.p, prime.pinv, v2, frac2[i]);
                }
            }

            /// One radix-3 DIT combine over the three contiguous
            /// (unscaled) `s`-point sub-spectra: untwiddle by the inverse
            /// fractional regions, then sum with the order-3 weights. The
            /// parity of `k` decides which of `omega3`/`omega3^2` pairs
            /// with which block (`w^s = omega3^(2^k mod 3)`).
            ///
            /// SAFETY: the CPU must support this module's instruction set.
            #[target_feature(enable = $tf)]
            #[allow(clippy::too_many_arguments)] // one hot inlined kernel
            unsafe fn r3_dit_combine(
                data: &mut [u64],
                s: usize,
                frac1: &[u64],
                frac2: &[u64],
                w3m: u64,
                w3sqm: u64,
                regs: &StageRegs,
                prime: Prime,
            ) {
                if s < l::W {
                    for n1 in 0..s {
                        // u0 carries no fractional twiddle (w^0 = 1)
                        let u0 = data[n1];
                        let u1 = field::mont_scalar(prime.p, prime.pinv, data[s + n1], frac1[n1]);
                        let u2 =
                            field::mont_scalar(prime.p, prime.pinv, data[2 * s + n1], frac2[n1]);
                        data[n1] = field::addmod_scalar(
                            prime.p,
                            field::addmod_scalar(prime.p, u0, u1),
                            u2,
                        );
                        data[s + n1] = field::addmod_scalar(
                            prime.p,
                            field::addmod_scalar(
                                prime.p,
                                u0,
                                field::mont_scalar(prime.p, prime.pinv, u1, w3m),
                            ),
                            field::mont_scalar(prime.p, prime.pinv, u2, w3sqm),
                        );
                        data[2 * s + n1] = field::addmod_scalar(
                            prime.p,
                            field::addmod_scalar(
                                prime.p,
                                u0,
                                field::mont_scalar(prime.p, prime.pinv, u1, w3sqm),
                            ),
                            field::mont_scalar(prime.p, prime.pinv, u2, w3m),
                        );
                    }
                    return;
                }
                let w3v = l::splat(w3m as i64);
                let w3sqv = l::splat(w3sqm as i64);
                let mut n1 = 0;
                while n1 + l::W <= s {
                    // SAFETY: as in `r3_dif_stage`.
                    let x0 = l::load(data, n1);
                    let x1 = l::load(data, s + n1);
                    let x2 = l::load(data, 2 * s + n1);
                    // u0 carries no fractional twiddle (w^0 = 1)
                    let u0 = x0;
                    let u1 = l::mont(x1, l::load(frac1, n1), regs.p, regs.pinv);
                    let u2 = l::mont(x2, l::load(frac2, n1), regs.p, regs.pinv);
                    let m11 = l::mont(u1, w3v, regs.p, regs.pinv);
                    let m12 = l::mont(u2, w3sqv, regs.p, regs.pinv);
                    let m21 = l::mont(u1, w3sqv, regs.p, regs.pinv);
                    let m22 = l::mont(u2, w3v, regs.p, regs.pinv);
                    l::store(
                        data,
                        n1,
                        l::addmod(l::addmod(u0, u1, regs.p, regs.pm1), u2, regs.p, regs.pm1),
                    );
                    l::store(
                        data,
                        s + n1,
                        l::addmod(l::addmod(u0, m11, regs.p, regs.pm1), m12, regs.p, regs.pm1),
                    );
                    l::store(
                        data,
                        2 * s + n1,
                        l::addmod(l::addmod(u0, m21, regs.p, regs.pm1), m22, regs.p, regs.pm1),
                    );
                    n1 += l::W;
                }
                for i in n1..s {
                    let u0 = field::mont_scalar(prime.p, prime.pinv, data[i], frac1[i]);
                    let u1 = field::mont_scalar(prime.p, prime.pinv, data[s + i], frac1[i]);
                    let u2 = field::mont_scalar(prime.p, prime.pinv, data[2 * s + i], frac2[i]);
                    data[i] =
                        field::addmod_scalar(prime.p, field::addmod_scalar(prime.p, u0, u1), u2);
                    data[s + i] = field::addmod_scalar(
                        prime.p,
                        field::addmod_scalar(
                            prime.p,
                            u0,
                            field::mont_scalar(prime.p, prime.pinv, u1, w3m),
                        ),
                        field::mont_scalar(prime.p, prime.pinv, u2, w3sqm),
                    );
                    data[2 * s + i] = field::addmod_scalar(
                        prime.p,
                        field::addmod_scalar(
                            prime.p,
                            u0,
                            field::mont_scalar(prime.p, prime.pinv, u1, w3sqm),
                        ),
                        field::mont_scalar(prime.p, prime.pinv, u2, w3m),
                    );
                }
            }

            /// Build the persistent stage-major twiddle tables for a
            /// transform of `len` points: `len - 1` entries per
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
                len: usize,
                prime: Prime,
            ) {
                if len % 3 == 0 {
                    let s = len / 3;
                    let (w_m, w2_m, _, _) = super::forward_mixed_seeds_mont(prime, s);
                    build_stage_table(&mut fwd[..s], s, w_m, prime);
                    build_stage_table(&mut fwd[s..2 * s], s, w2_m, prime);
                    let (wi_m, wi2_m) = super::inverse_mixed_seeds_mont(prime, s);
                    build_stage_table(&mut inv[..s], s, wi_m, prime);
                    build_stage_table(&mut inv[s..2 * s], s, wi2_m, prime);
                    let mut m = s;
                    while m >= 2 {
                        let h = m >> 1;
                        let off = 2 * s + (s - m);
                        debug_assert!(off + h <= fwd.len() && off + h <= inv.len());
                        let f_seed = super::forward_sub_stage_seed_mont(prime, m);
                        build_stage_table(&mut fwd[off..off + h], h, f_seed, prime);
                        let i_seed = super::inverse_sub_stage_seed_mont(prime, m);
                        build_stage_table(&mut inv[off..off + h], h, i_seed, prime);
                        m >>= 1;
                    }
                    return;
                }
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
            /// `fwd` must have been built for this `len` and prime.
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn forward_with_table(
                data: &mut [u64],
                len: usize,
                prime: Prime,
                fwd: &[u64],
            ) {
                if len % 3 == 0 {
                    let s = len / 3;
                    // SAFETY: `isa` comes from the build-time selection.
                    let regs = StageRegs::splat(prime);
                    let (w3_m, w3sq_m) = super::omega3_weights_mont(prime);
                    r3_dif_stage(data, s, &fwd[..s], &fwd[s..2 * s], w3_m, w3sq_m, &regs, prime);
                    let mut m = s;
                    while m >= 2 {
                        let h = m >> 1;
                        let off = 2 * s + (s - m);
                        for r in 0..3 {
                            let lo = r * s;
                            if m >= 2 * l::W {
                                // SAFETY: as above.
                                sweep_dif(
                                    &mut data[lo..lo + s],
                                    s,
                                    m,
                                    h,
                                    &fwd[off..off + h],
                                    &regs,
                                );
                            } else {
                                // SAFETY: as above.
                                sweep_dif_scalar(
                                    &mut data[lo..lo + s],
                                    s,
                                    m,
                                    h,
                                    &fwd[off..off + h],
                                    prime,
                                );
                            }
                        }
                        m >>= 1;
                    }
                    return;
                }
                // SAFETY: `isa` comes from the build-time selection.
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
                len: usize,
                prime: Prime,
                inv: &[u64],
            ) {
                if len % 3 == 0 {
                    let s = len / 3;
                    // SAFETY: `isa` comes from the build-time selection.
                    let regs = StageRegs::splat(prime);
                    let (w3_m, w3sq_m) = super::omega3_weights_mont(prime);
                    let k = s.trailing_zeros();
                    let (w3i_m, w3i2_m) = if k % 2 == 0 {
                        (w3sq_m, w3_m)
                    } else {
                        (w3_m, w3sq_m)
                    };
                    for r in 0..3 {
                        let mut m = 2;
                        while m <= s {
                            let h = m >> 1;
                            let off = 2 * s + (s - m);
                            if m >= 2 * l::W {
                                // SAFETY: as above.
                                sweep_dit(
                                    &mut data[r * s..(r + 1) * s],
                                    s,
                                    m,
                                    h,
                                    &inv[off..off + h],
                                    &regs,
                                );
                            } else {
                                // SAFETY: as above.
                                sweep_dit_scalar(
                                    &mut data[r * s..(r + 1) * s],
                                    s,
                                    m,
                                    h,
                                    &inv[off..off + h],
                                    prime,
                                );
                            }
                            m <<= 1;
                        }
                    }
                    r3_dit_combine(data, s, &inv[..s], &inv[s..2 * s], w3i_m, w3i2_m, &regs, prime);
                    return;
                }
                // SAFETY: `isa` comes from the build-time selection.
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
                len: usize,
                prime: Prime,
                tw: &mut [u64],
            ) {
                if len % 3 == 0 {
                    let s = len / 3;
                    debug_assert!(tw.len() >= 2 * s + s / 2);
                    let (wi_m, wi2_m) = super::inverse_mixed_seeds_mont(prime, s);
                    build_stage_table(&mut tw[..s], s, wi_m, prime);
                    build_stage_table(&mut tw[s..2 * s], s, wi2_m, prime);
                    // SAFETY: `isa` comes from the build-time selection.
                    let regs = StageRegs::splat(prime);
                    let (w3_m, w3sq_m) = super::omega3_weights_mont(prime);
                    let k = s.trailing_zeros();
                    let (w3i_m, w3i2_m) = if k % 2 == 0 {
                        (w3sq_m, w3_m)
                    } else {
                        (w3_m, w3sq_m)
                    };
                    let mut m = 2;
                    while m <= s {
                        let h = m >> 1;
                        let seed_m = super::inverse_sub_stage_seed_mont(prime, m);
                        build_stage_table(&mut tw[2 * s..2 * s + h], h, seed_m, prime);
                        for r in 0..3 {
                            let lo = r * s;
                            if m >= 2 * l::W {
                                // SAFETY: as above.
                                sweep_dit(
                                    &mut data[lo..lo + s],
                                    s,
                                    m,
                                    h,
                                    &tw[2 * s..2 * s + h],
                                    &regs,
                                );
                            } else {
                                // SAFETY: as above.
                                sweep_dit_scalar(
                                    &mut data[lo..lo + s],
                                    s,
                                    m,
                                    h,
                                    &tw[2 * s..2 * s + h],
                                    prime,
                                );
                            }
                        }
                        m <<= 1;
                    }
                    r3_dit_combine(data, s, &tw[..s], &tw[s..2 * s], w3i_m, w3i2_m, &regs, prime);
                    return;
                }
                debug_assert!(tw.len() >= len / 2);
                // SAFETY: `isa` comes from the build-time selection.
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
    len: usize,
    prime: Prime,
    isa: Isa,
    tw: &mut [u64],
) {
    match isa {
        Isa::Vex256 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            vex256::forward_pair(a, b, len, prime, tw)
        },
        Isa::Evex512 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            evex512::forward_pair(a, b, len, prime, tw)
        },
    }
}

/// Forward transform of one operand (the squaring twin of
/// [`forward_pair`]).
pub(crate) fn forward(data: &mut [u64], len: usize, prime: Prime, isa: Isa, tw: &mut [u64]) {
    match isa {
        Isa::Vex256 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            vex256::forward(data, len, prime, tw)
        },
        Isa::Evex512 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            evex512::forward(data, len, prime, tw)
        },
    }
}

/// Inverse transform dispatch: bit-reversed in, natural order out
/// (unnormalized, carrying the factors `len` and `R^-1`).
pub(crate) fn inverse_dit(data: &mut [u64], len: usize, prime: Prime, isa: Isa, tw: &mut [u64]) {
    match isa {
        Isa::Vex256 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            vex256::inverse_dit(data, len, prime, tw)
        },
        Isa::Evex512 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            evex512::inverse_dit(data, len, prime, tw)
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
    len: usize,
    prime: Prime,
    isa: Isa,
) {
    match isa {
        Isa::Vex256 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            vex256::build_stage_tables(fwd, inv, len, prime)
        },
        Isa::Evex512 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            evex512::build_stage_tables(fwd, inv, len, prime)
        },
    }
}

/// Forward transform from persistent stage-major tables.
pub(crate) fn forward_with_table(
    data: &mut [u64],
    len: usize,
    prime: Prime,
    isa: Isa,
    fwd: &[u64],
) {
    match isa {
        Isa::Vex256 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            vex256::forward_with_table(data, len, prime, fwd)
        },
        Isa::Evex512 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            evex512::forward_with_table(data, len, prime, fwd)
        },
    }
}

/// Inverse transform from persistent stage-major tables.
pub(crate) fn inverse_with_table(
    data: &mut [u64],
    len: usize,
    prime: Prime,
    isa: Isa,
    inv: &[u64],
) {
    match isa {
        Isa::Vex256 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            vex256::inverse_with_table(data, len, prime, inv)
        },
        Isa::Evex512 => unsafe {
            // SAFETY: `isa` came from the runtime detection.
            evex512::inverse_with_table(data, len, prime, inv)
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

/// Scalar model of the forward transform (all lengths, mixed included).
#[cfg(test)]
pub(crate) fn forward_dif_model(data: &mut [u64], len: usize, prime: Prime, tw: &mut [u64]) {
    if len % 3 == 0 {
        let s = len / 3;
        let (w_m, w2_m, w3_m, w3sq_m) = forward_mixed_seeds_mont(prime, s);
        // fractional regions via the plain scalar chain
        let mut acc = R % prime.p;
        for slot in tw[..s].iter_mut() {
            *slot = acc;
            acc = mont_scalar(prime.p, prime.pinv, acc, w_m);
        }
        let mut acc = R % prime.p;
        for slot in tw[s..2 * s].iter_mut() {
            *slot = acc;
            acc = mont_scalar(prime.p, prime.pinv, acc, w2_m);
        }
        for n1 in 0..s {
            let x0 = data[n1];
            let x1 = data[s + n1];
            let x2 = data[2 * s + n1];
            let v0 = addmod_scalar(prime.p, addmod_scalar(prime.p, x0, x1), x2);
            let v1 = addmod_scalar(
                prime.p,
                addmod_scalar(prime.p, x0, mont_scalar(prime.p, prime.pinv, x1, w3_m)),
                mont_scalar(prime.p, prime.pinv, x2, w3sq_m),
            );
            let v2 = addmod_scalar(
                prime.p,
                addmod_scalar(prime.p, x0, mont_scalar(prime.p, prime.pinv, x2, w3_m)),
                mont_scalar(prime.p, prime.pinv, x1, w3sq_m),
            );
            data[n1] = v0;
            data[s + n1] = mont_scalar(prime.p, prime.pinv, v1, tw[n1]);
            data[2 * s + n1] = mont_scalar(prime.p, prime.pinv, v2, tw[s + n1]);
        }
        let mut m = s;
        while m >= 2 {
            let h = m >> 1;
            let seed_m = forward_sub_stage_seed_mont(prime, m);
            let mut w = R % prime.p;
            for slot in tw[2 * s..2 * s + h].iter_mut() {
                *slot = w;
                w = mont_scalar(prime.p, prime.pinv, w, seed_m);
            }
            for r in 0..3 {
                let lo = r * s;
                let mut base = lo;
                while base < lo + s {
                    for j in 0..h {
                        let u = data[base + j];
                        let v = data[base + h + j];
                        data[base + j] = addmod_scalar(prime.p, u, v);
                        data[base + h + j] = mont_scalar(
                            prime.p,
                            prime.pinv,
                            submod_scalar(prime.p, u, v),
                            tw[2 * s + j],
                        );
                    }
                    base += m;
                }
            }
            m >>= 1;
        }
        return;
    }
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

/// Scalar model of the inverse transform (all lengths, mixed included).
#[cfg(test)]
pub(crate) fn inverse_dit_model(data: &mut [u64], len: usize, prime: Prime, tw: &mut [u64]) {
    if len % 3 == 0 {
        let s = len / 3;
        let (wi_m, wi2_m) = inverse_mixed_seeds_mont(prime, s);
        let mut acc = R % prime.p;
        for slot in tw[..s].iter_mut() {
            *slot = acc;
            acc = mont_scalar(prime.p, prime.pinv, acc, wi_m);
        }
        let mut acc = R % prime.p;
        for slot in tw[s..2 * s].iter_mut() {
            *slot = acc;
            acc = mont_scalar(prime.p, prime.pinv, acc, wi2_m);
        }
        let k = s.trailing_zeros();
        let w3_m = prime.omega3.mulm(&R, &prime.p);
        let w3sq_plain = prime.omega3.mulm(&prime.omega3, &prime.p);
        let w3sq_m = w3sq_plain.mulm(&R, &prime.p);
        let (w3i_m, w3i2_m) = if k % 2 == 0 {
            (w3sq_m, w3_m)
        } else {
            (w3_m, w3sq_m)
        };
        let mut m = 2;
        while m <= s {
            let h = m >> 1;
            let seed_m = inverse_sub_stage_seed_mont(prime, m);
            let mut w = R % prime.p;
            for slot in tw[2 * s..2 * s + h].iter_mut() {
                *slot = w;
                w = mont_scalar(prime.p, prime.pinv, w, seed_m);
            }
            for r in 0..3 {
                let lo = r * s;
                let mut base = lo;
                while base < lo + s {
                    for j in 0..h {
                        let u = data[base + j];
                        let v = data[base + h + j];
                        let vs = mont_scalar(prime.p, prime.pinv, v, tw[2 * s + j]);
                        data[base + j] = addmod_scalar(prime.p, u, vs);
                        data[base + h + j] = submod_scalar(prime.p, u, vs);
                    }
                    base += m;
                }
            }
            m <<= 1;
        }
        for n1 in 0..s {
            let u0 = data[n1];
            let u1 = mont_scalar(prime.p, prime.pinv, data[s + n1], tw[n1]);
            let u2 = mont_scalar(prime.p, prime.pinv, data[2 * s + n1], tw[s + n1]);
            data[n1] = addmod_scalar(prime.p, addmod_scalar(prime.p, u0, u1), u2);
            data[s + n1] = addmod_scalar(
                prime.p,
                addmod_scalar(prime.p, u0, mont_scalar(prime.p, prime.pinv, u1, w3i_m)),
                mont_scalar(prime.p, prime.pinv, u2, w3i2_m),
            );
            data[2 * s + n1] = addmod_scalar(
                prime.p,
                addmod_scalar(prime.p, u0, mont_scalar(prime.p, prime.pinv, u1, w3i2_m)),
                mont_scalar(prime.p, prime.pinv, u2, w3i_m),
            );
        }
        return;
    }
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
                forward_dif_model(&mut work, len, prime, &mut tw);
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
                forward_dif_model(&mut work, len, prime, &mut tw);
                inverse_dit_model(&mut work, len, prime, &mut tw);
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

    /// Mixed `3 * 2^k` lengths: model forward+inverse round trips to
    /// `len * d` (the unnormalized-inverse contract).
    #[test]
    fn test_mixed_model_roundtrip() {
        let mut tw = [0u64; 1024];
        let mut state = 0x0123_4567_89ab_cdefu64;
        for prime in PRIMES {
            for &len in &[6usize, 12, 24, 48, 96, 192] {
                let data = random_canonical(len, prime.p, &mut state);
                let mut work = data.clone();
                forward_dif_model(&mut work, len, prime, &mut tw);
                inverse_dit_model(&mut work, len, prime, &mut tw);
                for (i, &d) in data.iter().enumerate() {
                    let expected = (len as u64).mulm(&d, &prime.p);
                    assert_eq!(work[i], expected, "mixed len {len} index {i}");
                }
            }
        }
    }

    /// Mixed lengths through the vector drivers: round trip + the full
    /// pointwise pipeline must land on the schoolbook convolution.
    #[test]
    fn test_mixed_vector_roundtrip_and_convolution() {
        let Some(isa) = crate::mul::ifma_ntt::supported() else {
            return;
        };
        let mut tw = [0u64; 1024];
        let mut state = 0xfeed_face_dead_10ccu64;
        for prime in PRIMES {
            for &len in &[6usize, 12, 24, 48, 96, 192] {
                let data = random_canonical(len, prime.p, &mut state);
                let other = random_canonical(len, prime.p, &mut state);
                let mut va = data.clone();
                let mut vb = other.clone();
                forward(&mut va, len, prime, isa, &mut tw);
                forward(&mut vb, len, prime, isa, &mut tw);
                // round trip via a fresh copy of b (vb stays a spectrum)
                let mut rt = other.clone();
                forward(&mut rt, len, prime, isa, &mut tw);
                inverse_dit(&mut rt, len, prime, isa, &mut tw);
                for (i, &d) in other.iter().enumerate() {
                    let expected = (len as u64).mulm(&d, &prime.p);
                    assert_eq!(rt[i], expected, "vector mixed len {len} index {i}");
                }
                // convolution: pointwise then inverse, scale by len^-1 * R^-1...
                let linv = (len as u64).invm(&prime.p).expect("invertible");
                let c_model = R.mulm(&R, &prime.p).mulm(&linv, &prime.p);
                let mut model_a = data.clone();
                forward_dif_model(&mut model_a, len, prime, &mut tw);
                let mut model_b = other.clone();
                forward_dif_model(&mut model_b, len, prime, &mut tw);
                pointwise_mul_model(&mut model_a, &model_b, prime);
                inverse_dit_model(&mut model_a, len, prime, &mut tw);
                for x in model_a.iter_mut() {
                    *x = mont_scalar(prime.p, prime.pinv, *x, c_model);
                }
                pointwise_mul(&mut va, &vb, prime, isa);
                inverse_dit(&mut va, len, prime, isa, &mut tw);
                let linv = (len as u64).invm(&prime.p).expect("invertible");
                let c = R.mulm(&R, &prime.p).mulm(&linv, &prime.p);
                scale(&mut va, len, c, prime, isa);
                let mut expected = alloc::vec![0u64; len];
                for i in 0..len {
                    for j in 0..len {
                        let term = ((data[i] as u128) * (other[j] as u128)) % prime.p as u128;
                        expected[(i + j) % len] =
                            addmod_scalar(prime.p, expected[(i + j) % len], term as u64);
                    }
                }
                assert_eq!(va[..len], expected[..], "convolution len {len}");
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
        let mut tw = [0u64; 512];
        let mut tw2 = [0u64; 512];
        let mut state = 0xfeed_face_dead_10ccu64;
        // every length family: powers of two and the mixed 3 * 2^k
        for prime in PRIMES {
            for &len in &[2, 4, 8, 16, 32, 64, 128, 256, 6, 12, 24, 48, 96, 192] {
                let data = random_canonical(len, prime.p, &mut state);
                let other = random_canonical(len, prime.p, &mut state);

                let mut vec_data = data.clone();
                let mut model_data = data.clone();
                forward(&mut vec_data, len, prime, isa, &mut tw);
                forward_dif_model(&mut model_data, len, prime, &mut tw2);
                assert_eq!(vec_data, model_data);

                let vec_other = other.clone();
                pointwise_mul(&mut vec_data, &vec_other, prime, isa);
                pointwise_mul_model(&mut model_data, &other, prime);
                assert_eq!(vec_data, model_data);

                inverse_dit(&mut vec_data, len, prime, isa, &mut tw);
                inverse_dit_model(&mut model_data, len, prime, &mut tw2);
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
