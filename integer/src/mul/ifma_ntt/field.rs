//! Montgomery arithmetic on IFMA lanes over the two Proth primes near
//! `2^50`.
//!
//! Every lane value in this module (inputs, outputs, roots, twiddles)
//! stays in the canonical range `[0, p)`, so the 52-bit operand truncation
//! of the IFMA instructions is exact (`p < 2^50 < 2^52`). Both `VPMADD52`
//! variants take the low 52 bits of their two multiplicands, form the
//! 104-bit product `T = x * y`, and add either `T & (2^52-1)` (the `lo`
//! kernels) or `T >> 52` (the `hi` kernels) to a full-width accumulator,
//! all modulo `2^64`. There is no carry connection between the two halves.
//!
//! The transform pipeline keeps the coefficient spectra in the plain
//! domain and does all its modular work with these kernels: butterflies
//! chain `addmod`/`submod`/`mont`, with the twiddle factors held in the
//! Montgomery domain (`w * R mod p`) so they act on plain values through
//! the same `mont` (`mont(x, w * R) = x * w`). The frequency-domain
//! pointwise products each carry one factor `1/R`, which the pipeline
//! cancels with a single final scaling pass `mont(x, R^2 * len^-1)` (see
//! [`super::transform`]). Lazy reduction is forbidden by the operand
//! contract: each kernel takes canonical inputs and returns a canonical
//! result, so butterflies chain without intermediate renormalization
//! beyond their own conditional correction.
//!
//! The primes, the order-`2^32` roots and the Garner constant are the same
//! values the FMA-NTT engine uses ([`crate::mul::fma_ntt::field`]); they
//! are duplicated here on purpose so the two backends stay independently
//! feature-gated. The Montgomery inverses are specific to this module.

// The `ifma-ntt` feature (and thus this whole module) requires Rust 1.89 for
// the stable IFMA intrinsics, so newer-API uses are fine here despite the
// crate's 1.68 MSRV covering the default build.
#![allow(clippy::incompatible_msrv)]

/// Montgomery ring base `R = 2^52`.
pub(crate) const R: u64 = 1 << 52;
/// `R - 1`.
pub(crate) const MASK: u64 = R - 1;

/// The prime `p0 = 262131 * 2^32 + 1` (below `2^50`).
pub(crate) const P0: u64 = 1_125_844_072_267_777;
/// The prime `p1 = 262125 * 2^32 + 1` (below `2^50`).
pub(crate) const P1: u64 = 1_125_818_302_464_001;

/// A root of unity of order `2^32` modulo [`P0`].
pub(crate) const OMEGA0: u64 = 786_008_014_450_235;
/// A root of unity of order `2^32` modulo [`P1`].
pub(crate) const OMEGA1: u64 = 147_641_925_747_491;

/// A root of unity of order 3 modulo [`P0`] (the mixed-radix `3 * 2^k`
/// transform lengths need the factor-3 root beside the order-`2^32` one).
pub(crate) const OMEGA3_0: u64 = 704_078_952_852_554;
/// The inverse of [`OMEGA0`] modulo [`P0`].
pub(crate) const OMEGA_INV0: u64 = 269_241_624_782_017;
/// The inverse of [`OMEGA1`] modulo [`P1`].
/// A root of unity of order 3 modulo [`P1`].
pub(crate) const OMEGA3_1: u64 = 708_130_568_342_567;
pub(crate) const OMEGA_INV1: u64 = 1_058_844_205_417_056;

/// `inv(p0 mod p1) mod p1`, for the two-prime Garner reconstruction.
pub(crate) const INV_P0_MOD_P1: u64 = 562_909_151_188_313;

/// `p0^-1 mod R`, the Montgomery inverse at ring base `R = 2^52`
/// (verified against `P0` in the tests).
pub(crate) const MONT_PINV0: u64 = 3_377_755_555_102_721;
/// `p1^-1 mod R` (verified against `P1` in the tests).
pub(crate) const MONT_PINV1: u64 = 3_377_781_324_906_497;

/// Per-prime constants of one NTT pass.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Prime {
    pub(crate) p: u64,
    /// `p^-1 mod R` for the Montgomery multiplications.
    pub(crate) pinv: u64,
    /// A root of unity of order `2^32`.
    pub(crate) omega: u64,
    /// The inverse of [`Prime::omega`].
    pub(crate) omega_inv: u64,
    /// A root of unity of order 3 (for the mixed `3 * 2^k` lengths).
    pub(crate) omega3: u64,
}

/// The two primes of the two-prime capacity (`P0 * P1 ~ 2^100`), low
/// coefficients first in the Garner reconstruction.
pub(crate) const PRIMES: [Prime; 2] = [
    Prime {
        p: P0,
        pinv: MONT_PINV0,
        omega: OMEGA0,
        omega_inv: OMEGA_INV0,
        omega3: OMEGA3_0,
    },
    Prime {
        p: P1,
        pinv: MONT_PINV1,
        omega: OMEGA1,
        omega_inv: OMEGA_INV1,
        omega3: OMEGA3_1,
    },
];

/// Canonical sum of two canonical residues (scalar lane).
#[inline]
pub(crate) fn addmod_scalar(p: u64, u: u64, v: u64) -> u64 {
    debug_assert!(u < p && v < p);
    let s = u + v;
    if s >= p {
        s - p
    } else {
        s
    }
}

/// Canonical difference of two canonical residues (scalar lane).
#[inline]
pub(crate) fn submod_scalar(p: u64, u: u64, v: u64) -> u64 {
    debug_assert!(u < p && v < p);
    let d = u.wrapping_sub(v);
    if u < v {
        // d wraps to 2^64 - (v - u); adding p back through the wrap gives
        // the true value u - v + p < 2p.
        d.wrapping_add(p)
    } else {
        d
    }
}

/// Montgomery multiplication `x * y / R mod p` (scalar lane; exact twin of
/// the lane kernels).
#[inline]
pub(crate) fn mont_scalar(p: u64, pinv: u64, x: u64, y: u64) -> u64 {
    debug_assert!(x < p && y < p);
    let t = x as u128 * y as u128;
    let lo = t as u64 & MASK;
    let hi = (t >> 52) as u64;
    let m = (lo as u128 * pinv as u128) as u64 & MASK;
    let mp_hi = ((m as u128 * p as u128) >> 52) as u64;
    // u wraps to the signed value hi - HI(m*p) in (-p, p); one conditional
    // addition canonicalizes.
    let s = hi.wrapping_sub(mp_hi) as i64;
    let r = if s < 0 { s + p as i64 } else { s };
    debug_assert!((0..p as i64).contains(&r));
    r as u64
}

/// One complete set of lane kernels per compiled IFMA path. The macro body
/// is written once against `$lo`/`$hi` and the plain 64-bit integer
/// intrinsics; each compiled path instantiates it with its own `lo`/`hi`
/// intrinsics, register type and target-feature string.
macro_rules! lanes256 {
    ($name:ident, $tf:literal, $w:literal, $lo:ident, $hi:ident, $doc:literal) => {
        #[doc = $doc]
        pub(crate) mod $name {
            pub(crate) use core::arch::x86_64::*;

            /// The vector register type.
            pub(crate) type Reg = __m256i;
            /// 64-bit lanes per register.
            pub(crate) const W: usize = $w;

            /// Broadcast a scalar into all lanes.
            #[inline]
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn splat(v: i64) -> Reg {
                _mm256_set1_epi64x(v)
            }

            /// All-zero register.
            #[inline]
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn zero() -> Reg {
                _mm256_setzero_si256()
            }

            /// Load `W` consecutive lanes.
            #[inline]
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn load(data: &[u64], idx: usize) -> Reg {
                // SAFETY: the caller keeps `idx + W <= data.len()`; `loadu`
                // has no alignment requirement.
                _mm256_loadu_si256(data.as_ptr().add(idx) as *const Reg)
            }

            /// Store `W` consecutive lanes.
            #[inline]
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn store(data: &mut [u64], idx: usize, v: Reg) {
                // SAFETY: as for `load`; the write stays in bounds.
                _mm256_storeu_si256(data.as_mut_ptr().add(idx) as *mut Reg, v);
            }

            /// Canonical sum of two canonical residues: `s = u + v < 2p`,
            /// one conditional subtraction via `s > p - 1`.
            #[inline]
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn addmod(u: Reg, v: Reg, p: Reg, pm1: Reg) -> Reg {
                let s = _mm256_add_epi64(u, v);
                let over = _mm256_cmpgt_epi64(s, pm1);
                _mm256_sub_epi64(s, _mm256_and_si256(over, p))
            }

            /// Canonical difference of two canonical residues: one
            /// conditional addition via `u < v`.
            #[inline]
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn submod(u: Reg, v: Reg, p: Reg) -> Reg {
                let d = _mm256_sub_epi64(u, v);
                let under = _mm256_cmpgt_epi64(v, u);
                _mm256_add_epi64(d, _mm256_and_si256(under, p))
            }

            /// Montgomery multiplication `x * y / R mod p` with
            /// `pinv = p^-1 mod R` (broadcast); the only multiplication
            /// kernel the transform layer needs (butterflies, the
            /// into-domain packing pass and the final scaling all run
            /// through it).
            ///
            /// Proof: `m*p` and `x*y` agree below bit 52 (`m` was built
            /// from their shared low half times `pinv`), so the difference
            /// of the `hi` halves is exactly `(x*y - m*p)/R`; canonical
            /// inputs and `m < R` put that value in `(-p, p)`, and one
            /// conditional addition canonicalizes. No carry from the low
            /// half is needed, since the subtraction cancels it.
            #[inline]
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn mont(x: Reg, y: Reg, p: Reg, pinv: Reg) -> Reg {
                let t_lo = $lo(zero(), x, y);
                let t_hi = $hi(zero(), x, y);
                let m = $lo(zero(), t_lo, pinv);
                let u = _mm256_sub_epi64(t_hi, $hi(zero(), m, p));
                let neg = _mm256_cmpgt_epi64(zero(), u);
                _mm256_add_epi64(u, _mm256_and_si256(neg, p))
            }
        }
    };
}

/// The EVEX.512 twins: same arithmetic as [`lanes256`], with the
/// corrections expressed through the AVX-512F masked add/subtract and the
/// `__mmask8` compare results (a 512-bit vector-mask compare does not
/// exist unmasked). See [`vex256::mont`] for the proof, which carries over
/// lane for lane.
macro_rules! lanes512 {
    ($name:ident, $tf:literal, $doc:literal) => {
        #[doc = $doc]
        pub(crate) mod $name {
            pub(crate) use core::arch::x86_64::*;

            /// The vector register type.
            pub(crate) type Reg = __m512i;
            /// 64-bit lanes per register.
            pub(crate) const W: usize = 8;

            /// Broadcast a scalar into all lanes.
            #[inline]
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn splat(v: i64) -> Reg {
                _mm512_set1_epi64(v)
            }

            /// All-zero register.
            #[inline]
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn zero() -> Reg {
                _mm512_setzero_si512()
            }

            /// Load `W` consecutive lanes.
            #[inline]
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn load(data: &[u64], idx: usize) -> Reg {
                // SAFETY: the caller keeps `idx + W <= data.len()`; `loadu`
                // has no alignment requirement.
                _mm512_loadu_si512(data.as_ptr().add(idx) as *const Reg)
            }

            /// Store `W` consecutive lanes.
            #[inline]
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn store(data: &mut [u64], idx: usize, v: Reg) {
                // SAFETY: as for `load`; the write stays in bounds.
                _mm512_storeu_si512(data.as_mut_ptr().add(idx) as *mut Reg, v);
            }

            /// Canonical sum of two canonical residues (see
            /// [`super::vex256`]-generated twins for the proofs).
            #[inline]
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn addmod(u: Reg, v: Reg, p: Reg, pm1: Reg) -> Reg {
                let s = _mm512_add_epi64(u, v);
                let over = _mm512_cmpgt_epi64_mask(s, pm1);
                _mm512_mask_sub_epi64(s, over, s, p)
            }

            /// Canonical difference of two canonical residues.
            #[inline]
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn submod(u: Reg, v: Reg, p: Reg) -> Reg {
                let d = _mm512_sub_epi64(u, v);
                let under = _mm512_cmpgt_epi64_mask(v, u);
                _mm512_mask_add_epi64(d, under, d, p)
            }

            /// Montgomery multiplication `x * y / R mod p` (proof at
            /// [`super::vex256::mont`]).
            #[inline]
            #[target_feature(enable = $tf)]
            pub(crate) unsafe fn mont(x: Reg, y: Reg, p: Reg, pinv: Reg) -> Reg {
                let t_lo = _mm512_madd52lo_epu64(zero(), x, y);
                let t_hi = _mm512_madd52hi_epu64(zero(), x, y);
                let m = _mm512_madd52lo_epu64(zero(), t_lo, pinv);
                let u = _mm512_sub_epi64(t_hi, _mm512_madd52hi_epu64(zero(), m, p));
                let neg = _mm512_cmpgt_epi64_mask(zero(), u);
                _mm512_mask_add_epi64(u, neg, u, p)
            }
        }
    };
}

lanes256!(
    vex256,
    "avx2,avxifma",
    4,
    _mm256_madd52lo_avx_epu64,
    _mm256_madd52hi_avx_epu64,
    "VEX.256-encoded lane kernels (`avxifma` + `avx2`)."
);
lanes512!(
    evex512,
    "avx512ifma,avx512f",
    "EVEX.512-encoded lane kernels (`avx512ifma` + `avx512f`)."
);

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mul::ifma_ntt::isa::Isa;
    use num_modular::{ModularCoreOps, ModularPow, ModularUnaryOps};

    /// Deterministic pseudo-random generator (no external dependencies).
    fn lcg(state: &mut u64) -> u64 {
        *state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        *state >> 16
    }

    /// Oracle for the Montgomery kernel: `x * y / R mod p` (the plain
    /// product times the modular inverse of the ring base, all through
    /// `num_modular`'s independent u128-backed implementations).
    fn mont_oracle(p: u64, x: u64, y: u64) -> u64 {
        let r_inv = R.invm(&p).expect("R is invertible mod p");
        x.mulm(&y, &p).mulm(&r_inv, &p)
    }

    #[test]
    fn test_prime_shapes() {
        for (i, prime) in PRIMES.iter().enumerate() {
            let p = prime.p;
            // Proth form: p - 1 = k * 2^32 with k odd (which also bounds the
            // transform lengths the root of unity supports).
            let mut v = p - 1;
            let mut two_adicity = 0;
            while v & 1 == 0 {
                v >>= 1;
                two_adicity += 1;
            }
            assert_eq!(two_adicity, 32);
            assert_eq!(v & 1, 1);
            // Proth witnesses prove primality of both primes.
            let witness = if i == 0 { 5 } else { 7 };
            assert_eq!(witness.powm((p - 1) / 2, &p), p - 1);
            assert!(p < R / 4, "p must stay below R/4 for the corrections");
        }
    }

    #[test]
    fn test_omega_orders() {
        for prime in PRIMES {
            assert_eq!(prime.omega.powm(1u64 << 31, &prime.p), prime.p - 1);
            assert_eq!(prime.omega.powm(1u64 << 32, &prime.p), 1);
            // omega_inv is the plain modular inverse.
            assert_eq!(
                prime.omega.mulm(&prime.omega_inv, &prime.p),
                1,
                "omega_inv must invert omega"
            );
            // Sanity: the Montgomery kernel's constant factor R^-1.
            assert_eq!(
                u128::from(mont_scalar(prime.p, prime.pinv, prime.omega, prime.omega_inv)),
                u128::from(R.invm(&prime.p).expect("invertible")),
                "mont must divide by R"
            );
            // The order-3 root: a nontrivial cube root of unity (the mixed
            // `3 * 2^k` transform lengths split on it).
            assert_eq!(prime.omega3.powm(3u64, &prime.p), 1);
            assert_ne!(prime.omega3, 1);
        }
    }

    #[test]
    fn test_montgomery_inverses() {
        // p * pinv == 1 (mod R) is the contract of the subtraction-form
        // Montgomery reduction; verify the published constants.
        for prime in PRIMES {
            assert_eq!(
                (prime.p as u128 * u128::from(prime.pinv)) & u128::from(MASK),
                1,
                "pinv wrong for p = {}",
                prime.p
            );
        }
        assert_eq!(
            (P0 as u128 * u128::from(INV_P0_MOD_P1)) % u128::from(P1),
            1,
            "Garner constant wrong"
        );
    }

    #[test]
    fn test_scalar_kernels_against_oracle() {
        for prime in PRIMES {
            let p = prime.p;
            // Boundary values around the hard spots of each ring.
            let mut hard = vec![0u64, 1, 2, p - 2, p - 1, p >> 1, 1 << 49];
            hard.retain(|&v| v < p);
            let mut state = 0x1234_5678_9abc_def0u64;
            for _ in 0..2_000 {
                let x = lcg(&mut state) % p;
                let y = lcg(&mut state) % p;
                for &x in hard.iter().chain(core::iter::once(&x)) {
                    for &y in hard.iter().chain(core::iter::once(&y)) {
                        assert_eq!(
                            mont_scalar(p, prime.pinv, x, y),
                            mont_oracle(p, x, y),
                            "mont({x}, {y}) mod {p}"
                        );
                        assert_eq!(addmod_scalar(p, x, y), x.addm(&y, &p));
                        assert_eq!(submod_scalar(p, x, y), x.subm(&y, &p));
                    }
                }
            }
        }
    }

    /// Per-lane check of a compiled kernel path against the scalar twins.
    /// Generated once per path; only the detected path's instance runs
    /// (the `#[target_feature]` bodies would fault without the hardware).
    macro_rules! lane_check {
        ($name:ident, $lanes:ident) => {
            // SAFETY: the caller only invokes this when the machine
            // reported support for the `$lanes` instruction set.
            unsafe fn $name(p: u64, pinv: u64, xs: &[u64], ys: &[u64]) {
                use super::$lanes as l;
                assert_eq!(xs.len(), ys.len());
                assert_eq!(xs.len() % l::W, 0);
                let pv = l::splat(p as i64);
                let pm1v = l::splat((p - 1) as i64);
                let pinvv = l::splat(pinv as i64);
                let mut out = vec![0u64; xs.len()];
                for c in (0..xs.len()).step_by(l::W) {
                    let xv = l::load(xs, c);
                    let yv = l::load(ys, c);
                    l::store(&mut out, c, l::addmod(xv, yv, pv, pm1v));
                    for j in 0..l::W {
                        assert_eq!(
                            out[c + j],
                            addmod_scalar(p, xs[c + j], ys[c + j]),
                            "addmod lane {}",
                            c + j
                        );
                    }
                    l::store(&mut out, c, l::submod(xv, yv, pv));
                    for j in 0..l::W {
                        assert_eq!(
                            out[c + j],
                            submod_scalar(p, xs[c + j], ys[c + j]),
                            "submod lane {}",
                            c + j
                        );
                    }
                    l::store(&mut out, c, l::mont(xv, yv, pv, pinvv));
                    for j in 0..l::W {
                        assert_eq!(
                            out[c + j],
                            mont_scalar(p, pinv, xs[c + j], ys[c + j]),
                            "mont lane {}",
                            c + j
                        );
                    }
                }
            }
        };
    }

    lane_check!(check_vex256, vex256);
    lane_check!(check_evex512, evex512);

    #[test]
    fn test_lane_kernels_match_scalar() {
        let Some(isa) = crate::mul::ifma_ntt::supported() else {
            // No IFMA hardware: the kernels cannot execute here (they would
            // fault); the scalar twins and the pipeline model tests above
            // still cover the algorithm on every machine.
            return;
        };
        for prime in PRIMES {
            let p = prime.p;
            let mut state = 0x0fed_cba9_8765_4321u64;
            let mut xs = [0u64; 16];
            let mut ys = [0u64; 16];
            for i in 0..16 {
                xs[i] = lcg(&mut state) % p;
                ys[i] = lcg(&mut state) % p;
            }
            // A couple of hard lanes in fixed positions.
            xs[0] = 0;
            ys[0] = p - 1;
            xs[1] = p - 1;
            ys[1] = p - 1;
            match isa {
                Isa::Vex256 => {
                    // SAFETY: the machine reported avxifma + avx2 support.
                    unsafe { check_vex256(p, prime.pinv, &xs, &ys) }
                }
                Isa::Evex512 => {
                    // SAFETY: the machine reported avx512ifma + avx512f.
                    unsafe { check_evex512(p, prime.pinv, &xs, &ys) }
                }
            }
        }
    }
}
