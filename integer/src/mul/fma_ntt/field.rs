//! Exact modular arithmetic over two Proth primes near `2^50`, on `f64` lanes.
//!
//! Every lane value in this module (inputs, outputs, roots) stays in the
//! canonical range `[0, p)`. Both primes are below `2^50`, so products stay
//! below `2^100` and all intermediate sums/differences below `2p`; every
//! quantity involved is an integer exactly representable in binary64.
//!
//! The fused multiply-add contract matters: `mul_add(x, y, z)` rounds the
//! value `x * y + z` once, which is what makes [`Field::mulmod`] exact.
//! No fast-math-style reassociation of these expressions is allowed. The
//! whole module compiles only for targets whose `mul_add` is genuinely
//! fused (x86 `fma` feature, aarch64 NEON): `wide`'s generic fallback is
//! an unfused `(a * b) + c`, whose double rounding would break the
//! mulmod error budget, so those targets use the integer ladder instead.
//!
//! The proof sketch of [`Field::mulmod`] for canonical inputs `0 ≤ a, b < p`:
//! the plain product `h = fl(a·b)` has rounding error `e = a·b − h ≤ 2^46`
//! (recoverable exactly by the first `mul_add`, since `|e|` fits binary64).
//! `q = round(h · fl(1/p))` differs from the true quotient `a·b/p` by less
//! than `1/2 + 2^46/p + 1/8 < 0.6875` — the ties-even rounding, the
//! product error `e/p < 1/16` and the relative error of `fl(1/p)` — so
//! `d + e = a·b − q·p` is an exact integer with `|d + e| < p`; a single
//! conditional addition of `p` brings it back to the canonical range. The
//! second `mul_add` and the final sum are exact because
//! `|h − q·p| < p + 2^46 < 2^53`. The rounding of `q` runs on the *exact*
//! product, in one fused multiply-add: `h · fl(1/p)` stays below `2^51`,
//! and adding [`INTEGER_ROUNDING_BIAS`] — `2^52`, the smallest power of
//! two whose ulp is 1 — puts the sum in `[2^52, 2^53)`, where the fused
//! add's single round-to-nearest-even is exactly
//! `round_ties_even(h · fl(1/p))`; subtracting the bias back leaves the
//! rounded integer — no rounding instruction (microcoded on AVX2), at the
//! cost of one subtraction.
//!
//! The first operand of [`Field::mulmod`] may lie in `[0, 2p)` — the
//! butterflies pass the biased difference `u − v + p`. With `a < 2p`,
//! `b < p` the budget still closes: `|e| ≤ 2^47` gives `e/p ≤ 1/8`, the
//! relative error of `fl(1/p)` contributes another `1/8`, and
//! `h · fl(1/p) ≤ 2p · (1 + 2⁻⁵³)` keeps the biased sum below `2^53` —
//! `|q − a·b/p| < 3/4` and `|d + e| < p`. What stays forbidden is *both*
//! operands at `2p`: then `h · fl(1/p)` reaches `4p ≈ 2^52.1`, the biased
//! sum crosses `2^53` (ulp 2 — the rounding returns even integers), and
//! the quotient error alone reaches `1.27`. This is also why rounding the
//! *half* scale (`s/(2p)` against the same bias) cannot implement the
//! canonical correction directly: the nearest integer of `s/(2p)` decides
//! at `s = p` exactly, and it follows the direction of `fl(1/p)`'s
//! rounding error — which is *downward* for both primes, so the form
//! would return `s = p` unchanged. The conditional-add form (`addmod`)
//! remains the canonical corrector.
//!
//! That same closure is what forbids lazy reduction everywhere else:
//! intermediate values stay canonical (only the DIF butterflies' first
//! `mulmod` operand rides at `2p`), and the pointwise stage cannot take
//! `2p` values on *both* sides — there `a·b` pushes towards
//! `16p² ≈ 2¹⁰⁴`, breaking the representability of `e`.

// The fma-ntt feature (and thus this whole module) requires Rust 1.89
// through its `wide` dependency, so `round_ties_even` (stable since 1.77)
// is fine here despite the crate's 1.68 MSRV covering the default build.
#![allow(clippy::incompatible_msrv)]

use wide::f64x8;

/// The prime `p0 = 262131 * 2^32 + 1`.
pub const P0: u64 = 1_125_844_072_267_777;
/// The prime `p1 = 262125 * 2^32 + 1`.
pub const P1: u64 = 1_125_818_302_464_001;

/// A root of unity of order `2^32` modulo [`P0`].
pub const OMEGA0: u64 = 786_008_014_450_235;
/// A root of unity of order `2^32` modulo [`P1`].
pub const OMEGA1: u64 = 147_641_925_747_491;

/// The inverse of [`OMEGA0`] modulo [`P0`].
pub const OMEGA_INV0: u64 = 269_241_624_782_017;
/// The inverse of [`OMEGA1`] modulo [`P1`].
pub const OMEGA_INV1: u64 = 1_058_844_205_417_056;

/// `inv(p0 mod p1) mod p1`, for the two-prime Garner reconstruction.
pub const INV_P0_MOD_P1: u64 = 562_909_151_188_313;

/// [`P0`] as `f64` (exact, since `p0 < 2^50 < 2^53`).
const P0F: f64 = 1_125_844_072_267_777.0;
/// [`P1`] as `f64` (exact).
const P1F: f64 = 1_125_818_302_464_001.0;

/// `1.0 / p0` in nearest-even binary64 (verified bit-exact in tests).
const PINV0: f64 = 8.882224675977637e-16;
/// `1.0 / p1` in nearest-even binary64 (verified bit-exact in tests).
const PINV1: f64 = 8.882427988702696e-16;

/// The three- and four-prime constants (150/200-bit capacity): the
/// pipelines they serve were benchmarked against the two-prime regime and
/// rejected for now (analysis in the branch history of PR #159; see also
/// `plan`), so the whole module is
/// banked — exercised only by unit tests and carried without pipeline
/// wiring.
#[allow(dead_code)]
pub mod banked {
    /// The prime `p2 = 262123 * 2^32 + 1`, third of the four banked primes.
    pub const P2: u64 = 1_125_809_712_529_409;
    /// The prime `p3 = 262081 * 2^32 + 1`, fourth of the four banked primes.
    pub const P3: u64 = 1_125_629_323_902_977;

    /// A root of unity of order `2^32` modulo [`P2`].
    pub const OMEGA2: u64 = 981_578_757_977_294;
    /// A root of unity of order `2^32` modulo [`P3`].
    pub const OMEGA3: u64 = 471_535_527_357_524;
    /// The inverse of [`P2`] modulo [`P2`]'s field: [`OMEGA_INV2`].
    pub const OMEGA_INV2: u64 = 456_410_270_743_755;
    /// The inverse of [`OMEGA3`] modulo [`P3`].
    pub const OMEGA_INV3: u64 = 264_721_987_668_788;

    /// `inv(p0 * p1 mod p2) mod p2`, the incremental CRT constant for the
    /// third prime.
    pub const INV_P01_MOD_P2: u64 = 492_546_043_510_812;
    /// `inv(p0 * p1 * p2 mod p3) mod p3`, the incremental CRT constant for
    /// the fourth prime.
    pub const INV_P012_MOD_P3: u64 = 945_540_907_888_640;

    /// [`P2`] as `f64` (exact).
    pub(super) const P2F: f64 = 1_125_809_712_529_409.0;
    /// [`P3`] as `f64` (exact).
    pub(super) const P3F: f64 = 1_125_629_323_902_977.0;

    /// `1.0 / p2` in nearest-even binary64 (verified bit-exact in tests).
    pub(super) const PINV2: f64 = 8.882495761679418e-16;
    /// `1.0 / p3` in nearest-even binary64 (verified bit-exact in tests).
    pub(super) const PINV3: f64 = 8.883919233132865e-16;
}

/// Order-3 roots of unity (`omega3^3 == 1`, `omega3 != 1`), enabling
/// mixed-radix transform lengths `3 * 2^k` (both `p - 1` carry the factor
/// 3; the 3-part of the field lives outside `<omega>`, so this is an
/// independent constant, `g^((p-1)/3)` for a small generator `g`).
/// `P2`/`P3` have no factor 3 and are reserved for the multi-prime mode.
const OMEGA3_0: f64 = 704078952852554.0;
const OMEGA3_1: f64 = 708130568342567.0;

/// Fused `x * y + z` with a single rounding (scalar lane).
///
/// std's `f64::mul_add` is unavailable in a `no_std` build; `libm::fma`
/// provides the same single-rounding contract there.
#[inline]
fn fused_mul_add(x: f64, y: f64, z: f64) -> f64 {
    #[cfg(feature = "std")]
    {
        x.mul_add(y, z)
    }
    #[cfg(not(feature = "std"))]
    {
        libm::fma(x, y, z)
    }
}

/// The ulp-one boundary of binary64: `2^52`, the smallest power of two
/// whose unit of least precision is 1. Adding it to a value below `2^51`
/// in one fused multiply-add makes that add's single round-to-nearest-even
/// an integer rounding (`round_ties_even` of the exact product); see
/// [`Field::mulmod`].
const INTEGER_ROUNDING_BIAS: f64 = 4503599627370496.0;

/// Per-prime constants for exact modular arithmetic on `f64` values.
///
/// All operations take canonical inputs (`0 ≤ x < p`) and return canonical
/// outputs. Negative zero may be produced by [`Field::submod`]; convert
/// results back to integers with [`Field::to_u64`], which normalizes it.
#[derive(Clone, Copy, Debug)]
pub struct Field {
    p: f64,
    pinv: f64,
}

impl Field {
    /// The field over [`P0`].
    pub const P0: Field = Field {
        p: P0F,
        pinv: PINV0,
    };
    /// The field over [`P1`].
    pub const P1: Field = Field {
        p: P1F,
        pinv: PINV1,
    };
    /// The field over [`banked::P2`] (reserved for the multi-prime mode).
    #[allow(dead_code)]
    pub const P2: Field = Field {
        p: banked::P2F,
        pinv: banked::PINV2,
    };
    /// The field over [`banked::P3`] (reserved for the multi-prime mode).
    #[allow(dead_code)]
    pub const P3: Field = Field {
        p: banked::P3F,
        pinv: banked::PINV3,
    };

    /// The modulus as `f64`.
    #[inline]
    pub const fn modulus(self) -> f64 {
        self.p
    }

    /// The modulus as `u64`.
    #[inline]
    pub const fn modulus_u64(self) -> u64 {
        if self.p == P0F {
            P0
        } else if self.p == P1F {
            P1
        } else if self.p == banked::P2F {
            banked::P2
        } else {
            banked::P3
        }
    }

    /// The order-3 root of unity (`omega3^3 == 1`), for mixed-radix
    /// transform lengths `3 * 2^k`. `None` for `P2`/`P3`, whose `p - 1`
    /// lacks the factor 3; the planner only produces such lengths for the
    /// two-prime fields.
    #[inline]
    pub(crate) fn omega3(self) -> Option<f64> {
        // `Field` cannot be matched by const patterns (float members).
        if self.p == P0F {
            Some(OMEGA3_0)
        } else if self.p == P1F {
            Some(OMEGA3_1)
        } else {
            None
        }
    }

    /// The inverse of 3 modulo the field's prime: `(2p + 1) / 3`
    /// (exact: `p ≡ 1 (mod 3)` makes the numerator divisible).
    #[inline]
    pub(crate) fn inverse_of_three(self) -> f64 {
        ((2.0 * self.p) + 1.0) / 3.0
    }

    /// Convert a residue in `[0, p)` back to an integer.
    ///
    /// Normalizes negative zero to zero.
    #[inline]
    pub const fn to_u64(self, r: f64) -> u64 {
        if r == 0.0 {
            0
        } else {
            r as u64
        }
    }

    /// Exact product reduced into `[0, p)` (scalar lane). The first operand
    /// may lie in `[0, 2p)` — the butterflies pass the biased difference
    /// `u − v + p` — the second must be canonical.
    #[inline]
    pub fn mulmod(self, a: f64, b: f64) -> f64 {
        let h = a * b;
        // e is the exact residual a*b - h, representable in f64.
        let e = fused_mul_add(a, b, -h);
        // q differs from a*b/p by less than 1, in the round-to-nearest sense.
        // The rounding runs on the *exact* product h * pinv: biasing the
        // fused add by the ulp-one boundary (see the module doc) makes its
        // single round-to-nearest-even exactly `round_ties_even(h * pinv)`.
        let q = fused_mul_add(h, self.pinv, INTEGER_ROUNDING_BIAS) - INTEGER_ROUNDING_BIAS;
        let d = fused_mul_add(-q, self.p, h);
        let r = d + e;
        if r < 0.0 {
            r + self.p
        } else {
            r
        }
    }

    /// Canonical sum of two canonical residues (scalar lane).
    #[inline]
    pub fn addmod(self, u: f64, v: f64) -> f64 {
        let s = u + v;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    /// Canonical difference of two canonical residues (scalar lane).
    #[inline]
    pub fn submod(self, u: f64, v: f64) -> f64 {
        let d = u - v;
        if d < 0.0 {
            d + self.p
        } else {
            d
        }
    }

    /// Exact product reduced into `[0, p)` (eight independent lanes). The
    /// first operand may lie in `[0, 2p)` — the butterflies pass the biased
    /// difference `u − v + p` — the second must be canonical.
    #[inline]
    pub fn mulmod_lanes(self, a: f64x8, b: f64x8) -> f64x8 {
        let p = f64x8::splat(self.p);
        let pinv = f64x8::splat(self.pinv);
        let bias = f64x8::splat(INTEGER_ROUNDING_BIAS);
        let h = a * b;
        let e = a.mul_add(b, -h);
        // One fused multiply-add rounds the exact product h * pinv to the
        // nearest integer (ties even): see the scalar `mulmod` — the bias
        // puts the sum in [2^52, 2^53), where binary64's ulp is 1.
        let q = h.mul_add(pinv, bias) - bias;
        let d = (-q).mul_add(p, h);
        let r = d + e;
        r.simd_lt(f64x8::ZERO).select(r + p, r)
    }

    /// Canonical sum of two canonical residues (eight independent lanes).
    #[inline]
    pub fn addmod_lanes(self, u: f64x8, v: f64x8) -> f64x8 {
        let p = f64x8::splat(self.p);
        let s = u + v;
        s.simd_ge(p).select(s - p, s)
    }

    /// Canonical difference of two canonical residues (eight independent lanes).
    #[inline]
    pub fn submod_lanes(self, u: f64x8, v: f64x8) -> f64x8 {
        let p = f64x8::splat(self.p);
        let d = u - v;
        d.simd_lt(f64x8::ZERO).select(d + p, d)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic pseudo-random generator (no external dependencies).
    fn lcg(state: &mut u64) -> u64 {
        *state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        *state >> 16
    }

    /// The exact remainder of a*b modulo p, as f64.
    fn oracle(field: Field, a: u64, b: u64) -> f64 {
        let p = field.modulus_u64();
        ((a as u128 * b as u128) % p as u128) as f64
    }

    /// The mulmod body forced through the `libm` calls that `no_std` builds
    /// use instead of std's `f64::mul_add`; validated against the same
    /// integer oracle so the libm path is covered on every test build.
    fn mulmod_libm(field: Field, a: f64, b: f64) -> f64 {
        let h = a * b;
        let e = libm::fma(a, b, -h);
        let q = libm::fma(h, field.pinv, INTEGER_ROUNDING_BIAS) - INTEGER_ROUNDING_BIAS;
        let d = libm::fma(-q, field.p, h);
        let r = d + e;
        if r < 0.0 {
            r + field.p
        } else {
            r
        }
    }

    #[test]
    fn test_fma_probe() {
        // The fused path must round a*b - h exactly once: with a = b = 2^48 + 1
        // the exact residual of the rounded product is 1.
        let a = (1u64 << 48) as f64 + 1.0;
        let h = a * a;
        assert_eq!(a.mul_add(a, -h), 1.0);
    }

    #[test]
    fn test_round_ties_even() {
        assert_eq!(0.5f64.round_ties_even(), 0.0);
        assert_eq!(1.5f64.round_ties_even(), 2.0);
        assert_eq!(2.5f64.round_ties_even(), 2.0);
        assert_eq!((-0.5f64).round_ties_even(), -0.0);
        assert_eq!((-1.5f64).round_ties_even(), -2.0);
    }

    #[test]
    fn test_constant_bit_patterns() {
        // The bit patterns were produced by the reference search in
        // `mul/ntt/compute_constants.py`; any change here invalidates the
        // mulmod error bounds.
        assert_eq!(P0F.to_bits(), 0x430f_ff98_0000_0008);
        assert_eq!(P1F.to_bits(), 0x430f_ff68_0000_0008);
        assert_eq!(PINV0.to_bits(), 0x3cd0_0034_00a9_0221);
        assert_eq!(PINV1.to_bits(), 0x3cd0_004c_0169_06af);
        assert_eq!(banked::P2F.to_bits(), 0x430f_ff58_0000_0008);
        assert_eq!(banked::P3F.to_bits(), 0x430f_fe08_0000_0008);
        assert_eq!(banked::PINV2.to_bits(), 0x3cd0_0054_01b9_0907);
        assert_eq!(banked::PINV3.to_bits(), 0x3cd0_00fc_0f81_f43b);
    }

    #[test]
    fn test_modulus_accessors() {
        assert_eq!(Field::P0.modulus_u64(), P0);
        assert_eq!(Field::P1.modulus_u64(), P1);
        assert_eq!(Field::P2.modulus_u64(), banked::P2);
        assert_eq!(Field::P3.modulus_u64(), banked::P3);
        assert_eq!(Field::P0.modulus(), P0 as f64);
        assert_eq!(Field::P1.modulus(), P1 as f64);
    }

    #[test]
    fn test_mulmod_edge_values() {
        for field in [Field::P0, Field::P1, Field::P2, Field::P3] {
            let p = field.modulus_u64();
            // Values chosen to straddle the hard spots: quotients near
            // half-integers, operands near p/2 and near 2^49.
            let hard = [
                0u64,
                1,
                2,
                3,
                p >> 1,
                (p >> 1) - 1,
                (p >> 1) + 1,
                p - 2,
                p - 1,
                1 << 32,
                (1 << 32) - 1,
                1 << 45,
                (1 << 45) - 1,
                1 << 49,
                (1 << 49) - 1,
            ];
            for &a in &hard {
                for &b in &hard {
                    let expected = oracle(field, a, b);
                    let got = field.mulmod(a as f64, b as f64);
                    assert_eq!(got, expected, "mulmod({a}, {b})");
                    assert!((0.0..field.modulus()).contains(&got));
                }
            }
        }
    }

    #[test]
    fn test_mulmod_random_against_oracle() {
        for field in [Field::P0, Field::P1, Field::P2, Field::P3] {
            let p = field.modulus_u64();
            let mut state = 0x1234_5678_9abc_def0u64;
            for _ in 0..10_000 {
                let a = lcg(&mut state) % p;
                let b = lcg(&mut state) % p;
                let af = a as f64;
                let bf = b as f64;
                assert_eq!(field.mulmod(af, bf), oracle(field, a, b), "mulmod({a}, {b})");
                assert_eq!(
                    mulmod_libm(field, af, bf),
                    oracle(field, a, b),
                    "mulmod_libm({a}, {b})"
                );
            }
        }
    }

    #[test]
    fn test_mulmod_first_operand_two_p() {
        // The butterflies pass the biased difference `u - v + p`, so the
        // first operand may reach `2p - 1`. Check the budget closure (the
        // biased sum must stay below `2^53`) against the integer oracle,
        // including the `a = p` tie and the extremes.
        for field in [Field::P0, Field::P1] {
            let p = field.modulus_u64();
            let mut state = 0x0fed_cb98_7654_3210u64;
            for _ in 0..10_000 {
                let a = lcg(&mut state) % (2 * p - 1);
                let b = lcg(&mut state) % p;
                let af = a as f64;
                let bf = b as f64;
                assert_eq!(
                    field.mulmod(af, bf),
                    oracle(field, a, b),
                    "mulmod({a}, {b}) with a in [0, 2p)"
                );
                assert_eq!(
                    mulmod_libm(field, af, bf),
                    oracle(field, a, b),
                    "mulmod_libm({a}, {b})"
                );
            }
            for &a in &[p - 1, p, p + 1, 2 * p - 1] {
                let b = p - 1;
                assert_eq!(
                    field.mulmod(a as f64, b as f64),
                    oracle(field, a, b),
                    "mulmod({a}, {b}) boundary"
                );
            }
        }
    }

    #[test]
    fn test_addmod_submod_edges() {
        for field in [Field::P0, Field::P1, Field::P2, Field::P3] {
            let p = field.modulus();
            // addmod wraps once; submod borrows once; results are canonical.
            assert_eq!(field.addmod(p - 1.0, 1.0), 0.0);
            assert_eq!(field.addmod(p - 2.0, 3.0), 1.0);
            assert_eq!(field.addmod(1.0, 2.0), 3.0);
            assert_eq!(field.submod(0.0, 1.0), p - 1.0);
            assert_eq!(field.submod(1.0, 3.0), p - 2.0);
            assert_eq!(field.submod(3.0, 1.0), 2.0);
            // No negative zero leaks out of canonical results.
            assert_eq!(field.addmod(0.0, 0.0).to_bits(), 0.0f64.to_bits());
            assert_eq!(field.submod(0.0, 0.0).to_bits(), 0.0f64.to_bits());
            assert_eq!(field.mulmod(0.0, 5.0).to_bits(), 0.0f64.to_bits());
        }
    }

    #[test]
    fn test_lanes_match_scalar() {
        for field in [Field::P0, Field::P1, Field::P2, Field::P3] {
            let p = field.modulus_u64();
            let mut state = 0x0fed_cba9_8765_4321u64;
            for _ in 0..256 {
                let mut a_vals = [0u64; 8];
                let mut b_vals = [0u64; 8];
                for (a, b) in a_vals.iter_mut().zip(&mut b_vals) {
                    *a = lcg(&mut state) % p;
                    *b = lcg(&mut state) % p;
                }
                let va = f64x8::from(a_vals.map(|v| v as f64));
                let vb = f64x8::from(b_vals.map(|v| v as f64));

                let mut exp_mul = [0.0f64; 8];
                let mut exp_add = [0.0f64; 8];
                let mut exp_sub = [0.0f64; 8];
                for i in 0..8 {
                    exp_mul[i] = field.mulmod(a_vals[i] as f64, b_vals[i] as f64);
                    exp_add[i] = field.addmod(a_vals[i] as f64, b_vals[i] as f64);
                    exp_sub[i] = field.submod(a_vals[i] as f64, b_vals[i] as f64);
                }
                assert_eq!(<[f64; 8]>::from(field.mulmod_lanes(va, vb)), exp_mul);
                assert_eq!(<[f64; 8]>::from(field.addmod_lanes(va, vb)), exp_add);
                assert_eq!(<[f64; 8]>::from(field.submod_lanes(va, vb)), exp_sub);
            }
        }
    }

    #[test]
    fn test_to_u64_normalizes_negative_zero() {
        let field = Field::P0;
        assert_eq!(field.to_u64(-0.0), 0);
        assert_eq!(field.to_u64(0.0), 0);
        assert_eq!(field.to_u64(field.modulus() - 1.0), P0 - 1);
    }
}
