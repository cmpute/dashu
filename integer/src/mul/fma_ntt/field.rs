//! Exact modular arithmetic over Proth primes just below `2^50`, on `f64` lanes.
//!
//! Inputs and outputs are canonical residues in `[0, p)`, except for the
//! first input of [`Field::mulmod`]. The DIF butterflies pass a biased
//! difference `u − v + p` in `[0, 2p)`. These integers all fit in binary64.
//!
//! The fused multiply-add contract matters: `mul_add(x, y, z)` rounds the
//! value `x * y + z` once, which is what makes [`Field::mulmod`] exact.
//! No fast-math-style reassociation of these expressions is allowed. The
//! whole module compiles only for targets whose `mul_add` is genuinely
//! fused (x86 `fma` feature, aarch64 NEON): `wide`'s generic fallback is
//! an unfused `(a * b) + c`, whose double rounding would break the
//! mulmod error budget, so those targets use the integer ladder instead.
//!
//! For `0 ≤ a < 2p` and `0 ≤ b < p`, let `h = fl(a·b)` and `r = fl(1/p)`.
//! Since `a·b < 2^101`, the product error `e = a·b − h` is an integer
//! with `|e| ≤ 2^47`. The first fused multiply-add recovers it exactly.
//!
//! Adding [`INTEGER_ROUNDING_BIAS`] (`2^52`) to the exact product `h·r`
//! in one fused operation rounds it to an integer. Indeed `h ≤ 2^101`
//! and `r < 2^-49`, so the biased value is in `[2^52, 2^53)`, with unit
//! spacing. Subtracting the bias gives `q = round_ties_even(h·r)`.
//! The rounding, product and reciprocal errors satisfy
//!
//! ```text
//! |q − a·b/p| ≤ 1/2 + |e|·r + (a·b/p)·|p·r − 1|
//!             ≤ 1/2 + 2^47·r + 2p·|p·r − 1| < 1.
//! ```
//!
//! The last two terms are each below 1/4 since `r < 2^-49`, `p < 2^50`
//! and `|p·r − 1| ≤ 2^-53`. The reciprocal screen below checks a tighter
//! bound for each prime. Therefore `|a·b − q·p| < p`. Both the fused
//! difference `h − q·p` (magnitude below `p + 2^47`) and the sum with
//! `e` are exact integers in binary64. A single conditional addition of
//! `p` restores a canonical result.
//!
//! This proof requires the second operand to be canonical. Allowing
//! both operands to approach `2p` doubles both error contributions and
//! would require a separate bound or an additional correction.

// The fma-ntt feature (and thus this whole module) requires Rust 1.90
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

// Prime selection
// ---------------
//
// The eight moduli were selected by exhaustively searching for primes
//
//     p = k * 2^32 + 1,    2^49 < p < 2^50,    3 | k.
//
// The constraints serve three purposes:
//
// - The 50-bit ceiling leaves three bits of headroom in the binary64
//   significand for the intermediate values of the FMA-based modular
//   arithmetic.
// - The factor 2^32 supports all power-of-two transform lengths up to
//   the planner's maximum, with a uniform order-2^32 root interface.
// - The factor 3 allows every modulus to participate in mixed-radix
//   transforms of length 3 * 2^j, avoiding unnecessary length doublings
//   in the multi-prime pipelines.
//
// Even `k` is allowed: a higher 2-adic valuation of `p - 1` is
// harmless, an appropriate power of a primitive root gives a root of
// exactly order 2^32.
//
// Candidates were considered in descending order of `p`. Primes close
// to 2^50 maximize the CRT capacity at a given prime count and make
// the reduction of packed 64-bit words cheaper through the identity
//
//     2^50 = d (mod p),    d = 2^50 - p.
//
// Each candidate was additionally screened using the rounding error of
// its binary64 reciprocal — see `test_reciprocal_error_screen` below
// for the exact bounds and the pinned values. Five candidates failed
// the screen. In particular 261963 * 2^32 + 1, the fourth-largest
// candidate, was skipped because its first bound reached 0.992634 > 0.99.
//
// The selected primes and their conservative residual bounds are:
//
//       k       v2(p-1)     d                 limit2    limit4
// P0  262131       32       13 * 2^32 - 1     0.888414  1.276827
// P1  262125       32       19 * 2^32 - 1     0.813143  1.126287
// P2  262080       38       64 * 2^32 - 1     0.751007  1.002013
// P3  261912       35      232 * 2^32 - 1     0.878185  1.256370
// P4  261906       33      238 * 2^32 - 1     0.910755  1.321510
// P5  261855       32      289 * 2^32 - 1     0.841991  1.183982
// P6  261837       32      307 * 2^32 - 1     0.771077  1.042154
// P7  261825       32      319 * 2^32 - 1     0.928264  1.356527
//
// P0 and P1 are shared with the two-prime pipeline. They are the only
// candidates for which a single 50-bit fold of an arbitrary 64-bit word
// is guaranteed to produce a value below 3p.
//
// P2 is particularly convenient: `p = 2^50 - 2^38 + 1`, so its fold
// multiplier `2^38 - 1` can be implemented with a shift and a
// subtraction. It also has an exceptionally small reciprocal error
// (~4.3e-19 relative). P2 and P3 require `pack64`'s second integer
// fold when reducing arbitrary 64-bit words; both primes' second fold
// stays below `2p`, so one conditional subtraction canonicalizes.
//
// The resulting CRT capacities support the following maximum shorter
// operand lengths, in 64-bit words, for unsigned convolution:
//
//     3 primes, 64-bit digits:   4_192_768 words
//     4 primes, 92-bit digits:      94_090 words
//     8 primes, 192-bit digits:   195_498 words
//
// These limits follow from
//
//     ceil(64 * n / b) * (2^b - 1)^2 < product(p_i),
//
// where `n` is the shorter operand length and `b` is the digit width.
// Replacing or reordering primes requires recomputing the affected
// roots, reciprocal constants, CRT constants and capacity bounds.
//
// The primes:
//
/// The prime `p2 = 262080 * 2^32 + 1 = 2^50 - 2^38 + 1`, third of the
/// eight primes. `3 | p - 1` (262080 = 3 * 87360), so this prime
/// carries an order-3 root and supports mixed-radix lengths; its fold
/// constant `d = 64 * 2^32 - 1 = 2^38 - 1` needs `pack64`'s double
/// fold.
pub const P2: u64 = 1_125_625_028_935_681;
/// The prime `p3 = 261912 * 2^32 + 1`, fourth of the eight primes
/// (`3 | p - 1`; the larger 261963 * 2^32 + 1 failed the reciprocal
/// screen).
pub const P3: u64 = 1_124_903_474_429_953;
/// The prime `p4 = 261906 * 2^32 + 1`, fifth of the eight primes
/// (`3 | p - 1`, same selection screen as the rest).
pub const P4: u64 = 1_124_877_704_626_177;
/// The prime `p5 = 261855 * 2^32 + 1`, sixth of the eight primes.
pub const P5: u64 = 1_124_658_661_294_081;
/// The prime `p6 = 261837 * 2^32 + 1`, seventh of the eight primes.
pub const P6: u64 = 1_124_581_351_882_753;
/// The prime `p7 = 261825 * 2^32 + 1`, eighth of the eight primes.
pub const P7: u64 = 1_124_529_812_275_201;

/// A root of unity of order `2^32` modulo [`P2`].
pub const OMEGA2: u64 = 417_876_965_932_711;
/// A root of unity of order `2^32` modulo [`P3`].
pub const OMEGA3: u64 = 601_605_979_588_170;
/// A root of unity of order `2^32` modulo [`P4`].
pub const OMEGA4: u64 = 511_210_619_017_435;
/// A root of unity of order `2^32` modulo [`P5`].
pub const OMEGA5: u64 = 506_231_708_237_329;
/// A root of unity of order `2^32` modulo [`P6`].
pub const OMEGA6: u64 = 641_149_848_381_095;
/// A root of unity of order `2^32` modulo [`P7`].
pub const OMEGA7: u64 = 278_894_838_275_573;
/// The inverse of [`OMEGA2`] modulo [`P2`].
pub const OMEGA_INV2: u64 = 219_278_454_585_613;
/// The inverse of [`OMEGA3`] modulo [`P3`].
pub const OMEGA_INV3: u64 = 870_441_388_789_798;
/// The inverse of [`OMEGA4`] modulo [`P4`].
pub const OMEGA_INV4: u64 = 377_382_503_184_569;
/// The inverse of [`OMEGA5`] modulo [`P5`].
pub const OMEGA_INV5: u64 = 235_802_262_313_206;
/// The inverse of [`OMEGA6`] modulo [`P6`].
pub const OMEGA_INV6: u64 = 1_116_986_260_359_250;
/// The inverse of [`OMEGA7`] modulo [`P7`].
pub const OMEGA_INV7: u64 = 618_547_803_171_385;

/// `inv(p0 * p1 mod p2) mod p2`, the incremental CRT constant for the
/// third prime.
pub const INV_P01_MOD_P2: u64 = 595_919_162_894_457;
/// `inv(p0 * p1 * p2 mod p3) mod p3`, the incremental CRT constant for
/// the fourth prime.
pub const INV_P012_MOD_P3: u64 = 392_834_923_024_942;

/// [`P2`] as `f64` (exact).
const P2F: f64 = 1_125_625_028_935_681.0;
/// [`P3`] as `f64` (exact).
const P3F: f64 = 1_124_903_474_429_953.0;
/// [`P4`] as `f64` (exact).
const P4F: f64 = 1_124_877_704_626_177.0;
/// [`P5`] as `f64` (exact).
const P5F: f64 = 1_124_658_661_294_081.0;
/// [`P6`] as `f64` (exact).
const P6F: f64 = 1_124_581_351_882_753.0;
/// [`P7`] as `f64` (exact).
const P7F: f64 = 1_124_529_812_275_201.0;

/// `1.0 / p2` in nearest-even binary64 (verified bit-exact in tests).
const PINV2: f64 = 8.883953130871086e-16;
/// `1.0 / p3` in nearest-even binary64 (verified bit-exact in tests).
const PINV3: f64 = 8.889651625502818e-16;
/// `1.0 / p4` in nearest-even binary64 (verified bit-exact in tests).
const PINV4: f64 = 8.889855278377335e-16;
/// `1.0 / p5` in nearest-even binary64 (verified bit-exact in tests).
const PINV5: f64 = 8.89158670462162e-16;
/// `1.0 / p6` in nearest-even binary64 (verified bit-exact in tests).
const PINV6: f64 = 8.892197957273778e-16;
/// `1.0 / p7` in nearest-even binary64 (verified bit-exact in tests).
const PINV7: f64 = 8.892605505733578e-16;

/// Order-3 roots of unity (`omega3^3 == 1`, `omega3 != 1`), enabling
/// mixed-radix transform lengths `3 * 2^k`. Every prime in the set carries
/// the factor 3 in `p - 1`; the 3-part of the field lives outside
/// `<omega>`, so this is an independent constant, `g^((p-1)/3)` for a
/// small generator `g`. Either primitive cube root works: the forward
/// pairs `w = lenroot * omega3` with the inverse's `lenroot^-1 * omega3^2`
/// (see `build_stage_table`), so the choice only fixes the output
/// ordering, consistently in both directions.
const OMEGA3_0: f64 = 704078952852554.0;
const OMEGA3_1: f64 = 708130568342567.0;
const OMEGA3_2: f64 = 690153577997679.0;
const OMEGA3_3: f64 = 579867654007911.0;
const OMEGA3_4: f64 = 689365474401581.0;
const OMEGA3_5: f64 = 590611363218089.0;
const OMEGA3_6: f64 = 1068779607386065.0;
const OMEGA3_7: f64 = 949858499311538.0;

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
/// [`Field::mulmod`]. Its bit pattern doubles as the small-integer
/// conversion bias ([`INTEGER_ROUNDING_BIAS_BITS`]).
pub(super) const INTEGER_ROUNDING_BIAS: f64 = 4503599627370496.0;

/// The bit pattern of [`INTEGER_ROUNDING_BIAS`] (`2^52`). OR-ing an
/// integer `x < 2^52` into it yields the binary64 value `2^52 + x` exactly
/// (the integer lands in the significand), so a lane-wise subtraction of
/// the bias converts a whole vector of small integers at once — no per-lane
/// `u64 -> f64` converts — and the reverse (add the bias, read the low
/// bits) converts the lanes back.
pub(super) const INTEGER_ROUNDING_BIAS_BITS: u64 = 0x4330_0000_0000_0000;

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
    /// The field over [`P2`].
    pub const P2: Field = Field {
        p: P2F,
        pinv: PINV2,
    };
    /// The field over [`P3`].
    pub const P3: Field = Field {
        p: P3F,
        pinv: PINV3,
    };
    /// The field over [`P4`].
    pub const P4: Field = Field {
        p: P4F,
        pinv: PINV4,
    };
    /// The field over [`P5`].
    pub const P5: Field = Field {
        p: P5F,
        pinv: PINV5,
    };
    /// The field over [`P6`].
    pub const P6: Field = Field {
        p: P6F,
        pinv: PINV6,
    };
    /// The field over [`P7`].
    pub const P7: Field = Field {
        p: P7F,
        pinv: PINV7,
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
        } else if self.p == P2F {
            P2
        } else if self.p == P3F {
            P3
        } else if self.p == P4F {
            P4
        } else if self.p == P5F {
            P5
        } else if self.p == P6F {
            P6
        } else {
            P7
        }
    }

    /// The order-3 root of unity (`omega3^3 == 1`), for mixed-radix
    /// transform lengths `3 * 2^k`. Every prime in the set carries the
    /// factor 3 in `p - 1`, so every field returns a root.
    #[inline]
    pub(super) fn omega3(self) -> Option<f64> {
        // `Field` cannot be matched by const patterns (float members).
        if self.p == P0F {
            Some(OMEGA3_0)
        } else if self.p == P1F {
            Some(OMEGA3_1)
        } else if self.p == P2F {
            Some(OMEGA3_2)
        } else if self.p == P3F {
            Some(OMEGA3_3)
        } else if self.p == P4F {
            Some(OMEGA3_4)
        } else if self.p == P5F {
            Some(OMEGA3_5)
        } else if self.p == P6F {
            Some(OMEGA3_6)
        } else {
            Some(OMEGA3_7)
        }
    }

    /// The inverse of 3 modulo the field's prime: `(2p + 1) / 3`
    /// (exact: `p ≡ 1 (mod 3)` makes the numerator divisible).
    #[inline]
    pub(super) fn inverse_of_three(self) -> f64 {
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

/// The fields of every supported pipeline, in prime order; balanced
/// candidates take the first `k` entries. Never index past a plan's `k`.
pub(super) const FIELDS: [Field; 8] = [
    Field::P0,
    Field::P1,
    Field::P2,
    Field::P3,
    Field::P4,
    Field::P5,
    Field::P6,
    Field::P7,
];

/// The order-`2^32` roots of [`FIELDS`] (forward direction).
pub(super) const OMEGAS: [u64; 8] = [
    OMEGA0, OMEGA1, OMEGA2, OMEGA3, OMEGA4, OMEGA5, OMEGA6, OMEGA7,
];

/// The inverses of [`OMEGAS`].
pub(super) const OMEGA_INVS: [u64; 8] = [
    OMEGA_INV0, OMEGA_INV1, OMEGA_INV2, OMEGA_INV3, OMEGA_INV4, OMEGA_INV5, OMEGA_INV6, OMEGA_INV7,
];

#[cfg(test)]
mod tests {
    use super::*;

    /// Fixed deterministic word sequence for calibration-free test vectors.
    /// Indexing it across a bounded range gives dense coverage without RNG
    /// state (and remains reproducible across codegen changes).
    fn fixed_word(index: u64, salt: u64) -> u64 {
        index
            .wrapping_mul(0x9E37_79B9_7F4A_7C15)
            .rotate_left(17)
            .wrapping_add(salt.wrapping_mul(0xC2B2_AE3D_27D4_EB4F))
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
        assert_eq!(P2F.to_bits(), 0x430f_fe00_0000_0008);
        assert_eq!(P3F.to_bits(), 0x430f_f8c0_0000_0008);
        assert_eq!(P4F.to_bits(), 0x430f_f890_0000_0008);
        assert_eq!(P5F.to_bits(), 0x430f_f6f8_0000_0008);
        assert_eq!(P6F.to_bits(), 0x430f_f668_0000_0008);
        assert_eq!(P7F.to_bits(), 0x430f_f608_0000_0008);
        assert_eq!(PINV2.to_bits(), 0x3cd0_0100_1001_000c);
        assert_eq!(PINV3.to_bits(), 0x3cd0_03a0_d26f_ad49);
        assert_eq!(PINV4.to_bits(), 0x3cd0_03b8_dd77_7941);
        assert_eq!(PINV5.to_bits(), 0x3cd0_0485_469d_2dd8);
        assert_eq!(PINV6.to_bits(), 0x3cd0_04cd_7097_8168);
        assert_eq!(PINV7.to_bits(), 0x3cd0_04fd_8dfc_fb8b);
    }

    /// The conservative quotient-error screen from the prime-selection
    /// notes (see the prime-selection notes above). For a prime `p` with
    /// `r = fl(1/p)`, `e = |fma(p, r, -1)|` and `N = bit_length(p^2)`, the
    /// reciprocal, product-rounding and quotient-rounding contributions to
    /// `q = round_ties_even(h * r)` sum up to the conservative residual
    /// bounds (`p`-multiples), for the two quotient-estimate domains:
    ///
    ///     |a*b| < 2p^2:  limit2 = 2*p*e + 2^(N-53)*r + 0.625
    ///     |a*b| < 4p^2:  limit4 = 4*p*e + 2^(N-52)*r + 0.750
    ///
    /// Every prime in the set must pass the screen (`limit2 < 0.99`,
    /// `limit4 < 1.49`) at the values pinned in the selection notes. A new
    /// candidate that misses the screen — as 261963 * 2^32 + 1 does, at
    /// 0.992634 — must not be adopted.
    #[test]
    fn test_reciprocal_error_screen() {
        fn screen(p: u64, pinv: f64) -> (f64, f64) {
            let pf = p as f64;
            let e = fused_mul_add(pf, pinv, -1.0).abs();
            let n = (u128::from(p) * u128::from(p)).leading_zeros();
            // bit_length(p^2) = 128 - leading_zeros, in [99, 100] here.
            let l2 = 2.0 * pf * e + 2f64.powi(75 - n as i32) * pinv + 0.625;
            let l4 = 4.0 * pf * e + 2f64.powi(76 - n as i32) * pinv + 0.750;
            (l2, l4)
        }
        // (prime, reciprocal constant, pinned limit2, pinned limit4).
        let cases: [(u64, f64, f64, f64); 8] = [
            (P0, PINV0, 0.888_414, 1.276_827),
            (P1, PINV1, 0.813_143, 1.126_287),
            (P2, PINV2, 0.751_007, 1.002_013),
            (P3, PINV3, 0.878_185, 1.256_370),
            (P4, PINV4, 0.910_755, 1.321_510),
            (P5, PINV5, 0.841_991, 1.183_982),
            (P6, PINV6, 0.771_077, 1.042_154),
            (P7, PINV7, 0.928_264, 1.356_527),
        ];
        for &(p, pinv, want2, want4) in &cases {
            let (limit2, limit4) = screen(p, pinv);
            assert!(limit2 < 0.99, "p={p}: limit2={limit2}");
            assert!(limit4 < 1.49, "p={p}: limit4={limit4}");
            assert!((limit2 - want2).abs() < 5e-6, "p={p}: limit2={limit2}");
            assert!((limit4 - want4).abs() < 5e-6, "p={p}: limit4={limit4}");
        }
        // The rejected candidate: document why it is not in the set.
        let rejected = 261_963u64 * (1u64 << 32) + 1;
        let (limit2, _) = screen(rejected, 1.0 / rejected as f64);
        assert!(limit2 > 0.99, "rejected candidate now passes: {limit2}");
        assert!((limit2 - 0.992_634).abs() < 5e-6, "limit2={limit2}");
    }

    #[test]
    fn test_modulus_accessors() {
        assert_eq!(Field::P0.modulus_u64(), P0);
        assert_eq!(Field::P1.modulus_u64(), P1);
        assert_eq!(Field::P2.modulus_u64(), P2);
        assert_eq!(Field::P3.modulus_u64(), P3);
        assert_eq!(Field::P4.modulus_u64(), P4);
        assert_eq!(Field::P5.modulus_u64(), P5);
        assert_eq!(Field::P6.modulus_u64(), P6);
        assert_eq!(Field::P7.modulus_u64(), P7);
        assert_eq!(Field::P0.modulus(), P0 as f64);
        assert_eq!(Field::P1.modulus(), P1 as f64);
    }

    #[test]
    fn test_mulmod_edge_values() {
        for field in FIELDS {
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
    fn test_mulmod_fixed_against_oracle() {
        for field in FIELDS {
            let p = field.modulus_u64();
            let hard = [
                0u64,
                1,
                2,
                p / 2,
                (p / 2) + 1,
                p - 3,
                p - 2,
                p - 1,
                1 << 32,
                (1 << 45) - 1,
                1 << 49,
            ];
            let check = |a: u64, b: u64| {
                let af = a as f64;
                let bf = b as f64;
                assert_eq!(field.mulmod(af, bf), oracle(field, a, b), "mulmod({a}, {b})");
                assert_eq!(
                    mulmod_libm(field, af, bf),
                    oracle(field, a, b),
                    "mulmod_libm({a}, {b})"
                );
            };
            for &a in &hard {
                for &b in &hard {
                    check(a, b);
                }
            }
            for i in 0..1024u64 {
                check(fixed_word(i, 0x601) % p, fixed_word(i + 1024, 0x602) % p);
            }
        }
    }

    #[test]
    fn test_biased_quotient_error() {
        // A legal P7 input whose quotient error exceeds 3/4. The residual
        // still needs at most one correction, in scalar and SIMD arithmetic.
        let (a, b) = (2_185_067_997_733_285u64, 1_077_030_365_156_679u64);
        let (af, bf) = (a as f64, b as f64);
        let q = fused_mul_add(af * bf, PINV7, INTEGER_ROUNDING_BIAS) - INTEGER_ROUNDING_BIAS;
        let p = P7 as i128;
        let err = (a as i128 * b as i128 - q as i128 * p).abs();
        assert!(4 * err > 3 * p && err < p);
        let expected = oracle(Field::P7, a, b);
        assert_eq!(Field::P7.mulmod(af, bf), expected);
        let lanes = Field::P7.mulmod_lanes(f64x8::splat(af), f64x8::splat(bf));
        assert_eq!(<[f64; 8]>::from(lanes), [expected; 8]);
    }

    #[test]
    fn test_mulmod_first_operand_two_p() {
        // The butterflies pass the biased difference `u - v + p`, so the
        // first operand may reach `2p - 1`. Check the budget closure (the
        // biased sum must stay below `2^53`) against the integer oracle,
        // including the `a = p` tie and the extremes.
        for field in FIELDS {
            let p = field.modulus_u64();
            let inputs = [0, 1, p - 1, p, p + 1, 2 * p - 3, 2 * p - 2, 2 * p - 1];
            let va = f64x8::from(inputs.map(|a| a as f64));
            let vb = f64x8::splat((p - 1) as f64);
            let got = <[f64; 8]>::from(field.mulmod_lanes(va, vb));
            assert_eq!(got, inputs.map(|a| oracle(field, a, p - 1)));
            for &a in &inputs {
                for &b in &[0u64, 1, p / 2, p - 1] {
                    assert_eq!(
                        field.mulmod(a as f64, b as f64),
                        oracle(field, a, b),
                        "mulmod({a}, {b}) boundary"
                    );
                    assert_eq!(
                        mulmod_libm(field, a as f64, b as f64),
                        oracle(field, a, b),
                        "mulmod_libm({a}, {b}) boundary"
                    );
                }
            }
        }
    }

    #[test]
    fn test_addmod_submod_edges() {
        for field in FIELDS {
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
        for field in FIELDS {
            let p = field.modulus_u64();
            let lanes = |salt: u64| -> [u64; 8] {
                [
                    0,
                    1,
                    2,
                    p / 2,
                    p - 1,
                    fixed_word(1, salt) % p,
                    fixed_word(2, salt) % p,
                    fixed_word(3, salt) % p,
                ]
            };
            for i in 0..64u64 {
                let salt = fixed_word(i, 0x99);
                let a_vals = lanes(salt);
                let b_vals = lanes(salt ^ 0x5a5a_a5a5_00ff_ff00);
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
