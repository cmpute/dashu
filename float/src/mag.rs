//! The internal [`Mag`] type — a nonnegative magnitude bound, the radius of a [`Ball`](crate::ball::Ball).
//!
//! A `Mag` is a fixed-width normalized binary significand `man · 2^exp` plus the two sentinels
//! `0` and `+∞`, with the defining property that **every operation rounds away from zero** — a
//! `Mag` is a rigorous upper bound by construction, the single invariant the Ziv certification
//! rests on. It is the round-up magnitude-bound design popularized by ball arithmetic for
//! arbitrary precision real computation (as re-validated in the `dashu-ball` crate), reduced to
//! the subset float's error propagation needs and generalized from a fixed `u64` significand to
//! [`Word`] width so products stay native-width on every target.
//!
//! The type is shared (via a `#[doc(hidden)]` re-export from the crate root) with
//! `dashu-cmplx`, whose complex balls compose on top of these real ones — but it stays
//! permanently internal to this repository: excluded from the semver and stability guarantees,
//! never part of the documented API, and deliberately not shared with `dashu-ball`'s independent
//! `u64` Mag. Everything here is `core`-only — the crate builds without `std`.

use core::cmp::Ordering;

use dashu_int::{DoubleWord, IBig, Word};

use crate::repr::Repr;
use crate::utils::log2_base;

/// The smallest normalized significand: `2^(Word::BITS − 1)`. A `Mag` whose significand equals
/// this is an exact power of two.
const MAG_ONE_HALF: Word = 1 << (Word::BITS - 1);

/// A nonnegative magnitude bound (`mid ± rad`): `man · 2^(exp − Word::BITS)` with a
/// normalized significand (`man ∈ [2^(BITS−1), 2^BITS)`), plus the sentinels
/// `0` (`man == 0, exp == 0`) and `+∞` (`man == 0, exp == i128::MAX`).
///
/// The exponent field is deliberately **`i128`, wider than any representable [`Repr`]
/// exponent (`isize`)**: a radius never exceeds the value it bounds (`rad < ‖value‖` for
/// every fold here), so when the value fits the float format the radius must fit the Mag —
/// with an `isize` field the two ranges mismatched by a factor of `log₂10` and results in
/// `10^(2.8e18)..10^(9.2e18)` (e.g. `sinh_pi(3e18)`, finite and representable) saturated
/// their radius bookkeeping to `+∞` and dead-locked the Ziv loop.
///
/// `Copy` and allocation-free — radii flow through tight series loops by value.
#[derive(Clone, Copy, PartialEq, Eq)]
pub struct Mag {
    man: Word,
    exp: i128,
}

impl Mag {
    /// The magnitude `0`.
    pub const ZERO: Mag = Mag { man: 0, exp: 0 };

    /// The magnitude `+∞`.
    pub const INFINITY: Mag = Mag {
        man: 0,
        exp: i128::MAX,
    };

    /// The magnitude `1`.
    pub const ONE: Mag = Mag {
        man: MAG_ONE_HALF,
        exp: 1,
    };

    /// Returns `true` if this is the `0` sentinel.
    #[inline]
    pub const fn is_zero(&self) -> bool {
        self.man == 0 && self.exp == 0
    }

    /// Returns `true` if this is the `+∞` sentinel.
    #[inline]
    pub const fn is_infinite(&self) -> bool {
        self.man == 0 && self.exp != 0
    }

    /// Returns `true` if this is a sentinel (`0` or `+∞`), i.e. the significand is zero.
    #[inline]
    const fn is_special(&self) -> bool {
        self.man == 0
    }

    /// Assemble from an already-normalized significand and a stored exponent, mapping an
    /// exponent saturated to `i128::MAX` to `+∞`. Private: the normalization invariants
    /// (`man`'s top bit set, or `man == 0` selecting the `0`/`+∞` sentinel exponent) are
    /// the caller's to uphold — enforced by a debug assertion, which every construction
    /// path funnels through, so the crate's tests validate the invariant everywhere.
    #[inline]
    const fn new(man: Word, exp: i128) -> Mag {
        debug_assert!(
            man >= MAG_ONE_HALF || (man == 0 && (exp == 0 || exp == i128::MAX)),
            "Mag::new: significand must be normalized (top bit set) \
             or zero with the 0/+inf sentinel exponent"
        );
        if exp == i128::MAX {
            Mag::INFINITY
        } else {
            Mag { man, exp }
        }
    }

    /// Assemble from a significand that may exceed the `Word::BITS` width, rounding *up*
    /// (away from zero on the dropped bit) and bumping the exponent until it fits — at most
    /// twice, since one `+1` carry can push a maximally-rounded significand over the top
    /// again. Private like [`new`](Self::new): the inputs must keep the result inside the
    /// normalized range (`raw ≥ 2^(BITS−1)`).
    #[inline]
    const fn new_round_up(mut raw: DoubleWord, mut exp: i128) -> Mag {
        let top: DoubleWord = (1 as DoubleWord) << Word::BITS;
        while raw >= top {
            raw = (raw >> 1) + (raw & 1); // ceil(raw / 2)
            exp = exp.saturating_add(1);
        }
        Mag::new(raw as Word, exp)
    }

    // ========================================================================
    // Construction (all round up — a `Mag` is an upper bound)
    // ========================================================================

    /// The exact power of two `2^exp`; an exponent beyond the finite range saturates to
    /// `+∞` (a sound over-bound).
    const fn from_pow2(exp: isize) -> Mag {
        // value = 2^exp  ⇔  man = MAG_ONE_HALF, stored exp = exp + 1
        Mag::from_pow2_stored(exp.saturating_add(1) as i128)
    }

    /// The power-of-two constructor at the *stored* exponent (`value = 2^(e − 1)`).
    const fn from_pow2_stored(e: i128) -> Mag {
        Mag::new(MAG_ONE_HALF, e)
    }

    /// The magnitude `BASE^exp`, rounded up — the one-ulp source for the radius folding
    /// (`ulp_mag` in `ball.rs`). Exact for `BASE = 2`.
    pub(crate) fn from_base_pow<const B: Word>(exp: isize) -> Mag {
        if B == 2 {
            Mag::from_pow2(exp) // exact
        } else {
            Mag::ONE.scale_by_base_pow::<B>(exp, true)
        }
    }

    /// The smallest `Mag` bounding `x` from above. Every `Word` is represented exactly.
    pub(crate) fn from_word(x: Word) -> Mag {
        if x == 0 {
            Mag::ZERO
        } else {
            let n = Word::BITS - x.leading_zeros(); // significant bits in x
            Mag::new(x << (Word::BITS - n), n as i128)
        }
    }

    /// The smallest `Mag` bounding the magnitude of `n` from above (sign ignored), reading the
    /// top `Word::BITS` bits directly through [`IBig::as_sign_words`] — O(1), no allocation.
    pub(crate) fn from_int(n: &IBig) -> Mag {
        significand_bound(n, true)
    }

    /// The smallest `Mag` bounding the magnitude of the float `repr` from above
    /// (`|significand| · BASE^exponent`, sign ignored).
    pub fn from_repr<const B: Word>(repr: &Repr<B>) -> Mag {
        if repr.significand().is_zero() {
            // ±0 has magnitude 0; ±∞ exceeds every finite bound
            return if repr.is_infinite() {
                Mag::INFINITY
            } else {
                Mag::ZERO
            };
        }
        significand_bound(repr.significand(), true).scale_by_base_pow::<B>(repr.exponent(), true)
    }

    /// The largest `Mag` bounding the magnitude of `repr` from below — the twin used wherever a
    /// midpoint magnitude appears in a denominator. `±0` → `ZERO`; `±∞` → `INFINITY`.
    pub fn from_repr_lower<const B: Word>(repr: &Repr<B>) -> Mag {
        if repr.significand().is_zero() {
            return if repr.is_infinite() {
                Mag::INFINITY
            } else {
                Mag::ZERO
            };
        }
        significand_bound(repr.significand(), false).scale_by_base_pow::<B>(repr.exponent(), false)
    }

    // ========================================================================
    // Arithmetic — round up (the propagation direction)
    // ========================================================================

    /// `self + other`, rounded up. `+∞` propagates; `0` is the identity. The smaller
    /// addend's discarded bits are over-counted (`+1`); the significand is left up to one
    /// bit too large and collapsed by `new_round_up`.
    pub fn add(&self, other: &Mag) -> Mag {
        if self.is_zero() {
            return *other;
        }
        if other.is_zero() {
            return *self;
        }
        if self.is_infinite() || other.is_infinite() {
            return Mag::INFINITY;
        }
        let bits = Word::BITS as i128;
        let shift = self.exp.saturating_sub(other.exp);
        if shift >= bits {
            // `other` is below one ulp of `self`: round up to self + 1 ulp
            Mag::new_round_up(self.man as DoubleWord + 1, self.exp)
        } else if shift > 0 {
            let raw = self.man as DoubleWord + (other.man >> shift as u32) as DoubleWord + 1;
            Mag::new_round_up(raw, self.exp)
        } else if shift == 0 {
            Mag::new_round_up(self.man as DoubleWord + other.man as DoubleWord, self.exp)
        } else if shift <= -bits {
            Mag::new_round_up(other.man as DoubleWord + 1, other.exp)
        } else {
            let raw = other.man as DoubleWord + (self.man >> (-shift) as u32) as DoubleWord + 1;
            Mag::new_round_up(raw, other.exp)
        }
    }

    /// `self · other`, rounded up. `0 · ∞ = 0` — a zero bound times anything is still a zero
    /// bound; the radius-propagation formulas rely on this.
    pub fn mul(&self, other: &Mag) -> Mag {
        if self.is_zero() || other.is_zero() {
            Mag::ZERO
        } else if self.is_infinite() || other.is_infinite() {
            Mag::INFINITY
        } else {
            let prod = (self.man as DoubleWord) * (other.man as DoubleWord);
            // (prod >> BITS) ≤ 2^BITS − 2, so the +1 round-up never overflows the Word
            let man = ((prod >> Word::BITS) + 1) as Word;
            finish_fixmul(man, self.exp.saturating_add(other.exp))
        }
    }

    /// `self / other`, rounded up. Division by `0` yields `+∞`.
    pub fn div(&self, other: &Mag) -> Mag {
        if self.is_special() || other.is_special() {
            if other.is_zero() || self.is_infinite() {
                Mag::INFINITY
            } else {
                Mag::ZERO
            }
        } else {
            let q = (((self.man as DoubleWord) << Word::BITS) / (other.man as DoubleWord)) + 1;
            Mag::new_round_up(q, self.exp.saturating_sub(other.exp))
        }
    }

    /// `self · 2`, exact; sentinels pass through unchanged. A normalized significand never
    /// renormalizes on a single doubling, so this is a bare exponent bump — `#[inline]` so
    /// the ×2 cross-terms of the propagation folds fold into the caller's arithmetic (a
    /// non-inlined cross-crate call would cost more than the doubling itself).
    #[inline]
    pub const fn mul2(&self) -> Mag {
        if self.is_special() {
            *self
        } else {
            Mag::new(self.man, self.exp.saturating_add(1))
        }
    }

    /// `self / 2`, exact; sentinels pass through unchanged. The twin of
    /// [`mul2`](Self::mul2): halving the *value* is a bare exponent decrement on the
    /// normalized significand. `#[inline]` like `mul2` — the half-ulp ε of the ball
    /// unpacker sits on the same hot radius path.
    #[inline]
    pub const fn half(&self) -> Mag {
        if self.is_special() {
            *self
        } else {
            Mag::new(self.man, self.exp.saturating_sub(1))
        }
    }

    /// `self · 2^e`, exact; sentinels pass through unchanged. The exponent is taken at the
    /// internal `i128` width — the fold helpers (`from_repr`'s base scaling, `ulp_mag`,
    /// `Ball::shift`) work at exponent scales past `isize`. For the ×2 cross-terms prefer
    /// [`mul2`](Self::mul2).
    pub(crate) fn mul_pow2(&self, e: i128) -> Mag {
        if self.is_special() {
            *self
        } else {
            Mag::new(self.man, self.exp.saturating_add(e))
        }
    }

    /// `self^(2^j)`, rounded up (j squarings) — sentinels pass through `mul` unchanged.
    /// Private: only [`Mag::exp_upper`] chains powers, always via a power-of-two exponent.
    fn pow_pow2(&self, j: usize) -> Mag {
        let mut y = *self;
        for _ in 0..j {
            y = y.mul(&y);
        }
        y
    }

    // ========================================================================
    // Round-DOWN twins (lower bounds; used by radius-propagation denominators)
    // ========================================================================

    /// A lower bound on `max(0, self − other)`, floored at `0`. A minuend below the
    /// subtrahend's exponent floors at `0`.
    pub fn sub_down(&self, other: &Mag) -> Mag {
        if other.is_zero() {
            return *self;
        }
        if self.is_zero() || other.is_infinite() {
            return Mag::ZERO;
        }
        if self.is_infinite() {
            return Mag::INFINITY;
        }
        let bits = Word::BITS as i128;
        if self.exp < other.exp {
            return Mag::ZERO;
        }
        let shift = self.exp.saturating_sub(other.exp);
        if shift == 0 {
            if self.man <= other.man {
                return Mag::ZERO;
            }
            from_double_truncated((self.man - other.man) as DoubleWord)
                .mul_pow2(self.exp.saturating_sub(bits))
        } else if shift >= bits {
            // `other` is below one ulp of `self` (exp > other.exp, so `self` strictly
            // dominates): a lower bound is `self` with its last significand bit cleared.
            from_double_truncated((self.man - 1) as DoubleWord)
                .mul_pow2(self.exp.saturating_sub(bits))
        } else {
            // shift ∈ [1, BITS); the exact difference fits in a DoubleWord
            let d = ((self.man as DoubleWord) << shift as u32) - (other.man as DoubleWord);
            from_double_truncated(d).mul_pow2(other.exp.saturating_sub(bits))
        }
    }

    /// A lower bound on `self · other`.
    pub fn mul_down(&self, other: &Mag) -> Mag {
        if self.is_zero() || other.is_zero() {
            Mag::ZERO
        } else if self.is_infinite() || other.is_infinite() {
            Mag::INFINITY
        } else {
            let prod = (self.man as DoubleWord) * (other.man as DoubleWord);
            let man = (prod >> Word::BITS) as Word; // floor — no +1
            finish_fixmul(man, self.exp.saturating_add(other.exp))
        }
    }

    // ========================================================================
    // The one transcendental bound float needs: exp
    // ========================================================================

    /// An upper bound on `e^self` (`self ≥ 0`), by halve-then-pow: for `v = self · 2⁻ʲ ∈ (0, 1)`,
    /// `e^t ≤ 1 + 2t` on `[0, 1]` (the difference `1 + 2t − e^t` is nonnegative there — it is `0`
    /// at `t = 0` and peaks at `2·ln 2 − 1 > 0` in between), so
    /// `e^self ≤ (1 + 2v)^(2ʲ)`, evaluated with `j` round-up squarings. `j` is the top-bit
    /// position, capped so `2ʲ` fits a `usize`; beyond the cap any finite radius is dwarfed, so
    /// `+∞` (always sound) is returned. Integer-only — no libm, `core`-clean.
    pub fn exp_upper(&self) -> Mag {
        if self.is_zero() {
            return Mag::ONE; // e^0 = 1 exactly
        }
        if self.is_infinite() {
            return Mag::INFINITY;
        }
        // value ∈ [2^(exp−1), 2^exp): j = max(exp, 0) brings v into (0, 1)
        if self.exp >= usize::BITS as i128 {
            return Mag::INFINITY;
        }
        let j = self.exp.max(0);
        let v = self.mul_pow2(-j);
        Mag::ONE.add(&v.mul2()).pow_pow2(j as usize)
    }

    // ========================================================================
    // Base-aware boundary helpers (from_repr's exponent arm and the Ziv radius export)
    // ========================================================================

    /// `self · BASE^e`, rounded in the requested direction. Base awareness exists only here —
    /// between `Mag`s a radius is a real magnitude, base-free. `BASE = 2` scales exactly. For
    /// any other base the scaling goes through the fixed-point `log₂ BASE` floor from
    /// [`log2_base`], shifted one fixed-point ulp when that is the sound side (see the
    /// selection below).
    fn scale_by_base_pow<const B: Word>(&self, e: isize, round_up: bool) -> Mag {
        if e == 0 || self.is_special() {
            return *self;
        }
        if B == 2 {
            return self.mul_pow2(e as i128);
        }
        // `⌈e·log₂BASE⌉` / `⌊e·log₂BASE⌋` — the ratio is a fixed-point constant bracketing
        // the true log₂ from either side, so the scale is tight to a fraction of a bit for
        // any `e` in the `isize` range, with no `BASE^|e|` power ever built.
        let (l, fb) = log2_base::<B>();
        // The sound side flips with the sign of `e`: a coefficient above the true log₂ bounds
        // the product from above only for `e ≥ 0`, one below only for `e < 0`.
        let ratio: i128 = if round_up == (e >= 0) {
            (l + 1) as i128
        } else {
            l as i128
        };
        let k = div_scaled(e, ratio, fb, round_up);
        self.mul_pow2(k)
    }

    /// The radius as a `Repr`: a **sound upper bound** is all the Ziv containment test needs.
    /// `0` → `+0`; `+∞` → `+∞`. For `BASE = 2` the value `man · 2^(exp − BITS)` is an exact
    /// `Repr`. For any other base the radius is rounded outward to a base power *keeping the
    /// significand* (`man · BASE^k`): `k = ⌈(exp − BITS)·log_B 2⌉` bounds the `2^(exp−BITS)`
    /// factor from above, and the ≤ `Word::BITS`-bit `man` rides along instead of being
    /// dropped — the export stays within one rounding step of the true radius (≤ `BASE`×)
    /// instead of up to `BASE × 2^BITS / man`×.
    pub(crate) fn to_repr<const B: Word>(self) -> Repr<B> {
        if self.is_zero() {
            return Repr::zero();
        }
        if self.is_infinite() {
            return Repr::infinity();
        }
        // finite nonzero: value < 2^exp (man < 2^BITS) and ≥ 2^(exp−1).
        // An exponent outside the `Repr` range has no finite export — `+∞` is the sound
        // over-bound there (a radius above every representable value bounds them all).
        const EXP_LIMIT: i128 = isize::MAX as i128 - 1;
        if B == 2 {
            let e = self.exp.saturating_sub(Word::BITS as i128);
            if e.abs() > EXP_LIMIT {
                return Repr::infinity();
            }
            Repr::new(IBig::from(self.man), e as isize)
        } else {
            // `2^(exp−BITS) ≤ B^k` ⇔ `k ≥ (exp−BITS)·log_B 2` — the reciprocal direction of
            // [`log2_base`], so this is a *division* by the bracketing ratio (multiplying by
            // it would scale by `log₂ B`, not `log_B 2`). The divisor is picked per sign so
            // the ceil lands on the sound side (`log_B 2 ≤ true` for `a ≥ 0`, `≥ true` for
            // `a < 0`).
            let (l, fb) = log2_base::<B>();
            let a = self.exp.saturating_sub(Word::BITS as i128);
            if a.abs() > i128::MAX >> (fb + 1) {
                // keeps `a * 2^fb` inside `i128`
                return Repr::infinity();
            }
            let den: i128 = if a >= 0 { l as i128 } else { l as i128 + 1 };
            let scaled = a * (1i128 << fb);
            let q = scaled.div_euclid(den);
            let k = if scaled.rem_euclid(den) != 0 {
                q + 1
            } else {
                q
            };
            if k.abs() > EXP_LIMIT {
                return Repr::infinity();
            }
            Repr::new(IBig::from(self.man), k as isize)
        }
    }
}

// ============================================================================
// Internal helpers
// ============================================================================

/// Finish a fixmul (`(prod >> BITS) ± 1`): if the significand dropped below the normalized
/// range, shift it left once (value-preserving) and decrease the exponent.
#[inline]
fn finish_fixmul(mut man: Word, mut exp: i128) -> Mag {
    if man < MAG_ONE_HALF {
        man <<= 1;
        exp = exp.saturating_sub(1);
    }
    Mag::new(man, exp)
}

/// Encode a double-word magnitude into a normalized `Mag`, truncating any bits dropped
/// below the `Word::BITS` width (a lower bound of the input).
fn from_double_truncated(x: DoubleWord) -> Mag {
    if x == 0 {
        return Mag::ZERO;
    }
    if (x >> Word::BITS) == 0 {
        return Mag::from_word(x as Word);
    }
    // x ∈ [2^BITS, 2^(2·BITS)): keep the top `Word::BITS` significant bits
    let n = 2 * Word::BITS - x.leading_zeros();
    let shift = n - Word::BITS;
    Mag::new((x >> shift) as Word, n as i128)
}

/// The O(1) significand magnitude bound: take the top `Word::BITS` bits directly from the
/// little-endian word buffer, rounding up (or truncating, for the lower twin). The top bits
/// always lie within the top two words, and the right-shift that extracts them is exactly the
/// top word's leading-zero count (`hi ≠ 0`, so `shift ∈ [1, Word::BITS]` — when `hi` fills its
/// word the shift drops the whole second word, which is then the `has_low` payload). The
/// unconditional `+1` costs at most one Mag-ulp and is what makes `from_repr` allocation-free.
fn significand_bound(sig: &IBig, round_up: bool) -> Mag {
    let (_, words) = sig.as_sign_words();
    let len = words.len();
    if len == 0 {
        return Mag::ZERO;
    }
    if len == 1 {
        return Mag::from_word(words[0]);
    }
    let bits = Word::BITS as usize;
    let hi = words[len - 1];
    let next = words[len - 2];
    let bit_len = (len - 1) * bits + (bits - hi.leading_zeros() as usize);
    let shift = bits - hi.leading_zeros() as usize; // ∈ [1, bits]
    let combined = ((hi as DoubleWord) << bits) | (next as DoubleWord);
    let top = (combined >> shift) as Word; // the top `bits` significant bits
    let has_low = (combined & (((1 as DoubleWord) << shift) - 1)) != 0
        || words[..len - 2].iter().any(|&w| w != 0);
    let mm = (top as DoubleWord) + ((has_low && round_up) as DoubleWord);
    if (mm >> bits) != 0 {
        // +1 carried into the top bit: collapse to ONE_HALF, exponent up one more
        Mag::new(MAG_ONE_HALF, bit_len as i128 + 1)
    } else {
        Mag::new(mm as Word, bit_len as i128)
    }
}

/// `⌈a·ratio/2^frac_bits⌉` (`up`) or `⌊a·ratio/2^frac_bits⌋`, with `ratio` a `2^-frac_bits`
/// fixed-point constant. Which side of the [`log2_base`] bracket is the *sound* `ratio`
/// depends on the rounding direction **and** the sign of `a` — the caller picks it.
///
/// The fraction width is what makes this sound at exponent scale. A small rational (`28/93`,
/// `30102/100000`, `3322/1000`, `33218/10000`) errs by ~5·10⁻⁵ *relative* — and that error
/// multiplies the exponent. For the ~10¹⁴-range exponent of a huge argument it overshot the
/// outward power of ten by `10^1.2e10`: a radius that loose is worse than useless, since the
/// Ziv containment test then tried to align that gap and died on an out-of-memory allocation
/// (plain `exp(1.9e14)`, and every transcendental built on it).
///
/// `frac_bits` is capped so the ratio stays below `2^62`: with `|a| ≤ 2^63` the product
/// `a · ratio` still fits `i128`.
fn div_scaled(a: isize, ratio: i128, frac_bits: u32, up: bool) -> i128 {
    let den = 1i128 << frac_bits;
    let scaled = (a as i128) * ratio;
    let (q, r) = (scaled.div_euclid(den), scaled.rem_euclid(den));
    if up && r != 0 {
        q + 1
    } else {
        q
    }
}

// ============================================================================
// Ordering — Mag is genuinely totally ordered
// ============================================================================

impl PartialOrd for Mag {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Mag {
    fn cmp(&self, other: &Self) -> Ordering {
        if self.man == other.man && self.exp == other.exp {
            return Ordering::Equal;
        }
        // sentinels (at most one side is special, since equality was ruled out)
        if self.is_zero() {
            return Ordering::Less;
        }
        if other.is_zero() {
            return Ordering::Greater;
        }
        if self.is_infinite() {
            return Ordering::Greater;
        }
        if other.is_infinite() {
            return Ordering::Less;
        }
        // both finite nonzero: compare by exponent, then significand
        match self.exp.cmp(&other.exp) {
            Ordering::Equal => self.man.cmp(&other.man),
            ord => ord,
        }
    }
}

impl core::fmt::Debug for Mag {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        if self.is_zero() {
            write!(f, "Mag(0)")
        } else if self.is_infinite() {
            write!(f, "Mag(inf)")
        } else {
            write!(f, "Mag({} * 2^{})", self.man, self.exp.saturating_sub(Word::BITS as i128))
        }
    }
}

#[cfg(test)]
mod tests;
