//! Modulus context and Montgomery-form values.

use crate::{
    arch::word::{DoubleWord, Word},
    buffer::Buffer,
    cmp,
    error::panic_different_rings,
    math::inv_mod_pow2,
    mul::{self, ss},
    primitive::{double_word, extend_word, shrink_dword, split_dword, DWORD_BITS, WORD_BITS_USIZE},
    repr::TypedReprRef,
    ubig::UBig,
};
use alloc::boxed::Box;
use core::ptr;
use num_modular::{Montgomery as NumMontgomery, Reducer};

/// Precomputed Montgomery constants for a fixed odd modulus.
///
/// This is the Montgomery analogue of [`ConstDivisor`](crate::fast_div::ConstDivisor):
/// it stores an odd modulus together with the values needed to perform fast modular
/// arithmetic in Montgomery form. Create it once with [`MontgomeryRepr::new`]
/// and use [`MontgomeryRepr::reduce`] to convert values into the ring.
///
/// The modulus **must be odd and greater than 1**; this is enforced at construction
/// time (Montgomery reduction requires `m^{-1} mod 2^WORD_BITS` to exist).
///
/// # Examples
///
/// ```
/// # use dashu_int::{monty::MontgomeryRepr, UBig};
/// let ring = MontgomeryRepr::new(UBig::from(10001u32));
/// let x = ring.reduce(12345);
/// let y = ring.reduce(67890);
/// assert_eq!((x * y).residue(), UBig::from(12345u32 * 67890u32 % 10001));
/// ```
#[derive(Clone, Debug)]
pub struct MontgomeryRepr(pub(crate) MontgomeryReprData);

#[derive(Clone, Debug)]
pub(crate) enum MontgomeryReprData {
    Single(MontgomerySingleRepr),
    Double(MontgomeryDoubleRepr),
    Large(MontgomeryLargeRepr),
}

/// Montgomery context for a single-word modulus (delegates to [`num_modular::Montgomery`]).
#[derive(Clone, Copy, Debug)]
pub(crate) struct MontgomerySingleRepr(pub(crate) NumMontgomery<Word>);

/// Montgomery context for a double-word modulus (delegates to [`num_modular::Montgomery`]).
#[derive(Clone, Copy, Debug)]
pub(crate) struct MontgomeryDoubleRepr(pub(crate) NumMontgomery<DoubleWord>);

/// Montgomery context for a multi-word modulus.
#[derive(Clone, Debug)]
pub(crate) struct MontgomeryLargeRepr {
    /// The odd modulus as little-endian words (no normalization shift).
    pub(crate) modulus: Box<[Word]>,
    /// `-m^{-1} mod 2^(2*WORD_BITS)`, the double-word Montgomery constant. The single-word
    /// constant is just its low word (see [`MontgomeryLargeRepr::n0_word`]); the fused REDC
    /// clears two words per iteration via the fused multiply-subtract kernel.
    pub(crate) n0_dword: DoubleWord,
    /// Negated inverse of the modulus mod B^4 (four words), for the fused
    /// REDC's four-word-quotient passes. Moduli shorter than four words are
    /// padded with zeros; their fused REDC never reads this value.
    pub(crate) n0_qword: [Word; 4],
    /// `-m^{-1} mod 2^(WORD_BITS * s)` as `s` words, the full-width Montgomery constant. The
    /// mul_low-based REDC path (`monty::mul::redc_mul_low_in_place`) uses it to cancel the low
    /// half of the product with one low-window multiplication instead of the per-limb loop.
    pub(crate) neg_mod_inv: Box<[Word]>,
    /// Cached forward spectra of the mul_low-based REDC's two fixed multipliers — the
    /// full-width constant and the modulus itself — packed by
    /// [`MontgomeryRepr::new_with_spectra`] (and only when the products dispatch to the
    /// transform kernels, i.e. the modulus is at or above `mul::threshold::ss`; otherwise,
    /// and for rings built with [`MontgomeryRepr::new`], both are `None`). Each reduction
    /// of a ring that carries them transforms only the varying sides.
    pub(crate) prepared_neg_mod_inv: Option<ss::PackedOperand>,
    pub(crate) prepared_modulus: Option<ss::PackedOperand>,
    /// `R^2 mod m` (where `R = 2^(WORD_BITS * s)`) — used to convert plain values into
    /// Montgomery form. The Montgomery form of 1 (`R mod m`) is derived from this on demand.
    pub(crate) r2_mod_m: Box<[Word]>,
}

/// A value in Montgomery form tied to a [`MontgomeryRepr`].
///
/// Analogous to [`Reduced`](crate::modular::Reduced), but stored in Montgomery form so
/// that multiplication uses Montgomery reduction instead of division. Values are kept
/// in the canonical range `[0, m)`.
///
/// Create one with [`MontgomeryRepr::reduce`].
pub struct Montgomery<'a>(MontgomeryInner<'a>);

pub(crate) enum MontgomeryInner<'a> {
    Single(Word, &'a MontgomerySingleRepr),
    Double(DoubleWord, &'a MontgomeryDoubleRepr),
    Large(MontgomeryLargeVal, &'a MontgomeryLargeRepr),
}

/// Multi-word value in Montgomery form. `self.0.len() == ring.modulus.len()`.
#[derive(Clone, PartialEq, Eq)]
pub(crate) struct MontgomeryLargeVal(pub(crate) Box<[Word]>);

impl MontgomeryRepr {
    /// Create a [`MontgomeryRepr`] for the given odd modulus `m`.
    ///
    /// The multi-word ring does **not** carry the packed spectra of the mul_low REDC's
    /// fixed multipliers; every reduction then transforms them per call. Use
    /// [`MontgomeryRepr::new_with_spectra`] to trade construction-time work and memory
    /// for cheaper reductions.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(10001u32));
    /// let x = ring.reduce(4321);
    /// assert_eq!(x.residue(), UBig::from(4321u32));
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if `m` is not odd or `m <= 1` (Montgomery reduction requires an odd modulus).
    pub fn new(m: UBig) -> Self {
        Self(montgomery_repr_data(m, false))
    }

    /// Like [`MontgomeryRepr::new`], but a multi-word ring additionally packs the forward
    /// spectra of the mul_low REDC's two fixed multipliers (the full-width Montgomery
    /// constant and the modulus) at construction — about `O(m)` words of extra memory
    /// (single- and double-word rings have no spectra and behave exactly like `new`).
    ///
    /// The spectra are prepared only when the products of the mul_low REDC dispatch to
    /// the transform kernels, i.e. the modulus is at or above the transform threshold
    /// (`mul::threshold::ss`); below that band the request is a no-op, since the packed
    /// data would never be read. On a ring that carries them, each reduction transforms
    /// only the varying sides.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig, Word};
    /// // A 256k-bit modulus: the packed spectra pay for themselves quickly.
    /// let m = (UBig::ONE << (4001 * Word::BITS as usize)) - UBig::from(9u32);
    /// let ring = MontgomeryRepr::new_with_spectra(m.clone());
    /// let x = ring.reduce(12345u32);
    /// assert_eq!(x.residue(), UBig::from(12345u32));
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if `m` is not odd or `m <= 1` (Montgomery reduction requires an odd modulus).
    pub fn new_with_spectra(m: UBig) -> Self {
        Self(montgomery_repr_data(m, true))
    }

    /// Get the inner data reference (for matching on the size class).
    #[inline]
    pub(crate) fn data(&self) -> &MontgomeryReprData {
        &self.0
    }
}

/// Build the Montgomery context of `m`, optionally preparing the multi-word ring's
/// packed spectra (see [`MontgomeryRepr::new_with_spectra`]).
fn montgomery_repr_data(m: UBig, with_spectra: bool) -> MontgomeryReprData {
    match m.repr() {
        TypedReprRef::RefSmall(dword) => {
            assert!(
                dword & 1 == 1 && dword > 1,
                "Montgomery modulus must be odd and greater than 1"
            );
            if let Some(word) = shrink_dword(dword) {
                MontgomeryReprData::Single(MontgomerySingleRepr(<NumMontgomery<Word> as Reducer<
                    Word,
                >>::new(&word)))
            } else {
                MontgomeryReprData::Double(MontgomeryDoubleRepr(
                    <NumMontgomery<DoubleWord> as Reducer<DoubleWord>>::new(&dword),
                ))
            }
        }
        TypedReprRef::RefLarge(words) => {
            assert!(words[0] & 1 == 1, "Montgomery modulus must be odd and greater than 1");
            MontgomeryReprData::Large(MontgomeryLargeRepr::new(m, with_spectra))
        }
    }
}

/// Low four words (a qword) of a four-by-four word product, comba. The column
/// sums run in `DoubleWord` (products of words never overflow it; the low and
/// high halves accumulate separately), so the shape is word-width agnostic.
#[inline]
pub(crate) fn mul_low_qword(a: &[Word; 4], b: &[Word; 4]) -> [Word; 4] {
    let mut out = [0 as Word; 4];
    let (mut lo_sum, mut hi_sum) = (0 as DoubleWord, 0 as DoubleWord);
    for c in 0..4usize {
        for i in 0..=c {
            let (lo, hi) = split_dword(extend_word(a[i]) * extend_word(b[c - i]));
            lo_sum += extend_word(lo);
            hi_sum += extend_word(hi);
        }
        let (word, carry) = split_dword(lo_sum);
        out[c] = word;
        lo_sum = hi_sum + extend_word(carry);
        hi_sum = 0;
    }
    out
}

impl MontgomeryLargeRepr {
    fn new(m: UBig, with_spectra: bool) -> Self {
        let words = m.as_words();
        let s = words.len();
        debug_assert!(s >= 3 && words[0] & 1 == 1);

        let modulus = Buffer::from(words).into_boxed_slice();
        let n0_dword = inv_mod_pow2(double_word(modulus[0], modulus[1]), DWORD_BITS).wrapping_neg();
        debug_assert_eq!(
            double_word(modulus[0], modulus[1])
                .wrapping_mul(n0_dword)
                .wrapping_add(1),
            0,
            "n0_dword is not the negated modular inverse of the modulus's low double word"
        );
        // R^2 mod m, computed once via UBig arithmetic.
        let r = UBig::ONE << (s * WORD_BITS_USIZE);
        let r2_mod_m = r.sqr() % &m;

        let neg_mod_inv = neg_inv_mod_pow2(&m);
        // Negated inverse mod B^4 for the fused REDC's four-word quotient passes:
        // the low four words of the full-width inverse. A modulus shorter than four
        // words never enters that loop, so its unused tail stays zero.
        let mut n0_qword = [0 as Word; 4];
        let qword_len = neg_mod_inv.len().min(4);
        n0_qword[..qword_len].copy_from_slice(&neg_mod_inv[..qword_len]);
        // On request, pack the spectra of the mul_low REDC's two fixed multipliers —
        // only where that REDC runs at all (the same predicate the reduction budget
        // and dispatch apply) and its products reach the SS engine.
        let (prepared_neg_mod_inv, prepared_modulus) =
            if with_spectra && mul::ss::packs(s) && s >= super::mul::threshold::redc_mul_low() {
                (
                    Some(ss::PackedOperand::pack(s, &neg_mod_inv)),
                    Some(ss::PackedOperand::pack(s, &modulus)),
                )
            } else {
                (None, None)
            };

        Self {
            modulus,
            n0_dword,
            n0_qword,
            neg_mod_inv,
            prepared_neg_mod_inv,
            prepared_modulus,
            r2_mod_m: to_exact_words(&r2_mod_m, s),
        }
    }

    /// The single-word Montgomery constant `-m^{-1} mod 2^WORD_BITS` (the low word of
    /// [`Self::n0_dword`]), used by the single-word REDC path.
    #[inline]
    pub(crate) fn n0_word(&self) -> Word {
        split_dword(self.n0_dword).0
    }
}

/// `-m^{-1} mod 2^(WORD_BITS * s)` for the `s`-word odd modulus `m`, the full-width
/// counterpart of the double-word constant. Hensel doubling from the double-word
/// inverse: each step lifts the inverse from `k` words to `min(2k, s)` words with
/// two truncated products at the precision it is consumed at. One-time work per ring.
fn neg_inv_mod_pow2(m: &UBig) -> Box<[Word]> {
    let words = m.as_words();
    let s = words.len();
    debug_assert!(s >= 3 && words[0] & 1 == 1);

    // x = m^{-1} mod B^2, the positive counterpart of the double-word constant.
    let inv2 = inv_mod_pow2(double_word(words[0], words[1]), DWORD_BITS);
    let (lo, hi) = split_dword(inv2);
    let mut x = UBig::from_words(&[lo, hi]);
    let mut k = 2usize;
    while k < s {
        let k2 = (2 * k).min(s);
        let b_k2 = UBig::ONE << (k2 * WORD_BITS_USIZE);
        let mask = &b_k2 - 1u8; // B^{k2} − 1
                                // With m·x = 1 + h·B^k, the lifted inverse x·(2 − m·x) satisfies
                                // m·x·(2 − m·x) = (1 + h·B^k)(1 − h·B^k) = 1 − h²·B^{2k}: correct modulo
                                // B^{min(2k, k2)} = B^{k2}. The factor (2 − m·x) must therefore be taken
                                // at the target precision — truncating it at the current precision keeps
                                // only the old correctness and never lifts.
        let t = (UBig::from_words(&words[..k2]) * &x) & &mask;
        let f = (&b_k2 + 2u8 - &t) & &mask;
        x = (&x * &f) & &mask;
        k = k2;
    }

    // m·(B^s − x) ≡ −m·x ≡ −1 (mod B^s). An inverse of an odd modulus is odd,
    // hence nonzero, so the subtraction is exact.
    let b_s = UBig::ONE << (s * WORD_BITS_USIZE);
    let neg_inv = &b_s - &x;
    debug_assert_eq!(
        (m * &neg_inv + UBig::ONE) % &b_s,
        UBig::ZERO,
        "the full-width Montgomery constant must satisfy m·c ≡ -1 (mod 2^(WORD_BITS * s))"
    );
    to_exact_words(&neg_inv, s)
}

/// Pack a `UBig` (which is `< m`, hence at most `s` words) into exactly `s` words.
pub(crate) fn to_exact_words(u: &UBig, s: usize) -> Box<[Word]> {
    let words = u.as_words();
    debug_assert!(words.len() <= s);
    let mut buffer = Buffer::allocate_exact(s);
    buffer.push_slice(words);
    buffer.push_zeros(s - words.len());
    buffer.into_boxed_slice()
}

impl<'a> Montgomery<'a> {
    /// Get representation.
    #[inline]
    pub(crate) fn repr(&self) -> &MontgomeryInner<'a> {
        &self.0
    }

    /// Get mutable representation.
    #[inline]
    pub(crate) fn repr_mut(&mut self) -> &mut MontgomeryInner<'a> {
        &mut self.0
    }

    #[inline]
    pub(crate) fn into_repr(self) -> MontgomeryInner<'a> {
        self.0
    }

    #[inline]
    pub(crate) const fn from_single(raw: Word, ring: &'a MontgomerySingleRepr) -> Self {
        Montgomery(MontgomeryInner::Single(raw, ring))
    }

    #[inline]
    pub(crate) const fn from_double(raw: DoubleWord, ring: &'a MontgomeryDoubleRepr) -> Self {
        Montgomery(MontgomeryInner::Double(raw, ring))
    }

    #[inline]
    pub(crate) fn from_large(raw: MontgomeryLargeVal, ring: &'a MontgomeryLargeRepr) -> Self {
        debug_assert!(raw.is_valid(ring));
        Montgomery(MontgomeryInner::Large(raw, ring))
    }

    #[inline]
    pub(crate) fn check_same_ring_single(lhs: &MontgomerySingleRepr, rhs: &MontgomerySingleRepr) {
        if !ptr::eq(lhs, rhs) {
            panic_different_rings();
        }
    }

    #[inline]
    pub(crate) fn check_same_ring_double(lhs: &MontgomeryDoubleRepr, rhs: &MontgomeryDoubleRepr) {
        if !ptr::eq(lhs, rhs) {
            panic_different_rings();
        }
    }

    #[inline]
    pub(crate) fn check_same_ring_large(lhs: &MontgomeryLargeRepr, rhs: &MontgomeryLargeRepr) {
        if !ptr::eq(lhs, rhs) {
            panic_different_rings();
        }
    }

    /// Panic if `self` and `other` are not from the same ring.
    #[inline]
    pub(crate) fn check_same_ring(&self, other: &Self) {
        match (self.repr(), other.repr()) {
            (MontgomeryInner::Single(_, ring0), MontgomeryInner::Single(_, ring1)) => {
                Montgomery::check_same_ring_single(ring0, ring1);
            }
            (MontgomeryInner::Double(_, ring0), MontgomeryInner::Double(_, ring1)) => {
                Montgomery::check_same_ring_double(ring0, ring1);
            }
            (MontgomeryInner::Large(_, ring0), MontgomeryInner::Large(_, ring1)) => {
                Montgomery::check_same_ring_large(ring0, ring1);
            }
            _ => panic_different_rings(),
        }
    }
}

impl MontgomeryLargeVal {
    /// The Montgomery form of 1, i.e. `R mod m`, derived on demand as `REDC(R^2 mod m)`.
    pub(crate) fn one(ring: &MontgomeryLargeRepr) -> Self {
        super::mul::one_large(ring)
    }

    #[inline]
    pub(crate) fn is_valid(&self, ring: &MontgomeryLargeRepr) -> bool {
        self.0.len() == ring.modulus.len() && cmp::cmp_same_len(&self.0, &ring.modulus).is_lt()
    }
}

impl Clone for Montgomery<'_> {
    #[inline]
    fn clone(&self) -> Self {
        Montgomery(self.0.clone())
    }
    #[inline]
    fn clone_from(&mut self, source: &Self) {
        self.0.clone_from(&source.0);
    }
}

impl Clone for MontgomeryInner<'_> {
    #[inline]
    fn clone(&self) -> Self {
        match self {
            MontgomeryInner::Single(raw, ring) => MontgomeryInner::Single(*raw, ring),
            MontgomeryInner::Double(raw, ring) => MontgomeryInner::Double(*raw, ring),
            MontgomeryInner::Large(raw, ring) => MontgomeryInner::Large(raw.clone(), ring),
        }
    }

    #[inline]
    fn clone_from(&mut self, source: &Self) {
        if let (MontgomeryInner::Large(raw, ring), MontgomeryInner::Large(src_raw, src_ring)) =
            (&mut *self, source)
        {
            *ring = src_ring;
            raw.0.clone_from(&src_raw.0);
        } else {
            *self = source.clone();
        }
    }
}

/// Equality within a ring.
///
/// # Panics
///
/// Panics if the two values are from different rings.
impl PartialEq for Montgomery<'_> {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        match (self.repr(), other.repr()) {
            (MontgomeryInner::Single(raw0, ring0), MontgomeryInner::Single(raw1, ring1)) => {
                Montgomery::check_same_ring_single(ring0, ring1);
                raw0.eq(raw1)
            }
            (MontgomeryInner::Double(raw0, ring0), MontgomeryInner::Double(raw1, ring1)) => {
                Montgomery::check_same_ring_double(ring0, ring1);
                raw0.eq(raw1)
            }
            (MontgomeryInner::Large(raw0, ring0), MontgomeryInner::Large(raw1, ring1)) => {
                Montgomery::check_same_ring_large(ring0, ring1);
                raw0.eq(raw1)
            }
            _ => panic_different_rings(),
        }
    }
}

impl Eq for Montgomery<'_> {}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_utils::schoolbook_mul;

    #[test]
    fn mul_low_qword_matches_schoolbook_fixed() {
        let max = Word::MAX;
        let patterns: [[Word; 4]; 5] = [
            [max; 4],
            [max, 0 as Word, max, 0 as Word],
            [0 as Word, max, 0 as Word, max],
            [(max / 3) << 1, max / 3, (max / 3) << 1, max / 3],
            [1 as Word, 2, 3, 4],
        ];
        for a in &patterns {
            for b in &patterns {
                let product = schoolbook_mul(a, b);
                assert_eq!(mul_low_qword(a, b)[..], product[..4], "a={a:?} b={b:?}");
            }
        }
    }
}
