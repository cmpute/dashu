//! Public interface for creating a constant divisor.

use core::{
    fmt::{Display, Formatter},
    mem,
    ops::{Div, DivAssign, Rem, RemAssign},
};
use dashu_base::{DivRem, DivRemAssign};
use num_modular::{DivExact, DivExactAssign, PreMulInv2by1, PreMulInv3by2};

use crate::{
    arch::word::{DoubleWord, Word},
    buffer::Buffer,
    div,
    div::barrett,
    error::panic_divide_by_0,
    helper_macros::debug_assert_zero,
    math::{shl_dword, FastDivideNormalized2},
    memory::MemoryAllocation,
    mul,
    primitive::{double_word, extend_word, shrink_dword, split_dword},
    repr::Repr,
    repr::TypedRepr,
    shift,
    ubig::UBig,
    IBig,
};
use alloc::boxed::Box;

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct ConstSingleDivisor(pub(crate) PreMulInv2by1<Word>);

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct ConstDoubleDivisor(pub(crate) PreMulInv3by2<Word, DoubleWord>);

#[derive(Clone, Debug)]
pub(crate) struct ConstLargeDivisor {
    pub(crate) normalized_divisor: Box<[Word]>,
    pub(crate) shift: u32,
    pub(crate) fast_div_top: FastDivideNormalized2,
    /// The low words of `floor(B² / (divisor + 1))` for the normalized divisor (see
    /// `div::preinv`), precomputed to reduce dividends much longer than the divisor.
    /// `None` unless explicitly requested at construction.
    pub(crate) preinverse: Option<Box<[Word]>>,
    /// Cached forward spectra of the block kernel's two fixed multipliers — the
    /// divisor (the residual step) and the reciprocal's top words (the estimate step).
    /// `Some` once the per-block products dispatch to the transform kernels; each
    /// reduction then constructs a per-call view instead of re-transforming them.
    /// `None` below that band, where they would never be read.
    pub(crate) prepared_d: Option<mul::ss::PackedOperand>,
    pub(crate) prepared_dinv: Option<mul::ss::PackedOperand>,
    /// A quotient-sized reciprocal of the normalized divisor (`div::barrett`), for
    /// reducing dividends of any length through blocks against it. `None` unless
    /// explicitly requested at construction.
    pub(crate) barrett: Option<Box<barrett::PreparedDivisor>>,
}

impl PartialEq for ConstLargeDivisor {
    /// Value equality: the cached preinverse, the packed spectra and the prepared
    /// reciprocal are all derived from the normalized divisor and do not take part.
    fn eq(&self, other: &Self) -> bool {
        self.normalized_divisor == other.normalized_divisor && self.shift == other.shift
    }
}

impl Eq for ConstLargeDivisor {}

impl ConstSingleDivisor {
    /// Create a single word const divisor
    #[inline]
    pub const fn new(n: Word) -> Self {
        debug_assert!(n != 0);
        Self(PreMulInv2by1::<Word>::new(n))
    }

    /// Get the original (unnormalized) divisor
    #[inline]
    pub const fn divisor(&self) -> Word {
        self.0.divisor() >> self.0.shift()
    }

    #[inline]
    pub const fn normalized_divisor(&self) -> Word {
        self.0.divisor()
    }
    pub const fn shift(&self) -> u32 {
        self.0.shift()
    }

    /// Calculate (word << self.shift) % self
    #[inline]
    pub const fn rem_word(&self, word: Word) -> Word {
        if self.0.shift() == 0 {
            self.0.divider().div_rem_1by1(word).1
        } else {
            self.0
                .divider()
                .div_rem_2by1(extend_word(word) << self.0.shift())
                .1
        }
    }

    /// Calculate (dword << self.shift) % self
    #[inline]
    pub const fn rem_dword(&self, dword: DoubleWord) -> Word {
        if self.0.shift() == 0 {
            // The 2-by-1 division requires the high word to be less than the divisor. The
            // divisor has its top bit set, so one conditional subtraction reduces it.
            let (lo, hi) = split_dword(dword);
            let divisor = self.0.divisor();
            let hi = if hi >= divisor { hi - divisor } else { hi };
            self.0.divider().div_rem_2by1(double_word(lo, hi)).1
        } else {
            let (n0, n1, n2) = shl_dword(dword, self.0.shift());
            let (_, r1) = self.0.divider().div_rem_2by1(double_word(n1, n2));
            self.0.divider().div_rem_2by1(double_word(n0, r1)).1
        }
    }

    /// Calculate (words << self.shift) % self
    pub fn rem_large(&self, words: &[Word]) -> Word {
        let mut rem = div::fast_rem_by_normalized_word(words, *self.0.divider());
        if self.0.shift() != 0 {
            rem = self
                .0
                .divider()
                .div_rem_2by1(extend_word(rem) << self.0.shift())
                .1
        }
        rem
    }
}

impl ConstDoubleDivisor {
    /// Create a double word const divisor
    #[inline]
    pub const fn new(n: DoubleWord) -> Self {
        debug_assert!(n > Word::MAX as DoubleWord);
        Self(PreMulInv3by2::<Word, DoubleWord>::new(n))
    }

    /// Get the original (unnormalized) divisor
    #[inline]
    pub const fn divisor(&self) -> DoubleWord {
        self.0.divisor() >> self.0.shift()
    }

    #[inline]
    pub const fn normalized_divisor(&self) -> DoubleWord {
        self.0.divisor()
    }
    pub const fn shift(&self) -> u32 {
        self.0.shift()
    }

    /// Calculate (dword << self.shift) % self
    #[inline]
    pub const fn rem_dword(&self, dword: DoubleWord) -> DoubleWord {
        if self.0.shift() == 0 {
            self.0.divider().div_rem_2by2(dword).1
        } else {
            let (n0, n1, n2) = shl_dword(dword, self.0.shift());
            self.0.divider().div_rem_3by2(n0, double_word(n1, n2)).1
        }
    }

    /// Calculate (words << self.shift) % self
    pub fn rem_large(&self, words: &[Word]) -> DoubleWord {
        let mut rem = div::fast_rem_by_normalized_dword(words, *self.0.divider());
        if self.0.shift() != 0 {
            let (r0, r1, r2) = shl_dword(rem, self.0.shift());
            rem = self.0.divider().div_rem_3by2(r0, double_word(r1, r2)).1
        }
        rem
    }
}

impl ConstLargeDivisor {
    /// Create a const divisor with multiple words
    pub fn new(mut n: Buffer) -> Self {
        let (shift, fast_div_top) = crate::div::normalize(&mut n);
        Self {
            normalized_divisor: n.into_boxed_slice(),
            shift,
            fast_div_top,
            preinverse: None,
            prepared_d: None,
            prepared_dinv: None,
            barrett: None,
        }
    }

    /// Create a const divisor with multiple words, precomputing a truncated
    /// reciprocal for faster divisions of longer dividends.
    ///
    /// For divisors of at least [`div::threshold::barrett_prepare`] words the
    /// reciprocal is the quotient-sized kind of `div::barrett`: a reduction
    /// of any longer dividend runs in blocks of the divisor's length against
    /// it, winning from the first use (from 1.5 times faster than the plain
    /// divisor at twice the length to 2.2 times at 32 times, for a 4040-word
    /// divisor). Below that, the divisor-sized kind of `div::preinv` is
    /// prepared (engaged from twice the length up). Either kind repays its
    /// construction — one regular division — within a few reductions, and
    /// dividends no longer than the divisor keep the regular division
    /// kernels.
    pub fn new_with_full_preinv(mut n: Buffer) -> Self {
        let (shift, fast_div_top) = crate::div::normalize(&mut n);
        let normalized_divisor = n.into_boxed_slice();
        if normalized_divisor.len() >= div::threshold::barrett_prepare() {
            let barrett =
                Some(Box::new(barrett::PreparedDivisor::new_for_any_length(&normalized_divisor)));
            Self {
                normalized_divisor,
                shift,
                fast_div_top,
                preinverse: None,
                prepared_d: None,
                prepared_dinv: None,
                barrett,
            }
        } else {
            let preinverse = Some(div::preinv::compute_preinverse(&normalized_divisor));
            let (prepared_d, prepared_dinv) =
                Self::pack_multipliers(&normalized_divisor, preinverse.as_deref().unwrap_or(&[]));
            Self {
                normalized_divisor,
                shift,
                fast_div_top,
                preinverse,
                prepared_d,
                prepared_dinv,
                barrett: None,
            }
        }
    }

    /// Pack the block kernel's two fixed multipliers once the per-block products
    /// dispatch to the transform kernels — the same engagement the kernel's own
    /// per-call preparation used to apply (the divisor against varying sides of
    /// `n + 1` words, the reciprocal's top `k = n − n/4` words against `k`-word
    /// sides).
    fn pack_multipliers(
        divisor: &[Word],
        preinverse: &[Word],
    ) -> (Option<mul::ss::PackedOperand>, Option<mul::ss::PackedOperand>) {
        let n = divisor.len();
        // Pack only where the per-block products reach the SS engine: from
        // just above its threshold (`ss::packs`; the cut is strict, and
        // packing at the boundary would force transform scratch the windowed
        // kernels' budgets do not reserve).
        if !mul::ss::packs(n) {
            return (None, None);
        }
        let l = n / 4;
        let k = n - l;
        let prepared_d = Some(mul::ss::PackedOperand::pack(n + 1, divisor));
        let prepared_dinv = mul::ss::packs(k)
            // The exact block multiplies the reciprocal's TOP k words.
            .then(|| mul::ss::PackedOperand::pack(k, &preinverse[l..]));
        (prepared_d, prepared_dinv)
    }

    /// Get the original (unnormalized) divisor
    pub fn divisor(&self) -> Buffer {
        let mut buffer = Buffer::from(self.normalized_divisor.as_ref());
        debug_assert_zero!(shift::shr_in_place(&mut buffer, self.shift));
        buffer
    }

    /// Divide the shifted `words` in place by the normalized divisor, dispatching
    /// to the quotient-sized reciprocal when prepared, then to the preinverse block
    /// kernel when the reciprocal is available and the dividend spans at least two
    /// blocks.
    ///
    /// Afterwards `words = [words % d, words / d]` for the normalized divisor. Returns
    /// carry in the quotient.
    fn div_rem_shifted_in_place(&self, words: &mut [Word]) -> bool {
        let modulus = &self.normalized_divisor;
        if words.len() > modulus.len() {
            if let Some(prepared) = &self.barrett {
                let mut allocation =
                    MemoryAllocation::new(prepared.memory_requirement_for(words.len()));
                return barrett::div_rem_shifted_in_place(
                    words,
                    prepared,
                    &mut allocation.memory(),
                );
            }
        }
        let preinverse = self
            .preinverse
            .as_deref()
            .filter(|_| div::preinv::is_applicable(words.len(), modulus.len()));
        match preinverse {
            Some(preinv) => {
                let multipliers = div::preinv::PreparedMultipliers {
                    d: self.prepared_d.as_ref().map(|packed| packed.prepared()),
                    dinv: self.prepared_dinv.as_ref().map(|packed| packed.prepared()),
                };
                let mut allocation = MemoryAllocation::new(div::preinv::memory_requirement_exact(
                    words.len(),
                    modulus.len(),
                ));
                div::preinv::div_rem_in_place(
                    words,
                    modulus,
                    preinv,
                    self.fast_div_top,
                    &multipliers,
                    &mut allocation.memory(),
                )
            }
            None => {
                let mut allocation = MemoryAllocation::new(div::memory_requirement_exact(
                    words.len(),
                    modulus.len(),
                ));
                div::div_rem_in_place(words, modulus, self.fast_div_top, &mut allocation.memory())
            }
        }
    }

    /// Divide the unshifted `words` in place by the normalized divisor, dispatching
    /// to the quotient-sized reciprocal when prepared, then to the preinverse block
    /// kernel when the reciprocal is available and the dividend spans at least two
    /// blocks.
    ///
    /// Afterwards `words = [words % d, words / d]` for the normalized divisor; shift the
    /// bottom words back down by `self.shift` to recover the true remainder. Returns the
    /// carry in the quotient (to be pushed as an extra quotient word).
    fn div_rem_unshifted_in_place(&self, words: &mut [Word]) -> Word {
        let modulus = &self.normalized_divisor;
        if words.len() > modulus.len() {
            if let Some(prepared) = &self.barrett {
                let lhs_carry = shift::shl_in_place(words, self.shift);
                let mut q_top = if lhs_carry > 0 {
                    div::div_rem_highest_word(lhs_carry, words, modulus, self.fast_div_top)
                } else {
                    0
                };
                let mut allocation =
                    MemoryAllocation::new(prepared.memory_requirement_for(words.len()));
                q_top +=
                    barrett::div_rem_shifted_in_place(words, prepared, &mut allocation.memory())
                        as Word;
                return q_top;
            }
        }
        let preinverse = self
            .preinverse
            .as_deref()
            .filter(|_| div::preinv::is_applicable(words.len(), modulus.len()));
        match preinverse {
            Some(preinv) => {
                let multipliers = div::preinv::PreparedMultipliers {
                    d: self.prepared_d.as_ref().map(|packed| packed.prepared()),
                    dinv: self.prepared_dinv.as_ref().map(|packed| packed.prepared()),
                };
                let mut allocation = MemoryAllocation::new(div::preinv::memory_requirement_exact(
                    words.len(),
                    modulus.len(),
                ));
                div::preinv::div_rem_unshifted_in_place(
                    words,
                    modulus,
                    self.shift,
                    preinv,
                    self.fast_div_top,
                    &multipliers,
                    &mut allocation.memory(),
                )
            }
            None => {
                let mut allocation = MemoryAllocation::new(div::memory_requirement_exact(
                    words.len(),
                    modulus.len(),
                ));
                div::div_rem_unshifted_in_place(
                    words,
                    modulus,
                    self.shift,
                    self.fast_div_top,
                    &mut allocation.memory(),
                )
            }
        }
    }

    /// Calculate (words << self.shift) % self
    #[inline]
    pub fn rem_large(&self, mut words: Buffer) -> Buffer {
        // shift
        let carry = shift::shl_in_place(&mut words, self.shift);
        words.push_resizing(carry);

        // reduce
        let modulus_len = self.normalized_divisor.len();
        if words.len() >= modulus_len {
            let _overflow = self.div_rem_shifted_in_place(&mut words);
            words.truncate(modulus_len);
        }
        words
    }

    /// Calculate (x << self.shift) % self
    #[inline]
    pub fn rem_repr(&self, x: TypedRepr) -> Buffer {
        match x {
            TypedRepr::Small(dword) => {
                let (lo, mid, hi) = shl_dword(dword, self.shift);
                let mut buffer = Buffer::allocate_exact(self.normalized_divisor.len());
                buffer.push(lo);
                buffer.push(mid);
                buffer.push(hi);

                // because ConstLargeDivisor is used only for integer with more than two words,
                // word << ring.shift() must be smaller than the normalized modulus
                buffer
            }
            TypedRepr::Large(words) => self.rem_large(words),
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum ConstDivisorRepr {
    Single(ConstSingleDivisor),
    Double(ConstDoubleDivisor),
    Large(ConstLargeDivisor),
}

/// An [UBig] with some pre-computed fields to support faster division.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ConstDivisor(pub(crate) ConstDivisorRepr);

/// Build the divisor representation from `n`; the preinverse is only computed for
/// multi-word divisors, the smaller ones are already driven by per-word reciprocals.
fn new_repr_from_ubig(n: UBig, with_preinverse: bool) -> ConstDivisorRepr {
    match n.into_repr() {
        TypedRepr::Small(0) => panic_divide_by_0(),
        TypedRepr::Small(dword) => {
            if let Some(word) = shrink_dword(dword) {
                ConstDivisorRepr::Single(ConstSingleDivisor::new(word))
            } else {
                ConstDivisorRepr::Double(ConstDoubleDivisor::new(dword))
            }
        }
        TypedRepr::Large(words) => ConstDivisorRepr::Large(if with_preinverse {
            ConstLargeDivisor::new_with_full_preinv(words)
        } else {
            ConstLargeDivisor::new(words)
        }),
    }
}

impl ConstDivisor {
    /// Create a [`ConstDivisor`] precomputing the division helper fields for `n`.
    ///
    /// # Panics
    ///
    /// Panics if `n` is zero.
    pub fn new(n: UBig) -> ConstDivisor {
        Self(new_repr_from_ubig(n, false))
    }

    /// Create a [`ConstDivisor`] that additionally precomputes a truncated reciprocal,
    /// making divisions and reductions of dividends longer than `n` substantially faster.
    ///
    /// For divisors of at least 760 words with 64-bit words
    /// (`DASHU_THRESHOLD_BARRETT_PREPARE` under the `tuning` feature) the
    /// reciprocal is the quotient-sized kind (`div::barrett`): a reduction of a dividend
    /// of any length runs in blocks of the divisor's length against it, winning from
    /// the first use. Below that, the divisor-sized kind (`div::preinv`) is prepared
    /// (engaged from twice the length up). Either construction costs one extra
    /// division — of half of `n`'s length for the quotient-sized kind, of twice it
    /// for the divisor-sized one — repaid by two to four long reductions, and
    /// dividends no longer than `n` (and all operations between residues) keep the
    /// regular division kernels.
    ///
    /// Prefer plain [`ConstDivisor::new`] unless you reduce long dividends against this
    /// divisor repeatedly (batch trial division, remainder trees, etc.).
    ///
    /// # Panics
    ///
    /// Panics if `n` is zero.
    ///
    /// # Examples
    ///
    /// ```
    /// use dashu_int::{fast_div::ConstDivisor, UBig};
    ///
    /// let m = ConstDivisor::new_with_full_preinv(UBig::from(3u8).pow(200));
    /// let x = UBig::from(2u8).pow(2000);
    /// // the dividend is ~4x the divisor: the reduction takes the reciprocal fast path
    /// assert_eq!(&x % &m, &x % UBig::from(3u8).pow(200));
    /// ```
    pub fn new_with_full_preinv(n: UBig) -> ConstDivisor {
        Self(new_repr_from_ubig(n, true))
    }

    /// Create a [`ConstDivisor`] from a single word.
    ///
    /// # Panics
    ///
    /// Panics if `word` is zero.
    #[inline]
    pub const fn from_word(word: Word) -> Self {
        if word == 0 {
            panic_divide_by_0()
        }
        Self(ConstDivisorRepr::Single(ConstSingleDivisor::new(word)))
    }

    /// Create a [`ConstDivisor`] from a double word.
    ///
    /// # Panics
    ///
    /// Panics if `dword` is zero.
    #[inline]
    pub const fn from_dword(dword: DoubleWord) -> Self {
        if dword == 0 {
            panic_divide_by_0()
        }

        Self(if let Some(word) = shrink_dword(dword) {
            ConstDivisorRepr::Single(ConstSingleDivisor::new(word))
        } else {
            ConstDivisorRepr::Double(ConstDoubleDivisor::new(dword))
        })
    }

    /// Return the divisor value as a [`UBig`].
    #[inline]
    pub fn value(&self) -> UBig {
        UBig(match &self.0 {
            ConstDivisorRepr::Single(d) => Repr::from_word(d.divisor()),
            ConstDivisorRepr::Double(d) => Repr::from_dword(d.divisor()),
            ConstDivisorRepr::Large(d) => Repr::from_buffer(d.divisor()),
        })
    }
}

impl Display for ConstDivisor {
    fn fmt(&self, f: &mut Formatter<'_>) -> core::fmt::Result {
        Display::fmt(&self.value(), f)
    }
}

impl Div<&ConstDivisor> for UBig {
    type Output = UBig;

    #[inline]
    fn div(self, rhs: &ConstDivisor) -> UBig {
        UBig(self.into_repr() / &rhs.0)
    }
}
impl Div<&ConstDivisor> for &UBig {
    type Output = UBig;

    #[inline]
    fn div(self, rhs: &ConstDivisor) -> UBig {
        UBig(self.clone().into_repr() / &rhs.0)
    }
}
impl DivAssign<&ConstDivisor> for UBig {
    #[inline]
    fn div_assign(&mut self, rhs: &ConstDivisor) {
        *self = mem::take(self) / rhs;
    }
}

impl Rem<&ConstDivisor> for UBig {
    type Output = UBig;

    #[inline]
    fn rem(self, rhs: &ConstDivisor) -> UBig {
        UBig(self.into_repr() % &rhs.0)
    }
}
impl Rem<&ConstDivisor> for &UBig {
    type Output = UBig;

    #[inline]
    fn rem(self, rhs: &ConstDivisor) -> UBig {
        UBig(self.repr() % &rhs.0)
    }
}
impl RemAssign<&ConstDivisor> for UBig {
    #[inline]
    fn rem_assign(&mut self, rhs: &ConstDivisor) {
        *self = mem::take(self) % rhs;
    }
}

impl DivRem<&ConstDivisor> for UBig {
    type OutputDiv = UBig;
    type OutputRem = UBig;

    #[inline]
    fn div_rem(self, rhs: &ConstDivisor) -> (UBig, UBig) {
        let (q, r) = self.into_repr().div_rem(&rhs.0);
        (UBig(q), UBig(r))
    }
}
impl DivRem<&ConstDivisor> for &UBig {
    type OutputDiv = UBig;
    type OutputRem = UBig;

    #[inline]
    fn div_rem(self, rhs: &ConstDivisor) -> (UBig, UBig) {
        let (q, r) = self.clone().into_repr().div_rem(&rhs.0);
        (UBig(q), UBig(r))
    }
}
impl DivRemAssign<&ConstDivisor> for UBig {
    type OutputRem = UBig;
    #[inline]
    fn div_rem_assign(&mut self, rhs: &ConstDivisor) -> UBig {
        let (q, r) = mem::take(self).div_rem(rhs);
        *self = q;
        r
    }
}

/// Exact division using a precomputed [`ConstDivisor`] as the `Precompute`.
///
/// `d` must be the divisor that `pre` was built from (checked in debug builds). The quotient and
/// remainder come from the precomputed general division ([`DivRem`]`<&ConstDivisor>`), so repeated
/// exact divisions against a fixed divisor reuse the reciprocal/normalization instead of
/// recomputing them. Provided for API completeness — the `()` (Hensel) path is unchanged and
/// faster for small divisors, which this precompute does not feed.
impl DivExact<UBig, ConstDivisor> for UBig {
    type Output = UBig;

    #[inline]
    fn div_exact(self, d: UBig, pre: &ConstDivisor) -> Option<UBig> {
        debug_assert_eq!(pre.value(), d, "the divisor must match the precomputed divisor");
        let (q, r) = self.div_rem(pre);
        if r.is_zero() {
            Some(q)
        } else {
            None
        }
    }
}

impl DivExact<UBig, ConstDivisor> for &UBig {
    type Output = UBig;

    #[inline]
    fn div_exact(self, d: UBig, pre: &ConstDivisor) -> Option<UBig> {
        debug_assert_eq!(pre.value(), d, "the divisor must match the precomputed divisor");
        let (q, r) = self.div_rem(pre);
        if r.is_zero() {
            Some(q)
        } else {
            None
        }
    }
}

impl DivExactAssign<UBig, ConstDivisor> for UBig {
    #[inline]
    fn div_exact_assign(&mut self, d: UBig, pre: &ConstDivisor) -> bool {
        debug_assert_eq!(pre.value(), d, "the divisor must match the precomputed divisor");
        let (q, r) = (&*self).div_rem(pre);
        if r.is_zero() {
            *self = q;
            true
        } else {
            false
        }
    }
}

impl Div<&ConstDivisor> for IBig {
    type Output = IBig;

    #[inline]
    fn div(self, rhs: &ConstDivisor) -> IBig {
        let (sign, repr) = self.into_sign_repr();
        IBig((repr / &rhs.0).with_sign(sign))
    }
}
impl Div<&ConstDivisor> for &IBig {
    type Output = IBig;

    #[inline]
    fn div(self, rhs: &ConstDivisor) -> IBig {
        let (sign, repr) = self.clone().into_sign_repr();
        IBig((repr / &rhs.0).with_sign(sign))
    }
}
impl DivAssign<&ConstDivisor> for IBig {
    #[inline]
    fn div_assign(&mut self, rhs: &ConstDivisor) {
        *self = mem::take(self) / rhs;
    }
}

impl Rem<&ConstDivisor> for IBig {
    type Output = IBig;

    #[inline]
    fn rem(self, rhs: &ConstDivisor) -> IBig {
        let (sign, repr) = self.into_sign_repr();
        IBig((repr % &rhs.0).with_sign(sign))
    }
}
impl Rem<&ConstDivisor> for &IBig {
    type Output = IBig;

    #[inline]
    fn rem(self, rhs: &ConstDivisor) -> IBig {
        let (sign, repr) = self.as_sign_repr();
        IBig((repr % &rhs.0).with_sign(sign))
    }
}
impl RemAssign<&ConstDivisor> for IBig {
    #[inline]
    fn rem_assign(&mut self, rhs: &ConstDivisor) {
        *self = mem::take(self) % rhs;
    }
}

impl DivRem<&ConstDivisor> for IBig {
    type OutputDiv = IBig;
    type OutputRem = IBig;

    #[inline]
    fn div_rem(self, rhs: &ConstDivisor) -> (IBig, IBig) {
        let (sign, repr) = self.into_sign_repr();
        let (q, r) = repr.div_rem(&rhs.0);
        (IBig(q.with_sign(sign)), IBig(r.with_sign(sign)))
    }
}
impl DivRem<&ConstDivisor> for &IBig {
    type OutputDiv = IBig;
    type OutputRem = IBig;

    #[inline]
    fn div_rem(self, rhs: &ConstDivisor) -> (IBig, IBig) {
        let (sign, repr) = self.clone().into_sign_repr();
        let (q, r) = repr.div_rem(&rhs.0);
        (IBig(q.with_sign(sign)), IBig(r.with_sign(sign)))
    }
}
impl DivRemAssign<&ConstDivisor> for IBig {
    type OutputRem = IBig;
    #[inline]
    fn div_rem_assign(&mut self, rhs: &ConstDivisor) -> IBig {
        let (q, r) = mem::take(self).div_rem(rhs);
        *self = q;
        r
    }
}

mod repr {
    use super::*;
    use crate::repr::{
        Repr,
        TypedRepr::{self, *},
        TypedReprRef::{self, *},
    };

    impl Div<&ConstDivisorRepr> for TypedRepr {
        type Output = Repr;
        fn div(self, rhs: &ConstDivisorRepr) -> Repr {
            match (self, rhs) {
                (Small(dword), ConstDivisorRepr::Single(div)) => {
                    Repr::from_dword(div_rem_small_single(dword, div).0)
                }
                (Small(dword), ConstDivisorRepr::Double(div)) => {
                    Repr::from_word(div_rem_small_double(dword, div).0)
                }
                (Small(_), ConstDivisorRepr::Large(_)) => {
                    // lhs must be less than rhs
                    Repr::zero()
                }
                (Large(mut buffer), ConstDivisorRepr::Single(div)) => {
                    let _rem = div::fast_div_by_word_in_place(
                        &mut buffer,
                        div.0.shift(),
                        *div.0.divider(),
                    );
                    Repr::from_buffer(buffer)
                }
                (Large(mut buffer), ConstDivisorRepr::Double(div)) => {
                    let _rem = div::fast_div_by_dword_in_place(
                        &mut buffer,
                        div.0.shift(),
                        *div.0.divider(),
                    );
                    Repr::from_buffer(buffer)
                }
                (Large(mut buffer), ConstDivisorRepr::Large(div)) => {
                    let div_len = div.normalized_divisor.len();
                    if buffer.len() < div_len {
                        Repr::zero()
                    } else {
                        let q_top = div.div_rem_unshifted_in_place(&mut buffer);
                        buffer.erase_front(div_len);
                        buffer.push_resizing(q_top);
                        Repr::from_buffer(buffer)
                    }
                }
            }
        }
    }

    impl Rem<&ConstDivisorRepr> for TypedRepr {
        type Output = Repr;

        fn rem(self, rhs: &ConstDivisorRepr) -> Repr {
            match (self, rhs) {
                (Small(dword), ConstDivisorRepr::Single(div)) => {
                    Repr::from_word(div.rem_dword(dword) >> div.0.shift())
                }
                (Small(dword), ConstDivisorRepr::Double(div)) => {
                    Repr::from_dword(div.rem_dword(dword) >> div.0.shift())
                }
                (Small(dword), ConstDivisorRepr::Large(_)) => {
                    // lhs must be less than rhs
                    Repr::from_dword(dword)
                }
                (Large(buffer), ConstDivisorRepr::Single(div)) => {
                    Repr::from_word(div.rem_large(&buffer) >> div.0.shift())
                }
                (Large(buffer), ConstDivisorRepr::Double(div)) => {
                    Repr::from_dword(div.rem_large(&buffer) >> div.0.shift())
                }
                (Large(buffer), ConstDivisorRepr::Large(div)) => rem_large_large(buffer, div),
            }
        }
    }

    impl<'l, 'r> Rem<&'r ConstDivisorRepr> for TypedReprRef<'l> {
        type Output = Repr;

        fn rem(self, rhs: &ConstDivisorRepr) -> Repr {
            match (self, rhs) {
                (RefSmall(dword), ConstDivisorRepr::Single(div)) => {
                    Repr::from_word(div.rem_dword(dword) >> div.0.shift())
                }
                (RefSmall(dword), ConstDivisorRepr::Double(div)) => {
                    Repr::from_dword(div.rem_dword(dword) >> div.0.shift())
                }
                (RefSmall(dword), ConstDivisorRepr::Large(_)) => {
                    // lhs must be less than rhs
                    Repr::from_dword(dword)
                }
                (RefLarge(words), ConstDivisorRepr::Single(div)) => {
                    Repr::from_word(div.rem_large(words) >> div.0.shift())
                }
                (RefLarge(words), ConstDivisorRepr::Double(div)) => {
                    Repr::from_dword(div.rem_large(words) >> div.0.shift())
                }
                (RefLarge(words), ConstDivisorRepr::Large(div)) => {
                    rem_large_large(words.into(), div)
                }
            }
        }
    }

    impl DivRem<&ConstDivisorRepr> for TypedRepr {
        type OutputDiv = Repr;
        type OutputRem = Repr;

        fn div_rem(self, rhs: &ConstDivisorRepr) -> (Repr, Repr) {
            match (self, rhs) {
                (Small(dword), ConstDivisorRepr::Single(div)) => {
                    let (q, r) = div_rem_small_single(dword, div);
                    (Repr::from_dword(q), Repr::from_word(r))
                }
                (Small(dword), ConstDivisorRepr::Double(div)) => {
                    let (q, r) = div_rem_small_double(dword, div);
                    (Repr::from_word(q), Repr::from_dword(r))
                }
                (Small(dword), ConstDivisorRepr::Large(_)) => {
                    // lhs must be less than rhs
                    (Repr::zero(), Repr::from_dword(dword))
                }
                (Large(mut buffer), ConstDivisorRepr::Single(div)) => {
                    let r = div::fast_div_by_word_in_place(
                        &mut buffer,
                        div.0.shift(),
                        *div.0.divider(),
                    );
                    (Repr::from_buffer(buffer), Repr::from_word(r))
                }
                (Large(mut buffer), ConstDivisorRepr::Double(div)) => {
                    let r = div::fast_div_by_dword_in_place(
                        &mut buffer,
                        div.0.shift(),
                        *div.0.divider(),
                    );
                    (Repr::from_buffer(buffer), Repr::from_dword(r))
                }
                (Large(mut buffer), ConstDivisorRepr::Large(div)) => {
                    let div_len = div.normalized_divisor.len();
                    if buffer.len() < div_len {
                        (Repr::zero(), Repr::from_buffer(buffer))
                    } else {
                        let q_top = div.div_rem_unshifted_in_place(&mut buffer);

                        let mut q = Buffer::from(&buffer[div_len..]);
                        q.push_resizing(q_top);
                        buffer.truncate(div_len);
                        debug_assert_zero!(shift::shr_in_place(&mut buffer, div.shift));
                        (Repr::from_buffer(q), Repr::from_buffer(buffer))
                    }
                }
            }
        }
    }

    fn div_rem_small_single(lhs: DoubleWord, rhs: &ConstSingleDivisor) -> (DoubleWord, Word) {
        let (lo, mid, hi) = shl_dword(lhs, rhs.0.shift());
        let (q1, r1) = rhs.0.divider().div_rem_2by1(double_word(mid, hi));
        let (q0, r0) = rhs.0.divider().div_rem_2by1(double_word(lo, r1));
        (double_word(q0, q1), r0 >> rhs.0.shift())
    }

    fn div_rem_small_double(lhs: DoubleWord, rhs: &ConstDoubleDivisor) -> (Word, DoubleWord) {
        let (lo, mid, hi) = shl_dword(lhs, rhs.0.shift());
        let (q, r) = rhs.0.divider().div_rem_3by2(lo, double_word(mid, hi));
        (q, r >> rhs.0.shift())
    }

    fn rem_large_large(mut lhs: Buffer, rhs: &ConstLargeDivisor) -> Repr {
        let modulus_len = rhs.normalized_divisor.len();

        // only reduce if lhs can be larger than rhs
        if lhs.len() >= modulus_len {
            let _qtop = rhs.div_rem_unshifted_in_place(&mut lhs);

            lhs.truncate(modulus_len);
            debug_assert_zero!(shift::shr_in_place(&mut lhs, rhs.shift));
        }
        Repr::from_buffer(lhs)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_modular::{DivExact, DivExactAssign};

    /// `DivExact` / `DivExactAssign` with a `ConstDivisor` precompute: exact quotients agree with
    /// `div_rem`, non-divisible cases return `None` (leaving the dividend unchanged for the
    /// in-place form).
    #[test]
    fn test_div_exact_with_const_divisor() {
        for d in [
            UBig::from(1001u32),      // single word
            (UBig::ONE << 64) + 3u8,  // double word on 64-bit
            UBig::from(10u8).pow(50), // multi word
        ] {
            let pre = ConstDivisor::new(d.clone());
            for i in 1..5usize {
                let n = d.clone().pow(i) * 7u8;
                let (q, r) = (&n).div_rem(&d);
                assert!(r.is_zero(), "d={d:?} i={i}");
                assert_eq!(n.clone().div_exact(d.clone(), &pre), Some(q.clone()), "d={d:?} i={i}");

                // in-place form, exact division
                let mut m = n;
                assert!(m.div_exact_assign(d.clone(), &pre), "d={d:?} i={i}");
                assert_eq!(m, q, "d={d:?} i={i}");
            }

            // not divisible → None / unchanged
            let n = d.clone().pow(2) + 1u8;
            assert_eq!(n.clone().div_exact(d.clone(), &pre), None, "d={d:?}");
            let mut m = n;
            let before = m.clone();
            assert!(!m.div_exact_assign(d.clone(), &pre), "d={d:?}");
            assert_eq!(m, before, "d={d:?}");
        }

        // reference receiver keeps the dividend borrowable
        let d = UBig::from(1001u32);
        let pre = ConstDivisor::new(d.clone());
        let a = UBig::from(7u8) * &d;
        assert_eq!((&a).div_exact(d.clone(), &pre), Some(UBig::from(7u8)));
        assert_eq!(a, UBig::from(7u8) * d); // unchanged
    }

    /// The divisor caches the block kernel's two fixed multipliers' spectra exactly
    /// when the per-block products dispatch to the transform kernels: the divisor
    /// once the modulus reaches the transform threshold, the reciprocal's top words
    /// once they do.
    #[test]
    #[cfg(all(
        not(any(force_bits = "16", target_pointer_width = "16")),
        not(all(
            feature = "fma-ntt",
            any(
                target_feature = "fma",
                all(target_arch = "aarch64", target_feature = "neon")
            ),
            not(any(
                force_bits = "16",
                force_bits = "32",
                target_pointer_width = "16",
                target_pointer_width = "32"
            ))
        ))
    ))]
    fn test_prepared_spectra_engagement() {
        use crate::primitive::WORD_BITS_USIZE;

        let fft_threshold = mul::threshold::ss();
        let prepare_threshold = div::threshold::barrett_prepare();
        // `3332`/`3333` straddle the preinverse reciprocal's own gate (`k = n - n/4`
        // hits the default threshold exactly at `n = 3333`, where the strict gate
        // does not pack) — lengths that now prepare the quotient-sized reciprocal
        // of `div::barrett`, whose spectra are the engine's own.
        for words in [3usize, 40, 400, 2600, 3332, 3333, 3334, 6000] {
            let m = (UBig::ONE << (words * WORD_BITS_USIZE)) - UBig::from(9u8);
            let plain = ConstDivisor::new(m.clone());
            let full = ConstDivisor::new_with_full_preinv(m);
            match (plain.0, full.0) {
                (ConstDivisorRepr::Large(plain), ConstDivisorRepr::Large(full)) => {
                    assert!(
                        plain.prepared_d.is_none() && plain.prepared_dinv.is_none(),
                        "{words}-word divisor without preinverse request"
                    );
                    if words >= prepare_threshold {
                        assert!(
                            full.preinverse.is_none()
                                && full.prepared_d.is_none()
                                && full.prepared_dinv.is_none()
                                && full.barrett.is_some(),
                            "{words}-word divisor takes the quotient-sized reciprocal"
                        );
                    } else {
                        assert!(
                            full.preinverse.is_some() && full.barrett.is_none(),
                            "{words}-word divisor takes the divisor-sized reciprocal"
                        );
                        assert_eq!(
                            full.prepared_d.is_some(),
                            words > fft_threshold,
                            "{words}-word divisor"
                        );
                        assert_eq!(
                            full.prepared_dinv.is_some(),
                            words - words / 4 > fft_threshold,
                            "{words}-word divisor"
                        );
                    }
                }
                _ => unreachable!("a multi-word divisor selects the large representation"),
            }
        }
    }

    /// A divisor exactly at the transform threshold: the pack gate is strict, so the
    /// per-block products run unprepared (dispatched to Toom) and the reduction must
    /// agree with plain division — the boundary where the packed budget and the
    /// dispatched budget would otherwise diverge.
    #[test]
    fn test_full_preinv_at_transform_threshold() {
        use crate::primitive::WORD_BITS_USIZE;

        let fft = mul::threshold::ss();
        if fft >= 100_000 {
            // no SS engine on this target (16-bit words, or the FMA-NTT's)
            return;
        }
        let m = (UBig::ONE << (fft * WORD_BITS_USIZE)) - UBig::from(9u8);
        let divisor = ConstDivisor::new_with_full_preinv(m.clone());
        let x = (UBig::ONE << (2 * fft * WORD_BITS_USIZE)) - UBig::from(12345u32);
        assert_eq!(&x % &divisor, &x % &m);
    }

    /// Compare const-divisor reductions riding the divisor-owned packed spectra
    /// against the same reductions with the spectra stripped (per-call transforms).
    /// Run with:
    ///   cargo test -p dashu-int --release const_divisor::tests::measure_packed_reduce -- --nocapture --ignored
    #[test]
    #[ignore]
    #[cfg(all(
        feature = "std",
        not(any(force_bits = "16", target_pointer_width = "16")),
        not(all(
            feature = "fma-ntt",
            any(
                target_feature = "fma",
                all(target_arch = "aarch64", target_feature = "neon")
            ),
            not(any(
                force_bits = "16",
                force_bits = "32",
                target_pointer_width = "16",
                target_pointer_width = "32"
            ))
        ))
    ))]
    fn measure_packed_reduce() {
        use crate::primitive::WORD_BITS_USIZE;
        use std::time::Instant;

        let n = 62500usize; // a ~4M-bit divisor
        let m = (UBig::ONE << (n * WORD_BITS_USIZE)) - UBig::from(9u8);
        let packed = ConstDivisor::new_with_full_preinv(m.clone());
        let mut plain_repr = match packed.0 {
            ConstDivisorRepr::Large(ref d) => d.clone(),
            _ => unreachable!(),
        };
        plain_repr.prepared_d = None;
        plain_repr.prepared_dinv = None;
        let plain = ConstDivisor(ConstDivisorRepr::Large(plain_repr));

        for &blocks in &[2usize, 12usize] {
            let x = (UBig::ONE << (n * blocks * WORD_BITS_USIZE)) - UBig::from(12345u32);
            let r_packed = &x % &packed;
            let r_plain = &x % &plain;
            assert_eq!(r_packed, r_plain, "routes disagree at {blocks} blocks");

            const ITERS: usize = 2;
            let start = Instant::now();
            for _ in 0..ITERS {
                let _ = &x % &packed;
            }
            let t_packed = start.elapsed().as_secs_f64() / ITERS as f64;
            let start = Instant::now();
            for _ in 0..ITERS {
                let _ = &x % &plain;
            }
            let t_plain = start.elapsed().as_secs_f64() / ITERS as f64;

            println!(
                "dividend/divisor = {blocks:>2} blocks: packed {:>8.3}s  stripped {:>8.3}s  speedup {:.2}x",
                t_packed,
                t_plain,
                t_plain / t_packed,
            );
        }
    }
}
