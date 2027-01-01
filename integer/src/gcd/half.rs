//! Recursive half reduction of a Euclid pair.
//!
//! A Lehmer round shrinks the operands by about one word, so walking a long Euclid
//! sequence with the parent module costs quadratic time. This module advances the
//! sequence in bulk: for a pair `(x, y)` with `x > y > 0` it builds a 2x2 unimodular
//! matrix that maps the pair to a later adjacent pair of the same sequence, the
//! smaller element having roughly half the size, and applies the matrix through the
//! multiplication kernels. The drivers of the parent module take such a step whenever
//! the larger operand has at least twice [`threshold::half_gcd`] words, and fall back to
//! the Lehmer rounds below that.
//!
//! # Matrix convention
//!
//! A matrix is stored as four non-negative entries `(a, b, c, d)` with the sign
//! convention of the Lehmer rounds,
//!
//! ```text
//! (x', y') = (a*x - b*y, d*y - c*x)
//! ```
//!
//! when an even number of Euclid steps have been composed, and with the roles of `x`
//! and `y` exchanged (`odd` flag) when the count is odd. The product of two matrices
//! in this convention is a sum of non-negative products of entries, so composing a
//! step never needs signed arithmetic on the matrix.
//!
//! # Structure of a level
//!
//! A level ([reduce]) owns a pair and a target for its smaller element, and loops:
//! below twice [`threshold::half_gcd`] words it runs the Lehmer rounds of the parent
//! module, composing their word-sized matrices into its own; above, a child level
//! reduces the top half of the pair and the level applies the child's matrix to its
//! full pair, composing it into its matrix for its own parent. The application
//! reuses the child's result for the top words, so only the discarded low words go
//! through the products (see [apply_matrix]). A pair whose smaller element lives in
//! the low half takes one exact division step instead.
//!
//! # Certified stop rule
//!
//! The matrix is built recursively from the most significant half of the operands:
//! the quotients of a Euclid sequence depend on the leading words only, as long as the
//! remainders stay large compared with the matrix entries. Writing `X = x*2^k + x0`
//! and `Y = y*2^k + y0` (the truncated pair `(x, y)` and the discarded low words), a
//! matrix `M` composed on `(x, y)` maps `(X, Y)` to
//! `M (X, Y) = M (x, y) * 2^k + M (x0, y0)`, and the discarded term is bounded by
//! the row sums of `M`. When the current remainder of `(x, y)` exceeds the row sums
//! by a factor, every quotient composed so far is also a quotient of the sequence of
//! `(X, Y)`, and the mapped pair is again an adjacent pair in order.
//!
//! Each recursion level therefore carries a [`Rule`] `(floor, mult)`: it stops
//! composing steps as soon as `y <= floor + mult * R` or `x - y <= (mult + 1) * R`,
//! where `R` bounds the row sums of the level's matrix. The Lehmer rounds predict
//! the state after a sub-step and refuse to compose one that would cross the rule,
//! and an exact division step is undone when its outcome crosses it. A parent derives
//! the rule of its child so that the child's composed steps keep the parent above
//! the parent's own rule: `floor_c = floor_p >> k + 1` and
//! `mult_c = 1 + (mult_p + 1) * ceil(R_p / 2^k)`. At the top level the rule is the
//! bound of the partial Euclid algorithm (`floor = bound`, `mult = 0`), so the bound
//! is never crossed by a composed step and the exact comparison of the driver pins
//! down the first crossing pair.
//!
//! The multiplier is a [`Scaled`] number: a full-word mantissa and a binary
//! exponent, always rounded up. The multipliers derived down the recursion spread
//! over the whole range of magnitudes the matrices take (a word-sized multiplier
//! would saturate, and a saturated level falls back to one exact division step per
//! Euclid step, which costs quadratic time); rounding up can only stop a level
//! one sub-step earlier than necessary.
//!
//! # Composing the Lehmer rounds
//!
//! Every Lehmer round of a level composes its word-sized matrix into the matrix
//! of the level. Composing each round into that matrix directly costs a pass over
//! its entries per round, as much as the round itself: the rounds therefore
//! accumulate in a *pending* matrix with a few words per entry, which is composed
//! into the matrix of the level when one of its entries would outgrow it, before
//! an exact step, and when the level ends. The certified margin of the rounds
//! accounts for the pending matrix by multiplying the bounds: the largest
//! entry of a product of matrices is at most the largest row sum of the first
//! factor times the largest entry of the second, and every bound here is twice
//! the largest entry.

use alloc::alloc::Layout;
use core::{cmp, mem};

use crate::{
    add,
    arch::word::{DoubleWord, Word},
    div,
    helper_macros::debug_assert_zero,
    memory::{self, Memory},
    mul,
    primitive::{extend_word, locate_top_word_plus_one, split_dword, WORD_BITS, WORD_BITS_USIZE},
    shift, Sign,
};

use super::lehmer::{
    cmp_zero_ok, highest_dword_normalized, highest_word_normalized, lehmer_ext_step, lehmer_guess,
    lehmer_guess_dword, lehmer_step, settle_coeff_carry, trim_leading_zeros, Fix, Margin,
    MIN_DWORD_GUESS_LEN,
};

/// Default minimum size (in words) of the truncated pair below which the Lehmer
/// rounds of the parent module are faster than the recursion.
const THRESHOLD_HALF_GCD_DEFAULT: usize = 64;

/// The smallest usable threshold: the truncated pair needs two words to take a
/// Euclid step with a multi-word divisor.
pub const MIN_THRESHOLD_HALF_GCD: usize = 2;

const _: () = assert!(THRESHOLD_HALF_GCD_DEFAULT >= MIN_THRESHOLD_HALF_GCD);

/// Environment-variable override for the recursion threshold.
///
/// When the `tuning` feature is active the user may set
/// `DASHU_THRESHOLD_HALF_GCD` to override the compile-time default. Values below
/// [`MIN_THRESHOLD_HALF_GCD`] are clamped to that constant.
pub(super) mod threshold {
    /// Minimum size (in words) of the truncated pair handled by the recursion. The
    /// recursion is taken when the larger operand has at least twice this many words.
    #[inline]
    pub fn half_gcd() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_HALF_GCD") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(super::MIN_THRESHOLD_HALF_GCD);
                }
            }
        }
        super::THRESHOLD_HALF_GCD_DEFAULT
    }
}

/// The multiplier a top level hands to its children: the children must keep their
/// remainder above `TOP_MARGIN` row sums for the top level's pair to be valid.
const TOP_MARGIN: Word = 2;

/// Words per entry of the pending matrix of a level's Lehmer rounds (see the
/// module documentation). The entries grow by about half a word per round, so a
/// pending matrix collects some eight rounds before it is composed into the
/// matrix of the level.
const PENDING_CAP: usize = 4;

/// The smallest normalized mantissa of a [`Scaled`] number.
const HALF: Word = 1 << (WORD_BITS - 1);

/// A positive number `mant * 2^exp` with a mantissa of a full word (see the
/// module documentation): the derived multipliers are always rounded up.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) struct Scaled {
    /// Zero, or at least [`HALF`].
    mant: Word,
    exp: isize,
}

impl Scaled {
    /// Compare two values (exact for the numbers they stand for).
    pub(super) fn cmp(lhs: &Scaled, rhs: &Scaled) -> cmp::Ordering {
        match (lhs.is_zero(), rhs.is_zero()) {
            (true, true) => cmp::Ordering::Equal,
            (true, false) => cmp::Ordering::Less,
            (false, true) => cmp::Ordering::Greater,
            // a normalized mantissa of a larger exponent exceeds any one of a
            // smaller exponent
            (false, false) => lhs.exp.cmp(&rhs.exp).then_with(|| lhs.mant.cmp(&rhs.mant)),
        }
    }

    /// The value of a double word, truncated to the mantissa.
    pub(super) fn from_double(w: DoubleWord) -> Scaled {
        let bits = 2 * WORD_BITS - w.leading_zeros();
        if bits <= WORD_BITS {
            return Scaled::from_word(w as Word);
        }
        Scaled {
            mant: (w >> (bits - WORD_BITS)) as Word,
            exp: (bits - WORD_BITS) as isize,
        }
    }

    const ZERO: Scaled = Scaled { mant: 0, exp: 0 };

    /// The unit.
    pub(super) const ONE: Scaled = Scaled {
        mant: HALF,
        exp: 1 - WORD_BITS as isize,
    };

    /// The exact value of a word.
    pub(super) fn from_word(w: Word) -> Scaled {
        if w == 0 {
            return Scaled::ZERO;
        }
        let bits = WORD_BITS - w.leading_zeros();
        Scaled {
            mant: w << (WORD_BITS - bits),
            exp: bits as isize - WORD_BITS as isize,
        }
    }

    pub(super) fn is_zero(self) -> bool {
        self.mant == 0
    }

    /// The binary exponent: the value is below `2^(exp + WORD_BITS)`.
    pub(super) fn exp(self) -> isize {
        self.exp
    }

    /// `self * 2^shift`, an exact scaling of the bound.
    pub(super) fn shifted(self, shift: isize) -> Scaled {
        Scaled {
            mant: self.mant,
            exp: self.exp + shift,
        }
    }

    /// The mantissa: the value is `mant * 2^exp`, with `mant` normalized.
    pub(super) fn mant(self) -> Word {
        self.mant
    }

    /// `x / 2^shift` rounded up.
    fn ratio_up(x: &[Word], shift: usize) -> Scaled {
        let len = locate_top_word_plus_one(x);
        if len == 0 {
            return Scaled::ZERO;
        }
        let top_bits = WORD_BITS - x[len - 1].leading_zeros();
        let bits = (len - 1) * WORD_BITS_USIZE + top_bits as usize;
        // the mantissa is the top word of x, padded when x is shorter
        let (mut mant, lost) = if len == 1 {
            (x[0] << (WORD_BITS - top_bits), false)
        } else {
            let drop = bits - WORD_BITS_USIZE;
            let (word_idx, bit_idx) = (drop / WORD_BITS_USIZE, (drop % WORD_BITS_USIZE) as u32);
            let one: Word = 1;
            let low_mask = (one << bit_idx).wrapping_sub(one);
            (
                shift::shr_to_word(x, drop),
                x[..word_idx].iter().any(|&w| w != 0) || x[word_idx] & low_mask != 0,
            )
        };
        let mut exp = bits as isize - WORD_BITS as isize - shift as isize;
        if lost {
            Self::bump(&mut mant, &mut exp);
        }
        Scaled { mant, exp }
    }

    /// Round a normalized mantissa up to the next number.
    fn bump(mant: &mut Word, exp: &mut isize) {
        // a mantissa of all ones carries into the exponent
        *mant = mant.wrapping_add(1);
        if *mant == 0 {
            *mant = HALF;
            *exp += 1;
        }
    }

    /// `self * rhs` rounded up.
    pub(super) fn mul_up(self, rhs: Scaled) -> Scaled {
        if self.is_zero() || rhs.is_zero() {
            return Scaled::ZERO;
        }
        let (lo, mut mant) = split_dword(extend_word(self.mant) * extend_word(rhs.mant));
        let mut exp = self.exp + rhs.exp + WORD_BITS as isize;
        // the product of two normalized mantissas needs at most one more bit
        let lost = if mant < HALF {
            mant = (mant << 1) | (lo >> (WORD_BITS - 1));
            exp -= 1;
            lo << 1 != 0
        } else {
            lo != 0
        };
        if lost {
            Self::bump(&mut mant, &mut exp);
        }
        Scaled { mant, exp }
    }

    /// `self + rhs` rounded up.
    pub(super) fn add_up(self, rhs: Scaled) -> Scaled {
        if self.is_zero() {
            return rhs;
        }
        if rhs.is_zero() {
            return self;
        }
        let (mut hi, lo) = if self.exp >= rhs.exp {
            (self, rhs)
        } else {
            (rhs, self)
        };
        let d = (hi.exp - lo.exp) as usize;
        if d >= WORD_BITS_USIZE {
            // below the resolution of the larger addend: round up to the next one
            Self::bump(&mut hi.mant, &mut hi.exp);
            return hi;
        }
        let lost = d > 0 && lo.mant & (Word::MAX >> (WORD_BITS_USIZE - d)) != 0;
        let sum = extend_word(hi.mant) + extend_word(lo.mant >> d) + lost as DoubleWord;
        if sum >> WORD_BITS == 0 {
            hi.mant = sum as Word;
        } else {
            // the mantissa overflowed: halve it with the dropped bit rounded up
            let mut mant = (sum >> 1) as Word;
            let mut exp = hi.exp + 1;
            if sum & 1 != 0 {
                Self::bump(&mut mant, &mut exp);
            }
            return Scaled { mant, exp };
        }
        hi
    }
}

/// The certified stop rule of one recursion level, see the module documentation.
struct Rule<'a> {
    /// Every composed step keeps the smaller remainder strictly above the floor.
    floor: &'a [Word],
    /// Every composed step keeps the smaller remainder above `mult` row sums and the
    /// gap between the two remainders above `mult + 1` row sums of the level's
    /// matrix. Zero disables both conditions (top level of `gcd`).
    mult: Scaled,
}

/// One non-negative entry of a [`Matrix`]: a column of words and the count of its
/// significant words. A zero entry keeps one (zero) word so that it can be
/// multiplied with.
struct Entry<'m> {
    words: &'m mut [Word],
    len: usize,
}

impl<'m> Entry<'m> {
    /// The entry in a zeroed column.
    fn zero(words: &'m mut [Word]) -> Self {
        Entry { words, len: 1 }
    }

    /// The significant words of the entry.
    #[inline]
    fn as_slice(&self) -> &[Word] {
        &self.words[..self.len]
    }

    /// Replace the entry by `src`, which must fit the column.
    fn write(&mut self, src: &[Word]) {
        let extent = self.len.max(src.len()).max(1);
        debug_assert!(extent <= self.words.len());
        self.words[..extent].fill(0);
        self.words[..src.len()].copy_from_slice(src);
        self.len = src.len().max(1);
    }
}

/// A 2x2 transformation in the matrix convention of the module: the four
/// non-negative entries, each in a column of `cap` words ([Entry]), and the
/// parity of the composed step count.
struct Matrix<'m> {
    a: Entry<'m>,
    b: Entry<'m>,
    c: Entry<'m>,
    d: Entry<'m>,
    odd: bool,
}

impl<'m> Matrix<'m> {
    /// The identity matrix in `words`: four zeroed columns of `words.len() / 4`
    /// words each.
    fn new(words: &'m mut [Word]) -> Self {
        let cap = words.len() / 4;
        debug_assert!(words.iter().all(|&w| w == 0));
        let (a, rest) = words.split_at_mut(cap);
        let (b, rest) = rest.split_at_mut(cap);
        let (c, d) = rest.split_at_mut(cap);
        let mx = Matrix {
            a: Entry::zero(a),
            b: Entry::zero(b),
            c: Entry::zero(c),
            d: Entry::zero(d),
            odd: false,
        };
        mx.a.words[0] = 1;
        mx.d.words[0] = 1;
        mx
    }

    /// Words per column.
    #[inline]
    fn cap(&self) -> usize {
        self.a.words.len()
    }

    /// Reset to the identity matrix.
    fn reset(&mut self) {
        for e in [&mut self.a, &mut self.b, &mut self.c, &mut self.d] {
            e.words.fill(0);
            e.len = 1;
        }
        self.a.words[0] = 1;
        self.d.words[0] = 1;
        self.odd = false;
    }

    /// Exchange the entries for an odd step: the formulas of the even step are
    /// those of the odd one on the exchanged pair, so the columns simply trade
    /// places.
    fn exchange_pair(&mut self) {
        mem::swap(&mut self.a, &mut self.d);
        mem::swap(&mut self.b, &mut self.c);
    }

    fn is_identity(&self) -> bool {
        !self.odd
            && self.a.as_slice() == [1]
            && self.b.as_slice() == [0]
            && self.c.as_slice() == [0]
            && self.d.as_slice() == [1]
    }

    /// The significant words of the entries, in the order `(a, b, c, d)`.
    fn entries(&self) -> (&[Word], &[Word], &[Word], &[Word]) {
        (self.a.as_slice(), self.b.as_slice(), self.c.as_slice(), self.d.as_slice())
    }

    /// The largest entry.
    fn largest(&self) -> &Entry<'m> {
        let mut best = &self.a;
        for e in [&self.b, &self.c, &self.d] {
            if cmp_entry(e.as_slice(), best.as_slice()).is_gt() {
                best = e;
            }
        }
        best
    }
}

/// Compare two matrix entries. A zero entry is stored as the single word `[0]`,
/// which the comparisons of the crate do not accept.
fn cmp_entry(lhs: &[Word], rhs: &[Word]) -> cmp::Ordering {
    let (ll, lr) = (locate_top_word_plus_one(lhs), locate_top_word_plus_one(rhs));
    ll.cmp(&lr)
        .then_with(|| crate::cmp::cmp_same_len(&lhs[..ll], &rhs[..lr]))
}

/// The Bézout coefficients of the extended gcd, transformed in lockstep with the
/// operands (only the top level carries them).
pub(super) struct Coefficients<'a> {
    t0: &'a mut [Word],
    t0_len: usize,
    t1: &'a mut [Word],
    t1_len: usize,
}

impl<'a> Coefficients<'a> {
    pub(super) fn new(
        t0: &'a mut [Word],
        t0_len: usize,
        t1: &'a mut [Word],
        t1_len: usize,
    ) -> Self {
        Coefficients {
            t0,
            t0_len,
            t1,
            t1_len,
        }
    }

    /// The significant lengths of the two coefficients.
    pub(super) fn lens(&self) -> (usize, usize) {
        (self.t0_len, self.t1_len)
    }

    fn swap(&mut self) {
        mem::swap(&mut self.t0, &mut self.t1);
        mem::swap(&mut self.t0_len, &mut self.t1_len);
    }
}

/// Whether an exact division step survived the certified stop rule.
enum Step {
    Kept,
    RolledBack,
}

/// The outcome of a Lehmer round for the level.
enum Round {
    /// The guess composed sub-steps, whose matrix `(a, b, c, d)` the level
    /// composes into its own; the operands are in order unless `exchanged`.
    Composed {
        a: Word,
        b: Word,
        c: Word,
        d: Word,
        exchanged: bool,
    },
    /// The guess composed nothing (the operands are unbalanced, the simulated
    /// remainder is too small to certify, or the certified margin refuses the
    /// sub-step): the level takes an exact step, which the rule checks exactly.
    GuessFailed,
}

/// The room for one matrix entry of a level whose larger operand has `n` words
/// initially: every entry of the level's matrix stays below that operand (the
/// matrix is unimodular and maps the initial pair to positive remainders).
fn cap_for(n: usize) -> usize {
    n + 1
}

/// The number of words a child leaves of the `s` words it works on: half of
/// them. (Leaving a smaller fraction takes fewer matrix applications per level
/// with larger entries; measured at 32k to 256k bits, the fractions from one
/// third to one half all land within a few percent of each other.)
fn child_target(s: usize) -> usize {
    (s + 1) / 2
}

/// Whether a level with `n` words recurses (instead of running Lehmer rounds):
/// the larger operand has at least twice the threshold.
pub(super) fn recurses(n: usize, threshold: usize) -> bool {
    n / 2 >= threshold
}

/// Words of scratch of one level: three buffers of the size of a product of an
/// entry by an operand. The third one accumulates the bound `2 * q * R` of the
/// row sums after a division step (a quotient of up to `n` words by a bound of
/// up to `cap` words) plus a remainder, and parks the new larger operand while
/// a child's matrix is applied.
fn scratch_len(n: usize, cap: usize) -> usize {
    3 * (n + cap + 1)
}

/// `ceil(x / 2^shift)` as a double word, saturating when it does not fit: the
/// simulated remainders of a round are a word or a double word, and the floor
/// of the margin must be exact up to their width.
fn ceil_shift(x: &[Word], shift: usize) -> DoubleWord {
    let (word_idx, bit_idx) = (shift / WORD_BITS_USIZE, (shift % WORD_BITS_USIZE) as u32);
    // the quotient exceeds a double word when some bit of x sits at or above
    // shift + 2 * WORD_BITS
    let overflow = x.get(word_idx + 2).map_or(false, |&w| w >> bit_idx != 0)
        || x.iter().skip(word_idx + 3).any(|&w| w != 0);
    if overflow {
        return DoubleWord::MAX;
    }
    let q = shift::shr_to_dword(x, shift);
    // the bits below the window decide the rounding
    let one: Word = 1;
    let low_mask = (one << bit_idx).wrapping_sub(one);
    let lost = x.iter().take(word_idx).any(|&w| w != 0)
        || x.get(word_idx).map_or(false, |&w| w & low_mask != 0);
    if lost {
        q.saturating_add(1)
    } else {
        q
    }
}

/// `mant * x` into `dst`, which needs `x.len() + 1` words; returns that raw length
/// (the top word may be zero).
fn scaled_product(dst: &mut [Word], x: &[Word], mant: Word) -> usize {
    dst[..x.len()].copy_from_slice(x);
    let carry = mul::mul_word_in_place(&mut dst[..x.len()], mant);
    dst[x.len()] = carry;
    x.len() + 1
}

/// `ceil(mult * x)` into `dst`, or `None` when the result does not fit in `dst`
/// short of its last word. The value then exceeds any operand of the level, whose
/// scratch `dst` is.
fn scale_up(dst: &mut [Word], x: &[Word], mult: Scaled) -> Option<usize> {
    let raw = scaled_product(dst, x, mult.mant);
    if mult.exp >= 0 {
        let shift = mult.exp as usize;
        let (word_shift, bit_shift) = (shift / WORD_BITS_USIZE, shift % WORD_BITS_USIZE);
        let len = word_shift + raw + 1;
        if len + 1 > dst.len() {
            return None;
        }
        dst.copy_within(..raw, word_shift);
        dst[..word_shift].fill(0);
        let carry = shift::shl_in_place(&mut dst[word_shift..word_shift + raw], bit_shift as u32);
        dst[word_shift + raw] = carry;
        Some(locate_top_word_plus_one(&dst[..len]))
    } else {
        let shift = mult.exp.unsigned_abs();
        let (word_shift, bit_shift) = (shift / WORD_BITS_USIZE, shift % WORD_BITS_USIZE);
        if word_shift >= raw {
            // the product vanishes unless some bit survives the shift
            let survives = dst[..raw].iter().any(|&w| w != 0);
            dst[0] = survives as Word;
            return Some(survives as usize);
        }
        let lost = dst[..word_shift].iter().any(|&w| w != 0);
        dst.copy_within(word_shift..raw, 0);
        let body = raw - word_shift;
        let lost = lost || shift::shr_in_place(&mut dst[..body], bit_shift as u32) != 0;
        if lost {
            // round up; the shifted value is below 2^(body * WORD_BITS - 1)
            let carry = add::add_one_in_place(&mut dst[..body]);
            debug_assert!(!carry);
        }
        Some(locate_top_word_plus_one(&dst[..body]))
    }
}

/// Twice the largest entry of the matrix into `buf`, the bound on its row sums
/// the rules and the margins work with. Returns the length.
fn row_sum_bound(mx: &Matrix, buf: &mut [Word]) -> usize {
    let entry = mx.largest();
    let len = entry.len;
    buf[..len].copy_from_slice(entry.as_slice());
    let carry = mul::mul_word_in_place(&mut buf[..len], 2);
    buf[len] = carry;
    locate_top_word_plus_one(&buf[..len + 1])
}

/// `mult * v + w` into `dst`, which needs one word beyond the longer of `mult * v`
/// and `w`; returns the significant length.
fn add_scaled(dst: &mut [Word], v: &[Word], mult: Word, w: &[Word]) -> usize {
    // the product mult * v has the raw length v.len() + 1 (its top word is the carry)
    dst[..v.len()].copy_from_slice(v);
    if mult == 0 {
        // mul_word_in_place leaves the words untouched for a zero multiplier
        dst[..v.len()].fill(0);
    }
    let carry = mul::mul_word_in_place(&mut dst[..v.len()], mult);
    let prod = v.len() + 1;
    dst[v.len()] = carry;
    let len = prod.max(w.len());
    // the words of w above the product are copied, the overlap is added
    if w.len() > prod {
        dst[prod..w.len()].copy_from_slice(&w[prod..]);
    }
    let carry = add::add_in_place(&mut dst[..len], &w[..prod.min(w.len())]);
    dst[len] = carry as Word;
    // a product may end in a zero word
    locate_top_word_plus_one(&dst[..len + carry as usize])
}

/// `init + addend` into `dst`, which needs one word beyond the longer one; returns
/// the significant length.
fn add_assign(dst: &mut [Word], init: &[Word], addend: &[Word]) -> usize {
    if init.len() >= addend.len() {
        add_scaled(dst, init, 1, addend)
    } else {
        add_scaled(dst, addend, 1, init)
    }
}

/// `p * u` into the head of `buf`, which is left zeroed by a zero factor.
fn mul_into(buf: &mut [Word], p: &[Word], u: &[Word], memory: &mut Memory) {
    let len = p.len() + u.len();
    buf[..len].fill(0);
    let zero = |w: &[Word]| w == [0];
    if !zero(p) && !zero(u) {
        mul::multiply(&mut buf[..len], p, u, memory);
    }
}

/// `p*u + q*v` through the two product buffers; returns the buffer holding the sum
/// (untrimmed).
fn product_sum<'a>(
    buf0: &'a mut [Word],
    buf1: &'a mut [Word],
    p: &[Word],
    u: &[Word],
    q: &[Word],
    v: &[Word],
    memory: &mut Memory,
) -> &'a mut [Word] {
    let (lp, lq) = (p.len() + u.len(), q.len() + v.len());
    debug_assert!(buf0.len() >= lp.max(lq) && buf1.len() >= lp.max(lq));
    mul_into(buf0, p, u, memory);
    mul_into(buf1, q, v, memory);
    // the sum of two products of equal length may carry into one more word
    if lp >= lq {
        if add::add_in_place(&mut buf0[..lp], &buf1[..lq]) {
            buf0[lp] = 1;
            &mut buf0[..lp + 1]
        } else {
            &mut buf0[..lp]
        }
    } else if add::add_in_place(&mut buf1[..lq], &buf0[..lp]) {
        buf1[lq] = 1;
        &mut buf1[..lq + 1]
    } else {
        &mut buf1[..lq]
    }
}

/// `u * m1 + v * m2` with word multipliers into `dst` (two words of headroom beyond
/// the longer entry); returns the significant length.
fn scaled_sum(dst: &mut [Word], u: &[Word], m1: Word, v: &[Word], m2: Word) -> usize {
    // the longer entry is scaled in place, the shorter one is accumulated into it
    let (u, m1, v, m2) = if u.len() >= v.len() {
        (u, m1, v, m2)
    } else {
        (v, m2, u, m1)
    };
    let len = u.len();
    dst[..len].copy_from_slice(u);
    // mul_word_in_place leaves the words untouched for a zero multiplier
    let carry = if m1 == 0 {
        dst[..len].fill(0);
        0
    } else {
        mul::mul_word_in_place(&mut dst[..len], m1)
    };
    dst[len] = carry;
    dst[len + 1] = 0;
    debug_assert_zero!(mul::add_mul_word_in_place(&mut dst[..len + 2], m2, v));
    locate_top_word_plus_one(&dst[..len + 2])
}

/// One exact Euclid step `(x, y) <- (y, x mod y)`. The remainder is left trimmed in
/// the low words of `x`; the quotient is copied into `qout`, which needs room for
/// `x.len() - y.len() + 1` words. Returns the lengths of the remainder and of the
/// quotient.
fn euclid_step(
    x: &mut [Word],
    y: &mut [Word],
    qout: &mut [Word],
    memory: &mut Memory,
) -> (usize, usize) {
    debug_assert!(y.len() >= 2);
    let (shift, fast_div_top) = div::normalize(y);
    let q_top = div::div_rem_unshifted_in_place(x, y, shift, fast_div_top, memory);
    let (r, q_lo) = x.split_at_mut(y.len());
    debug_assert_zero!(shift::shr_in_place(y, shift));
    debug_assert_zero!(shift::shr_in_place(r, shift));
    let r_len = locate_top_word_plus_one(r);
    debug_assert!(qout.len() > q_lo.len());
    qout[..q_lo.len()].copy_from_slice(q_lo);
    qout[q_lo.len()] = q_top;
    (r_len, locate_top_word_plus_one(&qout[..q_lo.len() + 1]))
}

/// Whether the division step just taken keeps the level above its rule, checked on
/// the bound `R_new <= 2 * q * R_old` for the row sums after the step. The quotient
/// sits in `qbuf[..q_len]`; the tail of the buffer takes the gap and the floor sum,
/// `prod` and `acc` are scratch.
#[allow(clippy::too_many_arguments)] // the scratch of a level travels in separate buffers
fn step_keeps_rule(
    mx: &Matrix,
    rule: &Rule<'_>,
    qbuf: &mut [Word],
    q_len: usize,
    r: &[Word],
    y: &[Word],
    prod: &mut [Word],
    acc: &mut [Word],
    memory: &mut Memory,
) -> bool {
    if rule.mult.is_zero() {
        return true;
    }
    let rl = row_sum_bound(mx, acc);
    // bound B = 2 * q * R_old -> prod
    let lb = q_len + rl;
    prod[..lb].fill(0);
    mul::multiply(&mut prod[..lb], &qbuf[..q_len], &acc[..rl], memory);
    let carry = mul::mul_word_in_place(&mut prod[..lb], 2);
    prod[lb] = carry;
    let bound = &prod[..lb + 1];

    // the gap after the step is y - r: it must stay above (mult + 1) * bound
    let gap = &mut qbuf[q_len..q_len + y.len()];
    gap.copy_from_slice(y);
    let borrow = add::sub_in_place(gap, r);
    debug_assert!(!borrow);
    let gap = &gap[..locate_top_word_plus_one(gap)];
    let bl = match scale_up(acc, bound, rule.mult.add_up(Scaled::ONE)) {
        Some(bl) => bl,
        None => return false,
    };
    if cmp_zero_ok(gap, &acc[..bl]).is_le() {
        return false;
    }
    // the remainder must stay above mult * bound + floor. A sum that does not fit
    // in the tail of the quotient buffer exceeds the remainder: the bound then has
    // at least `x.len() - q_len + 2` words and the remainder at most
    // `x.len() - q_len + 1`.
    let bl = match scale_up(acc, bound, rule.mult) {
        Some(bl) => bl,
        None => return false,
    };
    if q_len + bl + 1 > qbuf.len() {
        return false;
    }
    let len = add_assign(&mut qbuf[q_len..], &acc[..bl], rule.floor);
    cmp_zero_ok(r, &qbuf[q_len..q_len + len]).is_gt()
}

/// `M <- step(q) * M`: one Euclid step with the quotient held in `qbuf[..q_len]`.
/// `prod` and `acc` are scratch (the quotient is consumed).
fn compose_quotient(
    mx: &mut Matrix,
    qbuf: &mut [Word],
    q_len: usize,
    prod: &mut [Word],
    acc: &mut [Word],
    memory: &mut Memory,
) {
    // new c = b + q*d
    let lp = q_len + mx.d.len;
    prod[..lp].fill(0);
    mul::multiply(&mut prod[..lp], &qbuf[..q_len], mx.d.as_slice(), memory);
    let lc = add_assign(acc, mx.b.as_slice(), &prod[..lp]);
    // new d = a + q*c
    let lp = q_len + mx.c.len;
    prod[..lp].fill(0);
    mul::multiply(&mut prod[..lp], &qbuf[..q_len], mx.c.as_slice(), memory);
    let ld = add_assign(qbuf, mx.a.as_slice(), &prod[..lp]);

    // new a = d, new b = c: the old columns of a and b take the new entries
    mx.exchange_pair();
    mx.c.write(&acc[..lc]);
    mx.d.write(&qbuf[..ld]);
    mx.odd ^= true;
}

/// `mx <- R * mx` with the word-sized matrix `R = (a, b, c, d)` of a Lehmer round
/// that composed an even number of sub-steps (`exchanged` is false) or an odd one
/// (the odd matrix is stored as the even one on the exchanged pair, as for the
/// level matrix in [lehmer_round]). The entries are computed into scratch before
/// anything is written: the function returns false, leaving `mx` alone, when an
/// entry would outgrow the columns of `mx` — the pending matrix of a level is
/// then composed into the matrix of the level first, which leaves room for the
/// round. `tx` and `ty` need `cap + 2` words.
#[allow(clippy::too_many_arguments)] // the scratch of a level travels in separate buffers
fn compose_round(
    mx: &mut Matrix,
    a: Word,
    b: Word,
    c: Word,
    d: Word,
    exchanged: bool,
    tx: &mut [Word],
    ty: &mut [Word],
) -> bool {
    debug_assert!(mx.cap() <= PENDING_CAP);
    debug_assert!(tx.len() >= mx.cap() + 2 && ty.len() >= mx.cap() + 2);
    // the odd round acts on the exchanged pair: swap what it reads
    let (ea, eb, ec, ed): (&[Word], &[Word], &[Word], &[Word]) = if exchanged {
        (mx.d.as_slice(), mx.c.as_slice(), mx.b.as_slice(), mx.a.as_slice())
    } else {
        (mx.a.as_slice(), mx.b.as_slice(), mx.c.as_slice(), mx.d.as_slice())
    };
    let (ra, rb, rc, rd) = if exchanged {
        (d, c, b, a)
    } else {
        (a, b, c, d)
    };
    // the new entries are the sums of products of an entry and a multiplier
    let mut t0 = [0; PENDING_CAP + 2];
    let mut t1 = [0; PENDING_CAP + 2];
    let lc = scaled_sum(tx, ea, rc, ec, rd);
    let la = scaled_sum(ty, ea, ra, ec, rb);
    let ld = scaled_sum(&mut t0, eb, rc, ed, rd);
    let lb = scaled_sum(&mut t1, eb, ra, ed, rb);
    let cap = mx.cap();
    if lc > cap || la > cap || ld > cap || lb > cap {
        return false;
    }
    mx.odd ^= exchanged;
    mx.a.write(&ty[..la]);
    mx.b.write(&t1[..lb]);
    mx.c.write(&tx[..lc]);
    mx.d.write(&t0[..ld]);
    true
}

/// Compose the pending matrix of a level's Lehmer rounds into the matrix of the
/// level and reset it to the identity.
#[allow(clippy::too_many_arguments)] // the scratch of a level travels in separate buffers
fn flush_pending(
    pending: &mut Matrix,
    mx: &mut Matrix,
    tx: &mut [Word],
    ty: &mut [Word],
    tm: &mut [Word],
    memory: &mut Memory,
) {
    if !pending.is_identity() {
        compose(mx, pending, tx, ty, tm, memory);
        pending.reset();
    }
}

/// `M <- m * M` with a matrix of multi-word entries.
///
/// For an odd `m` the formulas of the even step are those of the odd step on the
/// matrix of the exchanged pair: the columns of `M` trade places first.
fn compose(
    mx: &mut Matrix,
    m: &Matrix,
    tx: &mut [Word],
    ty: &mut [Word],
    tm: &mut [Word],
    memory: &mut Memory,
) {
    if mx.is_identity() {
        // the first step of the level: its matrix is the matrix of the child
        mx.a.write(m.a.as_slice());
        mx.b.write(m.b.as_slice());
        mx.c.write(m.c.as_slice());
        mx.d.write(m.d.as_slice());
        mx.odd = m.odd;
        return;
    }
    if m.odd {
        mx.exchange_pair();
    }
    let (ma, mb, mc, md) = m.entries();
    // new c = a*mc + c*md and new a = a*ma + c*mb: c is parked until both are
    // computed, since each reads the old a and c
    let (a, c) = (mx.a.as_slice(), mx.c.as_slice());
    let sum = product_sum(tx, ty, a, mc, c, md, memory);
    let lc = locate_top_word_plus_one(sum);
    tm[..lc].copy_from_slice(&sum[..lc]);
    let sum = product_sum(tx, ty, a, ma, c, mb, memory);
    let la = locate_top_word_plus_one(sum);
    mx.a.write(&sum[..la]);
    mx.c.write(&tm[..lc]);
    // new d = b*mc + d*md, then new b = b*ma + d*mb
    let (b, d) = (mx.b.as_slice(), mx.d.as_slice());
    let sum = product_sum(tx, ty, b, mc, d, md, memory);
    let ld = locate_top_word_plus_one(sum);
    tm[..ld].copy_from_slice(&sum[..ld]);
    let sum = product_sum(tx, ty, b, ma, d, mb, memory);
    let lb = locate_top_word_plus_one(sum);
    mx.d.write(&tm[..ld]);
    mx.b.write(&sum[..lb]);
    mx.odd ^= m.odd;
}

/// `p*u - q*v` into `buf0` with its sign (`true` when negative); returns the
/// significant length. `buf1` is scratch.
fn signed_product_difference(
    buf0: &mut [Word],
    buf1: &mut [Word],
    p: &[Word],
    u: &[Word],
    q: &[Word],
    v: &[Word],
    memory: &mut Memory,
) -> (bool, usize) {
    let (lp, lq) = (p.len() + u.len(), q.len() + v.len());
    debug_assert!(buf0.len() >= lp.max(lq) && buf1.len() >= lp.max(lq));
    mul_into(buf0, p, u, memory);
    mul_into(buf1, q, v, memory);
    let len0 = locate_top_word_plus_one(&buf0[..lp]);
    let len1 = locate_top_word_plus_one(&buf1[..lq]);
    match cmp_zero_ok(&buf0[..len0], &buf1[..len1]) {
        cmp::Ordering::Greater => {
            debug_assert_zero!(add::sub_in_place(&mut buf0[..len0], &buf1[..len1]));
            (false, locate_top_word_plus_one(&buf0[..len0]))
        }
        cmp::Ordering::Less => {
            debug_assert_zero!(add::sub_in_place(&mut buf1[..len1], &buf0[..len0]));
            buf0[..len1].copy_from_slice(&buf1[..len1]);
            (true, len1)
        }
        cmp::Ordering::Equal => (false, 0),
    }
}

/// Place `out * 2^(k words) + low` into `dst`, which the result fits; returns its
/// significant length. The words above the result are zero.
fn assemble(dst: &mut [Word], out: &[Word], k: usize, low: &[Word], negative: bool) -> usize {
    dst[..k].fill(0);
    dst[k..k + out.len()].copy_from_slice(out);
    dst[k + out.len()..].fill(0);
    if !low.is_empty() {
        debug_assert!(low.len() <= dst.len());
        if negative {
            if add::sub_in_place(&mut dst[..low.len()], low) {
                // the result is non-negative: a word above takes the borrow
                let i = (low.len()..dst.len())
                    .find(|&i| dst[i] != 0)
                    .expect("negative result");
                dst[i] -= 1;
                dst[low.len()..i].fill(Word::MAX);
            }
        } else if add::add_in_place(&mut dst[..low.len()], low) {
            let i = (low.len()..dst.len())
                .find(|&i| dst[i] != Word::MAX)
                .expect("overflow");
            dst[i] += 1;
            dst[low.len()..i].fill(0);
        }
    }
    locate_top_word_plus_one(dst)
}

/// Apply the matrix of a child to the operands of the level.
///
/// The child reduced the top words of the operands: `(out1, out2)` is its
/// result on the pair `(u, v)` cut off above the low `k` words (`u` is `x`, or
/// `y` for an odd matrix), so by linearity the new operands are
/// `out * 2^k + M (low u, low v)` and only the low words go through the
/// products. The first output (the larger remainder) goes back to the slot of
/// `u`, the second one to the slot of `v`; an odd matrix thus leaves the pair
/// exchanged, like a Lehmer round with an odd sub-step count, and the caller
/// restores the order. Returns the significant lengths; the words above them
/// are zero. `tx`, `ty` and `tm` are scratch.
#[allow(clippy::too_many_arguments)] // the scratch of a level travels in separate buffers
fn apply_matrix(
    m: &Matrix,
    x: &mut [Word],
    y: &mut [Word],
    k: usize,
    out1: &[Word],
    out2: &[Word],
    tx: &mut [Word],
    ty: &mut [Word],
    tm: &mut [Word],
    memory: &mut Memory,
) -> (usize, usize) {
    // the larger result goes to the slot of `u`, where it fits like the
    // remainder it is: below the initial operand of that slot
    debug_assert!(if m.odd {
        k + out1.len() <= y.len() && k + out2.len() <= x.len()
    } else {
        k + out1.len() <= x.len() && k + out2.len() <= y.len()
    });
    let (negative1, l1, negative2, l2) = {
        let (u, v): (&[Word], &[Word]) = if m.odd { (y, x) } else { (x, y) };
        // low1 = a*lo(u) - b*lo(v), parked in tm; low2 = d*lo(v) - c*lo(u) in tx
        let (ma, mb, mc, md) = m.entries();
        let (negative1, l1) = signed_product_difference(tx, ty, ma, &u[..k], mb, &v[..k], memory);
        tm[..l1].copy_from_slice(&tx[..l1]);
        let (negative2, l2) = signed_product_difference(tx, ty, md, &v[..k], mc, &u[..k], memory);
        (negative1, l1, negative2, l2)
    };
    let (dst1, dst2): (&mut [Word], &mut [Word]) = if m.odd { (y, x) } else { (x, y) };
    let len1 = assemble(dst1, out1, k, &tm[..l1], negative1);
    let len2 = assemble(dst2, out2, k, &tx[..l2], negative2);
    (len1, len2)
}

/// Transform the Bézout coefficients of the top level along with the operands:
/// the coefficient of out1 is `a*t(u) + b*t(v)`, the one of out2
/// `d*t(v) + c*t(u)`, with `t(u)`, `t(v)` the coefficients of `u`, `v`. The
/// coefficients follow their operands into the slots of `u` and `v`.
fn apply_coefficients(
    m: &Matrix,
    co: &mut Coefficients<'_>,
    tx: &mut [Word],
    ty: &mut [Word],
    tm: &mut [Word],
    memory: &mut Memory,
) {
    let (tu, tv, lu, lv) = if m.odd {
        (&*co.t1, &*co.t0, co.t1_len, co.t0_len)
    } else {
        (&*co.t0, &*co.t1, co.t0_len, co.t1_len)
    };
    let (ma, mb, mc, md) = m.entries();
    let sum = product_sum(tx, ty, ma, &tu[..lu], mb, &tv[..lv], memory);
    let l1 = locate_top_word_plus_one(sum);
    tm[..l1].copy_from_slice(&sum[..l1]);
    let sum = product_sum(tx, ty, md, &tv[..lv], mc, &tu[..lu], memory);
    let l2 = locate_top_word_plus_one(sum);
    let (dst1, dst2): (&mut [Word], &mut [Word]) = if m.odd {
        (&mut *co.t1, &mut *co.t0)
    } else {
        (&mut *co.t0, &mut *co.t1)
    };
    // the words above the coefficients stay zero, as the accumulate of the
    // division step relies on
    dst1[l1..].fill(0);
    dst1[..l1].copy_from_slice(&tm[..l1]);
    dst2[l2..].fill(0);
    dst2[..l2].copy_from_slice(&sum[..l2]);
    if m.odd {
        co.t1_len = l1;
        co.t0_len = l2;
    } else {
        co.t0_len = l1;
        co.t1_len = l2;
    }
}

/// Whether the level's pair crossed its rule. `pending` is the bound of the
/// matrix of the Lehmer rounds not yet composed into `mx` ([`Scaled::ONE`] when
/// there are none): the bound of the composed matrix is at most the product of
/// the two bounds, so the bound of `mx` is scaled by it before the rule is
/// checked against it.
#[allow(clippy::too_many_arguments)] // the scratch of a level travels in separate buffers
fn rule_fired(
    mx: &Matrix,
    pending: Scaled,
    x: &[Word],
    y: &[Word],
    rule: &Rule<'_>,
    tx: &mut [Word],
    ty: &mut [Word],
    tm: &mut [Word],
) -> bool {
    if rule.mult.is_zero() {
        return false;
    }
    let mut rl = row_sum_bound(mx, tm);
    if pending != Scaled::ONE {
        let l = match scale_up(ty, &tm[..rl], pending) {
            Some(l) => l,
            None => return true,
        };
        tm[..l].copy_from_slice(&ty[..l]);
        rl = l;
    }
    let bl = match scale_up(tx, &tm[..rl], rule.mult) {
        Some(bl) => bl,
        None => return true,
    };
    // y <= floor + mult * R
    let len = add_assign(ty, &tx[..bl], rule.floor);
    if cmp_zero_ok(y, &ty[..len]).is_le() {
        return true;
    }
    // x - y <= (mult + 1) * R, i.e. x <= y + mult * R + R
    let len = add_assign(ty, &tx[..bl], &tm[..rl]);
    let len = add_assign(tx, &ty[..len], y);
    cmp_zero_ok(x, &tx[..len]).is_le()
}

/// Derive the rule of a child working on the top `k` words cut off from this level's
/// operands: the child's composed steps then keep this level above its own rule
/// (`matrix` is `None` at the top level, where the child keeps the operands a valid
/// pair). `tm` is scratch.
fn child_rule<'a>(
    matrix: Option<&Matrix<'_>>,
    rule: &Rule<'_>,
    k: usize,
    floor_buf: &'a mut [Word],
    tm: &mut [Word],
) -> Rule<'a> {
    let (rho, mult_p) = match matrix {
        Some(mx) => {
            let rl = row_sum_bound(mx, tm);
            (Scaled::ratio_up(&tm[..rl], k * WORD_BITS_USIZE), rule.mult)
        }
        None => (
            Scaled::ratio_up(&[2 * TOP_MARGIN], k * WORD_BITS_USIZE),
            Scaled::from_word(TOP_MARGIN),
        ),
    };
    // mult_c = 1 + (mult_p + 1) * rho
    let mult = mult_p.add_up(Scaled::ONE).mul_up(rho).add_up(Scaled::ONE);

    // floor_c = floor_p >> k + 1 (the floor is below the operands, so it fits)
    let src = &rule.floor[k.min(rule.floor.len())..];
    debug_assert!(src.len() < floor_buf.len());
    floor_buf[..src.len()].copy_from_slice(src);
    floor_buf[src.len()..].fill(0);
    let carry = add::add_one_in_place(&mut floor_buf[..src.len() + 1]);
    debug_assert!(!carry);
    let len = locate_top_word_plus_one(floor_buf);
    Rule {
        floor: &floor_buf[..len],
        mult,
    }
}

/// The bound on the row and column sums of the matrix of a level (see
/// [row_sum_bound]) as a [`Scaled`] number.
fn scaled_row_bound(mx: &Matrix, tm: &mut [Word]) -> Scaled {
    let rl = row_sum_bound(mx, tm);
    Scaled::ratio_up(&tm[..rl], 0)
}

/// The factor the pending matrix of a level's Lehmer rounds contributes to the
/// bound on the row sums of its matrix: its own row sums, or one for the identity
/// (whose row sums are one, not the two that [row_sum_bound] would report).
fn pending_bound(pending: &Matrix, tm: &mut [Word]) -> Scaled {
    if pending.is_identity() {
        Scaled::ONE
    } else {
        scaled_row_bound(pending, tm)
    }
}

/// The certified margin of the Lehmer rounds at an inner level: `row` is the
/// bound of the matrix of the level as composed so far, `pending` that of the
/// rounds still pending (see [pending_bound]), both as [`Scaled`] numbers so
/// that the margin costs a constant time per round whatever the size of the
/// entries; the bounds of the margin are rounded up to words for the same
/// reason. The product of the two bounds is what the matrix of the level may
/// have grown to once the round is composed (see [`Margin`]).
fn level_margin(rule: &Rule<'_>, row: Scaled, pending: Scaled, alignment: usize) -> Margin {
    // (row * pending) / 2^alignment: an exact scaling of two rounded-up bounds
    let ratio = Scaled {
        mant: row.mant,
        exp: row.exp - alignment as isize,
    };
    let pending_row = rule.mult.mul_up(pending);
    let row = pending_row.mul_up(ratio);
    let row1 = pending_row.add_up(pending).mul_up(ratio);
    Margin {
        floor: ceil_shift(rule.floor, alignment),
        row: Fix::new(row.mant(), row.exp()),
        row1: Fix::new(row1.mant(), row1.exp()),
    }
}

/// One exact Euclid step `(x, y) <- (y, x mod y)` for the level.
///
/// At inner levels the step is undone when its outcome crosses the stop rule: such a
/// step cannot be certified for the parent. The quotient is formed in `qbuf`. Returns
/// the status and the length of the remainder left in the low words of `x`.
#[allow(clippy::too_many_arguments)] // the scratch of a level travels in separate buffers
fn division_step(
    x: &mut [Word],
    y: &mut [Word],
    matrix: Option<&mut Matrix<'_>>,
    coeff: Option<&mut Coefficients<'_>>,
    rule: Option<&Rule<'_>>,
    qbuf: &mut [Word],
    prod: &mut [Word],
    acc: &mut [Word],
    memory: &mut Memory,
) -> (Step, usize) {
    let x_len = x.len();
    let (r_len, q_len) = euclid_step(x, y, qbuf, memory);

    if let (Some(mx), Some(rule)) = (matrix.as_deref(), rule) {
        let keeps = step_keeps_rule(mx, rule, qbuf, q_len, &x[..r_len], y, prod, acc, memory);
        if !keeps {
            // undo the step: x = q * y + r
            let lp = q_len + y.len();
            prod[..lp].fill(0);
            mul::multiply(&mut prod[..lp], &qbuf[..q_len], y, memory);
            let carry = add::add_in_place(&mut prod[..lp], &x[..r_len]);
            debug_assert!(!carry);
            debug_assert!(locate_top_word_plus_one(&prod[..lp]) <= x_len);
            x.copy_from_slice(&prod[..x_len]);
            return (Step::RolledBack, r_len);
        }
    }

    if let Some(mx) = matrix {
        compose_quotient(mx, qbuf, q_len, prod, acc, memory);
    }
    if let Some(co) = coeff {
        // t0 += q * t1, then the coefficients exchange roles with the operands
        if co.t1_len > 0 {
            let len = q_len + co.t1_len;
            let carry = mul::add_signed_mul(
                &mut co.t0[..len],
                Sign::Positive,
                &qbuf[..q_len],
                &co.t1[..co.t1_len],
                memory,
            );
            co.t0_len = settle_coeff_carry(co.t0, len, co.t0_len, carry as Word);
        }
        co.swap();
    }
    (Step::Kept, r_len)
}

/// One Lehmer round for the level.
///
/// `bounds` carries, for an inner level, the two bounds the certified margin of
/// its rounds needs: the row sums of the matrix of the level as composed so far,
/// and the factor of its pending matrix (see [level_margin]). The top level has
/// none and keeps the tight margin of the parent module instead.
fn lehmer_round(
    mut x: &mut [Word],
    mut y: &mut [Word],
    coeff: Option<&mut Coefficients<'_>>,
    rule: &Rule<'_>,
    bounds: Option<(Scaled, Scaled)>,
) -> Round {
    // The top level of the partial gcd keeps the tight margin of the parent module;
    // inner levels use the certified margin of their rule.
    let bound_stop = bounds.is_none() && !rule.floor.is_empty();

    let (a, b, c, d) = if x.len() < MIN_DWORD_GUESS_LEN {
        let (x_hi, y_hi, alignment) = highest_word_normalized(x, y);
        let margin = bounds.map(|(row, pending)| level_margin(rule, row, pending, alignment));
        let stop = if bound_stop {
            Some(shift::shr_to_word(rule.floor, alignment))
        } else {
            None
        };
        lehmer_guess(x_hi, y_hi, stop, margin)
    } else {
        let (x_hi, y_hi, alignment) = highest_dword_normalized(x, y);
        let margin = bounds.map(|(row, pending)| level_margin(rule, row, pending, alignment));
        let stop = if bound_stop {
            Some(shift::shr_to_dword(rule.floor, alignment))
        } else {
            None
        };
        lehmer_guess_dword(x_hi, y_hi, stop, margin)
    };

    if b == 0 {
        // The guess composed nothing: the level takes an exact step instead, which
        // is checked against the rule exactly (and undone when it crosses it).
        return Round::GuessFailed;
    }

    // The guess may stop after any number of sub-steps. With an odd count the
    // first output is the new remainder and the second one the previous
    // remainder, so the operands exchange their roles (the remainders strictly
    // decrease, so the two outputs are never equal).
    lehmer_step(x, y, a, b, c, d);
    x = trim_leading_zeros(x);
    y = trim_leading_zeros(y);
    let exchanged = cmp_zero_ok(x, y).is_le();

    if let Some(co) = coeff {
        // (t0, t1) = (a*t0 + b*t1, c*t0 + d*t1)
        let tmax = co.t0_len.max(co.t1_len);
        let (carry0, carry1) = lehmer_ext_step(co.t0, co.t1, tmax, a, b, c, d);
        if carry0 > 0 {
            co.t0[tmax] = carry0;
            co.t0_len = tmax + 1;
        } else {
            co.t0_len = locate_top_word_plus_one(&co.t0[..tmax]);
        }
        if carry1 > 0 {
            co.t1[tmax] = carry1;
            co.t1_len = tmax + 1;
        } else {
            co.t1_len = locate_top_word_plus_one(&co.t1[..tmax]);
        }
        if exchanged {
            co.swap();
        }
    }

    Round::Composed {
        a,
        b,
        c,
        d,
        exchanged,
    }
}

/// Crossover calibration of the recursion threshold: the Lehmer rounds of the
/// parent module against the recursive half reduction, on random and
/// Fibonacci-shaped operands, for the three drivers. The results of both must
/// agree bit for bit.
///
/// Run with:
///   cargo bench -p dashu-int --features tuning --bench tuning -- crossover_half_gcd
///
/// The timing build reads the threshold variables on every dispatch of the
/// multiplication and division kernels, which slows both sides of the table:
/// read it as a relative comparison, and confirm the default against the
/// criterion bench of a plain release build.
#[cfg(feature = "tuning")]
pub(crate) mod tuning {
    use super::super::lehmer::{
        gcd_ext_in_place_with, gcd_in_place_with, memory_requirement_ext_up_to_with,
        memory_requirement_up_to_with, partial_gcd_in_place_with,
    };
    use super::*;
    use crate::ubig::UBig;
    use alloc::vec::Vec;
    use std::time::{Duration, Instant};

    /// Splitmix64, so that the operands do not depend on a random crate.
    struct Rng(u64);

    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }

        /// Random words of `len` words with a nonzero top word.
        fn words(&mut self, len: usize) -> Vec<Word> {
            let mut v: Vec<Word> = (0..len).map(|_| self.next() as Word).collect();
            if let Some(top) = v.last_mut() {
                *top |= 1 << (WORD_BITS - 1);
            }
            v
        }
    }

    /// The consecutive Fibonacci pair `(F(k+1), F(k))` by fast doubling.
    fn fib_pair(k: usize) -> (UBig, UBig) {
        let (mut fa, mut fb) = (UBig::ZERO, UBig::ONE);
        for bit in (0..usize::BITS - k.leading_zeros()).rev() {
            let t = &fb * 2u8 - &fa;
            let c = &fa * &t;
            let d = fa.sqr() + fb.sqr();
            if (k >> bit) & 1 == 0 {
                fa = c;
                fb = d;
            } else {
                fa = d.clone();
                fb = c + d;
            }
        }
        (fb, fa)
    }

    /// An ordered pair of `n` words: two random operands, or the top words of a
    /// consecutive Fibonacci pair (every quotient of its sequence is small).
    fn operands(shape: &str, n: usize, rng: &mut Rng) -> (Vec<Word>, Vec<Word>) {
        let (a, b) = if shape == "fib" {
            // F(k) has about k * log2(phi) ~ 0.6942 * k bits
            let mut k = n * WORD_BITS_USIZE * 10_000 / 6942;
            loop {
                let (a, b) = fib_pair(k);
                let (a, b) = (a.as_words(), b.as_words());
                if a.len() >= n && b.len() >= n {
                    break (a[a.len() - n..].to_vec(), b[b.len() - n..].to_vec());
                }
                k += 1 + n / 4;
            }
        } else {
            (rng.words(n), rng.words(n))
        };
        // the drivers take the larger operand first
        if crate::cmp::cmp_same_len(&a, &b).is_lt() {
            (b, a)
        } else {
            (a, b)
        }
    }

    /// Run a driver on fresh copies of the operands, keeping the best time of
    /// `reps` runs; returns the time with the driver's result.
    fn best_of(
        x: &[Word],
        y: &[Word],
        layout: Layout,
        reps: usize,
        mut driver: impl FnMut(&mut [Word], &mut [Word], &mut Memory) -> Vec<Word>,
    ) -> (Duration, Vec<Word>) {
        let mut best = Duration::MAX;
        let mut result = Vec::new();
        for _ in 0..reps {
            let (mut a, mut b) = (x.to_vec(), y.to_vec());
            let allocation = &mut memory::MemoryAllocation::new(layout);
            let start = Instant::now();
            let r = driver(&mut a, &mut b, &mut allocation.memory());
            best = best.min(start.elapsed());
            result = r;
        }
        (best, result)
    }

    fn crossover_half_gcd() {
        let sizes: &[usize] = &[64, 128, 256, 512, 1024, 2048, 4096, 8192];
        let reps = 5;

        // warm the caches and the clock up, so that the first row is not
        // measured on a cold core
        let mut rng = Rng(0x0BF3_76C2_51E8_4A7D);
        let (x, y) = operands("random", 512, &mut rng);
        let layout = memory_requirement_up_to_with(512, 512, usize::MAX);
        let warmup = Instant::now();
        while warmup.elapsed().as_millis() < 300 {
            best_of(&x, &y, layout, 1, |a, b, memory| {
                let (len, _) = gcd_in_place_with(a, b, memory, usize::MAX);
                a[..len].to_vec()
            });
        }

        for shape in ["random", "fib"] {
            let mut rng = Rng(0x1234_5678_9ABC_DEF0);
            println!();
            println!("{shape} operands: Lehmer rounds vs half reduction, best of {reps}");
            println!(
                "{:>8} | {:>12} {:>12} {:>7} | {:>12} {:>12} {:>7} | {:>12} {:>12} {:>7}",
                "words",
                "gcd lehmer",
                "gcd half",
                "ratio",
                "ext lehmer",
                "ext half",
                "ratio",
                "part lehmer",
                "part half",
                "ratio"
            );
            for &n in sizes {
                let (x, y) = operands(shape, n, &mut rng);
                let bound = x[..n / 2].to_vec();
                let lehmer_only = usize::MAX;
                let mut results = Vec::new();
                let mut times = [Duration::ZERO; 6];
                for (i, threshold) in [lehmer_only, THRESHOLD_HALF_GCD_DEFAULT]
                    .into_iter()
                    .enumerate()
                {
                    let concat = |a: &[Word], b: &[Word]| [a, b].concat();
                    let (t, r) = best_of(
                        &x,
                        &y,
                        memory_requirement_up_to_with(n, n, threshold),
                        reps,
                        |a, b, memory| {
                            let (len, _) = gcd_in_place_with(a, b, memory, threshold);
                            a[..len].to_vec()
                        },
                    );
                    times[i] = t;
                    results.push(r);
                    let (t, r) = best_of(
                        &x,
                        &y,
                        memory_requirement_ext_up_to_with(n, n, threshold),
                        reps,
                        |a, b, memory| {
                            // the gcd is left in rhs and the coefficient of rhs in lhs
                            let (len, coef, sign) = gcd_ext_in_place_with(a, b, memory, threshold);
                            let mut r = b[..len].to_vec();
                            r.extend_from_slice(&a[..coef]);
                            r.push(matches!(sign, Sign::Negative) as Word);
                            r
                        },
                    );
                    times[2 + i] = t;
                    results.push(r);
                    let (t, r) = best_of(
                        &x,
                        &y,
                        memory_requirement_up_to_with(n, n, threshold),
                        reps,
                        |a, b, memory| {
                            let (prev, curr, in_rhs) =
                                partial_gcd_in_place_with(a, b, &bound, memory, threshold);
                            if in_rhs {
                                concat(&a[..prev], &b[..curr])
                            } else {
                                concat(&b[..prev], &a[..curr])
                            }
                        },
                    );
                    times[4 + i] = t;
                    results.push(r);
                }
                for (op, name) in ["gcd", "gcd_ext", "partial_euclid"].iter().enumerate() {
                    assert_eq!(
                        results[op],
                        results[op + 3],
                        "{shape} {n} words: the results of {name} differ"
                    );
                }
                let us = |t: Duration| t.as_secs_f64() * 1e6;
                let ratio = |i: usize| times[i].as_secs_f64() / times[i + 1].as_secs_f64();
                println!(
                    "{:>8} | {:>12.1} {:>12.1} {:>6.2}x | {:>12.1} {:>12.1} {:>6.2}x | {:>12.1} {:>12.1} {:>6.2}x",
                    n,
                    us(times[0]), us(times[1]), ratio(0),
                    us(times[2]), us(times[3]), ratio(2),
                    us(times[4]), us(times[5]), ratio(4),
                );
            }
        }
    }

    pub(crate) fn run(name: &str) -> Result<(), String> {
        match name {
            "crossover_half_gcd" => crossover_half_gcd(),
            _ => return Err(format!("{name} is unavailable on this target or feature set")),
        }
        Ok(())
    }
}

#[cfg(test)]
#[allow(clippy::too_many_arguments)] // the scratch of a level travels in separate buffers
fn probe_step(
    kind: &str,
    matrix: Option<&Matrix<'_>>,
    pending: &Matrix,
    x: &[Word],
    y: &[Word],
    rule: &Rule<'_>,
    tx: &mut [Word],
    ty: &mut [Word],
    tm: &mut [Word],
) {
    if !y.is_empty() && cmp_zero_ok(x, y).is_lt() {
        panic!("PROBE {} out of order: x {:?} y {:?}", kind, x, y);
    }

    if let Some(mx) = matrix {
        use crate::ibig::IBig;
        let pb = pending_bound(pending, tm);
        if rule_fired(mx, pb, x, y, rule, tx, ty, tm) {
            let rl = row_sum_bound(mx, tm);
            let (xb, yb, rb, fb) = (
                crate::ubig::UBig::from_words(x),
                crate::ubig::UBig::from_words(y),
                crate::ubig::UBig::from_words(&tm[..rl]),
                crate::ubig::UBig::from_words(rule.floor),
            );
            // value(s) = mant * 2^exp: keep the negative exponents as shifts
            let scaled = |mant: Word, exp: isize| -> IBig {
                let v = IBig::from(mant);
                if exp >= 0 {
                    v << exp as usize
                } else {
                    v
                }
            };
            let shift = (-rule.mult.exp.min(0) - pb.exp.min(0)) as usize;
            let prod = scaled(rule.mult.mant, rule.mult.exp)
                * scaled(pb.mant, pb.exp)
                * IBig::from(rb.clone());
            let m = (&prod >> shift).clone();
            let m1 =
                (&prod + scaled(rule.mult.mant, rule.mult.exp) * IBig::from(rb.clone())) >> shift;
            let c1 = IBig::from(yb.clone()) - IBig::from(fb.clone()) - &m;
            let c2 = IBig::from(&xb - &yb) - &m1;
            panic!(
                "PROBE {} rule violated: lens {} {} bits {} {} ; mult {}:{} pb {}:{} R bits {} ; m bits {} ; c1 {:?} c2 {:?}",
                kind, x.len(), y.len(), xb.bit_len(), yb.bit_len(), rule.mult.mant, rule.mult.exp, pb.mant, pb.exp, rb.bit_len(), m.bit_len(), c1, c2
            );
        }
    }
}

/// Reduce the Euclid pair `(x, y)` (`x > y > 0`, trimmed) in place until the smaller
/// element has at most `target` words, the sequence ends, or the stop rule fires.
///
/// `matrix` receives the composed matrix (every level but the top one), `coeff` the
/// Bézout coefficients transformed along (top level of the extended gcd only).
/// Returns the significant lengths of the operands and whether they exchanged
/// their roles. The words above the significant lengths are left as they are:
/// only [step] clears them for the caller.
#[allow(clippy::too_many_arguments)] // the scratch of a level travels in separate buffers
fn reduce(
    x: &mut [Word],
    y: &mut [Word],
    target: usize,
    rule: Rule<'_>,
    mut matrix: Option<&mut Matrix<'_>>,
    mut coeff: Option<&mut Coefficients<'_>>,
    threshold: usize,
    memory: &mut Memory,
) -> (usize, usize, bool) {
    let (mut x, mut y) = (x, y);
    let mut swapped = false;
    // The stop rule of an inner level is only checked when the level starts: every
    // step it composes keeps it by construction (the certified margin of the
    // Lehmer rounds, the undo of a crossing division step, the rule derived for
    // a child), and the level stops when its child can no longer reduce.
    let mut check_rule = true;
    // The word-sized matrices of the Lehmer rounds of the level accumulate here
    // and are composed into the matrix of the level in bulk (see the module
    // documentation). `row_bound` caches the bound of the matrix of the level
    // while only Lehmer rounds run, and is dropped whenever the matrix changes
    // another way (the operands only shrink, so no child call follows a round).
    let mut pending_words = [0; 4 * PENDING_CAP];
    let mut pending = Matrix::new(&mut pending_words);
    let mut row_bound: Option<Scaled> = None;

    let n0 = x.len();
    // The top level of the extended gcd also multiplies the entries by the
    // coefficient buffers, which keep the size of the original larger operand: its
    // scratch is sized by that operand instead (`memory_requirement` of that size).
    let size = match coeff.as_deref() {
        Some(co) => n0.max(co.t0.len() - 1),
        None => n0,
    };
    let cap = cap_for(size);
    let (buf, mut memory) = memory.allocate_slice_fill::<Word>(scratch_len(size, cap), 0);
    let (tx, buf) = buf.split_at_mut(size + cap + 1);
    let (ty, buf) = buf.split_at_mut(size + cap + 1);
    let (tm, _) = buf.split_at_mut(size + cap + 1);

    'level: loop {
        // a truncated pair may be equal: the gap condition of the rule then fires
        debug_assert!(y.is_empty() || cmp_zero_ok(x, y).is_ge());
        if y.is_empty() || y.len() <= target {
            break;
        }
        match matrix.as_deref() {
            Some(mx) => {
                if check_rule && rule_fired(mx, Scaled::ONE, x, y, &rule, tx, ty, tm) {
                    break;
                }
            }
            None => {
                // the top level stops exactly at the bound of the partial gcd
                if cmp_zero_ok(y, rule.floor).is_le() {
                    break;
                }
            }
        }
        check_rule = false;

        // A level below twice the threshold runs the Lehmer rounds of the parent
        // module, whose certified margin keeps the rule.
        'advance: {
            if !recurses(x.len(), threshold) {
                // The bounds the certified margin of the rounds is computed from
                let bounds = match matrix.as_deref() {
                    Some(mx) => {
                        let row = *row_bound.get_or_insert_with(|| scaled_row_bound(mx, tm));
                        Some((row, pending_bound(&pending, tm)))
                    }
                    None => None,
                };
                match lehmer_round(x, y, coeff.as_deref_mut(), &rule, bounds) {
                    Round::GuessFailed => break 'advance,
                    Round::Composed {
                        a,
                        b,
                        c,
                        d,
                        exchanged,
                    } => {
                        if let Some(mx) = matrix.as_deref_mut() {
                            if !compose_round(&mut pending, a, b, c, d, exchanged, tx, ty) {
                                // the pending matrix is full: compose it into the
                                // matrix of the level, then the round fits again
                                flush_pending(&mut pending, mx, tx, ty, tm, &mut memory);
                                row_bound = Some(scaled_row_bound(mx, tm));
                                compose_round(&mut pending, a, b, c, d, exchanged, tx, ty);
                            }
                        }
                        if exchanged {
                            mem::swap(&mut x, &mut y);
                            swapped = !swapped;
                        }
                        x = trim_leading_zeros(x);
                        y = trim_leading_zeros(y);
                        #[cfg(test)]
                        probe_step("lehmer", matrix.as_deref(), &pending, x, y, &rule, tx, ty, tm);
                        continue 'level;
                    }
                }
            }

            let n = x.len();
            let k = (n + 1) / 2;
            let s = n - k;
            // A child works on the top `s` words down to half of them; it can only
            // make progress when the truncated smaller operand is longer than that.
            let recursive = y.len() > k + child_target(s);
            let reduced = if recursive {
                // Reduce the truncated pair (the top `s` words) by a child level,
                // whose matrix is applied to the full operands below.
                let (cols, mut rest) = memory.allocate_slice_fill::<Word>(3 * s + 1, 0);
                let (operands, floor_buf) = cols.split_at_mut(2 * s);
                let (cx, cy) = operands.split_at_mut(s);
                cx.copy_from_slice(&x[k..]);
                let cy_len = y.len() - k;
                cy[..cy_len].copy_from_slice(&y[k..]);
                let child = child_rule(matrix.as_deref(), &rule, k, floor_buf, tm);
                // the bound the child's rule is derived from is that of this matrix
                // alone: the rounds of the level all follow its child calls
                debug_assert!(pending.is_identity());

                let (mcols, mut rest) = rest.allocate_slice_fill::<Word>(4 * cap_for(s), 0);
                let mut m = Matrix::new(mcols);
                let (len1, len2, exchanged) = reduce(
                    cx,
                    &mut cy[..cy_len],
                    child_target(s),
                    child,
                    Some(&mut m),
                    None,
                    threshold,
                    &mut rest,
                );
                // the reduced top words: the larger one lives in `cy` when exchanged
                let (out1, out2): (&[Word], &[Word]) = if exchanged {
                    (&cy[..len1], &cx[..len2])
                } else {
                    (&cx[..len1], &cy[..len2])
                };

                if m.is_identity() {
                    // The child could not compose a step within its rule: the slack
                    // left to the rule of this level is a few bits at most. An inner
                    // level leaves them to its parent (which carries on with its own
                    // slack); the top level takes exact steps instead.
                    false
                } else {
                    apply_matrix(&m, x, y, k, out1, out2, tx, ty, tm, &mut rest);
                    if let Some(co) = coeff.as_deref_mut() {
                        apply_coefficients(&m, co, tx, ty, tm, &mut rest);
                    }
                    // an odd matrix leaves the new remainder in `y`: restore the order,
                    // the coefficients following their operands
                    if m.odd {
                        mem::swap(&mut x, &mut y);
                        if let Some(co) = coeff.as_deref_mut() {
                            co.swap();
                        }
                        swapped = !swapped;
                    }
                    x = trim_leading_zeros(x);
                    y = trim_leading_zeros(y);
                    if let Some(mx) = matrix.as_deref_mut() {
                        compose(mx, &m, tx, ty, tm, &mut rest);
                        row_bound = None;
                    }
                    #[cfg(test)]
                    probe_step("child", matrix.as_deref(), &pending, x, y, &rule, tx, ty, tm);
                    true
                }
            } else {
                false
            };
            if reduced {
                // the rule of the child kept this level above its own rule
                continue 'level;
            }
            if matrix.is_some() && recursive {
                break 'level;
            }
        }

        // the smaller operand lives in the low half, this is the top level whose
        // child gave up, or a Lehmer round composed nothing: one exact step,
        // which composes into the matrix of the level directly
        if let Some(mx) = matrix.as_deref_mut() {
            flush_pending(&mut pending, mx, tx, ty, tm, &mut memory);
            row_bound = None;
        }
        let (step, r_len) = division_step(
            x,
            y,
            matrix.as_deref_mut(),
            coeff.as_deref_mut(),
            Some(&rule),
            tx,
            ty,
            tm,
            &mut memory,
        );
        match step {
            Step::RolledBack => break,
            Step::Kept => {
                let r = &mut x[..r_len];
                x = mem::replace(&mut y, r);
                swapped = !swapped;
            }
        }
        // the step was checked against the rule (or is exact at the top level)
        #[cfg(test)]
        probe_step("division", matrix.as_deref(), &pending, x, y, &rule, tx, ty, tm);
    }
    // the rounds of a level that ended with Lehmer rounds compose into its matrix
    if let Some(mx) = matrix {
        flush_pending(&mut pending, mx, tx, ty, tm, &mut memory);
    }
    (x.len(), y.len(), swapped)
}

/// Try one half-reduction step for a driver of the parent module.
///
/// Returns `None` when the operands are too small for the recursion (the driver then
/// takes a Lehmer round), otherwise whether the operands exchanged their roles (the
/// larger one now lives in the slice of the smaller one). `bound` is the stop bound
/// of the partial Euclid algorithm; `coeff` the Bézout coefficients of the extended
/// gcd, which keep following their operands.
///
/// On return the operands are the trimmed results; the words of the input slices
/// above them are zero, so the driver may re-trim its slices.
pub(super) fn step(
    x: &mut [Word],
    y: &mut [Word],
    bound: Option<&[Word]>,
    coeff: Option<&mut Coefficients<'_>>,
    threshold: usize,
    memory: &mut Memory,
) -> Option<bool> {
    let n = x.len();
    if !recurses(n, threshold) || y.len() <= (n + 1) / 2 {
        return None;
    }
    let rule = Rule {
        floor: bound.unwrap_or(&[]),
        mult: Scaled::ZERO,
    };
    let (lx, ly, swapped) = reduce(x, y, (n + 1) / 2, rule, None, coeff, threshold, memory);
    // the slices shrank inside the reduction: clear what is left above the results
    let (xs, ys) = if swapped { (y, x) } else { (x, y) };
    xs[lx..].fill(0);
    ys[ly..].fill(0);
    Some(swapped)
}

/// Temporary memory for the half reduction of operands of at most `n` words.
pub(super) fn memory_requirement(n: usize, threshold: usize) -> Layout {
    level_requirement(n, threshold)
}

/// Temporary memory for one level: operands of at most `n` words reduced to
/// `target` words, and the levels below it.
fn level_requirement(n: usize, threshold: usize) -> Layout {
    let cap = cap_for(n);
    // a child always works on the top floor(n / 2) words, down to half of them
    let s = n / 2;
    // the scratch of the level, the operands and the floor of a child, and its matrix
    let own = scratch_len(n, cap) + 3 * s + 1 + 4 * cap_for(s);
    // a child running Lehmer rounds only still allocates the scratch of its level
    let child = if recurses(s, threshold) {
        level_requirement(s, threshold)
    } else {
        memory::array_layout::<Word>(scratch_len(s, cap_for(s)))
    };
    // every product of the level (an entry with an operand, two entries, or the
    // quotient with an operand or a coefficient) has a total length below
    // n + cap + 1 words and a shorter side below cap + 1 words; the divisions
    // need less
    let products = mul::memory_chain_budget_envelope(n + cap + 1, cap + 1);
    memory::add_layout(memory::array_layout::<Word>(own), memory::max_layout(child, products))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{ibig::IBig, memory::MemoryAllocation, ubig::UBig};
    use alloc::vec;
    use alloc::vec::Vec;

    /// A tiny threshold, so that the recursion runs on operands of a few words.
    const TINY: usize = MIN_THRESHOLD_HALF_GCD;

    fn to_ubig(words: &[Word]) -> UBig {
        UBig::from_words(&words[..locate_top_word_plus_one(words)])
    }

    /// The adjacent pairs of the Euclid sequence of `(x, y)`, down to `(gcd, 0)`.
    fn euclid_pairs(x: &UBig, y: &UBig) -> Vec<(UBig, UBig)> {
        let (mut prev, mut curr) = (x.clone(), y.clone());
        let mut pairs = Vec::new();
        while curr != UBig::ZERO {
            pairs.push((prev.clone(), curr.clone()));
            let next = &prev % &curr;
            prev = curr;
            curr = next;
        }
        pairs.push((prev, curr));
        pairs
    }

    /// The pair whose Euclid sequence has the given quotients, ending at `(2, 1)`.
    fn from_quotients(quotients: &[UBig]) -> (UBig, UBig) {
        let (mut a, mut b) = (UBig::from(2u8), UBig::ONE);
        for q in quotients.iter().rev() {
            let next = &a * q + &b;
            b = a;
            a = next;
        }
        (a, b)
    }

    /// Run a level on `(x, y)` and check the pair and the matrix against the
    /// naive Euclid sequence: the pair must be adjacent in the sequence, and
    /// the matrix must map the initial pair to it.
    fn check_level(
        x: &[Word],
        y: &[Word],
        target: usize,
        rule: Rule<'_>,
        threshold: usize,
        pairs: &[(UBig, UBig)],
    ) {
        let (x0, y0) = (to_ubig(x), to_ubig(y));
        let cap = cap_for(x.len());
        let layout = memory::add_layout(
            memory::array_layout::<Word>(4 * cap),
            level_requirement(x.len(), threshold),
        );
        let allocation = &mut MemoryAllocation::new(layout);
        let mut mem = allocation.memory();
        let (mcols, mut memory) = mem.allocate_slice_fill::<Word>(4 * cap, 0);
        let mut m = Matrix::new(mcols);
        let (mut cx, mut cy) = (x.to_vec(), y.to_vec());
        let (lx, ly, swapped) =
            reduce(&mut cx, &mut cy, target, rule, Some(&mut m), None, threshold, &mut memory);
        // after an exchange the larger operand lives in the second buffer
        let (x1, y1) = if swapped {
            (to_ubig(&cy[..lx]), to_ubig(&cx[..ly]))
        } else {
            (to_ubig(&cx[..lx]), to_ubig(&cy[..ly]))
        };
        // the pair is adjacent in the sequence, and the matrix maps the initial pair to it
        assert!(
            pairs.contains(&(x1.clone(), y1.clone())),
            "the pair is not in the Euclid sequence: {:?} {:?}",
            x1,
            y1
        );
        let big = |v: &[Word]| IBig::from(to_ubig(v));
        let (a, b, c, d) = (
            big(m.a.as_slice()),
            big(m.b.as_slice()),
            big(m.c.as_slice()),
            big(m.d.as_slice()),
        );
        // (an odd count of steps exchanges the operands)
        let (x0, y0) = (IBig::from(x0), IBig::from(y0));
        let (x0, y0) = if m.odd { (y0, x0) } else { (x0, y0) };
        assert_eq!((&a * &x0 - &b * &y0, &d * &y0 - &c * &x0), (IBig::from(x1), IBig::from(y1)));
    }

    /// Levels against the naive Euclid sequence on fixed pairs of a few words.
    #[test]
    fn test_reduce_matches_euclid() {
        // the quotient pattern of the undone division step regression of `gcd.rs`:
        // the many small quotients fill the pending matrix several times, and the
        // huge ones fail the guess into exact steps
        let quotients: Vec<UBig> = (0..150u64)
            .map(|i| UBig::from(1 + i * 7919 % 300))
            .chain([
                UBig::from(1u8) << 128,
                UBig::from(1u8) << (WORD_BITS_USIZE * 112),
            ])
            .chain((0..60u64).map(|i| UBig::from(1 + i * 3 % 5)))
            .collect();
        // a balanced pair, an exact multiple (one huge quotient), a Fibonacci pair of
        // 300 unit quotients (the slowest descent) and the pattern above
        let y = UBig::from(0x0f1e_2d3c_4b5a_6978_9abc_def0u128);
        let pairs = [
            (UBig::from(0x1234_5678_9abc_def0_0fed_cba9_8765_4321u128), y.clone()),
            (&y * UBig::from(0x1234_5678_9abc_def0_0001u128), y),
            from_quotients(&vec![UBig::ONE; 300]),
            from_quotients(&quotients),
        ];
        let margin = Scaled::from_word(4);
        for (a, b) in pairs {
            let (x, y) = (a.as_words().to_vec(), b.as_words().to_vec());
            let pairs = euclid_pairs(&a, &b);
            // (threshold, target, multiplier): the recursion at the minimum threshold and
            // Lehmer rounds only, down to one word, to half the size, or to one word short
            // of an immediate stop, without and with a margin
            for (threshold, target, mult) in [
                (TINY, 1, Scaled::ZERO),
                (TINY, x.len() / 2, margin),
                (TINY, x.len() - 1, margin),
                (x.len(), 1, Scaled::ZERO),
                (x.len(), x.len() / 2, margin),
                (x.len(), x.len() - 1, Scaled::ZERO),
            ] {
                check_level(&x, &y, target, Rule { floor: &[], mult }, threshold, &pairs);
            }
        }
    }

    /// A pair of about `words` words from a quotient pattern: quotients of at
    /// most 256 throughout, plus one near `1 << 60` every seventh step when
    /// `wide` (the shape that leaves little room to a rule).
    fn pattern_pair(words: usize, wide: bool) -> (UBig, UBig) {
        let mut quotients = Vec::new();
        let mut total = 3;
        let mut i = 0u64;
        while total < words * WORD_BITS_USIZE {
            let q = if wide && i % 7 == 0 {
                (UBig::ONE << 59) + UBig::from(i.wrapping_mul(0x9E37_79B9) >> 5)
            } else {
                UBig::from(1 + (i.wrapping_mul(7919) % 255))
            };
            total += q.bit_len();
            i += 1;
            quotients.push(q);
        }
        from_quotients(&quotients)
    }

    /// `2^k` as a [`Scaled`] multiplier.
    fn pow2(k: usize) -> Scaled {
        Scaled {
            mant: HALF,
            exp: 1 - WORD_BITS as isize + k as isize,
        }
    }

    /// Levels whose Lehmer rounds guess on double words (operands of `240 + 5`
    /// words per bit of the word size, which every word size reaches at about
    /// the same cost), on a table of `(pair, recursion, multiplier, floor,
    /// half target)` cases spanning the regimes of the certified margin:
    /// multipliers far below one, of a few units, beyond a word (kept with
    /// their exponent), and tight within the first rounds; floors at zero, one
    /// unit, and within a few words of the operands (where the floor's share
    /// of the simulated double word does not fit a word, so the margin has to
    /// keep the remainder above the floor itself); the recursion off, and on
    /// (the threshold at a quarter of the operands runs the rounds below two
    /// levels of recursion, under rules derived by the parents). The probe of
    /// [reduce] checks the rule after every step.
    #[test]
    fn test_reduce_dword_margins() {
        let small = 240 + 5 * WORD_BITS_USIZE;
        let pairs = [
            pattern_pair(small, false),
            pattern_pair(small, true),
            pattern_pair(2 * small, true),
            from_quotients(&vec![UBig::ONE; small * WORD_BITS_USIZE * 10_000 / 6942]),
        ];
        // the words of the pair and its Euclid sequence, computed once per pair
        let pairs: Vec<_> = pairs
            .iter()
            .map(|(a, b)| (a.as_words().to_vec(), b.as_words().to_vec(), euclid_pairs(a, b)))
            .collect();
        for (pair, recurse, mult, floor, half) in [
            (0, false, 0, 0, false),
            (0, true, 0, 0, true),
            (0, false, 1, 2, false),
            (0, true, 2, 3, false),
            (0, false, 3, 0, false),
            (1, false, 1, 1, true),
            (2, false, 1, 0, false),
            (2, true, 3, 2, true),
            (3, false, 1, 0, true),
            (3, true, 2, 3, false),
        ] {
            let (x, y, sequence) = &pairs[pair];
            let b = &sequence[0].1;
            let mults = [
                Scaled::ZERO,
                pow2(2),
                pow2(80),
                Scaled::ratio_up(x, 40).mul_up(Scaled::from_word(2)),
            ];
            let floors = [
                Vec::new(),
                vec![1],
                (b - (UBig::ONE << 100)).as_words().to_vec(),
                (b - (UBig::ONE << (b.bit_len() / 2))).as_words().to_vec(),
            ];
            let threshold = if recurse { x.len() / 4 } else { x.len() };
            let target = if half { x.len() / 2 } else { 1 };
            check_level(
                x,
                y,
                target,
                Rule {
                    floor: &floors[floor],
                    mult: mults[mult],
                },
                threshold,
                sequence,
            );
        }
    }

    /// Check that `value` is at least `num / 2^shift`, and less than one unit of the
    /// last place above it.
    fn check_rounded_up(value: Scaled, num: &IBig, shift: usize) {
        let m = IBig::from(value.mant);
        let e = value.exp + shift as isize;
        // `m / 2^e` against `num / 2^shift`, as integers
        let (scaled, exact) = if e >= 0 {
            (&m << e as usize, num.clone())
        } else {
            (m.clone(), num << (-e) as usize)
        };
        let shown = (value.mant, value.exp);
        assert!(scaled >= exact, "{shown:?} is below {num} / 2^{shift}");
        let below = scaled - (IBig::ONE << e.max(0) as usize);
        assert!(below < exact, "{shown:?} is loose against {num} / 2^{shift}");
    }

    /// The certified multipliers are rounded up at every operation.
    #[test]
    fn test_scaled_rounds_up() {
        // the exact value of a multiplier as `(numerator, shift)`
        let exact = |v: Scaled| {
            if v.exp >= 0 {
                (IBig::from(v.mant) << v.exp as usize, 0)
            } else {
                (IBig::from(v.mant), (-v.exp) as usize)
            }
        };
        // (value, numerator, shift): the exact value is `numerator / 2^shift`
        let mut values: Vec<(Scaled, IBig, usize)> = Vec::new();
        // numbers of one to three words, with lost bits at every shift
        for v in [
            7u128,
            u64::MAX as u128,
            0x1357_9bdf_2468_ace0_0f1e_2d3c_4b5a_6978,
        ] {
            let n = UBig::from(v);
            for shift in [0, 1, WORD_BITS_USIZE - 1, WORD_BITS_USIZE, 400] {
                let value = Scaled::ratio_up(n.as_words(), shift);
                check_rounded_up(value, &IBig::from(n.clone()), shift);
                // the rounded value is the exact input of the products and sums below
                let (num, sh) = exact(value);
                values.push((value, num, sh));
            }
        }
        // addends that overflow the mantissa (with and without a dropped bit), or
        // sit below the resolution of the others
        for (mant, exp) in [
            (HALF + HALF / 2 + 1, -5),
            (HALF / 2 + 2, -5),
            (HALF / 2 + 1, -5),
            (HALF, -(WORD_BITS as isize + 35)),
            (HALF + 1, -(WORD_BITS as isize - 1)),
        ] {
            let value = Scaled { mant, exp };
            let (num, sh) = exact(value);
            values.push((value, num, sh));
        }
        for (a, na, sa) in &values {
            for (b, nb, sb) in &values {
                check_rounded_up(a.mul_up(*b), &(na * nb), sa + sb);
                check_rounded_up(a.add_up(*b), &((na << sb) + (nb << sa)), sa + sb);
            }
        }
    }

    /// The drivers take a half reduction step only when the larger operand has
    /// twice the threshold words and the smaller one is not confined to the low
    /// half; otherwise the drivers run their own rounds.
    #[test]
    fn test_step_dispatch() {
        // operands of exactly `words` words
        let pattern = |words: usize, tag: Word| -> Vec<Word> {
            let mut v = vec![tag; words];
            *v.last_mut().unwrap() |= 1 << (WORD_BITS_USIZE - 1);
            v
        };
        let threshold = THRESHOLD_HALF_GCD_DEFAULT;
        let (x, y) = (pattern(2 * threshold + 4, 0x1234), pattern(2 * threshold, 0x9abc));
        let allocation = &mut MemoryAllocation::new(memory_requirement(x.len(), threshold));
        let (mut cx, mut cy) = (x, y);
        assert!(step(&mut cx, &mut cy, None, None, threshold, &mut allocation.memory()).is_some());
        // below twice the threshold (7 * B^2 + 7 * B + 7 > 9 * B + 9)
        let (mut sx, mut sy) = (pattern(3, 7), pattern(2, 9));
        assert!(step(&mut sx, &mut sy, None, None, threshold, &mut allocation.memory()).is_none());
        // the smaller operand in the low half
        let (mut ux, mut uy) = (pattern(2 * threshold, 5), pattern(threshold, 11));
        assert!(step(&mut ux, &mut uy, None, None, threshold, &mut allocation.memory()).is_none());
    }
}
