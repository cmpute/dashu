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
    lehmer_guess_dword, lehmer_step, settle_coeff_carry, trim_leading_zeros, Margin,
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

/// Column indices of the matrix entries.
const A: usize = 0;
const B: usize = 1;
const C: usize = 2;
const D: usize = 3;

/// The smallest normalized mantissa of a [`Scaled`] number.
const HALF: Word = 1 << (WORD_BITS - 1);

/// A positive number `mant * 2^exp` with a mantissa of a full word (see the
/// module documentation): the derived multipliers are always rounded up.
#[derive(Clone, Copy)]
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

/// A 2x2 transformation in the matrix convention of the module: four columns of
/// `cap` words holding the non-negative entries, their significant lengths, and the
/// parity of the composed step count.
struct Matrix<'m> {
    words: &'m mut [Word],
    len: [usize; 4],
    odd: bool,
}

impl<'m> Matrix<'m> {
    /// The identity matrix in `words`, four zeroed columns of `words.len() / 4`
    /// words.
    fn new(words: &'m mut [Word]) -> Self {
        let cap = words.len() / 4;
        debug_assert!(words.iter().all(|&w| w == 0));
        words[A * cap] = 1;
        words[D * cap] = 1;
        Matrix {
            words,
            len: [1, 1, 1, 1],
            odd: false,
        }
    }

    #[inline]
    fn cap(&self) -> usize {
        self.words.len() / 4
    }

    /// The significant words of entry `i`.
    #[inline]
    fn entry(&self, i: usize) -> &[Word] {
        let start = i * self.cap();
        &self.words[start..start + self.len[i]]
    }

    /// Replace entry `i` by `src`, which must fit the column. A zero entry keeps
    /// one (zero) word so that it can be multiplied with.
    fn write(&mut self, i: usize, src: &[Word]) {
        let start = i * self.cap();
        let extent = self.len[i].max(src.len()).max(1);
        debug_assert!(extent <= self.cap());
        self.words[start..start + extent].fill(0);
        self.words[start..start + src.len()].copy_from_slice(src);
        self.len[i] = src.len().max(1);
    }

    /// Copy entry `src` over entry `dst` through the scratch column `tmp`.
    fn copy_col(&mut self, dst: usize, src: usize, tmp: &mut [Word]) {
        let len = self.len[src];
        tmp[..len].copy_from_slice(self.entry(src));
        self.write(dst, &tmp[..len]);
    }

    /// Exchange entries `i` and `j` (`i < j`) through the scratch column `tmp`.
    fn exchange_cols(&mut self, i: usize, j: usize, tmp: &mut [Word]) {
        debug_assert!(i < j && tmp.len() >= self.cap());
        let cap = self.cap();
        let (li, lj) = (self.len[i], self.len[j]);
        tmp[..li].copy_from_slice(self.entry(i));
        let (left, right) = self.words.split_at_mut(j * cap);
        let col_i = &mut left[i * cap..i * cap + li.max(lj)];
        let col_j = &mut right[..li.max(lj)];
        col_i[..lj].copy_from_slice(&col_j[..lj]);
        col_i[lj..].fill(0);
        col_j[..li].copy_from_slice(&tmp[..li]);
        col_j[li..].fill(0);
        self.len[i] = lj;
        self.len[j] = li;
    }

    fn is_identity(&self) -> bool {
        !self.odd
            && self.len == [1, 1, 1, 1]
            && self.entry(A) == [1]
            && self.entry(B) == [0]
            && self.entry(C) == [0]
            && self.entry(D) == [1]
    }

    /// The largest entry: its index and significant length.
    fn max_entry(&self) -> (usize, usize) {
        let mut best = A;
        for i in [B, C, D] {
            if cmp_entry(self.entry(i), self.entry(best)).is_gt() {
                best = i;
            }
        }
        (best, self.len[best])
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
    /// The guess composed sub-steps; the operands are in order unless `exchanged`.
    Composed {
        exchanged: bool,
    },
    /// An exact step was taken instead: the new larger operand is `y` and the
    /// remainder is in the low `r_len` words of `x`.
    Divided {
        r_len: usize,
    },
    Blocked,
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

/// `ceil(x / 2^shift)` as a word, saturating when it does not fit.
fn ceil_shift(x: &[Word], shift: usize) -> Word {
    let (word_idx, bit_idx) = (shift / WORD_BITS_USIZE, (shift % WORD_BITS_USIZE) as u32);
    // the quotient exceeds a word when some bit of x sits at or above shift + WORD_BITS
    let overflow = x.get(word_idx + 1).map_or(false, |&w| w >> bit_idx != 0)
        || x.iter().skip(word_idx + 2).any(|&w| w != 0);
    if overflow {
        return Word::MAX;
    }
    let q = shift::shr_to_word(x, shift);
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
            // the shifted value is below 2^(body * WORD_BITS - 1)
            debug_assert!(!add::add_one_in_place(&mut dst[..body]));
        }
        Some(locate_top_word_plus_one(&dst[..body]))
    }
}

/// Twice the largest entry of the matrix into `buf`, a bound on its row sums;
/// returns the length.
fn row_sum_bound(mx: &Matrix, buf: &mut [Word]) -> usize {
    let (i, len) = mx.max_entry();
    buf[..len].copy_from_slice(mx.entry(i));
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
    debug_assert!(!add::sub_in_place(gap, r));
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
    let lp = q_len + mx.len[D];
    prod[..lp].fill(0);
    mul::multiply(&mut prod[..lp], &qbuf[..q_len], mx.entry(D), memory);
    let lc = add_assign(acc, mx.entry(B), &prod[..lp]);
    // new d = a + q*c
    let lp = q_len + mx.len[C];
    prod[..lp].fill(0);
    mul::multiply(&mut prod[..lp], &qbuf[..q_len], mx.entry(C), memory);
    let ld = add_assign(qbuf, mx.entry(A), &prod[..lp]);

    // new a = d, new b = c
    mx.copy_col(A, D, prod);
    mx.copy_col(B, C, prod);
    mx.write(C, &acc[..lc]);
    mx.write(D, &qbuf[..ld]);
    mx.odd ^= true;
}

/// `M <- R * M` with the word-sized matrix `R = (ra, rb, rc, rd)` of a round that
/// composed two sub-steps.
#[allow(clippy::too_many_arguments)] // the scratch of a level travels in separate buffers
fn compose_words(
    mx: &mut Matrix,
    ra: Word,
    rb: Word,
    rc: Word,
    rd: Word,
    tx: &mut [Word],
    ty: &mut [Word],
    tm: &mut [Word],
) {
    // the new a and c share the old a and c, the new b and d the old b and d
    let lc = scaled_sum(tx, mx.entry(A), rc, mx.entry(C), rd);
    tm[..lc].copy_from_slice(&tx[..lc]);
    let la = scaled_sum(ty, mx.entry(A), ra, mx.entry(C), rb);
    mx.write(A, &ty[..la]);
    mx.write(C, &tm[..lc]);
    let ld = scaled_sum(tx, mx.entry(B), rc, mx.entry(D), rd);
    tm[..ld].copy_from_slice(&tx[..ld]);
    let lb = scaled_sum(ty, mx.entry(B), ra, mx.entry(D), rb);
    mx.write(D, &tm[..ld]);
    mx.write(B, &ty[..lb]);
}

/// `M <- m * M` with a matrix of multi-word entries.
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
        for i in [A, B, C, D] {
            mx.write(i, m.entry(i));
        }
        mx.odd = m.odd;
        return;
    }
    if m.odd {
        // the odd-step formulas are the even ones on the matrix of the exchanged pair
        mx.exchange_cols(A, D, tm);
        mx.exchange_cols(B, C, tm);
    }
    let sum = product_sum(tx, ty, mx.entry(A), m.entry(C), mx.entry(C), m.entry(D), memory);
    let lc = locate_top_word_plus_one(sum);
    tm[..lc].copy_from_slice(&sum[..lc]);
    let sum = product_sum(tx, ty, mx.entry(A), m.entry(A), mx.entry(C), m.entry(B), memory);
    let la = locate_top_word_plus_one(sum);
    mx.write(A, &sum[..la]);
    mx.write(C, &tm[..lc]);
    let sum = product_sum(tx, ty, mx.entry(B), m.entry(C), mx.entry(D), m.entry(D), memory);
    let ld = locate_top_word_plus_one(sum);
    tm[..ld].copy_from_slice(&sum[..ld]);
    let sum = product_sum(tx, ty, mx.entry(B), m.entry(A), mx.entry(D), m.entry(B), memory);
    let lb = locate_top_word_plus_one(sum);
    mx.write(D, &tm[..ld]);
    mx.write(B, &sum[..lb]);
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
        let (negative1, l1) =
            signed_product_difference(tx, ty, m.entry(A), &u[..k], m.entry(B), &v[..k], memory);
        tm[..l1].copy_from_slice(&tx[..l1]);
        let (negative2, l2) =
            signed_product_difference(tx, ty, m.entry(D), &v[..k], m.entry(C), &u[..k], memory);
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
    let sum = product_sum(tx, ty, m.entry(A), &tu[..lu], m.entry(B), &tv[..lv], memory);
    let l1 = locate_top_word_plus_one(sum);
    tm[..l1].copy_from_slice(&sum[..l1]);
    let sum = product_sum(tx, ty, m.entry(D), &tv[..lv], m.entry(C), &tu[..lu], memory);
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

/// Whether the level's pair crossed its rule.
fn rule_fired(
    mx: &Matrix,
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
    let rl = row_sum_bound(mx, tm);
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
    debug_assert!(!add::add_one_in_place(&mut floor_buf[..src.len() + 1]));
    let len = locate_top_word_plus_one(floor_buf);
    Rule {
        floor: &floor_buf[..len],
        mult,
    }
}

/// The certified margin of the Lehmer rounds at an inner level; `tm` is scratch.
fn level_margin(mx: &Matrix, rule: &Rule<'_>, alignment: usize, tm: &mut [Word]) -> Margin {
    let rl = row_sum_bound(mx, tm);
    let ratio = Scaled::ratio_up(&tm[..rl], alignment);
    Margin {
        floor: ceil_shift(rule.floor, alignment),
        row: rule.mult.mul_up(ratio),
        row1: rule.mult.add_up(Scaled::ONE).mul_up(ratio),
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
            debug_assert!(!add::add_in_place(&mut prod[..lp], &x[..r_len]));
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

/// One Lehmer round for the level, or an exact step when the guess composes nothing.
#[allow(clippy::too_many_arguments)] // the scratch of a level travels in separate buffers
fn lehmer_round(
    mut x: &mut [Word],
    mut y: &mut [Word],
    matrix: Option<&mut Matrix<'_>>,
    coeff: Option<&mut Coefficients<'_>>,
    rule: &Rule<'_>,
    tx: &mut [Word],
    ty: &mut [Word],
    tm: &mut [Word],
    memory: &mut Memory,
) -> Round {
    let top = matrix.is_none();
    // The top level of the partial gcd keeps the tight margin of the parent module;
    // inner levels use the certified margin of their rule.
    let bound_stop = top && !rule.floor.is_empty();

    let (abcd, blocked) = if x.len() < MIN_DWORD_GUESS_LEN {
        let (x_hi, y_hi, alignment) = highest_word_normalized(x, y);
        let margin = matrix
            .as_deref()
            .map(|mx| level_margin(mx, rule, alignment, tm));
        let stop = if bound_stop {
            Some(shift::shr_to_word(rule.floor, alignment))
        } else {
            None
        };
        let abcd = lehmer_guess(x_hi, y_hi, stop, margin);
        (abcd, margin.map_or(false, |mg| mg.blocks_word(x_hi, y_hi)))
    } else {
        let (x_hi, y_hi, alignment) = highest_dword_normalized(x, y);
        let margin = matrix
            .as_deref()
            .map(|mx| level_margin(mx, rule, alignment, tm));
        let stop = if bound_stop {
            Some(shift::shr_to_dword(rule.floor, alignment))
        } else {
            None
        };
        let abcd = lehmer_guess_dword(x_hi, y_hi, stop, margin);
        (abcd, margin.map_or(false, |mg| mg.blocks_dword(x_hi, y_hi)))
    };
    let (a, b, c, d) = abcd;

    if b == 0 {
        // The guess composed nothing. At the top level the operands are unbalanced (or
        // the bound is within reach of the next sub-steps): take an exact step. At
        // inner levels the certified margin may be the cause, and then no step can be
        // composed at all.
        if blocked {
            return Round::Blocked;
        }
        return match division_step(
            x,
            y,
            matrix,
            coeff,
            if top { None } else { Some(rule) },
            tx,
            ty,
            tm,
            memory,
        ) {
            (Step::RolledBack, _) => Round::Blocked,
            (Step::Kept, r_len) => Round::Divided { r_len },
        };
    }

    // The guess may stop after any number of sub-steps. With an odd count the
    // first output is the new remainder and the second one the previous
    // remainder, so the operands exchange their roles (the remainders strictly
    // decrease, so the two outputs are never equal).
    lehmer_step(x, y, a, b, c, d);
    x = trim_leading_zeros(x);
    y = trim_leading_zeros(y);
    let exchanged = cmp_zero_ok(x, y).is_le();

    if let Some(mx) = matrix {
        if exchanged {
            // the odd matrix is stored as the even one on the exchanged pair
            mx.exchange_cols(A, D, tm);
            mx.exchange_cols(B, C, tm);
            compose_words(mx, d, c, b, a, tx, ty, tm);
            mx.odd ^= true;
        } else {
            compose_words(mx, a, b, c, d, tx, ty, tm);
        }
    }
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

    Round::Composed { exchanged }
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
        if rule_fired(mx, x, y, rule, tx, ty, tm) {
            let rl = row_sum_bound(mx, tm);
            panic!(
                "PROBE {} rule violated: x {:?} y {:?} R {:?} mult {}:{} floor {:?}",
                kind,
                x,
                y,
                &tm[..rl],
                rule.mult.mant,
                rule.mult.exp,
                rule.floor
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

    loop {
        // a truncated pair may be equal: the gap condition of the rule then fires
        debug_assert!(y.is_empty() || cmp_zero_ok(x, y).is_ge());
        if y.is_empty() || y.len() <= target {
            break;
        }
        match matrix.as_deref() {
            Some(mx) => {
                if check_rule && rule_fired(mx, x, y, &rule, tx, ty, tm) {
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
        if !recurses(x.len(), threshold) {
            match lehmer_round(
                x,
                y,
                matrix.as_deref_mut(),
                coeff.as_deref_mut(),
                &rule,
                tx,
                ty,
                tm,
                &mut memory,
            ) {
                Round::Blocked => break,
                Round::Divided { r_len } => {
                    let r = &mut x[..r_len];
                    x = mem::replace(&mut y, r);
                    swapped = !swapped;
                }
                Round::Composed { exchanged } => {
                    if exchanged {
                        mem::swap(&mut x, &mut y);
                        swapped = !swapped;
                    }
                    x = trim_leading_zeros(x);
                    y = trim_leading_zeros(y);
                }
            }
            #[cfg(test)]
            probe_step("lehmer", matrix.as_deref(), x, y, &rule, tx, ty, tm);
            continue;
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
                }
                #[cfg(test)]
                probe_step("child", matrix.as_deref(), x, y, &rule, tx, ty, tm);
                true
            }
        } else {
            false
        };
        if reduced {
            // the rule of the child kept this level above its own rule
            continue;
        }
        if matrix.is_some() && recursive {
            break;
        }

        // the smaller operand lives in the low half, or this is the top level
        // whose child gave up: one exact step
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
        probe_step("division", matrix.as_deref(), x, y, &rule, tx, ty, tm);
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

    /// The matrix image of `(x, y)`, as the parent of the level would apply it.
    fn image(m: &Matrix, x: &UBig, y: &UBig) -> (IBig, IBig) {
        let (a, b, c, d) = (
            IBig::from(to_ubig(m.entry(A))),
            IBig::from(to_ubig(m.entry(B))),
            IBig::from(to_ubig(m.entry(C))),
            IBig::from(to_ubig(m.entry(D))),
        );
        let (x, y) = (IBig::from(x.clone()), IBig::from(y.clone()));
        if m.odd {
            (&a * &y - &b * &x, &d * &x - &c * &y)
        } else {
            (&a * &x - &b * &y, &d * &y - &c * &x)
        }
    }

    /// Run a level on `(x, y)` and check the pair and the matrix against the
    /// naive Euclid sequence: the pair must be adjacent in the sequence, and
    /// the matrix must map the initial pair to it.
    fn check_level(x: &[Word], y: &[Word], target: usize, rule: Rule<'_>) {
        let (x0, y0) = (to_ubig(x), to_ubig(y));
        let cap = cap_for(x.len());
        let layout = memory::add_layout(
            memory::array_layout::<Word>(4 * cap),
            level_requirement(x.len(), TINY),
        );
        let allocation = &mut MemoryAllocation::new(layout);
        let mut mem = allocation.memory();
        let (mcols, mut memory) = mem.allocate_slice_fill::<Word>(4 * cap, 0);
        let mut m = Matrix::new(mcols);
        let (mut cx, mut cy) = (x.to_vec(), y.to_vec());
        let (lx, ly, swapped) =
            reduce(&mut cx, &mut cy, target, rule, Some(&mut m), None, TINY, &mut memory);
        // after an exchange the larger operand lives in the second buffer
        let (x1, y1) = if swapped {
            (&to_ubig(&cy[..lx]), &to_ubig(&cx[..ly]))
        } else {
            (&to_ubig(&cx[..lx]), &to_ubig(&cy[..ly]))
        };
        assert!(y1 == &UBig::ZERO || x1 > y1, "the pair is out of order: {:?} {:?}", x1, y1);
        assert!(
            euclid_pairs(&x0, &y0).contains(&(x1.clone(), y1.clone())),
            "the pair is not in the Euclid sequence"
        );
        // the matrix maps the initial pair to the final one, both in order
        let (mx, my) = image(&m, &x0, &y0);
        assert_eq!((mx, my), (IBig::from(x1.clone()), IBig::from(y1.clone())));
    }

    /// Fixed operand pairs of a few words: a balanced pair, operands of very
    /// different sizes, near-equal operands (long runs of unit quotients), an
    /// exact multiple (the sequence ends after one huge quotient), and the
    /// consecutive Fibonacci numbers F(300), F(299) (the slowest descent).
    fn fixed_pairs() -> Vec<(UBig, UBig)> {
        let mut pairs = vec![
            (
                UBig::from(0x1234_5678_9abc_def0_0fed_cba9_8765_4321u128),
                UBig::from(0x55aa_66bb_9abc_def0u128),
            ),
            (
                ((UBig::ONE << 190) - UBig::ONE) + (UBig::from(0x1234u32) << 128),
                ((UBig::ONE << 190) - UBig::from(2u8)) + (UBig::from(0x1234u32) << 128),
            ),
            (
                UBig::from(0xdead_beef_cafe_babe_0123_4567_89ab_cdefu128) * 2u8 + UBig::ONE,
                UBig::from(0x1234_5678_9abc_def0_0fed_cba9_8765_4321u128),
            ),
        ];
        let (y, q) = (
            UBig::from(0x0f1e_2d3c_4b5a_6978_9abc_def0u128),
            UBig::from(0x1234_5678_9abc_def0_0001u128),
        );
        pairs.push((&q * &y, y));
        let (mut fa, mut fb) = (UBig::ONE, UBig::from(2u8));
        for _ in 2..300 {
            let next = &fa + &fb;
            fa = fb;
            fb = next;
        }
        pairs.push((fb, fa));
        pairs
    }

    #[test]
    fn test_ceil_shift() {
        let w = WORD_BITS_USIZE;
        assert_eq!(ceil_shift(&[5], 0), 5);
        assert_eq!(ceil_shift(&[5], 1), 3);
        assert_eq!(ceil_shift(&[5], 2), 2);
        assert_eq!(ceil_shift(&[5], 3), 1);
        assert_eq!(ceil_shift(&[0, 1], w), 1);
        assert_eq!(ceil_shift(&[1, 1], w), 2);
        assert_eq!(ceil_shift(&[1, 1], w - 1), 3);
        assert_eq!(ceil_shift(&[1, 0, 1], 2 * w), 2);
        // a quotient at or beyond 2^WORD_BITS saturates
        assert_eq!(ceil_shift(&[0, 1, 1], w), Word::MAX);
        assert_eq!(ceil_shift(&[0, 3, 1], w + 1), (Word::MAX >> 1) + 3);
        assert_eq!(ceil_shift(&[1, 0, 1, 1], 2 * w), Word::MAX);
        assert_eq!(ceil_shift(&[], 0), 0);
    }

    /// Check that `value` is `num / 2^shift` rounded up at the resolution of its
    /// mantissa: an upper bound that is less than one unit of the last place
    /// above the exact value.
    fn check_rounded_up(value: Scaled, num: &IBig, shift: usize) {
        let m = IBig::from(value.mant);
        let e = value.exp + shift as isize;
        let (lower, exact) = if e >= 0 {
            (&m << e as usize, num.clone())
        } else {
            (m.clone(), num << (-e) as usize)
        };
        assert!(lower >= exact, "{:?} < {} / 2^{}", (value.mant, value.exp), num, shift);
        let below = &m - IBig::ONE;
        let below = if e >= 0 { below << e as usize } else { below };
        assert!(
            below < exact,
            "{:?} is loose against {} / 2^{}",
            (value.mant, value.exp),
            num,
            shift
        );
    }

    /// The exact value as `(numerator, shift)` with `value = numerator / 2^shift`.
    fn exact(value: Scaled) -> (IBig, usize) {
        if value.exp >= 0 {
            (IBig::from(value.mant) << value.exp as usize, 0)
        } else {
            (IBig::from(value.mant), (-value.exp) as usize)
        }
    }

    #[test]
    fn test_scaled_rounds_up() {
        let numbers: [u128; 7] = [
            0,
            7,
            u64::MAX as u128,
            0xffff_ffff_ffff_ffff_0fed_cba9_8765_4321,
            0x1234_5678_9abc_def0_0fed_cba9_8765_4321,
            0x1357_9bdf_2468_ace0_0f1e_2d3c_4b5a_6978,
            (1u128 << 127) + 0x0102_0300 + 3,
        ];
        let numbers: Vec<Vec<Word>> = numbers
            .iter()
            .map(|&v| UBig::from(v).as_words().to_vec())
            .collect();
        for n in &numbers {
            for shift in [
                0usize,
                1,
                WORD_BITS_USIZE - 1,
                WORD_BITS_USIZE,
                WORD_BITS_USIZE + 1,
                400,
            ] {
                check_rounded_up(
                    Scaled::ratio_up(n, shift),
                    &IBig::from(UBig::from_words(n)),
                    shift,
                );
            }
        }
        // products and sums of the same numbers at another shift
        let scaled: Vec<Scaled> = numbers.iter().map(|n| Scaled::ratio_up(n, 70)).collect();
        for a in &scaled {
            let (na, sa) = exact(*a);
            for b in &scaled {
                let (nb, sb) = exact(*b);
                check_rounded_up(a.mul_up(*b), &(na.clone() * &nb), sa + sb);
                check_rounded_up(a.add_up(*b), &((na.clone() << sb) + (nb.clone() << sa)), sa + sb);
            }
            check_rounded_up(a.add_up(Scaled::ONE), &(na + (IBig::ONE << sa)), sa);
        }
        // the mantissa overflows: the sum is halved with the dropped bit rounded up
        let e = 1 - WORD_BITS as isize;
        let (hi, lo) = (
            Scaled {
                mant: HALF + HALF / 2 + 1,
                exp: e,
            },
            Scaled {
                mant: HALF / 2 + 2,
                exp: e,
            },
        );
        let sum = hi.add_up(lo);
        assert_eq!((sum.mant, sum.exp), (HALF + 2, e + 1));
        let (hi, lo) = (
            Scaled {
                mant: HALF + HALF / 2 + 1,
                exp: e,
            },
            Scaled {
                mant: HALF / 2 + 1,
                exp: e,
            },
        );
        let sum = hi.add_up(lo);
        assert_eq!((sum.mant, sum.exp), (HALF + 1, e + 1));
        // an addend below the resolution of the larger one only rounds it up
        let (hi, lo) = (
            Scaled {
                mant: HALF + 1,
                exp: 0,
            },
            Scaled {
                mant: HALF,
                exp: -(WORD_BITS as isize + 30),
            },
        );
        let sum = hi.add_up(lo);
        assert_eq!((sum.mant, sum.exp), (HALF + 2, 0));
        // a mantissa of all ones carries into the exponent
        let hi = Scaled {
            mant: Word::MAX,
            exp: 5,
        };
        let sum = hi.add_up(Scaled {
            mant: HALF,
            exp: 5 - WORD_BITS as isize,
        });
        assert_eq!((sum.mant, sum.exp), (HALF, 6));

        assert!(Scaled::from_word(0).is_zero());
        assert!(Scaled::ZERO.mul_up(Scaled::ONE).is_zero());
        assert_eq!(Scaled::from_word(1).exp(), Scaled::ONE.exp());
    }

    #[test]
    fn test_reduce_matches_euclid() {
        for (x, y) in fixed_pairs() {
            let (x, y) = (x.as_words().to_vec(), y.as_words().to_vec());
            for target in [1, 2, 3, x.len() / 2, x.len() - 1] {
                for mult in [Scaled::ZERO, Scaled::from_word(4)] {
                    check_level(&x, &y, target, Rule { floor: &[], mult });
                }
            }
        }
    }

    #[test]
    fn test_step_dispatch() {
        // operands of exactly `words` words from a fixed pattern
        let pattern = |words: usize, seed: u64| -> Vec<Word> {
            let mut x = seed | 1;
            let mut v: Vec<Word> = (0..words)
                .map(|i| {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    if i + 1 == words {
                        x as Word | (1 << (WORD_BITS_USIZE - 1))
                    } else {
                        x as Word
                    }
                })
                .collect();
            v.reverse();
            v
        };
        let threshold = THRESHOLD_HALF_GCD_DEFAULT;
        let (x, y) = (pattern(2 * threshold + 4, 0x1234_5678), pattern(2 * threshold, 0x9abc_def0));
        let layout = memory_requirement(x.len(), threshold);
        let allocation = &mut MemoryAllocation::new(layout);
        let (mut cx, mut cy) = (x, y);
        assert!(step(&mut cx, &mut cy, None, None, threshold, &mut allocation.memory()).is_some());
        // below twice the threshold, or with the smaller operand in the low half, the
        // drivers take their own rounds
        let (mut sx, mut sy) = (pattern(3, 7), pattern(2, 9));
        if to_ubig(&sy) >= to_ubig(&sx) {
            mem::swap(&mut sx, &mut sy);
        }
        assert!(step(&mut sx, &mut sy, None, None, threshold, &mut allocation.memory()).is_none());
        let (mut ux, mut uy) = (pattern(2 * threshold, 5), pattern(threshold, 11));
        assert!(step(&mut ux, &mut uy, None, None, threshold, &mut allocation.memory()).is_none());
    }
}
