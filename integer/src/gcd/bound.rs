//! The bounds the certified stop rule of the half reduction ([`Rule`]) and the
//! certified margin of its Lehmer rounds ([`Margin`]) are expressed in, their
//! conversions to words, and the comparisons against them.
//!
//! A bound is a [`Scaled`] number, `mant * 2^exp` with a mantissa of a full
//! word: the multipliers derived down the recursion spread over the whole range
//! of magnitudes the matrices take, so a word would not hold them. Every
//! operation on a bound rounds up, so that a bound is never understated; a
//! comparison against it is exact for the rounded value. The margin of a round
//! keeps its bounds as a word ([`Fix`]) so that the check of a sub-step is a
//! single product.

use core::cmp;

use crate::{
    add,
    arch::word::{DoubleWord, Word},
    mul,
    primitive::{extend_word, locate_top_word_plus_one, split_dword, WORD_BITS, WORD_BITS_USIZE},
    shift,
};

/// The smallest normalized mantissa of a [`Scaled`] number.
pub(super) const HALF: Word = 1 << (WORD_BITS - 1);

/// A positive number `mant * 2^exp` with a mantissa of a full word, always
/// rounded up (see `super::half`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Scaled {
    /// Zero, or at least [`HALF`].
    pub(super) mant: Word,
    pub(super) exp: isize,
}

impl Scaled {
    pub(super) const ZERO: Scaled = Scaled { mant: 0, exp: 0 };

    /// The unit.
    pub(super) const ONE: Scaled = Scaled {
        mant: HALF,
        exp: 1 - WORD_BITS as isize,
    };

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

    /// `x / 2^shift` rounded up.
    pub(super) fn ratio_up(x: &[Word], shift: usize) -> Scaled {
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
            // round a normalized mantissa up to the next number (a mantissa of
            // all ones carries into the exponent)
            mant = mant.wrapping_add(1);
            if mant == 0 {
                mant = HALF;
                exp += 1;
            }
        }
        Scaled { mant, exp }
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
            // round up; a mantissa of all ones carries into the exponent
            mant = mant.wrapping_add(1);
            if mant == 0 {
                mant = HALF;
                exp += 1;
            }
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
            hi.mant = hi.mant.wrapping_add(1);
            if hi.mant == 0 {
                hi.mant = HALF;
                hi.exp += 1;
            }
            return hi;
        }
        let lost = d > 0 && lo.mant & (Word::MAX >> (WORD_BITS_USIZE - d)) != 0;
        let sum = extend_word(hi.mant) + extend_word(lo.mant >> d) + lost as DoubleWord;
        if sum >> WORD_BITS == 0 {
            hi.mant = sum as Word;
            return hi;
        }
        // the mantissa overflowed: halve it with the dropped bit rounded up
        let mut mant = (sum >> 1) as Word;
        let mut exp = hi.exp + 1;
        if sum & 1 != 0 {
            mant += 1;
            if mant == 0 {
                mant = HALF;
                exp += 1;
            }
        }
        Scaled { mant, exp }
    }
}

/// Two numbers are compared for the values they stand for: a normalized
/// mantissa of a larger exponent exceeds any one of a smaller exponent.
impl Ord for Scaled {
    fn cmp(&self, rhs: &Scaled) -> cmp::Ordering {
        match (self.is_zero(), rhs.is_zero()) {
            (true, true) => cmp::Ordering::Equal,
            (true, false) => cmp::Ordering::Less,
            (false, true) => cmp::Ordering::Greater,
            (false, false) => self
                .exp
                .cmp(&rhs.exp)
                .then_with(|| self.mant.cmp(&rhs.mant)),
        }
    }
}

impl PartialOrd for Scaled {
    fn partial_cmp(&self, rhs: &Scaled) -> Option<cmp::Ordering> {
        Some(self.cmp(rhs))
    }
}

/// A bound of the margin, constant over a round, kept as a word so that the
/// comparison against it is a single product: a bound below one is rounded up
/// in units of `2^-WORD_BITS`, a bound from one up to `2^WORD_BITS` is rounded
/// up to an integer, and a larger one keeps its mantissa and exponent (the
/// simulated values of the double-word guess reach `2^(2 * WORD_BITS)`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Fix {
    /// The bound rounded up to an integer multiple of `2^shift`.
    value: Word,
    /// The binary exponent of the unit of `value`.
    shift: isize,
    /// The bound itself: the check on double-word simulated values goes
    /// through it.
    scaled: Scaled,
}

impl Fix {
    /// The bound rounded up.
    pub(super) fn new(scaled: Scaled) -> Fix {
        let mant = scaled.mant;
        let exp = scaled.exp;
        let bits = WORD_BITS as isize;
        let one: Word = 1;
        // the value shifted down, rounded up to the next integer
        let round = |shift: usize| (mant >> shift) + Word::from(mant & ((one << shift) - 1) != 0);
        let (value, shift) = if exp <= -bits {
            // units of 2^-WORD_BITS: the mantissa fits, unless the shift
            // exceeds a word and the bound rounds up to one unit
            let shift = (-exp - bits) as usize;
            (
                if shift >= WORD_BITS_USIZE {
                    one
                } else {
                    round(shift)
                },
                -bits,
            )
        } else if exp >= 1 {
            (mant, exp)
        } else {
            (round((-exp) as usize), 0)
        };
        Fix {
            value,
            shift,
            scaled,
        }
    }
}

/// Whether `t > cap * bound` for a word-sized simulated value.
#[inline]
fn above(t: Word, cap: Word, bound: Fix) -> bool {
    if bound.shift > 0 {
        // the bound is at least 2^WORD_BITS: above any simulated value
        return false;
    }
    let p = extend_word(cap) * extend_word(bound.value);
    if bound.shift < 0 {
        // t * 2^WORD_BITS > p
        extend_word(t) > p >> WORD_BITS
    } else {
        extend_word(t) > p
    }
}

/// Certified margin of the Lehmer rounds at an inner level of the half
/// reduction (see `super::half`).
///
/// A sub-step is only composed when the pair it produces keeps the level's
/// smaller remainder above `floor + cap * row` and the gap between the
/// remainders above `2 * cap + cap * row1`, all aligned to the shift of the
/// simulated remainders. Here `cap` is twice the largest entry of the round's
/// matrix after the sub-step, `row` the stop multiplier of the level applied to
/// the bound of the matrix of the level before the round (twice its largest
/// entry, like every bound here), `row1` that multiplier plus one applied to
/// it, and `2 * cap` the error of the simulated gap. The bound of the matrix
/// of the level after the sub-step grows to at most `cap` times its value
/// before: the largest entry of a product of two matrices is at most the
/// largest entry of the second factor times the largest row sum of the first,
/// which is below twice its largest entry. The bounds are rounded up and the
/// simulated values down (`c_new` is subtracted from the new remainder first).
#[derive(Clone, Copy)]
pub(super) struct Margin {
    /// The floor of the level in units of the simulated remainders.
    pub(super) floor: DoubleWord,
    row: Fix,
    /// The multiplier plus one applied to the row sums before the round.
    row1: Fix,
}

impl Margin {
    /// Whether the sub-step leading to the simulated pair `(prev, t)` (with `gap`
    /// the simulated distance between them) must be refused; `c_new` is the
    /// coefficient of the discarded low words in the new remainder, `cap` the
    /// bound of the round's matrix after it (twice its largest entry).
    #[inline]
    pub(super) fn breaks_word(&self, t: Word, gap: Word, cap: Word, c_new: Word) -> bool {
        let t = match t.checked_sub(c_new) {
            Some(t) => t,
            None => return true,
        };
        let t = match extend_word(t).checked_sub(self.floor) {
            Some(t) => t as Word,
            None => return true,
        };
        // t > cap * row and gap > 2 * cap + cap * row1, the bounds rounded up
        let twice = match cap.checked_mul(2) {
            Some(twice) => twice,
            // the simulated gap is below the error of the sub-step
            None => return true,
        };
        !above(t, cap, self.row) || gap <= twice || !above(gap - twice, cap, self.row1)
    }

    /// [`Margin::breaks_word`] on double-word simulated values, where the
    /// products do not fit a double word.
    #[inline]
    pub(super) fn breaks_dword(
        &self,
        t: DoubleWord,
        gap: DoubleWord,
        cap: Word,
        c_new: Word,
    ) -> bool {
        let t = match t.checked_sub(c_new as DoubleWord) {
            Some(t) => t,
            None => return true,
        };
        let t = match t.checked_sub(self.floor) {
            Some(t) => t,
            None => return true,
        };
        let twice = 2 * cap as DoubleWord;
        let cap = Scaled::from_word(cap);
        let greater = |lhs: DoubleWord, rhs: Scaled| Scaled::from_double(lhs) > rhs;
        // the same two conditions, the products through `Scaled`
        !greater(t, cap.mul_up(self.row.scaled))
            || gap <= twice
            || !greater(gap - twice, cap.mul_up(self.row1.scaled))
    }
}

/// `ceil(x / 2^shift)` as a double word, saturating when it does not fit: the
/// simulated remainders of a round are a word or a double word, and the floor
/// of the margin must be exact up to their width.
pub(super) fn ceil_shift(x: &[Word], shift: usize) -> DoubleWord {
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
pub(super) fn scaled_product(dst: &mut [Word], x: &[Word], mant: Word) -> usize {
    dst[..x.len()].copy_from_slice(x);
    let carry = mul::mul_word_in_place(&mut dst[..x.len()], mant);
    dst[x.len()] = carry;
    x.len() + 1
}

/// `ceil(mult * x)` into `dst`, or `None` when the result does not fit in `dst`
/// short of its last word. The value then exceeds any operand of the level, whose
/// scratch `dst` is.
pub(super) fn scale_up(dst: &mut [Word], x: &[Word], mult: Scaled) -> Option<usize> {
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

/// The certified stop rule of one recursion level of the half reduction (see
/// `super::half`): a level stops composing steps as soon as its smaller
/// remainder is at most `floor + mult * R` or its gap at most `(mult + 1) * R`,
/// where `R` bounds the row sums of the matrix of the level.
#[derive(Clone, Copy)]
pub(super) struct Rule<'a> {
    /// Every composed step keeps the smaller remainder strictly above the floor.
    pub(super) floor: &'a [Word],
    /// Every composed step keeps the smaller remainder above `mult` row sums and the
    /// gap between the two remainders above `mult + 1` row sums of the level's
    /// matrix. Zero disables both conditions (top level of `gcd`).
    pub(super) mult: Scaled,
}

/// The certified margin of the Lehmer rounds at an inner level: `row` is the
/// bound of the matrix of the level as composed so far, `pending` that of the
/// rounds still pending, both as [`Scaled`] numbers so that the margin costs a
/// constant time per round whatever the size of the entries; the bounds of the
/// margin are rounded up to words for the same reason. The product of the two
/// bounds is what the matrix of the level may have grown to once the round is
/// composed.
pub(super) fn level_margin(
    rule: &Rule<'_>,
    row: Scaled,
    pending: Scaled,
    alignment: usize,
) -> Margin {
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
        row: Fix::new(row),
        row1: Fix::new(row1),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ibig::IBig;
    use crate::ubig::UBig;
    use alloc::format;
    use alloc::vec;

    /// The fixed-point bounds of the margin are rounded up to a word in units of
    /// `2^shift` (`shift` below zero for bounds under one, above zero for bounds
    /// beyond a word), and the comparison against them is exact for the rounded
    /// bound.
    #[test]
    fn test_fix_rounds_up() {
        let w = WORD_BITS_USIZE;
        // (mantissa, exponent, the rounded bound, the exponent of its unit)
        let cases = [
            (HALF, 1 - w as isize, 1, 0),
            (HALF + 1, 1 - w as isize, 2, 0),
            (HALF, 0, HALF, 0),
            // beyond a word the mantissa is kept exact
            (HALF, 1, HALF, 1),
            (HALF + 1, 3, HALF + 1, 3),
            (HALF, -(w as isize), HALF, -(w as isize)),
            (HALF + 1, -(w as isize), HALF + 1, -(w as isize)),
            (Word::MAX, -(w as isize), Word::MAX, -(w as isize)),
            // below the resolution of the scaled word: one unit, not zero
            (HALF, -2 * w as isize, 1, -(w as isize)),
        ];
        for &(mant, exp, value, shift) in &cases {
            let bound = Fix::new(Scaled { mant, exp });
            assert_eq!((bound.value, bound.shift), (value, shift));
            // the rounded bound is never below the exact one, compared at the
            // resolution of the mantissa
            let up = (shift - exp) as usize;
            assert!(up <= w && (value as u128) << up >= mant as u128);

            for cap in [1, 2, HALF, Word::MAX] {
                for t in [0, 1, HALF - 1, HALF, HALF + 1, Word::MAX - 1, Word::MAX] {
                    // t > cap * value * 2^shift, in integers
                    let expected = if shift > 0 {
                        false
                    } else {
                        let product = cap as u128 * value as u128;
                        if shift < 0 {
                            t as u128 > product >> w
                        } else {
                            t as u128 > product
                        }
                    };
                    assert_eq!(above(t, cap, bound), expected, "t {t}, cap {cap}, bound {bound:?}");
                }
            }
        }
    }

    /// A rounded bound is never below the exact value `num / 2^shift`, and
    /// less than one unit of the last place above it.
    fn check_rounded_up(value: Scaled, num: &IBig, shift: usize, case: &str) {
        let m = IBig::from(value.mant);
        let e = value.exp + shift as isize;
        // `m / 2^e` against `num / 2^shift`, as integers
        let (scaled, exact) = if e >= 0 {
            (&m << e as usize, num.clone())
        } else {
            (m.clone(), num << (-e) as usize)
        };
        let shown = (value.mant, value.exp);
        assert!(scaled >= exact, "{case}: {shown:?} is below {num} / 2^{shift}");
        let below = scaled - (IBig::ONE << e.max(0) as usize);
        assert!(below < exact, "{case}: {shown:?} is loose against {num} / 2^{shift}");
    }

    /// The quotient of a word sequence rounded up to a double word, saturating
    /// at the double word.
    #[test]
    fn test_ceil_shift_saturates() {
        let w = WORD_BITS_USIZE;
        let full = DoubleWord::MAX;
        for (x, shift, expected) in [
            (vec![7], 0, 7),
            (vec![7], 1, 4),
            (vec![0, 1], w, 1),
            (vec![1, 1], w, 2),
            (vec![0, 1], w - 1, 2),
            // a double word of all ones: the rounding saturates
            (vec![Word::MAX, Word::MAX], 0, full),
            // the quotient does not fit a double word
            (vec![0, 0, 1], 0, full),
            (vec![Word::MAX, Word::MAX, 0], 1, full / 2 + 1),
            (vec![Word::MAX; 3], w, full),
        ] {
            assert_eq!(ceil_shift(&x, shift), expected, "{x:?} >> {shift}");
        }
    }

    /// Every operation rounds up, at each of its branches: a dropped bit, a
    /// mantissa that overflows or stays below a half (with and without a
    /// dropped bit), an addend below the resolution of the other, and the
    /// all-ones mantissa that carries into the exponent. `scaled` stands for
    /// `mant * 2^exp`; the exact values are `num / 2^(2 * WORD_BITS)` larger
    /// than the integers given.
    #[test]
    fn test_scaled_rounds_up() {
        let w = WORD_BITS_USIZE;
        let scaled = |mant: Word, exp: isize| Scaled { mant, exp };
        // the exact values, in units of 2^(-2w)
        let exact_sum = |a: Scaled, b: Scaled| {
            (IBig::from(a.mant) << (a.exp + 2 * w as isize) as usize)
                + (IBig::from(b.mant) << (b.exp + 2 * w as isize) as usize)
        };
        let one_plus = scaled(HALF + 1, 1 - w as isize); // 1 + 2^(1 - w)
        let tiny = scaled(HALF, -(2 * w as isize)); // 2^(-2w)
        for (x, shift) in [
            (vec![7], 0),
            (vec![7], 5),
            (vec![1, 1], 1),                 // a dropped bit
            (vec![0, 1], 1),                 // exact
            (vec![Word::MAX, Word::MAX], w), // all ones carry into the exponent
            (vec![Word::MAX; 3], 0),         // the mantissa is a full word
        ] {
            let value = Scaled::ratio_up(&x, shift);
            check_rounded_up(
                value,
                &IBig::from(UBig::from_words(&x)),
                shift,
                &format!("ratio_up({x:?}, {shift})"),
            );
        }
        for (a, b) in [
            (Scaled::from_word(3), Scaled::from_word(3)),
            (Scaled::from_word(1), Scaled::from_word(1)), // the product stays below a half
            (one_plus, one_plus),                         // below a half, with a dropped bit
            (Scaled::from_word(Word::MAX), Scaled::from_word(Word::MAX)), // a dropped bit
            (Scaled::ZERO, Scaled::from_word(3)),
        ] {
            let value = a.mul_up(b);
            let product = IBig::from(a.mant) * IBig::from(b.mant);
            let product = product << (a.exp + b.exp + 2 * w as isize) as usize;
            check_rounded_up(value, &product, 2 * w, &format!("({a:?}) * ({b:?})"));
        }
        for (a, b) in [
            (Scaled::from_word(1), Scaled::from_word(3)), // the mantissa overflows
            (Scaled::from_word(1), one_plus),             // ... with the dropped bit rounded up
            (one_plus, scaled(HALF, 2 - w as isize)),     // a dropped bit below the resolution
            (scaled(HALF, 1 - w as isize), scaled(HALF + 1, 2 - w as isize)), // exact across a shift
            (Scaled::from_word(1), tiny), // below the resolution of the other
            (Scaled::from_word(Word::MAX), tiny), // ... and the carry into the exponent
            (Scaled::ZERO, Scaled::from_word(3)),
            (Scaled::from_word(3), Scaled::ZERO),
        ] {
            let value = a.add_up(b);
            check_rounded_up(value, &exact_sum(a, b), 2 * w, &format!("({a:?}) + ({b:?})"));
        }
        // a double word is truncated to the mantissa
        let full = (extend_word(3) << w) + 5;
        let value = Scaled::from_double(full);
        let truncated = IBig::from(value.mant) << value.exp as usize;
        assert!(truncated <= IBig::from(full) && truncated + 4 > IBig::from(full));
        assert_eq!(Scaled::from_double(5), Scaled::from_word(5));
        // the comparison is of the values
        assert!(one_plus > Scaled::ONE && Scaled::ZERO < tiny && tiny < Scaled::ONE);
        assert_eq!(Scaled::ONE, scaled(HALF, 1 - w as isize));
    }
}
