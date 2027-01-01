use alloc::alloc::Layout;
use core::borrow::BorrowMut as _;
use core::mem;
use dashu_base::{ExtendedGcd, Gcd};

use super::half::Scaled;

use crate::{
    add,
    arch::word::{DoubleWord, SignedDoubleWord, SignedWord, Word},
    cmp::cmp_in_place,
    div,
    helper_macros::debug_assert_zero,
    memory::{self, Memory},
    mul,
    primitive::{
        extend_word, highest_dword, locate_top_word_plus_one, signed_extend_word, split_dword,
        split_signed_dword, WORD_BITS, WORD_BITS_USIZE,
    },
    shift, Sign,
};

/// Remove the leading zero words in an owning reference. Return
/// a null slice if the input is zero (but the start pointer still
/// points to the same address as input).
#[inline]
pub(super) fn trim_leading_zeros(words: &mut [Word]) -> &mut [Word] {
    words.split_at_mut(locate_top_word_plus_one(words)).0
}

/// Minimum length of words for using double word guessing on lehmer step
pub const MIN_DWORD_GUESS_LEN: usize = 300;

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
    pub(super) row: Fix,
    /// The multiplier plus one applied to the row sums before the round.
    pub(super) row1: Fix,
}

/// A bound of the margin, constant over a round, kept as a word so that the
/// comparison against it is a single product: a bound below one is rounded up
/// in units of `2^-WORD_BITS`, a bound from one up to `2^WORD_BITS` is rounded
/// up to an integer, and a larger one keeps its mantissa and exponent (the
/// simulated values of the double-word guess reach `2^(2 * WORD_BITS)`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Fix {
    value: Word,
    /// The binary exponent of the unit of `value`.
    shift: isize,
}

impl Fix {
    /// The bound `mant * 2^exp` rounded up.
    pub(super) fn new(mant: Word, exp: isize) -> Fix {
        let bits = WORD_BITS as isize;
        let one: Word = 1;
        // the value shifted down, rounded up to the next integer
        let round = |shift: usize| (mant >> shift) + Word::from(mant & ((one << shift) - 1) != 0);
        if exp <= -bits {
            // units of 2^-WORD_BITS: the mantissa fits, unless the shift
            // exceeds a word and the bound rounds up to one unit
            let shift = (-exp - bits) as usize;
            Fix {
                value: if shift >= WORD_BITS_USIZE {
                    one
                } else {
                    round(shift)
                },
                shift: -bits,
            }
        } else if exp >= 1 {
            Fix {
                value: mant,
                shift: exp,
            }
        } else {
            Fix {
                value: round((-exp) as usize),
                shift: 0,
            }
        }
    }

    /// The bound as a [`Scaled`] number, exactly.
    fn scaled(self) -> Scaled {
        Scaled::from_word(self.value).shifted(self.shift)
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

impl Margin {
    /// Whether the sub-step leading to the simulated pair `(prev, t)` (with `gap`
    /// the simulated distance between them) must be refused; `c_new` is the
    /// coefficient of the discarded low words in the new remainder, `cap` the
    /// bound of the round's matrix after it (twice its largest entry).
    #[inline]
    fn breaks_word(&self, t: Word, gap: Word, cap: Word, c_new: Word) -> bool {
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
    fn breaks_dword(&self, t: DoubleWord, gap: DoubleWord, cap: Word, c_new: Word) -> bool {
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
        let greater = |lhs: DoubleWord, rhs: Scaled| {
            Scaled::cmp(&Scaled::from_double(lhs), &rhs) == core::cmp::Ordering::Greater
        };
        // the same two conditions, the products through `Scaled`
        !greater(t, cap.mul_up(self.row.scaled()))
            || gap <= twice
            || !greater(gap - twice, cap.mul_up(self.row1.scaled()))
    }
}

/// Estimate the bezout coefficients using the highest word,
/// return the coefficients (a, b, c, d) such that gcd(x, y) = gcd(ax - by, dy - cx)
///
/// If the guess has completely failed, then (b and c will be zero.)
///
/// The composed sub-steps are exact steps of the Euclid sequence of the true
/// operands: writing `x = xbar * 2^s + ex` and `y = ybar * 2^s + ey` with
/// `0 <= ex, ey < 2^s`, the matrix `(a, b, c, d)` composed so far maps the
/// true remainders to `xbar * 2^s + (-b, a) * 2^s` and
/// `ybar * 2^s + (-c, d) * 2^s`. A sub-step with the simulated quotient `q` is
/// only composed when the quotient of the true remainders is `q` as well: the
/// first sub-step needs `t >= b + q * d` and `t + a + q * c <= ybar - c`, and
/// the second one (whose dividend is the first remainder and whose divisor is
/// bounded below by `(xbar - b) * 2^s`) needs `t >= c + q * a` and
/// `t + d + q * b <= xbar - b`.
///
/// `stop` is the optional stopping threshold for the partial Euclidean
/// algorithm: it is the bound on the (true) smaller remainder `y`, shifted
/// down to the same alignment as `ybar`. A round's second sub-step is only
/// composed when the simulated remainder resulting from it certifies that
/// the true remainder stays above the bound (see [partial_gcd_in_place] for
/// the margin derivation). This single check is what makes the partial gcd
/// exact; the pairs skipped inside a composed step are all covered by the
/// strict decrease of the remainder sequence.
///
/// `margin` is the certified margin of an inner level of the half reduction
/// (see [`Margin`]): a sub-step is then also refused when the pair it
/// produces would cross the stop rule of the level.
pub(super) fn lehmer_guess(
    mut xbar: Word,
    mut ybar: Word,
    stop: Option<Word>,
    margin: Option<Margin>,
) -> (Word, Word, Word, Word) {
    debug_assert!(xbar >= ybar);
    const COEFF_LIMIT: Word = SignedWord::MAX as Word;

    let (mut a, mut b, mut c, mut d) = (1, 0, 0, 1);
    while ybar != 0 {
        let q = xbar / ybar;
        if q > COEFF_LIMIT {
            break;
        }

        let r = a + q * c;
        let s = b + q * d;
        let t = xbar - q * ybar;

        if r > COEFF_LIMIT || s > COEFF_LIMIT {
            break;
        }
        if t < s || t + r > ybar - c {
            break;
        }
        // Certified margin of an inner level: the pair after this sub-step is
        // (ybar, t) once the operands exchange their roles.
        if let Some(margin) = margin.as_ref() {
            if margin.breaks_word(t, ybar - t, 2 * r.max(s).max(c).max(d), s) {
                break;
            }
        }

        a = r;
        b = s;
        xbar = t;

        if xbar == b {
            break;
        }

        let q = ybar / xbar;
        if q > COEFF_LIMIT {
            break;
        }

        let r = d + q * b;
        let s = c + q * a;
        let t = ybar - q * xbar;

        if r > COEFF_LIMIT || s > COEFF_LIMIT {
            break;
        }
        if t < s || t + r > xbar - b {
            break;
        }
        // Partial gcd stop: the pair produced by this sub-step is only
        // certified to stay above the bound when the candidate (t, s) keeps
        // the margin, so otherwise this sub-step must not be composed.
        if let Some(bound_bar) = stop {
            if t <= bound_bar || t - bound_bar <= s {
                break;
            }
        }
        // Certified margin of an inner level: the pair after this sub-step is
        // (xbar, t).
        if let Some(margin) = margin.as_ref() {
            if margin.breaks_word(t, xbar - t, 2 * a.max(b).max(r).max(s), s) {
                break;
            }
        }

        d = r;
        c = s;
        ybar = t;

        if ybar == c {
            break;
        }
    }

    (a, b, c, d)
}

/// Get the (aligned) highest bits of x and y with the width of a Word.
/// If y < x, then y will be padded with leading zeros.
/// Returns the alignment shift together with the aligned words: the shifted
/// words are `x >> shift` and `y >> shift` truncated to a Word.
#[inline]
pub(super) fn highest_word_normalized(x: &[Word], y: &[Word]) -> (Word, Word, usize) {
    let x_hi2 = highest_dword(x);
    let y_hi2 = match x.len() - y.len() {
        0 => highest_dword(y),
        1 => extend_word(*y.last().unwrap()),
        _ => 0,
    };
    let shift = x_hi2.leading_zeros();
    let (_, x_hi) = split_dword(x_hi2 << shift);
    let (_, y_hi) = split_dword(y_hi2 << shift);
    let alignment = (x.len() - 1) * WORD_BITS_USIZE - shift as usize;
    (x_hi, y_hi, alignment)
}

/// Same as [lehmer_guess] but use the highest double word
pub(super) fn lehmer_guess_dword(
    mut xbar: DoubleWord,
    mut ybar: DoubleWord,
    stop: Option<DoubleWord>,
    margin: Option<Margin>,
) -> (Word, Word, Word, Word) {
    debug_assert!(xbar >= ybar);
    const COEFF_LIMIT: DoubleWord = SignedWord::MAX as DoubleWord;

    let (mut a, mut b, mut c, mut d) = (1, 0, 0, 1);
    while ybar != 0 {
        let q = xbar / ybar;

        if q > COEFF_LIMIT {
            break;
        }

        let r = a + q * c;
        let s = b + q * d;
        let t = xbar - q * ybar;

        if r > COEFF_LIMIT || s > COEFF_LIMIT {
            break;
        }
        if t < s || t + r > ybar - c {
            break;
        }
        // Certified margin of an inner level: the pair after this sub-step is
        // (ybar, t) once the operands exchange their roles.
        if let Some(margin) = margin.as_ref() {
            if margin.breaks_dword(t, ybar - t, (2 * r.max(s).max(c).max(d)) as Word, s as Word) {
                break;
            }
        }

        a = r;
        b = s;
        xbar = t;

        if xbar == b {
            break;
        }

        let q = ybar / xbar;
        if q > COEFF_LIMIT {
            break;
        }

        let r = d + q * b;
        let s = c + q * a;
        let t = ybar - q * xbar;

        if r > COEFF_LIMIT || s > COEFF_LIMIT {
            break;
        }
        if t < s || t + r > xbar - b {
            break;
        }
        // Partial gcd stop: same single check as in [lehmer_guess].
        if let Some(bound_bar) = stop {
            if t <= bound_bar || t - bound_bar <= s {
                break;
            }
        }
        // Certified margin of an inner level: the pair after this sub-step is
        // (xbar, t).
        if let Some(margin) = margin.as_ref() {
            if margin.breaks_dword(t, xbar - t, (2 * a.max(b).max(r).max(s)) as Word, s as Word) {
                break;
            }
        }

        d = r;
        c = s;
        ybar = t;

        if ybar == c {
            break;
        }
    }

    // by now, abcd are all smaller than COEFF_LIMIT, so they fits in Words
    (a as Word, b as Word, c as Word, d as Word)
}

/// Get the (aligned) highest bits of x and y with the width of a DoubleWord.
/// If y < x, then y will be padded with leading zeros.
/// Returns the alignment shift together with the aligned words: the shifted
/// words are `x >> shift` and `y >> shift` truncated to a DoubleWord.
#[inline]
pub(super) fn highest_dword_normalized(x: &[Word], y: &[Word]) -> (DoubleWord, DoubleWord, usize) {
    debug_assert!(x.len() >= 3);
    let (x0, x_lo) = x.split_last().unwrap();
    let x12 = highest_dword(x_lo);
    let (y0, y12) = match x.len() - y.len() {
        0 => {
            let (y0, y_lo) = y.split_last().unwrap();
            (*y0, highest_dword(y_lo))
        }
        1 => (0, highest_dword(y)),
        2 => (0, extend_word(*y.last().unwrap())),
        _ => (0, 0),
    };
    let shift = x0.leading_zeros();
    let x_hi = extend_word(*x0) << (shift + WORD_BITS) | x12 >> (WORD_BITS - shift);
    let y_hi = extend_word(y0) << (shift + WORD_BITS) | y12 >> (WORD_BITS - shift);
    let alignment = (x.len() - 2) * WORD_BITS_USIZE - shift as usize;
    (x_hi, y_hi, alignment)
}

/// Compare two numbers as slices, allowing empty (zero) slices. Unlike
/// [cmp_in_place], this doesn't require the inputs to be non-zero.
#[inline]
pub(super) fn cmp_zero_ok(lhs: &[Word], rhs: &[Word]) -> core::cmp::Ordering {
    match (lhs.is_empty(), rhs.is_empty()) {
        (true, true) => core::cmp::Ordering::Equal,
        (true, false) => core::cmp::Ordering::Less,
        (false, true) => core::cmp::Ordering::Greater,
        (false, false) => cmp_in_place(lhs, rhs),
    }
}

/// Calculate (x, y) = (a*x - b*y, d*y - c*x) in a single run.
///
/// Assuming x > y and (a, b, c, d) are calculated by lehmer_guess. Since the
/// coefficients are estimated by lehmer_guess, it will reduce the x by almost 1.
pub(crate) fn lehmer_step(x: &mut [Word], y: &mut [Word], a: Word, b: Word, c: Word, d: Word) {
    debug_assert!(x.len() >= y.len() && x.len() - y.len() <= 1);
    debug_assert!(a <= SignedWord::MAX as Word && b <= SignedWord::MAX as Word);
    debug_assert!(c <= SignedWord::MAX as Word && d <= SignedWord::MAX as Word);
    let (a, b) = (signed_extend_word(a), signed_extend_word(b));
    let (c, d) = (signed_extend_word(c), signed_extend_word(d));

    let (mut x_carry, mut y_carry) = (0, 0);
    for (x_i, y_i) in x.iter_mut().zip(y.iter_mut()) {
        let (sx_i, sy_i) = (signed_extend_word(*x_i), signed_extend_word(*y_i));
        let (x_new, cx) = split_signed_dword(a * sx_i - b * sy_i + x_carry as SignedDoubleWord);
        let (y_new, cy) = split_signed_dword(d * sy_i - c * sx_i + y_carry as SignedDoubleWord);
        x_carry = cx;
        y_carry = cy;
        *x_i = x_new;
        *y_i = y_new;
    }

    // if the carry words are not zero, then at most one additional step is required
    if x_carry != 0 {
        let x_top = x.last_mut().unwrap();
        debug_assert_eq!(y_carry as SignedDoubleWord, c * signed_extend_word(*x_top));
        let (x_new, cx) =
            split_signed_dword(a * signed_extend_word(*x_top) + x_carry as SignedDoubleWord);
        debug_assert_eq!(cx, 0);
        *x_top = x_new;
    }
}

/// Temporary memory required for gcd.
#[inline]
pub fn memory_requirement_up_to(lhs_len: usize, rhs_len: usize) -> Layout {
    memory_requirement_up_to_with(lhs_len, rhs_len, super::half::threshold::half_gcd())
}

/// [memory_requirement_up_to] with an explicit recursion threshold of the half
/// reduction (in words).
pub(super) fn memory_requirement_up_to_with(
    lhs_len: usize,
    rhs_len: usize,
    threshold: usize,
) -> Layout {
    // The scratchpad is reserved ONCE from the initial operand lengths, but each
    // euclidean step's division dispatches on the *current* lengths. As Lehmer shrinks
    // y while x stays large, a later step can divide a still-large x by a much smaller y
    // and take the Burnikel-Ziegler path — even when the first (similarly-sized)
    // division was "simple" and needed no scratch. `div::memory_requirement_exact` only
    // bounds a *single* division with the given lengths, so it under-reserves here.
    //
    // Reserve the worst case reachable in the loop instead: every in-loop division has a
    // divisor R ≤ rhs_len and a quotient split min(R/2, L-R) ≤ rhs_len/2. The
    // per-shape multiplication budget is not monotone in the split (the Toom-4x2
    // band), so the split-range envelope at total rhs_len bounds them all
    // (independent of lhs_len). It returns zero_layout for small operands
    // automatically, since mul's own schoolbook threshold gates it.
    let _ = lhs_len;
    let lehmer = mul::memory_chain_budget_envelope(rhs_len, rhs_len / 2);
    // operands large enough for the recursive half reduction also need its budget
    if super::half::recurses(lhs_len, threshold) {
        memory::max_layout(lehmer, super::half::memory_requirement(lhs_len, threshold))
    } else {
        lehmer
    }
}

pub(crate) fn gcd_in_place(
    lhs: &mut [Word],
    rhs: &mut [Word],
    memory: &mut Memory,
) -> (usize, bool) {
    gcd_in_place_with(lhs, rhs, memory, super::half::threshold::half_gcd())
}

/// [gcd_in_place] with an explicit recursion threshold of the half reduction.
pub(super) fn gcd_in_place_with(
    lhs: &mut [Word],
    rhs: &mut [Word],
    memory: &mut Memory,
    threshold: usize,
) -> (usize, bool) {
    // keep x >= y though the algorithm, and track the source of x and y
    debug_assert!(cmp_in_place(lhs, rhs).is_ge());
    let (mut x, mut y, mut swapped) = (lhs, rhs, false);

    while y.len() > 2 {
        // large operands: advance the sequence with the recursive half reduction
        if let Some(exchanged) = super::half::step(x, y, None, None, threshold, memory) {
            if exchanged {
                mem::swap(&mut x, &mut y);
                swapped = !swapped;
            }
            x = trim_leading_zeros(x);
            y = trim_leading_zeros(y);
            continue;
        }

        // Guess the coefficients based on the highest words
        let (a, b, c, d) = if x.len() < MIN_DWORD_GUESS_LEN {
            let (x_hi, y_hi, _) = highest_word_normalized(x, y);
            lehmer_guess(x_hi, y_hi, None, None)
        } else {
            let (x_hi, y_hi, _) = highest_dword_normalized(x, y);
            lehmer_guess_dword(x_hi, y_hi, None, None)
        };

        if b == 0 {
            // The guess has failed, do a euclidean step (x, y) = (y, x % y)
            let (shift, fast_div_top) = div::normalize(y);
            let _rem = div::div_rem_unshifted_in_place(x, y, shift, fast_div_top, memory);
            let mut r = &mut x[..y.len()];
            debug_assert_zero!(shift::shr_in_place(y, shift));
            debug_assert_zero!(shift::shr_in_place(r, shift));
            r = trim_leading_zeros(r);

            // swap: (x, y) = (y, r)
            x = mem::replace(&mut y, r);
            swapped = !swapped;
        } else {
            // The lehmer guess succeeded, use the coefficients to update x, y
            lehmer_step(x, y, a, b, c, d);
            x = trim_leading_zeros(x);
            y = trim_leading_zeros(y);
            if cmp_in_place(x, y).is_le() {
                mem::swap(&mut x, &mut y);
                swapped = !swapped;
            }
        }
    }

    if y.is_empty() {
        // the gcd result is in x
        (x.len(), swapped)
    } else if y.get(1).unwrap_or(&0) == &0 {
        // forward to single word gcd, store result in x
        let y_word = *y.first().unwrap();
        let x_word = div::rem_by_word(x, y_word);
        x[0] = x_word.gcd(y_word);
        (1, swapped)
    } else {
        // forward to double word gcd, store result in x
        let y_dword = highest_dword(y);
        let x_dword = div::rem_by_dword(x, y_dword);
        let (g_lo, g_hi) = split_dword(x_dword.gcd(y_dword));

        x[0] = g_lo;
        if g_hi != 0 {
            x[1] = g_hi;
            (2, swapped)
        } else {
            (1, swapped)
        }
    }
}

/// Partial Euclidean algorithm for two multi-digit integers, which stops
/// before reaching the gcd
///
/// This function assumes `lhs > rhs > 0` and `bound < lhs`, with all the
/// input slices trimmed. It walks the standard Euclidean sequence starting
/// from `(lhs, rhs)` and stops at the first adjacent pair `(prev, curr)` in
/// the sequence with `curr <= bound` (possibly with `curr == 0` when the
/// sequence terminates before the bound is crossed).
///
/// The pair is stored in the input buffers: `curr` is stored in `rhs` (with
/// `prev` in `lhs`) if the third returned value is true, and in `lhs`
/// (with `prev` in `rhs`) otherwise. The first two returned values are the
/// lengths of `prev` and `curr`.
///
/// The exactness of the stop position matters for the callers: `curr` must
/// be the first element of the standard sequence that drops to the bound,
/// so that `prev` is still strictly larger than the bound. However a Lehmer
/// step composes several Euclid sub-steps at once, which could jump over the
/// crossing point. To prevent this, a round's second sub-step is only
/// composed when the pair it produces is certified to stay above the bound:
///
/// With the shift `s` of the normalization, `x = 2^s * xbar + ex` and
/// `y = 2^s * ybar + ey` where `0 <= ex, ey < 2^s`. The composed sub-steps
/// `(a, b, c, d)` map the true remainders to
/// `y' = d*y - c*x >= 2^s * (ybar' - c)` where `ybar' = d*ybar - c*xbar` is
/// the simulated value (the discarded error term is bounded by `c * 2^s`).
/// Therefore as long as `ybar' >= bound_bar + c + 1` (with
/// `bound_bar = bound >> s`), the true `y'` stays above
/// `2^s * bound_bar + 2^s > bound`. A candidate violating this margin is not
/// committed, so every pair fully composed inside the guess keeps its `curr`
/// above the bound, and the pairs skipped between two such pairs have their
/// `curr` strictly larger than the next committed one (the remainders
/// strictly decrease). The caller checks every applied pair exactly against
/// the bound, so the first crossing pair is always materialized and caught
/// exactly; the `prev` of a returned pair is either the previous pair's
/// exact-verified `curr` or lies strictly between two certified remainders.
/// The margin on a round's first sub-step would certify nothing extra (the
/// unchanged remainder is the intermediate pair's `prev`, whose bound status
/// is decided by the exact comparisons) and is intentionally not checked.
pub(crate) fn partial_gcd_in_place(
    lhs: &mut [Word],
    rhs: &mut [Word],
    bound: &[Word],
    memory: &mut Memory,
) -> (usize, usize, bool) {
    partial_gcd_in_place_with(lhs, rhs, bound, memory, super::half::threshold::half_gcd())
}

/// [partial_gcd_in_place] with an explicit recursion threshold of the half reduction.
pub(super) fn partial_gcd_in_place_with(
    lhs: &mut [Word],
    rhs: &mut [Word],
    bound: &[Word],
    memory: &mut Memory,
    threshold: usize,
) -> (usize, usize, bool) {
    // keep x >= y though the algorithm, and track the source of x and y
    debug_assert!(cmp_in_place(lhs, rhs).is_ge());
    debug_assert!(cmp_zero_ok(bound, lhs).is_lt());
    let (mut x, mut y, mut swapped) = (lhs, rhs, false);

    // if rhs is already below the bound, the first pair (lhs, rhs) is the answer
    if cmp_zero_ok(y, bound).is_le() {
        return (x.len(), y.len(), true);
    }

    while y.len() > 2 {
        // large operands: advance the sequence with the recursive half reduction. Its
        // child levels are floored by the bound, so no composed step crosses it and
        // the exact comparison still pins down the first crossing pair.
        if let Some(exchanged) = super::half::step(x, y, Some(bound), None, threshold, memory) {
            if exchanged {
                mem::swap(&mut x, &mut y);
                swapped = !swapped;
            }
            x = trim_leading_zeros(x);
            y = trim_leading_zeros(y);
            if cmp_zero_ok(y, bound).is_le() {
                return (x.len(), y.len(), !swapped);
            }
            continue;
        }

        // Guess the coefficients based on the highest words. The bound is
        // aligned to the same normalization shift as the guess, so that the
        // guess stops composing sub-steps before the true remainder can
        // reach the bound.
        let (a, b, c, d) = if x.len() < MIN_DWORD_GUESS_LEN {
            let (x_hi, y_hi, alignment) = highest_word_normalized(x, y);
            lehmer_guess(x_hi, y_hi, Some(shift::shr_to_word(bound, alignment)), None)
        } else {
            let (x_hi, y_hi, alignment) = highest_dword_normalized(x, y);
            lehmer_guess_dword(x_hi, y_hi, Some(shift::shr_to_dword(bound, alignment)), None)
        };

        if b == 0 {
            // The guess has failed (or the bound is within reach of the next
            // sub-steps), do a euclidean step (x, y) = (y, x % y). This is
            // a single exact step of the sequence.
            let (shift, fast_div_top) = div::normalize(y);
            let _rem = div::div_rem_unshifted_in_place(x, y, shift, fast_div_top, memory);
            let mut r = &mut x[..y.len()];
            debug_assert_zero!(shift::shr_in_place(y, shift));
            debug_assert_zero!(shift::shr_in_place(r, shift));
            r = trim_leading_zeros(r);

            // swap: (x, y) = (y, r)
            x = mem::replace(&mut y, r);
            swapped = !swapped;
        } else {
            // The lehmer guess succeeded, use the coefficients to update x, y
            lehmer_step(x, y, a, b, c, d);
            x = trim_leading_zeros(x);
            y = trim_leading_zeros(y);
            if cmp_in_place(x, y).is_le() {
                mem::swap(&mut x, &mut y);
                swapped = !swapped;
            }
        }

        // stop at the first pair with y <= bound. The margin committed inside
        // the guess keeps the fully-composed pairs above the bound (the
        // skipped ones strictly larger), so the first crossing pair can only
        // be this one, and the exact comparison pins it down.
        if cmp_zero_ok(y, bound).is_le() {
            return (x.len(), y.len(), !swapped);
        }
    }

    // forward to word-sized euclidean steps: exact single steps until the
    // bound is reached. y decreases strictly on each step, so it terminates.
    while cmp_zero_ok(y, bound).is_gt() {
        debug_assert!(cmp_in_place(x, y).is_ge());
        if y.len() == 1 {
            let y_word = *y.first().unwrap();
            // rem_by_word requires at least two words, fall back to the
            // primitive operation when x shrank to a single word
            let r = if x.len() == 1 {
                x[0] % y_word
            } else {
                div::rem_by_word(x, y_word)
            };
            x[0] = r;
            let r_slice = trim_leading_zeros(&mut x[..1]);
            x = mem::replace(&mut y, r_slice);
            swapped = !swapped;
        } else {
            let y_dword = highest_dword(y);
            let r = div::rem_by_dword(x, y_dword);
            let (r_lo, r_hi) = split_dword(r);
            x[0] = r_lo;
            if r_hi != 0 {
                debug_assert!(x.len() > 1);
                x[1] = r_hi;
            }
            let r_len = if r_hi != 0 { 2 } else { 1 };
            let r_slice = trim_leading_zeros(&mut x[..r_len]);
            x = mem::replace(&mut y, r_slice);
            swapped = !swapped;
        }
    }

    (x.len(), y.len(), !swapped)
}

/// Calculate `(x, y) = (a*x + b*y, c*x + d*y)` in a single run, the argument `len` is used
/// to bound the iteration range (this function operates on x[..len] and y[..len]). Returns carry words.
pub(super) fn lehmer_ext_step(
    x: &mut [Word],
    y: &mut [Word],
    len: usize,
    a: Word,
    b: Word,
    c: Word,
    d: Word,
) -> (Word, Word) {
    debug_assert!(len <= x.len() && len <= y.len());
    debug_assert!(a <= SignedWord::MAX as Word && b <= SignedWord::MAX as Word);
    debug_assert!(c <= SignedWord::MAX as Word && d <= SignedWord::MAX as Word);
    let (a, b) = (extend_word(a), extend_word(b));
    let (c, d) = (extend_word(c), extend_word(d));

    let (mut x_carry, mut y_carry) = (0, 0);
    for (x_i, y_i) in x.iter_mut().zip(y.iter_mut()).take(len) {
        let (sx_i, sy_i) = (extend_word(*x_i), extend_word(*y_i));
        let (x_new, cx) = split_dword(a * sx_i + b * sy_i + extend_word(x_carry));
        let (y_new, cy) = split_dword(c * sx_i + d * sy_i + extend_word(y_carry));
        x_carry = cx;
        y_carry = cy;
        *x_i = x_new;
        *y_i = y_new;
    }
    (x_carry, y_carry)
}

/// Finish an in-place update `t += v` of a coefficient, where `v` has just been added into
/// `t[..sum_len]` with a carry out of `carry`, and `t` had `old_len` significant words before
/// the update (the words above them being zero). Returns the new number of significant words.
///
/// The previous value can be longer than the addend (e.g. when a quotient of 1 is applied to
/// a shorter coefficient), in which case the carry continues into its upper words.
pub(super) fn settle_coeff_carry(
    t: &mut [Word],
    sum_len: usize,
    old_len: usize,
    carry: Word,
) -> usize {
    if old_len > sum_len {
        if add::add_word_in_place(&mut t[sum_len..old_len], carry) {
            t[old_len] = 1;
            old_len + 1
        } else {
            old_len
        }
    } else if carry > 0 {
        t[sum_len] = carry;
        sum_len + 1
    } else {
        locate_top_word_plus_one(&t[..sum_len])
    }
}

/// Temporary memory required for extended gcd.
pub fn memory_requirement_ext_up_to(lhs_len: usize, rhs_len: usize) -> Layout {
    memory_requirement_ext_up_to_with(lhs_len, rhs_len, super::half::threshold::half_gcd())
}

/// [memory_requirement_ext_up_to] with an explicit recursion threshold of the half
/// reduction (in words).
pub(super) fn memory_requirement_ext_up_to_with(
    lhs_len: usize,
    rhs_len: usize,
    threshold: usize,
) -> Layout {
    // Required memory:
    // - two numbers (t0 & t1) with at most the same size as lhs, add 1 buffer word
    // - temporary space for a division (for euclidean step, see memory_requirement_up_to
    //   for why the loop-wide bound rather than the initial lengths), and later a
    //   multiplication (for coeff update)
    let t_words = 2 * lhs_len + 2;
    // Worst-case in-loop division / coeff update. The envelope (not a
    // single sampled split) is required because the Toom-4x2 band
    // makes the budget non-monotone in the split.
    let division = mul::memory_chain_budget_envelope(rhs_len, rhs_len / 2);
    // The coefficient update multiplies a quotient by a coefficient into the
    // (lhs_len + 1)-word coefficient buffer.
    let coefficient = mul::memory_chain_budget_envelope(lhs_len + 1, (lhs_len + 1) / 2);
    let lehmer = memory::max_layout(division, coefficient);
    // operands large enough for the recursive half reduction also need its budget
    let reduction = if super::half::recurses(lhs_len, threshold) {
        super::half::memory_requirement(lhs_len, threshold)
    } else {
        memory::zero_layout()
    };
    memory::add_layout(memory::array_layout::<Word>(t_words), memory::max_layout(lehmer, reduction))
}

pub fn gcd_ext_in_place(
    lhs: &mut [Word],
    rhs: &mut [Word],
    memory: &mut Memory,
) -> (usize, usize, Sign) {
    gcd_ext_in_place_with(lhs, rhs, memory, super::half::threshold::half_gcd())
}

/// [gcd_ext_in_place] with an explicit recursion threshold of the half reduction.
pub(super) fn gcd_ext_in_place_with(
    lhs: &mut [Word],
    rhs: &mut [Word],
    memory: &mut Memory,
    threshold: usize,
) -> (usize, usize, Sign) {
    let lhs_len = lhs.len();

    // keep x >= y though the algorithm, and track the source of x and y using the swapped flag
    debug_assert!(cmp_in_place(lhs, rhs).is_ge());
    // Use `borrow_mut` to be able to claim back `lhs` and `rhs`
    let (mut x, mut y) = (lhs.borrow_mut(), rhs.borrow_mut());
    let mut swapped = false;

    // the normal way is to have four variables s0, s1, t0, t1 and keep gcd(x, y) = gcd(lhs, rhs),
    // x = s0*lhs - t0*rhs, y = t1*rhs - s1*lhs. Here we simplify it by only tracking the
    // coefficient of rhs, so that x = -t0*rhs mod lhs, y = t1*rhs mod lhs,
    let (mut t0, mut memory) = memory.allocate_slice_fill::<Word>(lhs_len + 1, 0);
    let (mut t1, mut memory) = memory.allocate_slice_fill::<Word>(lhs_len + 1, 0);
    let (mut t0_len, mut t1_len) = (1, 1);
    *t1.first_mut().unwrap() = 1;

    // loop, reduce x, y until the smaller one (y) fits in a single word
    while y.len() > 1 {
        // large operands: advance the sequence with the recursive half reduction,
        // transforming the coefficients along
        {
            let mut coefficients =
                super::half::Coefficients::new(&mut *t0, t0_len, &mut *t1, t1_len);
            if let Some(exchanged) =
                super::half::step(x, y, None, Some(&mut coefficients), threshold, &mut memory)
            {
                // the coefficient buffers follow their operands: the reduction
                // exchanges them exactly when it exchanges the operands, and its
                // lengths already describe the exchanged buffers
                let (l0, l1) = coefficients.lens();
                t0_len = l0;
                t1_len = l1;
                if exchanged {
                    mem::swap(&mut x, &mut y);
                    mem::swap(&mut t0, &mut t1);
                    swapped = !swapped;
                }
                x = trim_leading_zeros(x);
                y = trim_leading_zeros(y);
                continue;
            }
        }

        // Guess the coefficients based on the highest words
        let (a, b, c, d) = if x.len() < MIN_DWORD_GUESS_LEN {
            let (x_hi, y_hi, _) = highest_word_normalized(x, y);
            lehmer_guess(x_hi, y_hi, None, None)
        } else {
            let (x_hi, y_hi, _) = highest_dword_normalized(x, y);
            lehmer_guess_dword(x_hi, y_hi, None, None)
        };

        if b == 0 {
            // The guess has failed, do a euclidean step (x, y) = (y, x % y)
            let (shift, fast_div_top) = div::normalize(y);
            let q_top = div::div_rem_unshifted_in_place(x, y, shift, fast_div_top, &mut memory);
            let (mut r, mut q_lo) = x.split_at_mut(y.len());
            debug_assert_zero!(shift::shr_in_place(y, shift));
            debug_assert_zero!(shift::shr_in_place(r, shift));
            r = trim_leading_zeros(r);
            if q_top == 0 {
                q_lo = trim_leading_zeros(q_lo);
            }

            // update coefficient t0 += q*t1
            let qt1_len = q_lo.len() + t1_len;
            let mut t_carry = mul::add_signed_mul(
                &mut t0[..qt1_len],
                Sign::Positive,
                q_lo,
                &t1[..t1_len],
                &mut memory,
            ) as Word;
            if q_top > 0 {
                t_carry += mul::add_mul_word_in_place(
                    &mut t0[q_lo.len()..qt1_len.min(lhs_len)],
                    q_top,
                    &t1[..t1_len],
                );
            }
            t0_len = settle_coeff_carry(t0, qt1_len, t0_len, t_carry);

            // swap: (x, y) = (y, r)
            x = mem::replace(&mut y, r);
            mem::swap(&mut t0, &mut t1);
            mem::swap(&mut t0_len, &mut t1_len);
            swapped = !swapped;
        } else {
            // The lehmer guess succeeded, use the coefficients to update x, y and t0, t1
            lehmer_step(x, y, a, b, c, d);
            x = trim_leading_zeros(x);
            y = trim_leading_zeros(y);

            // (t0, t1) = (a*t0 - b*t1, d*t1 - c*t0), here we do unsigned operations.
            let tmax_len = t0_len.max(t1_len);
            let (t0_carry, t1_carry) = lehmer_ext_step(t0, t1, tmax_len, a, b, c, d);
            if t0_carry > 0 {
                t0[tmax_len] = t0_carry;
                t0_len = tmax_len + 1;
            } else {
                t0_len = locate_top_word_plus_one(&t0[..tmax_len]);
            }
            if t1_carry > 0 {
                t1[tmax_len] = t1_carry;
                t1_len = tmax_len + 1;
            } else {
                t1_len = locate_top_word_plus_one(&t1[..tmax_len]);
            }

            // make sure x > y
            if cmp_in_place(x, y).is_le() {
                mem::swap(&mut x, &mut y);
                mem::swap(&mut t0, &mut t1);
                mem::swap(&mut t0_len, &mut t1_len);
                swapped = !swapped;
            }
        }
    }

    // If y is zero, then the gcd result is in x now.
    // Note that y.len() == 0 is equivalent to y == 0, which is guaranteed by trim_leading_zeros.
    if y.is_empty() {
        let x_len = x.len();
        // We are not using the borrwed `x` / `y` anymore, so we can
        // claim back the original `lhs` / `rhs`.
        if !swapped {
            rhs[..x_len].copy_from_slice(&lhs[..x_len]);
        }
        lhs[..t0_len].copy_from_slice(&t0[..t0_len]);
        let sign = Sign::from(!swapped);
        return (x_len, t0_len, sign);
    }

    // before forwarding to single word gcd, first reduce x by y:
    // x_word = x % y; x /= y
    let y_word = *y.first().unwrap();
    let x_word = div::div_by_word_in_place(x, y_word);
    let xt1_len = x.len() + t1_len;
    let t_carry =
        mul::add_signed_mul(&mut t0[..xt1_len], Sign::Positive, x, &t1[..t1_len], &mut memory)
            as Word;
    t0_len = settle_coeff_carry(t0, xt1_len, t0_len, t_carry);

    // forward to single word gcd
    let (g_word, cx, cy) = x_word.gcd_ext(y_word);
    swapped ^= (cx < 0) || (cx == 0 && cy > 0);

    // let lhs stores |b| = |cx| * t0 + |cy| * t1
    // by now, number of words in |b| should be close to lhs

    // We are not using the borrwed `x` / `y` anymore, so we can
    // claim back the original `lhs` / `rhs`.
    *rhs.first_mut().unwrap() = g_word;
    lhs.fill(0);

    let (cx, cy) = (cx.unsigned_abs(), cy.unsigned_abs());
    debug_assert_zero!(mul::add_mul_word_in_place(lhs, cx, &t0[..t0_len]));
    debug_assert_zero!(mul::add_mul_word_in_place(lhs, cy, &t1[..t1_len]));
    let sign = Sign::from(!swapped);
    (1, locate_top_word_plus_one(lhs), sign)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::memory::MemoryAllocation;

    #[test]
    fn test_highest_normalized_shift() {
        // the top word 0x89ab has exactly 16 significant bits on any word size
        let x3 = [0x111, 0x222, 0x89ab];
        let (x_hi, y_hi, alignment) = highest_word_normalized(&x3, &x3);
        assert_eq!(alignment, WORD_BITS_USIZE + 16);
        assert_eq!(x_hi, y_hi);
        let (x_hi_d, y_hi_d, alignment_d) = highest_dword_normalized(&x3, &x3);
        assert_eq!(alignment_d, 16);
        assert_eq!(x_hi_d, y_hi_d);
    }

    #[test]
    fn test_lehmer_guess_stop() {
        // The Euclid sequence of (144, 89) has all-1 quotients; the natural
        // (unbounded) guess composes four sub-steps and refuses the fifth at
        // the exact certification boundary (`t == s`).
        assert_eq!(lehmer_guess(144, 89, None, None), (2, 3, 3, 5));

        // any bound at or above the initial simulated remainder stops the
        // guess at the first round's second sub-step (which would bring the
        // remainder to 34, not certifiable above 80 or 89): only the first
        // sub-step is composed
        assert_eq!(lehmer_guess(144, 89, Some(89), None), (1, 1, 0, 1));

        // a bound within reach of the second sub-step stops the guess right
        // after the first sub-step is composed (the second sub-step would
        // bring the remainder to 34, which is not certified above 80)
        assert_eq!(lehmer_guess(144, 89, Some(80), None), (1, 1, 0, 1));

        // a deeper bound allows the first round; in the second round, the
        // second sub-step (t=13 <= 30) is not certified and not composed
        assert_eq!(lehmer_guess(144, 89, Some(30), None), (2, 3, 1, 2));

        // with the bound out of reach, the soundness conditions alone allow
        // that sub-step (its candidate sits exactly on the certification
        // boundary `t + r == xbar - b`) and stop at the next one
        assert_eq!(lehmer_guess(144, 89, Some(0), None), (2, 3, 3, 5));

        // the dword variant agrees on the same small inputs, including the
        // exact margin boundary
        assert_eq!(lehmer_guess_dword(144, 89, None, None), (2, 3, 3, 5));
        assert_eq!(lehmer_guess_dword(144, 89, Some(80), None), (1, 1, 0, 1));
        assert_eq!(lehmer_guess_dword(144, 89, Some(33), None), (1, 1, 0, 1));
        assert_eq!(lehmer_guess_dword(144, 89, Some(32), None), (2, 3, 1, 2));
    }

    /// The fixed-point bounds of the margin are rounded up to a word in units of
    /// `2^shift` (`shift` below zero for bounds under one, above zero for bounds
    /// beyond a word), and the comparison against them is exact for the rounded
    /// bound.
    #[test]
    fn test_fix_rounds_up() {
        use crate::ibig::IBig;
        let w = WORD_BITS_USIZE;
        let half: Word = 1 << (WORD_BITS - 1);
        // (mantissa, exponent, the rounded bound, the exponent of its unit)
        let cases = [
            (half, 1 - w as isize, 1, 0),
            (half + 1, 1 - w as isize, 2, 0),
            (half, 0, half, 0),
            // beyond a word the mantissa is kept exact
            (half, 1, half, 1),
            (half + 1, 3, half + 1, 3),
            (half, -(w as isize), half, -(w as isize)),
            (half + 1, -(w as isize), half + 1, -(w as isize)),
            (Word::MAX, -(w as isize), Word::MAX, -(w as isize)),
            // below the resolution of the scaled word
            (half, -2 * w as isize, 1, -(w as isize)),
        ];
        for &(mant, exp, value, shift) in &cases {
            let bound = Fix::new(mant, exp);
            assert_eq!(bound, Fix { value, shift });
            // the rounded bound is never below the exact one, compared at the
            // resolution of the mantissa
            let up = (shift - exp) as usize;
            assert!(up <= w && (value as u128) << up >= mant as u128);

            for cap in [1, 2, half, Word::MAX] {
                for t in [0, 1, half - 1, half, half + 1, Word::MAX - 1, Word::MAX] {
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
            // as a scaled number the bound is still value * 2^shift (the
            // mantissa is normalized, so it holds the top bits of the value)
            let exact = bound.scaled();
            let e = exact.exp() - shift;
            assert!(e <= 0);
            assert_eq!(IBig::from(value) << (-e) as usize, IBig::from(exact.mant()));
        }
    }

    #[test]
    fn test_lehmer_guess_composes_exact_steps() {
        use crate::{ibig::IBig, ubig::UBig};

        // Regression: with the previous certification conditions the guess
        // composed a 12th quotient of 1 where the sequence has 2, so that the
        // composed matrix landed outside the Euclid sequence (harmless for the
        // gcd itself, but the composed matrix of a half-reduction level must be
        // an exact prefix of the sequence).
        let (x, y) = (
            UBig::from(0xb1a46cb80d85a01288dc5f511b4923a4u128),
            UBig::from(0x6cb2975877b3e8539187d4526394u128),
        );
        let (xw, yw) = (x.as_words().to_vec(), y.as_words().to_vec());
        // the double-word guess needs three words of operand
        for dword in [false, true].into_iter().filter(|&d| !d || xw.len() >= 3) {
            let (a, b, c, d) = if dword {
                let (x_hi, y_hi, _) = highest_dword_normalized(&xw, &yw);
                lehmer_guess_dword(x_hi, y_hi, None, None)
            } else {
                let (x_hi, y_hi, _) = highest_word_normalized(&xw, &yw);
                lehmer_guess(x_hi, y_hi, None, None)
            };
            let (xi, yi): (IBig, IBig) = (x.clone().into(), y.clone().into());
            let (p, q) = (
                IBig::from(a) * &xi - IBig::from(b) * &yi,
                IBig::from(d) * &yi - IBig::from(c) * &xi,
            );
            // the composed pair is adjacent in the Euclid sequence of (x, y), in
            // either order (an odd number of sub-steps outputs the smaller first)
            let (mut r0, mut r1) = (x.clone(), y.clone());
            while !((IBig::from(r0.clone()) == p && IBig::from(r1.clone()) == q)
                || (IBig::from(r0.clone()) == q && IBig::from(r1.clone()) == p))
            {
                let r2 = &r0 % &r1;
                assert!(
                    r2 != UBig::ZERO,
                    "the composed pair {:?} {:?} is not in the Euclid sequence",
                    p,
                    q
                );
                r0 = r1;
                r1 = r2;
            }
        }
    }

    #[test]
    fn test_partial_gcd_in_place_small() {
        use alloc::vec;

        // the sequence of (144, 89) is 144, 89, 55, 34, 21, 13, 8, ...; with
        // bound = 13 the first crossing pair is (21, 13)
        let mut lhs = vec![144];
        let mut rhs = vec![89];
        let bound = vec![13];
        let allocation = &mut MemoryAllocation::new(memory_requirement_up_to(1, 1));
        let (prev_len, curr_len, curr_in_rhs) =
            partial_gcd_in_place(&mut lhs, &mut rhs, &bound, &mut allocation.memory());
        assert_eq!(prev_len, 1);
        assert_eq!(curr_len, 1);
        if curr_in_rhs {
            assert_eq!((lhs[0], rhs[0]), (21, 13));
        } else {
            assert_eq!((rhs[0], lhs[0]), (21, 13));
        }
    }
}
