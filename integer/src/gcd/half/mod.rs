//! Recursive half reduction of a Euclid pair.
//!
//! A Lehmer round shrinks the operands by about one word, so walking a long Euclid
//! sequence with the parent module costs quadratic time. This module advances the
//! sequence in bulk: for a pair `(x, y)` with `x > y > 0` it builds a 2x2 unimodular
//! matrix that maps the pair to a later adjacent pair of the same sequence, the
//! smaller element having roughly half the size, and applies the matrix through the
//! multiplication kernels. The drivers of the parent module take such a step whenever
//! the larger operand has at least the *entry* size and the smaller one is not
//! confined to its low half, and fall back to the Lehmer rounds below the *leaf*
//! cutoff ([`Thresholds`]).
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
//! step never needs signed arithmetic on the matrix. The matrices live in
//! [`matrix`].
//!
//! # Structure of a level
//!
//! A level ([reduce]) owns a pair and a target for its smaller element, and loops:
//! below twice the leaf cutoff in words it runs the Lehmer rounds of the parent
//! module, composing their word-sized matrices into its own; above, a child level
//! reduces the top half of the pair and the level applies the child's matrix to its
//! full pair, composing it into its matrix for its own parent. The application
//! reuses the child's result for the top words, so only the discarded low words go
//! through the products (see [`Matrix::apply`]). A pair whose smaller element lives
//! in the low half takes one exact division step instead.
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
//! one sub-step earlier than necessary. The numbers, the rule and the margin of the
//! rounds live in [`super::bound`].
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

use core::mem;

use crate::{
    add,
    arch::word::Word,
    memory::{self, Memory},
    mul,
    primitive::{locate_top_word_plus_one, WORD_BITS_USIZE},
    shift,
};

use super::bound::{level_margin, scale_up, Rule, Scaled};
use super::lehmer::{
    accumulate_quotient, cmp_zero_ok, euclid_div, highest_dword_normalized,
    highest_word_normalized, lehmer_guess, lehmer_guess_dword, lehmer_step, Coefficients,
    MIN_DWORD_GUESS_LEN,
};
use super::sum_into;

mod matrix;

#[cfg(feature = "tuning")]
pub(crate) mod tuning;

use matrix::Matrix;

/// Default leaf cutoff of the recursion (in words): below twice this many words a
/// level runs the Lehmer rounds of the parent module instead of recursing.
const THRESHOLD_HALF_GCD_DEFAULT: usize = 64;

/// Default entry size of the recursion (in words of the larger operand): the
/// drivers dispatch to the recursion from here. The crossover with the Lehmer
/// rounds depends on the machine (the rounds are plain word arithmetic, the
/// recursion the multiplication kernels): on a Ryzen 5 7535U the random and
/// Fibonacci shapes gain 1.4 to 2 times at 512k bits and 1.6 to 3 times at
/// one million bits (unbalanced operands, which take a division step before
/// the recursion, 1.4 times at one million bits), while an Apple Silicon
/// machine still measured the recursion behind the rounds at 256k bits. The
/// default therefore sits at 512k bits, one doubling above that size.
const THRESHOLD_HALF_GCD_ENTRY_DEFAULT: usize = 8_192;

/// The smallest usable leaf cutoff: the truncated pair needs two words to take a
/// Euclid step with a multi-word divisor.
pub const MIN_THRESHOLD_HALF_GCD: usize = 2;

/// The two thresholds of the recursion.
#[derive(Clone, Copy)]
pub(super) struct Thresholds {
    /// Below twice this many words, a level runs the Lehmer rounds of the parent
    /// module instead of recursing.
    pub(super) leaf: usize,
    /// The drivers dispatch to the recursion from this many words of the larger
    /// operand (at least twice the leaf cutoff, so that the recursion can run).
    pub(super) entry: usize,
}

impl Thresholds {
    /// The recursion off: the Lehmer rounds alone.
    #[cfg(feature = "tuning")]
    pub(super) const DISABLED: Thresholds = Thresholds {
        leaf: usize::MAX,
        entry: usize::MAX,
    };

    /// Thresholds from a leaf cutoff and an entry size, the entry at least twice
    /// the leaf cutoff.
    pub(super) fn new(leaf: usize, entry: usize) -> Thresholds {
        let leaf = leaf.max(MIN_THRESHOLD_HALF_GCD);
        Thresholds {
            leaf,
            entry: entry.max(leaf.saturating_mul(2)),
        }
    }
}

/// The thresholds in use: the `DASHU_THRESHOLD_HALF_GCD` and
/// `DASHU_THRESHOLD_HALF_GCD_ENTRY` overrides when the `tuning` feature is
/// active, the defaults otherwise.
pub(super) fn thresholds() -> Thresholds {
    Thresholds::new(
        override_or("DASHU_THRESHOLD_HALF_GCD", THRESHOLD_HALF_GCD_DEFAULT),
        override_or("DASHU_THRESHOLD_HALF_GCD_ENTRY", THRESHOLD_HALF_GCD_ENTRY_DEFAULT),
    )
}

/// The value of a threshold variable, or `default`.
fn override_or(
    #[cfg_attr(not(feature = "tuning"), allow(unused_variables))] name: &str,
    default: usize,
) -> usize {
    #[cfg(feature = "tuning")]
    if let Ok(value) = std::env::var(name) {
        if let Ok(value) = value.parse::<usize>() {
            return value;
        }
    }
    default
}

/// The multiplier a top level hands to its children: the children must keep their
/// remainder above `TOP_MARGIN` row sums for the top level's pair to be valid.
const TOP_MARGIN: Word = 2;

/// Words per entry of the pending matrix of a level's Lehmer rounds (see the module
/// documentation). The entries grow by about half a word per round, so a pending
/// matrix collects some eight rounds before it is composed into the matrix of the
/// level.
const PENDING_CAP: usize = 4;

/// The three scratch buffers of a level, each the size of a product of a matrix
/// entry by an operand plus two words. The quotient of a division step is formed
/// in `tx`; the third one parks a result while another is computed.
pub(super) struct Scratch<'a> {
    pub(super) tx: &'a mut [Word],
    pub(super) ty: &'a mut [Word],
    pub(super) tm: &'a mut [Word],
}

/// Whether an exact division step survived the certified stop rule.
enum Step {
    Kept,
    RolledBack,
}

/// The outcome of a Lehmer round for the level.
enum Round {
    /// The guess composed sub-steps, whose matrix `(a, b, c, d)` the level composes
    /// into its own; `lens` are the significant lengths of the operands in their
    /// restored order (the larger one first).
    Composed {
        a: Word,
        b: Word,
        c: Word,
        d: Word,
        exchanged: bool,
        /// The significant lengths of the operands in their restored order.
        lens: (usize, usize),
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

/// One exact Euclid step `(x, y) <- (y, x mod y)` for the level. The remainder is
/// left trimmed in the low words of `x`; the quotient is copied into `qout` as the
/// `x.len() - y.len()` low words of the division followed by its top word, which
/// needs room for one more word. Returns the lengths of the remainder and of the
/// quotient, and the top word of the quotient.
fn euclid_step(
    x: &mut [Word],
    y: &mut [Word],
    qout: &mut [Word],
    memory: &mut Memory,
) -> (usize, usize, Word) {
    debug_assert!(y.len() >= 2);
    let (r_len, q_top) = euclid_div(x, y, memory);
    let q_lo = &x[y.len()..];
    debug_assert!(qout.len() > q_lo.len());
    qout[..q_lo.len()].copy_from_slice(q_lo);
    qout[q_lo.len()] = q_top;
    (r_len, locate_top_word_plus_one(&qout[..q_lo.len() + 1]), q_top)
}

/// Whether the division step just taken keeps the level above its rule, checked on
/// the bound `R_new <= 2 * q * R_old` for the row sums after the step. The quotient
/// sits in `scratch.tx[..q_len]`; the tail of that buffer takes the gap and the
/// floor sum.
fn step_keeps_rule(
    mx: &Matrix<'_>,
    rule: &Rule<'_>,
    q_len: usize,
    r: &[Word],
    y: &[Word],
    scratch: &mut Scratch<'_>,
    memory: &mut Memory,
) -> bool {
    if rule.mult.is_zero() {
        return true;
    }
    let Scratch { tx, ty, tm } = scratch;
    let (qbuf, prod, acc) = (&mut tx[..], &mut ty[..], &mut tm[..]);
    let rl = mx.row_sum_bound(acc);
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
    let len = sum_into(&mut qbuf[q_len..], &acc[..bl], rule.floor);
    cmp_zero_ok(r, &qbuf[q_len..q_len + len]).is_gt()
}

/// Whether the level's pair crossed its rule. `pending` is the bound of the
/// matrix of the Lehmer rounds not yet composed into `mx` ([`Scaled::ONE`] when
/// there are none): the bound of the composed matrix is at most the product of
/// the two bounds, so the bound of `mx` is scaled by it before the rule is
/// checked against it.
fn rule_fired(
    mx: &Matrix<'_>,
    pending: Scaled,
    x: &[Word],
    y: &[Word],
    rule: &Rule<'_>,
    scratch: &mut Scratch<'_>,
) -> bool {
    if rule.mult.is_zero() {
        return false;
    }
    let Scratch { tx, ty, tm } = scratch;
    let mut rl = mx.row_sum_bound(tm);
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
    let len = sum_into(ty, &tx[..bl], rule.floor);
    if cmp_zero_ok(y, &ty[..len]).is_le() {
        return true;
    }
    // x - y <= (mult + 1) * R, i.e. x <= y + mult * R + R
    let len = sum_into(ty, &tx[..bl], &tm[..rl]);
    let len = sum_into(tx, &ty[..len], y);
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
            let rl = mx.row_sum_bound(tm);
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

/// One exact Euclid step `(x, y) <- (y, x mod y)` for the level.
///
/// At inner levels the step is undone when its outcome crosses the stop rule: such a
/// step cannot be certified for the parent. The quotient is formed in `scratch.tx`.
/// Returns the status and the length of the remainder left in the low words of `x`.
fn division_step(
    x: &mut [Word],
    y: &mut [Word],
    matrix: Option<&mut Matrix<'_>>,
    coeff: Option<&mut Coefficients<'_>>,
    rule: &Rule<'_>,
    scratch: &mut Scratch<'_>,
    memory: &mut Memory,
) -> (Step, usize) {
    let (x_len, q_lo_len) = (x.len(), x.len() - y.len());
    let (r_len, q_len, q_top) = euclid_step(x, y, scratch.tx, memory);

    if let Some(mx) = matrix {
        if !step_keeps_rule(mx, rule, q_len, &x[..r_len], y, scratch, memory) {
            // undo the step: x = q * y + r
            let lp = q_len + y.len();
            let Scratch { tx, ty, .. } = scratch;
            ty[..lp].fill(0);
            mul::multiply(&mut ty[..lp], &tx[..q_len], y, memory);
            let carry = add::add_in_place(&mut ty[..lp], &x[..r_len]);
            debug_assert!(!carry);
            debug_assert!(locate_top_word_plus_one(&ty[..lp]) <= x_len);
            x.copy_from_slice(&ty[..x_len]);
            return (Step::RolledBack, r_len);
        }
        mx.compose_quotient(q_len, scratch, memory);
    }
    if let Some(co) = coeff {
        // t0 += q * t1, then the coefficients exchange roles with the operands
        co.t0_len = accumulate_quotient(
            co.t0,
            co.t0_len,
            &scratch.tx[..q_lo_len],
            q_top,
            co.t1,
            co.t1_len,
            memory,
        );
        co.swap();
    }
    (Step::Kept, r_len)
}

/// One Lehmer round for the level.
///
/// `bounds` carries, for an inner level, the two bounds the certified margin of
/// its rounds needs: the row sums of the matrix of the level as composed so far,
/// and the factor of its pending matrix (see `level_margin`). The top level has
/// none and keeps the tight margin of the parent module instead.
fn lehmer_round(
    x: &mut [Word],
    y: &mut [Word],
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
    let (lx, ly) = (locate_top_word_plus_one(x), locate_top_word_plus_one(y));
    let exchanged = cmp_zero_ok(&x[..lx], &y[..ly]).is_le();

    if let Some(co) = coeff {
        // (t0, t1) = (a*t0 + b*t1, c*t0 + d*t1), the coefficients following the
        // exchange of their operands
        let lens =
            super::lehmer::lehmer_ext_round(co.t0, co.t1, (co.t0_len, co.t1_len), a, b, c, d);
        (co.t0_len, co.t1_len) = if exchanged { (lens.1, lens.0) } else { lens };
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
        lens: if exchanged { (ly, lx) } else { (lx, ly) },
    }
}

/// Check the rule of an inner level after a step, when the unit tests run: the
/// composed matrix must keep the pair above the rule, with the pending rounds
/// accounted for.
#[cfg(test)]
fn probe_step(
    kind: &str,
    matrix: Option<&Matrix<'_>>,
    pending: &Matrix<'_>,
    x: &[Word],
    y: &[Word],
    rule: &Rule<'_>,
    scratch: &mut Scratch<'_>,
) {
    if !y.is_empty() && cmp_zero_ok(x, y).is_lt() {
        panic!("PROBE {kind} out of order: x {x:?} y {y:?}");
    }

    let Some(mx) = matrix else { return };
    use crate::ibig::IBig;
    // the factor of the pending matrix in the bound of the row sums: one for the
    // identity (whose row sums are one, not the two the bound would report)
    let pending_bound = if pending.is_identity() {
        Scaled::ONE
    } else {
        let rl = pending.row_sum_bound(scratch.tm);
        Scaled::ratio_up(&scratch.tm[..rl], 0)
    };
    if !rule_fired(mx, pending_bound, x, y, rule, scratch) {
        return;
    }
    let rl = mx.row_sum_bound(scratch.tm);
    let (xb, yb, rb, fb) = (
        crate::ubig::UBig::from_words(x),
        crate::ubig::UBig::from_words(y),
        crate::ubig::UBig::from_words(&scratch.tm[..rl]),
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
    let shift = (-rule.mult.exp.min(0) - pending_bound.exp.min(0)) as usize;
    let prod = scaled(rule.mult.mant, rule.mult.exp)
        * scaled(pending_bound.mant, pending_bound.exp)
        * IBig::from(rb.clone());
    let m = (&prod >> shift).clone();
    let m1 = (&prod + scaled(rule.mult.mant, rule.mult.exp) * IBig::from(rb.clone())) >> shift;
    let c1 = IBig::from(yb.clone()) - IBig::from(fb.clone()) - &m;
    let c2 = IBig::from(&xb - &yb) - &m1;
    panic!(
        "PROBE {kind} rule violated: lens {} {} (bits {} {}) ; mult {}:{} pb {}:{} R bits {} ; m bits {} ; c1 {:?} c2 {:?}",
        x.len(),
        y.len(),
        xb.bit_len(),
        yb.bit_len(),
        rule.mult.mant,
        rule.mult.exp,
        pending_bound.mant,
        pending_bound.exp,
        rb.bit_len(),
        m.bit_len(),
        c1,
        c2
    );
}

/// Reduce the Euclid pair `(x, y)` (`x > y > 0`, trimmed) in place until the smaller
/// element has at most `target` words, the sequence ends, or the stop rule fires.
///
/// `matrix` receives the composed matrix (every level but the top one), `coeff` the
/// Bézout coefficients transformed along (top level of the extended gcd only).
/// Returns the significant lengths of the operands and whether they exchanged
/// their roles. The words above the significant lengths are left as they are:
/// only [step] clears them for the caller.
#[allow(clippy::too_many_arguments)] // the pair, its target and rule, the two optional outputs, the leaf cutoff and the memory
fn reduce(
    x: &mut [Word],
    y: &mut [Word],
    target: usize,
    rule: Rule<'_>,
    mut matrix: Option<&mut Matrix<'_>>,
    mut coeff: Option<&mut Coefficients<'_>>,
    leaf: usize,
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
    // the scratch of the level: three buffers of the size of a product of an
    // entry by an operand plus two words (the third one also accumulates the
    // bound 2 * q * R of the row sums after a division step and parks the new
    // larger operand while a child's matrix is applied)
    let (buf, mut memory) = memory.allocate_slice_fill::<Word>(3 * (size + cap + 1), 0);
    let (tx, buf) = buf.split_at_mut(size + cap + 1);
    let (ty, buf) = buf.split_at_mut(size + cap + 1);
    let (tm, _) = buf.split_at_mut(size + cap + 1);
    let mut scratch = Scratch { tx, ty, tm };

    'level: loop {
        // a truncated pair may be equal: the gap condition of the rule then fires
        debug_assert!(y.is_empty() || cmp_zero_ok(x, y).is_ge());
        if y.is_empty() || y.len() <= target {
            break;
        }
        match matrix.as_deref() {
            Some(mx) => {
                if check_rule && rule_fired(mx, Scaled::ONE, x, y, &rule, &mut scratch) {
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

        // A level below twice the leaf cutoff runs the Lehmer rounds of the parent
        // module, whose certified margin keeps the rule.
        'advance: {
            if x.len() / 2 < leaf {
                // The bounds the certified margin of the rounds is computed from
                let bounds = match matrix.as_deref() {
                    Some(mx) => {
                        let row = match row_bound {
                            Some(row) => row,
                            None => {
                                // the bound of the matrix of the level, as a scaled number
                                let rl = mx.row_sum_bound(scratch.tm);
                                let row = Scaled::ratio_up(&scratch.tm[..rl], 0);
                                row_bound = Some(row);
                                row
                            }
                        };
                        // the factor of the pending matrix in that bound: one for the identity
                        let pending = if pending.is_identity() {
                            Scaled::ONE
                        } else {
                            let rl = pending.row_sum_bound(scratch.tm);
                            Scaled::ratio_up(&scratch.tm[..rl], 0)
                        };
                        Some((row, pending))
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
                        lens: (lx, ly),
                    } => {
                        if let Some(mx) = matrix.as_deref_mut() {
                            if !pending.compose_round(a, b, c, d, exchanged, &mut scratch) {
                                // the pending matrix is full: compose it into the
                                // matrix of the level, then the round fits again
                                pending.flush_into(mx, &mut scratch, &mut memory);
                                // the bound of the matrix of the level, as a scaled number
                                let rl = mx.row_sum_bound(scratch.tm);
                                row_bound = Some(Scaled::ratio_up(&scratch.tm[..rl], 0));
                                pending.compose_round(a, b, c, d, exchanged, &mut scratch);
                            }
                        }
                        if exchanged {
                            mem::swap(&mut x, &mut y);
                            swapped = !swapped;
                        }
                        // the round reported the lengths of the operands in their
                        // restored order
                        x = &mut x[..lx];
                        y = &mut y[..ly];
                        #[cfg(test)]
                        probe_step(
                            "lehmer",
                            matrix.as_deref(),
                            &pending,
                            x,
                            y,
                            &rule,
                            &mut scratch,
                        );
                        continue 'level;
                    }
                }
            }

            let n = x.len();
            let k = (n + 1) / 2;
            let s = n - k;
            // A child works on the top `s` words down to half of them; it can only
            // make progress when the truncated smaller operand is longer than that.
            let recursive = y.len() > k + (s + 1) / 2;
            let reduced = if recursive {
                // Reduce the truncated pair (the top `s` words) by a child level,
                // whose matrix is applied to the full operands below.
                let (cols, mut rest) = memory.allocate_slice_fill::<Word>(3 * s + 1, 0);
                let (operands, floor_buf) = cols.split_at_mut(2 * s);
                let (cx, cy) = operands.split_at_mut(s);
                cx.copy_from_slice(&x[k..]);
                let cy_len = y.len() - k;
                cy[..cy_len].copy_from_slice(&y[k..]);
                let child = child_rule(matrix.as_deref(), &rule, k, floor_buf, scratch.tm);
                // the bound the child's rule is derived from is that of this matrix
                // alone: the rounds of the level all follow its child calls
                debug_assert!(pending.is_identity());

                let (mcols, mut rest) = rest.allocate_slice_fill::<Word>(4 * cap_for(s), 0);
                let mut m = Matrix::new(mcols);
                let (len1, len2, exchanged) = reduce(
                    cx,
                    &mut cy[..cy_len],
                    (s + 1) / 2,
                    child,
                    Some(&mut m),
                    None,
                    leaf,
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
                    let (len1, len2) = m.apply(x, y, k, (out1, out2), &mut scratch, &mut rest);
                    if let Some(co) = coeff.as_deref_mut() {
                        m.apply_coefficients(co, &mut scratch, &mut rest);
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
                    // the lengths are those of the slots of the restored pair
                    x = &mut x[..len1];
                    y = &mut y[..len2];
                    if let Some(mx) = matrix.as_deref_mut() {
                        mx.compose(&m, &mut scratch, &mut rest);
                        row_bound = None;
                    }
                    #[cfg(test)]
                    probe_step("child", matrix.as_deref(), &pending, x, y, &rule, &mut scratch);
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
            pending.flush_into(mx, &mut scratch, &mut memory);
            row_bound = None;
        }
        let (step, r_len) = division_step(
            x,
            y,
            matrix.as_deref_mut(),
            coeff.as_deref_mut(),
            &rule,
            &mut scratch,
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
        probe_step("division", matrix.as_deref(), &pending, x, y, &rule, &mut scratch);
    }
    // the rounds of a level that ended with Lehmer rounds compose into its matrix
    if let Some(mx) = matrix {
        pending.flush_into(mx, &mut scratch, &mut memory);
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
    thresholds: Thresholds,
    memory: &mut Memory,
) -> Option<bool> {
    let n = x.len();
    // the entry size reached, and the smaller operand not confined to its low half
    if thresholds.entry > n || y.len() <= (n + 1) / 2 {
        return None;
    }
    let rule = Rule {
        floor: bound.unwrap_or(&[]),
        mult: Scaled::ZERO,
    };
    let (lx, ly, swapped) = reduce(x, y, (n + 1) / 2, rule, None, coeff, thresholds.leaf, memory);
    // the slices shrank inside the reduction: clear what is left above the results
    let (xs, ys) = if swapped { (y, x) } else { (x, y) };
    xs[lx..].fill(0);
    ys[ly..].fill(0);
    Some(swapped)
}

/// Temporary memory for the half reduction of operands of at most `n` words.
pub(super) fn memory_requirement(n: usize, thresholds: Thresholds) -> Layout {
    level_requirement(n, thresholds.leaf)
}

/// Temporary memory for one level: operands of at most `n` words reduced to
/// `target` words, and the levels below it.
fn level_requirement(n: usize, leaf: usize) -> Layout {
    let cap = cap_for(n);
    // a child always works on the top floor(n / 2) words, down to half of them
    let s = n / 2;
    // the scratch of the level, the operands and the floor of a child, and its matrix
    let own = 3 * (n + cap + 1) + 3 * s + 1 + 4 * cap_for(s);
    // a child running Lehmer rounds only still allocates the scratch of its level
    let child = if s / 2 >= leaf {
        level_requirement(s, leaf)
    } else {
        memory::array_layout::<Word>(3 * (s + cap_for(s) + 1))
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
    use crate::ibig::IBig;
    use crate::memory::MemoryAllocation;
    use crate::ubig::UBig;
    use alloc::vec;
    use alloc::vec::Vec;

    /// A tiny leaf cutoff, so that the recursion runs on operands of a few words.
    const TINY: usize = MIN_THRESHOLD_HALF_GCD;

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

    fn to_ubig(words: &[Word]) -> UBig {
        UBig::from_words(&words[..locate_top_word_plus_one(words)])
    }

    /// Run a level on `(x, y)` and check the pair and the matrix against the
    /// Euclid sequence: the pair must be adjacent in the sequence (the reference
    /// walk stops there), and the matrix must map the initial pair to it.
    fn check_level(x: &[Word], y: &[Word], target: usize, rule: Rule<'_>, leaf: usize) {
        let (x0, y0) = (to_ubig(x), to_ubig(y));
        let cap = cap_for(x.len());
        let layout = memory::add_layout(
            memory::array_layout::<Word>(4 * cap),
            level_requirement(x.len(), leaf),
        );
        let allocation = &mut MemoryAllocation::new(layout);
        let mut mem = allocation.memory();
        let (mcols, mut memory) = mem.allocate_slice_fill::<Word>(4 * cap, 0);
        let mut m = Matrix::new(mcols);
        let (mut cx, mut cy) = (x.to_vec(), y.to_vec());
        let (lx, ly, swapped) =
            reduce(&mut cx, &mut cy, target, rule, Some(&mut m), None, leaf, &mut memory);
        // after an exchange the larger operand lives in the second buffer
        let (x1, y1) = if swapped {
            (to_ubig(&cy[..lx]), to_ubig(&cx[..ly]))
        } else {
            (to_ubig(&cx[..lx]), to_ubig(&cy[..ly]))
        };
        // the pair is adjacent in the sequence: the walk from the initial pair
        // reaches it, pair by pair, without listing the sequence
        let (mut prev, mut curr) = (x0.clone(), y0.clone());
        while curr > y1 {
            let next = &prev % &curr;
            prev = curr;
            curr = next;
        }
        assert_eq!(
            (&prev, &curr),
            (&x1, &y1),
            "the pair is not in the Euclid sequence (target {target}, mult {}:{}, floor {:?})",
            rule.mult.mant,
            rule.mult.exp,
            rule.floor
        );
        // the matrix maps the initial pair to it (an odd count of steps
        // exchanges the operands)
        let big = |v: &[Word]| IBig::from(to_ubig(v));
        let (a, b, c, d) = m.entries();
        let (a, b, c, d) = (big(a), big(b), big(c), big(d));
        let (x0, y0) = (IBig::from(x0), IBig::from(y0));
        let (x0, y0) = if m.odd { (y0, x0) } else { (x0, y0) };
        assert_eq!((&a * &x0 - &b * &y0, &d * &y0 - &c * &x0), (IBig::from(x1), IBig::from(y1)));
    }

    /// Levels against the Euclid sequence on fixed small pairs: a balanced pair,
    /// an exact multiple (one huge quotient), a Fibonacci pair of 300 unit
    /// quotients (the slowest descent), and the quotient pattern of the undone
    /// division step regression of `gcd.rs` (many small quotients fill the pending
    /// matrix several times, the huge ones fail the guess into exact steps). The
    /// recursion runs at the minimum leaf cutoff or not at all, down to one word
    /// or half the size, under a multiplier of four row sums or none.
    #[test]
    fn test_reduce_matches_euclid() {
        let quotients: Vec<UBig> = (0..150u64)
            .map(|i| UBig::from(1 + i * 7919 % 300))
            .chain([
                UBig::from(1u8) << 128,
                UBig::from(1u8) << (WORD_BITS_USIZE * 112),
            ])
            .chain((0..60u64).map(|i| UBig::from(1 + i * 3 % 5)))
            .collect();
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
            let n = x.len();
            // (leaf cutoff, target, multiplier)
            for (leaf, target, mult) in [
                (TINY, 1, Scaled::ZERO),
                (TINY, n / 2, margin),
                (TINY, n - 1, margin),
                (n, n / 2, margin),
            ] {
                check_level(&x, &y, target, Rule { floor: &[], mult }, leaf);
            }
        }
    }

    /// `2^k` as a [`Scaled`] multiplier.
    fn pow2(k: isize) -> Scaled {
        Scaled {
            mant: super::super::bound::HALF,
            exp: 1 - crate::primitive::WORD_BITS as isize + k,
        }
    }

    /// Levels whose Lehmer rounds guess on double words (operands of at least
    /// `MIN_DWORD_GUESS_LEN` words), on fixed cases spanning the regimes of the
    /// certified margin: multipliers of a few units and beyond a word, tight
    /// against the size of the operands; floors at zero, one unit, and a few
    /// words below the operands (where the floor's share of the simulated
    /// double word does not fit a word); the recursion off, and on with the
    /// leaf cutoff at a quarter of the operands (the rounds of the inner
    /// levels run under rules derived by their parents). The probe of
    /// [reduce] checks the rule after every step.
    #[test]
    fn test_reduce_dword_margins() {
        // quotients of at most 256: a descent of 2900 steps through every regime
        let bits = (MIN_DWORD_GUESS_LEN + 20) * WORD_BITS_USIZE;
        let mut quotients = Vec::new();
        let mut total = 3;
        let mut i = 0u64;
        while total < bits {
            let q = UBig::from(1 + (i.wrapping_mul(7919) % 255));
            total += q.bit_len();
            i += 1;
            quotients.push(q);
        }
        let (a, b) = from_quotients(&quotients);
        let (x, y) = (a.as_words().to_vec(), b.as_words().to_vec());
        let n = x.len();
        assert!(n >= MIN_DWORD_GUESS_LEN);
        // the floors: one unit below the second remainder `a - b` (the first
        // quotient is 1), which the sequence reaches after one step, and three
        // words below the smaller operand, above every later remainder
        let second = &a - &b;
        let at_second = (&second - UBig::ONE).as_words().to_vec();
        let above_all = (&b - (UBig::ONE << (WORD_BITS_USIZE * 3)))
            .as_words()
            .to_vec();
        // the multiplier of a few units, of a size beyond a word, and one
        // comparable to the operands (the rule fires within a few steps)
        let tight = Scaled::ratio_up(&x, 40).mul_up(Scaled::from_word(2));
        for (leaf, mult, floor, target) in [
            // Lehmer rounds only: a multiplier of a few units or beyond a word
            // lets the level halve the operands
            (n, Scaled::ZERO, &[][..], 1),
            (n, pow2(2), &[][..], 1),
            (n, pow2(80), &[][..], 1),
            (n, tight, &[][..], 1),
            // the floor a unit below the next remainder: two exact steps, the
            // round between them refused by the floor of the margin
            (n, pow2(2), &at_second, 1),
            // the floor above the next remainder: the first step is undone
            (n, pow2(80), &above_all, 1),
            // the recursion: the rounds of the inner levels under derived rules
            (n / 4, pow2(2), &[][..], 1),
            (n / 4, pow2(80), &above_all, 1),
            (n / 4, tight, &[][..], n / 2),
        ] {
            check_level(&x, &y, target, Rule { floor, mult }, leaf);
        }
    }

    /// The drivers take a half reduction step only when the larger operand has
    /// reached the entry size and the smaller one is not confined to the low
    /// half; otherwise the drivers run their own rounds.
    #[test]
    fn test_step_dispatch() {
        // operands of exactly `words` words
        let pattern = |words: usize, tag: Word| -> Vec<Word> {
            let mut v = vec![tag; words];
            *v.last_mut().unwrap() |= 1 << (WORD_BITS_USIZE - 1);
            v
        };
        let thresholds = Thresholds::new(8, 20);
        let (x, y) = (pattern(24, 0x1234), pattern(20, 0x9abc));
        let allocation = &mut MemoryAllocation::new(memory_requirement(x.len(), thresholds));
        let (mut cx, mut cy) = (x, y);
        assert!(step(&mut cx, &mut cy, None, None, thresholds, &mut allocation.memory()).is_some());
        // below the entry size, though the leaf cutoff would let the pair recurse
        let (mut sx, mut sy) = (pattern(2 * 8 + 3, 7), pattern(2 * 8, 9));
        assert!(step(&mut sx, &mut sy, None, None, thresholds, &mut allocation.memory()).is_none());
        // the smaller operand in the low half
        let (mut ux, mut uy) = (pattern(20, 5), pattern(8, 11));
        assert!(step(&mut ux, &mut uy, None, None, thresholds, &mut allocation.memory()).is_none());
        // the entry size is never below twice the leaf cutoff
        assert_eq!(Thresholds::new(8, 1).entry, 16);
        assert_eq!(Thresholds::new(8, usize::MAX).entry, usize::MAX);
    }
}
