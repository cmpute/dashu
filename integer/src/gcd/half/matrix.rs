//! The matrices of the half reduction (see [`super`]): their storage, the
//! composition of a Euclid step, of a Lehmer round and of a child level into a
//! matrix, and the application of a matrix to the operands and to the Bézout
//! coefficients.

use core::mem;

use crate::{
    add, arch::word::Word, helper_macros::debug_assert_zero, memory::Memory, mul,
    primitive::locate_top_word_plus_one, Sign,
};

use super::super::{bound::scaled_product, lehmer::Coefficients, sum_into};
use super::{Scratch, PENDING_CAP};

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

/// A 2x2 transformation in the matrix convention of [`super`]: the four
/// non-negative entries, each in a column of `cap` words ([Entry]), and the
/// parity of the composed step count.
pub(super) struct Matrix<'m> {
    a: Entry<'m>,
    b: Entry<'m>,
    c: Entry<'m>,
    d: Entry<'m>,
    /// Whether an odd number of steps are composed: the first output of the
    /// transformation is then the smaller remainder.
    pub(super) odd: bool,
}

impl<'m> Matrix<'m> {
    /// The identity matrix in `words`: four zeroed columns of `words.len() / 4`
    /// words each.
    pub(super) fn new(words: &'m mut [Word]) -> Self {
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

    /// Reset to the identity matrix.
    pub(super) fn reset(&mut self) {
        for e in [&mut self.a, &mut self.b, &mut self.c, &mut self.d] {
            e.words.fill(0);
            e.len = 1;
        }
        self.a.words[0] = 1;
        self.d.words[0] = 1;
        self.odd = false;
    }

    /// The columns trade places: the formulas of the even step are those of the
    /// odd one on the exchanged pair.
    fn exchange_pair(&mut self) {
        mem::swap(&mut self.a, &mut self.d);
        mem::swap(&mut self.b, &mut self.c);
    }

    pub(super) fn is_identity(&self) -> bool {
        !self.odd
            && self.a.as_slice() == [1]
            && self.b.as_slice() == [0]
            && self.c.as_slice() == [0]
            && self.d.as_slice() == [1]
    }

    /// The significant words of the entries, in the order `(a, b, c, d)`.
    pub(super) fn entries(&self) -> (&[Word], &[Word], &[Word], &[Word]) {
        (self.a.as_slice(), self.b.as_slice(), self.c.as_slice(), self.d.as_slice())
    }

    /// Words per column.
    #[inline]
    pub(super) fn cap(&self) -> usize {
        self.a.words.len()
    }

    /// Twice the largest entry of the matrix into `buf`, the bound on its row
    /// sums the rules and the margins work with. Returns the length.
    pub(super) fn row_sum_bound(&self, buf: &mut [Word]) -> usize {
        // the largest entry: a zero entry is stored as the single word `[0]`,
        // which the comparisons of the crate do not accept
        let mut largest = self.a.as_slice();
        for e in [self.b.as_slice(), self.c.as_slice(), self.d.as_slice()] {
            let (ll, lr) = (locate_top_word_plus_one(largest), locate_top_word_plus_one(e));
            if ll
                .cmp(&lr)
                .then_with(|| crate::cmp::cmp_same_len(&largest[..ll], &e[..lr]))
                .is_lt()
            {
                largest = e;
            }
        }
        let len = scaled_product(buf, largest, 2);
        locate_top_word_plus_one(&buf[..len])
    }

    /// `self <- step(q) * self`: one Euclid step with the quotient, which sits
    /// in `scratch.tx` (consumed: the new entry `d` is formed there).
    pub(super) fn compose_quotient(
        &mut self,
        q_len: usize,
        scratch: &mut Scratch<'_>,
        memory: &mut Memory,
    ) {
        let Scratch { tx, ty, tm } = scratch;
        let (q, prod, acc) = (&mut tx[..], &mut ty[..], &mut tm[..]);
        // new c = b + q*d
        let lp = q_len + self.d.len;
        prod[..lp].fill(0);
        mul::multiply(&mut prod[..lp], &q[..q_len], self.d.as_slice(), memory);
        let lc = sum_into(acc, self.b.as_slice(), &prod[..lp]);
        // new d = a + q*c
        let lp = q_len + self.c.len;
        prod[..lp].fill(0);
        mul::multiply(&mut prod[..lp], &q[..q_len], self.c.as_slice(), memory);
        let ld = sum_into(q, self.a.as_slice(), &prod[..lp]);

        // new a = d, new b = c: the old columns of a and b take the new entries
        self.exchange_pair();
        self.c.write(&acc[..lc]);
        self.d.write(&q[..ld]);
        self.odd ^= true;
    }

    /// `self <- R * self` with the word-sized matrix `R = (a, b, c, d)` of a
    /// Lehmer round that composed an even number of sub-steps (`exchanged` is
    /// false) or an odd one (the odd matrix is stored as the even one on the
    /// exchanged pair, as for the level matrix). The entries are computed into
    /// scratch before anything is written: the function returns false, leaving
    /// `self` alone, when an entry would outgrow the columns of `self` — the
    /// pending matrix of a level is then composed into the matrix of the level
    /// first, which leaves room for the round.
    pub(super) fn compose_round(
        &mut self,
        a: Word,
        b: Word,
        c: Word,
        d: Word,
        exchanged: bool,
        scratch: &mut Scratch<'_>,
    ) -> bool {
        debug_assert!(self.cap() <= PENDING_CAP);
        let Scratch { tx, ty, .. } = scratch;
        debug_assert!(tx.len() >= self.cap() + 2 && ty.len() >= self.cap() + 2);
        // the odd round acts on the exchanged pair: swap what it reads
        let (ea, eb, ec, ed): (&[Word], &[Word], &[Word], &[Word]) = if exchanged {
            (self.d.as_slice(), self.c.as_slice(), self.b.as_slice(), self.a.as_slice())
        } else {
            (self.a.as_slice(), self.b.as_slice(), self.c.as_slice(), self.d.as_slice())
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
        let cap = self.cap();
        if lc > cap || la > cap || ld > cap || lb > cap {
            return false;
        }
        self.odd ^= exchanged;
        self.a.write(&ty[..la]);
        self.b.write(&t1[..lb]);
        self.c.write(&tx[..lc]);
        self.d.write(&t0[..ld]);
        true
    }

    /// Compose `self` into the matrix `mx` of the level and reset to the
    /// identity (the pending rounds of a level, see [`super`]).
    pub(super) fn flush_into(
        &mut self,
        mx: &mut Matrix<'_>,
        scratch: &mut Scratch<'_>,
        memory: &mut Memory,
    ) {
        if !self.is_identity() {
            mx.compose(self, scratch, memory);
            self.reset();
        }
    }

    /// `self <- m * self` with a matrix of multi-word entries.
    ///
    /// For an odd `m` the formulas of the even step are those of the odd step on
    /// the matrix of the exchanged pair: the columns trade places first.
    pub(super) fn compose(
        &mut self,
        m: &Matrix<'_>,
        scratch: &mut Scratch<'_>,
        memory: &mut Memory,
    ) {
        if self.is_identity() {
            // the first step of the level: its matrix is the matrix of the child
            self.a.write(m.a.as_slice());
            self.b.write(m.b.as_slice());
            self.c.write(m.c.as_slice());
            self.d.write(m.d.as_slice());
            self.odd = m.odd;
            return;
        }
        if m.odd {
            self.exchange_pair();
        }
        let (ma, mb, mc, md) = m.entries();
        // new c = a*mc + c*md and new a = a*ma + c*mb: c is parked until both are
        // computed, since each reads the old a and c
        let (a, c) = (self.a.as_slice(), self.c.as_slice());
        let (tx, ty, tm) = (&mut scratch.tx[..], &mut scratch.ty[..], &mut scratch.tm[..]);
        let sum = product_sum(tx, ty, a, mc, c, md, memory);
        let lc = locate_top_word_plus_one(sum);
        tm[..lc].copy_from_slice(&sum[..lc]);
        let sum = product_sum(tx, ty, a, ma, c, mb, memory);
        let la = locate_top_word_plus_one(sum);
        self.a.write(&sum[..la]);
        self.c.write(&tm[..lc]);
        // new d = b*mc + d*md, then new b = b*ma + d*mb
        let (b, d) = (self.b.as_slice(), self.d.as_slice());
        let sum = product_sum(tx, ty, b, mc, d, md, memory);
        let ld = locate_top_word_plus_one(sum);
        tm[..ld].copy_from_slice(&sum[..ld]);
        let sum = product_sum(tx, ty, b, ma, d, mb, memory);
        let lb = locate_top_word_plus_one(sum);
        self.d.write(&tm[..ld]);
        self.b.write(&sum[..lb]);
        self.odd ^= m.odd;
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
    /// restores the order. Returns the significant lengths of the slots of `u`
    /// and `v`; the words above them are zero.
    pub(super) fn apply(
        &self,
        x: &mut [Word],
        y: &mut [Word],
        k: usize,
        out: (&[Word], &[Word]),
        scratch: &mut Scratch<'_>,
        memory: &mut Memory,
    ) -> (usize, usize) {
        let (out1, out2) = out;
        // the larger result goes to the slot of `u`, where it fits like the
        // remainder it is: below the initial operand of that slot
        debug_assert!(if self.odd {
            k + out1.len() <= y.len() && k + out2.len() <= x.len()
        } else {
            k + out1.len() <= x.len() && k + out2.len() <= y.len()
        });
        let (ma, mb, mc, md) = self.entries();
        // low1 = a*lo(u) - b*lo(v), parked in tm; low2 = d*lo(v) - c*lo(u) in tx
        let (low1, low2) = {
            let (u, v): (&[Word], &[Word]) = if self.odd {
                (&y[..k], &x[..k])
            } else {
                (&x[..k], &y[..k])
            };
            let Scratch { tx, ty, tm } = scratch;
            let low1 = signed_product_difference(tm, ty, ma, u, mb, v, memory);
            let low2 = signed_product_difference(tx, ty, md, v, mc, u, memory);
            (low1, low2)
        };
        let (dst1, dst2): (&mut [Word], &mut [Word]) = if self.odd {
            (&mut y[..], &mut x[..])
        } else {
            (&mut x[..], &mut y[..])
        };
        let (sign, len) = low1;
        let len1 = assemble(dst1, out1, k, &scratch.tm[..len], sign);
        let (sign, len) = low2;
        let len2 = assemble(dst2, out2, k, &scratch.tx[..len], sign);
        (len1, len2)
    }

    /// Transform the Bézout coefficients of the top level along with the
    /// operands: the coefficient of out1 is `a*t(u) + b*t(v)`, the one of out2
    /// `d*t(v) + c*t(u)`, with `t(u)`, `t(v)` the coefficients of `u`, `v`. The
    /// coefficients follow their operands into the slots of `u` and `v`.
    pub(super) fn apply_coefficients(
        &self,
        co: &mut Coefficients<'_>,
        scratch: &mut Scratch<'_>,
        memory: &mut Memory,
    ) {
        let (tu, tv, lu, lv) = if self.odd {
            (&*co.t1, &*co.t0, co.t1_len, co.t0_len)
        } else {
            (&*co.t0, &*co.t1, co.t0_len, co.t1_len)
        };
        let (ma, mb, mc, md) = self.entries();
        let (tx, ty, tm) = (&mut scratch.tx[..], &mut scratch.ty[..], &mut scratch.tm[..]);
        let sum = product_sum(tx, ty, ma, &tu[..lu], mb, &tv[..lv], memory);
        let l1 = locate_top_word_plus_one(sum);
        tm[..l1].copy_from_slice(&sum[..l1]);
        let sum = product_sum(tx, ty, md, &tv[..lv], mc, &tu[..lu], memory);
        let l2 = locate_top_word_plus_one(sum);
        let (dst1, dst2): (&mut [Word], &mut [Word]) = if self.odd {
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
        (co.t0_len, co.t1_len) = if self.odd { (l2, l1) } else { (l1, l2) };
    }
}

/// `p * u` into the whole of `buf`, zeroed by a zero factor.
fn mul_into(buf: &mut [Word], p: &[Word], u: &[Word], memory: &mut Memory) {
    buf.fill(0);
    let len = p.len() + u.len();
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
    mul_into(&mut buf0[..lp], p, u, memory);
    mul_into(&mut buf1[..lq], q, v, memory);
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

/// `p*u - q*v` into `buf0` with its sign (`Negative` when the difference is
/// negative); returns the sign and the significant length. `buf1` is scratch.
/// Both buffers are overwritten over the longer product.
fn signed_product_difference(
    buf0: &mut [Word],
    buf1: &mut [Word],
    p: &[Word],
    u: &[Word],
    q: &[Word],
    v: &[Word],
    memory: &mut Memory,
) -> (Sign, usize) {
    let len = (p.len() + u.len()).max(q.len() + v.len());
    debug_assert!(buf0.len() >= len && buf1.len() >= len);
    mul_into(&mut buf0[..len], p, u, memory);
    mul_into(&mut buf1[..len], q, v, memory);
    // the difference is taken in place, so a negative one needs no copy back
    let sign = add::sub_in_place_with_sign(&mut buf0[..len], &buf1[..len]);
    (sign, locate_top_word_plus_one(&buf0[..len]))
}

/// Place `out * 2^(k words) + sign * low` into `dst`, which the result fits;
/// returns its significant length. The words above the result are zero.
fn assemble(dst: &mut [Word], out: &[Word], k: usize, low: &[Word], sign: Sign) -> usize {
    dst[..k].fill(0);
    dst[k..k + out.len()].copy_from_slice(out);
    dst[k + out.len()..].fill(0);
    if !low.is_empty() {
        // the carry or the borrow propagates through the words above `low`
        debug_assert_zero!(add::add_signed_in_place(dst, sign, low));
    }
    locate_top_word_plus_one(dst)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::memory::MemoryAllocation;
    use crate::ubig::UBig;
    use alloc::alloc::Layout;
    use alloc::vec;
    use alloc::vec::Vec;

    /// The entries of the matrix as one tuple of slices, for the comparisons.
    fn show(mx: &Matrix<'_>) -> (Vec<Word>, Vec<Word>, Vec<Word>, Vec<Word>) {
        let (a, b, c, d) = mx.entries();
        (a.to_vec(), b.to_vec(), c.to_vec(), d.to_vec())
    }

    /// The scratch of a level of `n` words (no multiplication memory: the
    /// operands stay below the schoolbook threshold).
    fn scratch(n: usize) -> (Vec<Word>, MemoryAllocation) {
        (vec![0; 3 * n], MemoryAllocation::new(Layout::new::<Word>()))
    }

    /// Applying a matrix to a pair cut above its low `k` words, with the top
    /// words already reduced, equals applying it to the whole pair: the low
    /// words take a negative and a positive correction.
    #[test]
    fn test_apply_splits_low_words() {
        // (a, b, c, d) = (3, 1, 1, 3): both images of the pair are positive;
        // the first correction 3*lo(x) - lo(y) is negative, the second positive
        let x = UBig::from(0x1234_5678_9abc_def0_0000_0000_0000_0001u128);
        let y = UBig::from(0x0f1e_2d3c_4b5a_6978_ffff_ffff_ffff_ffffu128);
        let k = 1;
        let shift = crate::primitive::WORD_BITS_USIZE * k;
        let (x_hi, y_hi) = (&x >> shift, &y >> shift);
        // the reduced top words of the first and second outputs
        let (out1, out2) = (&x_hi * 3u8 - &y_hi, &y_hi * 3u8 - &x_hi);
        // ... on the exchanged pair for an odd matrix
        let (out1_odd, out2_odd) = (&y_hi * 3u8 - &x_hi, &x_hi * 3u8 - &y_hi);
        let n = x.as_words().len();
        let mut cols = [0; 8];
        let mut m = Matrix::new(&mut cols);
        m.a.write(&[3]);
        m.b.write(&[1]);
        m.c.write(&[1]);
        m.d.write(&[3]);
        let (mut buf, mut allocation) = scratch(n + 4);
        let (tx, rest) = buf.split_at_mut(n + 4);
        let (ty, tm) = rest.split_at_mut(n + 4);
        let mut s = Scratch { tx, ty, tm };
        for odd in [false, true] {
            m.odd = odd;
            let (mut xw, mut yw) = (x.as_words().to_vec(), y.as_words().to_vec());
            let (top1, top2) = if odd {
                (out1_odd.as_words(), out2_odd.as_words())
            } else {
                (out1.as_words(), out2.as_words())
            };
            let (l1, l2) =
                m.apply(&mut xw, &mut yw, k, (top1, top2), &mut s, &mut allocation.memory());
            // the first output lives in the slot of `u`: the smaller operand when the matrix is odd
            if odd {
                assert_eq!(UBig::from_words(&yw[..l1]), &y * 3u8 - &x, "odd = {odd}");
                assert_eq!(UBig::from_words(&xw[..l2]), &x * 3u8 - &y, "odd = {odd}");
            } else {
                assert_eq!(UBig::from_words(&xw[..l1]), &x * 3u8 - &y, "odd = {odd}");
                assert_eq!(UBig::from_words(&yw[..l2]), &y * 3u8 - &x, "odd = {odd}");
            }
            // the words above the results are zero
            let (above_x, above_y) = if odd {
                (&xw[l2..], &yw[l1..])
            } else {
                (&xw[l1..], &yw[l2..])
            };
            assert!(above_x.iter().chain(above_y).all(|&w| w == 0), "odd = {odd}");
        }
    }

    /// The compositions follow the matrix convention: a round and a child
    /// multiply from the left, an odd one on the exchanged pair.
    #[test]
    fn test_compose() {
        let mut pending_words = [0; 4 * PENDING_CAP];
        let mut pending = Matrix::new(&mut pending_words);
        let mut scratch_words = [0; 3 * 8];
        let (tx, rest) = scratch_words.split_at_mut(8);
        let (ty, tm) = rest.split_at_mut(8);
        let mut s = Scratch { tx, ty, tm };
        // a round of two sub-steps (quotients 1 and 2): (x, y) -> (x - y, 3y - 2x)
        assert!(pending.compose_round(1, 1, 2, 3, false, &mut s));
        assert_eq!(show(&pending), (vec![1], vec![1], vec![2], vec![3]));
        assert!(!pending.odd);
        // then an odd one (quotient 1), (a, b, c, d) = (1, 1, 0, 1): the pair
        // (x - y, 3y - 2x) loses 3y - 2x once more, to (3y - 2x, 3x - 4y)
        assert!(pending.compose_round(1, 1, 0, 1, true, &mut s));
        assert_eq!(show(&pending), (vec![3], vec![2], vec![4], vec![3]));
        assert!(pending.odd);
        // the identity absorbs the first composition of a level
        let (mut buf, mut allocation) = scratch(16);
        let (tx, rest) = buf.split_at_mut(16);
        let (ty, tm) = rest.split_at_mut(16);
        let mut s = Scratch { tx, ty, tm };
        let mut cols = [0; 8];
        let mut mx = Matrix::new(&mut cols);
        mx.compose(&pending, &mut s, &mut allocation.memory());
        assert_eq!(show(&mx), (vec![3], vec![2], vec![4], vec![3]));
        assert!(mx.odd);
        pending.reset();
        assert!(pending.is_identity());
        // (2, 1, 1, 1) composed with the child (1, 1, 1, 2): the new entries
        // are a*ma + c*mb = 3, b*ma + d*mb = 2, a*mc + c*md = 4, b*mc + d*md = 3
        let mut child_words = [0; 8];
        let mut child = Matrix::new(&mut child_words);
        child.a.write(&[1]);
        child.b.write(&[1]);
        child.c.write(&[1]);
        child.d.write(&[2]);
        let mut cols = [0; 8];
        let mut mx = Matrix::new(&mut cols);
        mx.a.write(&[2]);
        mx.b.write(&[1]);
        mx.c.write(&[1]);
        mx.d.write(&[1]);
        mx.compose(&child, &mut s, &mut allocation.memory());
        assert_eq!(show(&mx), (vec![3], vec![2], vec![4], vec![3]));
        assert!(!mx.odd);
        // an odd child acts on the exchanged pair: (2y - 3x, 5x - 3y)
        let mut cols = [0; 8];
        let mut mx = Matrix::new(&mut cols);
        mx.a.write(&[2]);
        mx.b.write(&[1]);
        mx.c.write(&[1]);
        mx.d.write(&[1]);
        child.odd = true;
        mx.compose(&child, &mut s, &mut allocation.memory());
        assert_eq!(show(&mx), (vec![2], vec![3], vec![3], vec![5]));
        assert!(mx.odd);
        // twice the largest entry bounds the row sums
        let mut buf = [0; 4];
        assert_eq!(mx.row_sum_bound(&mut buf), 1);
        assert_eq!(buf[0], 10);
        // a quotient composes as a step: (x, y) -> (y, x - 7y) is the odd matrix (1, 0, 7, 1)
        let mut cols = [0; 8];
        let mut mx = Matrix::new(&mut cols);
        let mut words = [0; 3 * 16];
        let (tx, rest) = words.split_at_mut(16);
        let (ty, tm) = rest.split_at_mut(16);
        tx[0] = 7;
        let mut s = Scratch { tx, ty, tm };
        mx.compose_quotient(1, &mut s, &mut allocation.memory());
        assert_eq!(show(&mx), (vec![1], vec![0], vec![7], vec![1]));
        assert!(mx.odd);
    }
}
