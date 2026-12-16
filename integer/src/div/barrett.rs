//! Division of a dividend below a divisor's square by that divisor, through
//! a truncated reciprocal.
//!
//! One reciprocal of the divisor turns the division into a short chain of
//! multiplications: each quotient block is estimated as the top of the
//! partial remainder times the reciprocal, the estimate's product with the
//! divisor is subtracted from the partial remainder, and a few conditional
//! subtractions recover what the estimate left out. The dividend has one
//! fixed shape — below the divisor's square, hence a quotient below the
//! divisor — so one reciprocal serves every division by that divisor: the
//! radix formatter divides by each of its powers of the radix many times
//! over.
//!
//! The reciprocal is sized by the quotient, not the divisor: a quotient as
//! long as the divisor runs in two blocks of half its length, each one
//! product of two half-length operands (the estimate) and one product of a
//! half-length block by the divisor. Where the multiplication backend has a
//! wrapped product
//! ([`mul::ss::mul_wrapped`]), the second product runs modulo
//! `2^(W·wrap) − 1` for a width `wrap` just past the divisor — the state it
//! leaves is a few multiples of the divisor at most, well inside the ring —
//! at about the width of the divisor alone.
//!
//! The reciprocal costs one regular division of half the divisor's length,
//! repaid across the divisions through the divisor: the regular division
//! recurses for every quotient block — a division by the top of the divisor,
//! itself recursive, down to the schoolbook — and does all of that afresh
//! for each dividend, where a division through the engine is a fixed chain
//! of multiplications, at a quarter to a third of the regular cost at the
//! large lengths. Which divisors are worth a reciprocal is the caller's
//! decision — for the formatter, [`super::threshold::barrett_split`].

use crate::{
    add,
    arch::word::Word,
    buffer::Buffer,
    cmp,
    helper_macros::debug_assert_zero,
    math::FastDivideNormalized2,
    memory::{self, Memory, MemoryAllocation},
    mul,
    primitive::highest_dword,
    repr::Repr,
    shift, Sign,
};
use alloc::{alloc::Layout, boxed::Box, vec};

/// Smallest divisor length in words the engine is defined for: the
/// reciprocal's window is then at least two words, the shortest a division
/// takes. The formatter's own floor is far above it.
pub(crate) const MIN_WORDS: usize = 8;

/// A divisor together with its reciprocal, for repeated division of
/// dividends of one fixed length (see [`PreparedDivisor::new`]) or of any
/// length (see [`PreparedDivisor::new_for_any_length`]).
#[derive(Clone, Debug)]
pub(crate) struct PreparedDivisor {
    /// Words the dividend is shifted up before dividing (the divisor is
    /// normalized so its top bit is set).
    shift: u32,
    /// The normalized divisor, `d_len` words.
    ds: Box<[Word]>,
    /// The dividend length the engine accepts.
    ns_len: usize,
    /// The quotient length the engine writes at the prepared dividend
    /// length (`ns_len - d_len`); the word beyond it takes a possible carry.
    q_len: usize,
    /// The truncated reciprocal of the divisor: `is_len` fraction words of
    /// `β^d_len / d - 1`, the leading one implied (see [`reciprocal`]).
    is: Box<[Word]>,
    /// The ring width of the block products where they run wrapped; `None`
    /// keeps every product whole.
    wrap: Option<usize>,
    /// Words of the block product buffer: the widest of the estimate, a
    /// block's whole product, and the two rings of a wrapped one.
    product_words: usize,
    /// Scratch of one division at the prepared dividend length: the working
    /// copy of the dividend, the quotient and remainder registers, the block
    /// product buffer, then the scratch of the multiplications.
    layout: Layout,
}

impl PreparedDivisor {
    /// Prepare `power` for dividing dividends of at most `ns_len` words
    /// (`> power.len()`): the quotient then has `ns_len - power.len()` words
    /// and is produced in blocks of about half its length, at most the
    /// divisor's (see [`choose_inv_len`]).
    pub(crate) fn new(power: &[Word], ns_len: usize) -> Self {
        Self::new_wrapped(power, ns_len, block_product_wrap(power.len()))
    }

    /// Prepare `power` for dividing dividends of any length: the reciprocal
    /// takes its longest permitted window, one word short of the divisor
    /// ([`choose_inv_len`]), so a quotient of any length runs in blocks of
    /// that width.
    pub(crate) fn new_for_any_length(power: &[Word]) -> Self {
        Self::new_wrapped(power, usize::MAX, block_product_wrap(power.len()))
    }

    /// [`PreparedDivisor::new`] with the block products running in a ring of
    /// `wrap` words where that is narrower than they are (`None`: every
    /// product whole).
    fn new_wrapped(power: &[Word], ns_len: usize, wrap: Option<usize>) -> Self {
        let d_len = power.len();
        debug_assert!(d_len >= MIN_WORDS && ns_len > d_len);
        let q_len = ns_len - d_len;

        let mut ds = Buffer::from(power);
        let shift = ds.last().unwrap().leading_zeros();
        debug_assert_zero!(shift::shl_in_place(&mut ds, shift));

        let is = reciprocal(&ds, choose_inv_len(q_len, d_len));

        // The block products: the estimate, `2 * i_len` words; a block's
        // product with the divisor, `d_len + i_len` words; a wrapped one,
        // two rings of `wrap` words (see [`division_layout`]). An open-ended
        // preparation stores no layout of its own — every call sizes its
        // scratch by its own length ([`Self::memory_requirement_for`]).
        let i_len = is.len();
        let layout = if ns_len == usize::MAX {
            memory::zero_layout()
        } else {
            division_layout(ns_len, d_len, i_len, wrap)
        };

        PreparedDivisor {
            shift,
            ds: ds.into_boxed_slice(),
            ns_len,
            q_len,
            is,
            wrap,
            product_words: block_product_words(i_len, d_len, wrap),
            layout,
        }
    }

    /// Scratch of one division through this divisor at the prepared dividend
    /// length ([`div_rem_power`]).
    pub(crate) fn memory_requirement(&self) -> Layout {
        self.layout
    }

    /// Scratch of one division through this divisor of a dividend of
    /// `ns_len` words ([`div_rem_shifted_in_place`]), at most the prepared
    /// length.
    pub(crate) fn memory_requirement_for(&self, ns_len: usize) -> Layout {
        debug_assert!(ns_len > self.ds.len() && ns_len <= self.ns_len);
        division_layout(ns_len, self.ds.len(), self.is.len(), self.wrap)
    }
}

/// Words of the block product buffer: the widest of the estimate, `2 * i_len`
/// words; a block's whole product with the divisor, `d_len + i_len` words; and
/// the two rings of a wrapped one.
fn block_product_words(i_len: usize, d_len: usize, wrap: Option<usize>) -> usize {
    (2 * i_len).max(d_len + i_len).max(2 * wrap.unwrap_or(0))
}

/// Scratch of one division of a dividend of `ns_len` words by a normalized
/// divisor of `d_len` words with a reciprocal of `i_len` words, the block
/// products running wrapped at `wrap` words where given. The multiplications
/// run one at a time on the scratch behind the fixed buffers, so that is the
/// widest of their budgets — the short last block's priced on its own, a
/// multiplication's budget being exact for its shape.
fn division_layout(ns_len: usize, d_len: usize, i_len: usize, wrap: Option<usize>) -> Layout {
    let q_len = ns_len - d_len;
    let top = q_len % i_len;
    let product_words = block_product_words(i_len, d_len, wrap);
    // Each block first estimates the quotient and then multiplies it by
    // the divisor. A shorter estimate can select a wider transform.
    let block_layout = |len| {
        let estimate = mul::memory_requirement_exact(2 * len, len);
        let product = match wrap {
            Some(w) if w < d_len + len => mul::ss::wrapped_memory_requirement(w),
            _ => mul::memory_requirement_exact(d_len + len, len),
        };
        memory::max_layout(estimate, product)
    };
    let mut mul_layout = block_layout(q_len.min(i_len));
    if q_len > i_len && top != 0 {
        mul_layout = memory::max_layout(mul_layout, block_layout(top));
    }
    memory::add_layout(
        memory::array_layout::<Word>(ns_len + (q_len + 1) + d_len + product_words),
        mul_layout,
    )
}

/// The ring width of the block products on this target, or `None` for
/// whole products: with the FMA-NTT the tier is that engine's, and the
/// block products run whole through its pipelines; elsewhere they run as
/// the SS cyclic product, which is what makes them cheap there. On 16-bit
/// words neither engine exists and the products stay whole.
fn block_product_wrap(d_len: usize) -> Option<usize> {
    #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
    return (!mul::FMA_NTT_TIER).then(|| mul::ss::wrapped_width(d_len + 1));
    #[cfg(any(force_bits = "16", target_pointer_width = "16"))]
    {
        let _ = d_len;
        None
    }
}

/// Number of fraction words of the reciprocal for a quotient of `q_len`
/// words by a divisor of `d_len` words — the quotient block length: as many
/// words as split the quotient into equal blocks (two, for a quotient about
/// as long as the divisor; one, for a quotient below a third of it), at
/// most one word shorter than the divisor (the register keeps a word below
/// the estimate's window, and the reciprocal's window stays inside it).
fn choose_inv_len(q_len: usize, d_len: usize) -> usize {
    let blocks = if q_len > d_len {
        (q_len - 1) / d_len + 1
    } else if 3 * q_len > d_len {
        2
    } else {
        1
    };
    ((q_len - 1) / blocks + 1).min(d_len - 1)
}

/// The truncated reciprocal of the normalized `d_len`-word divisor `ds`,
/// with `is_len` fraction words: the top `is_len + 1` words of
/// `β^(2·(is_len + 1)) / top`, where `top` is the divisor's top
/// `is_len + 1` words rounded up by one. Read with a leading one —
/// `1 + is / β^is_len` — it approximates `β^d_len / ds` from below: the
/// window is rounded up, and the quotient is truncated twice (its last
/// division, and its lowest word).
fn reciprocal(ds: &[Word], is_len: usize) -> Box<[Word]> {
    let d_len = ds.len();
    let big = is_len + 1;

    // top = the divisor's top `big` words, plus one
    let mut top = Buffer::from(&ds[d_len - big..]);
    if add::add_one_in_place(&mut top) {
        // The window is all ones: its reciprocal has no fraction part.
        return vec![0 as Word; is_len].into_boxed_slice();
    }

    // buf = β^(2·big) − 1 − top·β^big, whose quotient by `top` is
    // ⌊β^(2·big) / top⌋ − β^big exactly: the reciprocal and its leading
    // one, in the top `big` words.
    let mut buf = Buffer::allocate_exact(2 * big);
    buf.push_zeros(2 * big);
    for i in 0..big {
        buf[i] = Word::MAX;
        buf[big + i] = !top[i];
    }
    let fast = FastDivideNormalized2::new(highest_dword(&top));
    let mut allocation = MemoryAllocation::new(super::memory_requirement_exact(2 * big, big));
    debug_assert_zero!(super::div_rem_in_place(&mut buf, &top, fast, &mut allocation.memory()));
    debug_assert_zero!(add::sub_one_in_place(&mut buf[big..]));
    Box::from(&buf[big + 1..2 * big])
}

/// Split `xs` by the prepared divisor, returning the quotient and the
/// remainder. `xs` must be at most the prepared dividend length.
pub(crate) fn div_rem_power(
    xs: &[Word],
    prepared: &PreparedDivisor,
    memory: &mut Memory,
) -> (Repr, Repr) {
    debug_assert!(xs.len() <= prepared.ns_len);
    if xs.len() < prepared.ds.len() {
        // Shorter than the divisor: the quotient is zero, the dividend its
        // own remainder.
        return (Repr::zero(), Repr::from_buffer(Buffer::from(xs)));
    }
    let (qs, mut rest) = memory.allocate_slice_fill::<Word>(prepared.q_len + 1, 0);
    let (rs, mut rest) = rest.allocate_slice_fill::<Word>(prepared.ds.len(), 0);
    div_rem_preinverted(qs, rs, xs, prepared, true, &mut rest);
    (
        Repr::from_buffer(Buffer::from(&qs[..])),
        Repr::from_buffer(Buffer::from(&rs[..])),
    )
}

/// Divide the shifted `lhs` in place by the prepared divisor, like
/// [`super::div_rem_in_place`]: afterwards `lhs = [lhs % d, lhs / d]` for
/// the normalized divisor. `lhs` must be longer than the divisor, at most
/// the prepared dividend length and pre-shifted up by the divisor's
/// normalization shift (a value above the divisor's length may carry out of
/// the shift; take the carry word through [`super::div_rem_highest_word`]
/// first). Returns the carry in the quotient (at most one, the divisor being
/// normalized).
pub(crate) fn div_rem_shifted_in_place(
    lhs: &mut [Word],
    prepared: &PreparedDivisor,
    memory: &mut Memory,
) -> bool {
    let d_len = prepared.ds.len();
    debug_assert!(lhs.len() > d_len && lhs.len() <= prepared.ns_len);
    let q_len = lhs.len() - d_len;
    let (qs, mut rest) = memory.allocate_slice_fill::<Word>(q_len + 1, 0);
    let (rs, mut rest) = rest.allocate_slice_fill::<Word>(d_len, 0);
    div_rem_preinverted_blocks(qs, rs, lhs, prepared, true, &mut rest);
    lhs[..d_len].copy_from_slice(rs);
    lhs[d_len..].copy_from_slice(&qs[..q_len]);
    qs[q_len] != 0
}

/// Divide `ns` by the prepared divisor, writing the quotient to `qs` and the
/// remainder to `rs`.
///
/// `ns` must be at most the prepared dividend length, `qs` the quotient
/// length plus one word (the extra top word receives a possible quotient
/// carry) and `rs` the divisor length. With `wrapped`, a block's product
/// runs in the divisor's ring wherever that is narrower than the product
/// (see [`PreparedDivisor::new`]). The result is exact: `ns == q * power + r`
/// with `r < power`.
fn div_rem_preinverted(
    qs: &mut [Word],
    rs: &mut [Word],
    ns: &[Word],
    prepared: &PreparedDivisor,
    wrapped: bool,
    memory: &mut Memory,
) {
    // The dividend, shifted up and zero-padded to the prepared length, is
    // the working buffer: the padding absorbs the normalization shift of
    // chunks shorter than it (they are bounded by the divisor's square, not
    // by their own length).
    let (work, mut rest) = memory.allocate_slice_fill::<Word>(prepared.ns_len, 0);
    work[..ns.len()].copy_from_slice(ns);
    debug_assert_zero!(shift::shl_in_place(work, prepared.shift));
    div_rem_preinverted_blocks(qs, rs, work, prepared, wrapped, &mut rest);
}

/// The block engine on the shifted dividend `work` (`ns.len()` words): the
/// quotient goes to `qs`, the shifted-back remainder to `rs`.
fn div_rem_preinverted_blocks(
    qs: &mut [Word],
    rs: &mut [Word],
    work: &mut [Word],
    prepared: &PreparedDivisor,
    wrapped: bool,
    memory: &mut Memory,
) {
    let d = &prepared.ds[..];
    let d_len = d.len();
    let q_len = work.len() - d_len;
    debug_assert_eq!(qs.len(), q_len + 1);
    debug_assert_eq!(rs.len(), d_len);
    debug_assert!(work.len() <= prepared.ns_len);
    debug_assert_eq!(d.last().unwrap().leading_zeros(), 0);
    let (prod, mut mul_memory) = memory.allocate_slice_fill::<Word>(prepared.product_words, 0);

    // The register starts as the dividend's top d_len words, reduced below
    // the divisor: the divisor fits in once at most, and the quotient's top
    // word takes that.
    qs[q_len] = if cmp::cmp_same_len(&work[q_len..], d).is_ge() {
        debug_assert_zero!(add::sub_same_len_in_place(&mut work[q_len..], d));
        1
    } else {
        0
    };

    // One quotient block per reciprocal word, most significant first: each
    // is estimated from the top of the register. A block's window is the
    // next chunk below the register, and the remainder it leaves is the low
    // d_len words of the window — right above the chunk of the next block.
    let i_len = prepared.is.len();
    let mut pos = q_len;
    while pos > 0 {
        let chunk_len = pos.min(i_len);
        pos -= chunk_len;
        let window = &mut work[pos..pos + chunk_len + d_len];
        let qs_block = &mut qs[pos..pos + chunk_len];
        // The last block may be the short one (the quotient length need not
        // be a multiple of the block length): only the high words of the
        // reciprocal take part there, which keeps the estimate low.
        let is = &prepared.is[i_len - chunk_len..];
        let register = &window[chunk_len..];
        let rs_hi = &register[d_len - chunk_len..];

        // The estimate. The reciprocal stands for `β^d_len / d` with its
        // integer part implied and `chunk_len` fraction words, and rounding
        // only ever lowers it (the window is rounded up, the quotient
        // truncated), so with `register = rs_hi·β^n + rs_lo`
        //
        //   q̂ = rs_hi + ⌊rs_hi·is / β^chunk_len⌋ ≤ rs_hi·β^d_len / d ≤ window / d
        //
        // never over-shoots the block quotient. It errs low by a few units:
        // the register's low words and the chunk add less than
        // `β^d_len / d ≤ 2` (the divisor is normalized), the truncation of
        // the reciprocal and of the product about three more — under six in
        // all, so the state below is less than seven divisors and fits
        // `d_len + 1` words.
        let est = &mut prod[..2 * chunk_len];
        est.fill(0);
        let overflow = mul::add_signed_mul(est, Sign::Positive, rs_hi, is, &mut mul_memory);
        debug_assert_eq!(overflow, 0);
        qs_block.copy_from_slice(&est[chunk_len..]);
        let carry = add::add_same_len_in_place(qs_block, rs_hi);
        debug_assert!(!carry, "the estimate stays below a block");

        // The window is `register·β^chunk_len + chunk`. It loses the
        // block's product `q·d`, and what is left is the new remainder under
        // `spare` more multiples of the divisor: the units the estimate
        // errs low by.
        let mut spare = match prepared.wrap.filter(|&w| wrapped && w < d_len + chunk_len) {
            Some(w) => {
                let scratch = &mut prod[..2 * w];
                let spare = wrapped_state(window, d, qs_block, w, scratch, &mut mul_memory);
                window[..d_len].copy_from_slice(&prod[..d_len]);
                spare
            }
            None => {
                // The whole product leaves the window directly; the new
                // register is its low d_len words.
                let product = &mut prod[..d_len + chunk_len];
                product.fill(0);
                let overflow =
                    mul::add_signed_mul(product, Sign::Positive, d, qs_block, &mut mul_memory);
                debug_assert_eq!(overflow, 0);
                let borrow = add::sub_in_place(window, &product[..]);
                debug_assert!(!borrow, "the estimate never over-shoots the quotient");
                debug_assert!(
                    window[d_len + 1..].iter().all(|&x| x == 0),
                    "the state stays below β^(d_len + 1)"
                );
                window[d_len]
            }
        };
        let register = &mut window[..d_len];

        // Fold the missing divisor multiples back in. A borrow out of the
        // register crossed the β^d_len digit, consuming one unit of
        // `spare`; with none left the register may still hold one divisor.
        while spare > 0 || (spare == 0 && cmp::cmp_same_len(register, d).is_ge()) {
            let carry = add::add_word_in_place(qs_block, 1);
            debug_assert!(!carry, "the corrected block quotient still fits its block");
            if add::sub_same_len_in_place(register, d) {
                spare -= 1;
            }
        }
    }

    rs.copy_from_slice(&work[..d_len]);
    debug_assert_zero!(shift::shr_in_place(rs, prepared.shift));
}

/// The block update through a wrapped product: the new remainder register
/// (left in the low `d_len` words of `scratch`) and the count of divisor
/// multiples above it.
///
/// The window is `[register | chunk]` (`register·β^chunk_len + chunk`, the
/// chunk `q.len()` words), and the state after the block is
/// `V = window − q·d`, a few multiples of the divisor at most and so inside
/// the ring `Z/(2^(W·wrap) − 1)` (`wrap > d_len`). The ring identifies
/// `β^wrap` with one: the window enters as its low `wrap` words plus the
/// words from `wrap` up, the product as its residue `q·d mod M`, and
/// `V = (window mod M − q·d mod M) mod M` comes out exactly.
///
/// `scratch` holds the two rings, `2 * wrap` words.
fn wrapped_state(
    window: &[Word],
    d: &[Word],
    q: &[Word],
    wrap: usize,
    scratch: &mut [Word],
    mul_memory: &mut Memory,
) -> Word {
    let d_len = d.len();
    debug_assert!(wrap > d_len && window.len() == d_len + q.len() && window.len() <= 2 * wrap);
    let (ring, residue) = scratch.split_at_mut(wrap);

    mul::ss::mul_wrapped(residue, d, q, mul_memory);

    // ring = window mod M: the low `wrap` words, plus the words from `wrap`
    // up added at the bottom (`above`: the sum carried out of the ring).
    let high = window.len() - wrap;
    ring.copy_from_slice(&window[..wrap]);
    let mut above = add::add_same_len_in_place(&mut ring[..high], &window[wrap..]);
    if above {
        above = add::add_one_in_place(&mut ring[high..]);
    }
    // ring −= residue (`below`: the difference borrowed out of the ring).
    // Each boundary event is worth one in the ring — a carry out of it one,
    // a borrow out of it minus one — and a difference equal to the modulus
    // is zero.
    let below = add::sub_same_len_in_place(ring, residue);
    match (above, below) {
        (true, false) => {
            if add::add_one_in_place(ring) {
                ring[0] = 1;
            }
        }
        (false, true) => {
            debug_assert_zero!(add::sub_one_in_place(ring));
        }
        _ => {}
    }
    if ring.iter().all(|&w| w == Word::MAX) {
        ring.fill(0);
    }
    debug_assert!(ring[d_len + 1..].iter().all(|&w| w == 0));
    ring[d_len]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{test_utils::pattern_words, ubig::UBig};
    use alloc::{format, vec, vec::Vec};

    /// Divisors of exactly `n` words, each with room to normalize: a fixed
    /// carry-rich pattern, the largest divisor (all ones, whose reciprocal
    /// has no fraction part), a power of two and its two neighbors.
    fn divisor_cases(n: usize) -> Vec<Vec<Word>> {
        let mut pow2 = vec![0 as Word; n];
        pow2[n - 1] = 1 << (Word::BITS - 2);
        let mut below = pow2.clone();
        below[n - 2] = Word::MAX;
        below[..n - 2].fill(Word::MAX);
        let mut above = pow2.clone();
        above[n - 1] += 1;
        vec![
            pattern_words(n, 0x0123_4567_89ab_cdef),
            vec![Word::MAX; n],
            pow2,
            below,
            above,
        ]
    }

    /// Dividends of at most `m` words: all ones (the maximal carries), a
    /// fixed pattern, and multiples of `d` with remainder `d - 1` and `0`.
    fn dividend_cases(m: usize, d: &[Word]) -> Vec<Vec<Word>> {
        let d_ubig = UBig::from_words(d);
        let mut cases = vec![vec![Word::MAX; m], pattern_words(m, 0xfedc_ba98_7654_3211)];
        for rem in [1u8, 0u8] {
            let quotient = UBig::from_words(&pattern_words(m - d.len(), 0x1111_2222_3333_4445));
            let x = &quotient * &d_ubig + (&d_ubig - rem);
            let mut words = x.as_words().to_vec();
            debug_assert!(words.len() <= m);
            words.resize(m, 0);
            cases.push(words);
        }
        cases
    }

    /// The width of the narrowest ring that holds the state of a block at
    /// this divisor length — where the target runs the block products
    /// wrapped.
    fn ring(n: usize) -> Option<usize> {
        block_product_wrap(n)
    }

    /// Divide `x` by the divisor through the engine, on whole block products
    /// and then on wrapped ones, and check both against plain division.
    fn check_division(d: &[Word], ns_len: usize, x: &[Word]) {
        assert!(x.len() <= ns_len);
        let (x_ubig, d_ubig) = (UBig::from_words(x), UBig::from_words(d));
        let expected = (&x_ubig / &d_ubig, &x_ubig % &d_ubig);
        if x.len() < d.len() {
            // below the divisor the engine takes `div_rem_power`'s shortcut:
            // a zero quotient, the dividend its own remainder
            let case = format!("ns_len={ns_len} x={x_ubig:?} d={d_ubig:?}");
            assert_eq!(expected.0, UBig::ZERO, "quotient, {case}");
            assert_eq!(expected.1, x_ubig, "remainder, {case}");
            return;
        }
        for ring in [None, ring(d.len())] {
            // shift the dividend up into a buffer with one word of headroom,
            // so an arbitrary value's normalization shift cannot carry out
            let mut shifted = vec![0 as Word; x.len() + 1];
            shifted[..x.len()].copy_from_slice(x);
            let shl_carry = shift::shl_in_place(&mut shifted, prepared_shift(d));
            debug_assert_eq!(shl_carry, 0);
            let ns = ns_len.max(shifted.len());
            let prepared = PreparedDivisor::new_wrapped(d, ns, ring);
            let mut allocation =
                MemoryAllocation::new(prepared.memory_requirement_for(shifted.len()));
            let quo_carry =
                div_rem_shifted_in_place(&mut shifted, &prepared, &mut allocation.memory());

            let mut q = shifted[d.len()..].to_vec();
            if quo_carry {
                q.push(1);
            }
            let case =
                format!("ns_len={ns_len} wrapped={:?} x={x_ubig:?} d={d_ubig:?}", ring.is_some());
            assert_eq!(UBig::from_words(&q), expected.0, "quotient, {case}");
            assert_eq!(UBig::from_words(&shifted[..d.len()]), expected.1, "remainder, {case}");
        }
    }

    /// The normalization shift a prepared divisor of `d` would take.
    fn prepared_shift(d: &[Word]) -> u32 {
        d.last().unwrap().leading_zeros()
    }

    /// The reciprocal splits match plain division: the formatter's shape (a
    /// dividend below the divisor's square, two blocks) and the other block
    /// layouts — one block, two short ones, three — on whole products.
    #[test]
    fn test_split_matches_division() {
        for n in [MIN_WORDS, MIN_WORDS + 1, 13, 40] {
            for d in divisor_cases(n) {
                for ns_len in [n + 1, n + n / 3, 2 * n, 3 * n] {
                    // a full-length dividend may not fit once shifted up
                    let m = ns_len - 1;
                    for x in dividend_cases(m, &d) {
                        check_division(&d, ns_len, &x);
                    }
                }
            }
        }
    }

    /// The same, at a length where the block products run wrapped: the
    /// narrowest ring is 128 words, so only a product wider than that is
    /// narrower in the ring. (A build whose multiplication backend has no
    /// wrapped product — the FMA-NTT engine's targets — runs it on whole
    /// products alone.)
    #[test]
    fn test_split_wrapped_products() {
        let n = 100;
        let ring = ring(n);
        if let Some(ring) = ring {
            assert!(
                ring < n + n / 2,
                "a block's whole product is n + n/2 words; the ring is {ring}"
            );
        }
        for d in divisor_cases(n) {
            for x in dividend_cases(2 * n - 1, &d) {
                check_division(&d, 2 * n, &x);
            }
        }
    }

    /// The leading word of a split: a dividend whose top words still hold
    /// the divisor gets the quotient's carry word, and one below the
    /// divisor's length leaves a quotient of leading zeros.
    #[test]
    fn test_split_quotient_carry() {
        let n = MIN_WORDS;
        for d in divisor_cases(n) {
            // x = d² − 1: the top d_len words are d − 1 after one reduction,
            // and the quotient is d − 1 — below the carry word
            let d_ubig = UBig::from_words(&d);
            let x = &d_ubig * &d_ubig - 1u8;
            let mut words = x.as_words().to_vec();
            words.resize(2 * n, 0);
            assert!(words.len() == 2 * n);
            check_division(&d, 2 * n, &words);

            // x = d·β^n: the quotient is exactly β^n, the carry word alone
            let x = &d_ubig << (Word::BITS as usize * n);
            let mut words = x.as_words().to_vec();
            assert!(words.len() <= 2 * n + 1);
            words.resize(2 * n + 1, 0);
            check_division(&d, 2 * n + 1, &words);

            // x < d: an all-zero quotient
            let mut small = d[..n - 1].to_vec();
            small[0] ^= 1;
            check_division(&d, 2 * n, &small);
        }
    }

    /// The block layout: half the quotient for a quotient about as long as
    /// the divisor, one block below a third of it, and at most the divisor's
    /// length above it.
    #[test]
    fn test_choose_inv_len() {
        assert_eq!(choose_inv_len(1, 8), 1);
        assert_eq!(choose_inv_len(2, 8), 2); // below a third: one block
        assert_eq!(choose_inv_len(3, 8), 2);
        assert_eq!(choose_inv_len(8, 8), 4);
        assert_eq!(choose_inv_len(9, 8), 5);
        assert_eq!(choose_inv_len(16, 8), 7); // capped one below the divisor
        assert_eq!(choose_inv_len(17, 8), 6); // three blocks of six
        assert_eq!(choose_inv_len(24, 8), 7);
        assert_eq!(choose_inv_len(25, 8), 7); // four blocks of seven
    }

    /// A divisor prepared for any length serves dividends at every ratio to
    /// the divisor, through [`PreparedDivisor::new_for_any_length`]'s
    /// longest reciprocal: the dividends span the two-block shape and long
    /// quotients of whole and ragged block counts, with and without the
    /// normalization shift carrying.
    #[test]
    fn test_any_length_matches_division() {
        for d in divisor_cases(MIN_WORDS + 4) {
            let prepared = PreparedDivisor::new_for_any_length(&d);
            let d_ubig = UBig::from_words(&d);
            for n_mult in [1usize, 2, 3, 5, 8, 13] {
                let ns_len = (MIN_WORDS + 4) * n_mult;
                for x in dividend_cases(ns_len, &d) {
                    let x_ubig = UBig::from_words(&x);
                    let expected = (&x_ubig / &d_ubig, &x_ubig % &d_ubig);
                    let mut shifted = vec![0 as Word; x.len() + 1];
                    shifted[..x.len()].copy_from_slice(&x);
                    let shl_carry = shift::shl_in_place(&mut shifted, prepared.shift);
                    debug_assert_eq!(shl_carry, 0);
                    let mut allocation =
                        MemoryAllocation::new(prepared.memory_requirement_for(shifted.len()));
                    let quo_carry =
                        div_rem_shifted_in_place(&mut shifted, &prepared, &mut allocation.memory());
                    let mut q = shifted[d.len()..].to_vec();
                    if quo_carry {
                        q.push(1);
                    }
                    let case = format!("n_mult={n_mult} x={x_ubig:?} d={d_ubig:?}");
                    assert_eq!(UBig::from_words(&q), expected.0, "quotient, {case}");
                    assert_eq!(
                        UBig::from_words(&shifted[..d.len()]),
                        expected.1,
                        "remainder, {case}"
                    );
                }
            }
        }
    }
}
