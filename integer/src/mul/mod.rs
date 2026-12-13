//! Multiplication.

use crate::{
    arch::word::{DoubleWord, SignedWord, Word},
    helper_macros::debug_assert_zero,
    math,
    memory::{self, Memory},
    primitive::{double_word, split_dword},
    Sign,
};
use alloc::alloc::Layout;
use core::mem;
use static_assertions::const_assert;

/// If smaller operand length <= this, simple multiplication will be used.
const THRESHOLD_SIMPLE_DEFAULT: usize = 24;
const_assert!(THRESHOLD_SIMPLE_DEFAULT <= simple::MAX_SMALLER_LEN);
const_assert!(THRESHOLD_SIMPLE_DEFAULT + 1 >= karatsuba::MIN_LEN);

/// If smaller operand length <= this, Karatsuba multiplication will be used.
/// Tuned so that Toom-3 kicks in earlier (~96 words vs the old 192),
/// closing the gap with malachite/rug at ~10000-bit sizes.
const THRESHOLD_KARATSUBA_DEFAULT: usize = 96;
const_assert!(THRESHOLD_KARATSUBA_DEFAULT + 1 >= toom_3::MIN_LEN);

/// Smaller operand length at or above which moderately unbalanced products
/// (1.5:1 up to 2.5:1) use the Toom-4x2 kernel.
const THRESHOLD_TOOM42_MIN_DEFAULT: usize = 96;
const_assert!(THRESHOLD_TOOM42_MIN_DEFAULT >= toom_4_2::MIN_LEN);

/// If smaller operand length <= this, Toom-3 multiplication will be used.
const THRESHOLD_TOOM4_MUL_DEFAULT: usize = 1000;
const_assert!(THRESHOLD_TOOM4_MUL_DEFAULT + 1 >= toom_4::MIN_LEN);
const_assert!(THRESHOLD_TOOM4_MUL_DEFAULT > THRESHOLD_KARATSUBA_DEFAULT);

/// If smaller operand length > this, the Schönhage–Strassen integer FFT
/// handles the product: balanced shapes in one transform, heavily unbalanced
/// ones in chunks against the short operand's prepared spectrum.
///
/// The modular multi-prime transform this threshold used to gate is gone; the
/// SS FFT took over its whole band (it measures faster than the ladder from
/// the crossover up, and it replaced the chunked unbalanced path as well).
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
const THRESHOLD_SS_NTT_DEFAULT: usize = 2_500;
/// The FFT backend is compiled out on 16-bit word targets — use `usize::MAX`
/// so no gate ever engages it.
#[cfg(any(force_bits = "16", target_pointer_width = "16"))]
const THRESHOLD_SS_NTT_DEFAULT: usize = usize::MAX;
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
const_assert!(THRESHOLD_SS_NTT_DEFAULT > THRESHOLD_TOOM4_MUL_DEFAULT);

/// From this ratio of the operand lengths up, the long operand is multiplied
/// in chunks of twice the short one's length, each against the short
/// operand's prepared transform spectrum, instead of in one transform.
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
pub(crate) const CHUNKING_RATIO: usize = 3;

/// Environment-variable overrides for multiplication thresholds.
///
/// When the `tuning` feature is active the user may set `DASHU_THRESHOLD_SIMPLE_MUL`,
/// `DASHU_THRESHOLD_KARATSUBA_MUL`, `DASHU_THRESHOLD_TOOM42_MIN`,
/// `DASHU_THRESHOLD_TOOM4_MUL` or `DASHU_THRESHOLD_SS_NTT` to override the
/// compile-time defaults.
///
/// A tuning value only selects between algorithms, it must never make a product
/// fail. Each value is therefore clamped to the range in which the kernel it
/// gates accepts every operand it is handed: a kernel is never entered below its
/// `MIN_LEN` (nor the schoolbook kernel above its `MAX_SMALLER_LEN`), and the
/// transform threshold is not below the Toom-4 one, as the scratch budgets rely on
/// the transform taking the longest operands only.
pub(crate) mod threshold {
    #[inline]
    pub fn simple() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_SIMPLE_MUL") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.clamp(super::karatsuba::MIN_LEN - 1, super::simple::MAX_SMALLER_LEN);
                }
            }
        }
        super::THRESHOLD_SIMPLE_DEFAULT
    }
    #[inline]
    pub fn karatsuba() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_KARATSUBA_MUL") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(super::toom_3::MIN_LEN - 1);
                }
            }
        }
        super::THRESHOLD_KARATSUBA_DEFAULT
    }
    #[inline]
    pub fn toom42_min() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_TOOM42_MIN") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(super::toom_4_2::MIN_LEN);
                }
            }
        }
        super::THRESHOLD_TOOM42_MIN_DEFAULT
    }
    #[inline]
    pub fn toom4() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_TOOM4_MUL") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(super::toom_4::MIN_LEN - 1);
                }
            }
        }
        super::THRESHOLD_TOOM4_MUL_DEFAULT
    }
    /// Smaller operand length at or above which products go to the
    /// Schönhage–Strassen FFT instead of the Toom-4 ladder: balanced shapes
    /// in one transform, heavily unbalanced ones chunked against the short
    /// operand's prepared spectrum. Tunable via `DASHU_THRESHOLD_SS_NTT`; the
    /// value only selects between kernels, and the SS backend accepts every
    /// operand it is handed, so no clamping is needed beyond a floor for
    /// degenerate sizes.
    ///
    /// The backend is compiled out on 16-bit word targets, where the threshold
    /// reads `usize::MAX` so no gate ever engages it.
    #[inline]
    pub fn ss() -> usize {
        #[cfg(all(
            feature = "tuning",
            not(any(force_bits = "16", target_pointer_width = "16"))
        ))]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_SS_NTT") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(16);
                }
            }
        }
        super::THRESHOLD_SS_NTT_DEFAULT
    }
    /// Forced transform parameters for the SS FFT, as `(log2 K, j)` with the
    /// residue width a multiple `j` of the transform length (in words per 64
    /// bits): `DASHU_SS_FORCE=9,17` pins a 512-point transform over 136-word
    /// residues regardless of what the planner would pick. Tuning aid only.
    #[cfg(all(
        feature = "tuning",
        not(any(force_bits = "16", target_pointer_width = "16"))
    ))]
    #[inline]
    pub fn ss_force() -> Option<(usize, usize)> {
        let s = std::env::var("DASHU_SS_FORCE").ok()?;
        let (k_log, j) = s.split_once(',')?;
        Some((k_log.parse().ok()?, j.parse().ok()?))
    }
}

mod helpers;
mod karatsuba;
/// Schönhage–Strassen integer-FFT backend: the transform butterflies are
/// shift/add/sub only (no multiplications), and its pointwise products run on
/// the kernels below it. Serves every shape above the transform threshold —
/// balanced in one transform, heavily unbalanced chunked against the short
/// operand's prepared spectrum.
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
pub(crate) mod ss;

/// Stub for 16-bit-word targets, where the FFT backend is compiled out: the
/// prepared operand is never constructed (the transform threshold is
/// `usize::MAX`, so every gate that would engage a prepared operand is always
/// false), but the plumbing through the windowed kernels and the block
/// division still type-checks.
#[cfg(any(force_bits = "16", target_pointer_width = "16"))]
pub(crate) mod ss {
    #![allow(dead_code)] // the stub exists only so the plumbing type-checks

    use crate::{
        arch::word::{SignedWord, Word},
        memory::Memory,
        Sign,
    };
    use core::marker::PhantomData;

    /// Placeholder prepared operand; never constructed.
    pub struct PreparedOperand<'a> {
        _marker: PhantomData<&'a ()>,
    }

    impl PreparedOperand<'_> {
        pub fn b_len(&self) -> usize {
            0
        }
        pub fn a_len(&self) -> usize {
            0
        }
    }

    /// Never called on 16-bit-word targets.
    pub fn add_signed_mul_with_prepared(
        _c: &mut [Word],
        _sign: Sign,
        _a: &[Word],
        _prepared: &PreparedOperand<'_>,
        _memory: &mut Memory<'_>,
    ) -> SignedWord {
        unreachable!("the FFT backend is unavailable on 16-bit-word targets")
    }

    /// Never called on 16-bit-word targets.
    pub fn add_signed_mul_same_len_with_prepared(
        _c: &mut [Word],
        _sign: Sign,
        _a: &[Word],
        _prepared: &PreparedOperand<'_>,
        _memory: &mut Memory<'_>,
    ) -> SignedWord {
        unreachable!("the FFT backend is unavailable on 16-bit-word targets")
    }

    /// Placeholder packed operand; never constructed.
    #[derive(Clone, Debug)]
    pub struct PackedOperand {
        _marker: PhantomData<()>,
    }

    impl PackedOperand {
        /// Never called on 16-bit-word targets.
        pub fn pack(_a_len: usize, _b: &[Word]) -> Self {
            unreachable!("the FFT backend is unavailable on 16-bit-word targets")
        }

        /// Never called on 16-bit-word targets.
        pub fn prepared(&self) -> PreparedOperand<'_> {
            unreachable!("the FFT backend is unavailable on 16-bit-word targets")
        }
    }
}
mod simple;
pub(crate) mod toom_3;
mod toom_4;
mod toom_4_2;

pub use simple::{
    add_mul_dword_same_len_in_place, add_mul_word_in_place, add_mul_word_same_len_in_place,
    sub_mul_dword_same_len_in_place, sub_mul_word_same_len_in_place,
};

/// Multiply a word sequence by a `Word` in place.
///
/// Returns carry.
#[must_use]
#[inline]
pub fn mul_word_in_place(words: &mut [Word], rhs: Word) -> Word {
    mul_word_in_place_with_carry(words, rhs, 0)
}

/// Multiply a word sequence by a `DoubleWord` in place.
///
/// Returns carry as a double word.
#[must_use]
pub fn mul_dword_in_place(words: &mut [Word], rhs: DoubleWord) -> DoubleWord {
    debug_assert!(rhs > Word::MAX as DoubleWord, "call mul_word_in_place when rhs is small");

    // chunk the words into double words, and do 2by2 multiplications
    let mut dwords = words.chunks_exact_mut(2);
    let mut carry = 0;
    for chunk in &mut dwords {
        let lo = chunk.first().unwrap();
        let hi = chunk.last().unwrap();
        let (p, new_carry) = math::mul_add_carry_dword(double_word(*lo, *hi), rhs, carry);
        let (new_lo, new_hi) = split_dword(p);
        *chunk.first_mut().unwrap() = new_lo;
        *chunk.last_mut().unwrap() = new_hi;
        carry = new_carry;
    }

    // there might be a single word left, do two 1by1 multiplications
    let r = dwords.into_remainder();
    if !r.is_empty() {
        debug_assert!(r.len() == 1);
        let r0 = r.first_mut().unwrap();
        let (m_lo, m_hi) = split_dword(rhs);
        let (c_lo, c_hi) = split_dword(carry);
        let (n_lo, nc_lo) = math::mul_add_carry(*r0, m_lo, c_lo);
        let (n_hi, nc_hi) = math::mul_add_2carry(*r0, m_hi, nc_lo, c_hi);
        *r0 = n_lo;
        carry = double_word(n_hi, nc_hi);
    }
    carry
}

/// Multiply a word sequence by a `Word` in place with carry in.
///
/// Returns carry.
#[must_use]
pub fn mul_word_in_place_with_carry(words: &mut [Word], rhs: Word, mut carry: Word) -> Word {
    if rhs == 0 {
        return 0;
    }

    for a in words {
        let (v_lo, v_hi) = math::mul_add_carry(*a, rhs, carry);
        *a = v_lo;
        carry = v_hi;
    }
    carry
}

/// Temporary scratch space required for multiplication.
///
/// Despite the name, this is only valid for a product with exactly these lengths: the
/// budget is not monotone in either of them. See [`memory_requirement_up_to_operand_len`]
/// and [`memory_chain_budget_envelope`] for bounds over a range of shapes.
pub fn memory_requirement_up_to(total_len: usize, smaller_len: usize) -> Layout {
    memory_chain_budget(total_len - smaller_len, smaller_len)
}

/// Memory budget for `c += a * b` (a >= b), faithfully modeling the
/// dispatcher's behavior including the chunk-loop tails: every chunked
/// wrapper (karatsuba, toom-3, toom-4) processes full chunks
/// through its own kernel and re-dispatches the tail through
/// [`add_signed_mul`], which can reach a different algorithm with a larger
/// scratch appetite than the top-level claim (e.g. a Toom-3 chunk tail
/// landing in the Toom-4x2 band). The chain's second argument strictly
/// decreases at every step (except for the tail of the schoolbook kernel's
/// own chunk loop, which is shorter than a chunk and so ends that loop), so
/// the recursion terminates.
fn memory_chain_budget(a: usize, b: usize) -> Layout {
    memory_chain_budget_with(a, b, true)
}

/// [`memory_chain_budget`] with the integer-FFT backend barred from the
/// top-level product and from everything it is split into, as in
/// [`add_signed_mul_below_fft`]. The backend asks for this budget of its own
/// pointwise products: left unrestricted, a residue past the thresholds
/// makes their product a shape that routes back to the backend, which then
/// asks for the same budget again, without end.
fn memory_chain_budget_with(a: usize, b: usize, allow_fft: bool) -> Layout {
    debug_assert!(a >= b);
    #[cfg(any(force_bits = "16", target_pointer_width = "16"))]
    let _ = allow_fft;
    if b >= threshold::toom42_min() && b <= threshold::ss() && toom_4_2::in_band(a, b) {
        return toom_4_2::memory_chain_budget(a, b);
    }
    let ladder = if b <= threshold::simple() {
        // The schoolbook kernel needs no scratch itself, but it splits a long
        // operand into chunks and re-dispatches the tail. With the default
        // thresholds the tail product is schoolbook again; a simple threshold
        // tuned above the Toom-4x2 minimum lets it land in that band.
        let tail = a % simple::CHUNK_LEN;
        if a <= simple::CHUNK_LEN || tail == 0 {
            return memory::zero_layout();
        }
        return memory_chain_budget(tail.max(b), tail.min(b));
    } else if b <= threshold::karatsuba() {
        karatsuba::memory_requirement_up_to(b)
    } else if b <= threshold::toom4() {
        toom_3::memory_requirement_up_to(b)
    } else if b <= threshold::ss() {
        toom_4::memory_requirement_up_to(b)
    } else {
        // Above the transform threshold: balanced shapes run the SS FFT in
        // one transform; heavily unbalanced ones are chunked against the
        // short operand's prepared spectrum. Barred from the FFT (a pointwise
        // product of the FFT itself, or of a piece it was split into), a
        // shape this long decomposes on the Toom-4 ladder, which chunks it by
        // the shorter operand.
        #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
        {
            if allow_fft {
                if a < CHUNKING_RATIO * b {
                    return ss::memory_requirement_exact(a, b);
                }
                return ss::memory_requirement_chunked(a, b);
            }
            toom_4::memory_requirement_up_to(b)
        }
        #[cfg(any(force_bits = "16", target_pointer_width = "16"))]
        {
            unreachable!("the FFT backend is unavailable on 16-bit targets");
        }
    };
    // The chunked wrappers (karatsuba, toom-3, toom-4) run every chunk and
    // the tail re-dispatch sequentially over the same scratch, so the tail
    // needs max(own, tail), not the sum.
    chunk_tail_budget_max(a, b, ladder)
}

/// Maximum of three layouts (word counts).
pub(crate) fn max_layout3(l0: Layout, l1: Layout, l2: Layout) -> Layout {
    memory::max_layout(memory::max_layout(l0, l1), l2)
}

/// Budget of the balanced kernels (Karatsuba, Toom-3, Toom-4) for a smaller operand of `b`
/// words, without the tail of the chunk loop. It is monotone in `b`.
fn ladder_budget(b: usize) -> Layout {
    if b <= threshold::simple() {
        memory::zero_layout()
    } else if b <= threshold::karatsuba() {
        karatsuba::memory_requirement_up_to(b)
    } else if b <= threshold::toom4() {
        toom_3::memory_requirement_up_to(b)
    } else {
        toom_4::memory_requirement_up_to(b)
    }
}

/// Bound on the Toom-4x2 budget ([`toom_4_2::memory_chain_budget`]) of every in-band shape
/// with total length `<= total`. It is monotone in `total`.
///
/// An in-band shape `(a, b)` with `a + b = t` splits at `n <= t/5 + 1` (either
/// `n = ceil(a/4)` with `a < 5t/7`, or `n = ceil(b/2)` with `b < 2t/5`). Its level costs
/// `18n + 64` words, and its children are the balanced products `(n, n)` and `(n+2, n+1)`,
/// which only pay the ladder, and a product of total length `<= 2n` that can be of any shape
/// (possibly in band again).
fn band_budget_envelope(total: usize) -> Layout {
    // No shape this short is in the band (the smaller operand has at least `toom42_min` words).
    if total < 2 * threshold::toom42_min().max(toom_4_2::MIN_LEN) {
        return memory::zero_layout();
    }
    let n = total / 5 + 1;
    memory::add_layout(
        memory::array_layout::<Word>(18 * n + 64),
        memory::max_layout(ladder_budget(n + 1), band_budget_envelope(2 * n)),
    )
}

/// Scratch budget dominating [`memory_chain_budget`] for every product
/// shape with total length `<= total_cap` and smaller side `<= smaller_cap`.
/// It is monotone in both arguments.
///
/// The per-shape budget is *not* monotone in the smaller side or in the total: splits whose
/// ratio falls in the Toom-4x2 band (about 1.5:1 to 2.5:1) pay the Toom-4x2
/// appetite (roughly `11*b` words) while a slightly more balanced split of
/// the same total pays only the Toom-3 ladder (roughly `4*b`), and inside
/// the band the child products can re-enter the band, so sampling one split
/// does not bound the neighbors. Callers that cannot predict the exact
/// operand lengths of their products (the division and GCD recursions, the modular
/// multiplications of residues with leading zero words) must use this envelope instead.
///
/// The bound is the maximum over the kinds of shape within the caps:
/// * ladder shapes pay the (monotone) ladder budget of their smaller side, or the budget of
///   their chunk-loop tail `(b, a % b)`, which is again a shape within the caps;
/// * in-band shapes with a smaller side `b` have a total below `3.5 * b`, and are bounded by
///   [`band_budget_envelope`];
/// * transform-backed shapes pay a budget that is monotone in their total, plus (when the
///   long operand is processed in chunks, i.e. it is at least 3 times the short one) the
///   budget of the tail `(b, a % b)`, whose total is below `2 * b <= total / 2`.
pub(crate) fn memory_chain_budget_envelope(total_cap: usize, smaller_cap: usize) -> Layout {
    let cap = smaller_cap.min(total_cap / 2);
    if cap == 0 {
        return memory::zero_layout();
    }

    // The ladder and the band only take smaller sides up to the transform threshold.
    let direct_cap = cap.min(threshold::ss());
    let mut best = ladder_budget(direct_cap);
    if direct_cap >= threshold::toom42_min() {
        let band_total = total_cap.min(direct_cap.saturating_mul(7) / 2);
        best = memory::max_layout(best, band_budget_envelope(band_total));
    }

    #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
    {
        // Transform-backed shapes: the balanced ones pay the (monotone) SS
        // budget of their total; chunked ones keep the short operand's
        // prepared spectrum live while every chunk pipeline — and the final
        // tail re-dispatch — runs over the remaining scratch, so their bound
        // adds the envelope of the tail shapes.
        let mut transform = ss::memory_requirement_up_to(total_cap);
        let chunked_cap = cap.min(total_cap / (CHUNKING_RATIO + 1));
        if chunked_cap > threshold::ss() {
            transform = memory::add_layout(
                transform,
                memory_chain_budget_envelope(2 * chunked_cap, chunked_cap),
            );
        }
        best = memory::max_layout(best, transform);
    }
    best
}

/// Budget for the tail re-dispatch of a chunk loop over `a` in chunks of
/// `b`: the tail has length `a % b` and re-enters the dispatcher swapped
/// as `(b, a % b)`. The chunk kernels and the tail run sequentially over
/// the same scratch, so the tail needs `max(own, tail)`, not the sum.
fn chunk_tail_budget_max(a: usize, b: usize, own: Layout) -> Layout {
    let tail = a % b;
    if tail == 0 {
        return own;
    }
    let tail_layout = memory_chain_budget(b, tail);
    memory::max_layout(own, tail_layout)
}

/// Temporary scratch space sufficient for any multiplication whose operands both have at
/// most `max_len` words.
///
/// Unlike [`memory_requirement_exact`], which is only valid for the exact operand lengths
/// it is given, this covers every shorter product too.
#[inline]
pub fn memory_requirement_up_to_operand_len(max_len: usize) -> Layout {
    memory_chain_budget_envelope(2 * max_len, max_len)
}

/// Temporary scratch space required for multiplication.
#[inline]
pub fn memory_requirement_exact(total_len: usize, smaller_len: usize) -> Layout {
    memory_requirement_up_to(total_len, smaller_len)
}

/// Temporary scratch space required for a multiplication that is barred from
/// the integer-FFT backend ([`add_signed_mul_below_fft`]).
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
pub(crate) fn memory_requirement_exact_below_fft(a_len: usize, b_len: usize) -> Layout {
    memory_chain_budget_with(a_len.max(b_len), a_len.min(b_len), false)
}

/// c = a * b, c must be filled with zeros.
#[inline]
pub fn multiply<'a>(c: &mut [Word], a: &'a [Word], b: &'a [Word], memory: &mut Memory) {
    debug_assert!(c.iter().all(|&v| v == 0));
    debug_assert_zero!(add_signed_mul(c, Sign::Positive, a, b, memory));
}

/// c += sign * a * b
///
/// Returns carry.
#[must_use]
pub fn add_signed_mul<'a>(
    c: &mut [Word],
    sign: Sign,
    a: &'a [Word],
    b: &'a [Word],
    memory: &mut Memory,
) -> SignedWord {
    dispatch(c, sign, a, b, true, memory)
}

/// `c += sign * a * b` without the integer-FFT backend.
///
/// The pointwise step of that backend multiplies through the regular
/// dispatcher; this entry keeps such a product (and the pieces it may be
/// split into) on the ladder instead of re-entering the
/// transform that is calling it.
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
pub(crate) fn add_signed_mul_below_fft<'a>(
    c: &mut [Word],
    sign: Sign,
    a: &'a [Word],
    b: &'a [Word],
    memory: &mut Memory,
) -> SignedWord {
    dispatch(c, sign, a, b, false, memory)
}

fn dispatch<'a>(
    c: &mut [Word],
    sign: Sign,
    mut a: &'a [Word],
    mut b: &'a [Word],
    allow_fft: bool,
    memory: &mut Memory,
) -> SignedWord {
    debug_assert!(c.len() == a.len() + b.len());

    if a.len() < b.len() {
        mem::swap(&mut a, &mut b);
    }

    if b.len() >= threshold::toom42_min()
        && b.len() <= threshold::ss()
        && toom_4_2::in_band(a.len(), b.len())
    {
        toom_4_2::add_signed_mul(c, sign, a, b, memory)
    } else if b.len() <= threshold::simple() {
        simple::add_signed_mul(c, sign, a, b, memory)
    } else if b.len() <= threshold::karatsuba() {
        karatsuba::add_signed_mul(c, sign, a, b, memory)
    } else if b.len() <= threshold::toom4() {
        toom_3::add_signed_mul(c, sign, a, b, memory)
    } else if b.len() <= threshold::ss() {
        // The Toom-4 kernel chunks the long operand and re-dispatches the
        // tail, so it covers unbalanced shapes all the way up the ladder.
        toom_4::add_signed_mul(c, sign, a, b, memory)
    } else {
        // Above the transform threshold the Schönhage–Strassen FFT serves
        // every shape: balanced ones in a single transform, heavily
        // unbalanced ones chunked against the short operand's prepared
        // spectrum. Barred from the FFT (a pointwise product of the FFT
        // itself, or of a piece it was split into), a shape this long
        // decomposes on the Toom-4 ladder.
        #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
        {
            if !allow_fft {
                return toom_4::add_signed_mul(c, sign, a, b, memory);
            }
            if a.len() < CHUNKING_RATIO * b.len() {
                ss::add_signed_mul(c, sign, a, b, memory)
            } else {
                ss::add_signed_mul_chunked(c, sign, a, b, memory)
            }
        }
        #[cfg(any(force_bits = "16", target_pointer_width = "16"))]
        {
            let _ = (c, sign, a, b, allow_fft, memory);
            unreachable!("the FFT backend is unavailable on 16-bit targets");
        }
    }
}

/// c += sign * a * b with len(a) == len(b)
///
/// Returns carry.
#[must_use]
pub fn add_signed_mul_same_len(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    memory: &mut Memory,
) -> SignedWord {
    add_signed_mul_same_len_dispatch(c, sign, a, b, true, memory)
}

/// [`add_signed_mul_same_len`] with the SS FFT subject to `allow_fft`, like
/// [`dispatch`]: the budget of [`memory_chain_budget`] models this path for
/// every balanced shape, so the two must route alike.
pub(crate) fn add_signed_mul_same_len_dispatch(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    allow_fft: bool,
    memory: &mut Memory,
) -> SignedWord {
    let n = a.len();
    debug_assert!(b.len() == n && c.len() == 2 * n);

    if n <= threshold::simple() {
        simple::add_signed_mul_same_len(c, sign, a, b, memory)
    } else if n <= threshold::karatsuba() {
        karatsuba::add_signed_mul_same_len(c, sign, a, b, memory)
    } else if n <= threshold::toom4() {
        toom_3::add_signed_mul_same_len(c, sign, a, b, memory)
    } else if n <= threshold::ss() {
        toom_4::add_signed_mul_same_len(c, sign, a, b, memory)
    } else {
        #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
        {
            // A same-length product this long is always balanced: the FFT
            // takes it, or the Toom-4 ladder when the FFT is barred (its
            // kernel handles any length by splitting).
            if allow_fft {
                ss::add_signed_mul(c, sign, a, b, memory)
            } else {
                toom_4::add_signed_mul_same_len(c, sign, a, b, memory)
            }
        }
        #[cfg(any(force_bits = "16", target_pointer_width = "16"))]
        {
            let _ = (c, sign, a, b, allow_fft, memory);
            unreachable!("the FFT backend is unavailable on 16-bit targets");
        }
    }
}

#[cfg(all(test, feature = "std"))]
mod threshold_tests {
    use super::*;
    use crate::arch::word::Word;
    use crate::Sign::Positive;

    /// Compare karatsuba vs toom-3 at various word counts to find [`THRESHOLD_KARATSUBA`].
    /// Run with:
    ///   cargo test -p dashu-int --release -- mul::threshold_tests::crossover_karatsuba --nocapture --ignored
    #[test]
    #[ignore]
    #[cfg(feature = "std")]
    fn crossover_karatsuba() {
        use std::time::Instant;

        let sizes: &[usize] = &[80, 100, 120, 140, 160, 180, 200, 240, 280, 320, 360, 400];

        println!("{:>8} {:>14} {:>14} {:>10}", "words", "karatsuba(µs)", "toom-3(µs)", "ratio");
        println!("{}", "-".repeat(50));

        for &n in sizes {
            let a: Vec<Word> = (0..n)
                .map(|i| (i as Word + 1).wrapping_mul(0x9E3779B97F4A7C15u64 as Word))
                .collect();
            let b: Vec<Word> = (0..n)
                .map(|i| (i as Word + 1).wrapping_mul(0xC6A4A7935BD1E995u64 as Word))
                .collect();
            let mut c_kara = vec![0 as Word; 2 * n];
            let mut c_toom = vec![0 as Word; 2 * n];
            let layout_kara = karatsuba::memory_requirement_up_to(n);
            let layout_toom = toom_3::memory_requirement_up_to(n);
            // Use the larger layout so both algorithms get enough memory.
            let layout = if layout_kara.size() > layout_toom.size() {
                layout_kara
            } else {
                layout_toom
            };
            let warmup = 5;
            let iters = 20;

            // Time karatsuba
            let t_kara = {
                let mut best = f64::MAX;
                for _ in 0..warmup {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    c_kara.fill(0);
                    let _c =
                        karatsuba::add_signed_mul_same_len(&mut c_kara, Positive, &a, &b, &mut mem);
                }
                for _ in 0..iters {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    c_kara.fill(0);
                    let start = Instant::now();
                    let _c =
                        karatsuba::add_signed_mul_same_len(&mut c_kara, Positive, &a, &b, &mut mem);
                    let elapsed = start.elapsed().as_secs_f64() * 1_000_000.0;
                    if elapsed < best {
                        best = elapsed;
                    }
                }
                best
            };

            // Time toom-3
            let t_toom = {
                let mut best = f64::MAX;
                for _ in 0..warmup {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    c_toom.fill(0);
                    let _c =
                        toom_3::add_signed_mul_same_len(&mut c_toom, Positive, &a, &b, &mut mem);
                }
                for _ in 0..iters {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    c_toom.fill(0);
                    let start = Instant::now();
                    let _c =
                        toom_3::add_signed_mul_same_len(&mut c_toom, Positive, &a, &b, &mut mem);
                    let elapsed = start.elapsed().as_secs_f64() * 1_000_000.0;
                    if elapsed < best {
                        best = elapsed;
                    }
                }
                best
            };

            assert_eq!(&c_kara[..], &c_toom[..], "mismatch at n={n}");
            println!("{:>8} {:>14.1} {:>14.1} {:>9.2}x", n, t_kara, t_toom, t_toom / t_kara);
        }
    }

    /// Compare toom-3 vs toom-4 at various word counts to find [`THRESHOLD_TOOM4_MUL`].
    /// Run with:
    ///   cargo test -p dashu-int --release -- mul::threshold_tests::crossover_toom4 --nocapture --ignored
    #[test]
    #[ignore]
    #[cfg(feature = "std")]
    fn crossover_toom4() {
        use std::time::Instant;

        let sizes: &[usize] = &[
            320, 400, 500, 640, 800, 1000, 1300, 1600, 2000, 2600, 3200, 4000,
        ];

        println!("{:>8} {:>14} {:>14} {:>10}", "words", "toom-3(µs)", "toom-4(µs)", "ratio");
        println!("{}", "-".repeat(50));

        for &n in sizes {
            let a: Vec<Word> = (0..n)
                .map(|i| (i as Word + 1).wrapping_mul(0x9E3779B97F4A7C15u64 as Word))
                .collect();
            let b: Vec<Word> = (0..n)
                .map(|i| (i as Word + 1).wrapping_mul(0xC6A4A7935BD1E995u64 as Word))
                .collect();
            let mut c_toom3 = vec![0 as Word; 2 * n];
            let mut c_toom4 = vec![0 as Word; 2 * n];
            let layout_3 = toom_3::memory_requirement_up_to(n);
            let layout_4 = toom_4::memory_requirement_up_to(n);
            // Use the larger layout so both algorithms get enough memory.
            let layout = if layout_3.size() > layout_4.size() {
                layout_3
            } else {
                layout_4
            };
            let warmup = 5;
            let iters = 20;

            let time = |f: &mut dyn FnMut(&mut Memory)| {
                let mut best = f64::MAX;
                for _ in 0..warmup {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    f(&mut mem);
                }
                for _ in 0..iters {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    let start = Instant::now();
                    f(&mut mem);
                    let elapsed = start.elapsed().as_secs_f64() * 1_000_000.0;
                    if elapsed < best {
                        best = elapsed;
                    }
                }
                best
            };

            let t_toom3 = time(&mut |mem| {
                c_toom3.fill(0);
                let _c = toom_3::add_signed_mul_same_len(&mut c_toom3, Positive, &a, &b, mem);
            });
            let t_toom4 = time(&mut |mem| {
                c_toom4.fill(0);
                let _c = toom_4::add_signed_mul_same_len(&mut c_toom4, Positive, &a, &b, mem);
            });

            assert_eq!(&c_toom3[..], &c_toom4[..], "mismatch at n={n}");
            println!("{:>8} {:>14.1} {:>14.1} {:>9.2}x", n, t_toom3, t_toom4, t_toom4 / t_toom3);
        }
    }

    /// The chunked-SS asymmetric entry must agree with the chunked Toom-4
    /// path it replaces, at a shape that exercises the dispatch gate.
    #[test]
    #[cfg(all(
        feature = "std",
        not(any(force_bits = "16", target_pointer_width = "16"))
    ))]
    fn chunked_ss_entry_matches_toom4_chunks() {
        let ys = 6 * threshold::ss().max(600);
        let xs = 6 * ys;
        let a: Vec<Word> = (0..xs)
            .map(|i| (i as Word + 1).wrapping_mul(0x9E3779B97F4A7C15u64 as Word))
            .collect();
        let b: Vec<Word> = (0..ys)
            .map(|i| (i as Word + 1).wrapping_mul(0xC6A4A7935BD1E995u64 as Word))
            .collect();
        let mut c_ss = vec![0 as Word; xs + ys];
        let mut c_toom = vec![0 as Word; xs + ys];
        let l_ss = ss::memory_requirement_chunked(xs, ys);
        let l_toom = toom_4::memory_requirement_up_to(ys);
        let layout = if l_ss.size() > l_toom.size() {
            l_ss
        } else {
            l_toom
        };
        {
            let mut alloc = crate::memory::MemoryAllocation::new(layout);
            let mut mem = alloc.memory();
            let _c = add_signed_mul(&mut c_ss, Positive, &a, &b, &mut mem);
        }
        {
            let mut alloc = crate::memory::MemoryAllocation::new(layout);
            let mut mem = alloc.memory();
            helpers::add_signed_mul_split_into_chunks(
                &mut c_toom,
                Positive,
                &a,
                &b,
                ys,
                &mut mem,
                toom_4::add_signed_mul_same_len,
            );
        }
        assert_eq!(&c_ss[..], &c_toom[..]);
    }

    /// Compare the chunked SS path against chunked Toom-4 for heavily
    /// unbalanced operands. Run with:
    ///   cargo test -p dashu-int --release \
    ///     -- mul::threshold_tests::crossover_ss_chunked --ignored --nocapture
    #[test]
    #[ignore]
    #[allow(clippy::let_underscore_must_use)]
    #[cfg(all(
        feature = "std",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    fn crossover_ss_chunked() {
        use std::time::Instant;

        let ys = threshold::ss();
        let sizes: &[(usize, usize)] = &[
            (12 * ys, 2 * ys),
            (18 * ys, 2 * ys),
            (24 * ys, 2 * ys),
            (36 * ys, 2 * ys),
            (12 * ys, ys),
            (36 * ys, ys),
        ];

        println!(
            "{:>11} {:>16} {:>14} {:>10}",
            "xs_x_ys", "chunked-toom4(µs)", "ss-chunked(µs)", "ratio"
        );
        println!("{}", "-".repeat(56));

        for &(xs, xs_len) in sizes {
            let a: Vec<Word> = (0..xs)
                .map(|i| (i as Word + 1).wrapping_mul(0x9E3779B97F4A7C15u64 as Word))
                .collect();
            let b: Vec<Word> = (0..ys)
                .map(|i| (i as Word + 1).wrapping_mul(0xC6A4A7935BD1E995u64 as Word))
                .collect();
            let mut c0 = vec![0 as Word; xs + ys];
            let mut c1 = vec![0 as Word; xs + ys];
            let l_t = toom_4::memory_requirement_up_to(ys);
            let l_s = ss::memory_requirement_chunked(xs_len, ys);
            let layout = if l_t.size() > l_s.size() { l_t } else { l_s };
            let warmup = 3;
            let iters = 10;

            let time = |f: &mut dyn FnMut(&mut Memory)| {
                let mut best = f64::MAX;
                for _ in 0..warmup {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    f(&mut mem);
                }
                for _ in 0..iters {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    let start = Instant::now();
                    f(&mut mem);
                    let elapsed = start.elapsed().as_secs_f64() * 1_000_000.0;
                    if elapsed < best {
                        best = elapsed;
                    }
                }
                best
            };

            let t_toom = time(&mut |mem| {
                c0.fill(0);
                let _c = helpers::add_signed_mul_split_into_chunks(
                    &mut c0,
                    Positive,
                    &a,
                    &b,
                    ys,
                    mem,
                    toom_4::add_signed_mul_same_len,
                );
            });
            let t_ss = time(&mut |mem| {
                c1.fill(0);
                let _c = ss::add_signed_mul_chunked(&mut c1, Positive, &a, &b, mem);
            });

            assert_eq!(&c0[..], &c1[..], "mismatch at {xs_len}x{ys}");
            println!(
                "{:>11} {:>16.1} {:>14.1} {:>9.2}x",
                format!("{}x{}", xs_len, ys),
                t_toom,
                t_ss,
                t_toom / t_ss
            );
        }
    }

    /// Compare the Toom-4 ladder against the SS FFT at balanced word counts
    /// around the transform threshold, to tune [`THRESHOLD_SS_NTT_DEFAULT`].
    ///
    /// Run with:
    /// ```sh
    /// cargo test -p dashu-int --release \
    ///   -- mul::threshold_tests::crossover_ss --ignored --nocapture
    /// ```
    #[test]
    #[ignore]
    #[allow(clippy::let_underscore_must_use)]
    #[cfg(all(
        feature = "std",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    fn crossover_ss() {
        use std::time::Instant;

        let sizes: &[usize] = &[
            1_000, 1_500, 2_000, 2_500, 3_000, 4_000, 5_000, 6_000, 8_000, 12_000, 16_000, 24_000,
        ];

        println!(
            "{:>10} {:>4} {:>8} {:>14} {:>12} {:>10}",
            "words", "K", "s", "toom-4(ms)", "ss(ms)", "ratio"
        );
        println!("{}", "-".repeat(64));

        for &n in sizes {
            let a: Vec<Word> = (0..n)
                .map(|i| (i as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15))
                .collect();
            let b: Vec<Word> = (0..n)
                .map(|i| (i as u64 + 1).wrapping_mul(0xC6A4A7935BD1E995))
                .collect();
            let mut c_toom = vec![0u64; 2 * n];
            let mut c_ss = vec![0u64; 2 * n];

            let layout_toom = toom_4::memory_requirement_up_to(n);
            let layout_ss = ss::memory_requirement_exact(n, n);
            let layout = if layout_toom.size() > layout_ss.size() {
                layout_toom
            } else {
                layout_ss
            };
            let warmup = 2;
            let iters = 5;

            let time = |f: &mut dyn FnMut(&mut Memory)| {
                let mut best = f64::MAX;
                for _ in 0..warmup {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    f(&mut mem);
                }
                for _ in 0..iters {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    let start = Instant::now();
                    f(&mut mem);
                    let elapsed = start.elapsed().as_secs_f64() * 1000.0;
                    if elapsed < best {
                        best = elapsed;
                    }
                }
                best
            };

            // toom-4 (via its own entry: the whole ladder on every chunk)
            let t_toom = time(&mut |mem| {
                c_toom.fill(0);
                let _ = toom_4::add_signed_mul_same_len(&mut c_toom, Positive, &a, &b, mem);
            });
            // the SS FFT (via its own entry, bypassing dispatch)
            let t_ss = time(&mut |mem| {
                c_ss.fill(0);
                let _ = ss::add_signed_mul(&mut c_ss, Positive, &a, &b, mem);
            });

            assert_eq!(&c_ss[..], &c_toom[..], "mismatch at n={n}");

            let (k, s) = ss::Params::selected_params(n, n);
            println!(
                "{:>10} {:>4} {:>8} {:>14.3} {:>12.3} {:>9.2}x",
                n,
                k,
                s,
                t_toom,
                t_ss,
                t_toom / t_ss
            );
        }
    }

    #[test]
    fn test_memory_envelope_below_toom42() {
        for total in [0, 1, 2, 32, 64, 128] {
            let cap = total / 2;
            assert_eq!(
                memory_chain_budget_envelope(total, cap),
                memory_chain_budget(total - cap, cap),
                "unexpected scratch for total={total} cap={cap}"
            );
        }
    }

    /// The envelope must dominate the per-shape chain budget for every shape within the
    /// caps (total length `<= total_cap`, smaller side `<= smaller_cap`) — this is the
    /// property the division, GCD and modular multiplication memory models rely on (a
    /// sampled shape does NOT bound its neighbors since the Toom-4x2 band makes the budget
    /// non-monotone in both the split and the total).
    #[test]
    fn test_memory_envelope_dominates_all_shapes_exhaustive() {
        // Every total cap up to MAX and every smaller-side cap, against every shape.
        const MAX: usize = 700;
        // by_smaller[b]: the largest budget seen so far for a smaller side of exactly b
        let mut by_smaller = vec![0usize; MAX / 2 + 1];
        for total in 2..=MAX {
            for (b, slot) in by_smaller
                .iter_mut()
                .enumerate()
                .take(total / 2 + 1)
                .skip(1)
            {
                *slot = (*slot).max(memory_chain_budget(total - b, b).size());
            }
            let mut need = 0;
            for (cap, &budget) in by_smaller.iter().enumerate().take(total / 2 + 1).skip(1) {
                need = need.max(budget);
                let envelope = memory_chain_budget_envelope(total, cap).size();
                assert!(
                    need <= envelope,
                    "envelope {envelope} bytes < shape {need} bytes at total={total} cap={cap}"
                );
            }
            // a cap beyond half the total does not add shapes
            assert_eq!(
                memory_chain_budget_envelope(total, total).size(),
                memory_chain_budget_envelope(total, total / 2).size()
            );
        }
    }

    #[test]
    fn test_memory_envelope_dominates_sampled_shapes() {
        // Larger sizes (through the Toom-4 and FFT ranges): sampled shapes within
        // the caps, including the operands-at-most-n-words square used by the modular
        // multiplications.
        let fft = threshold::ss().min(4000);
        let totals = [
            900,
            1500,
            2100,
            3333,
            5000,
            7999,
            8001,
            8002,
            9000,
            2 * fft + 100,
            4 * fft,
            4 * fft + 8,
            5 * fft + 3,
            8 * fft + 9,
            20000,
            30011,
            50000,
        ];
        for total_cap in totals {
            for cap in [
                total_cap / 2,
                total_cap / 3,
                total_cap / 4 + 1,
                total_cap / 7,
                97,
            ] {
                let envelope = memory_chain_budget_envelope(total_cap, cap).size();
                let larger = memory_chain_budget_envelope(total_cap + 1, cap + 1).size();
                assert!(envelope <= larger, "not monotone at total={total_cap} cap={cap}");
                for total in [total_cap, total_cap - 1, total_cap - 37, total_cap * 3 / 4] {
                    let top = cap.min(total / 2);
                    let step = (top / 150).max(1);
                    let smaller = (1..=top).step_by(step).chain(top.saturating_sub(40)..=top);
                    for b in smaller.filter(|&b| b >= 1) {
                        let shape = memory_chain_budget(total - b, b).size();
                        assert!(
                            shape <= envelope,
                            "envelope {envelope} bytes < shape {shape} bytes at \
                             total_cap={total_cap} cap={cap} total={total} b={b}"
                        );
                    }
                }
            }
        }
    }
}
