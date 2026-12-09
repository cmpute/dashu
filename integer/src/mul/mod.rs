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

/// Smaller operand length at or above which heavily unbalanced products use
/// the chunked NTT path (smaller operand transformed once) even below the
/// NTT threshold.
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
const THRESHOLD_NTT_ASYM_MIN_DEFAULT: usize = 2500;
/// Minimum ratio between the operand lengths for the chunked NTT path. At
/// least three full 2*b chunks are needed to amortize the b-hat transform;
/// below that the chunked Toom-3/Toom-4 path measured faster head-to-head.
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
const THRESHOLD_NTT_ASYM_RATIO_DEFAULT: usize = 6;

/// If smaller operand length <= this, Toom-3 multiplication will be used.
const THRESHOLD_TOOM4_MUL_DEFAULT: usize = 1000;
const_assert!(THRESHOLD_TOOM4_MUL_DEFAULT + 1 >= toom_4::MIN_LEN);
const_assert!(THRESHOLD_TOOM4_MUL_DEFAULT > THRESHOLD_KARATSUBA_DEFAULT);

/// If smaller operand length > this, NTT multiplication will be used.
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
const THRESHOLD_NTT_DEFAULT: usize = ntt::THRESHOLD_NTT;
/// NTT unavailable on 16/32-bit word targets — use `usize::MAX` so dispatch never
/// routes to the NTT path.
#[cfg(any(force_bits = "16", target_pointer_width = "16"))]
const THRESHOLD_NTT_DEFAULT: usize = usize::MAX;
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
const_assert!(THRESHOLD_NTT_DEFAULT > THRESHOLD_TOOM4_MUL_DEFAULT);

/// Smaller operand length at or above which products above the Toom-4x2
/// band (2.5:1 to just under 3:1) go to the FMA-NTT backend instead of the
/// chunked Toom-4 tier (within the utilization window of
/// [`fma_ntt::Plan::utilized`]). Compiled only with the `fma-ntt` feature
/// on 64-bit words. The value is the smallest confirmed winning shape on
/// Apple M1 (NEON, native codegen, 700x2099 words: 37% faster end to end
/// than the chunked Toom-4 tier it replaces).
#[cfg(all(
    feature = "fma-ntt",
    not(any(
        force_bits = "16",
        force_bits = "32",
        target_pointer_width = "16",
        target_pointer_width = "32"
    ))
))]
const THRESHOLD_FMA_NTT_MUL_DEFAULT: usize = 700;

/// Smaller operand length at or above which balanced products (ratio at or
/// below 1.5:1) go to the FMA-NTT backend instead of the Toom-4/NTT tiers,
/// and above which band products route even with a low-utilization
/// transform (see [`fma_ntt_candidate`]). Below this size the ladder
/// measured faster even inside the near-full transform windows (1024 words
/// at 5/8 utilization: 11% slower); the smallest admitted balanced shape
/// (1340 words) measured 34% faster.
#[cfg(all(
    feature = "fma-ntt",
    not(any(
        force_bits = "16",
        force_bits = "32",
        target_pointer_width = "16",
        target_pointer_width = "32"
    ))
))]
const THRESHOLD_FMA_NTT_BALANCED_DEFAULT: usize = 1_300;

/// Smaller operand length at or above which heavily unbalanced products
/// (ratio >= 3, the chunking territory) go to the chunked FMA-NTT
/// pipeline instead of the chunked integer NTT / chunked Toom-4.
/// Compiled only with the `fma-ntt` feature on 64-bit words. Disabled by
/// default until the unbalanced-shape benchmarks are run.
#[cfg(all(
    feature = "fma-ntt",
    not(any(
        force_bits = "16",
        force_bits = "32",
        target_pointer_width = "16",
        target_pointer_width = "32"
    ))
))]
const THRESHOLD_FMA_NTT_CHUNKED_DEFAULT: usize = 1000;

/// Environment-variable overrides for multiplication thresholds.
///
/// When the `tuning` feature is active the user may set `DASHU_THRESHOLD_SIMPLE_MUL`,
/// `DASHU_THRESHOLD_KARATSUBA_MUL`, `DASHU_THRESHOLD_TOOM42_MIN`,
/// `DASHU_THRESHOLD_TOOM4_MUL`, `DASHU_THRESHOLD_NTT_MUL` or, with the
/// `fma-ntt` feature, `DASHU_THRESHOLD_FMA_NTT_MUL` to override the
/// compile-time defaults.
///
/// A tuning value only selects between algorithms, it must never make a product
/// fail. Each value is therefore clamped to the range in which the kernel it
/// gates accepts every operand it is handed: a kernel is never entered below its
/// `MIN_LEN` (nor the schoolbook kernel above its `MAX_SMALLER_LEN`), and the
/// transform threshold is not below the Toom-4 one, as the scratch budgets rely on
/// the transform taking the longest operands only. The two exceptions are
/// `ntt_asym_min` and `ntt_asym_ratio`, which are taken unclamped: their uses
/// combine them with saturating arithmetic, so an out-of-range value only skews
/// the dispatch, it cannot overflow.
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
    #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
    #[inline]
    pub fn ntt_asym_min() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_NTT_ASYM_MIN") {
                if let Ok(v) = s.parse::<usize>() {
                    return v;
                }
            }
        }
        super::THRESHOLD_NTT_ASYM_MIN_DEFAULT
    }
    #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
    #[inline]
    pub fn ntt_asym_ratio() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_NTT_ASYM_RATIO") {
                if let Ok(v) = s.parse::<usize>() {
                    return v;
                }
            }
        }
        super::THRESHOLD_NTT_ASYM_RATIO_DEFAULT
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
    #[inline]
    pub fn ntt() -> usize {
        // There is no transform kernel with 16-bit words, hence nothing to tune.
        #[cfg(all(
            feature = "tuning",
            not(any(force_bits = "16", target_pointer_width = "16"))
        ))]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_NTT_MUL") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(toom4());
                }
            }
        }
        super::THRESHOLD_NTT_DEFAULT
    }
    /// FMA-NTT backend dispatch threshold for products above the Toom-4x2
    /// band, only compiled with the `fma-ntt` feature on 64-bit words.
    /// Unlike the other thresholds this carries no clamp: a plan rejection
    /// falls through to the ladder, so any value only skews the dispatch.
    #[cfg(all(
        feature = "fma-ntt",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    #[inline]
    pub fn fma_ntt_mul() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_FMA_NTT_MUL") {
                if let Ok(v) = s.parse::<usize>() {
                    return v;
                }
            }
        }
        super::THRESHOLD_FMA_NTT_MUL_DEFAULT
    }
    /// FMA-NTT backend dispatch threshold for balanced products and for
    /// band products with a low-utilization transform (the utilization
    /// windows repeat around every transform-length doubling, so this
    /// bounds the smaller side, not a single range). Any value only skews
    /// the dispatch, see [`fma_ntt_mul`].
    ///
    /// Clamped to at least a third of the integer-NTT threshold plus two:
    /// the Toom-3/Toom-4 recursions evaluate balanced children of up to
    /// `ntt()/3 + 1` words with closed-form scratch budgets that do not
    /// model an FMA child, so the backend must never run there (the
    /// above-band window only ever applies to top-level products, whose
    /// budgets the chain models exactly).
    #[cfg(all(
        feature = "fma-ntt",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    #[inline]
    pub fn fma_ntt_balanced() -> usize {
        let floor = ntt() / 3 + 2;
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_FMA_NTT_BALANCED") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(floor);
                }
            }
        }
        super::THRESHOLD_FMA_NTT_BALANCED_DEFAULT.max(floor)
    }
    /// FMA-NTT chunked dispatch threshold for the smaller operand of
    /// heavily unbalanced products. Only compiled with the `fma-ntt`
    /// feature on 64-bit words. Like [`fma_ntt_mul`], any value only
    /// skews the dispatch (chunked products are top-level, their budgets
    /// the chain models exactly).
    #[cfg(all(
        feature = "fma-ntt",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    #[inline]
    pub fn fma_ntt_chunked() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_FMA_NTT_CHUNKED") {
                if let Ok(v) = s.parse::<usize>() {
                    return v;
                }
            }
        }
        super::THRESHOLD_FMA_NTT_CHUNKED_DEFAULT
    }
}

/// Dispatch condition of the FMA-NTT backend for `a >= b` words under the
/// current thresholds: `Some(plan)` when the backend takes the product,
/// `None` when it falls through to the ladder below.
///
/// The dispatcher and the budget chain ([`memory_chain_budget`]) must agree
/// on this, so both call this one function. The shape windows, measured on
/// Apple M1 (NEON, native codegen), decide the routing:
/// * a moderately-filled transform (at least 5/8 significant coefficients)
///   wins from [`THRESHOLD_FMA_NTT_MUL_DEFAULT`] above the Toom-4x2 band
///   (2.5:1 to just under 3:1, facing the slow chunked Toom-4) and from
///   [`THRESHOLD_FMA_NTT_BALANCED_DEFAULT`] for balanced and slightly
///   unbalanced shapes facing the full ladder (15-40% wins);
/// * above the band even a low-utilization transform wins once the smaller
///   operand reaches [`THRESHOLD_FMA_NTT_BALANCED_DEFAULT`]: the chunked
///   Toom-4 fallback grows with the long operand while the FMA cost stays
///   flat between length cliffs (11-37% wins).
///
/// Shapes inside the Toom-4x2 band stay on that kernel, and everything the
/// windows reject measured slower than the default dispatch (down to 2.5x
/// right after a transform-length doubling).
#[cfg(all(
    feature = "fma-ntt",
    not(any(
        force_bits = "16",
        force_bits = "32",
        target_pointer_width = "16",
        target_pointer_width = "32"
    ))
))]
fn fma_ntt_candidate(a: usize, b: usize) -> Option<fma_ntt::Plan> {
    if !ntt::is_chunked(a, b) && !toom_4_2::in_band(a, b) {
        let plan = fma_ntt::plan(a, b, fma_ntt::Op::Mul)?;
        let above_band = a * 2 > b * 5;
        let fits = if plan.utilized() {
            b >= if above_band {
                threshold::fma_ntt_mul()
            } else {
                threshold::fma_ntt_balanced()
            }
        } else {
            above_band && b >= threshold::fma_ntt_balanced()
        };
        if fits {
            return Some(plan);
        }
    }
    None
}

/// Dispatch condition of the chunked FMA-NTT pipeline for `a >= b` words
/// under the current thresholds, mirroring [`fma_ntt_candidate`] for the
/// heavily unbalanced shapes (ratio >= 3). The dispatcher and the budget
/// chain ([`memory_chain_budget`]) must agree on this, so both call this
/// one function.
#[cfg(all(
    feature = "fma-ntt",
    not(any(
        force_bits = "16",
        force_bits = "32",
        target_pointer_width = "16",
        target_pointer_width = "32"
    ))
))]
fn fma_ntt_candidate_chunked(a: usize, b: usize) -> Option<fma_ntt::ChunkedPlan> {
    if ntt::is_chunked(a, b)
        && b >= threshold::fma_ntt_chunked()
        // Measured hole (Apple M1, NEON): 4:1-to-5:1 shapes with the short
        // side above the Toom-4x2 band lose ~16% to the integer NTT — its
        // per-shape 48-bit packing fits the same length in fewer
        // coefficients than the two-prime 43-bit digits, and the aligned
        // chunk split there leaves a tail large enough to pay the
        // Toom-4x2 band again. Every other measured combination (short
        // side 1000-8000 words, ratios 3, 4, 6, 10, 20) wins end to end.
        && !(b > threshold::ntt() && a >= 4 * b && a < 6 * b)
    {
        fma_ntt::plan_chunked(a, b)
    } else {
        None
    }
}

#[cfg(all(
    test,
    feature = "fma-ntt",
    not(any(
        force_bits = "16",
        force_bits = "32",
        target_pointer_width = "16",
        target_pointer_width = "32"
    ))
))]
mod fma_ntt_dispatch_tests {
    use super::*;

    /// The shape windows of [`fma_ntt_candidate`], at the default
    /// thresholds. Each case mirrors a row of the M1 benchmark tables
    /// (see `crossover_fma_ntt`): routed shapes measured faster than the
    /// default dispatch, rejected shapes slower. Env-var forcing is
    /// exercised in `tests/tuning.rs` (env vars are process-global).
    #[test]
    fn test_fma_ntt_candidate_windows() {
        // Balanced shapes with a moderately-filled transform, from the
        // balanced threshold up.
        assert!(fma_ntt_candidate(2800, 2800).is_some());
        assert!(fma_ntt_candidate(2048, 2048).is_some());
        assert!(fma_ntt_candidate(1400, 1400).is_some());
        // Balanced below the balanced threshold or below the utilization
        // floor: the ladder is faster there.
        assert!(fma_ntt_candidate(1024, 1024).is_none());
        assert!(fma_ntt_candidate(512, 512).is_none());
        assert!(fma_ntt_candidate(1700, 1700).is_none()); // just below the 5/8 floor
        assert!(fma_ntt_candidate(2896, 2896).is_none()); // just past the len doubling
        assert!(fma_ntt_candidate(2, 2).is_none());
        // Above the Toom-4x2 band: moderately-filled transforms from the
        // band threshold up, and low-utilization transforms from the
        // balanced threshold up (the chunked Toom-4 fallback grows with the
        // long operand while the FMA cost stays flat between cliffs).
        assert!(fma_ntt_candidate(2099, 700).is_some());
        assert!(fma_ntt_candidate(2999, 1000).is_some());
        assert!(fma_ntt_candidate(4197, 1400).is_some());
        assert!(fma_ntt_candidate(5399, 1800).is_some());
        assert!(fma_ntt_candidate(4799, 1600).is_some());
        assert!(fma_ntt_candidate(5249, 1750).is_some());
        assert!(fma_ntt_candidate(2549, 850).is_none()); // small side below both floors
                                                         // The chunked shapes and the Toom-4x2 band never route here.
        assert!(fma_ntt_candidate(6000, 1000).is_none()); // 6:1, chunked
        assert!(fma_ntt_candidate(1500, 700).is_none()); // 2.14:1, in band
                                                         // Plans exist for all of these; only the windows gate the routing.
        assert!(fma_ntt::plan(2, 2, fma_ntt::Op::Mul).is_some());
        assert!(fma_ntt::plan(2896, 2896, fma_ntt::Op::Mul).is_some());
        // The chunked window: measured rows of the chunked benchmark
        // (adaptive plans, best of 5 vs the default dispatch) from the
        // short-side threshold up, except the measured 4:1-5:1 hole above
        // the Toom-4x2 band (the integer NTT's 48-bit packing wins there).
        assert!(fma_ntt_candidate_chunked(3000, 1000).is_some()); // -29%
        assert!(fma_ntt_candidate_chunked(6000, 2000).is_some()); // -51%
        assert!(fma_ntt_candidate_chunked(12000, 4000).is_some()); // -57%
        assert!(fma_ntt_candidate_chunked(24000, 8000).is_some()); // -31% (3:1 kept)
        assert!(fma_ntt_candidate_chunked(4000, 1000).is_some()); // 4:1, -30%
        assert!(fma_ntt_candidate_chunked(16000, 4000).is_some()); // 4:1, -50%
        assert!(fma_ntt_candidate_chunked(48000, 8000).is_some()); // 6:1, -9%
        assert!(fma_ntt_candidate_chunked(160000, 8000).is_some()); // 20:1, -25%
        assert!(fma_ntt_candidate_chunked(32000, 8000).is_none()); // 4:1 hole, +16%
        assert!(fma_ntt_candidate_chunked(44000, 8000).is_none()); // 5.5:1 hole
        assert!(fma_ntt_candidate_chunked(999, 300).is_none()); // below the threshold
        assert!(fma_ntt::plan_chunked(1000, 300).is_some());
        assert!(fma_ntt::plan_chunked(20_000, 2000).is_some());
    }

    /// The exact budget chain must route exactly like the dispatcher:
    /// routed shapes get the backend's budget, rejected shapes keep the
    /// plain chain.
    #[test]
    fn test_budget_chain_matches_dispatch() {
        // routed: the chain must cover the backend's budget
        let layout = memory_chain_budget(2800, 2800);
        let fma = fma_ntt::memory_requirement_plan(
            &fma_ntt::plan(2800, 2800, fma_ntt::Op::Mul).unwrap(),
            5600,
        );
        assert!(layout.size() >= fma.size());
        // rejected: the chain is whatever the ladder needs (no backend arm)
        let layout = memory_chain_budget(1400, 1400);
        assert!(layout.size() > 0);
    }
}

mod helpers;
mod karatsuba;
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
pub(crate) mod ntt;

/// Stub for 16-bit-word targets, where the NTT is unavailable: the prepared
/// operand is never constructed (the transform threshold is `usize::MAX`, so
/// every gate that would engage a prepared operand is always false), but the
/// plumbing through the windowed kernels and the block division still
/// type-checks.
#[cfg(any(force_bits = "16", target_pointer_width = "16"))]
pub(crate) mod ntt {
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

    impl<'a> PreparedOperand<'a> {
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
        unreachable!("NTT unavailable on 16-bit-word targets")
    }

    /// Never called on 16-bit-word targets.
    pub fn add_signed_mul_same_len_with_prepared(
        _c: &mut [Word],
        _sign: Sign,
        _a: &[Word],
        _prepared: &PreparedOperand<'_>,
        _memory: &mut Memory<'_>,
    ) -> SignedWord {
        unreachable!("NTT unavailable on 16-bit-word targets")
    }

    /// Whether the NTT can multiply operands of the given shape: always false on
    /// 16-bit-word targets, so nothing is ever packed or dispatched here.
    pub fn fits(_a_len: usize, _b_len: usize) -> bool {
        false
    }

    /// Placeholder packed operand; never constructed.
    #[derive(Clone, Debug)]
    pub struct PackedOperand {
        _marker: PhantomData<()>,
    }

    impl PackedOperand {
        /// Never called on 16-bit-word targets.
        pub fn pack(_a_len: usize, _b: &[Word]) -> Self {
            unreachable!("NTT unavailable on 16-bit-word targets")
        }

        /// Never called on 16-bit-word targets.
        pub fn prepared(&self) -> PreparedOperand<'_> {
            unreachable!("NTT unavailable on 16-bit-word targets")
        }
    }
}
mod simple;
pub(crate) mod toom_3;
mod toom_4;
mod toom_4_2;

/// FMA-NTT backend: exact modular arithmetic on `f64` lanes over two Proth
/// primes near `2^50`, processed eight lanes at a time with `wide::f64x8`.
/// Only built for 64-bit words and only with the `fma-ntt` feature.
#[cfg(all(
    feature = "fma-ntt",
    not(any(
        force_bits = "16",
        force_bits = "32",
        target_pointer_width = "16",
        target_pointer_width = "32"
    ))
))]
pub(crate) mod fma_ntt;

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
/// wrapper (karatsuba, toom-3, toom-4, chunked NTT) processes full chunks
/// through its own kernel and re-dispatches the tail through
/// [`add_signed_mul`], which can reach a different algorithm with a larger
/// scratch appetite than the top-level claim (e.g. a Toom-3 chunk tail
/// landing in the Toom-4x2 band). The chain's second argument strictly
/// decreases at every step (except for the tail of the schoolbook kernel's
/// own chunk loop, which is shorter than a chunk and so ends that loop), so
/// the recursion terminates.
fn memory_chain_budget(a: usize, b: usize) -> Layout {
    debug_assert!(a >= b);
    // The chunked FMA arm mirrors the dispatch, which claims ratio >= 3
    // shapes before the integer chunked NTT; its budget includes the tail
    // re-dispatch (the spectra stay alive while the tail runs).
    #[cfg(all(
        feature = "fma-ntt",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    if let Some(plan) = fma_ntt_candidate_chunked(a, b) {
        return fma_ntt::memory_requirement_chunked_plan(&plan, a, b);
    }
    #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
    if b >= threshold::ntt_asym_min()
        && a >= threshold::ntt_asym_ratio().saturating_mul(b)
        && ntt::fits(a, b)
    {
        // The chunked NTT budget is expressed over the full product and
        // covers its internal chunk pipelines and their tails.
        return ntt::memory_requirement_up_to(a + b, b);
    }
    #[cfg(any(force_bits = "16", target_pointer_width = "16"))]
    let _ = (a, b);
    // The FMA-NTT arm mirrors the dispatch: when a plan exists the backend
    // takes the shape, and its budget exists exactly then.
    #[cfg(all(
        feature = "fma-ntt",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    if let Some(plan) = fma_ntt_candidate(a, b) {
        return fma_ntt::memory_requirement_plan(&plan, a + b);
    }
    if b >= threshold::toom42_min() && b <= threshold::ntt() && toom_4_2::in_band(a, b) {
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
    } else if b <= threshold::ntt() {
        toom_4::memory_requirement_up_to(b)
    } else {
        // NTT path — only available on 64-bit word targets; its budget
        // covers the chunk pipelines and their tails.
        #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
        {
            if !ntt::fits(a, b) {
                return pieces_budget(a, b, ntt::MAX_OPERAND_LEN);
            }
            ntt::memory_requirement_up_to(a + b, b)
        }
        #[cfg(any(force_bits = "16", target_pointer_width = "16"))]
        {
            unreachable!("NTT unavailable on 16-bit targets");
        }
    };
    // The chunked NTT keeps its pipeline (transformed b-hat, twiddles)
    // alive while the tail re-dispatch runs, so the tail budget adds up.
    #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
    if b > threshold::ntt() {
        return chunk_tail_budget(a, b, ladder);
    }
    // The other chunked wrappers (karatsuba, toom-3, toom-4) run every
    // chunk and the tail re-dispatch sequentially over the same scratch,
    // so the tail needs max(own, tail), not the sum.
    chunk_tail_budget_max(a, b, ladder)
}

/// Budget of [`add_signed_mul_in_pieces`] for operands of `a >= b` words: the piece
/// products run sequentially over the same scratch.
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
fn pieces_budget(a: usize, b: usize, piece_len: usize) -> Layout {
    debug_assert!(a >= b && piece_len > 0);
    if b <= piece_len {
        // chunks of `piece_len` words of the long operand, then the tail, against `b`
        let chunk = if a >= piece_len {
            memory_chain_budget(piece_len, b)
        } else {
            memory::zero_layout()
        };
        let tail = a % piece_len;
        let tail = if tail == 0 {
            memory::zero_layout()
        } else {
            memory_chain_budget(tail.max(b), tail.min(b))
        };
        memory::max_layout(chunk, tail)
    } else {
        memory::max_layout(
            pieces_budget(a, piece_len, piece_len),
            memory_chain_budget(a, b - piece_len),
        )
    }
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
/// * transform-based shapes pay a budget that is monotone in their total, plus (when the
///   long operand is processed in chunks, i.e. it is at least 3 times the short one) the
///   budget of the tail `(b, a % b)`, whose total is below `2 * b <= total / 2`;
/// * shapes beyond the largest transform are split into pieces multiplied one after the
///   other ([`pieces_budget`]), each of which is again a shape within the caps.
pub(crate) fn memory_chain_budget_envelope(total_cap: usize, smaller_cap: usize) -> Layout {
    memory_chain_budget_envelope_inner(total_cap, smaller_cap, true)
}

/// [`memory_chain_budget_envelope`] with the chunked FMA arm suppressed.
///
/// Bounds shapes whose dispatch provably cannot re-enter the chunked FMA
/// backend: the chunked backend's own envelope needs this to bound its
/// nested tail re-dispatch without circular recursion (a nested chunked
/// tail is followed by another tail below the chunking ratio, so one
/// chunk-free level is exact — see
/// [`fma_ntt::memory_requirement_chunked_envelope`]). The other arms are
/// closed-form bounds without recursion, so the full ladder/band/transform
/// coverage stays in place.
pub(crate) fn memory_chain_budget_envelope_without_chunked(
    total_cap: usize,
    smaller_cap: usize,
) -> Layout {
    memory_chain_budget_envelope_inner(total_cap, smaller_cap, false)
}

fn memory_chain_budget_envelope_inner(
    total_cap: usize,
    smaller_cap: usize,
    include_chunked_fma: bool,
) -> Layout {
    let cap = smaller_cap.min(total_cap / 2);
    if cap == 0 {
        return memory::zero_layout();
    }

    // The ladder and the band only take smaller sides up to the transform threshold.
    let direct_cap = cap.min(threshold::ntt());
    let mut best = ladder_budget(direct_cap);
    if direct_cap >= threshold::toom42_min() {
        let band_total = total_cap.min(direct_cap.saturating_mul(7) / 2);
        best = memory::max_layout(best, band_budget_envelope(band_total));
    }

    #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
    {
        let asym_reachable = cap >= threshold::ntt_asym_min()
            && total_cap / (threshold::ntt_asym_ratio().saturating_add(1))
                >= threshold::ntt_asym_min();
        if cap > threshold::ntt() || asym_reachable {
            let mut transform = ntt::memory_requirement_up_to(total_cap, cap);
            let chunked_cap = cap.min(total_cap / (ntt::CHUNKING_RATIO + 1));
            if chunked_cap > threshold::ntt() {
                // Every shape in the nested call has a total below twice
                // its smaller side, so the chunked backends (which need a
                // 3:1 ratio) are unreachable there and the chunk-free
                // variant is exact — and it keeps the chunked FMA
                // envelope's own tail bound from recursing back into this
                // arm with an unshrunk cap.
                transform = memory::add_layout(
                    transform,
                    memory_chain_budget_envelope_without_chunked(2 * chunked_cap, chunked_cap),
                );
            }
            best = memory::max_layout(best, transform);
        }
    }
    // Any balanced shape within the caps whose smaller side reaches the
    // (runtime-tunable) FMA-NTT threshold can be routed to the backend,
    // including the chunk-loop tails re-dispatched by the other wrappers.
    // Its budget bound is monotone in the total cap, so it dominates every
    // such outcome; below the threshold the backend is unreachable.
    #[cfg(all(
        feature = "fma-ntt",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    if cap >= threshold::fma_ntt_mul() {
        best = memory::max_layout(best, fma_ntt::memory_requirement_envelope(total_cap));
    }
    // Chunked shapes are top-level-only and chain-budgeted, but division
    // and GCD recursions can reach them through envelopes too.
    #[cfg(all(
        feature = "fma-ntt",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    if include_chunked_fma && cap >= threshold::fma_ntt_chunked() {
        best =
            memory::max_layout(best, fma_ntt::memory_requirement_chunked_envelope(total_cap, cap));
    }
    best
}

/// Budget for the tail re-dispatch of the chunked NTT over `a` in chunks
/// of `2*b`: the tail re-enters the dispatcher while the persistent
/// pipeline is still allocated, so its budget adds to the pipeline's.
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
fn chunk_tail_budget(a: usize, b: usize, own: Layout) -> Layout {
    let tail = a % b;
    // Without chunking the operands go through a single convolution: there is no tail.
    if tail == 0 || !ntt::is_chunked(a, b) {
        return own;
    }
    let tail_layout = memory_chain_budget(b, tail);
    memory::add_layout(own, tail_layout)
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
    mut a: &'a [Word],
    mut b: &'a [Word],
    memory: &mut Memory,
) -> SignedWord {
    debug_assert!(c.len() == a.len() + b.len());

    if a.len() < b.len() {
        mem::swap(&mut a, &mut b);
    }

    // Heavily unbalanced products (ratio >= 3): the chunked FMA pipeline
    // reuses the short operand's spectra across the long operand's chunks,
    // with the transform length and chunk size chosen jointly. It claims
    // the shape before the integer chunked NTT (its adaptive plan measured
    // faster end to end inside the enabled window); with the backend
    // disabled (default threshold) or no feasible plan, the integer NTT
    // takes the shape below.
    #[cfg(all(
        feature = "fma-ntt",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    if let Some(plan) = fma_ntt_candidate_chunked(a.len(), b.len()) {
        return fma_ntt::add_signed_product_chunked(c, sign, a, b, &plan, memory);
    }

    // Heavily unbalanced: transform the smaller operand once and reuse its
    // spectrum across chunks of the larger one.
    #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
    if b.len() >= threshold::ntt_asym_min()
        && a.len() >= threshold::ntt_asym_ratio().saturating_mul(b.len())
        && ntt::fits(a.len(), b.len())
    {
        return ntt::add_signed_mul(c, sign, a, b, memory);
    }
    #[cfg(any(force_bits = "16", target_pointer_width = "16"))]
    let _ = (&a, &b);

    // Balanced products above the FMA-NTT threshold: the dual-prime f64
    // backend (feature `fma-ntt`, 64-bit words) replaces the Toom-4x2 band
    // and the Toom-4/NTT tiers in its measured range. An infeasible plan
    // falls through to the ladder below.
    #[cfg(all(
        feature = "fma-ntt",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    if let Some(plan) = fma_ntt_candidate(a.len(), b.len()) {
        return fma_ntt::add_signed_product(c, sign, a, b, &plan, memory);
    }

    if b.len() >= threshold::toom42_min()
        && b.len() <= threshold::ntt()
        && toom_4_2::in_band(a.len(), b.len())
    {
        toom_4_2::add_signed_mul(c, sign, a, b, memory)
    } else if b.len() <= threshold::simple() {
        simple::add_signed_mul(c, sign, a, b, memory)
    } else if b.len() <= threshold::karatsuba() {
        karatsuba::add_signed_mul(c, sign, a, b, memory)
    } else if b.len() <= threshold::toom4() {
        toom_3::add_signed_mul(c, sign, a, b, memory)
    } else if b.len() <= threshold::ntt() {
        toom_4::add_signed_mul(c, sign, a, b, memory)
    } else {
        #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
        {
            if ntt::fits(a.len(), b.len()) {
                ntt::add_signed_mul(c, sign, a, b, memory)
            } else {
                add_signed_mul_in_pieces(c, sign, a, b, ntt::MAX_OPERAND_LEN, memory)
            }
        }
        #[cfg(any(force_bits = "16", target_pointer_width = "16"))]
        {
            let _ = (c, sign, a, b, memory);
            unreachable!("NTT unavailable on 16-bit targets");
        }
    }
}

/// c += sign * a * b for `a.len() >= b.len()`, as a sum of products of pieces of at
/// most `piece_len` words of each operand.
///
/// This is how operands beyond the largest transform ([`ntt::MAX_OPERAND_LEN`]) are
/// multiplied: the long operand is cut into chunks of `piece_len` words, and so is the
/// short one when it is longer than that. Every piece product goes back through
/// [`add_signed_mul`]. The scratch space is given by [`pieces_budget`].
///
/// Returns carry.
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
#[must_use]
fn add_signed_mul_in_pieces(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    piece_len: usize,
    memory: &mut Memory,
) -> SignedWord {
    debug_assert!(a.len() >= b.len() && c.len() == a.len() + b.len() && piece_len > 0);

    if b.len() <= piece_len {
        // (a closure, as the dispatcher ties the lifetimes of its two operands together)
        #[allow(clippy::redundant_closure)]
        return helpers::add_signed_mul_split_into_chunks(
            c,
            sign,
            a,
            b,
            piece_len,
            memory,
            |c, sign, a, b, memory| add_signed_mul(c, sign, a, b, memory),
        );
    }

    // c += a * b_lo, then c += a * b_hi * Word^piece_len
    let (b_lo, b_hi) = b.split_at(piece_len);
    let mid = a.len() + piece_len;
    let carry = add_signed_mul_in_pieces(&mut c[..mid], sign, a, b_lo, piece_len, memory);
    let carry = crate::add::add_signed_word_in_place(&mut c[mid..], carry);
    carry + add_signed_mul(&mut c[piece_len..], sign, a, b_hi, memory)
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
    let n = a.len();
    debug_assert!(b.len() == n && c.len() == 2 * n);

    if n <= threshold::simple() {
        simple::add_signed_mul_same_len(c, sign, a, b, memory)
    } else if n <= threshold::karatsuba() {
        karatsuba::add_signed_mul_same_len(c, sign, a, b, memory)
    } else if n <= threshold::toom4() {
        toom_3::add_signed_mul_same_len(c, sign, a, b, memory)
    } else {
        // FMA-NTT candidate before the Toom-4/NTT tiers (equal-length
        // operands sit below the Toom-4x2 band, so only the balanced
        // utilization window applies). Only compiled with the `fma-ntt`
        // feature on 64-bit words; a rejected plan falls through to the
        // ladder below.
        #[cfg(all(
            feature = "fma-ntt",
            not(any(
                force_bits = "16",
                force_bits = "32",
                target_pointer_width = "16",
                target_pointer_width = "32"
            ))
        ))]
        if n >= threshold::fma_ntt_balanced() {
            if let Some(plan) =
                fma_ntt::plan(n, n, fma_ntt::Op::Mul).filter(fma_ntt::Plan::utilized)
            {
                return fma_ntt::add_signed_product(c, sign, a, b, &plan, memory);
            }
        }
        if n <= threshold::ntt() {
            toom_4::add_signed_mul_same_len(c, sign, a, b, memory)
        } else {
            #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
            {
                if ntt::fits(n, n) {
                    ntt::add_signed_mul_same_len(c, sign, a, b, memory)
                } else {
                    add_signed_mul_in_pieces(c, sign, a, b, ntt::MAX_OPERAND_LEN, memory)
                }
            }
            #[cfg(any(force_bits = "16", target_pointer_width = "16"))]
            {
                let _ = (c, sign, a, b, memory);
                unreachable!("NTT unavailable on 16-bit targets");
            }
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

    /// The chunked-NTT asymmetric entry must agree with the chunked Toom-4
    /// path it replaces, at a shape that exercises the new dispatch gate.
    #[test]
    #[cfg(all(
        feature = "std",
        not(any(force_bits = "16", target_pointer_width = "16"))
    ))]
    fn ntt_asym_entry_matches_toom4_chunks() {
        let ys = threshold::ntt_asym_min();
        let xs = threshold::ntt_asym_ratio() * ys;
        let a: Vec<Word> = (0..xs)
            .map(|i| (i as Word + 1).wrapping_mul(0x9E3779B97F4A7C15u64 as Word))
            .collect();
        let b: Vec<Word> = (0..ys)
            .map(|i| (i as Word + 1).wrapping_mul(0xC6A4A7935BD1E995u64 as Word))
            .collect();
        let mut c_ntt = vec![0 as Word; xs + ys];
        let mut c_toom = vec![0 as Word; xs + ys];
        let l_ntt = ntt::memory_requirement_up_to(xs + ys, ys);
        let l_toom = toom_4::memory_requirement_up_to(ys);
        let layout = if l_ntt.size() > l_toom.size() {
            l_ntt
        } else {
            l_toom
        };
        {
            let mut alloc = crate::memory::MemoryAllocation::new(layout);
            let mut mem = alloc.memory();
            let _c = add_signed_mul(&mut c_ntt, Positive, &a, &b, &mut mem);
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
        assert_eq!(&c_ntt[..], &c_toom[..]);
    }

    /// Compare the chunked NTT path against chunked Toom-4 for heavily
    /// unbalanced operands, to tune [`THRESHOLD_NTT_ASYM_MIN`]. Run with:
    ///   cargo test -p dashu-int --features tuning --release \
    ///     -- mul::threshold_tests::crossover_ntt_asym --ignored --nocapture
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
    fn crossover_ntt_asym() {
        use std::time::Instant;

        let sizes: &[(usize, usize)] = &[
            (12288, 2048),
            (12288, 3072),
            (16384, 4096),
            (24576, 4096),
            (32768, 4096),
            (65536, 4096),
        ];

        println!(
            "{:>11} {:>16} {:>14} {:>10}",
            "xs_x_ys", "chunked-toom4(µs)", "ntt-chunked(µs)", "ratio"
        );
        println!("{}", "-".repeat(56));

        for &(xs, ys) in sizes {
            let a: Vec<Word> = (0..xs)
                .map(|i| (i as Word + 1).wrapping_mul(0x9E3779B97F4A7C15u64 as Word))
                .collect();
            let b: Vec<Word> = (0..ys)
                .map(|i| (i as Word + 1).wrapping_mul(0xC6A4A7935BD1E995u64 as Word))
                .collect();
            let mut c0 = vec![0 as Word; xs + ys];
            let mut c1 = vec![0 as Word; xs + ys];
            let l_t = toom_4::memory_requirement_up_to(ys);
            let l_n = ntt::memory_requirement_up_to(xs + ys, ys);
            let layout = if l_t.size() > l_n.size() { l_t } else { l_n };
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
            let t_ntt = time(&mut |mem| {
                c1.fill(0);
                let _c = ntt::add_signed_mul(&mut c1, Positive, &a, &b, mem);
            });

            assert_eq!(&c0[..], &c1[..], "mismatch at {xs}x{ys}");
            println!(
                "{:>11} {:>16.1} {:>14.1} {:>9.2}x",
                format!("{}x{}", xs, ys),
                t_toom,
                t_ntt,
                t_ntt / t_toom
            );
        }
    }

    /// Compare NTT against toom-3 at various word counts to find [`THRESHOLD_NTT`].
    ///
    /// Run with (set a huge NTT threshold to keep toom-3 pure):
    /// ```sh
    /// DASHU_THRESHOLD_NTT_MUL=99999999 cargo test -p dashu-int --features tuning --release \
    ///   -- mul::threshold_tests::crossover_ntt --ignored --nocapture
    /// ```
    ///
    /// The output is a table: words, b_pack, N, toom-3 time, NTT time, ratio.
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
    fn crossover_ntt() {
        use std::time::Instant;

        let sizes: &[usize] = &[
            1_000, 2_000, 3_000, 4_000, 5_000, 6_000, 7_000, 8_000, 9_000, 10_000, 20_000, 40_000,
            80_000,
        ];

        println!(
            "{:>10} {:>4} {:>8} {:>12} {:>12} {:>10}",
            "words", "bp", "N", "toom-3(ms)", "ntt(ms)", "ratio"
        );
        println!("{}", "-".repeat(68));

        for &n in sizes {
            let a: Vec<Word> = (0..n)
                .map(|i| (i as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15))
                .collect();
            let b: Vec<Word> = (0..n)
                .map(|i| (i as u64 + 1).wrapping_mul(0xC6A4A7935BD1E995))
                .collect();
            let mut c_toom = vec![0u64; 2 * n];
            let mut c_ntt = vec![0u64; 2 * n];

            let layout_ntt = super::ntt::memory_requirement_up_to(2 * n, n);
            let layout_toom = super::toom_3::memory_requirement_up_to(n);
            let layout = if layout_ntt.size() > layout_toom.size() {
                layout_ntt
            } else {
                layout_toom
            };
            let warmup = 2;
            let iters = 5;

            // toom-3 (may use NTT internally depending on DASHU_THRESHOLD_NTT_MUL)
            let t_toom = {
                let mut best = f64::MAX;
                for _ in 0..warmup {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    c_toom.fill(0);
                    let _ = super::toom_3::add_signed_mul(&mut c_toom, Positive, &a, &b, &mut mem);
                }
                for _ in 0..iters {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    c_toom.fill(0);
                    let start = Instant::now();
                    let _ = super::toom_3::add_signed_mul(&mut c_toom, Positive, &a, &b, &mut mem);
                    let elapsed = start.elapsed().as_secs_f64() * 1000.0;
                    if elapsed < best {
                        best = elapsed;
                    }
                }
                best
            };

            // NTT (via public entry, bypasses dispatch)
            let t_ntt = {
                let mut best = f64::MAX;
                for _ in 0..warmup {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    c_ntt.fill(0);
                    let _ = super::ntt::add_signed_mul(&mut c_ntt, Positive, &a, &b, &mut mem);
                }
                for _ in 0..iters {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    c_ntt.fill(0);
                    let start = Instant::now();
                    let _ = super::ntt::add_signed_mul(&mut c_ntt, Positive, &a, &b, &mut mem);
                    let elapsed = start.elapsed().as_secs_f64() * 1000.0;
                    if elapsed < best {
                        best = elapsed;
                    }
                }
                best
            };

            assert_eq!(&c_ntt[..], &c_toom[..], "mismatch at n={n}");

            let (b_pack, nn, _k_eff) = super::ntt::select_params(n, n);
            println!(
                "{:>10} {:>4} {:>8} {:>12.3} {:>12.3} {:>9.2}x",
                n,
                b_pack,
                nn,
                t_toom,
                t_ntt,
                t_ntt / t_toom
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
        // Larger sizes (through the Toom-4 and transform ranges): sampled shapes within
        // the caps, including the operands-at-most-n-words square used by the modular
        // multiplications.
        // (there is no transform-based multiplication with 16-bit words)
        let ntt = threshold::ntt().min(4000);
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
            2 * ntt + 100,
            4 * ntt,
            4 * ntt + 8,
            5 * ntt + 3,
            8 * ntt + 9,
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

    /// Operands beyond the largest transform are multiplied piecewise. The real piece
    /// length is out of reach of a unit test, so the splitting (and its scratch budget)
    /// is exercised with short pieces.
    #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
    #[test]
    fn test_mul_in_pieces() {
        let shapes = [
            (1, 1),
            (5, 5),
            (6, 5),
            (7, 3),
            (16, 16),
            (17, 16),
            (33, 32),
            (40, 7),
            (64, 64),
            (65, 64),
            (100, 37),
            (131, 130),
            (300, 150),
        ];
        for piece_len in [1, 2, 5, 16, 33, 64, 1000] {
            for (la, lb) in shapes {
                // all ones (the longest carry chains) and an irregular pattern
                for (seed, step) in [(Word::MAX, 0), (0x9e37 as Word, 0x79b9 as Word)] {
                    let fill = |len: usize, mult: Word| -> Vec<Word> {
                        (0..len)
                            .map(|i| {
                                seed.wrapping_add(step.wrapping_mul(mult.wrapping_mul(i as Word)))
                            })
                            .collect()
                    };
                    let (a, b) = (fill(la, 3), fill(lb, 7));
                    for sign in [Positive, crate::Sign::Negative] {
                        let mut expected = fill(la + lb, 11);
                        let mut c = expected.clone();

                        let mut allocation =
                            crate::memory::MemoryAllocation::new(memory_chain_budget(la, lb));
                        let expected_carry =
                            add_signed_mul(&mut expected, sign, &a, &b, &mut allocation.memory());

                        let mut allocation =
                            crate::memory::MemoryAllocation::new(pieces_budget(la, lb, piece_len));
                        let carry = add_signed_mul_in_pieces(
                            &mut c,
                            sign,
                            &a,
                            &b,
                            piece_len,
                            &mut allocation.memory(),
                        );
                        assert_eq!(
                            (carry, c),
                            (expected_carry, expected),
                            "la={la} lb={lb} piece_len={piece_len}"
                        );
                    }
                }
            }
        }
    }

    #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
    #[test]
    fn test_transform_capacity() {
        use crate::arch::ntt::MAX_LOG_N;

        // the pieces of an oversized product always fit a single convolution
        let max = ntt::MAX_OPERAND_LEN;
        assert!(ntt::fits(max, max));
        assert!(ntt::fits(max, 1));
        assert!(ntt::fits(max, max / 3));
        if MAX_LOG_N < usize::BITS - 2 {
            // one coefficient more than the largest transform (operands of 33554433
            // words each with 32-bit words) does not fit, and neither does a chunked
            // convolution above a third of the largest transform
            assert!(ntt::fits(max + 1, max));
            assert!(!ntt::fits(max + 2, max));
            assert!(!ntt::fits(max + 1, max + 1));
            assert!(ntt::fits(8 * max, max / 2));
            assert!(!ntt::fits(8 * max, max));
            assert!(!ntt::fits(3 * max, max * 3 / 4));
        }
        if Word::BITS == 32 && usize::BITS == 64 {
            // such a product is budgeted piecewise (the scratch of the largest transform
            // is only addressable with 32-bit words on a 64-bit host)
            assert_eq!(
                memory_chain_budget(max + 1, max + 1).size(),
                pieces_budget(max + 1, max + 1, max).size()
            );
        }
    }
}
