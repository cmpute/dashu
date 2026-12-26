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

/// The FMA-NTT is the transform tier's engine on this target: multiplication
/// routes through its pipelines and never through the SS FFT, while the
/// division module's wrapped block products still may (each block-engine
/// constructor picks the product mode its geometry measures faster).
#[allow(dead_code)] // false on most targets, where the SS FFT is the tier's
pub(crate) const FMA_NTT_TIER: bool = cfg!(all(
    feature = "fma-ntt",
    any(target_feature = "fma", all(target_arch = "aarch64", target_feature = "neon")),
    not(any(
        force_bits = "16",
        force_bits = "32",
        target_pointer_width = "16",
        target_pointer_width = "32"
    ))
));

/// Smaller operand length at or above which products go to the transform
/// tier's SS engine (on targets where the SS FFT is the tier's engine):
/// balanced shapes in one transform, heavily unbalanced ones chunked
/// against the short operand's prepared spectrum. Calibrated against the
/// Toom-4 ladder (the `crossover_ss` and `crossover_ss_sqr` benches). On
/// targets with the FMA-NTT engine the SS engine is compiled out and the
/// value is never reached: the tier follows the FMA windows there, and the
/// Toom-4x2 band has an edge of its own (`THRESHOLD_TOOM42_MAX_DEFAULT`).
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
const THRESHOLD_SS_NTT_DEFAULT: usize = 2_500;
/// `usize::MAX` on 16-bit word targets (the engine is compiled out there)
/// and on the FMA-NTT's targets (the engine compiles for the division
/// module's wrapped products, but the transform tier never routes to it) —
/// no multiplication gate ever engages it.
#[cfg(any(
    force_bits = "16",
    target_pointer_width = "16",
    all(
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
    )
))]
const THRESHOLD_SS_NTT_DEFAULT: usize = usize::MAX;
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
const_assert!(THRESHOLD_SS_NTT_DEFAULT > THRESHOLD_TOOM4_MUL_DEFAULT);

/// The Toom-4x2 band's upper edge on the FMA-NTT's targets, where the
/// transform tier has no threshold of its own: band shapes (1.5:1 up to
/// 2.5:1) past it belong to the FMA-NTT or, where its windows reject them,
/// to the chunked Toom-4 ladder. (On the SS FFT's targets the SS threshold
/// is the edge, and on 16-bit words the band is unbounded.)
#[cfg(all(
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
))]
const THRESHOLD_TOOM42_MAX_DEFAULT: usize = 4_000;
#[cfg(all(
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
))]
const_assert!(THRESHOLD_TOOM42_MAX_DEFAULT > THRESHOLD_TOOM4_MUL_DEFAULT);

/// Smaller operand length at or above which products above the Toom-4x2
/// band (2.5:1 to just under 3:1) go to the FMA-NTT backend instead of the
/// chunked Toom-4 tier (within the utilization window of
/// `fma_ntt::Plan::utilized`). The value is the smallest confirmed winning
/// shape on
/// Apple M1 (NEON, native codegen, 700x2099 words: 37% faster end to end
/// than the chunked Toom-4 tier it replaces).
// Defined on every target: the thresholds are plain constants, and they
// are unused where the FMA-NTT backend is compiled out (no fused fma),
// which the thresholds themselves never mind.
#[allow(dead_code)]
const THRESHOLD_FMA_NTT_MUL_DEFAULT: usize = 700;

/// Smaller operand length at or above which balanced products (ratio at or
/// below 1.5:1) go to the FMA-NTT backend instead of the Toom-4 ladder,
/// and above which band products route even with a low-utilization
/// transform (see the FMA windows in `transform`). Below this size the ladder
/// measured faster even inside the near-full transform windows (1024 words
/// at 5/8 utilization: 11% slower); the smallest admitted balanced shape
/// (1340 words) measured 34% faster.
// Defined on every target: the thresholds are plain constants, and they
// are unused where the FMA-NTT backend is compiled out (no fused fma),
// which the thresholds themselves never mind.
#[allow(dead_code)]
const THRESHOLD_FMA_NTT_BALANCED_DEFAULT: usize = 1_300;

/// Smaller operand length at or above which heavily unbalanced products
/// (ratio >= 3, the chunking territory) go to the chunked FMA-NTT
/// pipeline instead of the chunked Toom-4 ladder.
/// Compiled only with the `fma-ntt` feature on 64-bit words. The value is
/// the smallest short side with a measured end-to-end win (1000 words at
/// 3:1: 29% faster than the chunked Toom-4 tier it replaced).
// Defined on every target: the thresholds are plain constants, and they
// are unused where the FMA-NTT backend is compiled out (no fused fma),
// which the thresholds themselves never mind.
#[allow(dead_code)]
const THRESHOLD_FMA_NTT_CHUNKED_DEFAULT: usize = 1000;

/// Smaller operand length at or above which the three-prime whole-word
/// window may consider a balanced product (the window itself only fires
/// where the two-prime planner declines the shape — see the three-prime
/// window in `transform`). The value sits just below the two-prime
/// capacity boundary (~11008 words at the widest 43-bit digits), where
/// the measured window begins; the other predicate conditions do the
/// precise shaping.
// Defined on every target: the thresholds are plain constants, and they
// are unused where the FMA-NTT backend is compiled out (no fused fma),
// which the thresholds themselves never mind.
#[allow(dead_code)]
const THRESHOLD_FMA_NTT_THREE_PRIME_DEFAULT: usize = 11_000;

/// Smaller operand length at or above which the four-prime whole-slice
/// pipeline (`b = 92`, `k = 4`) joins the candidate table. The cost model
/// only routes it where its transform length halves against the other
/// pipelines (the bands past their length doublings — measured from
/// 16385^2 words up); this floor merely keeps its heavier CRT tail out of
/// the small shapes where the fixed per-digit costs dominate.
const THRESHOLD_FMA_NTT_FOUR_PRIME_DEFAULT: usize = 16_000;

/// Smaller operand length at or above which the eight-prime 192-bit pipeline
/// (`b = 192`, `k = 8`) may take a product: nearly balanced shapes through
/// its own window, heavily unbalanced ones as a candidate of the chunked
/// window (see the FMA windows in `transform`). Inside the windows the cost
/// model decides against the other pipelines; this floor only faces the
/// kernels the shape otherwise gets — the Toom-4 ladder, the Toom-4x2 band,
/// the chunked Toom-4 tier — where the pipeline's eight fixed per-digit
/// costs dominate.
///
/// The value is the smallest measured winning shape (Ryzen 5 7535U, AVX2,
/// native codegen, fused small-stage kernels): at an 800-word smaller
/// operand the balanced pipeline is 9.5% faster than the Toom-4 ladder and
/// the chunked one (2400 x 800 up to 4800 x 800) 46-55% faster than the
/// chunked Toom-4 tier; a 600-word square measured a tie (-2%) and a
/// 400-word square a 28% loss.
const THRESHOLD_FMA_NTT_EIGHT_PRIME_DEFAULT: usize = 800;

/// Smaller operand length at or above which the eight-prime 192-bit pipeline
/// may take a Toom-4x2 band shape (1.5:1 to 2.5:1, up to that kernel's
/// upper edge) in place of [`THRESHOLD_FMA_NTT_EIGHT_PRIME_DEFAULT`]: the
/// kernel it faces there is not the Toom-4 ladder but the Toom-4x2 kernel,
/// which the pipeline pulls away from sooner.
///
/// Measured on Ryzen 5 7535U (AVX2, native codegen, fused small-stage
/// kernels): 17 band shapes with a 600- to 750-word smaller side, ratios
/// 1.6:1 to 2.4:1, run 19-45% faster on the pipeline (1200x600: 26%,
/// 1800x750: 43%), where a 600-word square against the ladder is a tie.
/// Below, the outcome flips with the transform-length steps (at 500 words
/// 28% faster or level, at 300 words 12% slower), so the floor stays here.
const THRESHOLD_FMA_NTT_EIGHT_PRIME_BAND_DEFAULT: usize = 600;

/// Environment-variable overrides for multiplication thresholds.
///
/// When the `tuning` feature is active the user may set `DASHU_THRESHOLD_SIMPLE_MUL`,
/// `DASHU_THRESHOLD_KARATSUBA_MUL`, `DASHU_THRESHOLD_TOOM42_MIN`,
/// `DASHU_THRESHOLD_TOOM4_MUL`, `DASHU_THRESHOLD_SS_NTT` or, with the
/// `fma-ntt` feature, `DASHU_THRESHOLD_FMA_NTT_MUL`,
/// `DASHU_THRESHOLD_FMA_NTT_BALANCED`, `DASHU_THRESHOLD_FMA_NTT_CHUNKED`
/// `DASHU_THRESHOLD_FMA_NTT_THREE_PRIME`, `DASHU_THRESHOLD_FMA_NTT_FOUR_PRIME`,
/// `DASHU_THRESHOLD_FMA_NTT_EIGHT_PRIME` and
/// `DASHU_THRESHOLD_FMA_NTT_EIGHT_PRIME_BAND` (the squaring thresholds live
/// in `sqr::threshold`) to override the compile-time defaults.
///
/// A tuning value only selects between algorithms, it must never make a product
/// fail. Each value is therefore clamped to the range in which the kernel it
/// gates accepts every operand it is handed: a kernel is never entered below its
/// `MIN_LEN` (nor the schoolbook kernel above its `MAX_SMALLER_LEN`). The
/// exceptions taken unclamped are `fma_ntt_mul`, `fma_ntt_chunked`,
/// `fma_ntt_three_prime`, `fma_ntt_four_prime`, `fma_ntt_eight_prime` and
/// `fma_ntt_eight_prime_band`:
/// their uses gate the same value on both sides of
/// the dispatch/budget/envelope trio (the FMA envelope takes the minimum
/// across its windows), so an out-of-range value only skews the dispatch,
/// it cannot overflow or underflow a budget.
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
    /// transform tier's SS engine: balanced shapes in one transform,
    /// heavily unbalanced ones chunked against the short operand's prepared
    /// spectrum. Tunable via `DASHU_THRESHOLD_SS_NTT`; the value only
    /// selects between kernels, and the SS engine accepts every operand it
    /// is handed, so no clamping is needed beyond a floor for degenerate
    /// sizes. The value is also the Toom-4x2 band's upper edge. On 16-bit
    /// words and on the FMA-NTT's targets the engine is compiled out and
    /// the value reads `usize::MAX`, so no gate engages it.
    #[inline]
    pub fn ss() -> usize {
        // Nothing to tune where the engine is compiled out; elsewhere read
        // on 64-bit words only, where the calibration benches run.
        #[cfg(all(
            feature = "tuning",
            not(any(
                force_bits = "16",
                force_bits = "32",
                target_pointer_width = "16",
                target_pointer_width = "32"
            )),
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
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_SS_NTT") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(16);
                }
            }
        }
        super::THRESHOLD_SS_NTT_DEFAULT
    }
    /// The Toom-4x2 band's upper edge, for the smaller operand: band shapes
    /// with a shorter smaller operand are the kernel's, longer ones are not.
    /// Where the SS FFT is the transform tier's engine the edge is its
    /// threshold (the tier decides first, so the band only ever sees what
    /// it leaves); on the FMA-NTT's targets, where the three- and four-prime
    /// windows reject band shapes at any length (the two-prime window takes
    /// them from its balanced floor, the eight-prime one from its own, and
    /// the tier decides first just the same), it is the fixed
    /// `THRESHOLD_TOOM42_MAX_DEFAULT`; on 16-bit words there is no
    /// transform tier, and the edge (never reached) is `usize::MAX`.
    #[inline]
    pub fn toom42_max() -> usize {
        #[cfg(all(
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
        ))]
        let edge = super::THRESHOLD_TOOM42_MAX_DEFAULT;
        #[cfg(not(all(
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
        )))]
        let edge = ss();
        edge
    }
    /// Forced transform parameters for the SS engine, as `(log2 K, j)` with
    /// the residue width a multiple `j` of the transform length (in words
    /// per 64 bits): `DASHU_SS_FORCE=9,17` pins a 512-point transform over
    /// 136-word residues regardless of what the planner would pick. Tuning
    /// aid only; it matters on the SS engine's targets.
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
    /// FMA-NTT backend dispatch threshold for products above the Toom-4x2
    /// band. Unlike the other thresholds this carries no clamp: a plan
    /// rejection
    /// falls through to the ladder, so any value only skews the dispatch.
    // unused where the FMA-NTT backend is compiled out (no fused fma)
    #[allow(dead_code)]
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
    /// Clamped to at least the default: the Toom ladders' closed-form
    /// child budgets (in the envelope and the Toom-4x2 band) do not model
    /// an FMA child, so a tuned value may only raise the floor, never
    /// lower it.
    // unused where the FMA-NTT backend is compiled out (no fused fma)
    #[allow(dead_code)]
    #[inline]
    pub fn fma_ntt_balanced() -> usize {
        let floor = super::THRESHOLD_FMA_NTT_BALANCED_DEFAULT;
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
    /// FMA-NTT four-prime dispatch floor for the whole-slice pipeline
    /// (`b = 92`): like [`fma_ntt_mul`], any value only skews the dispatch
    /// (the cost model decides among the admitted pipelines).
    // unused where the FMA-NTT backend is compiled out (no fused fma)
    #[allow(dead_code)]
    #[inline]
    pub fn fma_ntt_four_prime() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_FMA_NTT_FOUR_PRIME") {
                if let Ok(v) = s.parse::<usize>() {
                    return v;
                }
            }
        }
        super::THRESHOLD_FMA_NTT_FOUR_PRIME_DEFAULT
    }
    /// FMA-NTT eight-prime dispatch floor for the 192-bit pipeline
    /// (`b = 192`): like [`fma_ntt_four_prime`], any value only skews the
    /// dispatch (the cost model decides against the other pipelines).
    // unused where the FMA-NTT backend is compiled out (no fused fma)
    #[allow(dead_code)]
    #[inline]
    pub fn fma_ntt_eight_prime() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_FMA_NTT_EIGHT_PRIME") {
                if let Ok(v) = s.parse::<usize>() {
                    return v;
                }
            }
        }
        super::THRESHOLD_FMA_NTT_EIGHT_PRIME_DEFAULT
    }
    /// FMA-NTT eight-prime floor for the Toom-4x2 band shapes (in place of
    /// [`fma_ntt_eight_prime`]): like it, any value only skews the dispatch.
    // unused where the FMA-NTT backend is compiled out (no fused fma)
    #[allow(dead_code)]
    #[inline]
    pub fn fma_ntt_eight_prime_band() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_FMA_NTT_EIGHT_PRIME_BAND") {
                if let Ok(v) = s.parse::<usize>() {
                    return v;
                }
            }
        }
        super::THRESHOLD_FMA_NTT_EIGHT_PRIME_BAND_DEFAULT
    }
    /// FMA-NTT chunked dispatch threshold for the smaller operand of
    /// heavily unbalanced products. Only compiled with the `fma-ntt`
    /// feature on 64-bit words. Like [`fma_ntt_mul`], any value only
    /// skews the dispatch (chunked products are top-level, their budgets
    /// the chain models exactly).
    // unused where the FMA-NTT backend is compiled out (no fused fma)
    #[allow(dead_code)]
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

    // unused where the FMA-NTT backend is compiled out (no fused fma)
    #[allow(dead_code)]
    #[inline]
    pub fn fma_ntt_three_prime() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_FMA_NTT_THREE_PRIME") {
                if let Ok(v) = s.parse::<usize>() {
                    return v;
                }
            }
        }
        super::THRESHOLD_FMA_NTT_THREE_PRIME_DEFAULT
    }
}

#[cfg(all(
    test,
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
))]
mod fma_ntt_dispatch_tests {
    use super::*;

    /// The exact budget chain must route exactly like the dispatcher:
    /// routed shapes get the engine's budget, rejected shapes keep the
    /// plain chain.
    #[test]
    fn test_budget_chain_matches_dispatch() {
        // routed: the chain must cover the engine's budget
        let plan = transform::candidate(2800, 2800, transform::Op::Mul).expect("measured window");
        let layout = memory_chain_budget(2800, 2800);
        assert!(
            layout.size()
                >= transform::memory_requirement(&plan, 2800, 2800, transform::Op::Mul).size()
        );
        // rejected: the chain is whatever the ladder needs (no engine arm)
        let layout = memory_chain_budget(1400, 1400);
        assert!(layout.size() > 0);
    }
}

/// FMA-NTT backend: exact modular arithmetic on `f64` lanes over two Proth
/// primes near `2^50`, processed eight lanes at a time with `wide::f64x8`.
/// Only built for 64-bit words and only with the `fma-ntt` feature.
#[cfg(all(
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
))]
pub(crate) mod fma_ntt;
mod helpers;
mod karatsuba;
mod simple;

#[cfg(feature = "tuning")]
pub(crate) use simple::tuning as simple_tuning;
/// Schönhage–Strassen integer-FFT backend: the transform butterflies are
/// shift/add/sub only (no multiplications), and its pointwise products run on
/// the kernels below it. The transform tier's engine on targets without the
/// FMA-NTT (see `transform`); compiled out on 16-bit words, where no
/// spectrum of a product worth a transform fits the address space. (On the
/// FMA-NTT's targets the engine still compiles — the division module's
/// wrapped block products run on it — while the transform tier's
/// `usize::MAX` threshold keeps every multiplication away from it.)
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
pub(crate) mod ss;
pub(crate) mod toom_3;
mod toom_4;
mod toom_4_2;

/// Stub for the targets where the SS FFT is compiled out — 16-bit words,
/// where no spectrum of a product worth a transform fits the address space:
/// no operand is ever prepared ([`packs`](ss::packs) is always false), no
/// wrapped product exists, but the plumbing through the windowed kernels,
/// the block division and the transform tier still type-checks.
#[cfg(any(force_bits = "16", target_pointer_width = "16"))]
pub(crate) mod ss {
    #![allow(dead_code)] // the stub exists only so the plumbing type-checks

    use crate::{
        arch::word::{SignedWord, Word},
        memory::Memory,
        Sign,
    };
    use alloc::alloc::Layout;
    use core::marker::PhantomData;

    /// The engine is compiled out: no operand is ever prepared.
    pub fn packs(_n: usize) -> bool {
        false
    }

    /// Never called where the SS FFT is compiled out.
    pub fn memory_requirement_prepared(_a_len: usize, _b_len: usize) -> Layout {
        unreachable!("the SS FFT is compiled out on this target")
    }

    // The transform tier's SS arms (`transform`) compile against this stub
    // wherever the tier itself does; the SS threshold reads `usize::MAX`
    // there, so no product is ever planned for the engine.

    /// Never called where the SS FFT is compiled out.
    pub fn add_signed_mul(
        _c: &mut [Word],
        _sign: Sign,
        _a: &[Word],
        _b: &[Word],
        _memory: &mut Memory<'_>,
    ) -> SignedWord {
        unreachable!("the SS FFT is compiled out on this target")
    }

    /// Never called where the SS FFT is compiled out.
    pub fn add_signed_mul_chunked(
        _c: &mut [Word],
        _sign: Sign,
        _a: &[Word],
        _b: &[Word],
        _memory: &mut Memory<'_>,
    ) -> SignedWord {
        unreachable!("the SS FFT is compiled out on this target")
    }

    /// Never called where the SS FFT is compiled out.
    pub fn memory_requirement_exact(_a_len: usize, _b_len: usize) -> Layout {
        unreachable!("the SS FFT is compiled out on this target")
    }

    /// Never called where the SS FFT is compiled out.
    pub fn memory_requirement_sqr(_len: usize) -> Layout {
        unreachable!("the SS FFT is compiled out on this target")
    }

    /// Never called where the SS FFT is compiled out.
    pub fn memory_requirement_chunked(_a_len: usize, _b_len: usize) -> Layout {
        unreachable!("the SS FFT is compiled out on this target")
    }

    /// Never called where the SS FFT is compiled out. (The tier, whose
    /// operation type this takes, is not compiled on 16-bit words.)
    #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
    pub fn memory_requirement_up_to(_total_cap: usize, _op: super::transform::Op) -> Layout {
        unreachable!("the SS FFT is compiled out on this target")
    }

    /// No cyclic product can be planned on a 16-bit word target.
    #[derive(Clone, Copy, Debug)]
    pub(crate) enum WrappedPlan {}

    impl WrappedPlan {
        pub(crate) fn width(&self) -> usize {
            match *self {}
        }

        pub(crate) fn memory_requirement(&self) -> Layout {
            match *self {}
        }

        pub(crate) fn mul(
            &self,
            _out: &mut [Word],
            _a: &[Word],
            _b: &[Word],
            _memory: &mut Memory<'_>,
        ) {
            match *self {}
        }
    }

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

    /// Never called where the SS FFT is compiled out.
    pub fn add_signed_mul_with_prepared(
        _c: &mut [Word],
        _sign: Sign,
        _a: &[Word],
        _prepared: &PreparedOperand<'_>,
        _memory: &mut Memory<'_>,
    ) -> SignedWord {
        unreachable!("the SS FFT is compiled out on this target")
    }

    /// Never called where the SS FFT is compiled out.
    pub fn add_signed_mul_same_len_with_prepared(
        _c: &mut [Word],
        _sign: Sign,
        _a: &[Word],
        _prepared: &PreparedOperand<'_>,
        _memory: &mut Memory<'_>,
    ) -> SignedWord {
        unreachable!("the SS FFT is compiled out on this target")
    }

    /// Placeholder packed operand; never constructed.
    #[derive(Clone, Debug)]
    pub struct PackedOperand {
        _marker: PhantomData<()>,
    }

    impl PackedOperand {
        /// Never called where the SS FFT is compiled out.
        pub fn pack(_a_len: usize, _b: &[Word]) -> Self {
            unreachable!("the SS FFT is compiled out on this target")
        }

        /// Never called where the SS FFT is compiled out.
        pub fn prepared(&self) -> PreparedOperand<'_> {
            unreachable!("the SS FFT is compiled out on this target")
        }
    }
}
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
pub(crate) mod transform;

pub use simple::{
    add_mul_dword_same_len_in_place, add_mul_qword_same_len_in_place, add_mul_word_in_place,
    add_mul_word_same_len_in_place, sub_mul_dword_same_len_in_place,
    sub_mul_word_same_len_in_place,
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
    memory_chain_budget_with(a, b, true)
}

/// [`memory_chain_budget`] with the transform tier barred from the top-level
/// product and from everything it is split into, as in
/// [`add_signed_mul_below_fft`]: the SS engine's pointwise products multiply
/// two residues through the regular dispatcher, and this flag keeps such a
/// product (whose shape can be above the SS threshold) from re-entering the
/// transform that is asking for it. The executed path and the priced budget
/// must stay in lockstep — the pointwise scratch region is exactly the
/// below-FFT budget of one pointwise product.
fn memory_chain_budget_with(a: usize, b: usize, allow_fft: bool) -> Layout {
    debug_assert!(a >= b);
    // The transform tier mirrors the dispatcher: both call
    // `transform::candidate`, and each engine's budget exists exactly when
    // its window claims the shape (the chunked pipelines' budgets include
    // their tails, which reuse the spectrum storage).
    #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
    if allow_fft {
        if let Some(plan) = transform::candidate(a, b, transform::Op::Mul) {
            return transform::memory_requirement(&plan, a, b, transform::Op::Mul);
        }
    }
    #[cfg(any(force_bits = "16", target_pointer_width = "16"))]
    let _ = (a, b, allow_fft);
    if b >= threshold::toom42_min() && b <= threshold::toom42_max() && toom_4_2::in_band(a, b) {
        return toom_4_2::memory_chain_budget_with(a, b);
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
        return memory_chain_budget_with(tail.max(b), tail.min(b), false);
    } else if b <= threshold::karatsuba() {
        karatsuba::memory_requirement_up_to(b)
    } else if b <= threshold::toom4() {
        toom_3::memory_requirement_up_to(b)
    } else {
        // The Toom-4 kernel chunks the long operand and re-dispatches the
        // tail, so it covers unbalanced shapes of any size — including the
        // large shapes that reach the ladder although the transform tier
        // would take them: with the tier barred (a pointwise product of the
        // SS engine), or rejected by the FMA windows.
        toom_4::memory_requirement_up_to(b)
    };
    // The chunked wrappers below the transform tier (karatsuba, toom-3,
    // toom-4) run every chunk and the tail re-dispatch sequentially over
    // the same scratch, so the tail needs max(own, tail), not the sum.
    chunk_tail_budget_max(a, b, ladder)
}

/// Exact scratch for a multiplication barred from the transform tier: the
/// budget of the very route [`add_signed_mul_below_fft`] runs (the SS
/// engine's pointwise products price their scratch with this).
// Dead on the FMA-NTT's targets and on 16-bit words, where the SS engine
// (its only caller) is compiled out.
#[cfg_attr(
    all(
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
    ),
    allow(dead_code)
)]
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
pub(crate) fn memory_requirement_exact_below_fft(a_len: usize, b_len: usize) -> Layout {
    memory_chain_budget_with(a_len.max(b_len), a_len.min(b_len), false)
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

/// Bound on the Toom-4x2 budget ([`toom_4_2::memory_chain_budget_with`]) of every in-band shape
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
/// * transform-based shapes pay the larger of the full chunks' scratch
///   and the tail's. Every tail has a smaller total and no larger short
///   side, so this same envelope covers any number of nested tails.
pub(crate) fn memory_chain_budget_envelope(total_cap: usize, smaller_cap: usize) -> Layout {
    let cap = smaller_cap.min(total_cap / 2);
    if cap == 0 {
        return memory::zero_layout();
    }

    // The ladder is reachable at every smaller-side length: on the SS FFT's
    // targets it takes everything below the SS threshold, and on the
    // FMA-NTT's targets the FMA windows reject shapes of any size back to
    // it. (The below-FFT budgets — the SS engine's pointwise products — use
    // the exact [`memory_chain_budget_with`] instead, whose ladder arm is
    // unbounded too.)
    let direct_cap = cap;
    let mut best = ladder_budget(direct_cap);
    if direct_cap >= threshold::toom42_min() {
        let band_total = total_cap.min(direct_cap.saturating_mul(7) / 2);
        best = memory::max_layout(best, band_budget_envelope(band_total));
    }

    // The transform tier: the SS arm (with its nested chunk-tail bound) on
    // its targets, the FMA arms (the chunked one flag-gated) on theirs —
    // see `transform::envelope`.
    #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
    {
        best = memory::max_layout(best, transform::envelope(total_cap, cap));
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
    let tail_layout = memory_chain_budget_with(b, tail, false);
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
    a: &'a [Word],
    b: &'a [Word],
    memory: &mut Memory,
) -> SignedWord {
    dispatch(c, sign, a, b, true, memory)
}

/// `c += sign * a * b` with the transform tier barred from the top-level
/// product and from everything it is split into, as in
/// [`memory_chain_budget_with`]: the SS engine's pointwise products multiply
/// two residues through the regular dispatcher, and this entry keeps such a
/// product (whose shape can be above the SS threshold) from re-entering the
/// transform that is asking for it.
pub(crate) fn add_signed_mul_below_fft<'a>(
    c: &mut [Word],
    sign: Sign,
    a: &'a [Word],
    b: &'a [Word],
    memory: &mut Memory,
) -> SignedWord {
    dispatch(c, sign, a, b, false, memory)
}

/// The kernel selected by the multiplication ladder for a shape (`a >= b`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum MulRoute {
    #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
    Transform,
    Toom42,
    Simple,
    Karatsuba,
    Toom3,
    Toom4,
}

/// Route selection for `a >= b` with the transform tier allowed or barred;
/// shared by [`dispatch`] and the dispatch-engagement tests.
#[inline]
fn dispatch_route(a_len: usize, b_len: usize, allow_fft: bool) -> MulRoute {
    debug_assert!(a_len >= b_len);
    #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
    if allow_fft && transform::candidate(a_len, b_len, transform::Op::Mul).is_some() {
        return MulRoute::Transform;
    }
    #[cfg(any(force_bits = "16", target_pointer_width = "16"))]
    let _ = allow_fft;
    if b_len >= threshold::toom42_min()
        && b_len <= threshold::toom42_max()
        && toom_4_2::in_band(a_len, b_len)
    {
        MulRoute::Toom42
    } else if b_len <= threshold::simple() {
        MulRoute::Simple
    } else if b_len <= threshold::karatsuba() {
        MulRoute::Karatsuba
    } else if b_len <= threshold::toom4() {
        MulRoute::Toom3
    } else {
        MulRoute::Toom4
    }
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

    match dispatch_route(a.len(), b.len(), allow_fft) {
        #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
        MulRoute::Transform => {
            let plan = transform::candidate(a.len(), b.len(), transform::Op::Mul)
                .expect("route selected the transform tier");
            transform::execute(c, sign, a, b, &plan, memory)
        }
        MulRoute::Toom42 => toom_4_2::add_signed_mul(c, sign, a, b, memory),
        MulRoute::Simple => simple::add_signed_mul(c, sign, a, b, memory),
        MulRoute::Karatsuba => karatsuba::add_signed_mul(c, sign, a, b, memory),
        MulRoute::Toom3 => toom_3::add_signed_mul(c, sign, a, b, memory),
        MulRoute::Toom4 => toom_4::add_signed_mul(c, sign, a, b, memory),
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

/// [`add_signed_mul_same_len`] with the transform tier barred, for the
/// ladder kernels' recursion children: their closed-form scratch budgets
/// (`karatsuba::memory_requirement_up_to`, the Toom-3/Toom-4 formulas)
/// model ladder children only, so a tuned-low threshold must never route
/// one of them back to the transform tier's engine.
pub(crate) fn add_signed_mul_same_len_below_fft(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    memory: &mut Memory,
) -> SignedWord {
    add_signed_mul_same_len_dispatch(c, sign, a, b, false, memory)
}

fn add_signed_mul_same_len_dispatch(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    allow_fft: bool,
    memory: &mut Memory,
) -> SignedWord {
    #[cfg(any(force_bits = "16", target_pointer_width = "16"))]
    let _ = allow_fft;
    let n = a.len();
    debug_assert!(b.len() == n && c.len() == 2 * n);

    match same_len_route(n, allow_fft) {
        MulRoute::Simple => simple::add_signed_mul_same_len(c, sign, a, b, memory),
        MulRoute::Karatsuba => karatsuba::add_signed_mul_same_len(c, sign, a, b, memory),
        MulRoute::Toom3 => toom_3::add_signed_mul_same_len(c, sign, a, b, memory),
        #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
        MulRoute::Transform => {
            let plan = transform::candidate(n, n, transform::Op::Mul)
                .expect("route selected the transform tier");
            transform::execute(c, sign, a, b, &plan, memory)
        }
        MulRoute::Toom4 => toom_4::add_signed_mul_same_len(c, sign, a, b, memory),
        MulRoute::Toom42 => unreachable!("equal-length shapes are never in the Toom-4x2 band"),
    }
}

/// Route selection for an equal-length product, mirroring the ladder order
/// of [`add_signed_mul_same_len_dispatch`].
#[inline]
fn same_len_route(n: usize, allow_fft: bool) -> MulRoute {
    if n <= threshold::simple() {
        MulRoute::Simple
    } else if n <= threshold::karatsuba() {
        MulRoute::Karatsuba
    } else if n <= threshold::toom4() {
        MulRoute::Toom3
    } else {
        #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
        if allow_fft && transform::candidate(n, n, transform::Op::Mul).is_some() {
            return MulRoute::Transform;
        }
        #[cfg(any(force_bits = "16", target_pointer_width = "16"))]
        let _ = allow_fft;
        MulRoute::Toom4
    }
}

#[cfg(test)]
mod tests {
    /// The chunked-SS entry must agree with the chunked Toom-4 path it
    /// replaces, at a shape the tier routes chunked, on exactly its own
    /// budget.
    #[test]
    #[cfg(all(
        feature = "std",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        )),
        not(all(
            feature = "fma-ntt",
            any(
                target_feature = "fma",
                all(target_arch = "aarch64", target_feature = "neon")
            )
        ))
    ))]
    fn chunked_ss_entry_matches_toom4_chunks() {
        use super::*;
        use crate::arch::word::Word;
        use crate::Sign::Positive;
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
        {
            let mut alloc =
                crate::memory::MemoryAllocation::new(ss::memory_requirement_chunked(xs, ys));
            let mut mem = alloc.memory();
            let _c = ss::add_signed_mul_chunked(&mut c_ss, Positive, &a, &b, &mut mem);
        }
        {
            let mut alloc =
                crate::memory::MemoryAllocation::new(toom_4::memory_requirement_up_to(ys));
            let mut mem = alloc.memory();
            helpers::add_signed_mul_split_into_chunks(
                &mut c_toom,
                Positive,
                &a,
                &b,
                ys,
                &mut mem,
                true,
                toom_4::add_signed_mul_same_len,
            );
        }
        assert_eq!(&c_ss[..], &c_toom[..]);
    }

    /// Dispatch engagement: every ladder switch is selected on both sides of
    /// its threshold in the default build, the Toom-4x2 band and transform
    /// tier agree with their predicates, and the dispatcher produces the
    /// expected product on fixed boundary operands.
    #[test]
    fn dispatch_routes_across_every_threshold() {
        use super::*;
        use crate::arch::word::Word;
        use crate::memory::MemoryAllocation;
        use crate::test_utils::{pattern_words, schoolbook_mul};
        use crate::Sign::Positive;
        use alloc::vec;

        let simple = threshold::simple();
        let karatsuba = threshold::karatsuba();
        let toom4 = threshold::toom4();

        // simple -> karatsuba -> toom-3 -> toom-4 on balanced shapes.
        assert_eq!(dispatch_route(simple, simple, false), MulRoute::Simple);
        if simple < karatsuba {
            assert_eq!(dispatch_route(simple + 1, simple + 1, false), MulRoute::Karatsuba);
        }
        assert_eq!(dispatch_route(karatsuba, karatsuba, false), MulRoute::Karatsuba);
        if karatsuba < toom4 {
            assert_eq!(dispatch_route(karatsuba + 1, karatsuba + 1, false), MulRoute::Toom3);
        }
        assert_eq!(dispatch_route(toom4, toom4, false), MulRoute::Toom3);
        assert_eq!(dispatch_route(toom4 + 1, toom4 + 1, false), MulRoute::Toom4);
        assert_eq!(same_len_route(simple, false), MulRoute::Simple);
        assert_eq!(same_len_route(karatsuba, false), MulRoute::Karatsuba);
        assert_eq!(same_len_route(toom4, false), MulRoute::Toom3);
        assert_eq!(same_len_route(toom4 + 1, false), MulRoute::Toom4);

        // Toom-4x2 band: selected inside, declined on both sides.
        let band_b = threshold::toom42_min();
        if band_b <= threshold::toom42_max() && band_b >= toom_4_2::MIN_LEN {
            let band_a = 2 * band_b;
            if toom_4_2::in_band(band_a, band_b) {
                assert_eq!(dispatch_route(band_a, band_b, false), MulRoute::Toom42);
                assert_ne!(same_len_route(band_b, false), MulRoute::Toom42);
            }
            // Outside the band on both ratio sides, and below the band floor.
            assert_ne!(dispatch_route(band_b, band_b, false), MulRoute::Toom42);
            if band_b >= 2 * toom_4_2::MIN_LEN {
                assert_ne!(dispatch_route(3 * band_b, band_b, false), MulRoute::Toom42);
            }
            let below = toom_4_2::MIN_LEN.saturating_sub(1).max(1);
            assert_ne!(dispatch_route(2 * below, below, false), MulRoute::Toom42);
        }

        // Transform tier: the classifier agrees with `transform::candidate`.
        #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
        {
            let ss = threshold::ss();
            if ss != usize::MAX {
                assert_ne!(dispatch_route(ss - 1, ss - 1, true), MulRoute::Transform);
                assert_eq!(dispatch_route(ss, ss, true), MulRoute::Transform);
                assert_eq!(dispatch_route(3 * ss, ss, true), MulRoute::Transform);
            }
            for (a, b) in [
                (1024usize, 1024usize),
                (2800, 2800),
                (6000, 6000),
                (20000, 10000),
            ] {
                let expected = transform::candidate(a, b, transform::Op::Mul).is_some();
                assert_eq!(
                    dispatch_route(a, b, true) == MulRoute::Transform,
                    expected,
                    "transform route for ({a}, {b})"
                );
            }
        }

        // Fixed boundary operands verify the actual dispatcher product.
        let check = |a_len: usize, b_len: usize| {
            let a = pattern_words(a_len, 0x0123_4567_89ab_cdef);
            let b = pattern_words(b_len, 0xfedc_ba98_7654_3211);
            let mut c = vec![0 as Word; a_len + b_len];
            let mut alloc = MemoryAllocation::new(memory_requirement_exact(a_len + b_len, b_len));
            let mut memory = alloc.memory();
            let carry = add_signed_mul(&mut c, Positive, &a, &b, &mut memory);
            assert_eq!(carry, 0);
            assert_eq!(&c[..], &schoolbook_mul(&a, &b)[..]);
        };
        check(simple + 1, simple + 1);
        check(karatsuba + 1, karatsuba + 1);
        check(2 * band_b, band_b);
    }
}

#[cfg(feature = "tuning")]
pub(crate) mod tuning {
    use super::*;
    use crate::arch::word::Word;
    use crate::Sign::Positive;

    /// Compare karatsuba vs toom-3 at various word counts to find
    /// `THRESHOLD_KARATSUBA_DEFAULT`. Run with:
    ///   cargo bench -p dashu-int --features tuning --bench tuning -- crossover_karatsuba
    #[allow(clippy::let_underscore_must_use)]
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

    /// Compare toom-3 vs toom-4 at various word counts to find
    /// `THRESHOLD_TOOM4_MUL_DEFAULT`. Run with:
    ///   cargo bench -p dashu-int --features tuning --bench tuning -- crossover_toom4
    #[allow(clippy::let_underscore_must_use)]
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

    /// Compare the chunked SS path against chunked Toom-4 for heavily
    /// unbalanced operands. Run with:
    ///   cargo bench -p dashu-int --features tuning --bench tuning -- crossover_ss_chunked
    #[cfg(all(
        feature = "std",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        )),
        not(all(
            feature = "fma-ntt",
            any(
                target_feature = "fma",
                all(target_arch = "aarch64", target_feature = "neon")
            )
        ))
    ))]
    #[allow(clippy::let_underscore_must_use)]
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
                    true,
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
    /// around the transform threshold, to tune `THRESHOLD_SS_NTT_DEFAULT`.
    /// Run with:
    ///   cargo bench -p dashu-int --features tuning --bench tuning -- crossover_ss
    #[cfg(all(
        feature = "std",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        )),
        not(all(
            feature = "fma-ntt",
            any(
                target_feature = "fma",
                all(target_arch = "aarch64", target_feature = "neon")
            )
        ))
    ))]
    #[allow(clippy::let_underscore_must_use)]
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

    /// Time the portable sweeps against the x86-64 assembly sweeps (BMI2 + ADX) at
    /// various word counts, to set the `THRESHOLD_ADX_*` lengths in `simple`. Run with:
    ///   cargo bench -p dashu-int --features tuning --bench tuning -- crossover_adx_sweeps
    #[cfg(all(
        target_arch = "x86_64",
        target_pointer_width = "64",
        not(any(force_bits = "16", force_bits = "32"))
    ))]
    fn crossover_adx_sweeps() {
        use std::hint::black_box;
        use std::time::Instant;

        if !crate::arch::features::has_bmi2_adx() {
            println!("BMI2 and ADX are not available on this CPU");
            return;
        }
        let qword_available = crate::arch::adx::has_xmm_kernels();

        let sizes: &[usize] = &[
            2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24, 32, 48, 64, 96, 128, 256,
        ];
        println!(
            "{:>6} {:>24} {:>24} {:>24} {:>24} {:>24}",
            "words", "add word", "sub word", "add dword", "sub dword", "add qword"
        );
        println!("{}   (each cell: portable ns / assembly ns, speedup)", "-".repeat(6 + 24 * 5));

        for &n in sizes {
            let words: Vec<Word> = (0..n)
                .map(|i| (i as Word + 1).wrapping_mul(0x9E3779B97F4A7C15u64 as Word))
                .collect();
            let rhs: Vec<Word> = (0..n)
                .map(|i| (i as Word + 7).wrapping_mul(0xD1B54A32D192ED03u64 as Word))
                .collect();
            let m: [Word; 4] = [
                0xB504F333F9DE6484u64,
                0x9E3779B97F4A7C15,
                0x123456789ABCDEF0,
                0xDEADBEEFCAFEBABE,
            ]
            .map(|v| v as Word);

            // Times one sweep on each backend directly, so both sides are measured
            // at every length, including below the production thresholds. The
            // assembly `try_` entries report that the kernel ran.
            let time = |portable: &dyn Fn(&mut [Word]) -> Word,
                        assembly: &dyn Fn(&mut [Word]) -> Word|
             -> (f64, f64) {
                let iters = (20_000 / n).max(200);
                let run = |sweep: &dyn Fn(&mut [Word]) -> Word| {
                    let mut acc = 0 as Word;
                    let mut best = f64::MAX;
                    for _ in 0..9 {
                        let start = Instant::now();
                        let mut w = words.clone();
                        for _ in 0..iters {
                            w.copy_from_slice(&words);
                            acc = acc.wrapping_add(sweep(&mut w));
                        }
                        black_box(acc);
                        best = best.min(start.elapsed().as_secs_f64() / iters as f64);
                    }
                    best * 1e9
                };
                (run(portable), run(assembly))
            };
            let cell = |(portable, assembly): (f64, f64)| {
                format!("{portable:>10.1} / {assembly:>7.1} ({:>4.2}x)", portable / assembly)
            };

            let add_word =
                time(&|w| crate::arch::generic::mul::add_mul_word(w, m[0], &rhs), &|w| {
                    crate::arch::adx::try_add_mul_word(w, m[0], &rhs)
                        .expect("BMI2/ADX assembly sweep unavailable")
                });
            let sub_word =
                time(&|w| crate::arch::generic::mul::sub_mul_word(w, m[0], &rhs), &|w| {
                    crate::arch::adx::try_sub_mul_word(w, m[0], &rhs)
                        .expect("BMI2/ADX assembly sweep unavailable")
                });
            let add_dword = time(
                &|w| {
                    let (lo, hi) = crate::arch::generic::mul::add_mul_dword(w, &rhs, m[0], m[1]);
                    lo ^ hi
                },
                &|w| {
                    let (lo, hi) = crate::arch::adx::try_add_mul_dword(w, &rhs, m[0], m[1])
                        .expect("BMI2/ADX assembly sweep unavailable");
                    lo ^ hi
                },
            );
            let sub_dword = time(
                &|w| {
                    let (lo, hi) = crate::arch::generic::mul::sub_mul_dword(w, &rhs, m[0], m[1]);
                    lo ^ hi
                },
                &|w| {
                    let (lo, hi) = crate::arch::adx::try_sub_mul_dword(w, &rhs, m[0], m[1])
                        .expect("BMI2/ADX assembly sweep unavailable");
                    lo ^ hi
                },
            );
            let add_qword = qword_available.then(|| {
                time(
                    &|w| {
                        let c = crate::arch::generic::mul::add_mul_qword(
                            w,
                            &rhs,
                            [m[0], m[1], m[2], m[3]],
                        );
                        c[0] ^ c[1] ^ c[2] ^ c[3]
                    },
                    &|w| {
                        let c = crate::arch::adx::try_add_mul_qword(w, &rhs, m)
                            .expect("BMI2/ADX/SSE2 assembly sweep unavailable");
                        c[0] ^ c[1] ^ c[2] ^ c[3]
                    },
                )
            });
            let add_qword_cell = match add_qword {
                Some(times) => cell(times),
                None => format!("{:>24}", "unavailable (SSE2 disabled)"),
            };

            println!(
                "{n:>6} {} {} {} {} {}",
                cell(add_word),
                cell(sub_word),
                cell(add_dword),
                cell(sub_dword),
                add_qword_cell,
            );
        }
    }

    pub(crate) fn run(name: &str) -> Result<(), String> {
        match name {
            "crossover_karatsuba" => crossover_karatsuba(),
            #[cfg(all(
                target_arch = "x86_64",
                target_pointer_width = "64",
                not(any(force_bits = "16", force_bits = "32"))
            ))]
            "crossover_adx_sweeps" => crossover_adx_sweeps(),
            "crossover_toom4" => crossover_toom4(),
            #[cfg(all(
                feature = "std",
                not(any(
                    force_bits = "16",
                    force_bits = "32",
                    target_pointer_width = "16",
                    target_pointer_width = "32"
                )),
                not(all(
                    feature = "fma-ntt",
                    any(
                        target_feature = "fma",
                        all(target_arch = "aarch64", target_feature = "neon")
                    )
                ))
            ))]
            "crossover_ss_chunked" => crossover_ss_chunked(),
            #[cfg(all(
                feature = "std",
                not(any(
                    force_bits = "16",
                    force_bits = "32",
                    target_pointer_width = "16",
                    target_pointer_width = "32"
                )),
                not(all(
                    feature = "fma-ntt",
                    any(
                        target_feature = "fma",
                        all(target_arch = "aarch64", target_feature = "neon")
                    )
                ))
            ))]
            "crossover_ss" => crossover_ss(),
            _ => return Err(format!("{name} is unavailable on this target or feature set")),
        }
        Ok(())
    }
}

#[cfg(feature = "tuning")]
pub(crate) use toom_4_2::tuning as toom_4_2_tuning;
