// Copyright (c) 2022 Jacob Zhong
//
// Licensed under either of
//
// * Apache License, Version 2.0
//   (LICENSE-APACHE or https://www.apache.org/licenses/LICENSE-2.0)
// * MIT license
//   (LICENSE-MIT or https://opensource.org/licenses/MIT)
//
// at your option.
//
// Unless you explicitly state otherwise, any contribution intentionally submitted
// for inclusion in the work by you, as defined in the Apache-2.0 license, shall be
// dual licensed as above, without any additional terms or conditions.
//
// This crate is a for of the `ibig` crate. The original LICENSE is included in the
// [NOTICE.md](../NOTICE.md)

//! A big integer library with good performance.
//!
//! The library implements efficient large integer arithmetic in pure Rust.
//!
//! The two main integer types are [UBig] (for unsigned integers) and [IBig] (for signed integers).
//!
//! Modular arithmetic is supported by the module [modular]. Some utilities for fast division is provided in the module [fast_div].
//!
//! To construct big integers from literals, please use the [`dashu-macro`](https://docs.rs/dashu-macros/latest/dashu_macros/)
//! crate for your convenience.
//!
//! # Examples
//!
//! ```
//! # use dashu_base::ParseError;
//! use dashu_int::{IBig, fast_div::ConstDivisor, UBig};
//!
//! let a = UBig::from(12345678u32);
//! let b = IBig::from(-0x10ff);
//! let c = IBig::from_str_radix("-azz", 36).unwrap();
//! let d: UBig = "15033211231241234523452345345787".parse()?;
//! let e = 2 * &b - 1;
//! let f = a * b.pow(10);
//!
//! assert_eq!(e, IBig::from(-0x21ff));
//! assert_eq!(c.to_string(), "-14255");
//! assert_eq!(
//!     f.in_radix(16).to_string(),
//!     "1589bda8effbfc495d8d73c83d8b27f94954e"
//! );
//! assert_eq!(
//!     format!("hello {:#x}", d % 0xabcd_1234_1341_3245_1345u128),
//!     "hello 0x1a7e7c487267d2658a93"
//! );
//!
//! let ring = ConstDivisor::new(UBig::from(10000u32));
//! let x = ring.reduce(12345);
//! let y = ring.reduce(55443);
//! assert_eq!(format!("{}", x - y), "6902 (mod 10000)");
//! # Ok::<(), ParseError>(())
//! ```
//!
//! # Optional dependencies
//!
//! * `std` (*default*): for `std::error::Error` and some internal usages of `std` functions.
//! * `num-traits`: support traits from crate `num-traits`.
//! * `num-integer`: support traits from crate `num-integer` (this also enables `num-traits`,
//!   which the traits from `num-integer` are built on).
//! * `num-order` (*default*): support traits from crate `num-order`.
//! * `rand`: support random number generation based on crate `rand`.
//! * `serde`: support serialization and deserialization based on crate `serde`.
//! * `zeroize`: support traits from crate `zeroize`

#![cfg_attr(not(feature = "std"), no_std)]
#![deny(missing_docs)]
#![deny(clippy::dbg_macro)]
#![deny(clippy::undocumented_unsafe_blocks)]
#![deny(clippy::let_underscore_must_use)]
// NOTE: clippy::allow_attributes_without_reason is intentionally not enabled. Satisfying it
// requires a `reason = "..."` on every #[allow(..)] (or an #[expect(..)]), both of which were
// stabilized in Rust 1.81 — but the crate MSRV is 1.68. Revisit once the MSRV reaches >= 1.81.

extern crate alloc;

pub use crate::{ibig::IBig, ubig::UBig};
pub use dashu_base::Sign;

/// The primitive integer type used to construct the big integers, guaranteed to be
/// a rust built-in unsigned integer type.
///
/// The big integers is interally represented as an array of [Word]s, so convert
/// integers from and into [Word]s are efficient.
///
/// The size of a [Word] is usually the same as [usize], but it's not guaranteed.
/// It's dependent on the target architecture.
pub type Word = arch::word::Word;

/// The primitive integer type that has exactly double the size of [Word].
pub type DoubleWord = arch::word::DoubleWord;

mod add;
mod add_ops;
mod arch;
mod bits;
mod buffer;
mod cmp;
mod convert;
mod div;
mod div_const;
mod div_exact;
mod div_ops;
mod error;
pub mod fmt;
mod gcd;
mod gcd_ops;
mod helper_macros;
/// High-part (truncated) products with certified error bounds
pub mod high;
mod ibig;
mod iter;
mod log;
mod math;
mod memory;
pub mod modular;
pub mod monty;
mod mul;
mod mul_ops;
pub mod ops;
mod parse;
mod pow;
mod primitive;
mod radix;
mod remove;
mod repr;
mod root;
mod root_ops;
mod shift;
mod shift_ops;
mod sign;
mod sqr;
#[cfg(any(test, feature = "tuning"))]
mod test_utils;
mod third_party;
mod ubig;

// All the public items from third_party will be exposed
#[allow(unused_imports)]
pub use third_party::*;

// Re-export types for fast division
/// Prepared divisor types for fast division
pub mod fast_div {
    pub use super::div_const::ConstDivisor;
}

/// Hidden tuning harness router (feature `tuning`).
///
/// The timing and crossover calibration bodies live as co-located
/// `#[cfg(feature = "tuning")]` child modules of their host modules, so they
/// can call private kernels without widening any production visibility. This
/// module only lists the stable entry names and routes to those hosts.
///
/// Run an entry with
/// `cargo bench -p dashu-int --features tuning --bench tuning -- <name>`
/// (add `--features tuning,fma-ntt` and a fused 64-bit target for the FMA
/// entries). `list` prints the entry names.
#[cfg(feature = "tuning")]
#[doc(hidden)]
pub mod tuning_bench {
    /// All stable tuning entry names.
    pub fn entries() -> &'static [&'static str] {
        &[
            "crossover_karatsuba",
            "crossover_toom4",
            "crossover_ss_chunked",
            "crossover_ss",
            "crossover_toom4_sqr",
            "crossover_fma_ntt_sqr",
            "crossover_fma_ntt_sqr_pipelines",
            "crossover_ss_sqr",
            "crossover_mulhigh",
            "crossover_mul_low",
            "crossover_redc_mul_low",
            "crossover_nth_root_decomp",
            "modpow_breakdown",
            "crossover_add_mul_chunk_width",
            "crossover_adx_sweeps",
            "crossover_adx_sqr",
            "bench_planner_sweep",
            "bench_stage_breakdown",
            "bench_transform_split",
            "crossover_toom42",
            "bench_stage_kernels",
            "radix3_butterfly_ab",
            "crossover_fma_ntt_8x192",
            "crossover_fma_ntt_8x192_dispatch",
            "crossover_fma_ntt_8x192_stages",
            "crossover_fma_ntt",
            "crossover_fma_ntt_window",
            "crossover_fma_ntt_three_prime",
            "bench_eight_prime_kernels",
            "bench_transform_kernels",
            "probe_chunked_3_schoolbook",
        ]
    }

    fn is_fma_entry(name: &str) -> bool {
        matches!(
            name,
            "crossover_fma_ntt_sqr"
                | "crossover_fma_ntt_sqr_pipelines"
                | "bench_stage_kernels"
                | "radix3_butterfly_ab"
                | "crossover_fma_ntt_8x192"
                | "crossover_fma_ntt_8x192_dispatch"
                | "crossover_fma_ntt_8x192_stages"
                | "crossover_fma_ntt"
                | "crossover_fma_ntt_window"
                | "crossover_fma_ntt_three_prime"
                | "bench_eight_prime_kernels"
                | "bench_transform_kernels"
                | "probe_chunked_3_schoolbook"
        )
    }

    /// Validate an entry name against the current target and features,
    /// without running any timing body.
    pub fn validate(name: &str) -> Result<(), String> {
        if !entries().contains(&name) {
            return Err(format!("unknown tuning entry: {name}"));
        }
        #[allow(unused_variables)]
        let unavailable = |name: &str| -> Result<(), String> {
            Err(format!("{name} is unavailable on this target or feature set"))
        };
        if is_fma_entry(name) {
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
            {
                return Ok(());
            }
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
            {
                return unavailable(name);
            }
        }
        match name {
            "crossover_ss_chunked" | "crossover_ss" | "crossover_ss_sqr" => {
                #[cfg(all(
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
                {
                    Ok(())
                }
                #[cfg(not(all(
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
                )))]
                {
                    unavailable(name)
                }
            }
            "bench_planner_sweep" | "bench_stage_breakdown" | "bench_transform_split" => {
                #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
                {
                    Ok(())
                }
                #[cfg(any(force_bits = "16", target_pointer_width = "16"))]
                {
                    unavailable(name)
                }
            }
            "crossover_adx_sweeps" | "crossover_adx_sqr" => {
                #[cfg(all(
                    target_arch = "x86_64",
                    target_pointer_width = "64",
                    not(any(force_bits = "16", force_bits = "32"))
                ))]
                {
                    Ok(())
                }
                #[cfg(not(all(
                    target_arch = "x86_64",
                    target_pointer_width = "64",
                    not(any(force_bits = "16", force_bits = "32"))
                )))]
                {
                    unavailable(name)
                }
            }
            _ => Ok(()),
        }
    }

    /// Run a tuning entry by name (validating it first).
    pub fn run(name: &str) -> Result<(), String> {
        validate(name)?;
        match name {
            "crossover_karatsuba"
            | "crossover_toom4"
            | "crossover_ss_chunked"
            | "crossover_ss"
            | "crossover_adx_sweeps" => crate::mul::tuning::run(name),
            "crossover_toom4_sqr" | "crossover_fma_ntt_sqr" | "crossover_ss_sqr" => {
                crate::sqr::tuning::run(name)
            }
            #[cfg(all(
                target_arch = "x86_64",
                target_pointer_width = "64",
                not(any(force_bits = "16", force_bits = "32"))
            ))]
            "crossover_adx_sqr" => crate::sqr::tuning::run(name),
            "crossover_mulhigh" => crate::high::mul_tuning::run(name),
            "crossover_mul_low" => crate::high::mul_low_tuning::run(name),
            "crossover_redc_mul_low" | "modpow_breakdown" => crate::monty::mul_tuning::run(name),
            "crossover_nth_root_decomp" => crate::root::tuning::run(name),
            "crossover_add_mul_chunk_width" => crate::mul::simple_tuning::run(name),
            #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
            "bench_planner_sweep" | "bench_stage_breakdown" => crate::mul::ss::tuning::run(name),
            #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
            "bench_transform_split" => crate::mul::ss::transform_tuning::run(name),
            "crossover_toom42" => crate::mul::toom_4_2_tuning::run(name),
            "bench_stage_kernels" | "radix3_butterfly_ab" => {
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
                {
                    crate::mul::fma_ntt::ntt_tuning::run(name)
                }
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
                {
                    Err(format!("{name} is unavailable on this target or feature set"))
                }
            }
            name if is_fma_entry(name) => {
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
                {
                    crate::mul::fma_ntt::tuning::run(name)
                }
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
                {
                    Err(format!("{name} is unavailable on this target or feature set"))
                }
            }
            _ => Err(format!("unknown tuning entry: {name}")),
        }
    }
}
