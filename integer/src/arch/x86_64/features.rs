//! Runtime CPU feature detection for x86-64, shared by the runtime-dispatched
//! kernels.
//!
//! The features are probed once and cached in an atomic byte, so dispatch paths
//! only pay one relaxed load. A query whose features are all enabled at compile
//! time folds to `true` without touching the cache; the remaining features are
//! probed at runtime under `std`, or the build works without `std` when the
//! needed features are enabled at compile time.

// The compile-time fast paths below never touch the cache.
#![cfg_attr(all(target_feature = "bmi2", target_feature = "adx"), allow(dead_code))]

use core::sync::atomic::{AtomicU8, Ordering};

const BMI2: u8 = 1 << 0;
const ADX: u8 = 1 << 1;
/// Set once the probe has run.
const PROBED: u8 = 1 << 7;

/// Cached feature bits and probe state.
static FEATURES: AtomicU8 = AtomicU8::new(0);

/// Probes the CPU for the features used by the x86-64 kernels.
#[inline]
fn detect() -> u8 {
    #[cfg(any(target_feature = "bmi2", target_feature = "adx", feature = "std"))]
    {
        let mut bits = PROBED;
        #[cfg(target_feature = "bmi2")]
        {
            bits |= BMI2;
        }
        #[cfg(all(not(target_feature = "bmi2"), feature = "std"))]
        {
            if std::is_x86_feature_detected!("bmi2") {
                bits |= BMI2;
            }
        }
        #[cfg(target_feature = "adx")]
        {
            bits |= ADX;
        }
        #[cfg(all(not(target_feature = "adx"), feature = "std"))]
        {
            if std::is_x86_feature_detected!("adx") {
                bits |= ADX;
            }
        }
        bits
    }
    #[cfg(not(any(target_feature = "bmi2", target_feature = "adx", feature = "std")))]
    {
        PROBED
    }
}

/// The cached feature bits, probing on first use.
#[inline]
fn features() -> u8 {
    let cached = FEATURES.load(Ordering::Relaxed);
    if cached & PROBED != 0 {
        return cached;
    }
    let detected = detect();
    FEATURES.store(detected, Ordering::Relaxed);
    detected
}

/// Whether the current CPU has BMI2 (`mulx`), used by the portable sweeps' BMI2
/// build.
#[cfg(feature = "std")]
#[cfg_attr(target_feature = "bmi2", allow(dead_code))]
#[inline]
pub(crate) fn has_bmi2() -> bool {
    #[cfg(target_feature = "bmi2")]
    {
        true
    }
    #[cfg(not(target_feature = "bmi2"))]
    {
        features() & BMI2 != 0
    }
}

/// Whether the current CPU has both BMI2 and ADX, required by the inline assembly
/// kernels.
///
/// The assembly kernels also assume 64-bit words and pointers, so they are only
/// built when `target_pointer_width` is 64 (see `arch::adx`).
#[cfg(all(
    target_pointer_width = "64",
    not(any(force_bits = "16", force_bits = "32"))
))]
#[inline]
pub(crate) fn has_bmi2_adx() -> bool {
    #[cfg(all(target_feature = "bmi2", target_feature = "adx"))]
    {
        true
    }
    #[cfg(not(all(target_feature = "bmi2", target_feature = "adx")))]
    {
        let bits = features();
        (bits & (BMI2 | ADX)) == (BMI2 | ADX)
    }
}
