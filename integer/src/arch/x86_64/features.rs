//! Runtime CPU feature detection for x86-64, shared by the runtime-dispatched
//! kernels.
//!
//! The features are probed once and cached in an atomic byte, so dispatch paths
//! only pay one relaxed load. Features enabled at compile time need no runtime
//! probe, so a build that enables them works without `std`; otherwise `std`
//! supplies the runtime detection.

use core::sync::atomic::{AtomicU8, Ordering};

const BMI2: u8 = 1 << 0;
const ADX: u8 = 1 << 1;
#[cfg(all(feature = "tuning", not(any(force_bits = "16", force_bits = "32"))))]
const FORCED_OFF: u8 = 1 << 2;
#[cfg(all(feature = "tuning", not(any(force_bits = "16", force_bits = "32"))))]
const FORCED_ON: u8 = 1 << 3;
/// Set once the probe has run (or an override has been installed).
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
    features() & BMI2 != 0
}

/// Whether the current CPU has both BMI2 and ADX, required by the inline assembly
/// kernels.
#[cfg(not(any(force_bits = "16", force_bits = "32")))]
#[inline]
pub(crate) fn has_bmi2_adx() -> bool {
    let bits = features();
    #[cfg(feature = "tuning")]
    {
        if bits & FORCED_ON != 0 {
            return true;
        }
        if bits & FORCED_OFF != 0 {
            return false;
        }
    }
    (bits & (BMI2 | ADX)) == (BMI2 | ADX)
}

/// Overrides [`has_bmi2_adx`] from now on, so that one binary can be timed on both
/// paths. Only for the tuning harness.
///
/// # Safety
/// `enabled` must not be `true` on a CPU without BMI2 and ADX: the kernels would
/// then run without the instructions they execute.
#[cfg(all(feature = "tuning", not(any(force_bits = "16", force_bits = "32"))))]
pub(crate) unsafe fn force_bmi2_adx(enabled: bool) {
    let bits = features() & !(FORCED_OFF | FORCED_ON);
    let bits = if enabled {
        bits | FORCED_ON
    } else {
        bits | FORCED_OFF
    };
    FEATURES.store(bits, Ordering::Relaxed);
}
