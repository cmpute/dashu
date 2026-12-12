//! Runtime selection of the IFMA instruction-set path.
//!
//! The kernels are compiled for two encodings of `VPMADD52LUQ/HUQ`: the
//! VEX.256 encoding gated by `avxifma` (+`avx2`), and the EVEX.512
//! encoding gated by `avx512ifma` (+`avx512f`). A CPU may implement any
//! subset, so the dispatch checks the full feature set of each variant —
//! checking `avx512f` alone does not imply IFMA — and prefers the widest
//! vectors. The EVEX.256 encoding (`avx512ifma` + `avx512vl`, four
//! lanes) is deliberately not built: every processor that implements
//! `avx512ifma` also implements `avx512f`, so a machine able to execute
//! the EVEX.256 form can always execute the wider EVEX.512 form that the
//! dispatch prefers — the ymm-width EVEX encoding could never win a
//! detection. Under `std` the variants are detected at runtime (the
//! detection macro caches its result); a `no_std` build only ever selects
//! a path whose target features were enabled at compile time.

/// One compiled IFMA instruction-set path.
// Defined on every target: the variants go unconstructed only in a
// `no_std` build whose target enables none of the IFMA features (where
// the backend stays inert by design), which the enum itself never minds.
#[allow(dead_code)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Isa {
    /// VEX.256 encoding (`avxifma` + `avx2`), 4 lanes per register.
    Vex256,
    /// EVEX.512 encoding (`avx512ifma` + `avx512f`), 8 lanes.
    Evex512,
}

/// The fastest IFMA path this machine (and build) can execute, if any.
#[cfg(all(target_arch = "x86_64", feature = "std"))]
pub(crate) fn detect() -> Option<Isa> {
    if std::is_x86_feature_detected!("avx512ifma") && std::is_x86_feature_detected!("avx512f") {
        Some(Isa::Evex512)
    } else if std::is_x86_feature_detected!("avxifma") && std::is_x86_feature_detected!("avx2") {
        Some(Isa::Vex256)
    } else {
        None
    }
}

/// Compile-time-only selection: a `no_std` build cannot probe the CPU, so
/// the backend stays inert unless the target was built with the features
/// of one of the paths (then the detection question is settled statically).
#[cfg(all(target_arch = "x86_64", not(feature = "std")))]
pub(crate) fn detect() -> Option<Isa> {
    #[cfg(all(target_feature = "avx512ifma", target_feature = "avx512f"))]
    {
        return Some(Isa::Evex512);
    }
    #[cfg(all(
        target_feature = "avxifma",
        target_feature = "avx2",
        not(all(target_feature = "avx512ifma", target_feature = "avx512f"))
    ))]
    {
        return Some(Isa::Vex256);
    }
    #[allow(unreachable_code)]
    {
        None
    }
}
