//! Compile-time selection of the IFMA instruction-set path.
//!
//! The kernels are compiled for two encodings of `VPMADD52LUQ/HUQ`: the
//! VEX.256 encoding gated by `avxifma` (+`avx2`), and the EVEX.512
//! encoding gated by `avx512ifma` (+`avx512f`). The backend engages only
//! in builds that enable the corresponding target features (e.g.
//! `RUSTFLAGS="-C target-feature=+avx512ifma,+avx512f"`); such binaries
//! require an IFMA-capable CPU at runtime. Baseline builds keep the
//! backend inert and the dispatch falls through to the other engines.
//! The EVEX.256 encoding (`avx512ifma` + `avx512vl`, four lanes) is
//! deliberately not built: every processor that implements
//! `avx512ifma` also implements `avx512f`, so a machine able to execute
//! the EVEX.256 form can always execute the wider EVEX.512 form that the
//! dispatch prefers — the ymm-width EVEX encoding could never win a
//! build-time selection.

/// One compiled IFMA instruction-set path.
// Defined on every target: with the target features disabled (the
// default) both cfg blocks below are compiled out and the backend stays
// inert by design, which the enum itself never minds.
#[allow(dead_code)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Isa {
    /// VEX.256 encoding (`avxifma` + `avx2`), 4 lanes per register.
    Vex256,
    /// EVEX.512 encoding (`avx512ifma` + `avx512f`), 8 lanes.
    Evex512,
}

/// The IFMA path this *build* can execute, if any. Fixed at compile time
/// from the enabled target features — the crate never probes the CPU at
/// runtime.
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
