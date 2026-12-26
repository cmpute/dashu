//! Generic (portable) kernels shared by every target.
//!
//! The small word primitives (`add`, `digits`, `shift_add`) are included by the
//! individual word-width architecture modules; `mul` holds the portable
//! multiply-accumulate kernels used as the fallback beside the
//! architecture-specific kernels.

pub(crate) mod mul;
pub(crate) mod sqr;
