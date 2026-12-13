//! SS-based squaring for very large integers.
//!
//! Delegates to the SS infrastructure in [`crate::mul::ss`] with the operand
//! aliasing itself: one forward transform instead of two, and the pointwise
//! products square through the squaring dispatcher
//! ([`sqr_below_fft`](crate::sqr::sqr_below_fft)) instead of multiplying.

use alloc::alloc::Layout;

use crate::{
    arch::word::{SignedWord, Word},
    memory::{self, Memory},
    mul::ss,
    Sign,
};

/// `c += sign * a²` with `a.len() == c.len()/2`. `c` must be filled with zeros.
///
/// Returns carry.
#[must_use]
pub(crate) fn add_signed_sqr_same_len(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    memory: &mut Memory,
) -> SignedWord {
    let n = a.len();
    debug_assert!(c.len() == 2 * n);
    ss::add_signed_mul(c, sign, a, a, memory)
}

/// Scratch for one SS square of the exact length: the budget of the very
/// parameters the transform runs with. Not monotone in the length (the
/// planner may switch to a transform whose scratch is wider); allocations
/// shared by operands of several lengths use [`memory_requirement_up_to`].
pub(crate) fn memory_requirement(len: usize) -> Layout {
    ss::memory_requirement_exact(len, len)
}

/// Scratch covering every SS square of at most `len` words (`len` at or above
/// the transform threshold): the widest SS envelope over every length up to
/// `len`, plus the widest ladder square below the threshold — a single
/// allocation sized by this serves the shorter operands too, and they stay on
/// the ladder.
pub(crate) fn memory_requirement_up_to(len: usize) -> Layout {
    memory::max_layout(
        ss::memory_requirement_up_to(2 * len),
        super::memory_requirement_dispatch(crate::mul::threshold::ss() - 1, true),
    )
}
