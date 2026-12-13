//! SS-based squaring for very large integers.
//!
//! Delegates to the SS infrastructure in [`crate::mul::ss`] with the operand
//! aliasing itself: one forward transform instead of two, and the pointwise
//! products square through the squaring dispatcher
//! ([`sqr_below_fft`](crate::sqr::sqr_below_fft)) instead of multiplying.

use crate::{
    arch::word::{SignedWord, Word},
    memory::Memory,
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
