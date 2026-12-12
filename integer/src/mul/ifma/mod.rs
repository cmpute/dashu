//! IFMA-instruction backends.
//!
//! Currently one backend lives here: the two-prime NTT over the
//! `VPMADD52` lane kernels ([`ntt`]). The module tree reserves room for
//! the radix-2⁵² Karatsuba leaf/recursive kernels of the same instruction
//! family, which would share [`isa`] and the packing helpers.

pub(crate) mod field;
pub(crate) mod isa;
pub(crate) mod ntt;

/// The fastest IFMA path this machine (and build) can execute, if any.
///
/// Cheap to call repeatedly: the underlying detection caches its answer.
#[inline]
pub(crate) fn supported() -> Option<isa::Isa> {
    isa::detect()
}
