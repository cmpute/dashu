//! Montgomery modular arithmetic.
//!
//! Modular arithmetic in [Montgomery form], an alternative to the Barrett-style reduction used by
//! the [`modular`](crate::modular) module. A modular multiplication is an ordinary multiplication
//! followed by a Montgomery reduction (REDC) instead of a division, so it is faster than Barrett
//! whenever the REDC is cheaper than the division.
//!
//! The operand product reuses the crate's fast multiplication (Karatsuba / Toom-3 / NTT). The
//! reduction on multi-word rings is a word-by-word REDC using the double-word fused
//! multiply-subtract kernel — quadratic in the modulus size but fastest in its band — and above
//! a tunable threshold it switches to a mul_low-based variant whose two full-width products ride
//! the same subquadratic multiplication dispatches, so large rings reduce in subquadratic time
//! as well. Construct the ring with
//! [`new_with_spectra`](MontgomeryRepr::new_with_spectra) to also pack the variant's two fixed
//! multipliers' forward spectra once per ring (opt-in: it costs `O(m)` words of memory), so
//! each reduction transforms only the varying sides. Each result is fully reduced to the canonical range `[0, m)`.
//!
//! # When to use Montgomery vs Barrett
//!
//! Montgomery multiplication, squaring and exponentiation beat [`modular::Reduced`] across roughly
//! the 256–4096-bit range, where the word-by-word REDC is cheaper than Barrett's division. At
//! larger moduli the mul_low-based REDC keeps the reduction subquadratic, so Montgomery stays ahead
//! into the transform range instead of falling behind its own quadratic loop.
//!
//! For workloads that hold eight same-modulus problems in flight — primality
//! testing with independent bases, batch signature verification, CRT shards —
//! [`Montgomery8x`] processes all eight lanes with one SIMD operation per
//! modular multiplication.
//!
//! **For inverse-heavy workloads, prefer [`modular::Reduced`].** Computing a Montgomery inverse
//! requires exiting Montgomery form (a REDC), running the extended GCD, then re-entering (a
//! multiplication plus another REDC); Barrett keeps values in plain form and inverts directly, so
//! [`Reduced::inv`](crate::modular::Reduced::inv) is substantially faster. (The GCD itself is the
//! same sub-quadratic Lehmer algorithm in both backends — the difference is the conversion
//! round-trip.)
//!
//! [Montgomery form]: https://en.wikipedia.org/wiki/Montgomery_modular_multiplication
//! [`modular::Reduced`]: crate::modular::Reduced
//!
//! # Examples
//!
//! ```
//! # use dashu_int::{monty::MontgomeryRepr, UBig};
//! // A Mersenne prime.
//! let p = UBig::from(2u8).pow(607) - UBig::ONE;
//! let ring = MontgomeryRepr::new(p.clone());
//! // Fermat's little theorem: a^(p-1) = 1 (mod p)
//! let a = ring.reduce(123);
//! assert_eq!(a.pow(&(p - UBig::ONE)), ring.reduce(1));
//! ```

pub use convert::IntoMontgomeryRing;
pub use repr::{Montgomery, MontgomeryRepr};
pub use vec8::Montgomery8x;

mod add;
pub(crate) mod convert;
mod div;
mod fmt;
mod lucas;
mod mul;
mod pow;
mod reducer;
pub(crate) mod repr;
mod sqrt;
mod vec8;
