//! Montgomery modular arithmetic.
//!
//! Modular arithmetic in [Montgomery form], an alternative to the Barrett-style reduction used by
//! the [`modular`](crate::modular) module. A modular multiplication is an ordinary multiplication
//! followed by a Montgomery reduction (REDC) instead of a division, so it is faster than Barrett
//! whenever the REDC is cheaper than the division.
//!
//! The operand product reuses the crate's fast multiplication (Karatsuba / Toom-3 / NTT); the
//! reduction is a word-by-word REDC using the double-word fused multiply-subtract kernel. Each result is fully
//! reduced to the canonical range `[0, m)`.
//!
//! # When to use Montgomery vs Barrett
//!
//! Montgomery multiplication, squaring and exponentiation beat [`modular::Reduced`] across roughly
//! the 256–4096-bit range, where the word-by-word REDC is cheaper than Barrett's division. Beyond
//! ~8 kbits the two are comparable, as the O(n²) REDC meets Barrett's sub-quadratic
//! divide-and-conquer division.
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
//! # Many operations in one ring
//!
//! Each product of a [`Montgomery`] value in a multi-word ring reserves scratch space and
//! allocates its result. A workload that chains many operations in the same ring — a primality
//! test's ladder, for one — avoids both with a [`MontgomeryArena`]: it reserves the scratch
//! space once and updates [`Value`]s in place, and provides
//! [`lucas_uv`](MontgomeryArena::lucas_uv) for Lucas sequences.
//!
//! ```
//! # use dashu_int::{monty::MontgomeryRepr, UBig};
//! let ring = MontgomeryRepr::new(UBig::from(0x1234_5679u32));
//! let mut arena = ring.arena();
//!
//! // U_100 and V_100 of the Lucas sequence with P = 1, Q = -1: the 100th Fibonacci and
//! // Lucas numbers, modulo 0x1234_5679.
//! let (u, v, _) = arena.lucas_uv(1, -1, &UBig::from(100u8));
//! assert_eq!(u.residue(), UBig::from(65_700_946u32));
//! assert_eq!(v.residue(), UBig::from(182_513_175u32));
//! ```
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

mod add;
mod arena;
pub use arena::{MontgomeryArena, Value};
mod convert;
pub use convert::IntoMontgomeryRing;
mod div;
mod fmt;
mod lucas;
mod mul;
mod pow;
mod reducer;
mod repr;
pub use repr::{Montgomery, MontgomeryRepr};
mod sqrt;
