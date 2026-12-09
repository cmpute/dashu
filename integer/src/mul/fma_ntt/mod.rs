//! FMA-NTT multiplication backend.
//!
//! Exact integer multiplication/squaring via two NTTs over Proth primes near
//! `2^50`, with the modular arithmetic performed on `f64` lanes using fused
//! multiply-add. Eight butterflies run at once through `wide::f64x8`.
//!
//! See the crate changelog and the module docs of [`field`] and
//! [`transform`] for the numerical contracts.

pub(crate) mod field;
pub(crate) mod transform;
