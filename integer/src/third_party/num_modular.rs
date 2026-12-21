//! Implement num-modular traits.
//!
//! This module implements [ModularSymbols] (the Jacobi/Legendre/Kronecker
//! symbols) for [UBig] and [IBig]. Together with the `Reducer` implementations
//! for the rings of the [modular](crate::modular) and [monty](crate::monty)
//! modules, it makes `UBig` usable as the base integer type for the
//! carried-modulus integers of the `num-modular` ecosystem (e.g.
//! `num_prime::mint::Mint`).

use dashu_base::BitTest;
use num_modular::ModularSymbols;

use crate::{
    buffer::Buffer,
    fast_div::ConstDivisor,
    ibig::IBig,
    repr::{Repr, TypedReprRef},
    ubig::UBig,
    Sign,
};

#[inline]
fn repr_to_ubig(repr: TypedReprRef<'_>) -> UBig {
    match repr {
        TypedReprRef::RefSmall(dw) => UBig(Repr::from_dword(dw)),
        TypedReprRef::RefLarge(words) => UBig(Repr::from_buffer(Buffer::from(words))),
    }
}

/// Legendre symbol `(a | n)` via Euler's criterion.
///
/// Returns `None` if `n <= 1`, if `n` is an even composite, or if Euler's
/// criterion witnesses that `n` is composite. For `n == 2` returns `Some(0)`
/// when `a` is even and `Some(1)` when `a` is odd.
fn checked_legendre_repr(
    a_sign: Sign,
    a_mag: TypedReprRef<'_>,
    n_sign: Sign,
    n_mag: TypedReprRef<'_>,
) -> Option<i8> {
    if n_sign == Sign::Negative {
        return None;
    }
    match n_mag {
        TypedReprRef::RefSmall(0 | 1) => return None,
        TypedReprRef::RefSmall(2) => return Some(i8::from(a_mag.bit(0))),
        _ if !n_mag.bit(0) => return None,
        _ => {}
    }

    let rem = UBig(a_mag % n_mag);
    if rem.is_zero() {
        return Some(0);
    }

    let n_ubig = repr_to_ubig(n_mag);
    let exp = (&n_ubig - UBig::ONE) >> 1;
    let ring = ConstDivisor::new(n_ubig.clone());
    let r = ring.reduce(rem).pow(&exp).residue();
    if r.is_zero() {
        return Some(0);
    }
    let mut res = if r.is_one() {
        1
    } else if r + UBig::ONE == n_ubig {
        -1
    } else {
        return None;
    };
    // (-a)^((n-1)/2) = (-1)^((n-1)/2) * a^((n-1)/2), flipping the sign iff a < 0 and n ≡ 3 (mod 4).
    if a_sign == Sign::Negative && n_mag.bit(1) {
        res = -res;
    }
    Some(res)
}

/// Jacobi symbol `(a | n)` for a positive odd integer `n`.
fn jacobi_signed_odd(a_sign: Sign, a_mag: TypedReprRef<'_>, n_mag: TypedReprRef<'_>) -> i8 {
    debug_assert!(n_mag.bit(0));
    if matches!(n_mag, TypedReprRef::RefSmall(1)) {
        return 1;
    }
    if matches!(a_mag, TypedReprRef::RefSmall(0)) {
        return 0;
    }

    // (-a | n) = (-1 | n) * (a | n), where (-1 | n) = -1 iff n ≡ 3 (mod 4).
    let mut t: i8 = if a_sign == Sign::Negative && n_mag.bit(1) {
        -1
    } else {
        1
    };
    if matches!(a_mag, TypedReprRef::RefSmall(1)) {
        return t;
    }

    let mut a = UBig(a_mag % n_mag);
    let mut n = repr_to_ubig(n_mag);
    while !a.is_zero() {
        // strip factors of two from a, tracking their effect on the symbol:
        // (2|n) = -1 iff n mod 8 in {3,5}, i.e. bit 0 set and bit 1 != bit 2
        let s = a.trailing_zeros().unwrap_or(0);
        if s > 0 {
            if s & 1 == 1 && n.bit(1) != n.bit(2) {
                t = -t;
            }
            a >>= s;
        }

        // (a|n) = (n|a) * (-1)^((a-1)/2 * (n-1)/2), the extra sign is -1
        // only if both a and n are 3 mod 4
        core::mem::swap(&mut a, &mut n);
        debug_assert!(a.bit(0) && n.bit(0));
        if a.bit(1) && n.bit(1) {
            t = -t;
        }
        a %= &n;
    }
    if n.is_one() {
        t
    } else {
        0
    }
}

#[inline]
fn checked_jacobi_repr(
    a_sign: Sign,
    a_mag: TypedReprRef<'_>,
    n_sign: Sign,
    n_mag: TypedReprRef<'_>,
) -> Option<i8> {
    // the Jacobi symbol is only defined for positive odd integers
    if n_sign == Sign::Negative || !n_mag.bit(0) {
        return None;
    }
    Some(jacobi_signed_odd(a_sign, a_mag, n_mag))
}

/// Kronecker symbol `(a | n)` for arbitrary integers `a` and `n`.
fn kronecker_repr(
    a_sign: Sign,
    a_mag: TypedReprRef<'_>,
    n_sign: Sign,
    n_mag: TypedReprRef<'_>,
) -> i8 {
    if matches!(n_mag, TypedReprRef::RefSmall(0)) {
        // (a | 0) = 1 iff |a| = 1, 0 otherwise
        return i8::from(matches!(a_mag, TypedReprRef::RefSmall(1)));
    }

    let s = n_mag.trailing_zeros().unwrap();
    if s > 0 && !a_mag.bit(0) {
        // (a | 2) = 0 whenever a is even
        return 0;
    }

    // (a | -1) = -1 iff a < 0
    let mut t: i8 = if n_sign == Sign::Negative && a_sign == Sign::Negative {
        -1
    } else {
        1
    };

    // (a | 2) = (|a| | 2) = -1 iff |a| mod 8 in {3, 5}, i.e. bit 1 != bit 2
    if s & 1 == 1 && a_mag.bit(1) != a_mag.bit(2) {
        t = -t;
    }

    if s == 0 {
        t * jacobi_signed_odd(a_sign, a_mag, n_mag)
    } else {
        let n_odd = UBig(n_mag >> s);
        t * jacobi_signed_odd(a_sign, a_mag, n_odd.repr())
    }
}

impl ModularSymbols<&UBig> for UBig {
    #[inline]
    fn checked_legendre(&self, n: &UBig) -> Option<i8> {
        checked_legendre_repr(Sign::Positive, self.repr(), Sign::Positive, n.repr())
    }

    #[inline]
    fn checked_jacobi(&self, n: &UBig) -> Option<i8> {
        checked_jacobi_repr(Sign::Positive, self.repr(), Sign::Positive, n.repr())
    }

    #[inline]
    fn kronecker(&self, n: &UBig) -> i8 {
        kronecker_repr(Sign::Positive, self.repr(), Sign::Positive, n.repr())
    }
}

impl ModularSymbols<&IBig> for IBig {
    #[inline]
    fn checked_legendre(&self, n: &IBig) -> Option<i8> {
        let (a_sign, a_mag) = self.as_sign_repr();
        let (n_sign, n_mag) = n.as_sign_repr();
        checked_legendre_repr(a_sign, a_mag, n_sign, n_mag)
    }

    #[inline]
    fn checked_jacobi(&self, n: &IBig) -> Option<i8> {
        let (a_sign, a_mag) = self.as_sign_repr();
        let (n_sign, n_mag) = n.as_sign_repr();
        checked_jacobi_repr(a_sign, a_mag, n_sign, n_mag)
    }

    #[inline]
    fn kronecker(&self, n: &IBig) -> i8 {
        let (a_sign, a_mag) = self.as_sign_repr();
        let (n_sign, n_mag) = n.as_sign_repr();
        kronecker_repr(a_sign, a_mag, n_sign, n_mag)
    }
}

impl ModularSymbols<&UBig> for IBig {
    #[inline]
    fn checked_legendre(&self, n: &UBig) -> Option<i8> {
        let (a_sign, a_mag) = self.as_sign_repr();
        checked_legendre_repr(a_sign, a_mag, Sign::Positive, n.repr())
    }

    #[inline]
    fn checked_jacobi(&self, n: &UBig) -> Option<i8> {
        let (a_sign, a_mag) = self.as_sign_repr();
        checked_jacobi_repr(a_sign, a_mag, Sign::Positive, n.repr())
    }

    #[inline]
    fn kronecker(&self, n: &UBig) -> i8 {
        let (a_sign, a_mag) = self.as_sign_repr();
        kronecker_repr(a_sign, a_mag, Sign::Positive, n.repr())
    }
}
