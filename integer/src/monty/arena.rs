//! In-place Montgomery arithmetic over one scratch allocation.
//!
//! Every Montgomery product of a [`Montgomery`] value in a multi-word ring reserves its own
//! scratch space and owns its own result buffer. A workload that chains thousands of products
//! pays for both on every step. A [`MontgomeryArena`] hoists the scratch out of the loop: it is
//! created from a [`MontgomeryRepr`] by [`MontgomeryRepr::arena`], it reserves the scratch
//! space of the ring's products once, and every operation then writes its result into an
//! existing [`Value`] without allocating.

use crate::{
    arch::word::{DoubleWord, Word},
    error::panic_different_rings,
    memory::{self, Memory, MemoryAllocation},
    primitive::{extend_word, split_dword},
    ubig::UBig,
};
use alloc::vec;
use core::{
    fmt::{self, Debug, Display, Formatter},
    ptr,
};
use num_modular::Reducer;

use super::{
    add::{add_in_place_large, dbl_in_place_large, negate_in_place_large, sub_in_place_large},
    convert::IntoMontgomeryRing,
    mul::{
        mul_memory_requirement, mul_normalized_large, mul_sub_normalized_large,
        sqr_normalized_large, sqr_sub_normalized_large,
    },
    repr::{
        Montgomery, MontgomeryInner, MontgomeryLargeRepr, MontgomeryLargeVal, MontgomeryRepr,
        MontgomeryReprData,
    },
};

/// Update `x` over the three ring size classes.
///
/// The single-word and double-word rings compute in registers: `$word` and `$double` are the
/// expressions for the new raw value, with the ring bound to `r`. The multi-word ring's case is
/// the expression `$large`, which stores into `x` itself.
macro_rules! update {
    ($self:ident, $x:ident, $r:ident, $word:expr, $double:expr, $large:expr) => {{
        match $self.ring.data() {
            MontgomeryReprData::Single($r) => $x.store_small(extend_word($word)),
            MontgomeryReprData::Double($r) => $x.store_small($double),
            MontgomeryReprData::Large($r) => $large,
        }
    }};
}

/// A session for in-place Montgomery arithmetic in one ring.
///
/// The arena reserves the scratch space of the ring's Montgomery products when it is created,
/// and its operations reuse it for every result. Together with [`Value`]s — which keep their
/// storage from one operation to the next — this makes a chain of operations free of
/// allocations, where each [`Montgomery`] product would otherwise reserve scratch space and
/// allocate its result.
///
/// The operations take `&mut self`: exclusive access to the arena is what lets its scratch
/// space be handed out safely. Values only refer to the ring, so they outlive the arena and can
/// be moved between arenas of the same ring.
///
/// # When to use an arena
///
/// It pays off for multi-step workloads on a multi-word ring — ladders, chains of products,
/// exponentiation by a fixed structure. The allocations of a chain written on the
/// [`Montgomery`] operators add up to about 40% of each product at a few hundred bits, a
/// sixth at a thousand, and nothing measurable beyond a few thousand, where the reduction
/// dominates. For a one-off product, or in a single- or double-word ring whose kernels
/// already work in registers, use the operators.
///
/// # Allocations
///
/// The operations never allocate. Creating a value does: [`new_value`](Self::new_value)
/// allocates its storage on a multi-word ring, and [`value`](Self::value) and
/// [`set`](Self::set) also reduce their input into the ring. A [`Montgomery`] value enters
/// and leaves the arena without allocation, and so does [`Clone::clone_from`] on a value.
///
/// # Examples
///
/// ```
/// # use dashu_int::{monty::MontgomeryRepr, UBig};
/// use dashu_base::BitTest;
///
/// let ring = MontgomeryRepr::new(UBig::from(0x1234_5679u32));
/// let mut arena = ring.arena();
///
/// // 123^45 by square-and-multiply, reusing two values throughout. The exponent starts
/// // at 1 (x = 123), so the loop walks its remaining bits from the top.
/// let (mut x, base) = (arena.value(123u32), arena.value(123u32));
/// let exponent = UBig::from(45u8);
/// for i in (0..exponent.bit_len() - 1).rev() {
///     arena.sqr_in_place(&mut x);
///     if exponent.bit(i) {
///         arena.mul_in_place(&mut x, &base);
///     }
/// }
/// assert_eq!(x.residue(), ring.reduce(123u32).pow(&exponent).residue());
/// ```
pub struct MontgomeryArena<'a> {
    ring: &'a MontgomeryRepr,
    /// The scratch space of the ring's Montgomery products. The single- and double-word rings
    /// compute in registers, so their arena reserves nothing.
    scratch: MemoryAllocation,
}

/// A value in Montgomery form, updated in place by a [`MontgomeryArena`].
///
/// Like a [`Montgomery`] value, it's a residue in the canonical range `[0, m)` stored in
/// Montgomery form and tied to one ring; an operation mixing values of different rings panics.
/// Unlike a [`Montgomery`] value, it keeps the same storage for its whole life: operations
/// write into it, and [`clone_from`](Clone::clone_from) copies another value into it, without
/// allocating. Create values with [`MontgomeryArena::new_value`] and
/// [`MontgomeryArena::value`].
///
/// # Examples
///
/// ```
/// # use dashu_int::{monty::MontgomeryRepr, UBig};
/// let ring = MontgomeryRepr::new(UBig::from(0x1234_5679u32));
/// let mut arena = ring.arena();
/// let mut v = arena.new_value();
/// assert!(v.is_zero());
/// arena.set(&mut v, 7u8);
/// assert_eq!(v.residue(), UBig::from(7u8));
/// ```
pub struct Value<'a> {
    ring: &'a MontgomeryRepr,
    repr: ValueRepr,
}

#[derive(PartialEq, Eq)]
enum ValueRepr {
    /// A single- or double-word ring: the raw value, zero-extended to a double word.
    Small(DoubleWord),
    /// A multi-word ring: exactly as many words as the modulus.
    Large(MontgomeryLargeVal),
}

impl Clone for ValueRepr {
    #[inline]
    fn clone(&self) -> Self {
        match self {
            ValueRepr::Small(raw) => ValueRepr::Small(*raw),
            ValueRepr::Large(raw) => ValueRepr::Large(raw.clone()),
        }
    }

    /// Copies into the existing storage when the two values have the same size class.
    #[inline]
    fn clone_from(&mut self, source: &Self) {
        match (&mut *self, source) {
            (ValueRepr::Small(slot), ValueRepr::Small(raw)) => *slot = *raw,
            (ValueRepr::Large(slot), ValueRepr::Large(raw)) => slot.0.clone_from(&raw.0),
            _ => *self = source.clone(),
        }
    }
}

impl MontgomeryRepr {
    /// Create an [`MontgomeryArena`] for in-place arithmetic in this ring, reserving the
    /// scratch space of its Montgomery products once.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(0x1234_5679u32));
    /// let mut arena = ring.arena();
    /// let (mut x, y) = (arena.value(4000u32), arena.value(5000u32));
    /// arena.mul_in_place(&mut x, &y);
    /// assert_eq!(x.residue(), UBig::from(4000u32 * 5000u32 % 0x1234_5679));
    /// ```
    pub fn arena(&self) -> MontgomeryArena<'_> {
        let scratch = match self.data() {
            MontgomeryReprData::Large(r) => mul_memory_requirement(r),
            MontgomeryReprData::Single(_) | MontgomeryReprData::Double(_) => memory::zero_layout(),
        };
        MontgomeryArena {
            ring: self,
            scratch: MemoryAllocation::new(scratch),
        }
    }
}

impl Debug for MontgomeryArena<'_> {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        f.debug_struct("MontgomeryArena")
            .field("modulus", &self.ring.modulus())
            .finish()
    }
}

impl<'a> MontgomeryArena<'a> {
    /// The ring this arena computes in.
    #[inline]
    pub fn ring(&self) -> &'a MontgomeryRepr {
        self.ring
    }

    /// Create a value equal to the additive identity.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(101u8));
    /// let arena = ring.arena();
    /// assert!(arena.new_value().is_zero());
    /// ```
    pub fn new_value(&self) -> Value<'a> {
        let repr = match self.ring.data() {
            MontgomeryReprData::Single(_) | MontgomeryReprData::Double(_) => ValueRepr::Small(0),
            MontgomeryReprData::Large(r) => {
                ValueRepr::Large(MontgomeryLargeVal(vec![0; r.modulus.len()].into_boxed_slice()))
            }
        };
        Value {
            ring: self.ring,
            repr,
        }
    }

    /// Create a value equal to `x`, which is reduced into the ring first when necessary.
    ///
    /// `x` can be anything a [`MontgomeryRepr`] can [`reduce`](MontgomeryRepr::reduce).
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(101u8));
    /// let arena = ring.arena();
    /// assert_eq!(arena.value(103u8).residue(), UBig::from(2u8));
    /// assert_eq!(arena.value(-2i8).residue(), UBig::from(99u8));
    /// ```
    pub fn value<T: IntoMontgomeryRing<'a, MontgomeryRepr, RingElement = Montgomery<'a>>>(
        &self,
        x: T,
    ) -> Value<'a> {
        Value {
            ring: self.ring,
            repr: ValueRepr::from_montgomery(x.into_monty(self.ring).into_repr()),
        }
    }

    /// Set `v` to `x`, which is reduced into the ring first when necessary.
    ///
    /// This is the in-place form of [`MontgomeryArena::value`].
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(101u8));
    /// let mut arena = ring.arena();
    /// let mut v = arena.value(5u8);
    /// arena.set(&mut v, -5i8);
    /// assert_eq!(v.residue(), UBig::from(96u8));
    /// ```
    pub fn set<T: IntoMontgomeryRing<'a, MontgomeryRepr, RingElement = Montgomery<'a>>>(
        &mut self,
        v: &mut Value<'_>,
        x: T,
    ) {
        self.check(v);
        let new = x.into_monty(self.ring).into_repr();
        match (&mut v.repr, new) {
            (ValueRepr::Small(slot), MontgomeryInner::Single(raw, _)) => *slot = extend_word(raw),
            (ValueRepr::Small(slot), MontgomeryInner::Double(raw, _)) => *slot = raw,
            (ValueRepr::Large(slot), MontgomeryInner::Large(raw, _)) => slot.0.clone_from(&raw.0),
            // A value always has the size class of the ring it was created in.
            _ => unreachable!("value and ring of different size classes"),
        }
    }

    /// `x = a²`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(0x1234_5679u32));
    /// let mut arena = ring.arena();
    /// let (a, mut x) = (arena.value(4000u32), arena.new_value());
    /// arena.sqr_into(&mut x, &a);
    /// assert_eq!(x.residue(), UBig::from(4000u32 * 4000u32 % 0x1234_5679));
    /// ```
    pub fn sqr_into(&mut self, x: &mut Value<'_>, a: &Value<'_>) {
        self.check(x);
        self.check(a);
        update!(
            self,
            x,
            r,
            r.0.sqr(a.word()),
            r.0.sqr(a.small()),
            self.product_into_large(r, x, a, a, None, 0)
        );
    }

    /// `x = x²`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(0x1234_5679u32));
    /// let mut arena = ring.arena();
    /// let mut x = arena.value(4000u32);
    /// arena.sqr_in_place(&mut x);
    /// assert_eq!(x.residue(), UBig::from(4000u32 * 4000u32 % 0x1234_5679));
    /// ```
    pub fn sqr_in_place(&mut self, x: &mut Value<'_>) {
        self.check(x);
        update!(
            self,
            x,
            r,
            r.0.sqr(x.word()),
            r.0.sqr(x.small()),
            self.sqr_in_place_large(r, x, None, 0)
        );
    }

    /// `x = a * b`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(0x1234_5679u32));
    /// let mut arena = ring.arena();
    /// let (a, b, mut x) = (arena.value(4000u32), arena.value(5000u32), arena.new_value());
    /// arena.mul_into(&mut x, &a, &b);
    /// assert_eq!(x.residue(), UBig::from(4000u32 * 5000u32 % 0x1234_5679));
    /// ```
    pub fn mul_into(&mut self, x: &mut Value<'_>, a: &Value<'_>, b: &Value<'_>) {
        self.check(x);
        self.check(a);
        self.check(b);
        update!(
            self,
            x,
            r,
            r.0.mul(&a.word(), &b.word()),
            r.0.mul(&a.small(), &b.small()),
            self.product_into_large(r, x, a, b, None, 0)
        );
    }

    /// `x = x * a`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(0x1234_5679u32));
    /// let mut arena = ring.arena();
    /// let (mut x, a) = (arena.value(4000u32), arena.value(5000u32));
    /// arena.mul_in_place(&mut x, &a);
    /// assert_eq!(x.residue(), UBig::from(4000u32 * 5000u32 % 0x1234_5679));
    /// ```
    pub fn mul_in_place(&mut self, x: &mut Value<'_>, a: &Value<'_>) {
        self.check(x);
        self.check(a);
        update!(
            self,
            x,
            r,
            r.0.mul(&x.word(), &a.word()),
            r.0.mul(&x.small(), &a.small()),
            self.mul_in_place_large(r, x, a, None, 0)
        );
    }

    /// `x = a * b - c`.
    ///
    /// The subtraction is folded into the reduction of the product, so it costs no more than
    /// the product alone. When `a` and `b` are the same value the squaring kernel is used.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(0x1234_5679u32));
    /// let mut arena = ring.arena();
    /// let (a, b, c, mut x) = (arena.value(7u8), arena.value(11u8), arena.value(5u8), arena.new_value());
    /// arena.mul_sub_into(&mut x, &a, &b, &c);
    /// assert_eq!(x.residue(), UBig::from(7u8 * 11 - 5));
    /// ```
    pub fn mul_sub_into(&mut self, x: &mut Value<'_>, a: &Value<'_>, b: &Value<'_>, c: &Value<'_>) {
        self.check(x);
        self.check(a);
        self.check(b);
        self.check(c);
        update!(
            self,
            x,
            r,
            product_sub_word(&r.0, a.word(), b.word(), Some(c.word()), 1),
            product_sub_word(&r.0, a.small(), b.small(), Some(c.small()), 1),
            self.product_into_large(r, x, a, b, Some(c), 1)
        );
    }

    /// `x = x * a - c`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(0x1234_5679u32));
    /// let mut arena = ring.arena();
    /// let (mut x, a, c) = (arena.value(7u8), arena.value(11u8), arena.value(5u8));
    /// arena.mul_sub_in_place(&mut x, &a, &c);
    /// assert_eq!(x.residue(), UBig::from(7u8 * 11 - 5));
    /// ```
    pub fn mul_sub_in_place(&mut self, x: &mut Value<'_>, a: &Value<'_>, c: &Value<'_>) {
        self.check(x);
        self.check(a);
        self.check(c);
        update!(
            self,
            x,
            r,
            product_sub_word(&r.0, x.word(), a.word(), Some(c.word()), 1),
            product_sub_word(&r.0, x.small(), a.small(), Some(c.small()), 1),
            self.mul_in_place_large(r, x, a, Some(c), 1)
        );
    }

    /// `x = x² - c`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(0x1234_5679u32));
    /// let mut arena = ring.arena();
    /// let (mut x, c) = (arena.value(7u8), arena.value(5u8));
    /// arena.sqr_sub_in_place(&mut x, &c);
    /// assert_eq!(x.residue(), UBig::from(7u8 * 7 - 5));
    /// ```
    pub fn sqr_sub_in_place(&mut self, x: &mut Value<'_>, c: &Value<'_>) {
        self.check(x);
        self.check(c);
        update!(
            self,
            x,
            r,
            product_sub_word(&r.0, x.word(), x.word(), Some(c.word()), 1),
            product_sub_word(&r.0, x.small(), x.small(), Some(c.small()), 1),
            self.sqr_in_place_large(r, x, Some(c), 1)
        );
    }

    /// `x = a² - 2c`.
    ///
    /// Like [`mul_sub_into`](Self::mul_sub_into), with the subtraction folded into the
    /// reduction. The step `V ← V² − 2Q` of a Lucas sequence is of this shape.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(0x1234_5679u32));
    /// let mut arena = ring.arena();
    /// let (a, c, mut x) = (arena.value(7u8), arena.value(5u8), arena.new_value());
    /// arena.sqr_sub_dbl_into(&mut x, &a, &c);
    /// assert_eq!(x.residue(), UBig::from(7u8 * 7 - 2 * 5));
    /// ```
    pub fn sqr_sub_dbl_into(&mut self, x: &mut Value<'_>, a: &Value<'_>, c: &Value<'_>) {
        self.check(x);
        self.check(a);
        self.check(c);
        update!(
            self,
            x,
            r,
            product_sub_word(&r.0, a.word(), a.word(), Some(c.word()), 2),
            product_sub_word(&r.0, a.small(), a.small(), Some(c.small()), 2),
            self.product_into_large(r, x, a, a, Some(c), 2)
        );
    }

    /// `x = x² - 2c`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(0x1234_5679u32));
    /// let mut arena = ring.arena();
    /// let (mut x, c) = (arena.value(7u8), arena.value(5u8));
    /// arena.sqr_sub_dbl_in_place(&mut x, &c);
    /// assert_eq!(x.residue(), UBig::from(7u8 * 7 - 2 * 5));
    /// ```
    pub fn sqr_sub_dbl_in_place(&mut self, x: &mut Value<'_>, c: &Value<'_>) {
        self.check(x);
        self.check(c);
        update!(
            self,
            x,
            r,
            product_sub_word(&r.0, x.word(), x.word(), Some(c.word()), 2),
            product_sub_word(&r.0, x.small(), x.small(), Some(c.small()), 2),
            self.sqr_in_place_large(r, x, Some(c), 2)
        );
    }

    /// `x = a + b`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(101u8));
    /// let mut arena = ring.arena();
    /// let (a, b, mut x) = (arena.value(60u8), arena.value(50u8), arena.new_value());
    /// arena.add_into(&mut x, &a, &b);
    /// assert_eq!(x.residue(), UBig::from(9u8));
    /// ```
    pub fn add_into(&mut self, x: &mut Value<'_>, a: &Value<'_>, b: &Value<'_>) {
        self.check(x);
        self.check(a);
        self.check(b);
        x.copy_from(a);
        self.add_in_place(x, b);
    }

    /// `x = x + a`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(101u8));
    /// let mut arena = ring.arena();
    /// let (mut x, a) = (arena.value(60u8), arena.value(50u8));
    /// arena.add_in_place(&mut x, &a);
    /// assert_eq!(x.residue(), UBig::from(9u8));
    /// ```
    pub fn add_in_place(&mut self, x: &mut Value<'_>, a: &Value<'_>) {
        self.check(x);
        self.check(a);
        update!(
            self,
            x,
            r,
            r.0.add(&x.word(), &a.word()),
            r.0.add(&x.small(), &a.small()),
            add_in_place_large(r, x.large_mut(), a.large())
        );
    }

    /// `x = a - b`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(101u8));
    /// let mut arena = ring.arena();
    /// let (a, b, mut x) = (arena.value(50u8), arena.value(60u8), arena.new_value());
    /// arena.sub_into(&mut x, &a, &b);
    /// assert_eq!(x.residue(), UBig::from(91u8));
    /// ```
    pub fn sub_into(&mut self, x: &mut Value<'_>, a: &Value<'_>, b: &Value<'_>) {
        self.check(x);
        self.check(a);
        self.check(b);
        x.copy_from(a);
        self.sub_in_place(x, b);
    }

    /// `x = x - a`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(101u8));
    /// let mut arena = ring.arena();
    /// let (mut x, a) = (arena.value(50u8), arena.value(60u8));
    /// arena.sub_in_place(&mut x, &a);
    /// assert_eq!(x.residue(), UBig::from(91u8));
    /// ```
    pub fn sub_in_place(&mut self, x: &mut Value<'_>, a: &Value<'_>) {
        self.check(x);
        self.check(a);
        update!(
            self,
            x,
            r,
            r.0.sub(&x.word(), &a.word()),
            r.0.sub(&x.small(), &a.small()),
            sub_in_place_large(r, x.large_mut(), a.large())
        );
    }

    /// `x = -x`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(101u8));
    /// let mut arena = ring.arena();
    /// let mut x = arena.value(5u8);
    /// arena.neg_in_place(&mut x);
    /// assert_eq!(x.residue(), UBig::from(96u8));
    /// ```
    pub fn neg_in_place(&mut self, x: &mut Value<'_>) {
        self.check(x);
        update!(
            self,
            x,
            r,
            r.0.neg(x.word()),
            r.0.neg(x.small()),
            negate_in_place_large(r, x.large_mut())
        );
    }

    /// `x = 2x`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(101u8));
    /// let mut arena = ring.arena();
    /// let mut x = arena.value(60u8);
    /// arena.dbl_in_place(&mut x);
    /// assert_eq!(x.residue(), UBig::from(19u8));
    /// ```
    pub fn dbl_in_place(&mut self, x: &mut Value<'_>) {
        self.check(x);
        update!(
            self,
            x,
            r,
            r.0.dbl(x.word()),
            r.0.dbl(x.small()),
            dbl_in_place_large(r, x.large_mut())
        );
    }

    /// Panic if `v` doesn't belong to this arena's ring.
    #[inline]
    fn check(&self, v: &Value<'_>) {
        if !ptr::eq(v.ring, self.ring) {
            panic_different_rings();
        }
    }

    /// Store `a * b - times * sub` in `x` on a multi-word ring. `sub` is ignored when it's
    /// `None`, and `times` is 1 or 2 otherwise.
    fn product_into_large(
        &mut self,
        r: &MontgomeryLargeRepr,
        x: &mut Value<'_>,
        a: &Value<'_>,
        b: &Value<'_>,
        sub: Option<&Value<'_>>,
        times: u32,
    ) {
        let mut memory = self.scratch.memory();
        let sub = sub.map(|c| c.large().0.as_ref());
        let prod = product_in_memory(r, &a.large().0, &b.large().0, sub, times, &mut memory);
        x.large_mut().0.copy_from_slice(prod);
    }

    /// Store `x * a - times * sub` in `x` on a multi-word ring.
    fn mul_in_place_large(
        &mut self,
        r: &MontgomeryLargeRepr,
        x: &mut Value<'_>,
        a: &Value<'_>,
        sub: Option<&Value<'_>>,
        times: u32,
    ) {
        let mut memory = self.scratch.memory();
        let (xw, aw) = (&x.large().0, &a.large().0);
        let sub = sub.map(|c| c.large().0.as_ref());
        let prod = product_in_memory(r, xw, aw, sub, times, &mut memory);
        x.large_mut().0.copy_from_slice(prod);
    }

    /// Store `x² - times * sub` in `x` on a multi-word ring.
    fn sqr_in_place_large(
        &mut self,
        r: &MontgomeryLargeRepr,
        x: &mut Value<'_>,
        sub: Option<&Value<'_>>,
        times: u32,
    ) {
        let mut memory = self.scratch.memory();
        let xw = &x.large().0;
        let sub = sub.map(|c| c.large().0.as_ref());
        let prod = product_in_memory(r, xw, xw, sub, times, &mut memory);
        x.large_mut().0.copy_from_slice(prod);
    }
}

/// Whether `a` and `b` are the same buffer, in which case their product is a square.
fn same_buffer(a: &[Word], b: &[Word]) -> bool {
    a.as_ptr() == b.as_ptr()
}

/// The Montgomery product `a * b` minus `times * sub` in `memory`, for `s`-word operands.
/// The squaring kernel is taken when `a` and `b` are the same buffer; `sub` is ignored when
/// it's `None`, and `times` is 1 or 2 otherwise.
fn product_in_memory<'a>(
    r: &MontgomeryLargeRepr,
    a: &[Word],
    b: &[Word],
    sub: Option<&[Word]>,
    times: u32,
    memory: &'a mut Memory,
) -> &'a [Word] {
    match (same_buffer(a, b), sub) {
        (true, None) => sqr_normalized_large(r, a, memory),
        (false, None) => mul_normalized_large(r, a, b, memory),
        (true, Some(sub)) => sqr_sub_normalized_large(r, a, sub, times, memory),
        (false, Some(sub)) => mul_sub_normalized_large(r, a, b, sub, times, memory),
    }
}

/// The Montgomery product `a * b` minus `times * sub` on a register-sized ring, with the same
/// conventions as [`product_in_memory`].
fn product_sub_word<T>(reducer: &impl Reducer<T>, a: T, b: T, sub: Option<T>, times: u32) -> T {
    let prod = reducer.mul(&a, &b);
    match sub {
        None => prod,
        Some(sub) => reducer.sub(&prod, &(if times == 1 { sub } else { reducer.dbl(sub) })),
    }
}

impl ValueRepr {
    fn from_montgomery(m: MontgomeryInner<'_>) -> Self {
        match m {
            MontgomeryInner::Single(raw, _) => ValueRepr::Small(extend_word(raw)),
            MontgomeryInner::Double(raw, _) => ValueRepr::Small(raw),
            MontgomeryInner::Large(raw, _) => ValueRepr::Large(raw),
        }
    }
}

impl<'a> Value<'a> {
    /// The ring this value belongs to.
    #[inline]
    pub fn ring(&self) -> &'a MontgomeryRepr {
        self.ring
    }

    /// Whether the value is the additive identity of the ring (its residue is 0).
    #[inline]
    pub fn is_zero(&self) -> bool {
        match &self.repr {
            ValueRepr::Small(raw) => *raw == 0,
            ValueRepr::Large(raw) => raw.0.iter().all(|w| *w == 0),
        }
    }

    /// Get the residue in the range `0..m`, leaving Montgomery form.
    #[inline]
    pub fn residue(&self) -> UBig {
        self.to_montgomery().residue()
    }

    /// Copy the value into a [`Montgomery`] value, which supports the operator-based API,
    /// [`pow`](Montgomery::pow), [`inv`](Montgomery::inv) and [`sqrt`](Montgomery::sqrt).
    pub fn to_montgomery(&self) -> Montgomery<'a> {
        match (&self.repr, self.ring.data()) {
            (ValueRepr::Small(raw), MontgomeryReprData::Single(r)) => {
                Montgomery::from_single(split_dword(*raw).0, r)
            }
            (ValueRepr::Small(raw), MontgomeryReprData::Double(r)) => {
                Montgomery::from_double(*raw, r)
            }
            (ValueRepr::Large(raw), MontgomeryReprData::Large(r)) => {
                Montgomery::from_large(raw.clone(), r)
            }
            // A value always has the size class of the ring it was created in.
            _ => unreachable!("value and ring of different size classes"),
        }
    }

    /// The raw value of a single-word ring.
    #[inline]
    fn word(&self) -> Word {
        match &self.repr {
            ValueRepr::Small(raw) => split_dword(*raw).0,
            ValueRepr::Large(_) => unreachable!("value of a multi-word ring"),
        }
    }

    /// The raw value of a single- or double-word ring.
    #[inline]
    fn small(&self) -> DoubleWord {
        match &self.repr {
            ValueRepr::Small(raw) => *raw,
            ValueRepr::Large(_) => unreachable!("value of a multi-word ring"),
        }
    }

    /// Copy the value of `source` into this value's storage, keeping this value's ring.
    /// The two values must belong to the same ring.
    #[inline]
    pub(super) fn copy_from(&mut self, source: &Value<'_>) {
        self.repr.clone_from(&source.repr);
    }

    #[inline]
    fn large(&self) -> &MontgomeryLargeVal {
        match &self.repr {
            ValueRepr::Large(raw) => raw,
            ValueRepr::Small(_) => unreachable!("value of a register-sized ring"),
        }
    }

    #[inline]
    fn large_mut(&mut self) -> &mut MontgomeryLargeVal {
        match &mut self.repr {
            ValueRepr::Large(raw) => raw,
            ValueRepr::Small(_) => unreachable!("value of a register-sized ring"),
        }
    }

    #[inline]
    fn store_small(&mut self, raw: DoubleWord) {
        match &mut self.repr {
            ValueRepr::Small(slot) => *slot = raw,
            ValueRepr::Large(_) => unreachable!("value of a multi-word ring"),
        }
    }
}

impl Clone for Value<'_> {
    #[inline]
    fn clone(&self) -> Self {
        Value {
            ring: self.ring,
            repr: self.repr.clone(),
        }
    }

    /// Copies the value into the existing storage when the two values belong to rings of the
    /// same size class, so the clone of a value doesn't allocate.
    #[inline]
    fn clone_from(&mut self, source: &Self) {
        self.ring = source.ring;
        self.repr.clone_from(&source.repr);
    }
}

/// Equality within a ring.
///
/// # Panics
///
/// Panics if the two values are from different rings.
impl PartialEq for Value<'_> {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        if !ptr::eq(self.ring, other.ring) {
            panic_different_rings();
        }
        self.repr == other.repr
    }
}

impl Eq for Value<'_> {}

impl Debug for Value<'_> {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        Debug::fmt(&self.to_montgomery(), f)
    }
}

impl Display for Value<'_> {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        Display::fmt(&self.to_montgomery(), f)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_arena_is_send() {
        fn assert_send<T: Send>() {}
        assert_send::<MontgomeryArena<'_>>();
        assert_send::<Value<'_>>();
    }

    /// The squaring kernel is selected by the buffer, not by the value: passing the same value
    /// twice squares it, and two equal values or two parts of one allocation are multiplied.
    #[test]
    fn test_squaring_kernel_selection() {
        let words: [Word; 4] = [1, 2, 3, 4];
        let copy = words;
        assert!(same_buffer(&words, &words));
        assert!(!same_buffer(&words, &copy));
        assert!(!same_buffer(&words[..2], &words[2..]));
    }
}
