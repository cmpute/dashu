//! Trait definitions for operations related to rings (integer/polynomial/etc.)

/// Compute quotient and remainder at the same time.
///
/// # Examples
/// ```
/// use dashu_base::DivRem;
/// assert_eq!(23.div_rem(10), (2, 3));
/// ```
pub trait DivRem<Rhs = Self> {
    /// The type of the quotient.
    type OutputDiv;
    /// The type of the remainder.
    type OutputRem;

    /// Compute the quotient and remainder at the same time.
    fn div_rem(self, rhs: Rhs) -> (Self::OutputDiv, Self::OutputRem);
}

/// Compute quotient inplace and return remainder at the same time.
///
/// # Examples
/// ```
/// use dashu_base::DivRemAssign;
/// let mut n = 23;
/// let r = n.div_rem_assign(10);
/// assert!(n == 2 && r == 3);
/// ```
pub trait DivRemAssign<Rhs = Self> {
    /// The type of the remainder.
    type OutputRem;

    /// Divide `self` by `rhs` in place, storing the quotient in `self` and returning the remainder.
    fn div_rem_assign(&mut self, rhs: Rhs) -> Self::OutputRem;
}

/// Compute Euclidean quotient.
///
/// # Examples
/// ```
/// use dashu_base::DivEuclid;
/// assert_eq!((-23).div_euclid(10), -3);
/// ```
pub trait DivEuclid<Rhs = Self> {
    /// The type of the quotient.
    type Output;

    /// Compute the Euclidean quotient of `self / rhs`.
    fn div_euclid(self, rhs: Rhs) -> Self::Output;
}

/// Compute Euclidean remainder.
///
/// # Examples
/// ```
/// use dashu_base::RemEuclid;
/// assert_eq!((-23).rem_euclid(10), 7);
/// ```
pub trait RemEuclid<Rhs = Self> {
    /// The type of the remainder.
    type Output;

    /// Compute the non-negative Euclidean remainder of `self % rhs`.
    fn rem_euclid(self, rhs: Rhs) -> Self::Output;
}

/// Compute Euclidean quotient and remainder at the same time.
///
/// # Examples
/// ```
/// use dashu_base::DivRemEuclid;
/// assert_eq!((-23).div_rem_euclid(10), (-3, 7));
/// ```
pub trait DivRemEuclid<Rhs = Self> {
    /// The type of the quotient.
    type OutputDiv;
    /// The type of the remainder.
    type OutputRem;

    /// Compute the Euclidean quotient and remainder at the same time.
    fn div_rem_euclid(self, rhs: Rhs) -> (Self::OutputDiv, Self::OutputRem);
}

/// Exact division, re-exported from [`num-modular`](https://docs.rs/num-modular).
///
/// `DivExact<Rhs, Precompute>::div_exact(self, rhs, pre)` returns `Some(self / rhs)` when `rhs`
/// divides `self` exactly and `None` otherwise. `dashu`'s implementations use the empty
/// precomputation `Precompute = ()` (pass `&()` at the call site). For arbitrary-precision types an
/// exact division avoids the general division's normalization and remainder computation when the
/// divisor is small (e.g. `dashu-int` uses Hensel 2-adic division).
pub use num_modular::{DivExact, DivExactAssign};

/// Compute the greatest common divisor.
///
/// For negative integers, the common divisor is still kept positive.
///
/// # Examples
/// ```
/// use dashu_base::Gcd;
/// assert_eq!(12u8.gcd(10u8), 2);
/// ```
///
/// # Panics
///
/// Panics if both operands are zeros
pub trait Gcd<Rhs = Self> {
    /// The type of the greatest common divisor.
    type Output;

    /// Compute the greatest common divisor between the two operands.
    ///
    /// Panics if both operands are zeros
    fn gcd(self, rhs: Rhs) -> Self::Output;
}

/// Compute the greatest common divisor between self and the other operand, and return
/// both the common divisor `g` and the Bézout coefficients respectively.
///
/// For negative integers, the common divisor is still kept positive.
///
/// # Examples
/// ```
/// use dashu_base::{Gcd, ExtendedGcd};
/// let (g, cx, cy) = 12u8.gcd_ext(10u8);
/// assert_eq!(g, 12u8.gcd(10u8));
/// assert_eq!(g as i8, 12 * cx + 10 * cy);
/// ```
///
/// # Panics
///
/// Panics if both operands are zeros
pub trait ExtendedGcd<Rhs = Self> {
    /// The type of the greatest common divisor.
    type OutputGcd;
    /// The type of the Bézout coefficients.
    type OutputCoeff;

    /// Calculate the greatest common divisor between the two operands, returns
    /// the common divisor `g` and the Bézout coefficients respectively.
    ///
    /// Panics if both operands are zeros
    fn gcd_ext(self, rhs: Rhs) -> (Self::OutputGcd, Self::OutputCoeff, Self::OutputCoeff);
}

/// Run the Euclidean algorithm with an early stop once the remainder drops
/// to (or below) a given bound.
///
/// This is useful when only the neighborhood of a specific remainder in the
/// Euclid sequence is needed, instead of running the algorithm to the very
/// end. For example, Cornacchia's method for solving `x^2 + d*y^2 = m` only
/// needs the adjacent remainder pair of `(m, r)` at the moment when the
/// second element drops below `sqrt(m)`.
///
/// Returns the adjacent remainder pair `(prev, curr)` in the standard Euclid
/// sequence at the first position where `curr <= bound`, i.e.
/// `prev > bound >= curr`. If the second operand already satisfies the
/// bound, `(a, b)` is returned directly. If the sequence terminates
/// (`curr == 0`) before the bound is crossed, the pair `(gcd, 0)` is
/// returned.
///
/// For signed integers, the sequence runs on the absolute values: both the
/// returned remainders (and the bound) are unsigned magnitudes.
///
/// # Panics
///
/// Panics if the magnitude of `a` does not exceed that of `b`, or if the
/// magnitude of `a` does not exceed the bound.
pub trait PartialEuclid<Rhs = Self> {
    /// The type of the returned remainders (an unsigned magnitude type).
    type Output;

    /// Perform the Euclidean algorithm on `(a, b)` and stop at the first
    /// adjacent remainder pair `(prev, curr)` where `curr <= bound`.
    ///
    /// Panics if the magnitude of `a` does not exceed that of `b` or the
    /// bound
    fn partial_euclid(self, rhs: Rhs, bound: &Self::Output) -> (Self::Output, Self::Output);
}

/// Computer the floored square root of the number and return the remainder at the same time.
pub trait SquareRootRem {
    /// The type of the (floored) root and the remainder.
    type Output;

    /// Compute the floored square root together with the remainder, so that
    /// `root*root + rem == *self` and `0 <= rem <= 2*root`.
    fn sqrt_rem(&self) -> (Self::Output, Self);
}

/// Computer the floored cubic root of the number and return the remainder at the same time.
pub trait CubicRootRem {
    /// The type of the (floored) root and the remainder.
    type Output;

    /// Compute the floored cubic root together with the remainder, so that
    /// `root*root*root + rem == *self` and `0 <= rem <= 3*root*root + 3*root`.
    fn cbrt_rem(&self) -> (Self::Output, Self);
}

/// Compute the floored square root of the number and tell whether it is exact.
pub trait SquareRootExact {
    /// The type of the (floored) root.
    type Output;

    /// Compute the floored square root together with whether it is exact
    /// (`root*root == *self`).
    fn sqrt_exact(&self) -> (Self::Output, bool);

    /// Return whether the number is a perfect square.
    fn is_square(&self) -> bool;
}

/// Compute the floored cubic root of the number and tell whether it is exact.
pub trait CubicRootExact {
    /// The type of the (floored) root.
    type Output;

    /// Compute the floored cubic root together with whether it is exact
    /// (`root*root*root == *self`).
    fn cbrt_exact(&self) -> (Self::Output, bool);

    /// Return whether the number is a perfect cube.
    fn is_cube(&self) -> bool;
}

/// Compute the floored nth root of the number and tell whether it is exact.
pub trait NthRootExact {
    /// The type of the (floored) root.
    type Output;

    /// Compute the floored nth root together with whether it is exact
    /// (`root^n == *self`).
    ///
    /// # Panics
    ///
    /// Panics if `n` is zero.
    #[deprecated(
        note = "will be renamed to `nth_root` in the next version, unifying the exact-returning root interface for `sqrt`, `cbrt` and nth roots"
    )]
    fn nth_root_exact(&self, n: usize) -> (Self::Output, bool);

    /// Return whether the number is a perfect nth power.
    ///
    /// # Panics
    ///
    /// Panics if `n` is zero.
    fn is_nth_power(&self, n: usize) -> bool;
}

/// Compute the floored nth root of the number and return the remainder at the same time.
///
/// # Examples
///
/// ```
/// # use dashu_base::NthRootRem;
/// assert_eq!(100u32.nth_root_rem(3), (4, 36));
/// assert_eq!(1024u32.nth_root_rem(5), (4, 0));
/// ```
///
/// # Panics
///
/// Panics if `n` is zero.
pub trait NthRootRem {
    /// The type of the (floored) root and the remainder.
    type Output;

    /// Compute the floored nth root together with the remainder, so that
    /// `root^n + rem == *self` and `0 <= rem < (root + 1)^n - root^n`.
    ///
    /// # Panics
    ///
    /// Panics if `n` is zero.
    fn nth_root_rem(&self, n: usize) -> (Self::Output, Self);
}

mod div_rem;
mod gcd;
mod root;
pub(crate) use root::NormalizedRootRem;
