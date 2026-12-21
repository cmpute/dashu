//! A cached floating-point number — [`FBig`] with a shared constant cache attached.

use alloc::rc::Rc;
use core::cell::RefCell;
use core::cmp::Ordering;
use core::str::FromStr;

use dashu_base::{AbsOrd, ConversionError, EstimatedLog2, ParseError, Sign, Signed};
use dashu_int::{IBig, UBig};

use crate::error::panic_unlimited_precision;
use crate::fbig::FBig;
use crate::math::cache::ConstCache;
use crate::repr::{Context, Repr, Word};
use crate::round::{mode, Round, Rounded};
use crate::utils::digit_len;

/// A floating-point number that carries a shared handle to a [`ConstCache`].
///
/// It is functionally an [`FBig`]: same in-memory representation (`fbig`),
/// plus an [`Rc<RefCell<ConstCache>>`] handle. The difference is that the
/// transcendental operations (`ln`, `exp`, `sin`, `cos`, …, `pi`, base conversion)
/// thread that handle into the underlying [`Context`] methods, so they reuse and
/// progressively extend the cached exact binary-splitting state instead of
/// recomputing constants from scratch on every call.
///
/// `Context`/`FBig` themselves stay `Copy` + `Send` + `Sync` + `no_std` (so
/// `static_fbig!` keeps working); only this cached
/// wrapper is `!Send + !Sync`, because it shares state through an `Rc<RefCell<..>>`.
/// To share one cache across threads, build an analogous type over
/// `Arc<Mutex<ConstCache>>` instead (the [`Context`] methods accept
/// `Option<&mut ConstCache>`, independent of the container).
///
/// Every value-producing operation returns a `CachedFBig` that preserves the
/// handle, so `(a + b).ln().exp()` stays cached throughout — no silent cache loss.
/// When two `CachedFBig` values with different cache handles interact in a binary
/// operation, the LHS (left-hand-side) cache is preserved in the result. For
/// `FBig op CachedFBig`, the `CachedFBig` operand's cache is preserved.
///
/// # Examples
///
/// ```
/// use core::cell::RefCell;
/// use core::str::FromStr;
/// use dashu_float::{CachedFBig, ConstCache, Context};
/// use dashu_float::round::mode::HalfAway;
/// use std::rc::Rc;
///
/// let cache = Rc::new(RefCell::new(ConstCache::new()));
/// // build a cached decimal number 1.234
/// let x = CachedFBig::<HalfAway, 10>::with_cache(
///     dashu_float::Repr::new(1234.into(), -3),
///     Context::new(50),
/// );
///
/// // ln / exp reuse the same shared cache handle
/// let _ = x.clone().ln().exp();
/// ```
pub struct CachedFBig<R: Round = mode::Zero, const B: Word = 2> {
    pub(crate) fbig: FBig<R, B>,
    pub(crate) cache: Rc<RefCell<ConstCache>>,
}

impl<R: Round, const B: Word> CachedFBig<R, B> {
    /// Wrap an [`FBig`], sharing the given cache handle.
    #[inline]
    pub fn new(value: FBig<R, B>, cache: Rc<RefCell<ConstCache>>) -> Self {
        Self { fbig: value, cache }
    }

    /// Build from raw parts, sharing the given cache handle.
    #[inline]
    pub fn from_repr(repr: Repr<B>, context: Context<R>, cache: Rc<RefCell<ConstCache>>) -> Self {
        Self {
            fbig: FBig::new(repr, context),
            cache,
        }
    }

    /// Build from raw parts with a fresh, exclusive cache.
    #[inline]
    pub fn with_cache(repr: Repr<B>, context: Context<R>) -> Self {
        Self::from_repr(repr, context, Rc::new(RefCell::new(ConstCache::new())))
    }

    /// Build a `CachedFBig` from an [`FBig`] result, re-attaching this value's
    /// shared cache handle (cloned cheaply via `Rc`).
    #[inline]
    pub(crate) fn from_fbig(fbig: FBig<R, B>, cache: &Rc<RefCell<ConstCache>>) -> Self {
        Self {
            fbig,
            cache: Rc::clone(cache),
        }
    }

    /// Borrow the inner [`FBig`].
    #[inline]
    pub fn as_fbig(&self) -> &FBig<R, B> {
        &self.fbig
    }

    /// Drop the cache handle and return the underlying [`FBig`].
    #[inline]
    pub fn into_fbig(self) -> FBig<R, B> {
        self.fbig
    }

    /// Borrow the shared constant cache immutably.
    ///
    /// Use this to inspect cache state, e.g. `cached.cache().total_terms()`.
    #[inline]
    pub fn cache(&self) -> impl core::ops::Deref<Target = ConstCache> + '_ {
        self.cache.borrow()
    }

    /// Clear all cached constant state, freeing the underlying memory.
    ///
    /// The next transcendental operation will recompute constants from scratch.
    #[inline]
    pub fn clear_cache(&self) {
        self.cache.borrow_mut().clear();
    }

    /// π at `precision` base-`B` digits, reusing/extending `cache`.
    pub fn pi(precision: usize, cache: &Rc<RefCell<ConstCache>>) -> Self {
        let fbig = {
            let mut c = cache.borrow_mut();
            Context::<R>::new(precision).pi::<B>(Some(&mut *c)).value()
        };
        Self::from_fbig(fbig, cache)
    }

    /// *e* (Euler's number) at `precision` base-`B` digits.
    ///
    /// Unlike [`pi`](Self::pi), *e* is not cached: it depends on no other constant
    /// and is reused by no operation, so there is no shared state to thread. The
    /// `cache` handle is attached only so the result is a [`CachedFBig`] whose
    /// later transcendental ops still share a cache.
    pub fn e(precision: usize, cache: &Rc<RefCell<ConstCache>>) -> Self {
        let fbig = Context::<R>::new(precision).e::<B>().value();
        Self::from_fbig(fbig, cache)
    }

    // ----- accessors -----

    /// Maximum precision set for the number (see [`FBig::precision`]).
    #[inline]
    pub const fn precision(&self) -> usize {
        self.fbig.context.precision
    }

    /// Number of significant digits (see [`FBig::digits`]).
    #[inline]
    pub fn digits(&self) -> usize {
        self.fbig.repr.digits()
    }

    /// The associated context.
    #[inline]
    pub const fn context(&self) -> Context<R> {
        self.fbig.context
    }

    /// The underlying representation.
    #[inline]
    pub const fn repr(&self) -> &Repr<B> {
        &self.fbig.repr
    }

    /// Consume and return the underlying representation.
    #[inline]
    pub fn into_repr(self) -> Repr<B> {
        self.fbig.repr
    }

    /// Sign of the number (see [`FBig::sign`]).
    #[inline]
    pub const fn sign(&self) -> Sign {
        self.fbig.repr.sign()
    }

    /// Change precision, preserving the handle (see [`FBig::with_precision`]).
    pub fn with_precision(&self, precision: usize) -> Rounded<Self> {
        self.fbig
            .clone()
            .with_precision(precision)
            .map(|f| Self::from_fbig(f, &self.cache))
    }

    /// Change rounding mode, preserving the handle (see [`FBig::with_rounding`]).
    pub fn with_rounding<NewR: Round>(&self) -> CachedFBig<NewR, B> {
        CachedFBig::from_fbig(self.fbig.clone().with_rounding::<NewR>(), &self.cache)
    }
}

impl<R: Round, const B: Word> CachedFBig<R, B> {
    /// ULP of the number (see [`FBig::ulp`]).
    pub fn ulp(&self) -> Self {
        if self.fbig.context.precision == 0 {
            panic_unlimited_precision();
        }
        let repr = Repr {
            significand: dashu_int::IBig::ONE,
            exponent: self.fbig.repr.exponent + self.fbig.repr.digits() as isize
                - self.fbig.context.precision as isize,
        };
        Self::from_repr(repr, self.fbig.context, Rc::clone(&self.cache))
    }

    /// A cheap lower bound on [`ulp`](Self::ulp) (see [`FBig::ulp_lb`]).
    pub fn ulp_lb(&self) -> Self {
        Self::from_fbig(self.fbig.ulp_lb(), &self.cache)
    }

    /// The signum (`+1`/`0`/`-1` as the same type) (see [`FBig::signum`]).
    pub fn signum(&self) -> Self {
        Self::from_fbig(self.fbig.signum(), &self.cache)
    }

    /// Split into `(integral, fractional)` parts (see [`FBig::split_at_point`]).
    pub fn split_at_point(self) -> (Self, Self) {
        let CachedFBig { fbig, cache } = self;
        let (a, b) = fbig.split_at_point();
        (Self::from_fbig(a, &cache), Self::from_fbig(b, &cache))
    }

    /// Convert to an integer (see [`FBig::to_int`]).
    pub fn to_int(&self) -> Rounded<dashu_int::IBig> {
        self.fbig.clone().to_int()
    }

    /// Convert to `f32` (see [`FBig::to_f32`]).
    pub fn to_f32(&self) -> Rounded<f32> {
        self.fbig.clone().to_f32()
    }

    /// Convert to `f64` (see [`FBig::to_f64`]).
    pub fn to_f64(&self) -> Rounded<f64> {
        self.fbig.clone().to_f64()
    }

    /// Construct from significand + exponent, with a fresh cache (see [`FBig::from_parts`]).
    pub fn from_parts(significand: dashu_int::IBig, exponent: isize) -> Self {
        let precision = digit_len::<B>(&significand).max(1);
        let repr = Repr::new(significand, exponent);
        Self::with_cache(repr, Context::new(precision))
    }
}

// ---------------------------------------------------------------------------
// From / Into
// ---------------------------------------------------------------------------

impl<R: Round, const B: Word> From<FBig<R, B>> for CachedFBig<R, B> {
    #[inline]
    fn from(fbig: FBig<R, B>) -> Self {
        Self::new(fbig, Rc::new(RefCell::new(ConstCache::new())))
    }
}

impl<R: Round, const B: Word> From<CachedFBig<R, B>> for FBig<R, B> {
    #[inline]
    fn from(cached: CachedFBig<R, B>) -> Self {
        cached.into_fbig()
    }
}

impl<R: Round, const B: Word> FBig<R, B> {
    /// Attach a shared cache handle, turning this [`FBig`] into a [`CachedFBig`].
    #[inline]
    pub fn into_cached(self, cache: Rc<RefCell<ConstCache>>) -> CachedFBig<R, B> {
        CachedFBig::new(self, cache)
    }
}

// ---------------------------------------------------------------------------
// FromStr / From / TryFrom
//
// Construction from an external value (string, integer, primitive float) attaches
// a *fresh* cache, exactly like `From<FBig>` above — there is no existing handle
// to share, and `FromStr`/`TryFrom` have no parameter for one.
// ---------------------------------------------------------------------------

impl<R: Round, const B: Word> FromStr for CachedFBig<R, B> {
    type Err = ParseError;

    #[inline]
    fn from_str(s: &str) -> Result<Self, ParseError> {
        Ok(FBig::from_str(s)?.into())
    }
}

impl<R: Round, const B: Word> From<UBig> for CachedFBig<R, B> {
    #[inline]
    fn from(n: UBig) -> Self {
        FBig::from(n).into()
    }
}

impl<R: Round, const B: Word> From<IBig> for CachedFBig<R, B> {
    #[inline]
    fn from(n: IBig) -> Self {
        FBig::from(n).into()
    }
}

macro_rules! impl_from_int_for_cached_fbig {
    ($($t:ty)*) => {$(
        impl<R: Round, const B: Word> From<$t> for CachedFBig<R, B> {
            #[inline]
            fn from(value: $t) -> Self {
                FBig::from(value).into()
            }
        }
    )*};
}
impl_from_int_for_cached_fbig!(u8 u16 u32 u64 u128 usize i8 i16 i32 i64 i128 isize);

impl<R: Round> TryFrom<f32> for CachedFBig<R, 2> {
    type Error = ConversionError;

    #[inline]
    fn try_from(value: f32) -> Result<Self, Self::Error> {
        FBig::try_from(value).map(Self::from)
    }
}

impl<R: Round> TryFrom<f64> for CachedFBig<R, 2> {
    type Error = ConversionError;

    #[inline]
    fn try_from(value: f64) -> Result<Self, Self::Error> {
        FBig::try_from(value).map(Self::from)
    }
}

macro_rules! impl_try_from_cached_fbig_for_int {
    ($($t:ty)*) => {$(
        impl<R: Round, const B: Word> TryFrom<CachedFBig<R, B>> for $t {
            type Error = ConversionError;

            #[inline]
            fn try_from(value: CachedFBig<R, B>) -> Result<Self, Self::Error> {
                value.fbig.try_into()
            }
        }
    )*};
}
impl_try_from_cached_fbig_for_int!(
    u8 u16 u32 u64 u128 usize i8 i16 i32 i64 i128 isize UBig IBig
);

impl<R: Round> TryFrom<CachedFBig<R, 2>> for f32 {
    type Error = ConversionError;

    #[inline]
    fn try_from(value: CachedFBig<R, 2>) -> Result<Self, Self::Error> {
        value.fbig.try_into()
    }
}

impl<R: Round> TryFrom<CachedFBig<R, 2>> for f64 {
    type Error = ConversionError;

    #[inline]
    fn try_from(value: CachedFBig<R, 2>) -> Result<Self, Self::Error> {
        value.fbig.try_into()
    }
}

// ---------------------------------------------------------------------------
// Clone / Default / Debug / comparisons
// ---------------------------------------------------------------------------

impl<R: Round, const B: Word> Clone for CachedFBig<R, B> {
    #[inline]
    fn clone(&self) -> Self {
        Self {
            fbig: self.fbig.clone(),
            cache: Rc::clone(&self.cache),
        }
    }
}

impl<R: Round, const B: Word> Default for CachedFBig<R, B> {
    /// Default value: 0 with a fresh cache.
    #[inline]
    fn default() -> Self {
        Self::with_cache(Repr::zero(), Context::new(0))
    }
}

impl<R: Round, const B: Word> core::fmt::Debug for CachedFBig<R, B> {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("CachedFBig")
            .field("repr", &self.fbig.repr)
            .field("precision", &self.fbig.context.precision)
            .finish()
    }
}

// ---------------------------------------------------------------------------
// Display / LowerExp / UpperExp / base-specific formatting
//
// Each delegates to the inner FBig so the rendered string is identical to FBig.
// (`Debug` above intentionally keeps the cached-specific struct form.)
// ---------------------------------------------------------------------------

impl<R: Round, const B: Word> core::fmt::Display for CachedFBig<R, B> {
    #[inline]
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        core::fmt::Display::fmt(&self.fbig, f)
    }
}

impl<R: Round, const B: Word> core::fmt::LowerExp for CachedFBig<R, B> {
    #[inline]
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        core::fmt::LowerExp::fmt(&self.fbig, f)
    }
}

impl<R: Round, const B: Word> core::fmt::UpperExp for CachedFBig<R, B> {
    #[inline]
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        core::fmt::UpperExp::fmt(&self.fbig, f)
    }
}

/// Mirror the base-specific format traits ([`core::fmt::Binary`], [`Octal`](core::fmt::Octal),
/// [`LowerHex`](core::fmt::LowerHex)/[`UpperHex`](core::fmt::UpperHex)) onto [`CachedFBig`] for
/// the bases where they
/// apply, delegating each to the inner [`FBig`]'s impl so the output matches.
macro_rules! impl_cached_fmt_with_base {
    ($base:literal, $trait:ident) => {
        impl<R: Round> core::fmt::$trait for CachedFBig<R, $base> {
            #[inline]
            fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
                core::fmt::$trait::fmt(&self.fbig, f)
            }
        }
    };
}
impl_cached_fmt_with_base!(2, Binary);
impl_cached_fmt_with_base!(2, LowerHex);
impl_cached_fmt_with_base!(2, UpperHex);
impl_cached_fmt_with_base!(8, Octal);
impl_cached_fmt_with_base!(16, LowerHex);
impl_cached_fmt_with_base!(16, UpperHex);

impl<R1: Round, R2: Round, const B: Word> PartialEq<CachedFBig<R2, B>> for CachedFBig<R1, B> {
    #[inline]
    fn eq(&self, other: &CachedFBig<R2, B>) -> bool {
        // value equality, mirroring FBig (compares the representation only).
        self.fbig.repr == other.fbig.repr
    }
}

impl<R: Round, const B: Word> Eq for CachedFBig<R, B> {}

// ---------------------------------------------------------------------------
// Ordering and the dashu-base ordering/log/sign traits
// (delegate to the inner FBig — value ordering, context ignored)
// ---------------------------------------------------------------------------

impl<R1: Round, R2: Round, const B: Word> PartialOrd<CachedFBig<R2, B>> for CachedFBig<R1, B> {
    #[inline]
    fn partial_cmp(&self, other: &CachedFBig<R2, B>) -> Option<Ordering> {
        self.fbig.partial_cmp(&other.fbig)
    }
}

impl<R: Round, const B: Word> Ord for CachedFBig<R, B> {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        self.fbig.cmp(&other.fbig)
    }
}

impl<R: Round, const B: Word> AbsOrd for CachedFBig<R, B> {
    #[inline]
    fn abs_cmp(&self, other: &Self) -> Ordering {
        AbsOrd::abs_cmp(&self.fbig, &other.fbig)
    }
}

impl<R: Round, const B: Word> AbsOrd<UBig> for CachedFBig<R, B> {
    #[inline]
    fn abs_cmp(&self, other: &UBig) -> Ordering {
        AbsOrd::abs_cmp(&self.fbig, other)
    }
}
impl<R: Round, const B: Word> AbsOrd<CachedFBig<R, B>> for UBig {
    #[inline]
    fn abs_cmp(&self, other: &CachedFBig<R, B>) -> Ordering {
        AbsOrd::abs_cmp(self, &other.fbig)
    }
}
impl<R: Round, const B: Word> AbsOrd<IBig> for CachedFBig<R, B> {
    #[inline]
    fn abs_cmp(&self, other: &IBig) -> Ordering {
        AbsOrd::abs_cmp(&self.fbig, other)
    }
}
impl<R: Round, const B: Word> AbsOrd<CachedFBig<R, B>> for IBig {
    #[inline]
    fn abs_cmp(&self, other: &CachedFBig<R, B>) -> Ordering {
        AbsOrd::abs_cmp(self, &other.fbig)
    }
}

impl<R: Round, const B: Word> Signed for CachedFBig<R, B> {
    #[inline]
    fn sign(&self) -> Sign {
        self.fbig.sign()
    }
}

impl<R: Round, const B: Word> EstimatedLog2 for CachedFBig<R, B> {
    #[inline]
    fn log2_bounds(&self) -> (f32, f32) {
        EstimatedLog2::log2_bounds(&self.fbig)
    }

    #[inline]
    fn log2_est(&self) -> f32 {
        EstimatedLog2::log2_est(&self.fbig)
    }
}
