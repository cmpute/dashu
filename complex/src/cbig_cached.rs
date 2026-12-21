//! A cached complex number — [`CBig`] with a shared constant cache attached.
//!
//! This is the complex twin of [`dashu_float::CachedFBig`]: the in-memory value is a [`CBig`], plus
//! an [`Rc<RefCell<ConstCache>>`] handle shared across a computation chain. The complex
//! transcendentals are built entirely from real [`FBig`] operations, so the *same* [`ConstCache`]
//! (π, ln2, ln10, …) is reused unchanged — there are no complex-specific constants to store.

use alloc::rc::Rc;
use core::cell::RefCell;
use core::cmp::Ordering;
use core::str::FromStr;

use dashu_base::{AbsOrd, ConversionError, ParseError};
use dashu_float::round::{mode, Round};
use dashu_float::{CachedFBig, ConstCache, FBig, Repr};
use dashu_int::{IBig, UBig, Word};

use crate::cbig::CBig;
use crate::repr::Context;

/// A complex number that carries a shared handle to a [`ConstCache`].
///
/// It is functionally a [`CBig`]: same in-memory representation (`cbig`),
/// plus an [`Rc<RefCell<ConstCache>>`] handle. The difference is that the
/// transcendental operations (`ln`, `exp`, `sin`, `cos`, …) thread that handle
/// into the underlying [`Context`] methods, so they reuse and progressively
/// extend the cached exact binary-splitting state for the real constants
/// (π, ln2, ln10, …) instead of recomputing them from scratch on every call.
///
/// `Context`/`CBig` themselves stay `Copy` + `Send` + `Sync` + `no_std` (so
/// `static_cbig!` keeps producing a `CBig`); only this cached wrapper is
/// `!Send + !Sync`, because it shares state through an `Rc<RefCell<..>>`.
/// To share one cache across threads, build an analogous type over
/// `Arc<Mutex<ConstCache>>` instead (the [`Context`] methods accept
/// `Option<&mut ConstCache>`, independent of the container).
///
/// Every value-producing operation returns a `CachedCBig` that preserves the
/// handle, so `(z + w).ln().exp()` stays cached throughout — no silent cache
/// loss. When two `CachedCBig` values with different cache handles interact in
/// a binary operation, the LHS (left-hand-side) cache is preserved in the
/// result. For `CBig op CachedCBig` (and `FBig op CachedCBig`), the
/// `CachedCBig` operand's cache is preserved.
///
/// # Examples
///
/// ```
/// use core::cell::RefCell;
/// use std::rc::Rc;
/// use dashu_cmplx::{CBig, CachedCBig, ConstCache};
/// use dashu_float::{FBig, round::mode::HalfAway};
///
/// type C = CBig<HalfAway, 10>;
/// // build a cached 1+1i from a plain CBig
/// let z = CachedCBig::from(C::from_parts(FBig::from(1), FBig::from(1)));
///
/// // ln / exp reuse the same shared cache handle
/// let _ = z.clone().ln().exp();
/// ```
pub struct CachedCBig<R: Round = mode::Zero, const B: Word = 2> {
    pub(crate) cbig: CBig<R, B>,
    pub(crate) cache: Rc<RefCell<ConstCache>>,
}

impl<R: Round, const B: Word> CachedCBig<R, B> {
    /// Wrap a [`CBig`], sharing the given cache handle.
    #[inline]
    pub fn new(value: CBig<R, B>, cache: Rc<RefCell<ConstCache>>) -> Self {
        Self { cbig: value, cache }
    }

    /// Create a [`CachedCBig`] from its real and imaginary parts, attaching a *fresh* cache.
    /// Drop-in for [`CBig::from_parts`].
    #[inline]
    pub fn from_parts(re: FBig<R, B>, im: FBig<R, B>) -> Self {
        Self::new(CBig::from_parts(re, im), Rc::new(RefCell::new(ConstCache::new())))
    }

    /// Build a `CachedCBig` from a [`CBig`] result, re-attaching this value's
    /// shared cache handle (cloned cheaply via `Rc`).
    #[inline]
    pub(crate) fn from_cbig(cbig: CBig<R, B>, cache: &Rc<RefCell<ConstCache>>) -> Self {
        Self {
            cbig,
            cache: Rc::clone(cache),
        }
    }

    /// Borrow the inner [`CBig`].
    #[inline]
    pub fn as_cbig(&self) -> &CBig<R, B> {
        &self.cbig
    }

    /// Drop the cache handle and return the underlying [`CBig`].
    #[inline]
    pub fn into_cbig(self) -> CBig<R, B> {
        self.cbig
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

    // ----- accessors (delegate to the inner CBig) -----

    /// Get the shared [`Context`] of the complex number (see [`CBig::context`]).
    #[inline]
    pub const fn context(&self) -> Context<R> {
        self.cbig.context
    }

    /// Get the precision limit (`0` = unlimited); both parts share it (see [`CBig::precision`]).
    #[inline]
    pub const fn precision(&self) -> usize {
        self.cbig.context.precision()
    }

    /// Get a reference to the real part's raw representation (see [`CBig::re`]).
    #[inline]
    pub const fn re(&self) -> &Repr<B> {
        &self.cbig.re
    }

    /// Get a reference to the imaginary part's raw representation (see [`CBig::im`]).
    #[inline]
    pub const fn im(&self) -> &Repr<B> {
        &self.cbig.im
    }

    /// Decompose into the real and imaginary parts as [`CachedFBig`]s, **sharing this value's
    /// cache handle** so transcendentals on either part stay cached.
    ///
    /// This is an intentional divergence from [`CBig::into_parts`], which returns `(FBig, FBig)`:
    /// here both parts carry the original shared cache (cheaply, via `Rc`), preserving the
    /// accumulated constant state across the decomposition.
    #[inline]
    pub fn into_parts(self) -> (CachedFBig<R, B>, CachedFBig<R, B>) {
        let (re, im) = self.cbig.into_parts();
        (CachedFBig::new(re, Rc::clone(&self.cache)), CachedFBig::new(im, self.cache))
    }

    /// Determine if the complex number is numerically zero (both parts `±0`) (see [`CBig::is_zero`]).
    #[inline]
    pub fn is_zero(&self) -> bool {
        self.cbig.is_zero()
    }

    /// Determine if either part is infinite (see [`CBig::is_infinite`]).
    #[inline]
    pub fn is_infinite(&self) -> bool {
        self.cbig.is_infinite()
    }

    /// Determine if the complex number is finite (neither part infinite) (see [`CBig::is_finite`]).
    #[inline]
    pub fn is_finite(&self) -> bool {
        self.cbig.is_finite()
    }
}

// ---------------------------------------------------------------------------
// From / Into
// ---------------------------------------------------------------------------

impl<R: Round, const B: Word> From<CBig<R, B>> for CachedCBig<R, B> {
    #[inline]
    fn from(cbig: CBig<R, B>) -> Self {
        Self::new(cbig, Rc::new(RefCell::new(ConstCache::new())))
    }
}

impl<R: Round, const B: Word> From<CachedCBig<R, B>> for CBig<R, B> {
    #[inline]
    fn from(cached: CachedCBig<R, B>) -> Self {
        cached.into_cbig()
    }
}

impl<R: Round, const B: Word> CBig<R, B> {
    /// Attach a shared cache handle, turning this [`CBig`] into a [`CachedCBig`].
    #[inline]
    pub fn into_cached(self, cache: Rc<RefCell<ConstCache>>) -> CachedCBig<R, B> {
        CachedCBig::new(self, cache)
    }
}

// ---------------------------------------------------------------------------
// FromStr / From / TryFrom
//
// Construction from an external value (string, FBig, integer, primitive float) attaches
// a *fresh* cache, exactly like `From<CBig>` above — there is no existing handle to share.
// ---------------------------------------------------------------------------

impl<R: Round, const B: Word> From<FBig<R, B>> for CachedCBig<R, B> {
    #[inline]
    fn from(re: FBig<R, B>) -> Self {
        CBig::from(re).into()
    }
}

impl<R: Round, const B: Word> From<UBig> for CachedCBig<R, B> {
    #[inline]
    fn from(v: UBig) -> Self {
        CBig::from(v).into()
    }
}

impl<R: Round, const B: Word> From<IBig> for CachedCBig<R, B> {
    #[inline]
    fn from(v: IBig) -> Self {
        CBig::from(v).into()
    }
}

macro_rules! impl_from_int_for_cached_cbig {
    ($($t:ty)*) => {$(
        impl<R: Round, const B: Word> From<$t> for CachedCBig<R, B> {
            #[inline]
            fn from(value: $t) -> Self {
                CBig::from(value).into()
            }
        }
    )*};
}
impl_from_int_for_cached_cbig!(u8 u16 u32 u64 u128 usize i8 i16 i32 i64 i128 isize);

impl<R: Round> TryFrom<f32> for CachedCBig<R, 2> {
    type Error = ConversionError;

    #[inline]
    fn try_from(value: f32) -> Result<Self, Self::Error> {
        CBig::try_from(value).map(Self::from)
    }
}

impl<R: Round> TryFrom<f64> for CachedCBig<R, 2> {
    type Error = ConversionError;

    #[inline]
    fn try_from(value: f64) -> Result<Self, Self::Error> {
        CBig::try_from(value).map(Self::from)
    }
}

impl<R: Round, const B: Word> FromStr for CachedCBig<R, B> {
    type Err = ParseError;

    #[inline]
    fn from_str(s: &str) -> Result<Self, ParseError> {
        Ok(CBig::from_str(s)?.into())
    }
}

macro_rules! impl_try_from_cached_cbig_for_int {
    ($($t:ty)*) => {$(
        impl<R: Round, const B: Word> TryFrom<CachedCBig<R, B>> for $t {
            type Error = ConversionError;

            #[inline]
            fn try_from(value: CachedCBig<R, B>) -> Result<Self, Self::Error> {
                value.cbig.try_into()
            }
        }
    )*};
}
impl_try_from_cached_cbig_for_int!(
    u8 u16 u32 u64 u128 usize i8 i16 i32 i64 i128 isize UBig IBig
);

impl<R: Round, const B: Word> TryFrom<CachedCBig<R, B>> for FBig<R, B> {
    type Error = ConversionError;

    #[inline]
    fn try_from(value: CachedCBig<R, B>) -> Result<Self, Self::Error> {
        value.cbig.try_into()
    }
}

impl<R: Round> TryFrom<CachedCBig<R, 2>> for f32 {
    type Error = ConversionError;

    #[inline]
    fn try_from(value: CachedCBig<R, 2>) -> Result<Self, Self::Error> {
        value.cbig.try_into()
    }
}

impl<R: Round> TryFrom<CachedCBig<R, 2>> for f64 {
    type Error = ConversionError;

    #[inline]
    fn try_from(value: CachedCBig<R, 2>) -> Result<Self, Self::Error> {
        value.cbig.try_into()
    }
}

// ---------------------------------------------------------------------------
// Clone / Default / Debug / Display
// ---------------------------------------------------------------------------

impl<R: Round, const B: Word> Clone for CachedCBig<R, B> {
    #[inline]
    fn clone(&self) -> Self {
        Self {
            cbig: self.cbig.clone(),
            cache: Rc::clone(&self.cache),
        }
    }
}

impl<R: Round, const B: Word> Default for CachedCBig<R, B> {
    /// Default value: `0 + 0i` with a fresh cache.
    #[inline]
    fn default() -> Self {
        Self::from(CBig::default())
    }
}

impl<R: Round, const B: Word> core::fmt::Debug for CachedCBig<R, B> {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        core::fmt::Debug::fmt(&self.cbig, f)
    }
}

// Display delegates to the inner CBig so the rendered string is identical (algebraic `a+bi`).
impl<R: Round, const B: Word> core::fmt::Display for CachedCBig<R, B> {
    #[inline]
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        core::fmt::Display::fmt(&self.cbig, f)
    }
}

// ---------------------------------------------------------------------------
// PartialEq / Eq / Ord / AbsOrd (delegate to the inner CBig — value semantics)
// ---------------------------------------------------------------------------

impl<R1: Round, R2: Round, const B: Word> PartialEq<CachedCBig<R2, B>> for CachedCBig<R1, B> {
    #[inline]
    fn eq(&self, other: &CachedCBig<R2, B>) -> bool {
        // value equality, mirroring CBig (compares the representations only).
        self.cbig.re == other.cbig.re && self.cbig.im == other.cbig.im
    }
}

impl<R: Round, const B: Word> Eq for CachedCBig<R, B> {}

impl<R1: Round, R2: Round, const B: Word> PartialOrd<CachedCBig<R2, B>> for CachedCBig<R1, B> {
    #[inline]
    fn partial_cmp(&self, other: &CachedCBig<R2, B>) -> Option<Ordering> {
        self.cbig.partial_cmp(&other.cbig)
    }
}

impl<R: Round, const B: Word> Ord for CachedCBig<R, B> {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        self.cbig.cmp(&other.cbig)
    }
}

impl<R: Round, const B: Word> AbsOrd for CachedCBig<R, B> {
    #[inline]
    fn abs_cmp(&self, other: &Self) -> Ordering {
        AbsOrd::abs_cmp(&self.cbig, &other.cbig)
    }
}
