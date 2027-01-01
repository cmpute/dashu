//! Operators for [`CachedFBig`] — all binary/unary operators with cache preservation.

use alloc::rc::Rc;
use core::iter::{Product, Sum};
use core::ops::{
    Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Rem, RemAssign, Shl, ShlAssign, Shr,
    ShrAssign, Sub, SubAssign,
};

use dashu_base::{
    Abs, CubicRoot, DivEuclid, DivRemEuclid, Inverse, NthRoot, RemEuclid, Sign, SquareRoot,
};

use crate::fbig::FBig;
use crate::fbig_cached::CachedFBig;
use crate::repr::{Context, Word};
use crate::round::{mode, ErrorBounds, Round, Rounded};

// ---------------------------------------------------------------------------
// CachedFBig op CachedFBig (preserves LHS cache)
// ---------------------------------------------------------------------------

macro_rules! impl_cached_binop {
    ($Op:ident, $op:ident) => {
        impl<R: Round, const B: Word> $Op<CachedFBig<R, B>> for CachedFBig<R, B> {
            type Output = CachedFBig<R, B>;
            #[inline]
            fn $op(self, rhs: CachedFBig<R, B>) -> Self::Output {
                CachedFBig::from_fbig($Op::$op(self.fbig, rhs.fbig), &self.cache)
            }
        }
        impl<'l, R: Round, const B: Word> $Op<CachedFBig<R, B>> for &'l CachedFBig<R, B> {
            type Output = CachedFBig<R, B>;
            #[inline]
            fn $op(self, rhs: CachedFBig<R, B>) -> Self::Output {
                CachedFBig::from_fbig($Op::$op(self.fbig.clone(), rhs.fbig), &self.cache)
            }
        }
        impl<'r, R: Round, const B: Word> $Op<&'r CachedFBig<R, B>> for CachedFBig<R, B> {
            type Output = CachedFBig<R, B>;
            #[inline]
            fn $op(self, rhs: &'r CachedFBig<R, B>) -> Self::Output {
                CachedFBig::from_fbig($Op::$op(self.fbig, rhs.fbig.clone()), &self.cache)
            }
        }
        impl<'l, 'r, R: Round, const B: Word> $Op<&'r CachedFBig<R, B>> for &'l CachedFBig<R, B> {
            type Output = CachedFBig<R, B>;
            #[inline]
            fn $op(self, rhs: &'r CachedFBig<R, B>) -> Self::Output {
                CachedFBig::from_fbig($Op::$op(self.fbig.clone(), rhs.fbig.clone()), &self.cache)
            }
        }
    };
}
impl_cached_binop!(Add, add);
impl_cached_binop!(Sub, sub);
impl_cached_binop!(Mul, mul);
impl_cached_binop!(Div, div);
impl_cached_binop!(Rem, rem);

macro_rules! impl_cached_binop_assign {
    ($OpAssign:ident, $op_assign:ident, $Op:ident, $op:ident) => {
        impl<R: Round, const B: Word> $OpAssign<CachedFBig<R, B>> for CachedFBig<R, B> {
            #[inline]
            fn $op_assign(&mut self, rhs: CachedFBig<R, B>) {
                let res = $Op::$op(self.fbig.clone(), rhs.fbig);
                self.fbig = res;
            }
        }
    };
}
impl_cached_binop_assign!(AddAssign, add_assign, Add, add);
impl_cached_binop_assign!(SubAssign, sub_assign, Sub, sub);
impl_cached_binop_assign!(MulAssign, mul_assign, Mul, mul);
impl_cached_binop_assign!(DivAssign, div_assign, Div, div);
impl_cached_binop_assign!(RemAssign, rem_assign, Rem, rem);

// ---------------------------------------------------------------------------
// CachedFBig op FBig and FBig op CachedFBig (cache preserved from CachedFBig side)
// ---------------------------------------------------------------------------

macro_rules! impl_cached_binop_one_way_with_fbig {
    ($Op:ident, $op:ident) => {
        impl<R: Round, const B: Word> $Op<FBig<R, B>> for CachedFBig<R, B> {
            type Output = CachedFBig<R, B>;
            #[inline]
            fn $op(self, rhs: FBig<R, B>) -> Self::Output {
                CachedFBig::from_fbig($Op::$op(self.fbig, rhs), &self.cache)
            }
        }
        impl<'l, R: Round, const B: Word> $Op<FBig<R, B>> for &'l CachedFBig<R, B> {
            type Output = CachedFBig<R, B>;
            #[inline]
            fn $op(self, rhs: FBig<R, B>) -> Self::Output {
                CachedFBig::from_fbig($Op::$op(self.fbig.clone(), rhs), &self.cache)
            }
        }
        impl<'r, R: Round, const B: Word> $Op<&'r FBig<R, B>> for CachedFBig<R, B> {
            type Output = CachedFBig<R, B>;
            #[inline]
            fn $op(self, rhs: &FBig<R, B>) -> Self::Output {
                CachedFBig::from_fbig($Op::$op(self.fbig, rhs.clone()), &self.cache)
            }
        }
        impl<'l, 'r, R: Round, const B: Word> $Op<&'r FBig<R, B>> for &'l CachedFBig<R, B> {
            type Output = CachedFBig<R, B>;
            #[inline]
            fn $op(self, rhs: &FBig<R, B>) -> Self::Output {
                CachedFBig::from_fbig($Op::$op(self.fbig.clone(), rhs.clone()), &self.cache)
            }
        }
    };
}

macro_rules! impl_cached_binop_reverse_with_fbig {
    ($Op:ident, $op:ident) => {
        impl<R: Round, const B: Word> $Op<CachedFBig<R, B>> for FBig<R, B> {
            type Output = CachedFBig<R, B>;
            #[inline]
            fn $op(self, rhs: CachedFBig<R, B>) -> Self::Output {
                CachedFBig::from_fbig($Op::$op(self, rhs.fbig), &rhs.cache)
            }
        }
        impl<'l, R: Round, const B: Word> $Op<CachedFBig<R, B>> for &'l FBig<R, B> {
            type Output = CachedFBig<R, B>;
            #[inline]
            fn $op(self, rhs: CachedFBig<R, B>) -> Self::Output {
                CachedFBig::from_fbig($Op::$op(self.clone(), rhs.fbig), &rhs.cache)
            }
        }
        impl<'r, R: Round, const B: Word> $Op<&'r CachedFBig<R, B>> for FBig<R, B> {
            type Output = CachedFBig<R, B>;
            #[inline]
            fn $op(self, rhs: &CachedFBig<R, B>) -> Self::Output {
                CachedFBig::from_fbig($Op::$op(self, rhs.fbig.clone()), &rhs.cache)
            }
        }
        impl<'l, 'r, R: Round, const B: Word> $Op<&'r CachedFBig<R, B>> for &'l FBig<R, B> {
            type Output = CachedFBig<R, B>;
            #[inline]
            fn $op(self, rhs: &CachedFBig<R, B>) -> Self::Output {
                CachedFBig::from_fbig($Op::$op(self.clone(), rhs.fbig.clone()), &rhs.cache)
            }
        }
    };
}

impl_cached_binop_one_way_with_fbig!(Add, add);
impl_cached_binop_one_way_with_fbig!(Sub, sub);
impl_cached_binop_one_way_with_fbig!(Mul, mul);
impl_cached_binop_one_way_with_fbig!(Div, div);
impl_cached_binop_one_way_with_fbig!(Rem, rem);

impl_cached_binop_reverse_with_fbig!(Add, add);
impl_cached_binop_reverse_with_fbig!(Sub, sub);
impl_cached_binop_reverse_with_fbig!(Mul, mul);
impl_cached_binop_reverse_with_fbig!(Div, div);
impl_cached_binop_reverse_with_fbig!(Rem, rem);

// assign: CachedFBig op= FBig

macro_rules! impl_cached_binop_assign_with_fbig {
    ($OpAssign:ident, $op_assign:ident, $Op:ident, $op:ident) => {
        impl<R: Round, const B: Word> $OpAssign<FBig<R, B>> for CachedFBig<R, B> {
            #[inline]
            fn $op_assign(&mut self, rhs: FBig<R, B>) {
                self.fbig = $Op::$op(self.fbig.clone(), rhs);
            }
        }
        impl<R: Round, const B: Word> $OpAssign<&FBig<R, B>> for CachedFBig<R, B> {
            #[inline]
            fn $op_assign(&mut self, rhs: &FBig<R, B>) {
                self.fbig = $Op::$op(self.fbig.clone(), rhs.clone());
            }
        }
    };
}

impl_cached_binop_assign_with_fbig!(AddAssign, add_assign, Add, add);
impl_cached_binop_assign_with_fbig!(SubAssign, sub_assign, Sub, sub);
impl_cached_binop_assign_with_fbig!(MulAssign, mul_assign, Mul, mul);
impl_cached_binop_assign_with_fbig!(DivAssign, div_assign, Div, div);
impl_cached_binop_assign_with_fbig!(RemAssign, rem_assign, Rem, rem);

// ---------------------------------------------------------------------------
// CachedFBig op Primitive and Primitive op CachedFBig
// (delegate through the FBig-side impls above)
// ---------------------------------------------------------------------------

macro_rules! impl_cached_binop_one_way_with_primitive {
    ($Op:ident, $op:ident, $target:ty) => {
        impl<R: Round, const B: Word> $Op<$target> for CachedFBig<R, B> {
            type Output = CachedFBig<R, B>;
            #[inline]
            fn $op(self, rhs: $target) -> Self::Output {
                let rhs = self.fbig.integer_operand(FBig::<R, B>::from(rhs));
                self.$op(rhs)
            }
        }
        impl<'l, R: Round, const B: Word> $Op<$target> for &'l CachedFBig<R, B> {
            type Output = CachedFBig<R, B>;
            #[inline]
            fn $op(self, rhs: $target) -> Self::Output {
                let rhs = self.fbig.integer_operand(FBig::<R, B>::from(rhs));
                self.$op(rhs)
            }
        }
        impl<'r, R: Round, const B: Word> $Op<&'r $target> for CachedFBig<R, B> {
            type Output = CachedFBig<R, B>;
            #[inline]
            fn $op(self, rhs: &$target) -> Self::Output {
                let rhs = self.fbig.integer_operand(FBig::<R, B>::from(rhs.clone()));
                self.$op(rhs)
            }
        }
        impl<'l, 'r, R: Round, const B: Word> $Op<&'r $target> for &'l CachedFBig<R, B> {
            type Output = CachedFBig<R, B>;
            #[inline]
            fn $op(self, rhs: &$target) -> Self::Output {
                let rhs = self.fbig.integer_operand(FBig::<R, B>::from(rhs.clone()));
                self.$op(rhs)
            }
        }
    };
}

macro_rules! impl_cached_binop_reverse_with_primitive {
    ($Op:ident, $op:ident, $target:ty) => {
        impl<R: Round, const B: Word> $Op<CachedFBig<R, B>> for $target {
            type Output = CachedFBig<R, B>;
            #[inline]
            fn $op(self, rhs: CachedFBig<R, B>) -> Self::Output {
                let lhs = rhs.fbig.integer_operand(FBig::<R, B>::from(self));
                lhs.$op(rhs)
            }
        }
        impl<'l, R: Round, const B: Word> $Op<CachedFBig<R, B>> for &'l $target {
            type Output = CachedFBig<R, B>;
            #[inline]
            fn $op(self, rhs: CachedFBig<R, B>) -> Self::Output {
                let lhs = rhs.fbig.integer_operand(FBig::<R, B>::from(self.clone()));
                lhs.$op(rhs)
            }
        }
        impl<'r, R: Round, const B: Word> $Op<&'r CachedFBig<R, B>> for $target {
            type Output = CachedFBig<R, B>;
            #[inline]
            fn $op(self, rhs: &CachedFBig<R, B>) -> Self::Output {
                let lhs = rhs.fbig.integer_operand(FBig::<R, B>::from(self));
                lhs.$op(rhs)
            }
        }
        impl<'l, 'r, R: Round, const B: Word> $Op<&'r CachedFBig<R, B>> for &'l $target {
            type Output = CachedFBig<R, B>;
            #[inline]
            fn $op(self, rhs: &CachedFBig<R, B>) -> Self::Output {
                let lhs = rhs.fbig.integer_operand(FBig::<R, B>::from(self.clone()));
                lhs.$op(rhs)
            }
        }
    };
}

macro_rules! impl_cached_binop_assign_with_primitive {
    ($OpAssign:ident, $op_assign:ident, $Op:ident, $op:ident, $target:ty) => {
        impl<R: Round, const B: Word> $OpAssign<$target> for CachedFBig<R, B> {
            #[inline]
            fn $op_assign(&mut self, rhs: $target) {
                let rhs = self.fbig.integer_operand(FBig::<R, B>::from(rhs));
                self.$op_assign(rhs);
            }
        }
        impl<R: Round, const B: Word> $OpAssign<&$target> for CachedFBig<R, B> {
            #[inline]
            fn $op_assign(&mut self, rhs: &$target) {
                let rhs = self.fbig.integer_operand(FBig::<R, B>::from(rhs.clone()));
                self.$op_assign(rhs);
            }
        }
    };
}

macro_rules! impl_cached_binop_with_primitives {
    ($Op:ident, $op:ident $(, $t:ty)*) => {
        $(
            impl_cached_binop_one_way_with_primitive!($Op, $op, $t);
            impl_cached_binop_reverse_with_primitive!($Op, $op, $t);
        )*
    };
}

macro_rules! impl_cached_binop_assign_with_primitives {
    ($OpAssign:ident, $op_assign:ident, $Op:ident, $op:ident $(, $t:ty)*) => {
        $(
            impl_cached_binop_assign_with_primitive!($OpAssign, $op_assign, $Op, $op, $t);
        )*
    };
}

// Unsigned
impl_cached_binop_with_primitives!(Add, add, u8, u16, u32, u64, u128, usize, dashu_int::UBig);
impl_cached_binop_with_primitives!(Sub, sub, u8, u16, u32, u64, u128, usize, dashu_int::UBig);
impl_cached_binop_with_primitives!(Mul, mul, u8, u16, u32, u64, u128, usize, dashu_int::UBig);
impl_cached_binop_with_primitives!(Div, div, u8, u16, u32, u64, u128, usize, dashu_int::UBig);
impl_cached_binop_with_primitives!(Rem, rem, u8, u16, u32, u64, u128, usize, dashu_int::UBig);

// Signed
impl_cached_binop_with_primitives!(Add, add, i8, i16, i32, i64, i128, isize, dashu_int::IBig);
impl_cached_binop_with_primitives!(Sub, sub, i8, i16, i32, i64, i128, isize, dashu_int::IBig);
impl_cached_binop_with_primitives!(Mul, mul, i8, i16, i32, i64, i128, isize, dashu_int::IBig);
impl_cached_binop_with_primitives!(Div, div, i8, i16, i32, i64, i128, isize, dashu_int::IBig);
impl_cached_binop_with_primitives!(Rem, rem, i8, i16, i32, i64, i128, isize, dashu_int::IBig);

// Assign variants
#[rustfmt::skip]
impl_cached_binop_assign_with_primitives!(AddAssign, add_assign, Add, add,
    u8, u16, u32, u64, u128, usize, dashu_int::UBig,
    i8, i16, i32, i64, i128, isize, dashu_int::IBig);
#[rustfmt::skip]
impl_cached_binop_assign_with_primitives!(SubAssign, sub_assign, Sub, sub,
    u8, u16, u32, u64, u128, usize, dashu_int::UBig,
    i8, i16, i32, i64, i128, isize, dashu_int::IBig);
#[rustfmt::skip]
impl_cached_binop_assign_with_primitives!(MulAssign, mul_assign, Mul, mul,
    u8, u16, u32, u64, u128, usize, dashu_int::UBig,
    i8, i16, i32, i64, i128, isize, dashu_int::IBig);
#[rustfmt::skip]
impl_cached_binop_assign_with_primitives!(DivAssign, div_assign, Div, div,
    u8, u16, u32, u64, u128, usize, dashu_int::UBig,
    i8, i16, i32, i64, i128, isize, dashu_int::IBig);
#[rustfmt::skip]
impl_cached_binop_assign_with_primitives!(RemAssign, rem_assign, Rem, rem,
    u8, u16, u32, u64, u128, usize, dashu_int::UBig,
    i8, i16, i32, i64, i128, isize, dashu_int::IBig);

// ---------------------------------------------------------------------------
// Unary operators
// ---------------------------------------------------------------------------

impl<R: Round, const B: Word> Neg for CachedFBig<R, B> {
    type Output = CachedFBig<R, B>;
    #[inline]
    fn neg(self) -> Self::Output {
        CachedFBig::from_fbig(-self.fbig, &self.cache)
    }
}

impl<R: Round, const B: Word> Neg for &CachedFBig<R, B> {
    type Output = CachedFBig<R, B>;
    #[inline]
    fn neg(self) -> Self::Output {
        CachedFBig::from_fbig(-&self.fbig, &self.cache)
    }
}

impl<R: Round, const B: Word> Abs for CachedFBig<R, B> {
    type Output = CachedFBig<R, B>;
    #[inline]
    fn abs(self) -> Self::Output {
        CachedFBig::from_fbig(Abs::abs(self.fbig), &self.cache)
    }
}

// ---------------------------------------------------------------------------
// Shifts (preserve the cache handle)
// ---------------------------------------------------------------------------

impl<R: Round, const B: Word> Shl<isize> for CachedFBig<R, B> {
    type Output = Self;
    #[inline]
    fn shl(self, rhs: isize) -> Self::Output {
        CachedFBig::from_fbig(self.fbig << rhs, &self.cache)
    }
}

impl<R: Round, const B: Word> ShlAssign<isize> for CachedFBig<R, B> {
    #[inline]
    fn shl_assign(&mut self, rhs: isize) {
        self.fbig <<= rhs;
    }
}

impl<R: Round, const B: Word> Shr<isize> for CachedFBig<R, B> {
    type Output = Self;
    #[inline]
    fn shr(self, rhs: isize) -> Self::Output {
        CachedFBig::from_fbig(self.fbig >> rhs, &self.cache)
    }
}

impl<R: Round, const B: Word> ShrAssign<isize> for CachedFBig<R, B> {
    #[inline]
    fn shr_assign(&mut self, rhs: isize) {
        self.fbig >>= rhs;
    }
}

// ---------------------------------------------------------------------------
// Sign multiplication (preserve the cache handle; mirrors FBig's Mul<Sign>)
// ---------------------------------------------------------------------------

impl<R: Round, const B: Word> Mul<Sign> for CachedFBig<R, B> {
    type Output = Self;
    #[inline]
    fn mul(self, rhs: Sign) -> Self::Output {
        CachedFBig::from_fbig(self.fbig * rhs, &self.cache)
    }
}

impl<R: Round, const B: Word> Mul<CachedFBig<R, B>> for Sign {
    type Output = CachedFBig<R, B>;
    #[inline]
    fn mul(self, rhs: CachedFBig<R, B>) -> Self::Output {
        CachedFBig::from_fbig(self * rhs.fbig, &rhs.cache)
    }
}

impl<R: Round, const B: Word> MulAssign<Sign> for CachedFBig<R, B> {
    #[inline]
    fn mul_assign(&mut self, rhs: Sign) {
        self.fbig *= rhs;
    }
}

// ---------------------------------------------------------------------------
// Root / Euclid / Inverse traits (delegate to the inner FBig, preserve cache)
// ---------------------------------------------------------------------------

impl<R: ErrorBounds, const B: Word> SquareRoot for CachedFBig<R, B> {
    type Output = Self;
    #[inline]
    fn sqrt(&self) -> Self::Output {
        CachedFBig::from_fbig(SquareRoot::sqrt(&self.fbig), &self.cache)
    }
}

impl<R: Round, const B: Word> CubicRoot for CachedFBig<R, B> {
    type Output = Self;
    #[inline]
    fn cbrt(&self) -> Self::Output {
        CachedFBig::from_fbig(CubicRoot::cbrt(&self.fbig), &self.cache)
    }
}

impl<R: Round, const B: Word> NthRoot for CachedFBig<R, B> {
    type Output = Self;
    #[inline]
    fn nth_root(&self, n: usize) -> Self::Output {
        CachedFBig::from_fbig(NthRoot::nth_root(&self.fbig, n), &self.cache)
    }
}

// DivEuclid — all four ownership combinations (clone refs to owned FBig, then delegate).
impl<R: Round, const B: Word> DivEuclid<CachedFBig<R, B>> for CachedFBig<R, B> {
    type Output = dashu_int::IBig;
    #[inline]
    fn div_euclid(self, rhs: CachedFBig<R, B>) -> Self::Output {
        DivEuclid::div_euclid(self.fbig, rhs.fbig)
    }
}
impl<'r, R: Round, const B: Word> DivEuclid<&'r CachedFBig<R, B>> for CachedFBig<R, B> {
    type Output = dashu_int::IBig;
    #[inline]
    fn div_euclid(self, rhs: &'r CachedFBig<R, B>) -> Self::Output {
        DivEuclid::div_euclid(self.fbig, rhs.fbig.clone())
    }
}
impl<R: Round, const B: Word> DivEuclid<CachedFBig<R, B>> for &CachedFBig<R, B> {
    type Output = dashu_int::IBig;
    #[inline]
    fn div_euclid(self, rhs: CachedFBig<R, B>) -> Self::Output {
        DivEuclid::div_euclid(self.fbig.clone(), rhs.fbig)
    }
}
impl<'r, R: Round, const B: Word> DivEuclid<&'r CachedFBig<R, B>> for &CachedFBig<R, B> {
    type Output = dashu_int::IBig;
    #[inline]
    fn div_euclid(self, rhs: &'r CachedFBig<R, B>) -> Self::Output {
        DivEuclid::div_euclid(self.fbig.clone(), rhs.fbig.clone())
    }
}

// RemEuclid — all four ownership combinations (result keeps the LHS cache).
impl<R: Round, const B: Word> RemEuclid<CachedFBig<R, B>> for CachedFBig<R, B> {
    type Output = CachedFBig<R, B>;
    #[inline]
    fn rem_euclid(self, rhs: CachedFBig<R, B>) -> Self::Output {
        CachedFBig::from_fbig(RemEuclid::rem_euclid(self.fbig, rhs.fbig), &self.cache)
    }
}
impl<'r, R: Round, const B: Word> RemEuclid<&'r CachedFBig<R, B>> for CachedFBig<R, B> {
    type Output = CachedFBig<R, B>;
    #[inline]
    fn rem_euclid(self, rhs: &'r CachedFBig<R, B>) -> Self::Output {
        CachedFBig::from_fbig(RemEuclid::rem_euclid(self.fbig, rhs.fbig.clone()), &self.cache)
    }
}
impl<R: Round, const B: Word> RemEuclid<CachedFBig<R, B>> for &CachedFBig<R, B> {
    type Output = CachedFBig<R, B>;
    #[inline]
    fn rem_euclid(self, rhs: CachedFBig<R, B>) -> Self::Output {
        CachedFBig::from_fbig(RemEuclid::rem_euclid(self.fbig.clone(), rhs.fbig), &self.cache)
    }
}
impl<'r, R: Round, const B: Word> RemEuclid<&'r CachedFBig<R, B>> for &CachedFBig<R, B> {
    type Output = CachedFBig<R, B>;
    #[inline]
    fn rem_euclid(self, rhs: &'r CachedFBig<R, B>) -> Self::Output {
        CachedFBig::from_fbig(
            RemEuclid::rem_euclid(self.fbig.clone(), rhs.fbig.clone()),
            &self.cache,
        )
    }
}

// DivRemEuclid — all four ownership combinations (rem keeps the LHS cache).
impl<R: Round, const B: Word> DivRemEuclid<CachedFBig<R, B>> for CachedFBig<R, B> {
    type OutputDiv = dashu_int::IBig;
    type OutputRem = CachedFBig<R, B>;
    #[inline]
    fn div_rem_euclid(self, rhs: CachedFBig<R, B>) -> (Self::OutputDiv, Self::OutputRem) {
        let (q, r) = DivRemEuclid::div_rem_euclid(self.fbig, rhs.fbig);
        (q, CachedFBig::from_fbig(r, &self.cache))
    }
}
impl<'r, R: Round, const B: Word> DivRemEuclid<&'r CachedFBig<R, B>> for CachedFBig<R, B> {
    type OutputDiv = dashu_int::IBig;
    type OutputRem = CachedFBig<R, B>;
    #[inline]
    fn div_rem_euclid(self, rhs: &'r CachedFBig<R, B>) -> (Self::OutputDiv, Self::OutputRem) {
        let (q, r) = DivRemEuclid::div_rem_euclid(self.fbig, rhs.fbig.clone());
        (q, CachedFBig::from_fbig(r, &self.cache))
    }
}
impl<R: Round, const B: Word> DivRemEuclid<CachedFBig<R, B>> for &CachedFBig<R, B> {
    type OutputDiv = dashu_int::IBig;
    type OutputRem = CachedFBig<R, B>;
    #[inline]
    fn div_rem_euclid(self, rhs: CachedFBig<R, B>) -> (Self::OutputDiv, Self::OutputRem) {
        let (q, r) = DivRemEuclid::div_rem_euclid(self.fbig.clone(), rhs.fbig);
        (q, CachedFBig::from_fbig(r, &self.cache))
    }
}
impl<'r, R: Round, const B: Word> DivRemEuclid<&'r CachedFBig<R, B>> for &CachedFBig<R, B> {
    type OutputDiv = dashu_int::IBig;
    type OutputRem = CachedFBig<R, B>;
    #[inline]
    fn div_rem_euclid(self, rhs: &'r CachedFBig<R, B>) -> (Self::OutputDiv, Self::OutputRem) {
        let (q, r) = DivRemEuclid::div_rem_euclid(self.fbig.clone(), rhs.fbig.clone());
        (q, CachedFBig::from_fbig(r, &self.cache))
    }
}

impl<R: Round, const B: Word> Inverse for CachedFBig<R, B> {
    type Output = Self;
    #[inline]
    fn inv(self) -> Self::Output {
        CachedFBig::from_fbig(Inverse::inv(self.fbig), &self.cache)
    }
}

// ---------------------------------------------------------------------------
// Sum / Product
//
// The value computation is delegated to FBig's impls — so `Sum` inherits the
// correctly-rounded `precise_sum` (exact accumulate, round once). The result
// keeps the first element's cache handle. An empty iterator has no handle to keep, so it gets
// a fresh cache around the identity: `0` for `Sum`, `1` for `Product`.
// ---------------------------------------------------------------------------

impl<R: Round, const B: Word> Sum for CachedFBig<R, B> {
    fn sum<I: Iterator<Item = Self>>(mut iter: I) -> Self {
        match iter.next() {
            Some(first) => {
                let cache = Rc::clone(&first.cache);
                let fbig: FBig<R, B> = core::iter::once(first.fbig)
                    .chain(iter.map(|c| c.fbig))
                    .sum();
                CachedFBig::from_fbig(fbig, &cache)
            }
            None => Self::default(),
        }
    }
}

impl<'a, R: Round, const B: Word> Sum<&'a CachedFBig<R, B>> for CachedFBig<R, B> {
    fn sum<I: Iterator<Item = &'a CachedFBig<R, B>>>(mut iter: I) -> Self {
        match iter.next() {
            Some(first) => {
                let cache = Rc::clone(&first.cache);
                let fbig: FBig<R, B> = core::iter::once(first.fbig.clone())
                    .chain(iter.map(|c| c.fbig.clone()))
                    .sum();
                CachedFBig::from_fbig(fbig, &cache)
            }
            None => Self::default(),
        }
    }
}

impl<R: Round, const B: Word> Product for CachedFBig<R, B> {
    fn product<I: Iterator<Item = Self>>(mut iter: I) -> Self {
        match iter.next() {
            Some(first) => {
                let cache = Rc::clone(&first.cache);
                let fbig: FBig<R, B> = core::iter::once(first.fbig)
                    .chain(iter.map(|c| c.fbig))
                    .product();
                CachedFBig::from_fbig(fbig, &cache)
            }
            None => Self::from(FBig::ONE),
        }
    }
}

impl<'a, R: Round, const B: Word> Product<&'a CachedFBig<R, B>> for CachedFBig<R, B> {
    fn product<I: Iterator<Item = &'a CachedFBig<R, B>>>(mut iter: I) -> Self {
        match iter.next() {
            Some(first) => {
                let cache = Rc::clone(&first.cache);
                let fbig: FBig<R, B> = core::iter::once(first.fbig.clone())
                    .chain(iter.map(|c| c.fbig.clone()))
                    .product();
                CachedFBig::from_fbig(fbig, &cache)
            }
            None => Self::from(FBig::ONE),
        }
    }
}

// ---------------------------------------------------------------------------
// Math functions (forward to Context / FBig, preserve cache handle)
// ---------------------------------------------------------------------------

/// Forward a unary transcendental to its [`Context`] method, panicking on error and re-attaching
/// the cache handle. The context method returns an [`FpResult`](crate::error::FpResult) whose
/// rounding flag is dropped by
/// [`unwrap_fp`](crate::Context::unwrap_fp); the cached wrapper never surfaces it.
macro_rules! forward_to_context {
    ($name:ident) => {
        #[doc = concat!("See [`FBig::", stringify!($name), "`].")]
        #[inline]
        pub fn $name(&self) -> CachedFBig<R, B> {
            let mut c = self.cache.borrow_mut();
            let fbig = self
                .fbig
                .context
                .unwrap_fp(self.fbig.context.$name::<B>(&self.fbig.repr, Some(&mut *c)));
            CachedFBig::from_fbig(fbig, &self.cache)
        }
    };
}

// The ×u family: same shape as [`forward_to_context!`] plus the `u: usize` divisor argument
// (the plain macro cannot forward extra parameters).
macro_rules! forward_to_context_u {
    ($name:ident) => {
        #[doc = concat!("See [`FBig::", stringify!($name), "`].")]
        #[inline]
        pub fn $name(&self, u: usize) -> CachedFBig<R, B> {
            let mut c = self.cache.borrow_mut();
            let fbig = self.fbig.context.unwrap_fp(self.fbig.context.$name::<B>(
                &self.fbig.repr,
                u,
                Some(&mut *c),
            ));
            CachedFBig::from_fbig(fbig, &self.cache)
        }
    };
}

/// Forward a unary function that delegates to the inner [`FBig`] (no cache needed).
macro_rules! forward_to_fbig {
    ($name:ident) => {
        #[doc = concat!("See [`FBig::", stringify!($name), "`].")]
        #[inline]
        pub fn $name(&self) -> CachedFBig<R, B> {
            CachedFBig::from_fbig(self.fbig.clone().$name(), &self.cache)
        }
    };
    ($name:ident($arg:ident: $arg_ty:ty)) => {
        #[doc = concat!("See [`FBig::", stringify!($name), "`].")]
        #[inline]
        pub fn $name(&self, $arg: $arg_ty) -> CachedFBig<R, B> {
            CachedFBig::from_fbig(self.fbig.clone().$name($arg), &self.cache)
        }
    };
}

/// Forward a base conversion that maps `Rounded<FBig<OtherR, OtherB>>` to
/// `Rounded<CachedFBig<...>>`, preserving the cache handle.
macro_rules! forward_to_fbig_rounded {
    ($name:ident, $target:ty, $method:ident) => {
        #[doc = concat!("See [`FBig::", stringify!($name), "`].")]
        #[inline]
        pub fn $name(&self) -> Rounded<$target> {
            self.fbig
                .$method()
                .map(|f| <$target>::from_fbig(f, &self.cache))
        }
    };
}

impl<R: Round, const B: Word> CachedFBig<R, B> {
    forward_to_fbig!(inv);
    forward_to_fbig!(sqr);
    forward_to_fbig!(cubic);
    forward_to_fbig!(round);
    forward_to_fbig!(trunc);
    forward_to_fbig!(ceil);
    forward_to_fbig!(floor);
    forward_to_fbig!(fract);
    forward_to_fbig!(nth_root(n: usize));

    /// Round to the nearest multiple of `BASE^exp` (see [`FBig::quantize`]).
    pub fn quantize(&self, exp: isize) -> Rounded<Self> {
        self.fbig
            .quantize(exp)
            .map(|f| Self::from_fbig(f, &self.cache))
    }

    forward_to_fbig_rounded!(to_decimal, CachedFBig<mode::HalfAway, 10>, to_decimal);
    forward_to_fbig_rounded!(to_binary, CachedFBig<mode::Zero, 2>, to_binary);

    /// Convert to another base, preserving the handle (see [`FBig::with_base`]).
    #[allow(non_upper_case_globals)]
    pub fn with_base<const NewB: Word>(self) -> Rounded<CachedFBig<R, NewB>> {
        let CachedFBig { fbig, cache } = self;
        fbig.with_base::<NewB>()
            .map(|f| CachedFBig::from_fbig(f, &cache))
    }

    /// Convert to another base at a given precision, preserving the handle
    /// (see [`FBig::with_base_and_precision`]).
    #[allow(non_upper_case_globals)]
    pub fn with_base_and_precision<const NewB: Word>(
        self,
        precision: usize,
    ) -> Rounded<CachedFBig<R, NewB>> {
        let CachedFBig { fbig, cache } = self;
        fbig.with_base_and_precision::<NewB>(precision)
            .map(|f| CachedFBig::from_fbig(f, &cache))
    }
}

// Transcendentals that route through the Ziv-backed (or Ziv-dependent) Context methods require
// `R: ErrorBounds` for their correctness guarantee.
impl<R: ErrorBounds, const B: Word> CachedFBig<R, B> {
    forward_to_fbig!(sqrt);
    forward_to_fbig!(powi(exp: dashu_int::IBig));
    forward_to_context!(ln);
    forward_to_context!(ln_1p);
    forward_to_context!(log2);
    forward_to_context!(log10);
    forward_to_context!(exp);
    forward_to_context!(exp_m1);

    forward_to_context!(sinh);
    forward_to_context!(cosh);
    forward_to_context!(tanh);
    forward_to_context!(asinh);
    forward_to_context!(acosh);
    forward_to_context!(atanh);
    forward_to_context!(sinh_pi);
    forward_to_context!(cosh_pi);

    forward_to_context!(sin);
    forward_to_context!(cos);
    forward_to_context!(tan);
    forward_to_context!(asin);
    forward_to_context!(acos);
    forward_to_context!(atan);
    forward_to_context!(sin_pi);
    forward_to_context!(cos_pi);
    forward_to_context!(tan_pi);

    forward_to_context_u!(sin_unit);
    forward_to_context_u!(cos_unit);
    forward_to_context_u!(tan_unit);
    forward_to_context_u!(asin_unit);
    forward_to_context_u!(acos_unit);
    forward_to_context_u!(atan_unit);

    /// Fused multiply–add (see [`FBig::fma`](crate::FBig::fma)). Preserves the
    /// LHS (`self`) cache handle; the `b`/`c` caches are dropped, matching the
    /// binary-op convention. FMA uses no cached constant.
    pub fn fma(&self, b: &Self, c: &Self, sign: Sign) -> Self {
        Self::from_fbig(self.fbig.fma(&b.fbig, &c.fbig, sign), &self.cache)
    }

    /// Sine and cosine together (see [`FBig::sin_cos`]).
    pub fn sin_cos(&self) -> (Self, Self) {
        let mut guard = self.cache.borrow_mut();
        let cache = Some(&mut *guard);
        let (s, c) = self.fbig.context.sin_cos::<B>(&self.fbig.repr, cache);
        (
            Self::from_fbig(self.fbig.context.unwrap_fp(s), &self.cache),
            Self::from_fbig(self.fbig.context.unwrap_fp(c), &self.cache),
        )
    }

    /// Sine and cosine of the value multiplied by π together (see [`FBig::sin_cos_pi`]).
    pub fn sin_cos_pi(&self) -> (Self, Self) {
        self.sin_cos_pi_shared(2)
    }

    /// Sine and cosine of `self·2π/u` together (see [`FBig::sin_cos_unit`]).
    pub fn sin_cos_unit(&self, u: usize) -> (Self, Self) {
        self.sin_cos_pi_shared(u)
    }

    /// Shared body of `sin_cos_pi`/`sin_cos_unit` (the former is the u = 2 case).
    fn sin_cos_pi_shared(&self, u: usize) -> (Self, Self) {
        let mut guard = self.cache.borrow_mut();
        let cache = Some(&mut *guard);
        let (s, c) = self
            .fbig
            .context
            .sin_cos_unit::<B>(&self.fbig.repr, u, cache);
        (
            Self::from_fbig(self.fbig.context.unwrap_fp(s), &self.cache),
            Self::from_fbig(self.fbig.context.unwrap_fp(c), &self.cache),
        )
    }

    /// `atan2_unit(y, x, u)` (see [`FBig::atan2_unit`]).
    pub fn atan2_unit(&self, x: &Self, u: usize) -> Self {
        let mut c = self.cache.borrow_mut();
        let fbig = self
            .fbig
            .context
            .unwrap_fp(self.fbig.context.atan2_unit::<B>(
                &self.fbig.repr,
                &x.fbig.repr,
                u,
                Some(&mut *c),
            ));
        Self::from_fbig(fbig, &self.cache)
    }

    /// `atan2(y, x)` (see [`FBig::atan2`]).
    pub fn atan2(&self, x: &Self) -> Self {
        let mut c = self.cache.borrow_mut();
        let fbig = self.fbig.context.unwrap_fp(self.fbig.context.atan2::<B>(
            &self.fbig.repr,
            &x.fbig.repr,
            Some(&mut *c),
        ));
        Self::from_fbig(fbig, &self.cache)
    }

    /// `self^exp` (see [`FBig::powf`]).
    pub fn powf(&self, exp: &Self) -> Self {
        let context = Context::max(self.fbig.context, exp.fbig.context);
        let mut c = self.cache.borrow_mut();
        let fbig =
            context.unwrap_fp(context.powf::<B>(&self.fbig.repr, &exp.fbig.repr, Some(&mut *c)));
        Self::from_fbig(fbig, &self.cache)
    }

    /// Hyperbolic sine and cosine together (see [`FBig::sinh_cosh`]).
    pub fn sinh_cosh(&self) -> (Self, Self) {
        let mut guard = self.cache.borrow_mut();
        let cache = Some(&mut *guard);
        let (s, c) = self.fbig.context.sinh_cosh::<B>(&self.fbig.repr, cache);
        (
            Self::from_fbig(self.fbig.context.unwrap_fp(s), &self.cache),
            Self::from_fbig(self.fbig.context.unwrap_fp(c), &self.cache),
        )
    }

    /// Hyperbolic sine and cosine of the value multiplied by π together
    /// (see [`FBig::sinh_cosh_pi`]).
    pub fn sinh_cosh_pi(&self) -> (Self, Self) {
        let mut guard = self.cache.borrow_mut();
        let cache = Some(&mut *guard);
        let (s, c) = self.fbig.context.sinh_cosh_pi::<B>(&self.fbig.repr, cache);
        (
            Self::from_fbig(self.fbig.context.unwrap_fp(s), &self.cache),
            Self::from_fbig(self.fbig.context.unwrap_fp(c), &self.cache),
        )
    }

    /// The Euclidean norm `sqrt(x²+y²)` (see [`FBig::hypot`]).
    pub fn hypot(&self, other: &Self) -> Self {
        Self::from_fbig(self.fbig.hypot(&other.fbig), &self.cache)
    }
}
