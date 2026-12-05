/// Execute the expression, and assert the return value is zero in debug mode.
/// The expression is still executed in release mode. It's usually used for assertions on overflow.
macro_rules! debug_assert_zero {
    ($($arg:tt)*) => {{
        let __check__ = $($arg)*;
        debug_assert_eq!(__check__ as $crate::arch::word::DoubleWord, 0);
    }};
}

/// Implement `impl Op<B> for A` by converting B to A. This macro includes operations
/// with A, B swapped and taking by references.
macro_rules! impl_binop_with_primitive {
    (impl $trait:ident<$target:ty> for $t:ty, $method:ident) => {
        crate::helper_macros::impl_binop_with_primitive!(impl $trait<$target> for $t, $method -> $t);
    };
    (impl $trait:ident<$target:ty> for $t:ty, $method:ident -> $omethod:ty) => {
        impl $trait<$target> for $t {
            type Output = $omethod;
            #[inline]
            fn $method(self, rhs: $target) -> $omethod {
                self.$method(<$t>::from(rhs)).try_into().unwrap()
            }
        }

        impl<'l> $trait<$target> for &'l $t {
            type Output = $omethod;
            #[inline]
            fn $method(self, rhs: $target) -> $omethod {
                self.$method(<$t>::from(rhs)).try_into().unwrap()
            }
        }

        impl<'r> $trait<&'r $target> for $t {
            type Output = $omethod;
            #[inline]
            fn $method(self, rhs: &$target) -> $omethod {
                self.$method(<$t>::from(*rhs)).try_into().unwrap()
            }
        }

        impl<'l, 'r> $trait<&'r $target> for &'l $t {
            type Output = $omethod;
            #[inline]
            fn $method(self, rhs: &$target) -> $omethod {
                self.$method(<$t>::from(*rhs)).try_into().unwrap()
            }
        }
    };
}

macro_rules! impl_commutative_binop_with_primitive {
    (impl $trait:ident<$target:ty> for $t:ty, $method:ident) => {
        crate::helper_macros::impl_commutative_binop_with_primitive!(impl $trait<$target> for $t, $method -> $t);
    };
    (impl $trait:ident<$target:ty> for $t:ty, $method:ident -> $omethod:ty) => {
        crate::helper_macros::impl_binop_with_primitive!(impl $trait<$target> for $t, $method -> $omethod);

        impl $trait<$t> for $target {
            type Output = $omethod;
            #[inline]
            fn $method(self, rhs: $t) -> $omethod {
                <$t>::from(self).$method(rhs).try_into().unwrap()
            }
        }

        impl<'l> $trait<$t> for &'l $target {
            type Output = $omethod;
            #[inline]
            fn $method(self, rhs: $t) -> $omethod {
                <$t>::from(*self).$method(rhs).try_into().unwrap()
            }
        }

        impl<'r> $trait<&'r $t> for $target {
            type Output = $omethod;
            #[inline]
            fn $method(self, rhs: &$t) -> $omethod {
                <$t>::from(self).$method(rhs).try_into().unwrap()
            }
        }

        impl<'l, 'r> $trait<&'r $t> for &'l $target {
            type Output = $omethod;
            #[inline]
            fn $method(self, rhs: &$t) -> $omethod {
                <$t>::from(*self).$method(rhs).try_into().unwrap()
            }
        }
    };
}

/// Implement `impl OpAssign<B> for A` by converting B to A. This macro
/// includes operation with &B
macro_rules! impl_binop_assign_with_primitive {
    (impl $trait:ident<$target:ty> for $t:ty, $method:ident) => {
        impl $trait<$target> for $t {
            #[inline]
            fn $method(&mut self, rhs: $target) {
                self.$method(<$t>::from(rhs))
            }
        }
        impl $trait<&$target> for $t {
            #[inline]
            fn $method(&mut self, rhs: &$target) {
                self.$method(<$t>::from(*rhs))
            }
        }
    };
    // this branch is currently only used for DivRemAssign
    (impl $trait:ident<$target:ty> for $t:ty, $method:ident, $output:ident = $ty_output:ty) => {
        impl $trait<$target> for $t {
            type $output = $ty_output;
            #[inline]
            fn $method(&mut self, rhs: $target) -> $ty_output {
                self.$method(<$t>::from(rhs)).try_into().unwrap()
            }
        }
        impl $trait<&$target> for $t {
            type $output = $ty_output;
            #[inline]
            fn $method(&mut self, rhs: &$target) -> $ty_output {
                self.$method(<$t>::from(*rhs)).try_into().unwrap()
            }
        }
    };
}

/// Implement `impl Op<UBig> for UBig` by forwarding to `lhs.repr().op(rhs.repr())`, including &UBig.
/// The output type is UBig.
///
/// For two output cases, the $impl argument takes a function-like macro as input, it should takes the
/// (repr0, repr1) as input
macro_rules! forward_ubig_binop_to_repr {
    // normal operator
    (impl $trait:ident, $method:ident) => {
        crate::helper_macros::forward_ubig_binop_to_repr!(impl $trait, $method, $method);
    };
    // operator with different forwarded function
    (impl $trait:ident, $method:ident, $forward:ident) => {
        impl $trait<UBig> for UBig {
            type Output = UBig;

            #[inline]
            fn $method(self, rhs: UBig) -> UBig {
                UBig(self.into_repr().$forward(rhs.into_repr()))
            }
        }

        impl<'r> $trait<&'r UBig> for UBig {
            type Output = UBig;

            #[inline]
            fn $method(self, rhs: &UBig) -> UBig {
                UBig(self.into_repr().$forward(rhs.repr()))
            }
        }

        impl<'l> $trait<UBig> for &'l UBig {
            type Output = UBig;

            #[inline]
            fn $method(self, rhs: UBig) -> UBig {
                UBig(self.repr().$forward(rhs.into_repr()))
            }
        }

        impl<'l, 'r> $trait<&'r UBig> for &'l UBig {
            type Output = UBig;

            #[inline]
            fn $method(self, rhs: &UBig) -> UBig {
                UBig(self.repr().$forward(rhs.repr()))
            }
        }
    };
    (impl $trait:ident, $method:ident -> $omethod:ty, $o1:ident = $ty_o1:ty, $o2:ident = $ty_o2:ty, $impl:ident) => {
        impl $trait<UBig> for UBig {
            type $o1 = $ty_o1;
            type $o2 = $ty_o2;

            #[inline]
            fn $method(self, rhs: UBig) -> $omethod {
                let (repr0, repr1) = (self.into_repr(), rhs.into_repr());
                $impl!(repr0, repr1)
            }
        }

        impl<'r> $trait<&'r UBig> for UBig {
            type $o1 = $ty_o1;
            type $o2 = $ty_o2;

            #[inline]
            fn $method(self, rhs: &UBig) -> $omethod {
                let (repr0, repr1) = (self.into_repr(), rhs.repr());
                $impl!(repr0, repr1)
            }
        }

        impl<'l> $trait<UBig> for &'l UBig {
            type $o1 = $ty_o1;
            type $o2 = $ty_o2;

            #[inline]
            fn $method(self, rhs: UBig) -> $omethod {
                let (repr0, repr1) = (self.repr(), rhs.into_repr());
                $impl!(repr0, repr1)
            }
        }

        impl<'l, 'r> $trait<&'r UBig> for &'l UBig {
            type $o1 = $ty_o1;
            type $o2 = $ty_o2;

            #[inline]
            fn $method(self, rhs: &UBig) -> $omethod {
                let (repr0, repr1) = (self.repr(), rhs.repr());
                $impl!(repr0, repr1)
            }
        }
    };
}

/// Implement `impl Op<IBig> for IBig` by forwarding to the function-like macro `$impl` with arguments
/// `(lhs_sign, lhs_repr, rhs_sign, rhs_repr)`, including &IBig.
/// The output type is IBig.
macro_rules! forward_ibig_binop_to_repr {
    (impl $trait:ident, $method:ident, $output:ident = $ty_output:ty, $impl:ident) => {
        impl $trait<IBig> for IBig {
            type $output = $ty_output;

            #[inline]
            fn $method(self, rhs: IBig) -> $ty_output {
                let (sign0, mag0) = self.into_sign_repr();
                let (sign1, mag1) = rhs.into_sign_repr();
                $impl!(sign0, mag0, sign1, mag1)
            }
        }

        impl<'r> $trait<&'r IBig> for IBig {
            type $output = $ty_output;

            #[inline]
            fn $method(self, rhs: &IBig) -> $ty_output {
                let (sign0, mag0) = self.into_sign_repr();
                let (sign1, mag1) = rhs.as_sign_repr();
                $impl!(sign0, mag0, sign1, mag1)
            }
        }

        impl<'l> $trait<IBig> for &'l IBig {
            type $output = $ty_output;

            #[inline]
            fn $method(self, rhs: IBig) -> $ty_output {
                let (sign0, mag0) = self.as_sign_repr();
                let (sign1, mag1) = rhs.into_sign_repr();
                $impl!(sign0, mag0, sign1, mag1)
            }
        }

        impl<'l, 'r> $trait<&'r IBig> for &'l IBig {
            type $output = $ty_output;

            #[inline]
            fn $method(self, rhs: &IBig) -> $ty_output {
                let (sign0, mag0) = self.as_sign_repr();
                let (sign1, mag1) = rhs.as_sign_repr();
                $impl!(sign0, mag0, sign1, mag1)
            }
        }
    };
    (impl $trait:ident, $method:ident -> $omethod:ty, $o1:ident = $ty_o1:ty, $o2:ident = $ty_o2:ty, $impl:ident) => {
        impl $trait<IBig> for IBig {
            type $o1 = $ty_o1;
            type $o2 = $ty_o2;

            #[inline]
            fn $method(self, rhs: IBig) -> $omethod {
                let (sign0, mag0) = self.into_sign_repr();
                let (sign1, mag1) = rhs.into_sign_repr();
                $impl!(sign0, mag0, sign1, mag1)
            }
        }

        impl<'r> $trait<&'r IBig> for IBig {
            type $o1 = $ty_o1;
            type $o2 = $ty_o2;

            #[inline]
            fn $method(self, rhs: &IBig) -> $omethod {
                let (sign0, mag0) = self.into_sign_repr();
                let (sign1, mag1) = rhs.as_sign_repr();
                $impl!(sign0, mag0, sign1, mag1)
            }
        }

        impl<'l> $trait<IBig> for &'l IBig {
            type $o1 = $ty_o1;
            type $o2 = $ty_o2;

            #[inline]
            fn $method(self, rhs: IBig) -> $omethod {
                let (sign0, mag0) = self.as_sign_repr();
                let (sign1, mag1) = rhs.into_sign_repr();
                $impl!(sign0, mag0, sign1, mag1)
            }
        }

        impl<'l, 'r> $trait<&'r IBig> for &'l IBig {
            type $o1 = $ty_o1;
            type $o2 = $ty_o2;

            #[inline]
            fn $method(self, rhs: &IBig) -> $omethod {
                let (sign0, mag0) = self.as_sign_repr();
                let (sign1, mag1) = rhs.as_sign_repr();
                $impl!(sign0, mag0, sign1, mag1)
            }
        }
    };
}

/// Implement `impl OpAssign<B> for A` by forwarding to `*A = mem::take(A).op(B)`, including &B.
macro_rules! impl_binop_assign_by_taking {
    (impl $trait:ident<$t2:ty> for $t1:ty, $methodassign:ident, $method:ident) => {
        // the .into() conversion at the end is to convert UBig to IBig in bitand_assign
        impl $trait<$t2> for $t1 {
            #[inline]
            fn $methodassign(&mut self, rhs: $t2) {
                *self = core::mem::take(self).$method(rhs).into();
            }
        }
        impl $trait<&$t2> for $t1 {
            #[inline]
            fn $methodassign(&mut self, rhs: &$t2) {
                *self = core::mem::take(self).$method(rhs).into();
            }
        }
    };
    // this branch is currently only used for DivRemAssign
    (impl $trait:ident<$t2:ty> for $t1:ty, $methodassign:ident, $output:ident = $ty_output:ty, $method:ident) => {
        impl $trait<$t2> for $t1 {
            type $output = $ty_output;
            #[inline]
            fn $methodassign(&mut self, rhs: $t2) -> $ty_output {
                let (a, b) = core::mem::take(self).$method(rhs);
                *self = a;
                b
            }
        }
        impl $trait<&$t2> for $t1 {
            type $output = $ty_output;
            #[inline]
            fn $methodassign(&mut self, rhs: &$t2) -> $ty_output {
                let (a, b) = core::mem::take(self).$method(rhs);
                *self = a;
                b
            }
        }
    };
}

/// Implement `impl Op<IBig> for UBig` by forwarding to the macro `$impl` with arguments
/// `(self_repr, rhs_sign, rhs_repr)`
macro_rules! forward_ubig_ibig_binop_to_repr {
    (impl $trait:ident, $method:ident, $output:ident = $ty_output:ty, $impl:ident) => {
        impl $trait<IBig> for UBig {
            type $output = $ty_output;

            #[inline]
            fn $method(self, rhs: IBig) -> $ty_output {
                let (lhs_sign, lhs_mag) = (dashu_base::Sign::Positive, self.into_repr());
                let (rhs_sign, rhs_mag) = rhs.into_sign_repr();
                $impl!(lhs_sign, lhs_mag, rhs_sign, rhs_mag)
            }
        }

        impl<'r> $trait<&'r IBig> for UBig {
            type $output = $ty_output;

            #[inline]
            fn $method(self, rhs: &IBig) -> $ty_output {
                let (lhs_sign, lhs_mag) = (dashu_base::Sign::Positive, self.into_repr());
                let (rhs_sign, rhs_mag) = rhs.as_sign_repr();
                $impl!(lhs_sign, lhs_mag, rhs_sign, rhs_mag)
            }
        }

        impl<'l> $trait<IBig> for &'l UBig {
            type $output = $ty_output;

            #[inline]
            fn $method(self, rhs: IBig) -> $ty_output {
                let (lhs_sign, lhs_mag) = (dashu_base::Sign::Positive, self.repr());
                let (rhs_sign, rhs_mag) = rhs.into_sign_repr();
                $impl!(lhs_sign, lhs_mag, rhs_sign, rhs_mag)
            }
        }

        impl<'l, 'r> $trait<&'r IBig> for &'l UBig {
            type $output = $ty_output;

            #[inline]
            fn $method(self, rhs: &IBig) -> $ty_output {
                let (lhs_sign, lhs_mag) = (dashu_base::Sign::Positive, self.repr());
                let (rhs_sign, rhs_mag) = rhs.as_sign_repr();
                $impl!(lhs_sign, lhs_mag, rhs_sign, rhs_mag)
            }
        }
    };
    (impl $trait:ident, $method:ident -> $omethod:ty, $o1:ident = $ty_o1:ty, $o2:ident = $ty_o2:ty, $impl:ident) => {
        impl $trait<IBig> for UBig {
            type $o1 = $ty_o1;
            type $o2 = $ty_o2;

            #[inline]
            fn $method(self, rhs: IBig) -> $omethod {
                let (lhs_sign, lhs_mag) = (dashu_base::Sign::Positive, self.into_repr());
                let (rhs_sign, rhs_mag) = rhs.into_sign_repr();
                $impl!(lhs_sign, lhs_mag, rhs_sign, rhs_mag)
            }
        }

        impl<'r> $trait<&'r IBig> for UBig {
            type $o1 = $ty_o1;
            type $o2 = $ty_o2;

            #[inline]
            fn $method(self, rhs: &IBig) -> $omethod {
                let (lhs_sign, lhs_mag) = (dashu_base::Sign::Positive, self.into_repr());
                let (rhs_sign, rhs_mag) = rhs.as_sign_repr();
                $impl!(lhs_sign, lhs_mag, rhs_sign, rhs_mag)
            }
        }

        impl<'l> $trait<IBig> for &'l UBig {
            type $o1 = $ty_o1;
            type $o2 = $ty_o2;

            #[inline]
            fn $method(self, rhs: IBig) -> $omethod {
                let (lhs_sign, lhs_mag) = (dashu_base::Sign::Positive, self.repr());
                let (rhs_sign, rhs_mag) = rhs.into_sign_repr();
                $impl!(lhs_sign, lhs_mag, rhs_sign, rhs_mag)
            }
        }

        impl<'l, 'r> $trait<&'r IBig> for &'l UBig {
            type $o1 = $ty_o1;
            type $o2 = $ty_o2;

            #[inline]
            fn $method(self, rhs: &IBig) -> $omethod {
                let (lhs_sign, lhs_mag) = (dashu_base::Sign::Positive, self.repr());
                let (rhs_sign, rhs_mag) = rhs.as_sign_repr();
                $impl!(lhs_sign, lhs_mag, rhs_sign, rhs_mag)
            }
        }
    };
}

/// Forward a modular-type binary op to the canonical `OpAssign<&T>` impl, where the real
/// per-repr work lives. `$target` must be a type parameterized by a single lifetime `'a`
/// (e.g. `Montgomery`, `Reduced`). Generates three universally-uniform forwarding impls:
/// - `Op<T> for T` → `self.op(&rhs)`
/// - `Op<&T> for T` → `self.op_assign(rhs); self`
/// - `OpAssign<T> for T` → `self.op_assign(&rhs)`
///
/// The caller still writes `OpAssign<&T>` (the real work), plus `Op<T> for &T` (e.g. via
/// [`impl_modular_commutative_op_for_ref!`] or a specialized impl) and `Op<&T> for &T`
/// (e.g. via [`impl_modular_binop_ref_ref_by_clone!`] or a specialized impl).
macro_rules! forward_modular_binop_to_assign {
    (impl $trait:ident, $method:ident, $trait_assign:ident, $method_assign:ident for $target:ident) => {
        impl<'a> $trait<$target<'a>> for $target<'a> {
            type Output = $target<'a>;

            #[inline]
            fn $method(self, rhs: $target<'a>) -> $target<'a> {
                self.$method(&rhs)
            }
        }

        impl<'a> $trait<&$target<'a>> for $target<'a> {
            type Output = $target<'a>;

            #[inline]
            fn $method(mut self, rhs: &$target<'a>) -> $target<'a> {
                self.$method_assign(rhs);
                self
            }
        }

        impl<'a> $trait_assign<$target<'a>> for $target<'a> {
            #[inline]
            fn $method_assign(&mut self, rhs: $target<'a>) {
                self.$method_assign(&rhs)
            }
        }
    };
}

/// For commutative modular binary ops (Add, Mul), implement `Op<T> for &T` as `rhs.op(self)`.
macro_rules! impl_modular_commutative_op_for_ref {
    (impl $trait:ident, $method:ident for $target:ident) => {
        impl<'a> $trait<$target<'a>> for &$target<'a> {
            type Output = $target<'a>;

            #[inline]
            fn $method(self, rhs: $target<'a>) -> $target<'a> {
                rhs.$method(self)
            }
        }
    };
}

/// Implement `Op<&T> for &T` as `self.clone().op(rhs)`. Skip this for ops that have a
/// specialized clone-free path for certain repr variants (e.g. Mul's Large+Large shortcut
/// that builds the product in place instead of cloning).
macro_rules! impl_modular_binop_ref_ref_by_clone {
    (impl $trait:ident, $method:ident for $target:ident) => {
        impl<'a> $trait<&$target<'a>> for &$target<'a> {
            type Output = $target<'a>;

            #[inline]
            fn $method(self, rhs: &$target<'a>) -> $target<'a> {
                self.clone().$method(rhs)
            }
        }
    };
}

/// Forward a modular-type binary op to the canonical `Op<&T> for &T` impl, where the real
/// work lives (used for Div, whose impl needs a fresh output rather than an in-place
/// mutation). `$target` must be a type parameterized by a single lifetime `'a`. Generates
/// five forwarding impls:
/// - `Op<T> for T` → `(&self).op(&rhs)`
/// - `Op<&T> for T` → `(&self).op(rhs)`
/// - `Op<T> for &T` → `self.op(&rhs)`
/// - `OpAssign<T>` → `self.op_assign(&rhs)`
/// - `OpAssign<&T>` → `*self = (&*self).op(rhs)`
///
/// The caller still writes `Op<&T> for &T` (the real work).
macro_rules! forward_modular_binop_to_ref_ref {
    (impl $trait:ident, $method:ident, $trait_assign:ident, $method_assign:ident for $target:ident) => {
        impl<'a> $trait<$target<'a>> for $target<'a> {
            type Output = $target<'a>;

            #[inline]
            fn $method(self, rhs: $target<'a>) -> $target<'a> {
                (&self).$method(&rhs)
            }
        }

        impl<'a> $trait<&$target<'a>> for $target<'a> {
            type Output = $target<'a>;

            #[inline]
            fn $method(self, rhs: &$target<'a>) -> $target<'a> {
                (&self).$method(rhs)
            }
        }

        impl<'a> $trait<$target<'a>> for &$target<'a> {
            type Output = $target<'a>;

            #[inline]
            fn $method(self, rhs: $target<'a>) -> $target<'a> {
                self.$method(&rhs)
            }
        }

        impl<'a> $trait_assign<$target<'a>> for $target<'a> {
            #[inline]
            fn $method_assign(&mut self, rhs: $target<'a>) {
                self.$method_assign(&rhs)
            }
        }

        impl<'a> $trait_assign<&$target<'a>> for $target<'a> {
            #[inline]
            fn $method_assign(&mut self, rhs: &$target<'a>) {
                *self = (&*self).$method(rhs);
            }
        }
    };
}

/// Implement the modular square root for `$target`, a modular ring element with a single
/// lifetime parameter. [`crate::modular::Reduced`] and [`crate::monty::Montgomery`] take the same
/// algorithm from it: the operation uses nothing but the ring arithmetic that both provide.
///
/// `$ring` is the path of the ring type as the documentation example names it, for example
/// `"fast_div::ConstDivisor"`. The optional `| $even_doc` adds one bullet to the documented
/// contract, for the rings that admit an even modulus.
///
/// `$target` needs `residue`, `modulus`, `pow`, `sqr`, `dbl`, `Clone`, `PartialEq` and the
/// operators `+`, `*` (also `+=`, `*=`) and unary `-`. The expansion brings the traits and
/// `UBig` that the implementation needs into the scope of the invocation.
macro_rules! impl_modular_sqrt {
    (for $target:ident, $ring:literal $(| $even_doc:literal)?) => {
        use dashu_base::SquareRootRem;
        use num_modular::ModularSymbols;

        use $crate::ubig::UBig;

        impl<'a> $target<'a> {
            /// Square root: a root `r` of `r² = self`, the smaller of `r` and `-r`, or `None`.
            ///
            /// The modulus does not have to be prime:
            ///
            /// - For a prime modulus the result is complete: the roots of a nonzero residue are
            ///   exactly `r` and `-r`, so the smaller one is returned, and `None` means that
            ///   `self` is a quadratic non-residue.
            /// - For any other odd modulus a returned root is always a true root, but the residue
            ///   may have roots other than `r` and `-r`. `None` rules out a root only when the
            ///   Jacobi symbol of `self` is `-1`; otherwise no root was found.
            $(#[doc = concat!("- ", $even_doc)])?
            ///
            /// The search for a quadratic non-residue is exhaustive for primes below `2^32`; a
            /// larger prime is assumed to have one below `2^16`.
            ///
            /// # Examples
            ///
            /// ```
            #[doc = concat!("# use dashu_int::{", $ring, ", UBig};")]
            #[doc = concat!("let ring = dashu_int::", $ring, "::new(UBig::from(17u8));")]
            /// // 13² = 4 (mod 17), and 2 is the smaller of the roots of 4
            /// assert_eq!(ring.reduce(4).sqrt().map(|r| r.residue()), Some(UBig::from(2u8)));
            /// // 3 is a quadratic non-residue modulo 17
            /// assert!(ring.reduce(3).sqrt().is_none());
            /// ```
            pub fn sqrt(&self) -> Option<$target<'a>> {
                let residue = self.residue();
                // 0 and 1 are their own smaller root.
                if residue <= UBig::ONE {
                    return Some(self.clone());
                }
                let modulus = self.modulus();
                // A Jacobi symbol of -1 rules out a root for every odd modulus, and 0 means that
                // `self` shares a factor with the modulus. Only 1 goes on to the algorithm. An
                // even modulus has no Jacobi symbol, so it ends here too.
                if residue.checked_jacobi(&modulus) != Some(1) {
                    return None;
                }
                self.odd_sqrt(&modulus)
            }

            /// The root of `self`, a unit of odd `modulus` whose Jacobi symbol is 1: a closed form
            /// for `modulus ≡ 3 (mod 4)` and for `modulus ≡ 5 (mod 8)`, Tonelli–Shanks otherwise.
            fn odd_sqrt(&self, modulus: &UBig) -> Option<$target<'a>> {
                let n_minus_one = modulus - UBig::ONE;
                let s = n_minus_one.trailing_zeros().unwrap();

                // modulus ≡ 3 (mod 4): self^((modulus + 1) / 4) is a root exactly when
                // self^((modulus - 1) / 2) = 1, which Euler's criterion gives for a prime
                // modulus. No quadratic non-residue is needed.
                if s == 1 {
                    let root = self.pow(&((&n_minus_one >> 2) + UBig::ONE));
                    return (root.sqr() == *self).then(|| Self::smaller_root(root, modulus));
                }

                // modulus ≡ 5 (mod 8): let e = self^((modulus - 1) / 4), which is 1 or -1 for a
                // prime modulus. The square of self^((modulus + 3) / 8) is self * e, and the
                // square of 2 * self * (4 * self)^((modulus - 5) / 8) is -self * e, because 2 is
                // a quadratic non-residue there. So one of the two is a root; both are verified.
                if s == 2 {
                    let k = &n_minus_one >> 3; // (modulus - 5) / 8
                    let root = self.pow(&(&k + UBig::ONE));
                    if root.sqr() == *self {
                        return Some(Self::smaller_root(root, modulus));
                    }
                    let two = self.clone().dbl();
                    let four = two.clone().dbl();
                    let root = two * four.pow(&k);
                    return (root.sqr() == *self).then(|| Self::smaller_root(root, modulus));
                }

                // The identity of the ring, as self^0. The search comes before the exponentiations
                // that cost: when it fails, there is nothing to raise to a power.
                let one = self.pow(&UBig::ZERO);
                let z = Self::non_residue(modulus, &one)?;

                // modulus - 1 = q * 2^s with q odd. The order of z is divisible by 2^s for a
                // prime modulus, so c generates the subgroup in which the square root is
                // recovered step by step.
                let q = &n_minus_one >> s;
                let mut c = z.pow(&q);
                let mut t = self.pow(&q);
                let mut r = self.pow(&((&q + UBig::ONE) >> 1));
                let mut m = s;
                while t != one {
                    // The least i < m with t^(2^i) = 1. For a prime modulus it exists; otherwise
                    // the bound ends the search instead of looping forever.
                    let mut t_pow = t.clone();
                    let mut i = 0;
                    while t_pow != one && i < m {
                        t_pow = t_pow.sqr();
                        i += 1;
                    }
                    if i == m {
                        return None;
                    }
                    let b = c.pow(&(UBig::ONE << (m - i - 1)));
                    c = b.sqr();
                    t *= &c;
                    r *= &b;
                    m = i;
                }

                // Always true for a prime modulus; for another modulus it rejects a wrong result.
                (r.sqr() == *self).then(|| Self::smaller_root(r, modulus))
            }

            /// The smaller of the root `root` and its negation.
            fn smaller_root(root: $target<'a>, modulus: &UBig) -> $target<'a> {
                if root.residue() << 1usize > *modulus {
                    -&root
                } else {
                    root
                }
            }

            /// Find a quadratic non-residue modulo the odd `modulus`, as an element of the ring
            /// of `one`.
            ///
            /// Returns `None` when a candidate shares a factor with the modulus (which is then
            /// composite), when the modulus is a square (which has no non-residue at all), or
            /// when there is none below `NON_RESIDUE_LIMIT`.
            fn non_residue(modulus: &UBig, one: &$target<'a>) -> Option<$target<'a>> {
                /// The largest integer examined when searching for a quadratic non-residue.
                ///
                /// The least quadratic non-residue modulo a prime `p` is below `√p + 1`, so the
                /// search is exhaustive for primes below `2^32`. Beyond that it bounds the work
                /// for a modulus that has no non-residue at all among its units, such as a square.
                const NON_RESIDUE_LIMIT: u64 = 1 << 16;

                /// The candidate at which the modulus is checked for being a square.
                ///
                /// A square has no quadratic non-residue among its units, so the search would
                /// always run to `NON_RESIDUE_LIMIT`. The least non-residue of a prime is almost
                /// always among the first few candidates, so the check — an integer square root —
                /// rarely runs.
                const SQUARE_CHECK_AT: u64 = 16;

                let mut candidate = one.clone();
                for z in 2..=NON_RESIDUE_LIMIT {
                    candidate += one;
                    match UBig::from(z).checked_jacobi(modulus) {
                        Some(-1) => return Some(candidate),
                        Some(0) => return None,
                        _ => {}
                    }
                    if z == SQUARE_CHECK_AT && modulus.sqrt_rem().1.is_zero() {
                        return None;
                    }
                }
                None
            }
        }
    };
}

/// Implement `impl Op<UBig> for IBig` by forwarding to the macro `$impl` with arguments
/// `(self_sign, self_repr, rhs_repr)`
macro_rules! forward_ibig_ubig_binop_to_repr {
    (impl $trait:ident, $method:ident, $output:ident = $ty_output:ty, $impl:ident) => {
        impl $trait<UBig> for IBig {
            type $output = $ty_output;

            #[inline]
            fn $method(self, rhs: UBig) -> $ty_output {
                let (lhs_sign, lhs_mag) = self.into_sign_repr();
                let (rhs_sign, rhs_mag) = (dashu_base::Sign::Positive, rhs.into_repr());
                $impl!(lhs_sign, lhs_mag, rhs_sign, rhs_mag)
            }
        }

        impl<'r> $trait<&'r UBig> for IBig {
            type $output = $ty_output;

            #[inline]
            fn $method(self, rhs: &UBig) -> $ty_output {
                let (lhs_sign, lhs_mag) = self.into_sign_repr();
                let (rhs_sign, rhs_mag) = (dashu_base::Sign::Positive, rhs.repr());
                $impl!(lhs_sign, lhs_mag, rhs_sign, rhs_mag)
            }
        }

        impl<'l> $trait<UBig> for &'l IBig {
            type $output = $ty_output;

            #[inline]
            fn $method(self, rhs: UBig) -> $ty_output {
                let (lhs_sign, lhs_mag) = self.as_sign_repr();
                let (rhs_sign, rhs_mag) = (dashu_base::Sign::Positive, rhs.into_repr());
                $impl!(lhs_sign, lhs_mag, rhs_sign, rhs_mag)
            }
        }

        impl<'l, 'r> $trait<&'r UBig> for &'l IBig {
            type $output = $ty_output;

            #[inline]
            fn $method(self, rhs: &UBig) -> $ty_output {
                let (lhs_sign, lhs_mag) = self.as_sign_repr();
                let (rhs_sign, rhs_mag) = (dashu_base::Sign::Positive, rhs.repr());
                $impl!(lhs_sign, lhs_mag, rhs_sign, rhs_mag)
            }
        }
    };
    (impl $trait:ident, $method:ident -> $omethod:ty, $o1:ident = $ty_o1:ty, $o2:ident = $ty_o2:ty, $impl:ident) => {
        impl $trait<UBig> for IBig {
            type $o1 = $ty_o1;
            type $o2 = $ty_o2;

            #[inline]
            fn $method(self, rhs: UBig) -> $omethod {
                let (lhs_sign, lhs_mag) = self.into_sign_repr();
                let (rhs_sign, rhs_mag) = (dashu_base::Sign::Positive, rhs.into_repr());
                $impl!(lhs_sign, lhs_mag, rhs_sign, rhs_mag)
            }
        }

        impl<'r> $trait<&'r UBig> for IBig {
            type $o1 = $ty_o1;
            type $o2 = $ty_o2;

            #[inline]
            fn $method(self, rhs: &UBig) -> $omethod {
                let (lhs_sign, lhs_mag) = self.into_sign_repr();
                let (rhs_sign, rhs_mag) = (dashu_base::Sign::Positive, rhs.repr());
                $impl!(lhs_sign, lhs_mag, rhs_sign, rhs_mag)
            }
        }

        impl<'l> $trait<UBig> for &'l IBig {
            type $o1 = $ty_o1;
            type $o2 = $ty_o2;

            #[inline]
            fn $method(self, rhs: UBig) -> $omethod {
                let (lhs_sign, lhs_mag) = self.as_sign_repr();
                let (rhs_sign, rhs_mag) = (dashu_base::Sign::Positive, rhs.into_repr());
                $impl!(lhs_sign, lhs_mag, rhs_sign, rhs_mag)
            }
        }

        impl<'l, 'r> $trait<&'r UBig> for &'l IBig {
            type $o1 = $ty_o1;
            type $o2 = $ty_o2;

            #[inline]
            fn $method(self, rhs: &UBig) -> $omethod {
                let (lhs_sign, lhs_mag) = self.as_sign_repr();
                let (rhs_sign, rhs_mag) = (dashu_base::Sign::Positive, rhs.repr());
                $impl!(lhs_sign, lhs_mag, rhs_sign, rhs_mag)
            }
        }
    };
}

pub(crate) use debug_assert_zero;
pub(crate) use forward_ibig_binop_to_repr;
pub(crate) use forward_ibig_ubig_binop_to_repr;
pub(crate) use forward_modular_binop_to_assign;
pub(crate) use forward_modular_binop_to_ref_ref;
pub(crate) use forward_ubig_binop_to_repr;
pub(crate) use forward_ubig_ibig_binop_to_repr;
pub(crate) use impl_binop_assign_by_taking;
pub(crate) use impl_binop_assign_with_primitive;
pub(crate) use impl_binop_with_primitive;
pub(crate) use impl_commutative_binop_with_primitive;
pub(crate) use impl_modular_binop_ref_ref_by_clone;
pub(crate) use impl_modular_commutative_op_for_ref;
pub(crate) use impl_modular_sqrt;
