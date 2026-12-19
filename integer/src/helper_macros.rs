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

/// Implement the core of the modular square root for `$target`, a modular ring element with a
/// single lifetime parameter (e.g. `Montgomery`, `Reduced`): the root of a unit with Jacobi
/// symbol 1 modulo an odd modulus, by a closed form or by Tonelli–Shanks. The public `sqrt`,
/// with the contract of the type, stays in the module of `$target` and calls `odd_sqrt`.
///
/// The same invocation defines `SqrtPlan`, the part of the square root that depends on the
/// modulus only: a ring builds one plan, and each of any number of elements then costs
/// `SqrtPlan::sqrt` at most one power.
///
/// `$target` needs `pow`, `sqr`, `dbl`, `Clone`, `PartialEq`, `check_same_ring` and the
/// operators `+`, `*` (also `+=`, `*=`). `UBig` and the `checked_jacobi` method of
/// `num_modular::ModularSymbols` must be in scope at the invocation.
macro_rules! impl_modular_odd_sqrt {
    (for $target:ident) => {
        impl<'a> $target<'a> {
            /// The smaller of the root `root` and its negation.
            fn smaller_root(root: Self, modulus: &UBig) -> Self {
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
            fn non_residue(modulus: &UBig, one: &Self) -> Option<Self> {
                use dashu_base::SquareRootRem;
                use num_modular::ModularSymbols;

                /// The largest integer examined when searching for a quadratic non-residue.
                ///
                /// The least quadratic non-residue modulo a prime `p` is below `√p + 1`, so the
                /// search is exhaustive for primes below `2^32`. Beyond that it bounds the work
                /// for a modulus that has no non-residue at all among its units, such as a
                /// square.
                const NON_RESIDUE_LIMIT: u64 = 1 << 16;

                /// The candidate at which the modulus is checked for being a square.
                ///
                /// A square has no quadratic non-residue among its units, so the search would
                /// always run to `NON_RESIDUE_LIMIT`. The least non-residue of a prime is
                /// almost always among the first few candidates, so the check — an integer
                /// square root — rarely runs.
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

            /// The root of `self`, a unit of odd `modulus` whose Jacobi symbol is 1: a closed form
            /// for `modulus ≡ 3 (mod 4)` and for `modulus ≡ 5 (mod 8)`, Tonelli–Shanks otherwise.
            fn odd_sqrt(&self, modulus: &UBig) -> Option<Self> {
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
        }

        /// The part of the modular square root that depends on the modulus only, computed once
        /// per modulus and shared by any number of square roots.
        ///
        /// Create it with the `sqrt_plan` method of the ring, then hand each element to
        /// [`SqrtPlan::sqrt`]. The answer is the one the element's own `sqrt` gives, but the
        /// element is raised to at most one power:
        ///
        /// - `modulus ≡ 3 (mod 4)`: nothing is precomputed; the one power `x^((modulus + 1) / 4)`
        ///   is the candidate root.
        /// - `modulus ≡ 5 (mod 8)`: a root of −1 is precomputed with one power. Each element
        ///   takes the one power `x^((modulus + 3) / 8)` and, at most, one more multiplication.
        /// - `modulus ≡ 1 (mod 8)`: a quadratic non-residue `z` is found and, with one more
        ///   power, its power `z^q` where `modulus − 1 = q·2^s`. Each element then takes one
        ///   power and the Tonelli–Shanks loop, where the element's own `sqrt` takes three
        ///   powers.
        ///
        /// The plan borrows the ring, and it can be shared between threads.
        #[derive(Clone, Debug)]
        pub struct SqrtPlan<'a> {
            /// The identity of the ring, which marks the ring of every element the plan takes.
            one: $target<'a>,
            /// The modulus.
            modulus: UBig,
            /// What a square root needs besides the element.
            case: SqrtCase<'a>,
        }

        /// What a square root needs besides the element, by the residue of the modulus
        /// modulo 8.
        #[derive(Clone, Debug)]
        enum SqrtCase<'a> {
            /// `modulus ≡ 3 (mod 4)`: `x^exp` is a root when its square is `x`.
            ClosedForm {
                /// `(modulus + 1) / 4`.
                exp: UBig,
            },
            /// `modulus ≡ 5 (mod 8)`: `x^exp` is a root when its square is `x`, and
            /// `sqrt_minus_one` times it is one when that square is `−x`.
            Candidate {
                /// `(modulus + 3) / 8`.
                exp: UBig,
                /// `2^((modulus − 1) / 4)`, a root of −1 for a prime modulus.
                sqrt_minus_one: $target<'a>,
            },
            /// `modulus ≡ 1 (mod 8)`: Tonelli–Shanks against `z^q`, where
            /// `modulus − 1 = q·2^s` with `q` odd and `z` is a quadratic non-residue. Each
            /// element costs the one power `x^exp`.
            TonelliShanks {
                /// `(q + 1) / 2`.
                exp: UBig,
                /// `z^q`. The order of `z` is divisible by `2^s` for a prime modulus, so `z^q`
                /// generates the subgroup in which the root is recovered step by step.
                z_pow_q: $target<'a>,
                /// The number of factors of 2 in `modulus − 1`.
                s: usize,
            },
            /// The ladder cannot run, so every unit gets `None`: no quadratic non-residue was
            /// found below the limit. A modulus that is 1 or even lands here too; its other
            /// elements are all answered before the plan is consulted.
            NoNonResidue,
        }

        impl<'a> SqrtPlan<'a> {
            /// The plan for the ring whose multiplicative identity is `one`.
            fn new(one: $target<'a>) -> Self {
                use dashu_base::BitTest;

                let modulus = one.modulus();
                // The algorithm takes an odd modulus above 1. Any other modulus is answered
                // before the plan is consulted: 0 and 1 are their own root, and an even modulus
                // has no Jacobi symbol, so every other element gets `None`.
                let case = if modulus > UBig::ONE && modulus.bit(0) {
                    Self::odd_case(&one, &modulus)
                } else {
                    SqrtCase::NoNonResidue
                };
                SqrtPlan { one, modulus, case }
            }

            /// The case of the odd `modulus` above 1, for the ring of `one`.
            fn odd_case(one: &$target<'a>, modulus: &UBig) -> SqrtCase<'a> {
                let n_minus_one = modulus - UBig::ONE;
                let s = n_minus_one.trailing_zeros().unwrap();

                // modulus ≡ 3 (mod 4): the root candidate is x^((modulus + 1) / 4), as in
                // `odd_sqrt`. Nothing is shared between the elements.
                if s == 1 {
                    return SqrtCase::ClosedForm {
                        exp: (&n_minus_one >> 2) + UBig::ONE,
                    };
                }

                // modulus ≡ 5 (mod 8): the candidate c = x^((modulus + 3) / 8) has the square
                // x * e with e = x^((modulus - 1) / 4), which is 1 or -1 for a prime modulus.
                // The second candidate of `odd_sqrt` equals c * w, where w = 2^((modulus - 1) / 4)
                // has the square 2^((modulus - 1) / 2), the Legendre symbol of 2, which is -1
                // there: so w is a root of -1, shared by every element.
                if s == 2 {
                    let sqrt_minus_one = one.clone().dbl().pow(&(&n_minus_one >> 2));
                    return SqrtCase::Candidate {
                        exp: (&n_minus_one >> 3) + UBig::ONE, // (modulus + 3) / 8
                        sqrt_minus_one,
                    };
                }

                // modulus ≡ 1 (mod 8): the search for a quadratic non-residue costs no
                // exponentiation, and its power z^q is the one shared exponentiation.
                let Some(z) = $target::non_residue(modulus, one) else {
                    return SqrtCase::NoNonResidue;
                };
                let q = &n_minus_one >> s;
                SqrtCase::TonelliShanks {
                    exp: (&q + UBig::ONE) >> 1,
                    z_pow_q: z.pow(&q),
                    s,
                }
            }

            /// Square root through the plan: a root `r` of `r² = x`, the smaller of `r` and
            /// `-r`, or `None`, exactly as the element's own `sqrt` answers.
            ///
            /// # Panics
            ///
            /// Panics if `x` is from a different ring than the plan.
            pub fn sqrt(&self, x: $target<'a>) -> Option<$target<'a>> {
                self.one.check_same_ring(&x);

                let residue = x.residue();
                // 0 and 1 are their own smaller root.
                if residue <= UBig::ONE {
                    return Some(x);
                }
                // A Jacobi symbol of -1 rules out a root for every odd modulus, and 0 means that
                // `x` shares a factor with the modulus. Only 1 goes on to the algorithm. An
                // even modulus has no Jacobi symbol, so it ends here too.
                if residue.checked_jacobi(&self.modulus) != Some(1) {
                    return None;
                }

                let modulus = &self.modulus;
                match &self.case {
                    SqrtCase::ClosedForm { exp } => {
                        let root = x.pow(exp);
                        (root.sqr() == x).then(|| $target::smaller_root(root, modulus))
                    }
                    SqrtCase::Candidate {
                        exp,
                        sqrt_minus_one,
                    } => {
                        let candidate = x.pow(exp);
                        if candidate.sqr() == x {
                            return Some($target::smaller_root(candidate, modulus));
                        }
                        let root = candidate * sqrt_minus_one;
                        (root.sqr() == x).then(|| $target::smaller_root(root, modulus))
                    }
                    SqrtCase::TonelliShanks { exp, z_pow_q, s } => {
                        Self::tonelli_shanks(x, exp, z_pow_q, *s)
                            .map(|root| $target::smaller_root(root, modulus))
                    }
                    SqrtCase::NoNonResidue => None,
                }
            }

            /// The root of the unit `x` by Tonelli–Shanks: the loop of `odd_sqrt` against the
            /// shared `c = z^q`, starting from `r = x^exp` with `exp = (q + 1) / 2`.
            ///
            /// Returns `None` when the ladder fails, as it can only on a composite modulus.
            fn tonelli_shanks(
                x: $target<'a>,
                exp: &UBig,
                c: &$target<'a>,
                s: usize,
            ) -> Option<$target<'a>> {
                // The ladder of `odd_sqrt` keeps r² = x * t with t = x^q and stops at t = 1.
                // Here t is never formed, which saves its power: x is a unit, so t^(2^i) = 1
                // exactly when r^(2^(i + 1)) = x^(2^i).
                let mut r = x.pow(exp);
                let mut c = c.clone();
                let mut m = s;
                loop {
                    // The least i < m with t^(2^i) = 1. For a prime modulus it exists; otherwise
                    // the bound ends the search instead of looping forever.
                    let mut r_pow = r.sqr();
                    let mut x_pow = x.clone();
                    let mut i = 0;
                    while r_pow != x_pow && i < m {
                        r_pow = r_pow.sqr();
                        x_pow = x_pow.sqr();
                        i += 1;
                    }
                    if i == m {
                        return None;
                    }
                    // i = 0 with m > 0: the search stopped on equality, so r² = x.
                    if i == 0 {
                        return Some(r);
                    }
                    // r *= b makes t *= b², whose 2^(i − 1)-th power is then 1.
                    let mut b = c.clone();
                    for _ in 0..m - i - 1 {
                        b = b.sqr();
                    }
                    c = b.sqr();
                    r *= &b;
                    m = i;
                }
            }

            /// The case selected for the modulus.
            #[cfg(test)]
            fn case(&self) -> &'static str {
                match &self.case {
                    SqrtCase::ClosedForm { .. } => "closed form",
                    SqrtCase::Candidate { .. } => "candidate",
                    SqrtCase::TonelliShanks { .. } => "Tonelli-Shanks",
                    SqrtCase::NoNonResidue => "no non-residue",
                }
            }

            /// The value shared by the elements of the ring, if the case has one.
            #[cfg(test)]
            fn shared(&self) -> Option<&$target<'a>> {
                match &self.case {
                    SqrtCase::Candidate { sqrt_minus_one, .. } => Some(sqrt_minus_one),
                    SqrtCase::TonelliShanks { z_pow_q, .. } => Some(z_pow_q),
                    _ => None,
                }
            }

            /// The number of factors of 2 in `modulus − 1`, when the ladder runs.
            #[cfg(test)]
            fn s(&self) -> Option<usize> {
                match &self.case {
                    SqrtCase::TonelliShanks { s, .. } => Some(*s),
                    _ => None,
                }
            }
        }
    };
}

/// Implement the core of batch modular inversion for `$target`, a modular ring element with
/// a single lifetime parameter (e.g. `Montgomery`, `Reduced`): the inverses of many elements
/// under one modulus by the prefix/suffix product amortization, replacing `k` inversions by
/// one inversion of the total product plus `3(k-1)` multiplications.
///
/// When the total product turns out to be non-invertible, the range is bisected and only the
/// halves whose own product is non-invertible are descended into (a product of units is a
/// unit), so a batch containing bad elements still returns the exact inverse of every good
/// element and the exact gcd of every bad one, at `O(k log k)` multiplications in the worst
/// case (all elements bad).
///
/// The prefix products are built in the result slots, so the whole batch runs with one
/// buffer per element beyond the inputs.
///
/// `$target` needs `Clone`, `MulAssign<&Self>` and the crate-internal
/// `inv_or_gcd(&self) -> Inversion<Self>`; `Inversion` must be in scope at the invocation.
macro_rules! impl_modular_invert_batch {
    (for $target:ident) => {
        impl<'a> $target<'a> {
            /// Batch inversion driver over the elements of one ring. The caller is
            /// responsible for checking that every element belongs to the ring.
            pub(crate) fn invert_batch_impl(xs: &[Self]) -> alloc::boxed::Box<[Inversion<Self>]> {
                enum Slot<'e> {
                    /// A prefix product of the range being resolved (initially the element
                    /// itself), consumed by the backward pass.
                    Prefix($target<'e>),
                    /// The final answer for one element.
                    Done(Inversion<$target<'e>>),
                }

                let k = xs.len();
                if k == 0 {
                    return alloc::boxed::Box::new([]);
                }

                // The slots start as the elements themselves, which is exactly the base of
                // the top range's prefix products; every revisited range resets its slots.
                let mut out: alloc::vec::Vec<Slot> =
                    xs.iter().map(|x| Slot::Prefix(x.clone())).collect();
                // Ranges still to resolve, as (lo, hi, the slots hold a previous range's
                // prefixes and must be reset to the elements).
                let mut stack = alloc::vec![(0usize, k, false)];

                while let Some((lo, hi, reset)) = stack.pop() {
                    // A single element is answered by its own inversion directly: the exact
                    // inverse or the exact gcd with the modulus.
                    if hi - lo == 1 {
                        out[lo] = Slot::Done(xs[lo].inv_or_gcd());
                        continue;
                    }
                    if reset {
                        for i in lo..hi {
                            out[i] = Slot::Prefix(xs[i].clone());
                        }
                    }
                    // out[i] = x_lo * … * x_i, in place on the slot
                    for i in lo + 1..hi {
                        let (head, tail) = out.split_at_mut(i);
                        let rhs = match &head[i - 1] {
                            Slot::Prefix(v) => v,
                            Slot::Done(_) => unreachable!("the range is pending"),
                        };
                        match &mut tail[0] {
                            Slot::Prefix(v) => *v *= rhs,
                            Slot::Done(_) => unreachable!("the range is pending"),
                        }
                    }

                    // One inversion decides the range: the inverse of the total product
                    // unwinds into every element's inverse; a gcd with the modulus sends the
                    // bisection into both halves (only the bad one will recurse further).
                    let total = match &out[hi - 1] {
                        Slot::Prefix(v) => v.inv_or_gcd(),
                        Slot::Done(_) => unreachable!("the range is pending"),
                    };
                    match total {
                        Inversion::Inverse(mut acc) => {
                            // out[i] = acc * P_{i-1} and acc *= x_i, descending
                            for i in (lo + 1..hi).rev() {
                                let (head, tail) = out.split_at_mut(i);
                                let rhs = match &head[i - 1] {
                                    Slot::Prefix(v) => v,
                                    Slot::Done(_) => unreachable!("the range is pending"),
                                };
                                let mut prod = acc.clone();
                                prod *= rhs;
                                tail[0] = Slot::Done(Inversion::Inverse(prod));
                                acc *= &xs[i];
                            }
                            out[lo] = Slot::Done(Inversion::Inverse(acc));
                        }
                        Inversion::NonInvertible(_) => {
                            let mid = lo + (hi - lo) / 2;
                            stack.push((lo, mid, true));
                            stack.push((mid, hi, true));
                        }
                    }
                }

                out.into_iter()
                    .map(|slot| match slot {
                        Slot::Done(inversion) => inversion,
                        Slot::Prefix(_) => unreachable!("every range is resolved"),
                    })
                    .collect()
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
pub(crate) use impl_modular_invert_batch;
pub(crate) use impl_modular_odd_sqrt;
