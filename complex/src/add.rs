//! Complex addition and subtraction.
//!
//! Addition and subtraction are componentwise perfectly-rounded real additions/subtractions on each
//! part, forwarded through the shared `impl_cbig_binop!` macro (same pattern as `Mul` / `Div`).

use crate::cbig::CBig;
use crate::repr::{combine_parts, CfpResult, Context};
use core::ops::{Add, AddAssign, Sub, SubAssign};
use dashu_float::round::Round;
use dashu_int::Word;

impl<R: Round> Context<R> {
    /// Add two complex numbers under this context (context layer).
    ///
    /// Returns a [`CfpResult`] carrying each part's inexactness. Addition is componentwise, so each
    /// part is a single correctly-rounded real addition.
    pub fn add<const B: Word>(&self, z: &CBig<R, B>, w: &CBig<R, B>) -> CfpResult<R, B> {
        let re = self.float().add(z.re(), w.re())?;
        let im = self.float().add(z.im(), w.im())?;
        Ok(combine_parts(re, im))
    }

    /// Subtract two complex numbers under this context (context layer).
    ///
    /// Returns a [`CfpResult`] carrying each part's inexactness. Subtraction is componentwise, so each
    /// part is a single correctly-rounded real subtraction.
    pub fn sub<const B: Word>(&self, z: &CBig<R, B>, w: &CBig<R, B>) -> CfpResult<R, B> {
        let re = self.float().sub(z.re(), w.re())?;
        let im = self.float().sub(z.im(), w.im())?;
        Ok(combine_parts(re, im))
    }
}

// --- Add: all four ref/val combinations, plus Assign, via the shared macro ---
crate::helper_macros::impl_cbig_binop!(Add, add, AddAssign, add_assign);

// --- Sub: all four ref/val combinations, plus Assign, via the shared macro ---
crate::helper_macros::impl_cbig_binop!(Sub, sub, SubAssign, sub_assign);
