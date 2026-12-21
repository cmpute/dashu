//! `NumOrd` / `NumHash` for [`CBig`] (behind the `num-order` feature), mirroring `FBig`'s surface.
//!
//! `NumOrd` agrees with the lexicographic [`Ord`](crate::cbig::CBig) (by real, then imaginary).
//! `NumHash` mirrors the `num-order` crate's `Complex<f32>`/`Complex<f64>` hashing: the number is
//! treated as `a + b·i` and the per-part residues are combined algebraically into a single field
//! element `a + bterm` (where `bterm = ∓PROOT²·b²`, sign of `b`), rather than hashing the parts
//! sequentially. This keeps a `CBig` and a `num-complex` `Complex` of the same value in sync.
//! Consistency relies on `dashu-float`'s `Repr` residue equalling num-order's `f64` `fhash` for the
//! same finite value.

use crate::cbig::CBig;
use crate::cmp::lex_cmp;
use _num_modular::{FixedMersenneInt, ModularInteger};
use core::cmp::Ordering;
use core::hash::Hasher;
use dashu_float::round::Round;
use dashu_int::Word;
use num_order::{NumHash, NumOrd};

/// The *bterm* in num-order's `Complex<f64>` NumHash: `∓PROOT²·b²` (sign of `b`).
#[inline]
fn bterm(b: i128) -> i128 {
    type MInt = FixedMersenneInt<127, 1>;
    const M127U: u128 = i128::MAX as u128;
    const PROOT: u128 = i32::MAX as u128;

    if b >= 0 {
        let pb = MInt::new(b as u128, &M127U) * PROOT;
        -((pb * pb).residue() as i128)
    } else {
        let pb = MInt::new((-b) as u128, &M127U) * PROOT;
        (pb * pb).residue() as i128
    }
}

impl<R1: Round, R2: Round, const B: Word> NumOrd<CBig<R2, B>> for CBig<R1, B> {
    #[inline]
    fn num_cmp(&self, other: &CBig<R2, B>) -> Ordering {
        lex_cmp(&self.re, &self.im, &other.re, &other.im)
    }

    #[inline]
    fn num_partial_cmp(&self, other: &CBig<R2, B>) -> Option<Ordering> {
        Some(self.num_cmp(other))
    }
}

impl<R: Round, const B: Word> NumHash for CBig<R, B> {
    fn num_hash<H: Hasher>(&self, state: &mut H) {
        // Mirror num-order's `Complex<f64>` NumHash: z = a + b·i, hash(a + bterm).
        let a = self.re().num_hash_residue();
        let b = self.im().num_hash_residue();
        a.wrapping_add(bterm(b)).num_hash(state)
    }
}
