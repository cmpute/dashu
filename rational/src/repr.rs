use dashu_base::{
    utils::{next_down, next_up},
    EstimatedLog2, Gcd,
};
use dashu_int::{IBig, UBig};

#[cfg_attr(
    feature = "rkyv_v07",
    derive(rkyv_v07::Archive, rkyv_v07::Serialize, rkyv_v07::Deserialize)
)]
// `rkyv_v07` and `rkyv_v08` are mutually exclusive; when both are enabled (e.g. `--all-features`)
// the 0.7 derive wins so the two versions' generated `Archived*`/`*Resolver` type names don't collide.
#[cfg_attr(
    all(feature = "rkyv_v08", not(feature = "rkyv_v07")),
    derive(rkyv_v08::Archive, rkyv_v08::Serialize, rkyv_v08::Deserialize)
)]
#[cfg_attr(all(feature = "rkyv_v08", not(feature = "rkyv_v07")), rkyv(crate = rkyv_v08))]
pub struct Repr {
    pub(crate) numerator: IBig,
    pub(crate) denominator: UBig,
}

impl Repr {
    /// Remove the common factors between numerator and denominator
    pub fn reduce(self) -> Repr {
        if self.numerator.is_zero() {
            return Repr::zero();
        }

        let g = (&self.numerator).gcd(&self.denominator);
        Repr {
            numerator: self.numerator / &g,
            denominator: self.denominator / g,
        }
    }

    /// Remove the common factors with the hint, that is the factors are calculated
    /// as `gcd(hint, gcd(numerator, denominator))`
    pub fn reduce_with_hint(self, hint: UBig) -> Repr {
        if self.numerator.is_zero() {
            return Repr::zero();
        }

        let g = hint.gcd(&self.numerator).gcd(&self.denominator);
        Repr {
            numerator: self.numerator / &g,
            denominator: self.denominator / g,
        }
    }

    /// Remove only common factor of power of 2, which is cheap
    pub fn reduce2(self) -> Repr {
        if self.numerator.is_zero() {
            return Repr::zero();
        }

        let n_zeros = self.numerator.trailing_zeros().unwrap_or_default();
        let d_zeros = self.denominator.trailing_zeros().unwrap();
        let zeros = n_zeros.min(d_zeros);

        if zeros > 0 {
            Repr {
                numerator: self.numerator >> zeros,
                denominator: self.denominator >> zeros,
            }
        } else {
            self
        }
    }

    #[inline]
    pub const fn zero() -> Repr {
        Repr {
            numerator: IBig::ZERO,
            denominator: UBig::ONE,
        }
    }
    #[inline]
    pub const fn one() -> Repr {
        Repr {
            numerator: IBig::ONE,
            denominator: UBig::ONE,
        }
    }
    #[inline]
    pub const fn neg_one() -> Repr {
        Repr {
            numerator: IBig::NEG_ONE,
            denominator: UBig::ONE,
        }
    }

    /// This methods only check if the numerator and denominator have common factor 2.
    /// It should be prevented to use this method to directly generate an RBig instance.
    pub const unsafe fn from_static_words(
        sign: dashu_base::Sign,
        numerator_words: &'static [dashu_int::Word],
        denominator_words: &'static [dashu_int::Word],
    ) -> Self {
        let numerator = IBig::from_static_words(sign, numerator_words);
        let denominator = UBig::from_static_words(denominator_words);

        // check whether the numbers are reduced
        let num_zeros = match numerator.trailing_zeros() {
            Some(n) => n,
            None => 0,
        };
        let den_zeros = match denominator.trailing_zeros() {
            Some(n) => n,
            None => 0,
        };
        assert!(!(num_zeros > 0 && den_zeros > 0));

        Self {
            numerator,
            denominator,
        }
    }
}

// This custom implementation is necessary due to https://github.com/rust-lang/rust/issues/98374
impl Clone for Repr {
    #[inline]
    fn clone(&self) -> Self {
        Self {
            numerator: self.numerator.clone(),
            denominator: self.denominator.clone(),
        }
    }

    #[inline]
    fn clone_from(&mut self, source: &Self) {
        self.numerator.clone_from(&source.numerator);
        self.denominator.clone_from(&source.denominator);
    }
}

impl EstimatedLog2 for Repr {
    #[inline]
    fn log2_est(&self) -> f32 {
        self.numerator.log2_est() - self.denominator.log2_est()
    }

    fn log2_bounds(&self) -> (f32, f32) {
        // Compute `a - b` rounded to the nearest float, together with the rounding error
        // `(a - b) - result` (which is exactly representable, see the error-free
        // transformation of a sum by Knuth and Møller). The error is NaN (and compares
        // false with everything) when the result is not finite.
        fn sub_with_error(a: f32, b: f32) -> (f32, f32) {
            let b = -b;
            let sum = a + b;
            let a_virtual = sum - b;
            let b_virtual = sum - a_virtual;
            let error = (a - a_virtual) + (b - b_virtual);
            (sum, error)
        }

        let (n_lb, n_ub) = self.numerator.log2_bounds();
        let (d_lb, d_ub) = self.denominator.log2_bounds();
        // The differences of the bounds are rounded to the nearest float, which can
        // land on the wrong side. Step outwards whenever the subtraction is inexact.
        let (lb, lb_err) = sub_with_error(n_lb, d_ub);
        let (ub, ub_err) = sub_with_error(n_ub, d_lb);
        (
            if lb_err < 0. { next_down(lb) } else { lb },
            if ub_err > 0. { next_up(ub) } else { ub },
        )
    }
}
