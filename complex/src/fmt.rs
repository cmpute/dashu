//! [`Display`] / [`Debug`] for [`CBig`] in the algebraic `a+bi` notation.
//!
//! This diverges from MPC's parenthesized `"(re im)"` form: `dashu-cmplx` uses the human-readable
//! algebraic notation (the `num-complex` idiom). The parenthesized form is **not** accepted on input.

use crate::cbig::CBig;
use core::fmt::{self, Debug, Display, Formatter, Write};
use dashu_float::round::Round;
use dashu_float::{FBig, Repr};
use dashu_int::{IBig, Word};

/// A part is a unit (value exactly `±1`) iff its normalized significand is `±1` at exponent `0`.
fn is_unit<const B: Word>(repr: &Repr<B>) -> bool {
    repr.exponent() == 0 && {
        let s = repr.significand();
        *s == IBig::ONE || *s == IBig::NEG_ONE
    }
}

impl<R: Round, const B: Word> Display for CBig<R, B> {
    /// Format in algebraic `a+bi` form: `"1+2i"`, `"-3-4i"`, `"5"` (pure real), `"-7i"` (pure
    /// imaginary), `"i"` (`0+1i`), `"-i"` (`0-1i`). The imaginary term always carries an explicit
    /// sign, a unit coefficient is elided, and a zero imaginary is omitted. Each coefficient uses
    /// [`FBig`]'s native `Display` (specials render as `inf` / `-inf`).
    fn fmt(&self, f: &mut Formatter<'_>) -> fmt::Result {
        let fctx = self.context.float();
        let re_zero = self.re.is_pos_zero() || self.re.is_neg_zero();
        let im_zero = self.im.is_pos_zero() || self.im.is_neg_zero();
        let im_neg = self.im.sign() == dashu_base::Sign::Negative;
        let im_unit = is_unit(&self.im);

        if im_zero {
            // pure real (incl. 0+0i → "0")
            let re = FBig::from_repr(self.re.clone(), fctx);
            return Display::fmt(&re, f);
        }

        // imaginary part is nonzero
        if !re_zero {
            let re = FBig::from_repr(self.re.clone(), fctx);
            Display::fmt(&re, f)?;
            f.write_char(if im_neg { '-' } else { '+' })?;
        } else if im_neg {
            f.write_char('-')?;
        }
        if !im_unit {
            let im_abs_repr = if im_neg {
                -self.im.clone()
            } else {
                self.im.clone()
            };
            let im_abs = FBig::from_repr(im_abs_repr, fctx);
            Display::fmt(&im_abs, f)?;
        }
        f.write_char('i')
    }
}

impl<R: Round, const B: Word> Debug for CBig<R, B> {
    /// Structured form `"re:<re> im:<im> (prec: <p>)"` — e.g.
    /// `"re:1 * 2 ^ -1 im:1 * 2 ^ -2 (prec: 53)"` — for quick inspection. The parts render
    /// through their raw [`Repr`] `Debug` (`significand * base ^ exponent`, no per-part
    /// context), *not* through `FBig`'s `Display`: a base-2 part's `Display` is native binary
    /// positional (`0.1` = one half), which reads as garbage when glanced at as decimal — and
    /// a per-part context suffix would triple the `prec` noise. The alternate `#` form exposes
    /// the same fields structurally.
    fn fmt(&self, f: &mut Formatter<'_>) -> fmt::Result {
        if f.alternate() {
            f.debug_struct("CBig")
                .field("re", &self.re)
                .field("im", &self.im)
                .field("precision", &self.context.precision())
                .finish()
        } else {
            f.write_fmt(format_args!(
                "re:{:?} im:{:?} (prec: {})",
                self.re,
                self.im,
                self.context.precision()
            ))
        }
    }
}
