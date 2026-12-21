//! [`FromStr`] for [`CBig`] — the algebraic `a+bi` grammar that [`Display`](crate::CBig) emits.
//!
//! Accepts an optional real term and an optional `"<sign><coeff>i"` imaginary term (at least one
//! required): `"5"`, `"-7i"`, `"i"`, `"-i"`, `"1+2i"`, `"-3-4i"`. Each coefficient parses via
//! [`FBig`]'s `FromStr` (so `inf`/`-inf` are accepted). The MPC parenthesized `"(re im)"` form and
//! anything else malformed yield a [`ParseError`].

use crate::cbig::CBig;
use core::str::FromStr;
use dashu_base::ParseError;
use dashu_float::round::Round;
use dashu_float::{FBig, Repr};
use dashu_int::Word;

impl<R: Round, const B: Word> FromStr for CBig<R, B> {
    type Err = ParseError;

    fn from_str(s: &str) -> Result<Self, ParseError> {
        let s = s.trim();
        if s.is_empty() {
            return Err(ParseError::NoDigits);
        }
        // Reject the MPC parenthesized form "(re im)" outright.
        if s.contains('(') || s.contains(')') {
            return Err(ParseError::InvalidSyntax);
        }

        // The only valid 'i' is the trailing imaginary-unit marker.
        let i_count = s.bytes().filter(|&c| c == b'i').count();
        if i_count > 1 {
            return Err(ParseError::InvalidSyntax);
        }

        if i_count == 0 {
            // pure real term
            let re = FBig::<R, B>::from_str(s)?;
            return Ok(CBig::from(re));
        }

        // exactly one 'i', and it must be the final character
        if !s.ends_with('i') {
            return Err(ParseError::InvalidSyntax);
        }
        let prefix = &s[..s.len() - 1];

        // Split prefix into the real term and the imaginary coefficient. The imaginary coefficient
        // starts at the last '+' / '-' that is *not* at the leading position; if there is none, the
        // whole prefix (if any) is the imaginary coefficient and the real term is empty.
        let split = prefix.rfind(['+', '-']).filter(|&pos| pos > 0);
        let (real_str, imag_str) = match split {
            Some(pos) => (&prefix[..pos], &prefix[pos..]),
            None => ("", prefix),
        };

        let im = match imag_str {
            "" | "+" => FBig::<R, B>::ONE,
            "-" => FBig::<R, B>::NEG_ONE,
            other => FBig::<R, B>::from_str(other)?,
        };

        let re = if real_str.is_empty() {
            // implicit real zero carries the imaginary part's precision
            FBig::from_repr(Repr::zero(), im.context())
        } else {
            FBig::<R, B>::from_str(real_str)?
        };

        Ok(CBig::from_parts(re, im))
    }
}
