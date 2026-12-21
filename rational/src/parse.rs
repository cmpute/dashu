use crate::{
    rbig::{RBig, Relaxed},
    repr::Repr,
};
use core::{num::IntErrorKind, str::FromStr};
use dashu_base::{ParseError, Sign};
use dashu_int::{IBig, UBig};

impl Repr {
    fn from_str_radix(src: &str, radix: u32) -> Result<Self, ParseError> {
        if let Some(slash) = src.find('/') {
            if src[slash + 1..].contains('/') {
                return Err(ParseError::InvalidSyntax);
            }
            let num = IBig::from_str_radix(&src[..slash], radix)?;
            let den = IBig::from_str_radix(&src[slash + 1..], radix)?;
            let (sign, den) = den.into_parts();
            if den.is_zero() {
                // a zero denominator is not a rational number
                return Err(ParseError::InvalidSyntax);
            }
            Ok(Repr {
                numerator: num * sign,
                denominator: den,
            })
        } else {
            let n = IBig::from_str_radix(src, radix)?;
            Ok(Repr {
                numerator: n,
                denominator: UBig::ONE,
            })
        }
    }

    pub fn from_str_with_radix_prefix(src: &str) -> Result<(Self, u8), ParseError> {
        if let Some(slash) = src.find('/') {
            if src[slash + 1..].contains('/') {
                return Err(ParseError::InvalidSyntax);
            }
            // first parse the numerator part
            let (num, num_radix) = IBig::from_str_with_radix_prefix(&src[..slash])?;
            let (den, den_radix) = IBig::from_str_with_radix_default(&src[slash + 1..], num_radix)?;
            let (den_sign, den) = den.into_parts();

            if num_radix != den_radix {
                return Err(ParseError::InconsistentRadix);
            }
            if den.is_zero() {
                // a zero denominator is not a rational number
                return Err(ParseError::InvalidSyntax);
            }
            Ok((
                Repr {
                    numerator: num * den_sign,
                    denominator: den,
                },
                num_radix,
            ))
        } else {
            let (n, radix) = IBig::from_str_with_radix_prefix(src)?;
            Ok((
                Repr {
                    numerator: n,
                    denominator: UBig::ONE,
                },
                radix,
            ))
        }
    }

    /// Parse a positional-expansion literal in the given `radix` (with optional exponent
    /// and repeating part) into an (unreduced) [Repr]. See [RBig::from_str_expanded] for
    /// the accepted syntax.
    fn from_str_expanded(src: &str, radix: u8) -> Result<Self, ParseError> {
        assert!((2..=36).contains(&radix), "radix must be between 2 and 36");

        // parse and remove the sign
        let (sign, src) = match src.strip_prefix('-') {
            Some(rest) => (Sign::Negative, rest),
            None => (Sign::Positive, src.strip_prefix('+').unwrap_or(src)),
        };

        // locate the scale marker and parse the trailing exponent. For radix 10 the
        // printer emits `e`/`E`; for every other radix it emits `@` exclusively — and
        // `e`/`E` are themselves valid digits once radix >= 15, so they must not be
        // treated as a marker there. `@` is never a digit, so it is always safe.
        let marker_pos = if radix == 10 {
            src.rfind(['e', 'E', '@'])
        } else {
            src.rfind('@')
        };
        let (scale, body) = match marker_pos {
            Some(pos) => {
                let scale = match src[pos + 1..].parse::<isize>() {
                    Ok(v) => v,
                    Err(e) => match e.kind() {
                        IntErrorKind::Empty => return Err(ParseError::NoDigits),
                        _ => return Err(ParseError::InvalidDigit),
                    },
                };
                (scale, &src[..pos])
            }
            None => (0isize, src),
        };

        // split off the repeating block, if any: it must be `(digits)` at the very end
        let (main, repetend) = match body.find('(') {
            None => (body, None),
            Some(open) => {
                let close = match body.rfind(')') {
                    Some(c) if c + 1 == body.len() => c,
                    _ => return Err(ParseError::InvalidSyntax),
                };
                let rep_str = &body[open + 1..close];
                if rep_str.is_empty() {
                    return Err(ParseError::InvalidSyntax);
                }
                // the repeating block must follow a decimal point
                let main = &body[..open];
                if !main.contains('.') {
                    return Err(ParseError::InvalidSyntax);
                }
                (main, Some(rep_str))
            }
        };

        // split main into int[.fract] parts
        let (int_str, fract_str) = match main.find('.') {
            Some(dot) => (&main[..dot], &main[dot + 1..]),
            None => (main, ""),
        };

        // The sign has already been consumed, so every remaining run must consist of digits
        // and separators only. The integer parser used below would accept a leading `+`,
        // which must neither be allowed here nor be counted as a digit.
        for part in [Some(int_str), Some(fract_str), repetend]
            .into_iter()
            .flatten()
        {
            if part.starts_with(['+', '-']) {
                return Err(ParseError::InvalidDigit);
            }
        }

        // count written digits (underscores are separators, not digits) for the NoDigits guard
        let int_digits = int_str.len() - int_str.matches('_').count();
        let fract_digits = fract_str.len() - fract_str.matches('_').count();
        let rep_digits = repetend.map_or(0, |s| s.len() - s.matches('_').count());
        if int_digits + fract_digits + rep_digits == 0 {
            return Err(ParseError::NoDigits);
        }
        if repetend.is_some() && rep_digits == 0 {
            // a repetend holding only separators is as empty as `()`
            return Err(ParseError::InvalidSyntax);
        }

        let base = UBig::from(radix);
        let int_val: UBig = if int_str.is_empty() {
            UBig::ZERO
        } else {
            UBig::from_str_radix(int_str, radix as u32)?
        };
        let fract_val: UBig = if fract_str.is_empty() {
            UBig::ZERO
        } else {
            UBig::from_str_radix(fract_str, radix as u32)?
        };

        // assemble the value as numerator/denominator (B = radix, p = #frac digits,
        // q = #repetend digits):
        //   terminating a.b    = (a*B^p + b) / B^p
        //   repeating  a.b(c)  = a + (b*(B^q-1) + c) / ((B^q-1) * B^p)
        let (num, den) = if let Some(rep_str) = repetend {
            let rep_val = UBig::from_str_radix(rep_str, radix as u32)?;
            let b_p = base.pow(fract_digits);
            let unit = base.pow(rep_digits) - UBig::ONE; // B^q - 1
            let fract_den = &unit * &b_p; // (B^q-1)*B^p
            let fract_num = fract_val * &unit + rep_val; // b*(B^q-1) + c
            let num = int_val * &fract_den + fract_num; // a*fract_den + fract_num
            (num, fract_den)
        } else {
            let den = base.pow(fract_digits);
            let num = int_val * &den + fract_val;
            (num, den)
        };

        // A zero value stays zero whatever the exponent is; return before building the
        // (possibly astronomically large) scale factor.
        if num.is_zero() {
            return Ok(Repr::zero());
        }

        // apply the exponent scale
        let abs_scale = scale.unsigned_abs();
        let scale_factor = base.pow(abs_scale);
        let (num, den) = if scale >= 0 {
            (num * scale_factor, den)
        } else {
            (num, den * scale_factor)
        };

        Ok(Repr {
            numerator: sign * num,
            denominator: den,
        })
    }
}

impl RBig {
    /// Convert a string in a given base to [RBig].
    ///
    /// The numerator and the denominator are separated by `/`.
    /// `src` may contain an optional `+` prefix.
    /// Digits 10-35 are represented by `a-z` or `A-Z`.
    ///
    /// A zero denominator (such as `"1/0"`) is rejected with [`ParseError::InvalidSyntax`].
    ///
    /// # Examples
    /// ```
    /// # use dashu_base::ParseError;
    /// # use dashu_ratio::RBig;
    /// assert_eq!(
    ///     RBig::from_str_radix("+7ab/-sse", 32)?,
    ///     RBig::from_parts((-7499).into(), 29582u16.into())
    /// );
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn from_str_radix(src: &str, radix: u32) -> Result<Self, ParseError> {
        Repr::from_str_radix(src, radix).map(|repr| RBig(repr.reduce()))
    }

    /// Convert a string with optional radix prefixes to [RBig], return the
    /// parsed integer and radix. If no prefix is present, then the default radix 10
    /// will be used for parsing.
    ///
    /// `src` may contain an '+' or `-` prefix before the radix prefix of both the
    /// numerator and denominator.
    ///
    /// Allowed prefixes: `0b` for binary, `0o` for octal, `0x` for hexadecimal.
    ///
    /// If the radix prefixes for the numerator and the denominator are not the same,
    /// then a ParseError will be returned. The radix prefix for the denominator can be
    /// omitted, and the radix for the numerator will used for parsing.
    ///
    /// A zero denominator is rejected with [`ParseError::InvalidSyntax`].
    ///
    /// # Examples
    /// ```
    /// # use dashu_base::ParseError;
    /// # use dashu_ratio::RBig;
    /// assert_eq!(RBig::from_str_with_radix_prefix("+0o17/25")?,
    ///     (RBig::from_parts(0o17.into(), 0o25u8.into()), 8));
    /// assert_eq!(RBig::from_str_with_radix_prefix("-0x1f/-0x1e")?,
    ///     (RBig::from_parts(0x1f.into(), 0x1eu8.into()), 16));
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn from_str_with_radix_prefix(src: &str) -> Result<(Self, u8), ParseError> {
        Repr::from_str_with_radix_prefix(src).map(|(repr, radix)| (Self(repr.reduce()), radix))
    }

    /// Convert a positional-expansion string in the given `radix` (2–36) to [RBig].
    ///
    /// Accepts fixed-point (`1.5`, `-.25`, `3.`), scientific, and repeating notation where
    /// the repeating block (repetend) is enclosed in parentheses after the radix point
    /// (`0.1(6)` = 1/6, `0.(3)` = 1/3, `1.1(6)` = 7/6). Underscore separators are allowed
    /// in any digit run. Digits above 9 are `a`–`z` or `A`–`Z` (case-insensitive).
    ///
    /// The scientific-notation marker follows what [`RBig::in_expanded`] emits: `e`/`E`
    /// (or `@`) for radix 10, and `@` only for every other radix — `e`/`E` are valid
    /// digits once `radix >= 15`, so they are never treated as a marker there. The
    /// exponent itself is a signed decimal integer.
    ///
    /// Unlike `FBig` (and the C hex-float syntax it accepts), the `p`/`P` binary-exponent
    /// marker is **not** recognized — `0x1.23p4` is not a valid literal here. `p`/`P` are
    /// simply digits (valid once `radix >= 26`); use `@` for a scaled expansion in any
    /// non-decimal base.
    ///
    /// At least one digit is required overall. This method is the inverse of
    /// [`RBig::in_expanded`]:
    /// - terminating expansions round-trip through `format!("{:.N}", x.in_expanded(radix))`
    ///   for any `N` at least as large as the number of fractional digits;
    /// - every rational, including repeating expansions, round-trips exactly through
    ///   `format!("{:#}", x.in_expanded(radix))` (use `{:#.N}` with a larger `N` when the
    ///   repetend is longer than the printer's default detection budget).
    ///
    /// For base-10 literals specifically, see the [`RBig::from_str_decimal`] alias. For
    /// `numerator/denominator` notation use [`RBig::from_str`] / [`RBig::from_str_radix`].
    ///
    /// # Exponent size
    ///
    /// The result is an exact rational, so a nonzero literal with the exponent `±N` has a
    /// numerator or a denominator of about `N` digits: the time and the memory needed are
    /// proportional to the exponent, not to the length of the literal (`1e1000000000` is a
    /// 400 MB integer). An exponent too large for the available memory fails like any other
    /// huge integer computation, such as [`UBig::pow`](dashu_int::UBig::pow) (see Panics).
    /// Bound the exponent before parsing a literal from an untrusted source.
    ///
    /// # Panics
    ///
    /// Panics if `radix` is not in `2..=36`.
    ///
    /// Panics if the value has an exponent so large that its numerator or denominator
    /// cannot be allocated (`1e999999999999`). A zero value is zero whatever its exponent is.
    ///
    /// # Errors
    ///
    /// Returns [`ParseError::NoDigits`] if the input contains no digits, and
    /// [`ParseError::InvalidDigit`] for an invalid digit or exponent (a sign is only
    /// accepted at the very start of the literal and directly after the exponent marker).
    /// An unclosed or empty repetend (including one that holds only `_` separators), or a
    /// repetend with no preceding radix point, returns [`ParseError::InvalidSyntax`].
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::ParseError;
    /// # use core::str::FromStr;
    /// # use dashu_ratio::RBig;
    /// assert_eq!(RBig::from_str_expanded("1.5", 10)?, RBig::from_str("3/2")?);
    /// // binary: 0.1 = 1/2, repeating 0.(01) = 1/3
    /// assert_eq!(RBig::from_str_expanded("0.1", 2)?, RBig::from_str("1/2")?);
    /// assert_eq!(RBig::from_str_expanded("0.(01)", 2)?, RBig::from_str("1/3")?);
    /// // hexadecimal: ff = 255, and 0.1@1 ( = 1/16 × 16) = 1
    /// assert_eq!(RBig::from_str_expanded("ff", 16)?, RBig::from_str("255")?);
    /// assert_eq!(RBig::from_str_expanded("0.1@1", 16)?, RBig::ONE);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn from_str_expanded(src: &str, radix: u8) -> Result<Self, ParseError> {
        Repr::from_str_expanded(src, radix).map(|repr| RBig(repr.reduce()))
    }

    /// Convert a base-10 decimal string to [RBig].
    ///
    /// This is a convenience alias for [`RBig::from_str_expanded`] with `radix = 10`;
    /// see that method for the full grammar and round-trip properties.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::ParseError;
    /// # use core::str::FromStr;
    /// # use dashu_ratio::RBig;
    /// assert_eq!(RBig::from_str_decimal("1.5")?, RBig::from_str("3/2")?);
    /// assert_eq!(RBig::from_str_decimal("1.234e2")?, RBig::from_str("617/5")?); // = 123.4
    /// assert_eq!(RBig::from_str_decimal("0.1(6)")?, RBig::from_str("1/6")?);   // repeating
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn from_str_decimal(src: &str) -> Result<Self, ParseError> {
        Self::from_str_expanded(src, 10)
    }
}

impl FromStr for RBig {
    type Err = ParseError;

    #[inline]
    fn from_str(s: &str) -> Result<Self, ParseError> {
        Self::from_str_radix(s, 10)
    }
}

impl Relaxed {
    /// Convert a string in a given base to [Relaxed].
    ///
    /// See [RBig::from_str_radix] for details.
    #[inline]
    pub fn from_str_radix(src: &str, radix: u32) -> Result<Self, ParseError> {
        Repr::from_str_radix(src, radix).map(|repr| Relaxed(repr.reduce2()))
    }

    /// Convert a string with optional radix prefixes to [RBig], return the
    /// parsed integer and radix.
    ///
    /// See [RBig::from_str_with_radix_prefix] for details.
    #[inline]
    pub fn from_str_with_radix_prefix(src: &str) -> Result<(Self, u8), ParseError> {
        Repr::from_str_with_radix_prefix(src).map(|(repr, radix)| (Self(repr.reduce2()), radix))
    }

    /// Convert a positional-expansion string in the given `radix` (2–36) to [Relaxed].
    ///
    /// See [`RBig::from_str_expanded`] for the accepted syntax. The result is only reduced
    /// by powers of 2 (per [Relaxed]'s invariant), so the denominator may retain factors
    /// that share no power of 2 with the radix; e.g. `Relaxed::from_str_expanded("0.5", 10)`
    /// holds `5/10`, which compares equal to `1/2`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::ParseError;
    /// # use core::str::FromStr;
    /// # use dashu_ratio::Relaxed;
    /// let r = Relaxed::from_str_expanded("0.5", 10)?;
    /// assert_eq!(r, Relaxed::from_str("1/2")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn from_str_expanded(src: &str, radix: u8) -> Result<Self, ParseError> {
        Repr::from_str_expanded(src, radix).map(|repr| Relaxed(repr.reduce2()))
    }

    /// Convert a base-10 decimal string to [Relaxed].
    ///
    /// This is a convenience alias for [`Relaxed::from_str_expanded`] with `radix = 10`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::ParseError;
    /// # use core::str::FromStr;
    /// # use dashu_ratio::Relaxed;
    /// let r = Relaxed::from_str_decimal("0.5")?;
    /// assert_eq!(r, Relaxed::from_str("1/2")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn from_str_decimal(src: &str) -> Result<Self, ParseError> {
        Self::from_str_expanded(src, 10)
    }
}

impl FromStr for Relaxed {
    type Err = ParseError;

    #[inline]
    fn from_str(s: &str) -> Result<Self, ParseError> {
        Self::from_str_radix(s, 10)
    }
}
