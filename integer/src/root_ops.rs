use dashu_base::{CubicRoot, CubicRootRem, NthRoot, NthRootRem, Sign, SquareRoot, SquareRootRem};

use crate::{
    error::{panic_root_negative, panic_root_zeroth},
    ibig::IBig,
    ubig::UBig,
};

impl NthRoot for UBig {
    type Output = UBig;

    #[inline]
    fn nth_root(&self, n: usize) -> Self::Output {
        UBig(self.repr().nth_root(n))
    }
}

impl NthRootRem for UBig {
    type Output = UBig;

    #[inline]
    fn nth_root_rem(&self, n: usize) -> (Self::Output, Self) {
        let (root, rem) = self.repr().nth_root_rem(n);
        (UBig(root), UBig(rem))
    }
}

impl UBig {
    /// Calculate the nth-root of the integer together with whether it is exact.
    ///
    /// Returns `(r, exact)` where `r` is the floor nth root (`r`<sup>`n`</sup> ≤ `self`
    /// < `(r + 1)`<sup>`n`</sup>), and `exact` is `true` exactly when
    /// `r`<sup>`n`</sup> = `self`. Unlike [`NthRootRem::nth_root_rem`], this does not
    /// materialize the remainder for composite orders, so it avoids an extra power
    /// when the caller only needs the exactness flag.
    ///
    /// This inherent method shadows [`NthRoot::nth_root`] (which returns the root
    /// without the exactness flag) in method-call position; call the trait explicitly
    /// when only the root is needed, or take `.0` of the tuple.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::NthRoot;
    /// # use dashu_int::UBig;
    /// assert_eq!(
    ///     UBig::from(1024u16).nth_root(5),
    ///     (UBig::from(4u8), true)
    /// );
    /// assert_eq!(
    ///     UBig::from(1001u16).nth_root(3),
    ///     (UBig::from(10u8), false)
    /// );
    /// // the `NthRoot` trait returns the root without the exactness flag
    /// assert_eq!(NthRoot::nth_root(&UBig::from(1024u16), 5), UBig::from(4u8));
    /// ```
    ///
    /// # Panics
    ///
    /// If `n` is zero
    #[inline]
    pub fn nth_root(&self, n: usize) -> (UBig, bool) {
        let (root, exact) = self.repr().nth_root_with_exact(n);
        (UBig(root), exact)
    }
}

impl SquareRoot for UBig {
    type Output = UBig;
    #[inline]
    fn sqrt(&self) -> Self::Output {
        UBig(self.repr().sqrt())
    }
}

impl SquareRootRem for UBig {
    type Output = UBig;
    #[inline]
    fn sqrt_rem(&self) -> (Self, Self) {
        let (s, r) = self.repr().sqrt_rem();
        (UBig(s), UBig(r))
    }
}

impl CubicRoot for UBig {
    type Output = UBig;
    #[inline]
    fn cbrt(&self) -> Self::Output {
        UBig(self.repr().cbrt())
    }
}

impl CubicRootRem for UBig {
    type Output = UBig;
    #[inline]
    fn cbrt_rem(&self) -> (Self::Output, Self) {
        let (root, rem) = self.repr().cbrt_rem();
        (UBig(root), UBig(rem))
    }
}

impl NthRoot for IBig {
    type Output = IBig;

    #[inline]
    fn nth_root(&self, n: usize) -> Self::Output {
        if n == 0 {
            panic_root_zeroth()
        }

        let (sign, mag) = self.as_sign_repr();
        if sign == Sign::Negative && n % 2 == 0 {
            panic_root_negative()
        }

        IBig(mag.nth_root(n).with_sign(sign))
    }
}

impl IBig {
    /// Calculate the nth-root of the integer together with whether it is exact.
    ///
    /// Returns `(r, exact)` where `r` is the nth root truncated toward zero (for a
    /// negative integer with an odd `n`, `|r|`<sup>`n`</sup> ≤ |`self`| <
    /// (|`r`| + 1)<sup>`n`</sup>), and `exact` is `true` exactly when
    /// `r`<sup>`n`</sup> = `self`. Unlike [`NthRootRem::nth_root_rem`], this does not
    /// materialize the remainder for composite orders, so it avoids an extra power
    /// when the caller only needs the exactness flag.
    ///
    /// This inherent method shadows [`NthRoot::nth_root`] (which returns the root
    /// without the exactness flag) in method-call position; call the trait explicitly
    /// when only the root is needed, or take `.0` of the tuple.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::NthRoot;
    /// # use dashu_int::IBig;
    /// assert_eq!(
    ///     IBig::from(-1024).nth_root(5),
    ///     (IBig::from(-4), true)
    /// );
    /// assert_eq!(
    ///     IBig::from(-1001).nth_root(3),
    ///     (IBig::from(-10), false)
    /// );
    /// // the `NthRoot` trait returns the root without the exactness flag
    /// assert_eq!(NthRoot::nth_root(&IBig::from(-1024), 5), IBig::from(-4));
    /// ```
    ///
    /// # Panics
    ///
    /// If `n` is zero, or if `n` is even when the integer is negative.
    #[inline]
    pub fn nth_root(&self, n: usize) -> (IBig, bool) {
        if n == 0 {
            panic_root_zeroth()
        }

        let (sign, mag) = self.as_sign_repr();
        if sign == Sign::Negative && n % 2 == 0 {
            panic_root_negative()
        }

        let (root, exact) = mag.nth_root_with_exact(n);
        (IBig(root.with_sign(sign)), exact)
    }
}

impl SquareRoot for IBig {
    type Output = UBig;
    #[inline]
    fn sqrt(&self) -> UBig {
        let (sign, mag) = self.as_sign_repr();
        if sign == Sign::Negative {
            panic_root_negative()
        }
        UBig(mag.sqrt())
    }
}

impl CubicRoot for IBig {
    type Output = IBig;
    #[inline]
    fn cbrt(&self) -> IBig {
        // an odd root of a negative number is real
        NthRoot::nth_root(self, 3)
    }
}

mod repr {
    use super::*;
    use crate::{
        add,
        arch::word::Word,
        buffer::Buffer,
        memory::MemoryAllocation,
        mul,
        primitive::{extend_word, shrink_dword, WORD_BITS, WORD_BITS_USIZE},
        repr::{
            Repr,
            TypedReprRef::{self, *},
        },
        root, shift, shift_ops,
    };
    use dashu_base::{SquareRoot, SquareRootRem};

    impl<'a> TypedReprRef<'a> {
        #[inline]
        pub fn sqrt(self) -> Repr {
            match self {
                RefSmall(dw) => {
                    if let Some(w) = shrink_dword(dw) {
                        Repr::from_word(w.sqrt() as Word)
                    } else {
                        Repr::from_word(dw.sqrt())
                    }
                }
                RefLarge(words) => sqrt_rem_large(words, true).0,
            }
        }

        #[inline]
        pub fn sqrt_rem(self) -> (Repr, Repr) {
            match self {
                RefSmall(dw) => {
                    if let Some(w) = shrink_dword(dw) {
                        let (s, r) = w.sqrt_rem();
                        (Repr::from_word(s as Word), Repr::from_word(r))
                    } else {
                        let (s, r) = dw.sqrt_rem();
                        (Repr::from_word(s), Repr::from_dword(r))
                    }
                }
                RefLarge(words) => sqrt_rem_large(words, false),
            }
        }
    }

    fn sqrt_rem_large(words: &[Word], root_only: bool) -> (Repr, Repr) {
        // first shift the words so that there are even words and
        // the top word is normalized. Note: shift <= 2 * WORD_BITS - 2
        let shift = WORD_BITS_USIZE * (words.len() & 1)
            + (words.last().unwrap().leading_zeros() & !1) as usize;
        let n = (words.len() + 1) / 2;
        let mut buffer = shift_ops::repr::shl_large_ref(words, shift).into_buffer();
        let mut out = Buffer::allocate(n);
        out.push_zeros(n);

        let mut allocation = MemoryAllocation::new(root::memory_requirement_sqrt_rem(n));
        let r_top = root::sqrt_rem(&mut out, &mut buffer, &mut allocation.memory());

        // afterwards, s = out[..], r = buffer[..n] + r_top << n*WORD_BITS
        // then recover the result if shift != 0
        if shift != 0 {
            // to get the final result, let s0 = s mod 2^(shift/2), then
            // 2^shift*n = (s-s0)^2 + 2s*s0 - s0^2 + r, so final r = (r + 2s*s0 - s0^2) / 2^shift
            if !root_only {
                let s0 = out[0] & ((1 << (shift / 2)) - 1);
                let c1 = mul::add_mul_word_in_place(&mut buffer[..n], 2 * s0, &out);
                let c2 =
                    add::sub_dword_in_place(&mut buffer[..n], extend_word(s0) * extend_word(s0));
                buffer[n] = r_top as Word + c1 - c2 as Word;
            }

            // s >>= shift/2, r >>= shift
            let _ = shift::shr_in_place(&mut out, shift as u32 / 2);
            if !root_only {
                // Use `>=` (not `>`) so the boundary case `shift == WORD_BITS_USIZE`
                // also drops a whole word. Otherwise the `shr_in_place(shift %
                // WORD_BITS) == shr_in_place(0)` below is a no-op and the
                // division by 2^shift is silently skipped. Hit on 16-bit
                // Word for inputs like `2^400 - 1` (`words.len() = 25` odd,
                // top word fully populated, so `shift = WORD_BITS + 0`).
                if shift >= WORD_BITS_USIZE {
                    shift::shr_in_place_one_word(&mut buffer);
                    buffer.truncate(n);
                } else {
                    buffer.truncate(n + 1);
                }
                let _ = shift::shr_in_place(&mut buffer, shift as u32 % WORD_BITS);
            }
        } else if !root_only {
            buffer[n] = r_top as Word;
            buffer.truncate(n + 1);
        }

        (Repr::from_buffer(out), Repr::from_buffer(buffer))
    }

    impl<'a> TypedReprRef<'a> {
        #[inline]
        pub fn cbrt(self) -> Repr {
            match self {
                RefSmall(dw) => match shrink_dword(dw) {
                    Some(w) => Repr::from_word(w.cbrt() as Word),
                    None => Repr::from_word(dw.cbrt()),
                },
                RefLarge(words) => root::cbrt_rem_large(words, true).0,
            }
        }

        #[inline]
        pub fn cbrt_rem(self) -> (Repr, Repr) {
            match self {
                RefSmall(dw) => {
                    if let Some(w) = shrink_dword(dw) {
                        let (root, rem) = w.cbrt_rem();
                        (Repr::from_word(root as Word), Repr::from_word(rem))
                    } else {
                        let (root, rem) = dw.cbrt_rem();
                        (Repr::from_word(root), Repr::from_dword(rem))
                    }
                }
                RefLarge(words) => root::cbrt_rem_large(words, false),
            }
        }

        pub fn nth_root_with_exact(self, n: usize) -> (Repr, bool) {
            match n {
                0 => panic_root_zeroth(),
                1 => return (Repr::from_ref(self), true),
                2 => {
                    let (root, rem) = self.sqrt_rem();
                    return (root, rem.is_zero());
                }
                3 => {
                    let (root, rem) = self.cbrt_rem();
                    return (root, rem.is_zero());
                }
                _ => {}
            }

            let bits = self.bit_len();
            if bits == 0 {
                return (Repr::zero(), true);
            }
            if bits <= n {
                // With `bits <= n`, a positive integer is an exact nth power
                // only when it is 1.
                return (Repr::one(), bits == 1);
            }

            if let RefSmall(_) = self {
                let result =
                    root::nth_root_newton_with_rem(self, n, root::NthRootRemMode::ExactOnly);
                return (result.root, result.exact);
            }

            // Use the same automatic decomposition as `nth_root`, accumulating the
            // exactness flag of every stage so composite orders avoid a final power.
            let (repr, remaining, exact) =
                root::reduce_by_small_factors_exact(self, n, root::DecompMode::Auto);
            match remaining {
                1 => (repr, exact),
                2 => {
                    let (root, rem) = repr.as_typed().sqrt_rem();
                    (root, exact && rem.is_zero())
                }
                _ => {
                    let result = root::nth_root_newton_with_rem(
                        repr.as_typed(),
                        remaining,
                        root::NthRootRemMode::ExactOnly,
                    );
                    (result.root, exact && result.exact)
                }
            }
        }

        pub fn nth_root_rem(self, n: usize) -> (Repr, Repr) {
            match n {
                0 => panic_root_zeroth(),
                1 => return (Repr::from_ref(self), Repr::zero()),
                2 => return self.sqrt_rem(),
                3 => return self.cbrt_rem(),
                _ => {}
            }

            let bits = self.bit_len();
            if bits == 0 {
                return (Repr::zero(), Repr::zero());
            }
            if bits <= n {
                return (Repr::one(), self.sub_one());
            }

            // Inline numbers take the allocation-free double-word kernel for every
            // order; it returns the remainder directly.
            if let RefSmall(_) = self {
                let result = root::nth_root_newton_with_rem(self, n, root::NthRootRemMode::FullRem);
                return (result.root, result.rem.unwrap());
            }

            // Use the same automatic decomposition as `nth_root`. When no factor is
            // peeled off, call the kernel directly: its final stage already forms
            // `root^n`, so the remainder is free there. Chained plans pay one power
            // for the remainder.
            let (repr, remaining) = root::reduce_by_small_factors(self, n, root::DecompMode::Auto);
            if remaining == n {
                let result = root::nth_root_newton_with_rem(self, n, root::NthRootRemMode::FullRem);
                return (result.root, result.rem.unwrap());
            }

            let root = root::finish_reduced_root(repr, remaining);
            let power = root.as_typed().pow(n);
            let rem = self - power.into_typed();
            (root, rem)
        }

        pub fn nth_root(self, n: usize) -> Repr {
            root::nth_root_with_policy(self, n, root::DecompMode::Auto)
        }
    }
}
