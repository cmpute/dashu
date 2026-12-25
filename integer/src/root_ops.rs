use dashu_base::{CubicRoot, CubicRootRem, Sign, SquareRoot, SquareRootRem};

use crate::{
    error::{panic_root_negative, panic_root_zeroth},
    ibig::IBig,
    ubig::UBig,
};

impl UBig {
    /// Calculate the nth-root of the integer rounding towards zero.
    ///
    /// The result `r` is tight: `r`<sup>`n`</sup> ≤ `self` < `(r + 1)`<sup>`n`</sup>.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::UBig;
    /// assert_eq!(UBig::from(4u8).nth_root(2), UBig::from(2u8));
    /// assert_eq!(UBig::from(4u8).nth_root(3), UBig::from(1u8));
    /// assert_eq!(UBig::from(1024u16).nth_root(5), UBig::from(4u8));
    /// ```
    ///
    /// # Panics
    ///
    /// If `n` is zero
    #[inline]
    pub fn nth_root(&self, n: usize) -> UBig {
        UBig(self.repr().nth_root(n))
    }

    /// Calculate the nth-root and the remaining part of the integer.
    ///
    /// Returns `(r, rem)` such that `r`<sup>`n`</sup> + `rem` = `self` and
    /// `0 ≤ rem < (r + 1)`<sup>`n`</sup> − `r`<sup>`n`</sup>.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::UBig;
    /// assert_eq!(
    ///     UBig::from(1024u16).nth_root_rem(5),
    ///     (UBig::from(4u8), UBig::from(0u8))
    /// );
    /// assert_eq!(
    ///     UBig::from(1000u16).nth_root_rem(3),
    ///     (UBig::from(10u8), UBig::from(0u8))
    /// );
    /// assert_eq!(
    ///     UBig::from(1001u16).nth_root_rem(3),
    ///     (UBig::from(10u8), UBig::from(1u8))
    /// );
    /// ```
    ///
    /// # Panics
    ///
    /// If `n` is zero
    #[inline]
    pub fn nth_root_rem(&self, n: usize) -> (UBig, UBig) {
        let (root, rem) = self.repr().nth_root_rem(n);
        (UBig(root), UBig(rem))
    }

    /// Calculate the nth-root together with whether it is exact.
    ///
    /// Returns `(r, exact)` where `r` is the floor nth root, and `exact` is
    /// `true` exactly when `r`<sup>`n`</sup> = `self`. Unlike
    /// [`nth_root_rem`](Self::nth_root_rem), this does not materialize the
    /// remainder for composite orders, so it avoids an extra power when the
    /// caller only needs the exactness flag.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::UBig;
    /// assert_eq!(
    ///     UBig::from(1024u16).nth_root_with_exact(5),
    ///     (UBig::from(4u8), true)
    /// );
    /// assert_eq!(
    ///     UBig::from(1001u16).nth_root_with_exact(3),
    ///     (UBig::from(10u8), false)
    /// );
    /// ```
    ///
    /// # Panics
    ///
    /// If `n` is zero
    #[inline]
    pub fn nth_root_with_exact(&self, n: usize) -> (UBig, bool) {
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
        self.nth_root(3)
    }
}

impl CubicRootRem for UBig {
    type Output = UBig;
    #[inline]
    fn cbrt_rem(&self) -> (Self::Output, Self) {
        let c = self.nth_root(3);
        let r = self - c.cubic();
        (c, r)
    }
}

impl IBig {
    /// Calculate the nth-root of the integer rounding towards zero
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::IBig;
    /// assert_eq!(IBig::from(4).nth_root(2), IBig::from(2));
    /// assert_eq!(IBig::from(-4).nth_root(3), IBig::from(-1));
    /// assert_eq!(IBig::from(-1024).nth_root(5), IBig::from(-4));
    /// ```
    ///
    /// # Panics
    ///
    /// If `n` is zero, or if `n` is even when the integer is negative.
    #[inline]
    pub fn nth_root(&self, n: usize) -> IBig {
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
        self.nth_root(3)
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
        pub fn nth_root_with_exact(self, n: usize) -> (Repr, bool) {
            match n {
                0 => panic_root_zeroth(),
                1 => return (Repr::from_ref(self), true),
                2 => {
                    let (root, rem) = self.sqrt_rem();
                    return (root, rem.is_zero());
                }
                _ => {}
            }

            let bits = self.bit_len();
            if bits == 0 {
                return (Repr::zero(), true);
            }
            if bits <= n {
                // `bits` is the bit length: with `bits <= n`, a positive integer
                // is only an exact nth power when it is 1.
                return (Repr::one(), bits == 1);
            }

            if let RefSmall(_) = self {
                let result =
                    root::nth_root_newton_with_rem(self, n, root::NthRootRemMode::ExactOnly);
                return (result.root, result.exact);
            }

            let has_small_factor = n.trailing_zeros() > 0 || n % 3 == 0 || n % 5 == 0 || n % 7 == 0;
            if !has_small_factor {
                let result =
                    root::nth_root_newton_with_rem(self, n, root::NthRootRemMode::ExactOnly);
                return (result.root, result.exact);
            }

            let (repr, remaining, exact) = reduce_by_small_factors_exact(self, n);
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

            // Only roots without a small prime factor use the kernel directly
            // (its final stage already forms `root^n`, so the remainder is free).
            // Reduced composite orders keep the faster factor chain and pay one
            // multiplication for the remainder.
            let has_small_factor = n.trailing_zeros() > 0 || n % 3 == 0 || n % 5 == 0 || n % 7 == 0;
            if !has_small_factor {
                let result = root::nth_root_newton_with_rem(self, n, root::NthRootRemMode::FullRem);
                return (result.root, result.rem.unwrap());
            }

            let root = self.nth_root(n);
            let power = root.as_typed().pow(n);
            let rem = self - power.into_typed();
            (root, rem)
        }

        pub fn nth_root(self, n: usize) -> Repr {
            match n {
                0 => panic_root_zeroth(),
                1 => return Repr::from_ref(self),
                2 => return self.sqrt(),
                _ => {}
            }

            let bits = self.bit_len();
            if bits == 0 {
                return Repr::zero(); // the nth root of 0 is 0, not 1
            }
            if bits <= n {
                return Repr::one();
            }

            // Peel off powers of small primes (2, 3, 5, 7) to shrink the
            // exponent.  Computing x^{n-1} in Newton is prohibitively
            // expensive for large n, but reducing the exponent step-wise
            // keeps the intermediate values small.
            let (repr, remaining) = reduce_by_small_factors(self, n);
            if remaining == 1 {
                return repr;
            }
            let typed = repr.as_typed();
            if remaining == 2 {
                return typed.sqrt();
            }
            root::nth_root_newton(typed, remaining)
        }
    }

    /// Strip powers of 2, 3, 5, and 7 from `n`, applying the corresponding
    /// root operation at each step.  Returns `(intermediate_root, remaining_n)`.
    fn reduce_by_small_factors(num: TypedReprRef<'_>, mut n: usize) -> (Repr, usize) {
        // Factor 2 (specialized sqrt)
        let twos = n.trailing_zeros() as usize;
        n >>= twos;
        let mut repr = if twos == 0 {
            Repr::from_ref(num)
        } else {
            let mut r = num.sqrt();
            for _ in 1..twos {
                r = r.as_typed().sqrt();
            }
            r
        };

        // Factor 3
        while n % 3 == 0 {
            repr = root::nth_root_newton(repr.as_typed(), 3);
            n /= 3;
        }
        // Factor 5
        while n % 5 == 0 {
            repr = root::nth_root_newton(repr.as_typed(), 5);
            n /= 5;
        }
        // Factor 7
        while n % 7 == 0 {
            repr = root::nth_root_newton(repr.as_typed(), 7);
            n /= 7;
        }

        (repr, n)
    }

    /// Like [`reduce_by_small_factors`], while tracking whether every step was
    /// an exact root (`exact`). Exactness of the chain is equivalent to
    /// exactness of the full order: once any stage truncates, the final root's
    /// power is strictly below the original value.
    fn reduce_by_small_factors_exact(num: TypedReprRef<'_>, mut n: usize) -> (Repr, usize, bool) {
        let mut exact = true;
        let twos = n.trailing_zeros() as usize;
        n >>= twos;
        let mut repr = if twos == 0 {
            Repr::from_ref(num)
        } else {
            let (mut r, rem) = num.sqrt_rem();
            exact &= rem.is_zero();
            for _ in 1..twos {
                let (next, rem) = r.as_typed().sqrt_rem();
                exact &= rem.is_zero();
                r = next;
            }
            r
        };

        for factor in [3usize, 5, 7] {
            while n % factor == 0 {
                let result = root::nth_root_newton_with_rem(
                    repr.as_typed(),
                    factor,
                    root::NthRootRemMode::ExactOnly,
                );
                exact &= result.exact;
                repr = result.root;
                n /= factor;
            }
        }

        (repr, n, exact)
    }
}
