use dashu_base::{
    CubicRoot, CubicRootExact, CubicRootRem, NthRoot, NthRootExact, NthRootRem, Sign, SquareRoot,
    SquareRootExact, SquareRootRem,
};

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

impl SquareRootExact for UBig {
    type Output = UBig;

    #[inline]
    fn sqrt_exact(&self) -> (Self::Output, bool) {
        let (root, exact) = self.repr().sqrt_exact();
        (UBig(root), exact)
    }

    #[inline]
    fn is_square(&self) -> bool {
        self.sqrt_exact().1
    }
}

impl CubicRootExact for UBig {
    type Output = UBig;

    #[inline]
    fn cbrt_exact(&self) -> (Self::Output, bool) {
        let (root, exact) = self.repr().nth_root_exact(3);
        (UBig(root), exact)
    }

    #[inline]
    fn is_cube(&self) -> bool {
        self.cbrt_exact().1
    }
}

impl NthRootExact for UBig {
    type Output = UBig;

    #[inline]
    fn nth_root_exact(&self, n: usize) -> (Self::Output, bool) {
        let (root, exact) = self.repr().nth_root_exact(n);
        (UBig(root), exact)
    }

    #[inline]
    fn is_nth_power(&self, n: usize) -> bool {
        self.repr().nth_root_exact(n).1
    }
}

impl UBig {
    /// Calculate the nth-root of the integer rounding towards zero.
    ///
    /// The result `r` is tight: `r`<sup>`n`</sup> ≤ `self` < `(r + 1)`<sup>`n`</sup>.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::NthRoot;
    /// # use dashu_int::UBig;
    /// assert_eq!(NthRoot::nth_root(&UBig::from(4u8), 2), UBig::from(2u8));
    /// assert_eq!(NthRoot::nth_root(&UBig::from(4u8), 3), UBig::from(1u8));
    /// assert_eq!(NthRoot::nth_root(&UBig::from(1024u16), 5), UBig::from(4u8));
    /// ```
    ///
    /// # Panics
    ///
    /// If `n` is zero
    #[deprecated(note = "use the `NthRoot` trait from `dashu_base` instead")]
    #[inline]
    pub fn nth_root(&self, n: usize) -> UBig {
        <Self as NthRoot>::nth_root(self, n)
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
        NthRoot::nth_root(self, 3)
    }
}

impl CubicRootRem for UBig {
    type Output = UBig;
    #[inline]
    fn cbrt_rem(&self) -> (Self::Output, Self) {
        let c = NthRoot::nth_root(self, 3);
        let r = self - c.cubic();
        (c, r)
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
    /// Calculate the nth-root of the integer rounding towards zero
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::NthRoot;
    /// # use dashu_int::IBig;
    /// assert_eq!(NthRoot::nth_root(&IBig::from(4), 2), IBig::from(2));
    /// assert_eq!(NthRoot::nth_root(&IBig::from(-4), 3), IBig::from(-1));
    /// assert_eq!(NthRoot::nth_root(&IBig::from(-1024), 5), IBig::from(-4));
    /// ```
    ///
    /// # Panics
    ///
    /// If `n` is zero, or if `n` is even when the integer is negative.
    #[deprecated(note = "use the `NthRoot` trait from `dashu_base` instead")]
    #[inline]
    pub fn nth_root(&self, n: usize) -> IBig {
        <Self as NthRoot>::nth_root(self, n)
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

impl SquareRootExact for IBig {
    type Output = UBig;

    #[inline]
    fn sqrt_exact(&self) -> (Self::Output, bool) {
        let (sign, mag) = self.as_sign_repr();
        if sign == Sign::Negative {
            panic_root_negative()
        }
        let (root, exact) = mag.sqrt_exact();
        (UBig(root), exact)
    }

    #[inline]
    fn is_square(&self) -> bool {
        let (sign, mag) = self.as_sign_repr();
        sign != Sign::Negative && mag.sqrt_exact().1
    }
}

impl CubicRootExact for IBig {
    type Output = IBig;

    #[inline]
    fn cbrt_exact(&self) -> (Self::Output, bool) {
        let (sign, mag) = self.as_sign_repr();
        let (root, exact) = mag.nth_root_exact(3);
        (IBig(root.with_sign(sign)), exact)
    }

    #[inline]
    fn is_cube(&self) -> bool {
        self.cbrt_exact().1
    }
}

impl NthRootExact for IBig {
    type Output = IBig;

    #[inline]
    fn nth_root_exact(&self, n: usize) -> (Self::Output, bool) {
        if n == 0 {
            panic_root_zeroth()
        }
        let (sign, mag) = self.as_sign_repr();
        if sign == Sign::Negative && n % 2 == 0 {
            panic_root_negative()
        }
        let (root, exact) = mag.nth_root_exact(n);
        (IBig(root.with_sign(sign)), exact)
    }

    #[inline]
    fn is_nth_power(&self, n: usize) -> bool {
        if n == 0 {
            panic_root_zeroth()
        }
        let (sign, mag) = self.as_sign_repr();
        if sign == Sign::Negative && n % 2 == 0 {
            return false;
        }
        mag.nth_root_exact(n).1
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
        pub fn sqrt_exact(self) -> (Repr, bool) {
            let (root, rem) = self.sqrt_rem();
            (root, rem.is_zero())
        }

        pub fn nth_root_exact(self, n: usize) -> (Repr, bool) {
            match n {
                0 => panic_root_zeroth(),
                1 => return (Repr::from_ref(self), true),
                2 => return self.sqrt_exact(),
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

            let has_small_factor = n.trailing_zeros() > 0 || n % 3 == 0 || n % 5 == 0 || n % 7 == 0;
            let is_small_prime = matches!(n, 3 | 5 | 7);
            if !has_small_factor || is_small_prime {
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

            // The kernel's final stage already forms `root^n`, so its remainder is
            // free. Prime orders (including the small primes whose factor-reduced
            // chain would only save nothing) use it directly; reduced composite
            // orders keep the faster factor chain and pay one power for the
            // remainder.
            let has_small_factor = n.trailing_zeros() > 0 || n % 3 == 0 || n % 5 == 0 || n % 7 == 0;
            let is_small_prime = matches!(n, 3 | 5 | 7);
            if !has_small_factor || is_small_prime {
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
