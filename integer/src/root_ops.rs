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
        div,
        error::panic_overflow,
        math::{bit_len, ceil_div_usize},
        memory::{self, MemoryAllocation},
        mul,
        primitive::{
            extend_word, locate_top_word_plus_one, shrink_dword, split_dword, WORD_BITS,
            WORD_BITS_USIZE,
        },
        repr::{
            Repr,
            TypedReprRef::{self, *},
        },
        root, shift, shift_ops, sqr,
    };
    use core::{
        mem,
        ops::{Mul, Shr},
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
            newton_nth_root(typed, remaining)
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
            repr = newton_nth_root(repr.as_typed(), 3);
            n /= 3;
        }
        // Factor 5
        while n % 5 == 0 {
            repr = newton_nth_root(repr.as_typed(), 5);
            n /= 5;
        }
        // Factor 7
        while n % 7 == 0 {
            repr = newton_nth_root(repr.as_typed(), 7);
            n /= 7;
        }

        (repr, n)
    }

    /// The integer nth root (`n > 2`) of a positive number with more than `n` bits, by Newton's
    /// method with precision doubling.
    ///
    /// The root of the leading part of the number (dropping a multiple of `n` low bits)
    /// is computed recursively and, scaled back, gives a starting point just above the root.
    /// From an overestimate the Newton iteration decreases monotonically until it reaches
    /// the floor of the root, and it converges quadratically once the relative error of the
    /// estimate is below about `1/n`. The recursion therefore always keeps more than
    /// `log2(n)` bits of the root, and a root this short is found bit by bit instead (a far
    /// estimate would only improve by a factor `1 - 1/n` per iteration).
    fn newton_nth_root(num: TypedReprRef<'_>, n: usize) -> Repr {
        debug_assert!(n > 2);

        // 2^(root_bits - 1) <= root < 2^root_bits
        let root_bits = (num.bit_len() - 1) / n + 1;
        // an estimate with this many correct bits has a relative error of at most 1 / (2n)
        let min_bits = (usize::BITS - n.leading_zeros()) as usize + 2;

        if root_bits <= min_bits {
            // bit by bit, from the top
            let mut root = Repr::zero().into_typed().set_bit(root_bits - 1);
            for bit in (0..root_bits - 1).rev() {
                let candidate = root.clone().into_typed().set_bit(bit);
                if candidate.as_typed().pow(n).as_typed() <= num {
                    root = candidate;
                }
            }
            return root;
        }

        // floor(root / 2^low_bits) is the root of floor(num / 2^(low_bits * n))
        let low_bits = root_bits - min_bits.max(root_bits - root_bits / 2);
        let high = newton_nth_root(num.shr(low_bits * n).into_typed().as_ref(), n);

        // floor(num / base^exp), the quotient taken by one Newton step. The power is built by
        // squaring between two buffers and the division reuses the same scratch, so the whole
        // step needs a single allocation.
        fn div_by_pow(num: TypedReprRef<'_>, base: TypedReprRef<'_>, exp: usize) -> Repr {
            debug_assert!(exp >= 2 && base.bit_len() > 0 && num.bit_len() > 0);

            let base_bits = base.bit_len();
            // a small base is spilled to the stack
            let spilled: [Word; 2];
            let base = match base {
                RefLarge(words) => words,
                RefSmall(dword) => {
                    let (lo, hi) = split_dword(dword);
                    spilled = [lo, hi];
                    &spilled[..1 + (hi != 0) as usize]
                }
            };

            // base^exp has at most exp * base_bits bits. A product always occupies the sum of
            // its factors' lengths, so the buffers get one more word per factor.
            let pow_bits = exp
                .checked_mul(base_bits)
                .unwrap_or_else(|| panic_overflow());
            let pow_len = ceil_div_usize(pow_bits, WORD_BITS_USIZE);
            let buf_len = pow_len + base.len() + 1;
            // the dividend is padded up to the divisor, so that the quotient is 0 when base^exp
            // exceeds the dividend
            let lhs_len = num.len().max(pow_len) + 1;
            let mut allocation = MemoryAllocation::new(memory::add_layout(
                memory::array_layout::<Word>(2 * buf_len + lhs_len),
                mul::max_layout3(
                    // the largest squaring
                    sqr::memory_requirement_exact(pow_len / 2 + 1),
                    // the products by the base
                    mul::memory_chain_budget_envelope(buf_len, base.len()),
                    // the division, whatever the length of base^exp turns out to be
                    mul::memory_chain_budget_envelope(pow_len, pow_len / 2),
                ),
            ));
            let mut memory = allocation.memory();
            let (mut a, mut memory) = memory.allocate_slice_fill::<Word>(buf_len, 0);
            let (mut b, mut memory) = memory.allocate_slice_fill::<Word>(buf_len, 0);

            // a = base^exp, squared left to right into the other buffer; both stay normalized
            a[..base.len()].copy_from_slice(base);
            let mut len = base.len();
            for bit in (0..bit_len(exp) - 1).rev() {
                // b = a^2
                b[..2 * len].fill(0);
                if len == 1 {
                    let (lo, hi) = split_dword(extend_word(a[0]) * extend_word(a[0]));
                    b[..2].copy_from_slice(&[lo, hi]);
                } else {
                    sqr::sqr(&mut b[..2 * len], &a[..len], &mut memory);
                }
                len = locate_top_word_plus_one(&b[..2 * len]);
                if exp & (1 << bit) != 0 {
                    // a = b * base
                    a[..len + base.len()].fill(0);
                    mul::multiply(&mut a[..len + base.len()], &b[..len], base, &mut memory);
                    len = locate_top_word_plus_one(&a[..len + base.len()]);
                } else {
                    mem::swap(&mut a, &mut b);
                }
            }

            // the words of the dividend are copied (or spilled) into the padded slice
            let (lhs, mut memory) = match num {
                RefLarge(words) => memory.allocate_slice_copy_fill::<Word>(lhs_len, words, 0),
                RefSmall(dword) => {
                    let (lhs, memory) = memory.allocate_slice_fill::<Word>(lhs_len, 0);
                    let (lo, hi) = split_dword(dword);
                    lhs[0] = lo;
                    lhs[1] = hi;
                    (lhs, memory)
                }
            };
            if len == 1 {
                // the divisor fits in a word
                let _rem = div::div_by_word_in_place(&mut lhs[..num.len()], a[0]);
                Repr::from_buffer(Buffer::from(&lhs[..num.len()]))
            } else {
                // the quotient ends up in the words above the remainder, with its carry one
                // word further up
                let (shift, fast_div_top) = div::normalize(&mut a[..len]);
                let carry = div::div_rem_unshifted_in_place(
                    &mut lhs[..lhs_len - 1],
                    &a[..len],
                    shift,
                    fast_div_top,
                    &mut memory,
                );
                lhs[lhs_len - 1] = carry;
                Repr::from_buffer(Buffer::from(&lhs[len..]))
            }
        }

        let (divisor, n_minus_1) = (Repr::from_unsigned(n), Repr::from_unsigned(n - 1));
        let mut guess = high.into_typed().add_one().into_typed() << low_bits; // above the root
        loop {
            let x = guess.as_typed();
            let quotient = div_by_pow(num, x, n - 1).into_typed();
            // next = (guess * (n - 1) + num / guess^(n - 1)) / n
            let sum = x.mul(n_minus_1.as_typed());
            let next = (sum.as_typed() + quotient.as_ref()).into_typed() / divisor.as_typed();
            if next.as_typed() >= x {
                return guess;
            }
            guess = next;
        }
    }
}
