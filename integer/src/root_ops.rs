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
        arch::word::{DoubleWord, Word},
        buffer::Buffer,
        cmp, div,
        error::panic_overflow,
        math::{bit_len, ceil_div_usize, shr_word},
        memory::{self, Memory, MemoryAllocation},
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
    use core::mem;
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
    ///
    /// A number that fits in a double word is handled on machine words, without allocating.
    fn newton_nth_root(num: TypedReprRef<'_>, n: usize) -> Repr {
        let bits = num.bit_len();
        debug_assert!(n > 2 && bits > n);

        match num {
            RefSmall(dword) => Repr::from_dword(nth_root_dword(dword, bits, n)),
            RefLarge(words) => nth_root_large(words, bits, n),
        }
    }

    /// The integer nth root (`n > 2`) of a positive number of `bits > n` bits that fits in a
    /// double word, found by [newton_nth_root] on machine words only, so that nothing is
    /// allocated.
    fn nth_root_dword(num: DoubleWord, bits: usize, n: usize) -> DoubleWord {
        // base^exp, or None when it does not fit in a double word
        fn pow_checked(mut base: DoubleWord, mut exp: usize) -> Option<DoubleWord> {
            let mut power: DoubleWord = 1;
            loop {
                if exp & 1 != 0 {
                    power = power.checked_mul(base)?;
                }
                exp >>= 1;
                if exp == 0 {
                    return Some(power);
                }
                base = base.checked_mul(base)?;
            }
        }

        // 2^(root_bits - 1) <= root < 2^root_bits
        let root_bits = (bits - 1) / n + 1;
        // an estimate with this many correct bits has a relative error of at most 1 / (2n)
        let min_bits = bit_len(n) as usize + 2;

        if root_bits <= min_bits {
            // bit by bit, from the top
            let mut root: DoubleWord = 1 << (root_bits - 1);
            for bit in (0..root_bits - 1).rev() {
                // the candidate is (its odd part) * 2^bit: only the odd part is powered, and
                // the power is compared against the number with its low bit * n bits removed.
                // A power that does not fit in a double word is larger than the number.
                let candidate = root | 1 << bit;
                let odd = candidate >> bit;
                if pow_checked(odd, n).map_or(false, |power| power <= num >> (bit * n)) {
                    root = candidate;
                }
            }
            return root;
        }

        // floor(root / 2^low_bits) is the root of floor(num / 2^(low_bits * n))
        let low_bits = root_bits - min_bits.max(root_bits - root_bits / 2);
        let high = nth_root_dword(num >> (low_bits * n), bits - low_bits * n, n);
        let mut guess = (high + 1) << low_bits; // above the root
        loop {
            // next = (guess * (n - 1) + num / guess^(n - 1)) / n, the quotient being 0 once
            // the power does not fit in a double word
            let quotient = pow_checked(guess, n - 1).map_or(0, |power| num / power);
            let next = (guess * (n as DoubleWord - 1) + quotient) / n as DoubleWord;
            if next >= guess {
                return guess;
            }
            guess = next;
        }
    }

    /// The integer nth root (`n > 2`) of a positive number of `bits > n` bits that does not
    /// fit in a double word, found by [newton_nth_root].
    fn nth_root_large(num: &[Word], bits: usize, n: usize) -> Repr {
        // The order is a usize, so the root of the bit-by-bit search below fits in a double
        // word, and the Newton step can take the order as machine words.
        debug_assert!(bit_len(n) as usize + 2 <= 2 * WORD_BITS_USIZE);

        // 2^(root_bits - 1) <= root < 2^root_bits
        let root_bits = (bits - 1) / n + 1;
        // an estimate with this many correct bits has a relative error of at most 1 / (2n)
        let min_bits = bit_len(n) as usize + 2;

        if root_bits <= min_bits {
            // bit by bit, from the top. The root has at most log2(n) + 3 bits, so it fits in
            // a double word together with every candidate; only the power of a candidate's
            // odd part can be larger
            let mut root: DoubleWord = 1 << (root_bits - 1);
            for bit in (0..root_bits - 1).rev() {
                // the candidate is (its odd part) * 2^bit: only the odd part is powered, and
                // the power is compared against the number with its low bit * n bits removed
                let candidate = root | 1 << bit;
                let power = RefSmall(candidate >> bit).pow(n);
                if le_shifted(power.as_slice(), num, bit * n) {
                    root = candidate;
                }
            }
            return Repr::from_dword(root);

            // whether power <= num >> shift, the shifted number being read in place instead
            // of being built
            fn le_shifted(power: &[Word], num: &[Word], shift: usize) -> bool {
                debug_assert!(!power.is_empty());
                let (word_shift, bit_shift) = (shift / WORD_BITS_USIZE, shift % WORD_BITS_USIZE);
                let num = &num[word_shift.min(num.len())..];
                // the top word can shift out entirely
                let len =
                    num.len() - matches!(num.last(), Some(&top) if top >> bit_shift == 0) as usize;
                if power.len() != len {
                    return power.len() < len;
                }
                // the words are read from the top, each taking the bits of the word above it;
                // a top word that shifted out entirely only hands on its bits
                let mut carry = 0;
                for i in (0..num.len()).rev() {
                    let (word, next) = shr_word(num[i], bit_shift as u32);
                    let word = word | carry;
                    carry = next;
                    if i < len && power[i] != word {
                        return power[i] < word;
                    }
                }
                true
            }
        }

        // floor(root / 2^low_bits) is the root of floor(num / 2^(low_bits * n))
        let low_bits = root_bits - min_bits.max(root_bits - root_bits / 2);
        let high = newton_nth_root(shift_ops::repr::shr_large_ref(num, low_bits * n).as_typed(), n);

        // Every estimate stays below 2^(root_bits + 1), so it fits in `cap` words and its
        // (n - 1)th power in `pow_cap` words. One reservation serves the whole iteration: it
        // holds the two buffers of the power, the odd part of the estimate, the dividend and
        // the sum, followed by the scratch of all of them. Every step takes its memory anew.
        let cap = ceil_div_usize(root_bits + 1, WORD_BITS_USIZE);
        let pow_cap = ceil_div_usize(
            (n - 1)
                .checked_mul(root_bits + 1)
                .unwrap_or_else(|| panic_overflow()),
            WORD_BITS_USIZE,
        );
        // a product always occupies the sum of its factors' lengths, so the buffers of the
        // power get one more word per factor
        let buf_cap = pow_cap + cap + 1;
        // the dividend covers the number or the upper bound of the power, plus one word for
        // the carry of the quotient
        let lhs_cap = ceil_div_usize(bits, WORD_BITS_USIZE).max(pow_cap) + 1;
        // the sum is below n * 2^(root_bits + 1)
        let sum_cap = cap + ceil_div_usize(bit_len(n) as usize, WORD_BITS_USIZE);
        let mut allocation = MemoryAllocation::new(memory::add_layout(
            memory::array_layout::<Word>(2 * buf_cap + cap + lhs_cap + sum_cap),
            mul::max_layout3(
                // the largest squaring
                sqr::memory_requirement_exact(pow_cap / 2 + 1),
                // the products by the odd part of the estimate
                mul::memory_chain_budget_envelope(buf_cap, cap),
                // the division, whatever the length of the power turns out to be
                mul::memory_chain_budget_envelope(pow_cap, pow_cap / 2),
            ),
        ));

        // floor(num / base^exp), the quotient taken by one Newton step. The power is built by
        // squaring between the first two buffers, with the odd part of the base in the third,
        // and the division reuses the same scratch. The last buffer is the dividend and holds
        // the quotient afterwards; it is returned normalized.
        fn div_by_pow<'q>(
            num: &[Word],
            bits: usize,
            base: &Repr,
            exp: usize,
            buffers: (&mut [Word], &mut [Word], &mut [Word], &'q mut [Word]),
            memory: &mut Memory,
        ) -> &'q mut [Word] {
            debug_assert!(exp >= 2 && !base.is_zero() && bits > 0);
            let (mut a, mut b, odd, lhs) = buffers;

            // The factor of two of the base is not powered. With base = odd * 2^trailing,
            // num / base^exp = (num >> trailing * exp) / odd^exp, so the number is truncated
            // instead, and the quotient is 0 when nothing is left of it.
            let base_bits = base.as_typed().bit_len();
            let trailing = base.as_typed().trailing_zeros().unwrap();
            let dropped = trailing * exp;
            let base_len = ceil_div_usize(base_bits - trailing, WORD_BITS_USIZE);
            // the words of the truncated number
            let num_len = ceil_div_usize(bits.saturating_sub(dropped), WORD_BITS_USIZE);

            // a = odd^exp, squared left to right into the other buffer; both stay normalized
            shift::shr_words_into(odd, base.as_slice(), trailing);
            a[..base_len].copy_from_slice(&odd[..base_len]);
            let mut len = base_len;
            for bit in (0..bit_len(exp) - 1).rev() {
                // b = a^2
                b[..2 * len].fill(0);
                if len == 1 {
                    let (lo, hi) = split_dword(extend_word(a[0]) * extend_word(a[0]));
                    b[..2].copy_from_slice(&[lo, hi]);
                } else {
                    sqr::sqr(&mut b[..2 * len], &a[..len], memory);
                }
                len = locate_top_word_plus_one(&b[..2 * len]);
                if exp & (1 << bit) != 0 {
                    // a = b * odd
                    a[..len + base_len].fill(0);
                    mul::multiply(&mut a[..len + base_len], &b[..len], &odd[..base_len], memory);
                    len = locate_top_word_plus_one(&a[..len + base_len]);
                } else {
                    mem::swap(&mut a, &mut b);
                }
            }

            // The truncated number is the dividend, padded with the zero words above it up to
            // the divisor, so that the quotient is 0 when odd^exp exceeds it. The division
            // only sees the words up to there: the buffer is sized for the upper bound of
            // odd^exp, and zero words above the divisor would pass for a longer quotient.
            shift::shr_words_into(lhs, num, dropped);
            let quotient = if num_len == 0 {
                // nothing is left of the number
                &mut lhs[..0]
            } else if len == 1 {
                // the divisor fits in a word
                let _rem = div::div_by_word_in_place(&mut lhs[..num_len], a[0]);
                &mut lhs[..num_len]
            } else {
                let top = num_len.max(len);
                // the quotient ends up in the words above the remainder, with its carry one
                // word further up
                let (shift, fast_div_top) = div::normalize(&mut a[..len]);
                let carry = div::div_rem_unshifted_in_place(
                    &mut lhs[..top],
                    &a[..len],
                    shift,
                    fast_div_top,
                    memory,
                );
                lhs[top] = carry;
                &mut lhs[len..=top]
            };
            // the carry word of the quotient can be zero
            let len = locate_top_word_plus_one(quotient);
            &mut quotient[..len]
        }

        let (n_minus_1, divisor) = ((n - 1) as DoubleWord, n as DoubleWord);
        let mut guess = high.into_typed().add_one().into_typed() << low_bits; // above the root
        loop {
            // the regions of the reservation in its order: the buffers of the power, the odd
            // part of the estimate, the dividend, the sum, then the scratch
            let mut memory = allocation.memory();
            let (mut a, mut memory) = memory.allocate_slice_fill::<Word>(buf_cap, 0);
            let (mut b, mut memory) = memory.allocate_slice_fill::<Word>(buf_cap, 0);
            let (odd, mut memory) = memory.allocate_slice_fill::<Word>(cap, 0);
            let (lhs, mut memory) = memory.allocate_slice_fill::<Word>(lhs_cap, 0);
            let (sum, mut memory) = memory.allocate_slice_fill::<Word>(sum_cap, 0);

            let quotient =
                div_by_pow(num, bits, &guess, n - 1, (&mut a, &mut b, odd, lhs), &mut memory);

            // next = (guess * (n - 1) + quotient) / n, the sum being built in one buffer
            let x = guess.as_slice();
            sum[..x.len()].copy_from_slice(x);
            let carry = match shrink_dword(n_minus_1) {
                Some(word) => extend_word(mul::mul_word_in_place(&mut sum[..x.len()], word)),
                None => mul::mul_dword_in_place(&mut sum[..x.len()], n_minus_1),
            };
            let (lo, hi) = split_dword(carry);
            sum[x.len()] = lo;
            if hi != 0 {
                sum[x.len() + 1] = hi;
            }
            let overflow = add::add_in_place(sum, quotient);
            debug_assert!(!overflow);
            if let Some(word) = shrink_dword(divisor) {
                let _rem = div::div_by_word_in_place(sum, word);
            } else {
                let _rem = div::div_by_dword_in_place(sum, divisor);
            }
            let len = locate_top_word_plus_one(sum);
            if cmp::cmp_in_place(&sum[..len], x).is_ge() {
                return guess;
            }
            guess = Repr::from_buffer(Buffer::from(&sum[..len]));
        }
    }
}
