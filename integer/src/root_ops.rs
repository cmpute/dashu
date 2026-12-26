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

    /// Calculate the nth-root together with whether it is exact.
    ///
    /// Returns `(r, exact)` where `r` is the floor nth root, and `exact` is
    /// `true` exactly when `r`<sup>`n`</sup> = `self`. Unlike
    /// [`NthRootRem::nth_root_rem`], this does not materialize the remainder for
    /// composite orders, so it avoids an extra power when the caller only needs
    /// the exactness flag.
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
            let (repr, remaining, exact) = reduce_by_small_factors_exact(self, n, DecompMode::Auto);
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

            // The cube root is a single kernel stage: take its remainder directly
            // instead of letting the 3 stage run root-only and then powering it.
            if n == 3 {
                let result = root::nth_root_newton_with_rem(self, n, root::NthRootRemMode::FullRem);
                return (result.root, result.rem.unwrap());
            }

            // Use the same automatic decomposition as `nth_root`. When no factor is
            // peeled off, call the kernel directly: its final stage already forms
            // `root^n`, so the remainder is free there. Chained plans pay one power
            // for the remainder.
            let (repr, remaining) = reduce_by_small_factors(self, n, DecompMode::Auto);
            if remaining == n {
                let result = root::nth_root_newton_with_rem(self, n, root::NthRootRemMode::FullRem);
                return (result.root, result.rem.unwrap());
            }

            let root = finish_reduced_root(repr, remaining);
            let power = root.as_typed().pow(n);
            let rem = self - power.into_typed();
            (root, rem)
        }

        pub fn nth_root(self, n: usize) -> Repr {
            self.nth_root_with_policy(n, DecompMode::Auto)
        }

        fn nth_root_with_policy(self, n: usize, mode: DecompMode) -> Repr {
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

            let (repr, remaining) = reduce_by_small_factors(self, n, mode);
            finish_reduced_root(repr, remaining)
        }
    }

    fn finish_reduced_root(repr: Repr, remaining: usize) -> Repr {
        if remaining == 1 {
            return repr;
        }
        let typed = repr.as_typed();
        if remaining == 2 {
            return typed.sqrt();
        }
        root::nth_root_newton(typed, remaining)
    }

    /// Which small-prime stages to apply after the specialized 2/3 reductions.
    #[derive(Clone, Copy, PartialEq, Eq)]
    enum DecompMode {
        /// Pick 5/7 by the size and power-profile heuristic.
        Auto,
        /// Stop after the 2 and 3 stages (tuning only).
        #[cfg(feature = "tuning")]
        Only23,
        /// Always peel 2, 3, 5 and 7 (tests and tuning only).
        #[cfg(any(test, feature = "tuning"))]
        Full,
    }

    /// Below this reduced input size (after the 2 and 3 stages), only powers of
    /// 2 and 3 are peeled off. Calibrated with the `crossover_nth_root_decomp`
    /// tuning entry: for n=70 the remaining 35th root is cheaper with `only23`
    /// up to `3 << 19` reduced bits and the `full` chain wins at `1 << 21`.
    const THRESHOLD_NTH_ROOT_DECOMPOSE_5_7_DEFAULT: u64 = 1 << 21;

    /// A multiply-by-S step whose resulting exponent exceeds this fraction of
    /// the order makes the direct binary powering profile expensive.
    const THRESHOLD_NTH_ROOT_PROFILE_NUM_DEFAULT: u128 = 9;
    const THRESHOLD_NTH_ROOT_PROFILE_DEN_DEFAULT: u128 = 20;

    /// Environment-variable overrides for the nth-root decomposition heuristics.
    ///
    /// With the `tuning` feature, `DASHU_THRESHOLD_NTH_ROOT_DECOMPOSE_5_7`
    /// (reduced input bits), `DASHU_THRESHOLD_NTH_ROOT_PROFILE_NUM` and
    /// `DASHU_THRESHOLD_NTH_ROOT_PROFILE_DEN` override the compile-time
    /// defaults. Values only select between decomposition plans; they never
    /// affect correctness.
    mod threshold {
        #[inline]
        pub(super) fn decompose_5_7() -> u64 {
            #[cfg(feature = "tuning")]
            {
                if let Ok(s) = std::env::var("DASHU_THRESHOLD_NTH_ROOT_DECOMPOSE_5_7") {
                    if let Ok(v) = s.parse::<u64>() {
                        return v;
                    }
                }
            }
            super::THRESHOLD_NTH_ROOT_DECOMPOSE_5_7_DEFAULT
        }

        #[inline]
        pub(super) fn profile_num() -> u128 {
            #[cfg(feature = "tuning")]
            {
                if let Ok(s) = std::env::var("DASHU_THRESHOLD_NTH_ROOT_PROFILE_NUM") {
                    if let Ok(v) = s.parse::<u128>() {
                        return v;
                    }
                }
            }
            super::THRESHOLD_NTH_ROOT_PROFILE_NUM_DEFAULT
        }

        #[inline]
        pub(super) fn profile_den() -> u128 {
            #[cfg(feature = "tuning")]
            {
                if let Ok(s) = std::env::var("DASHU_THRESHOLD_NTH_ROOT_PROFILE_DEN") {
                    if let Ok(v) = s.parse::<u128>() {
                        if v != 0 {
                            return v;
                        }
                    }
                }
            }
            super::THRESHOLD_NTH_ROOT_PROFILE_DEN_DEFAULT
        }
    }

    /// Whether the left-to-right binary exponentiation of `order - 1` has a
    /// multiply-an-accumulator-by-S step at a large fraction of the final size.
    /// Such a large asymmetric multiplication makes the direct kernel expensive,
    /// so peeling 5/7 can pay off; squaring-heavy profiles stay direct.
    fn has_large_multiply_step_with(order: usize, num: u128, den: u128) -> bool {
        debug_assert!(order >= 2);
        let exp = order - 1;
        let bit_len = usize::BITS - exp.leading_zeros();
        let mut k: usize = 1;
        for shift in (0..bit_len - 1).rev() {
            k *= 2;
            if (exp >> shift) & 1 != 0 {
                k += 1;
                let lhs = (k as u128).saturating_mul(den);
                let rhs = (order as u128).saturating_mul(num);
                if lhs >= rhs {
                    return true;
                }
            }
        }
        false
    }

    /// Decide whether the remaining 5/7 stages should be peeled off after the
    /// 2/3 stages. `remaining` is the odd order left after removing 2s and 3s,
    /// and `cur_bits` is the input bit length at that point.
    fn should_reduce_5_7(orig_n: usize, remaining: usize, cur_bits: u64) -> bool {
        should_reduce_5_7_with(
            orig_n,
            remaining,
            cur_bits,
            threshold::decompose_5_7(),
            threshold::profile_num(),
            threshold::profile_den(),
        )
    }

    fn should_reduce_5_7_with(
        orig_n: usize,
        remaining: usize,
        cur_bits: u64,
        min_bits: u64,
        profile_num: u128,
        profile_den: u128,
    ) -> bool {
        if cur_bits < min_bits {
            return false;
        }
        if remaining % 5 != 0 && remaining % 7 != 0 {
            return false;
        }
        // Repeating 5/7 (25 | n or 49 | n) keeps the direct kernel cheaper.
        if remaining % 25 == 0 || remaining % 49 == 0 {
            return false;
        }
        // Even orders only keep the 5/7 stages after exactly one sqrt; after
        // multiple sqrts the reduced direct kernel is cheaper.
        if orig_n.trailing_zeros() > 0 && orig_n.trailing_zeros() != 1 {
            return false;
        }
        has_large_multiply_step_with(remaining, profile_num, profile_den)
    }

    /// Strip powers of 2 and 3 from `n`, and (according to `mode`) powers of 5
    /// and 7, applying the corresponding root operation at each step. Returns
    /// `(intermediate_root, remaining_n)`.
    fn reduce_by_small_factors(
        num: TypedReprRef<'_>,
        mut n: usize,
        mode: DecompMode,
    ) -> (Repr, usize) {
        let orig_n = n;
        let mut cur_bits = num.bit_len() as u64;

        // Factor 2 (specialized sqrt)
        let twos = n.trailing_zeros() as usize;
        n >>= twos;
        let mut repr = if twos == 0 {
            Repr::from_ref(num)
        } else {
            let mut r = num.sqrt();
            cur_bits = (cur_bits + 1) / 2;
            for _ in 1..twos {
                r = r.as_typed().sqrt();
                cur_bits = (cur_bits + 1) / 2;
            }
            r
        };

        // Factor 3
        while n % 3 == 0 {
            repr = root::nth_root_newton(repr.as_typed(), 3);
            cur_bits = (cur_bits + 2) / 3;
            n /= 3;
        }

        let split_5_7 = should_split_5_7(orig_n, n, cur_bits, mode);
        if split_5_7 {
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
        }

        (repr, n)
    }

    fn should_split_5_7(orig_n: usize, remaining: usize, cur_bits: u64, mode: DecompMode) -> bool {
        match mode {
            #[cfg(feature = "tuning")]
            DecompMode::Only23 => false,
            #[cfg(any(test, feature = "tuning"))]
            DecompMode::Full => true,
            DecompMode::Auto => should_reduce_5_7(orig_n, remaining, cur_bits),
        }
    }

    /// Like [`reduce_by_small_factors`], while tracking whether every step was
    /// an exact root (`exact`). Exactness of the chain is equivalent to
    /// exactness of the full order: once any stage truncates, the final root's
    /// power is strictly below the original value.
    fn reduce_by_small_factors_exact(
        num: TypedReprRef<'_>,
        mut n: usize,
        mode: DecompMode,
    ) -> (Repr, usize, bool) {
        let orig_n = n;
        let mut cur_bits = num.bit_len() as u64;
        let mut exact = true;

        // Factor 2 (specialized sqrt)
        let twos = n.trailing_zeros() as usize;
        n >>= twos;
        let mut repr = if twos == 0 {
            Repr::from_ref(num)
        } else {
            let (mut r, rem) = num.sqrt_rem();
            exact &= rem.is_zero();
            cur_bits = (cur_bits + 1) / 2;
            for _ in 1..twos {
                let (next, rem) = r.as_typed().sqrt_rem();
                exact &= rem.is_zero();
                cur_bits = (cur_bits + 1) / 2;
                r = next;
            }
            r
        };

        // Factor 3
        while n % 3 == 0 {
            let result =
                root::nth_root_newton_with_rem(repr.as_typed(), 3, root::NthRootRemMode::ExactOnly);
            exact &= result.exact;
            repr = result.root;
            cur_bits = (cur_bits + 2) / 3;
            n /= 3;
        }

        if should_split_5_7(orig_n, n, cur_bits, mode) {
            // Factor 5
            while n % 5 == 0 {
                let result = root::nth_root_newton_with_rem(
                    repr.as_typed(),
                    5,
                    root::NthRootRemMode::ExactOnly,
                );
                exact &= result.exact;
                repr = result.root;
                n /= 5;
            }
            // Factor 7
            while n % 7 == 0 {
                let result = root::nth_root_newton_with_rem(
                    repr.as_typed(),
                    7,
                    root::NthRootRemMode::ExactOnly,
                );
                exact &= result.exact;
                repr = result.root;
                n /= 7;
            }
        }

        (repr, n, exact)
    }

    #[cfg(test)]
    mod tests {
        use super::{
            has_large_multiply_step_with, root, should_reduce_5_7_with, DecompMode,
            THRESHOLD_NTH_ROOT_DECOMPOSE_5_7_DEFAULT, THRESHOLD_NTH_ROOT_PROFILE_DEN_DEFAULT,
            THRESHOLD_NTH_ROOT_PROFILE_NUM_DEFAULT,
        };
        use crate::{repr::Repr, UBig};

        const MIN_BITS: u64 = THRESHOLD_NTH_ROOT_DECOMPOSE_5_7_DEFAULT;
        const PROFILE_NUM: u128 = THRESHOLD_NTH_ROOT_PROFILE_NUM_DEFAULT;
        const PROFILE_DEN: u128 = THRESHOLD_NTH_ROOT_PROFILE_DEN_DEFAULT;

        fn has_large_multiply_step(n: usize) -> bool {
            has_large_multiply_step_with(n, PROFILE_NUM, PROFILE_DEN)
        }

        fn should_reduce_5_7(orig_n: usize, remaining: usize, cur_bits: u64) -> bool {
            should_reduce_5_7_with(orig_n, remaining, cur_bits, MIN_BITS, PROFILE_NUM, PROFILE_DEN)
        }

        #[test]
        fn test_has_large_multiply_step() {
            for n in [35, 55, 70, 94, 150, 175] {
                assert!(has_large_multiply_step(n), "n={n}");
            }
            for n in [25, 49, 65, 77, 125, 245] {
                assert!(!has_large_multiply_step(n), "n={n}");
            }
        }

        #[test]
        fn test_should_reduce_5_7() {
            // Small inputs keep only 2/3 decomposition.
            assert!(!should_reduce_5_7(70, 35, MIN_BITS - 1));
            assert!(!should_reduce_5_7(50, 25, MIN_BITS - 1));
            // Even orders with one factor 2 keep the 5/7 stages at large size
            // when the remaining direct profile is expensive; the 25 profile is
            // cheap and stays direct.
            assert!(should_reduce_5_7(70, 35, MIN_BITS));
            assert!(!should_reduce_5_7(50, 25, MIN_BITS));
            // More than one sqrt: the reduced direct kernel is cheaper.
            assert!(!should_reduce_5_7(100, 25, MIN_BITS));
            assert!(!should_reduce_5_7(140, 35, MIN_BITS));
            // Odd orders: repeated 5/7 stay direct; large multiply profiles split.
            assert!(!should_reduce_5_7(49, 49, MIN_BITS));
            assert!(!should_reduce_5_7(125, 125, MIN_BITS));
            assert!(!should_reduce_5_7(175, 175, MIN_BITS));
            assert!(!should_reduce_5_7(245, 245, MIN_BITS));
            assert!(!should_reduce_5_7(65, 65, MIN_BITS));
            assert!(!should_reduce_5_7(77, 77, MIN_BITS));
            assert!(should_reduce_5_7(55, 55, MIN_BITS));
            assert!(should_reduce_5_7(35, 35, MIN_BITS));
            // Odd multiples of 3 split the remaining 5/7 factors at large sizes.
            assert!(should_reduce_5_7(105, 35, MIN_BITS));
            assert!(!should_reduce_5_7(105, 35, MIN_BITS - 1));
            // No factor 5/7 left.
            assert!(!should_reduce_5_7(21, 7, MIN_BITS));
            assert!(!should_reduce_5_7(27, 1, MIN_BITS));
        }

        #[test]
        fn test_full_decomposition_matches_direct() {
            // Exercise the actual 5/7 chain (the branch `should_reduce_5_7`
            // selects for large inputs) on a small fixed input.
            let x = (UBig::from(1u8) << 2048) - UBig::from(1u8);
            let typed = x.0.as_typed();
            for n in [35usize, 70, 105] {
                let direct = root::nth_root_newton(typed, n);
                let split = typed.nth_root_with_policy(n, DecompMode::Full);
                assert!(
                    direct.magnitude_cmp(&split).is_eq(),
                    "forced 5/7 decomposition changed the root for n={n}"
                );
            }

            // An exact power through the split chain.
            let base = UBig::from(3u8).pow(105);
            let typed = base.0.as_typed();
            let root = typed.nth_root_with_policy(105, DecompMode::Full);
            assert!(root.magnitude_cmp(&Repr::from_word(3)).is_eq());
        }
    }

    /// Crossover calibration for the small-factor decomposition strategy.
    #[cfg(feature = "tuning")]
    pub(crate) mod tuning {
        use super::*;
        use crate::ubig::UBig;
        use std::time::{Duration, Instant};

        #[derive(Clone, Copy)]
        enum Plan {
            Direct,
            Only23,
            Full,
            Auto,
        }

        impl Plan {
            fn name(self) -> &'static str {
                match self {
                    Plan::Direct => "direct",
                    Plan::Only23 => "only23",
                    Plan::Full => "full",
                    Plan::Auto => "auto",
                }
            }
        }

        fn root_with_plan(num: TypedReprRef<'_>, n: usize, plan: Plan) -> Repr {
            let mode = match plan {
                Plan::Direct => {
                    if n <= 2 {
                        // Not used by the sweep orders, but keep the helper total.
                        return match n {
                            1 => Repr::from_ref(num),
                            2 => num.sqrt(),
                            _ => panic_root_zeroth(),
                        };
                    }
                    return root::nth_root_newton(num, n);
                }
                Plan::Only23 => DecompMode::Only23,
                Plan::Full => DecompMode::Full,
                Plan::Auto => DecompMode::Auto,
            };
            let (repr, remaining) = reduce_by_small_factors(num, n, mode);
            match remaining {
                1 => repr,
                2 => repr.as_typed().sqrt(),
                _ => root::nth_root_newton(repr.as_typed(), remaining),
            }
        }

        fn time_plan(num: TypedReprRef<'_>, n: usize, plan: Plan, reps: usize) -> (Duration, Repr) {
            let mut best = Duration::MAX;
            let mut out = Repr::zero();
            for _ in 0..reps {
                let t0 = Instant::now();
                out = root_with_plan(num, n, plan);
                best = best.min(t0.elapsed());
            }
            (best, out)
        }

        pub(crate) fn run(name: &str) -> Result<(), String> {
            match name {
                "crossover_nth_root_decomp" => run_sweep(),
                _ => Err(format!("{name} is unavailable on this target or feature set")),
            }
        }

        fn reduced_bits(mut bits: usize, mut n: usize) -> usize {
            while n % 2 == 0 {
                bits = (bits + 1) / 2;
                n /= 2;
            }
            while n % 3 == 0 {
                bits = (bits + 2) / 3;
                n /= 3;
            }
            bits
        }

        fn run_sweep() -> Result<(), String> {
            // Representative composite orders for the 2/3-only vs 5/7 split
            // crossover. Sizes span the small-input regime through the large
            // one where the 5th/7th-root stages first pay off.
            const SIZES: &[u64] = &[
                1 << 15,
                1 << 17,
                1 << 19,
                1 << 20,
                3 << 19,
                1 << 21,
                3 << 20,
                1 << 22,
            ];
            const ORDERS: &[usize] = &[
                15, 21, 25, 35, 45, 49, 50, 55, 70, 75, 100, 105, 125, 175, 245,
            ];
            let plans = [Plan::Direct, Plan::Only23, Plan::Full, Plan::Auto];

            println!(
                "{:>10} {:>10} {:>5} {:>10} {:>10} {:>10} {:>10}  winner",
                "bits", "red_bits", "n", "direct", "only23", "full", "auto"
            );
            for &bits_u64 in SIZES {
                let Ok(bits) = usize::try_from(bits_u64) else {
                    continue;
                };
                let x = (UBig::from(1u8) << bits) - UBig::from(1u8);
                let typed = x.0.as_typed();
                let reps = if bits_u64 >= 1 << 21 { 3 } else { 5 };
                for &n in ORDERS {
                    if bits_u64 <= 2 * n as u64 {
                        continue;
                    }
                    let red = reduced_bits(bits, n);
                    let mut winners: Vec<Plan> = Vec::new();
                    let mut times = [Duration::ZERO; 4];
                    let mut expected: Option<Repr> = None;
                    for (i, &plan) in plans.iter().enumerate() {
                        let (t, root) = time_plan(typed, n, plan, reps);
                        if let Some(ref e) = expected {
                            if e.magnitude_cmp(&root).is_ne() {
                                return Err(format!(
                                    "plan {} produced a different root for n={n}, bits={bits}",
                                    plan.name()
                                ));
                            }
                        } else {
                            expected = Some(root);
                        }
                        times[i] = t;
                    }
                    let best = times.iter().copied().min().unwrap();
                    for (i, &plan) in plans.iter().enumerate() {
                        if times[i] == best {
                            winners.push(plan);
                        }
                    }
                    let winner_names: Vec<&str> = winners.iter().map(|p| p.name()).collect();
                    println!(
                        "{:>10} {:>10} {:>5} {:>8.3}ms {:>8.3}ms {:>8.3}ms {:>8.3}ms  {}",
                        bits,
                        red,
                        n,
                        times[0].as_secs_f64() * 1e3,
                        times[1].as_secs_f64() * 1e3,
                        times[2].as_secs_f64() * 1e3,
                        times[3].as_secs_f64() * 1e3,
                        winner_names.join("/")
                    );
                }
            }
            Ok(())
        }
    }
}

#[cfg(feature = "tuning")]
pub(crate) use repr::tuning;
