use crate::{
    add::{add_in_place, add_word_in_place, sub_in_place, sub_one_in_place},
    arch::word::{DoubleWord, Word},
    buffer::Buffer,
    cmp, div,
    error::panic_overflow,
    helper_macros::debug_assert_zero,
    math::{bit_len, ceil_div_usize, FastDivideNormalized2},
    memory::{self, Memory, MemoryAllocation},
    mul::{self, add_mul_word_in_place},
    primitive::{
        double_word, extend_word, highest_dword, locate_top_word_plus_one, shrink_dword,
        split_dword, WORD_BITS, WORD_BITS_USIZE,
    },
    repr::{
        Repr,
        TypedReprRef::{self, RefLarge, RefSmall},
    },
    shift::{self, shr_in_place_with_carry},
    shift_ops, sqr,
};
use alloc::alloc::Layout;
use core::mem;
use dashu_base::{DivRem, SquareRootRem};

// n is the size of the output, or half the size of the input
pub fn memory_requirement_sqrt_rem(n: usize) -> Layout {
    if n == 2 {
        memory::zero_layout()
    } else {
        // The Karatsuba recursion below squares at n/2, n/4, ... words
        // under this one reservation, so the squaring budget must be a
        // range bound over the smaller sizes, not the exact budget at n
        // (the exact budget is piecewise-monotone under tuned thresholds).
        memory::max_layout(
            sqr::memory_requirement_envelope(n),
            div::memory_requirement_exact(n, n - n / 2),
        )
    }
}

// Requires a is normalized to 2n words (length must be even)
// Returns the carry of the remainder
pub fn sqrt_rem(b: &mut [Word], a: &mut [Word], memory: &mut Memory) -> bool {
    debug_assert!(a.len() % 2 == 0);
    debug_assert!(a.len() >= 4, "use native sqrt when a has less than 2 words");
    debug_assert!(a.len() == b.len() * 2);

    // shortcut when a has exactly 4 words
    if a.len() == 4 {
        return sqrt_rem_42(b, a);
    }

    /*
     * the "Karatsuba Square Root" algorithm:
     * assume n = a*B^2 + b1*B + b0, B=2^k, a has 2k bits and
     * is normalized (the top two bits of a are not all zeros)
     * 1. calculate sqrt on high part:
     *     s1, r1 = sqrt_rem(a) (r1 <= 2*s1)
     * 2. estimate the root with low part
     *     q, u = div_rem(r1*B + b1, 2*s1)
     *     s = s1*B + q
     *     r = u*B + b0 - q^2
     *    at this step, since a is normalized, we have s1 >= B/2,
     *    therefore q <= floor((r1*B + b1) / B) <= r1 <= 2*s1
     *    also notice b1 < B <= 2*s1, so q <= B
     *
     * 3. if a3 is normalized, then s is either correct or 1 too big.
     *    r is negative in the latter case, needs adjustment
     *     if r < 0 {
     *         r += 2*s - 1
     *         s -= 1
     *     }
     *
     * Reference: Zimmermann, P. (1999). Karatsuba square root (Doctoral dissertation, INRIA).
     * https://hal.inria.fr/inria-00072854/en/
     */
    let n = a.len() / 2; // the length of a
    let split = n / 2; // the length of b0

    // step1: sqrt on the higher half
    // afterwards, s1 = b[split..], r1 = a[2*split..split + n]
    let r1_top = sqrt_rem(&mut b[split..], &mut a[2 * split..], memory);
    if r1_top {
        // if the remainder `r1` has a carry, subtract `s1` from it so that the carry is removed
        // so later when calculate 2*q = (r1*B + b1) / s1, the result is actually one less
        let carry = sub_in_place(&mut a[2 * split..split + n], &b[split..]);
        debug_assert!(carry);
    }

    // step2: estimate the result with lower half
    let fast_div_top = FastDivideNormalized2::new(highest_dword(b));
    let carry = div::div_rem_in_place(&mut a[split..split + n], &b[split..], fast_div_top, memory);
    let (a_lo, a_hi) = a.split_at_mut(n);
    b[..split].copy_from_slice(&a_hi[..split]);
    // by now 2*q = b[..split], u = a[split..n], carry is true only if r1 >= s1.
    // also notice that r1 <= 2 * s1, if r1 was subtracted by s1, then r1 <= s1.
    // so r_top and carry are both true only if r1 == 2 * s1 at the beginning.
    // the top bit of q is true if either r_top or carry is true, but not both
    let _ =
        shr_in_place_with_carry(&mut b[..split], 1, ((r1_top ^ carry) as Word) << (WORD_BITS - 1));
    let q_top = r1_top && carry; // true only when q = B, and then b[..split] = 0

    let mut c = 0i8; // stores final carry (top bit) of the remainder
    if a_hi[0] & 1 != 0 {
        // this step fixes the error in u caused by using s1 as divisor instead of 2*s1
        c = add_in_place(&mut a_lo[split..], &b[split..]) as i8;
    }

    // store q^2 in high part of a, ignoring q_top.
    // afterwards, the q_top flag will be considered in the subtraction,
    a_hi.fill(0);
    if !q_top {
        // if q_top is True, then q^2 = B^2, so we don't need to do squaring
        if split == 1 {
            let (b2_lo, b2_hi) = split_dword(extend_word(b[0]) * extend_word(b[0]));
            a_hi[0] = b2_lo;
            a_hi[1] = b2_hi;
        } else {
            sqr::sqr(&mut a_hi[..2 * split], &b[..split], memory);
        }
    }
    if 2 * split < n {
        a_hi[2 * split] = q_top as Word;
    } else {
        c -= q_top as i8;
    }
    c -= sub_in_place(a_lo, a_hi) as i8;

    // step3: fix the estimation error if necessary
    if c < 0 {
        // r += 2*s - 1; s -= 1;
        // apply the q_top to s first, and then adjust s and r
        let overflow = add_word_in_place(&mut b[split..], q_top as _);
        c += add_mul_word_in_place(a_lo, 2, b) as i8 + 2 * overflow as i8;
        c -= sub_one_in_place(a_lo) as i8;
        let borrow = sub_one_in_place(b);
        debug_assert!(!(overflow ^ borrow)); // borrow should happen if and only if when overflow is true
    }

    c > 0
}

// Special case when a has exactly 4 Words
fn sqrt_rem_42(b: &mut [Word], a: &mut [Word]) -> bool {
    debug_assert!(a.len() == 4 && b.len() == 2);

    // see sqrt_rem() for algorithm explanation
    // step1: sqrt on the higher half
    let (s1, r1) = highest_dword(a).sqrt_rem();
    let s1 = s1 as Word;

    // step2: estimate the result with lower half
    // here r0 = (r1*B + b1) / 2
    let (r1_lo, r1_hi) = split_dword(r1);
    let r0_hi = r1_hi << (WORD_BITS - 1) | r1_lo >> 1;
    let r0_lo = r1_lo << (WORD_BITS - 1) | a[1] >> 1;
    let (mut q, mut u) = double_word(r0_lo, r0_hi).div_rem(s1 as DoubleWord);
    if q >> WORD_BITS > 0 {
        // if q >= B (then q = B), reduce the overestimate
        q -= 1;
        u += s1 as DoubleWord;
    }
    u = u << 1 | (a[1] & 1) as DoubleWord;

    let q = q as Word; // now q must fit in a Word
    let (u_lo, u_hi) = split_dword(u);
    let mut s = double_word(q, s1);
    let q2 = extend_word(q) * extend_word(q);
    let (mut r, borrow) = double_word(a[0], u_lo).overflowing_sub(q2);
    let mut c: i8 = u_hi as i8 - borrow as i8;

    // step3: fix the estimation error if necessary
    if c < 0 {
        let (new_r, c1) = r.overflowing_add(s);
        s -= 1;
        let (new_r, c2) = new_r.overflowing_add(s);
        c += c1 as i8 + c2 as i8;
        r = new_r;
    }

    let (r_lo, r_hi) = split_dword(r);
    let (s_lo, s_hi) = split_dword(s);
    a[0] = r_lo;
    a[1] = r_hi;
    b[0] = s_lo;
    b[1] = s_hi;
    c > 0
}

// The capacities in words of the buffers that one step of the nth root works in. They are
// sized once for every estimate of the iteration, which stays below 2^(root_bits + 1).
struct NthRootCapacities {
    // an estimate
    cap: usize,
    // the (n - 1)th power of an estimate
    pow_cap: usize,
    // either buffer that the power is built in
    buf_cap: usize,
    // the dividend, which holds the quotient afterwards
    lhs_cap: usize,
    // the sum of an estimate and its quotient
    sum_cap: usize,
}

impl NthRootCapacities {
    fn new(bits: usize, root_bits: usize, n: usize) -> Self {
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
        NthRootCapacities {
            cap,
            pow_cap,
            buf_cap,
            lhs_cap,
            sum_cap,
        }
    }
}

// The memory of the nth root of a number of `bits` bits with a root of `root_bits` bits: the
// buffers of a step, in the order the step carves them, followed by the scratch of its
// squaring, products and division. One reservation serves the whole iteration, every step
// taking its memory anew.
pub fn memory_requirement_nth_root(bits: usize, root_bits: usize, n: usize) -> Layout {
    let capacities = NthRootCapacities::new(bits, root_bits, n);
    memory::add_layout(
        memory::array_layout::<Word>(
            2 * capacities.buf_cap + capacities.cap + capacities.lhs_cap + capacities.sum_cap,
        ),
        mul::max_layout3(
            // the largest squaring — as a range bound: the Newton iteration's
            // squares run over smaller sizes too, and the exact budget is
            // piecewise-monotone under tuned thresholds
            sqr::memory_requirement_envelope(capacities.pow_cap / 2 + 1),
            // the products by the odd part of the estimate
            mul::memory_chain_budget_envelope(capacities.buf_cap, capacities.cap),
            // the division, whatever the length of the power turns out to be
            mul::memory_chain_budget_envelope(capacities.pow_cap, capacities.pow_cap / 2),
        ),
    )
}

// The integer nth root (n > 2) of a positive number with more than n bits, by Newton's
// method with precision doubling.
//
// The root of the leading part of the number (dropping a multiple of n low bits) is
// computed recursively and, scaled back, gives a starting point just above the root. From an
// overestimate the Newton iteration decreases monotonically until it reaches the floor of
// the root, and it converges quadratically once the relative error of the estimate is below
// about 1/n. The recursion therefore always keeps more than log2(n) bits of the root, and a
// root this short is found bit by bit instead (a far estimate would only improve by a
// factor 1 - 1/n per iteration).
//
// A number that fits in a double word is handled on machine words, without allocating.
pub fn nth_root_newton(num: TypedReprRef<'_>, n: usize) -> Repr {
    let bits = num.bit_len();
    debug_assert!(n > 2 && bits > n);

    match num {
        RefSmall(dword) => Repr::from_dword(nth_root_dword(dword, bits, n)),
        RefLarge(words) => nth_root_large(words, bits, n),
    }
}

// The integer nth root (n > 2) of a positive number of bits > n bits that fits in a double
// word, found by `nth_root_newton` on machine words only, so that nothing is allocated.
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

// The integer nth root (n > 2) of a positive number of bits > n bits that does not fit in
// a double word, found by `nth_root_newton`.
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
        // odd part can be larger.
        let mut root: DoubleWord = 1 << (root_bits - 1);
        // the number with its low bits removed, built when a comparison needs its words
        let mut shifted: Option<Buffer> = None;
        for bit in (0..root_bits - 1).rev() {
            // the candidate is (its odd part) * 2^bit: only the odd part is powered, and
            // the power is compared against the number with its low bit * n bits removed.
            // A shorter power is the smaller one and a longer one the larger; only equal
            // lengths need the words of the shifted number, built in a buffer.
            let candidate = root | 1 << bit;
            let power = RefSmall(candidate >> bit).pow(n);
            let power_bits = power.as_typed().bit_len();
            if power_bits < bits - bit * n {
                root = candidate;
            } else if power_bits == bits - bit * n {
                let shifted = shifted.get_or_insert_with(|| Buffer::from(num));
                shift::shr_words_into(shifted, num, bit * n);
                let len = locate_top_word_plus_one(shifted);
                if cmp::cmp_in_place(power.as_slice(), &shifted[..len]).is_le() {
                    root = candidate;
                }
            }
        }
        return Repr::from_dword(root);
    }

    // floor(root / 2^low_bits) is the root of floor(num / 2^(low_bits * n))
    let low_bits = root_bits - min_bits.max(root_bits - root_bits / 2);
    let high = nth_root_newton(shift_ops::repr::shr_large_ref(num, low_bits * n).as_typed(), n);

    // One reservation serves the whole iteration. Every step carves its buffers from it
    // anew: the two buffers of the power, the odd part of the estimate, the dividend and
    // the sum, then the scratch of all of them.
    let capacities = NthRootCapacities::new(bits, root_bits, n);
    let mut allocation = MemoryAllocation::new(memory_requirement_nth_root(bits, root_bits, n));

    // floor(num / base^exp), the quotient taken by one Newton step. The power is built by
    // squaring between the first two buffers, with the odd part of the base in the third,
    // and the division reuses the same scratch. The last buffer is the dividend and holds
    // the quotient afterwards; it is returned normalized.
    fn div_by_pow<'q>(
        num: &[Word],
        bits: usize,
        base: &Repr,
        exp: usize,
        regions: (&mut [Word], &mut [Word], &mut [Word], &'q mut [Word]),
        memory: &mut Memory,
    ) -> &'q mut [Word] {
        debug_assert!(exp >= 2 && !base.is_zero() && bits > 0);
        let (mut a, mut b, odd, lhs) = regions;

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
        let mut memory = allocation.memory();
        let (mut a, mut memory) = memory.allocate_slice_fill::<Word>(capacities.buf_cap, 0);
        let (mut b, mut memory) = memory.allocate_slice_fill::<Word>(capacities.buf_cap, 0);
        let (odd, mut memory) = memory.allocate_slice_fill::<Word>(capacities.cap, 0);
        let (lhs, mut memory) = memory.allocate_slice_fill::<Word>(capacities.lhs_cap, 0);
        let (sum, mut memory) = memory.allocate_slice_fill::<Word>(capacities.sum_cap, 0);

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
        debug_assert_zero!(add_in_place(sum, quotient));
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
