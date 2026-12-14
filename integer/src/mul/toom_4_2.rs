//! Toom-Cook 4x2 multiplication algorithm (unbalanced operands).

use crate::{
    add,
    arch::word::{SignedWord, Word},
    div,
    helper_macros::debug_assert_zero,
    memory::{self, Memory},
    mul::{self},
    shift,
    Sign::{self, *},
};
use alloc::alloc::Layout;

/* Structural validity of the 4x2 split for (xs, ys), xs >= ys:
 * n = ceil(xs/4) if xs >= 2*ys, else ceil(ys/2)
 * xs = 3*n + s with 1 <= s <= n
 * ys = n + t with 1 <= t <= n
 *
 * The first branch requires xs >= 2*ys so that t = ys - n <= ys/2 <= n;
 * the second requires xs < 2*ys so that s = xs - 3*n <= 2*ys - 3*ceil(ys/2)
 * <= n. The band where both hold is approximately 1.5 <= xs/ys < 2.5
 * (outside it one of s, t falls out of range).
 */
/// Minimum supported length of the smaller factor.
pub const MIN_LEN: usize = 32;

/// Exact budget for one Toom-4x2 invocation at (a, b), including the
/// recursive products' own dispatcher chains. The level peak is 24n + 40
/// (main-chain buffers plus the largest scoped phase); the recursive
/// products are balanced and dispatch to the Toom-3/Toom-4 ladders, so the
/// children are accounted through the dispatcher's chain model rather than
/// a per-word formula.
/// [`memory_chain_budget_with`] with the transform tier barred from the children,
/// matching [`crate::mul::memory_chain_budget_with`]: this budget is reached
/// from the SS engine's pointwise products (a `(2s, s)` shape sits in the
/// band), whose child products must not re-enter the transform that is
/// asking for their scratch — without the bar, a tuned-low SS threshold
/// makes the budget recursion a fixed point (child `(n, n)` routes back to
/// the SS budget of the very shape being priced).
pub(crate) fn memory_chain_budget_with(a: usize, b: usize, allow_fft: bool) -> Layout {
    let (n, s, t) = split_params(a, b).expect("operands not in the Toom-4x2 band");
    // Level peak: main-chain buffers (v0 2n, vinf s+t, pv1/pvm1/pv2/o1
    // 2n+3 each) plus the largest scoped phase (6 evaluation buffers of
    // n+2 at the ±1 points): <= 16n + s + t + 24; rounded up with margin.
    let level = memory::array_layout::<Word>(18 * n + 64);
    // The recursive products run sequentially and share the remaining
    // memory, so the child budget is the max, not the sum.
    let child = crate::mul::max_layout3(
        crate::mul::memory_chain_budget_with(n, n, allow_fft),
        crate::mul::memory_chain_budget_with(n + 2, n + 1, allow_fft),
        // The vinf product's operands may have s < t; the budget is for the
        // swapped (dispatcher) order.
        crate::mul::memory_chain_budget_with(s.max(t), s.min(t), allow_fft),
    );
    memory::add_layout(level, child)
}

/// Split parameters for the 4x2 decomposition, if the operands are in band.
///
/// Returns `(n, s, t)` with `xs = 3n + s`, `ys = n + t`.
pub(crate) fn split_params(xs_len: usize, ys_len: usize) -> Option<(usize, usize, usize)> {
    debug_assert!(xs_len >= ys_len);
    let n = if xs_len >= ys_len << 1 {
        (xs_len + 3) / 4
    } else {
        (ys_len + 1) / 2
    };
    let s = xs_len.checked_sub(3 * n)?;
    let t = ys_len.checked_sub(n)?;
    if s >= 1 && s <= n && t >= 1 && t <= n {
        Some((n, s, t))
    } else {
        None
    }
}

/// Whether the operand pair is in the Toom-4x2 band (1.5:1 up to 2.5:1).
pub(crate) fn in_band(xs_len: usize, ys_len: usize) -> bool {
    // Exclude the upper end where 5 unbalanced products lose to chunked
    // Toom-3; the lower end is enforced by the structural split.
    xs_len << 1 < 5 * ys_len && split_params(xs_len, ys_len).is_some()
}

/// c += sign * a * b
/// Toom-Cook 4x2 method: O(a.len() * b.len()^0.41) for a ~ 2b.
///
/// The operands must be in band ([`in_band`]) with b.len() >= [`MIN_LEN`].
///
/// Returns carry.
#[must_use]
pub fn add_signed_mul(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    allow_fft: bool,
    memory: &mut Memory,
) -> SignedWord {
    assert!(a.len() >= b.len() && b.len() >= MIN_LEN && c.len() == a.len() + b.len());
    let (n, s, t) = split_params(a.len(), b.len()).expect("operands not in the Toom-4x2 band");

    /* We evaluate X(x) = x3*x^3 + x2*x^2 + x1*x + x0 (the big operand,
     * chunks of n words plus the short head x3 of s words) and
     * Y(x) = y1*x + y0 (chunks of n and t words) at the points -1, 0, 1, 2
     * and infinity. Pointwise multiplication gives the values of
     * V(x) = X(x)*Y(x) = z4*x^4 + ... + z1*x + z0, from which:
     *
     * z0 = V(0),  z4 = V(inf)
     * o1 = (V(1) - V(-1))/2        = z1 + z3
     * z2 = (V(1) + V(-1))/2 - z0 - z4
     * z3 = (V(2) - z0 - 16*z4 - 4*z2 - 2*o1) / 6
     * z1 = o1 - z3
     *
     * All divisions are exact and every intermediate value is provably
     * non-negative with the orderings used below.
     */

    let (x0, x123) = a.split_at(n);
    let (x1, x23) = x123.split_at(n);
    let (x2, x3) = x23.split_at(n);
    let (y0, y1) = b.split_at(n);

    let mut carry: SignedWord = 0;
    let mut carry_c0: SignedWord = 0; // at 2*n
    let mut carry_c1: SignedWord = 0; // at 3*n+1
    let mut carry_c2: SignedWord = 0; // at 4*n+2
    let mut carry_c3: SignedWord = 0; // at 5*n+1

    // Evaluate at 0: V(0) = x0 * y0 (z0).
    let (v0, mut memory) = memory.allocate_slice_fill(2 * n, 0);
    debug_assert_zero!(mul::add_signed_mul_same_len(&mut v0[..], Positive, x0, y0, &mut memory));

    // Evaluate at inf: V(inf) = x3 * y1 (z4).
    let (vinf, mut memory) = memory.allocate_slice_fill(s + t, 0);
    debug_assert_zero!(if allow_fft {
        mul::add_signed_mul(&mut vinf[..], Positive, x3, y1, &mut memory)
    } else {
        mul::add_signed_mul_below_fft(&mut vinf[..], Positive, x3, y1, &mut memory)
    });

    let (pv1, mut memory) = memory.allocate_slice_fill(2 * n + 3, 0); // -> V(1), then z2
    let (pvm1, mut memory) = memory.allocate_slice_fill(2 * n + 3, 0); // -> |V(-1)|
    let (pv2, mut memory) = memory.allocate_slice_fill(2 * n + 3, 0); // -> V(2), then z3
    let (o1, mut memory) = memory.allocate_slice_fill(2 * n + 3, 0); // -> o1, then z1

    // Evaluate at 1 and -1: as1 = x0+x1+x2+x3, asm1 = |x0-x1+x2-x3|,
    // bs1 = y0+y1, bsm1 = |y0-y1|.
    let sigma1;
    {
        let (a02, mut memory) = memory.allocate_slice_copy_fill(n + 1, x0, 0);
        a02[n] = Word::from(add::add_in_place(&mut a02[..n], x2));
        let (a13, mut memory) = memory.allocate_slice_copy_fill(n + 1, x1, 0);
        a13[n] = Word::from(add::add_in_place(&mut a13[..n], x3));
        let (as1, mut memory) = memory.allocate_slice_copy_fill(n + 2, a02, 0);
        debug_assert_zero!(add::add_signed_in_place(&mut as1[..], Positive, a13));
        let (asm1, mut memory) = memory.allocate_slice_copy_fill(n + 2, a02, 0);
        let sx = add::sub_in_place_with_sign(&mut asm1[..], a13);
        let (bs1, mut memory) = memory.allocate_slice_copy_fill(n + 1, y0, 0);
        debug_assert_zero!(add::add_in_place(&mut bs1[..], y1));
        let (bsm1, mut memory) = memory.allocate_slice_copy_fill(n + 1, y0, 0);
        let sy = add::sub_in_place_with_sign(&mut bsm1[..], y1);
        sigma1 = sx * sy;
        debug_assert_zero!(if allow_fft {
            mul::add_signed_mul(&mut pv1[..], Positive, as1, bs1, &mut memory)
        } else {
            mul::add_signed_mul_below_fft(&mut pv1[..], Positive, as1, bs1, &mut memory)
        });
        debug_assert_zero!(if allow_fft {
            mul::add_signed_mul(&mut pvm1[..], Positive, asm1, bsm1, &mut memory)
        } else {
            mul::add_signed_mul_below_fft(&mut pvm1[..], Positive, asm1, bsm1, &mut memory)
        });
        // o1 = (V(1) - sigma1*|V(-1)|)/2 = z1 + z3; pv1 -> z2.
        o1.copy_from_slice(pv1);
        debug_assert_zero!(add::add_signed_in_place(&mut o1[..], -sigma1, pvm1));
        debug_assert_zero!(shift::shr_in_place(&mut o1[..], 1));
        debug_assert_zero!(add::add_signed_in_place(&mut pv1[..], sigma1, pvm1));
        debug_assert_zero!(shift::shr_in_place(&mut pv1[..], 1));
        debug_assert_zero!(add::sub_in_place(&mut pv1[..], v0));
        debug_assert_zero!(add::sub_in_place(&mut pv1[..], vinf));
    }

    // Evaluate at 2: as2 = x0 + 2*x1 + 4*x2 + 8*x3, bs2 = y0 + 2*y1.
    // Product into pv2, then z3.
    {
        let (as2, mut memory) = memory.allocate_slice_copy_fill(n + 2, x0, 0);
        as2[n] = mul::add_mul_word_same_len_in_place(&mut as2[..n], 2, x1);
        as2[n] += mul::add_mul_word_same_len_in_place(&mut as2[..n], 4, x2);
        as2[n] += mul::add_mul_word_in_place(&mut as2[..n], 8, x3);
        let (bs2, mut memory) = memory.allocate_slice_copy_fill(n + 1, y0, 0);
        bs2[n] = mul::add_mul_word_in_place(&mut bs2[..n], 2, y1);
        debug_assert_zero!(if allow_fft {
            mul::add_signed_mul(&mut pv2[..], Positive, as2, bs2, &mut memory)
        } else {
            mul::add_signed_mul_below_fft(&mut pv2[..], Positive, as2, bs2, &mut memory)
        });
        debug_assert_zero!(add::sub_in_place(&mut pv2[..], v0));
        {
            // pv2 -= 16 * vinf; 16 * vinf may span s + t + 1 words, so the
            // borrow propagates into the higher words.
            let borrow = mul::sub_mul_word_same_len_in_place(&mut pv2[..s + t], 16, vinf);
            debug_assert!(borrow < Word::MAX);
            debug_assert_zero!(add::add_signed_word_in_place(
                &mut pv2[s + t..],
                -(borrow as SignedWord)
            ));
        }
        debug_assert_zero!(mul::sub_mul_word_same_len_in_place(&mut pv2[..], 4, pv1));
        debug_assert_zero!(mul::sub_mul_word_same_len_in_place(&mut pv2[..], 2, o1));
        assert_eq!(div::div_by_word_in_place(&mut pv2[..], 6), 0);
    }

    // z1 = o1 - z3 (in o1).
    debug_assert_zero!(add::sub_in_place(&mut o1[..], pv2));

    // ---- Placement into c ----
    // z0 = v0, z1 = o1, z2 = pv1, z3 = pv2, z4 = vinf, at word offsets k*n.
    // z3 is bounded by max(n+s, n+t) + 1 <= n + s + t words (its cross
    // terms pair an n- or s-word piece with a t- or n-word piece), so when
    // s + t < n + 1 the nominal 2n+1-word window is clamped to the product
    // end — the dropped words are provably zero.
    let c_len = c.len();
    let z3_len = (2 * n + 1).min(c_len - 3 * n);
    carry_c0 += add::add_signed_same_len_in_place(&mut c[..2 * n], sign, v0);
    carry_c1 += add::add_signed_same_len_in_place(&mut c[n..3 * n + 1], sign, &o1[..2 * n + 1]);
    carry_c2 +=
        add::add_signed_same_len_in_place(&mut c[2 * n..4 * n + 2], sign, &pv1[..2 * n + 2]);
    carry_c3 +=
        add::add_signed_same_len_in_place(&mut c[3 * n..3 * n + z3_len], sign, &pv2[..z3_len]);
    carry += add::add_signed_in_place(&mut c[4 * n..], sign, vinf);

    // Apply carries.
    carry_c1 += add::add_signed_word_in_place(&mut c[2 * n..3 * n + 1], carry_c0);
    carry_c2 += add::add_signed_word_in_place(&mut c[3 * n + 1..4 * n + 2], carry_c1);
    carry_c3 += add::add_signed_word_in_place(&mut c[4 * n + 2..(5 * n + 1).min(c_len)], carry_c2);
    if 5 * n + 1 < c_len {
        carry += add::add_signed_word_in_place(&mut c[5 * n + 1..], carry_c3);
    } else {
        carry += carry_c3;
    }

    debug_assert!(carry.abs() <= 1);
    carry
}

#[cfg(test)]
mod tests {
    use super::*;
    #[cfg(feature = "std")]
    use crate::mul::helpers;
    use crate::test_utils::pattern_words;
    use crate::UBig;
    #[cfg(not(feature = "std"))]
    use alloc::vec;
    #[cfg(not(feature = "std"))]
    use alloc::vec::Vec;

    /// Naive schoolbook multiplication for comparison.
    fn schoolbook_mul(a: &[Word], b: &[Word]) -> Vec<Word> {
        let mut c = vec![0 as Word; a.len() + b.len()];
        for (i, &ai) in a.iter().enumerate() {
            let mut carry: u128 = 0;
            for (j, &bj) in b.iter().enumerate() {
                let idx = i + j;
                let prod = (ai as u128) * (bj as u128) + (c[idx] as u128) + carry;
                c[idx] = prod as Word;
                carry = prod >> Word::BITS;
            }
            let mut k = i + b.len();
            while carry != 0 {
                let sum = (c[k] as u128) + carry;
                c[k] = sum as Word;
                carry = sum >> Word::BITS;
                k += 1;
            }
        }
        c
    }

    fn run_toom42_vs_schoolbook(xs: usize, ys: usize) {
        assert!(in_band(xs, ys), "test operands must be in band");
        let a = pattern_words(xs, 0xf00d_beef_1234_5679);
        let b = pattern_words(ys, 0xbead_cafe_9abc_def1);
        let expected = schoolbook_mul(&a, &b);

        let mut c = vec![0 as Word; xs + ys];
        let layout = memory_chain_budget_with(xs, ys, true);
        let mut alloc = crate::memory::MemoryAllocation::new(layout);
        let mut memory = alloc.memory();
        let carry = add_signed_mul(&mut c, Positive, &a, &b, true, &mut memory);
        assert_eq!(carry, 0);
        assert_eq!(&c[..], &expected[..], "toom42 mismatch at {xs}x{ys}");
    }

    #[test]
    fn toom42_matches_schoolbook() {
        // Ratio band edges and n-selection branch boundary (xs == 2*ys).
        for &ys in &[MIN_LEN, 64, 96, 128, 200] {
            let lo = 3 * ys / 2 + 1; // just above the 1.5 lower bound
            run_toom42_vs_schoolbook(lo, ys);
            run_toom42_vs_schoolbook(2 * ys, ys); // n-selection branch point
            let hi = 5 * ys / 2 - 1; // just below the 2.5 upper bound
            if hi > lo {
                run_toom42_vs_schoolbook(hi, ys);
            }
        }
        // Structural edge xs = 3*ceil(ys/2) + 1 with ys odd: the remainder
        // pieces are (s, t) = (1, n-1), i.e. s + t == n, where the nominal
        // z3 placement window would run past the product end.
        for &ys in &[95usize, 191, 351, 617] {
            let xs = 3 * ((ys + 1) / 2) + 1;
            run_toom42_vs_schoolbook(xs, ys);
        }
    }

    #[test]
    fn toom42_matches_schoolbook_deep_recursion() {
        for &(xs, ys) in &[(1024, 512), (1536, 768), (2400, 1024)] {
            run_toom42_vs_schoolbook(xs, ys);
        }
    }

    #[test]
    fn toom42_all_ones() {
        let a = vec![Word::MAX; 256];
        let b = vec![Word::MAX; 128];
        let expected = schoolbook_mul(&a, &b);
        let mut c = vec![0 as Word; 384];
        let layout = memory_chain_budget_with(256, 128, true);
        let mut alloc = crate::memory::MemoryAllocation::new(layout);
        let mut memory = alloc.memory();
        let carry = add_signed_mul(&mut c, Positive, &a, &b, true, &mut memory);
        assert_eq!(carry, 0);
        assert_eq!(&c[..], &expected[..]);
    }

    #[test]
    fn toom42_sign_cancel() {
        let a = pattern_words(400, 0x9999_9999_9999_999b);
        let b = pattern_words(200, 0x7777_7777_7777_7779);
        let mut c = vec![0 as Word; 600];
        let layout = memory_chain_budget_with(400, 200, true);
        let mut alloc = crate::memory::MemoryAllocation::new(layout);
        let mut memory1 = alloc.memory();
        let _c = add_signed_mul(&mut c, Positive, &a, &b, true, &mut memory1);
        let mut alloc2 = crate::memory::MemoryAllocation::new(layout);
        let mut memory2 = alloc2.memory();
        let _c = add_signed_mul(&mut c, Negative, &a, &b, true, &mut memory2);
        assert!(c.iter().all(|&w| w == 0));
    }

    /// Dispatch-path regression: every ratio/size combination in and around
    /// the band must multiply correctly through the public dispatcher with
    /// the exact budget `mul::memory_requirement_up_to` grants (this caught
    /// a budget under-allocation where a Toom-3 chunk tail re-dispatched
    /// into this kernel). Uses the identity a*b == a*(b-1) + a.
    #[test]
    fn toom42_dispatch_budget_sweep() {
        for &ys in &[
            96usize, 128, 144, 170, 200, 256, 342, 400, 512, 683, 1024, 1500, 2560, 4000,
        ] {
            for &ratio in &[1.5f64, 2.0, 2.4, 2.6, 3.0, 4.0, 6.0] {
                let xs = ((ys as f64) * ratio).round() as usize;
                if xs < ys {
                    continue;
                }
                let a = pattern_words(xs, 0x5150_5150_5150_5151);
                let b = pattern_words(ys, 0xc0de_c0de_c0de_c0df);
                let ua = UBig::from_words(&a);
                let ub = UBig::from_words(&b);
                let ub1 = &ub - 1u8;
                // a*b == a*(b-1) + a  (any allocation bug corrupts one side)
                let full = &ua * &ub;
                let part = &ua * &ub1;
                assert_eq!(full - &part, ua, "identity failed at {xs}x{ys}");
            }
        }
    }

    /// Compare toom-4x2 against the chunked Toom-3 path it replaces, to tune
    /// [`super::threshold::toom42_min`]. Run with:
    ///   cargo test -p dashu-int --release -- mul::toom_4_2::tests::crossover_toom42 --nocapture --ignored
    #[test]
    #[ignore]
    #[cfg(feature = "std")]
    fn crossover_toom42() {
        use std::time::Instant;

        let sizes: &[(usize, usize)] = &[
            (192, 96),
            (256, 128),
            (384, 192),
            (512, 256),
            (768, 384),
            (1024, 512),
            (1536, 768),
            (2048, 1024),
            (3072, 1536),
            (4096, 2048),
        ];

        println!(
            "{:>9} {:>14} {:>14} {:>10}",
            "xs_x_ys", "chunked-toom3(µs)", "toom-42(µs)", "ratio"
        );
        println!("{}", "-".repeat(54));

        for &(xs, ys) in sizes {
            let a = pattern_words(xs, 0xabcd_abcd_abcd_abcf);
            let b = pattern_words(ys, 0xdcba_dcba_dcba_dcbb);
            let mut c0 = vec![0 as Word; xs + ys];
            let mut c1 = vec![0 as Word; xs + ys];
            let l_t = crate::mul::toom_3::memory_requirement_up_to(ys);
            let l_42 = memory_chain_budget_with(xs, ys, true);
            let layout = if l_t.size() > l_42.size() { l_t } else { l_42 };
            let warmup = 5;
            let iters = 20;

            let time = |f: &mut dyn FnMut(&mut Memory)| {
                let mut best = f64::MAX;
                for _ in 0..warmup {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    f(&mut mem);
                }
                for _ in 0..iters {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    let start = Instant::now();
                    f(&mut mem);
                    let elapsed = start.elapsed().as_secs_f64() * 1_000_000.0;
                    if elapsed < best {
                        best = elapsed;
                    }
                }
                best
            };

            // The path toom-4x2 replaces: chunks of ys through the toom-3
            // same-length kernel.
            let t_chunk = time(&mut |mem| {
                c0.fill(0);
                let _c = helpers::add_signed_mul_split_into_chunks(
                    &mut c0,
                    Positive,
                    &a,
                    &b,
                    ys,
                    mem,
                    true,
                    crate::mul::toom_3::add_signed_mul_same_len,
                );
            });
            let t_42 = time(&mut |mem| {
                c1.fill(0);
                let _c = add_signed_mul(&mut c1, Positive, &a, &b, true, mem);
            });

            assert_eq!(&c0[..], &c1[..], "mismatch at {xs}x{ys}");
            println!(
                "{:>9} {:>14.1} {:>14.1} {:>9.2}x",
                format!("{}x{}", xs, ys),
                t_chunk,
                t_42,
                t_42 / t_chunk
            );
        }
    }
}
