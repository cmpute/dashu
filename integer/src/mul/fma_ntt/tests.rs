//! Checks that exercise private plans and execution paths.
mod eight;
mod three_four;

use super::*;
use super::{
    crt8::*, field::*, garner::*, layout::memory_requirement_chunked_envelope, pack::*, plan::*,
};
use crate::memory::MemoryAllocation;
#[cfg(not(feature = "std"))]
use alloc::vec;
#[cfg(not(feature = "std"))]
use alloc::vec::Vec;

/// Reference schoolbook product as little-endian 64-bit digits (each
/// u128 entry is kept below 2^64, so `words_from_digits` is lossless).
fn schoolbook_mul(a: &[Word], b: &[Word]) -> Vec<u128> {
    const MASK: u128 = u64::MAX as u128;
    let mut out = vec![0u128; a.len() + b.len()];
    for (i, &x) in a.iter().enumerate() {
        let mut carry: u128 = 0;
        for (j, &y) in b.iter().enumerate() {
            let prod = u128::from(x) * u128::from(y); // < 2^128
            let cur = out[i + j] + (prod & MASK) + carry; // < 3 * 2^64
            out[i + j] = cur & MASK;
            carry = (prod >> 64) + (cur >> 64); // < 2^64 + 2
        }
        // fold the row carry into the next digits
        let mut k = i + b.len();
        loop {
            let sum = out[k] + carry; // < 2^65
            out[k] = sum & MASK;
            carry = sum >> 64;
            if carry == 0 {
                break;
            }
            k += 1;
        }
    }
    out
}

fn schoolbook_sqr(a: &[Word]) -> Vec<u128> {
    schoolbook_mul(a, a)
}

fn words_from_digits(digits: &[u128]) -> Vec<Word> {
    digits
        .iter()
        .map(|&d| {
            debug_assert!(d <= u64::MAX as u128);
            d as u64
        })
        .collect()
}

/// Fixed dense operand pattern: word `i` is `(i+1)*step + i`, with the top
/// word kept nonzero.
fn pattern_words(len: usize, step: u64) -> Vec<Word> {
    (0..len)
        .map(|i| {
            let w = (i as u64 + 1).wrapping_mul(step).wrapping_add(i as u64) as Word;
            if i + 1 == len && w == 0 {
                1
            } else {
                w
            }
        })
        .collect()
}

/// Fixed pseudo-random-looking word sequence for a 64-bit `Word` target.
fn fixed_word(index: u64, salt: u64) -> Word {
    index
        .wrapping_mul(0x9E37_79B9_7F4A_7C15)
        .rotate_left(17)
        .wrapping_add(salt.wrapping_mul(0xC2B2_AE3D_27D4_EB4F))
}

fn run_mul(a: &[Word], b: &[Word]) -> Vec<Word> {
    let plan = plan(a.len(), b.len(), Op::Mul).expect("plan expected feasible");
    let layout = memory_requirement(a.len(), b.len(), Op::Mul).expect("budget");
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut c = vec![0 as Word; a.len() + b.len()];
    let carry = add_signed_product(&mut c, Sign::Positive, a, b, &plan, &mut memory);
    assert_eq!(carry, 0);
    c
}

fn run_sqr(a: &[Word]) -> Vec<Word> {
    let plan = plan(a.len(), a.len(), Op::Sqr).expect("plan expected feasible");
    let layout = memory_requirement(a.len(), a.len(), Op::Sqr).expect("budget");
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut out = vec![0 as Word; 2 * a.len()];
    let carry = square_into_zeroed(&mut out, a, &plan, &mut memory);
    assert_eq!(carry, 0);
    out
}

#[test]
fn test_garner_write_back_matches_scalar() {
    // The lane path of garner_write_back_2 must agree with the scalar
    // garner_two on every residue, including values that exercise the
    // conditional subtract/borrow (r0 >= p1) and lane boundaries.
    let t = 24usize; // three full batches of eight
    let b = 45u32;
    let mut residues = vec![0u64; 2 * t];
    let hard_r0 = [0u64, 1, P0 - 1, P1 - 1, P1, P1 + 1, P0 >> 1, 12_345];
    let hard_r1 = [0u64, 1, P1 - 1, P1 >> 1, 65_535, 2_000_000, 99, 7];
    for i in 0..t {
        residues[i] = fixed_word(i as u64, 0x100) % P0;
        residues[t + i] = fixed_word(i as u64 + 64, 0x200) % P1;
    }
    // Overlay the hard values on the fixed sequence so both the lane
    // boundaries and the adversarial residues are exercised.
    for i in 0..hard_r0.len().min(t) {
        residues[i] = hard_r0[i];
        residues[t + i] = hard_r1[i];
    }
    // sprinkle the hard values back in so both paths see them
    residues[0] = P0 - 1;
    residues[1] = P1; // >= p1: exercises the conditional subtraction
    residues[2] = 0;
    residues[t] = P1 - 1;
    residues[t + 1] = 0;
    residues[t + 2] = P1 - 1;

    // prod buffer large enough for t digits of b bits (t * b < 8 * 64)
    let words = t * b as usize / 64 + 2;
    let mut via_simd = vec![0 as Word; words];
    let mut via_scalar = vec![0 as Word; words];
    write_back(&residues, t, Packing::Two(b), &mut via_simd);
    for k in 0..t {
        let ck = garner_two(residues[k], residues[t + k]);
        let limbs = [ck as u64, (ck >> 64) as u64];
        crate::arch::shift_add::add_shifted_bits(&mut via_scalar, &limbs, k as u64 * b as u64);
    }
    assert_eq!(via_simd, via_scalar);
}

#[test]
fn test_garner_three_congruences() {
    // The three-prime Garner must satisfy ck = r_i (mod p_i) for
    // every prime, stay below 2^150, and agree between random and
    // adversarial residues (values that exercise the conditional
    // subtracts in all three layers).
    let reduce = |limbs: &[u64; 3], m: u64| -> u64 {
        // ck = w0 + w1*2^64 + w2*2^128 (mod m), in u128 pieces
        let t1 = ((1u128 << 64) % u128::from(m)) as u64;
        let t2 = ((u128::from(t1) * u128::from(t1)) % u128::from(m)) as u64;
        let v = u128::from(limbs[0])
            + u128::from(limbs[1]) * u128::from(t1)
            + u128::from(limbs[2]) * u128::from(t2);
        (v % u128::from(m)) as u64
    };
    let hard = [0u64, 1, P0 - 1, P1 - 1, P2 - 1, P2, P2 + 1];
    for i in 0..128u32 {
        let (r0, r1, r2) = if i < 64 {
            let a = hard[(i / 8) as usize % hard.len()];
            let b = hard[(i % 7) as usize];
            let c = hard[((i * 5 + 3) % 7) as usize];
            (a % P0, b % P1, c % P2)
        } else {
            (
                fixed_word(i as u64, 0x301) % P0,
                fixed_word(i as u64, 0x302) % P1,
                fixed_word(i as u64, 0x303) % P2,
            )
        };
        let limbs = garner_three(r0, r1, r2);
        assert!(limbs[2] < 1 << 30, "ck exceeds 150 bits: {limbs:?}");
        assert_eq!(reduce(&limbs, P0), r0 % P0);
        assert_eq!(reduce(&limbs, P1), r1 % P1);
        assert_eq!(reduce(&limbs, P2), r2 % P2);
    }
}

#[test]
fn test_plan_chunked_reference_shapes() {
    // lb = 100 words at b = 45. The mixed-radix length 3*2^7 = 384
    // covers a chunk of (384 - 143 + 1) * 45 / 64 = 170 words (m =
    // 242, t = 384 = len) — the planner picks three 170-word chunks
    // (510 words) plus a 90-word tail over the pure length 512 with
    // its 260-word chunks, scoring fewer butterflies per chunk.
    let p = plan_chunked(600, 100).unwrap();
    assert_eq!(
        (p.packing.bits(), p.m, p.n, p.t, p.len, p.chunk_words),
        (45, 242, 143, 384, 384, 170)
    );
    // la only bounds the chunk count; the plan is identical for any
    // heavily unbalanced total.
    let p2 = plan_chunked(10_000, 100).unwrap();
    assert_eq!(p2.chunk_words, p.chunk_words);
    assert_eq!(p2.len, p.len);
}

fn run_chunked(a: &[Word], b: &[Word]) -> Vec<Word> {
    let plan = plan_chunked(a.len(), b.len()).expect("chunked plan feasible");
    let layout = memory_requirement_chunked_plan(&plan, a.len(), b.len());
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut c = vec![0 as Word; a.len() + b.len()];
    let carry = add_signed_product_chunked(&mut c, Sign::Positive, a, b, &plan, &mut memory);
    assert_eq!(carry, 0);
    c
}

#[test]
fn test_chunked_matches_schoolbook() {
    let shapes: &[(usize, usize)] = &[
        (200, 100),   // exactly one chunk, no tail
        (201, 100),   // one chunk + 1-word tail
        (300, 100),   // one chunk + full-length tail
        (400, 100),   // two chunks, no tail
        (401, 100),   // two chunks + 1-word tail
        (599, 100),   // two chunks + tail just below the short operand
        (600, 100),   // three chunks, no tail
        (601, 100),   // three chunks + tiny tail
        (999, 100),   // tail re-dispatch swaps operands (tail < b)
        (1000, 100),  // ten chunks
        (2000, 100),  // twenty chunks
        (1600, 400),  // two chunks of 800
        (3999, 1333), // ratio ~3:1 near the chunking boundary
    ];
    for (i, &(la, lb)) in shapes.iter().enumerate() {
        let a = pattern_words(la, 0x1234_5678_9abc_def1u64.wrapping_add(i as u64 * 2));
        let b = pattern_words(lb, 0x9abc_def0_1234_5679u64.wrapping_add(i as u64 * 2));
        let got = run_chunked(&a, &b);
        let expected = schoolbook_mul(&a, &b);
        assert_eq!(got, words_from_digits(&expected), "chunked {la}x{lb}");
        // leading-zero high words in the long operand must not matter
        let mut a_padded = a.clone();
        a_padded[la - 1] = 0;
        let got = run_chunked(&a_padded, &b);
        let expected = schoolbook_mul(&a_padded, &b);
        assert_eq!(got, words_from_digits(&expected), "chunked {la}x{lb} padded");
    }
    // all-ones operands stress the coefficient carry chains
    for &(la, lb) in &[(400usize, 100usize), (800, 200)] {
        let a = vec![Word::MAX; la];
        let b = vec![Word::MAX; lb];
        let got = run_chunked(&a, &b);
        assert_eq!(got, words_from_digits(&schoolbook_mul(&a, &b)));
    }
}

#[test]
fn test_chunked_tail_reuses_scratch() {
    // Three full chunks and a 90-word tail. Start at -1 and add
    // (B^600 - 1)(B^100 - 1), then subtract the same product.
    let plan = plan_chunked(600, 100).unwrap();
    assert_eq!(600 % plan.chunk_words, 90);
    let layout = memory_requirement_chunked_plan(&plan, 600, 100);
    assert_eq!(layout, memory_requirement_chunked_plan(&plan, 510, 100));
    let mut alloc = MemoryAllocation::new(layout);
    let a = [Word::MAX; 600];
    let b = [Word::MAX; 100];
    let mut c = [Word::MAX; 700];
    let carry =
        add_signed_product_chunked(&mut c, Sign::Positive, &a, &b, &plan, &mut alloc.memory());
    assert_eq!(carry, 1);
    assert!(c[..100].iter().all(|&w| w == 0));
    assert!(c[100..600].iter().all(|&w| w == Word::MAX));
    assert_eq!(c[600], Word::MAX - 1);
    assert!(c[601..].iter().all(|&w| w == Word::MAX));
    let borrow =
        add_signed_product_chunked(&mut c, Sign::Negative, &a, &b, &plan, &mut alloc.memory());
    assert_eq!(borrow, -1);
    assert_eq!(c, [Word::MAX; 700]);
}

#[test]
fn test_chunked_budget_is_exact() {
    // Allocating exactly the budgeted scratch must succeed for every
    // swept shape, including non-zero tails of every size class.
    for (i, &lb) in [100usize, 200].iter().enumerate() {
        let b = pattern_words(lb, 0x0ff1_cee2_3d4c_5b6b_u64.wrapping_add(i as u64));
        let chunk_words = 2 * lb;
        // tails at chunk boundary -1/0/+1 and at the full length
        for &extra in &[
            0usize,
            chunk_words - 1,
            chunk_words,
            chunk_words + 1,
            lb - 1,
            lb,
        ] {
            let la = 2 * chunk_words + extra;
            let a = pattern_words(
                la,
                0x0ff1_cee2_3d4c_5b6bu64.wrapping_add((i * 16 + (extra % 16)) as u64 * 2),
            );
            let plan = plan_chunked(la, lb).unwrap();
            let layout = memory_requirement_chunked_plan(&plan, la, lb);
            let mut alloc = MemoryAllocation::new(layout);
            let mut memory = alloc.memory();
            let mut c = vec![0 as Word; la + lb];
            let carry =
                add_signed_product_chunked(&mut c, Sign::Positive, &a, &b, &plan, &mut memory);
            assert_eq!(carry, 0);
            assert_eq!(c, words_from_digits(&schoolbook_mul(&a, &b)));
        }
    }
}

#[test]
fn test_plan_chunked_degenerate() {
    // single-chunk degenerate: la just above 2*lb still plans; empty
    // operands do not
    assert!(plan_chunked(201, 100).is_some());
    assert!(plan_chunked(0, 100).is_none());
    assert!(plan_chunked(100, 0).is_none());
}

#[test]
fn test_plan_reference_shapes() {
    // The end-to-end vector shape from the backend spec: two 2-word
    // operands plan to b=45, 3 digits each, 5 coefficients. The
    // mixed-radix length 3*2 = 6 covers t = 5 (the pure length would
    // be 8).
    let p = plan(2, 2, Op::Mul).unwrap();
    assert_eq!((p.packing.bits(), p.m, p.n, p.t, p.len), (45, 3, 3, 5, 6));

    // 65,536-bit operands: b=44, 1490 digits, 2979 coefficients.
    // Mixed length 3*2^10 = 3072 covers t = 2979 (pure: 4096).
    let p = plan(1024, 1024, Op::Mul).unwrap();
    assert_eq!((p.packing.bits(), p.m, p.n, p.t, p.len), (44, 1490, 1490, 2979, 3072));

    // 179,200-bit operands: b=44 (feasible with ~1% headroom). t =
    // 8145 needs more than 3*2^11 = 6144, so the pure length 8192 wins.
    let p = plan(2800, 2800, Op::Mul).unwrap();
    assert_eq!((p.packing.bits(), p.m, p.n, p.t, p.len), (44, 4073, 4073, 8145, 8192));

    // Squares share the shape.
    let ps = plan(1024, 1024, Op::Sqr).unwrap();
    assert_eq!((ps.packing.bits(), ps.m, ps.n, ps.t, ps.len), (44, 1490, 1490, 2979, 3072));

    // Unbalanced within the 1:3 band.
    let p = plan(300, 120, Op::Mul).unwrap();
    assert_eq!(p.m, (300 * 64 + 44) / 45);
    assert_eq!(p.n, (120 * 64 + 44) / 45);
    assert_eq!(p.t, p.m + p.n - 1);
}

#[test]
fn test_plan_rejections() {
    assert!(plan(0, 5, Op::Mul).is_none());
    assert!(plan(5, 0, Op::Mul).is_none());
    // Beyond the 2^32-point cap: ~2e9 words each would need ~5.7e9
    // coefficients at the widest width. Pure arithmetic, no allocation.
    assert!(plan(2_000_000_000, 2_000_000_000, Op::Mul).is_none());
}

#[test]
fn test_garner_two_boundaries() {
    let p0 = u128::from(P0);
    let p1 = u128::from(P1);
    let capacity = p0 * p1;
    // value 0
    assert_eq!(garner_two(0, 0), 0);
    // value P - 1
    assert_eq!(garner_two(P0 - 1, P1 - 1), capacity - 1);
    // value p0: r0 = 0, r1 = p0 mod p1
    assert_eq!(garner_two(0, (p0 % p1) as u64), p0);
    // value p1: r0 = p1 mod p0, r1 = 0
    assert_eq!(garner_two((p1 % p0) as u64, 0), p1);
    // fixed residues satisfy both congruences and stay below P
    for i in 0..64u64 {
        let r0 = fixed_word(i, 0x401) % P0;
        let r1 = fixed_word(i + 64, 0x402) % P1;
        let v = garner_two(r0, r1);
        assert!(v < capacity);
        assert_eq!(v % u128::from(P0), u128::from(r0));
        assert_eq!(v % u128::from(P1), u128::from(r1));
    }
}

#[test]
fn test_end_to_end_reference_vector() {
    // (2^128 - 1)^2 from two all-ones operands: covers cross-word digit
    // splitting, both CRT lanes, carry between coefficients and the
    // zero padding of the top of the product.
    let a = [Word::MAX, Word::MAX];
    let expected: [u128; 4] = [1, 0, 0xffff_ffff_ffff_fffe, 0xffff_ffff_ffff_ffff];
    let expected_words: Vec<Word> = expected.iter().map(|&d| d as u64).collect();
    assert_eq!(words_from_digits(&schoolbook_sqr(&a)), expected_words);

    let got = run_mul(&a, &a);
    assert_eq!(got, expected_words);
    let got = run_sqr(&a);
    assert_eq!(got, expected_words);
}

#[test]
fn test_forced_mul_matches_schoolbook() {
    let sizes: &[(usize, usize)] = &[
        (1, 1),
        (1, 2),
        (2, 2),
        (2, 3),
        (3, 3),
        (1, 5),
        (5, 1),
        (2, 5),
        (5, 5),
        (3, 8),
        (8, 8),
        (5, 12),
        (12, 12),
    ];
    for (i, &(la, lb)) in sizes.iter().enumerate() {
        let a = pattern_words(la, 0x0f1e_2d3c_4b5a_6979u64.wrapping_add(i as u64 * 2));
        let b = pattern_words(lb, 0x6978_4b5a_2d3c_0f1eu64.wrapping_add(i as u64 * 2));
        let got = run_mul(&a, &b);
        let expected = schoolbook_mul(&a, &b);
        assert_eq!(got, words_from_digits(&expected), "mul {la}x{lb}");
    }
}

#[test]
fn test_forced_sqr_matches_schoolbook() {
    for (i, &len) in [1usize, 2, 3, 4, 5, 8, 11, 16].iter().enumerate() {
        let a = pattern_words(len, 0x0102_0304_0506_0709u64.wrapping_add(i as u64 * 2));
        let got = run_sqr(&a);
        let expected = schoolbook_sqr(&a);
        assert_eq!(got, words_from_digits(&expected), "sqr {len}");
    }
}

#[test]
fn test_forced_all_ones_and_zero_operands() {
    // all-ones words stress the coefficient carry chains
    for &len in &[2usize, 3, 5] {
        let a = vec![Word::MAX; len];
        let got = run_mul(&a, &a);
        assert_eq!(got, words_from_digits(&schoolbook_mul(&a, &a)));
        let got = run_sqr(&a);
        assert_eq!(got, words_from_digits(&schoolbook_sqr(&a)));
    }

    // zero operand: c keeps its value, carry is zero
    let plan = plan(2, 2, Op::Mul).unwrap();
    let layout = memory_requirement(2, 2, Op::Mul).unwrap();
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut c = vec![1 as Word, 2, 3, 4];
    let carry = add_signed_product(&mut c, Sign::Positive, &[0, 0], &[7, 9], &plan, &mut memory);
    assert_eq!(carry, 0);
    assert_eq!(c, vec![1 as Word, 2, 3, 4]);

    // negative sign: c -= a * b from a zeroed buffer wraps, and the
    // borrow out of the 4-word buffer is returned as -1
    let a = [0x0123_4567_89ab_cdef as Word, 0xfedc_ba98_7654_3211 as Word];
    let b = [0x5a5a_5a5a_5a5a_5a5a as Word, 0xa5a5_a5a5_a5a5_a5a5 as Word];
    let mut c = vec![0 as Word; 4];
    let borrow = add_signed_product(&mut c, Sign::Negative, &a, &b, &plan, &mut memory);
    assert_eq!(borrow, -1);
    let prod = schoolbook_mul(&a, &b);
    let mut expected = [0u64; 4];
    let mut out_borrow = 0u64;
    for k in 0..4 {
        let (w1, b1) = 0u64.overflowing_sub(prod[k] as u64);
        let (w2, b2) = w1.overflowing_sub(out_borrow);
        expected[k] = w2;
        out_borrow = u64::from(b1 | b2);
    }
    assert_eq!(c, expected);
}

#[test]
fn test_budget_is_exact_for_sweep() {
    // Allocating exactly the budgeted scratch must succeed for every
    // swept shape: `allocate_slice_fill` panics on any under-budget.
    for (i, &len) in [1usize, 2, 3, 4, 7, 8, 15, 16, 32, 64].iter().enumerate() {
        let a = pattern_words(len, 0x7654_3210_fedc_ba99u64.wrapping_add(i as u64 * 2));
        for op in [Op::Mul, Op::Sqr] {
            let plan = plan(len, len, op).unwrap();
            let layout = memory_requirement(len, len, op).unwrap();
            let mut alloc = MemoryAllocation::new(layout);
            let mut memory = alloc.memory();
            let mut c = vec![0 as Word; 2 * len];
            match op {
                Op::Mul => {
                    let carry =
                        add_signed_product(&mut c, Sign::Positive, &a, &a, &plan, &mut memory);
                    assert_eq!(carry, 0);
                }
                Op::Sqr => {
                    let carry = square_into_zeroed(&mut c, &a, &plan, &mut memory);
                    assert_eq!(carry, 0);
                }
            }
            assert_eq!(c, words_from_digits(&schoolbook_mul(&a, &a)));
        }
    }
    // a couple of unbalanced shapes too
    for (i, &(la, lb)) in [(1usize, 3usize), (3, 1), (2, 6)].iter().enumerate() {
        let a = pattern_words(la, 0x7654_3210_fedc_baa1u64.wrapping_add(i as u64 * 2));
        let b = pattern_words(lb, 0x7654_3210_fedc_baa2u64.wrapping_add(i as u64 * 2));
        let plan = plan(la, lb, Op::Mul).unwrap();
        let layout = memory_requirement(la, lb, Op::Mul).unwrap();
        let mut alloc = MemoryAllocation::new(layout);
        let mut memory = alloc.memory();
        let mut c = vec![0 as Word; la + lb];
        let carry = add_signed_product(&mut c, Sign::Positive, &a, &b, &plan, &mut memory);
        assert_eq!(carry, 0);
        assert_eq!(c, words_from_digits(&schoolbook_mul(&a, &b)));
    }
}

#[test]
fn test_whole_word_fallback_envelope() {
    // Layout only. This reaches the transform length limit without
    // allocating the operands or the scratch.
    let n = 1usize << 31;
    let plan = plan_four_prime(n, n, Op::Mul).unwrap();
    assert_eq!((plan.packing.primes(), plan.packing.bits()), (4, 64));
    assert!(
        memory_requirement_plan(&plan, 2 * n).size() <= memory_requirement_envelope(2 * n).size()
    );
}

#[test]
fn test_envelope_covers_exact_budget() {
    // The envelope must dominate the exact budget of every shape within
    // its cap (dispatch may route any of them to this backend).
    for &cap in &[2usize, 3, 8, 64, 1000, 4096] {
        let envelope = memory_requirement_envelope(cap);
        for &la in &[1usize, 2, cap / 2, cap] {
            let lb = cap - la;
            if lb == 0 {
                continue;
            }
            if let Some(exact) = memory_requirement(la, lb, Op::Mul) {
                assert!(
                    exact.size() <= envelope.size(),
                    "exact {exact:?} > envelope {envelope:?} at cap {cap}"
                );
            }
        }
    }
}

#[test]
fn test_chunked_envelope_covers_exact_budget() {
    // The chunked envelope must dominate the exact budget of every
    // shape within its caps — division and GCD recursions route through
    // envelopes without knowing the operand lengths. The sweep covers
    // every candidate class the planner can pick (capacity chunks with
    // large tails, aligned no-tail chunkings, near-boundary shapes).
    for &(lb, la) in &[
        (100usize, 300),
        (100, 600),
        (100, 1_001),
        (100, 5_000),
        (200, 2_000),
        (333, 3_999),
        (1_000, 3_000),
        (1_000, 4_000),
        (8_000, 48_000),
        (8_000, 80_000),
    ] {
        let plan = plan_chunked(la, lb).expect("chunked plan feasible");
        let exact = memory_requirement_chunked_plan(&plan, la, lb);
        let env = memory_requirement_chunked_envelope(lb);
        assert!(
            exact.size() <= env.size(),
            "exact {exact:?} > chunked envelope {env:?} at {la}x{lb} (chunk {})",
            plan.chunk_words
        );
    }
}

/// The two envelopes must dominate the eight-prime plans' exact budgets
/// as they do the two-prime ones: a routed shape is budgeted through
/// `candidate` at the top level, but division and GCD recursions reach
/// the same shapes through envelopes. Fixed shapes around the short
/// side's length cliffs, where the eight-prime plan's chunk capacity
/// (`3 * len` words) exceeds the two-prime bound the envelope was
/// originally sized for.
#[test]
fn test_eight_prime_envelope_covers_exact_budget() {
    for &lb in &[
        1usize, 2, 3, 5, 7, 13, 50, 100, 266, 267, 300, 410, 411, 512, 683, 684, 800, 1_000, 1_365,
        1_366, 2_000, 4_096, 5_000, 8_192, 10_000, 16_384, 20_000,
    ] {
        for &la in &[lb, lb + 1, 2 * lb, 3 * lb - 1] {
            if let Some(plan) = plan_eight_prime(la, lb, Op::Mul) {
                let exact = memory_requirement_plan(&plan, la + lb);
                let env = memory_requirement_envelope(la + lb);
                assert!(
                    exact.size() <= env.size(),
                    "balanced: exact {exact:?} > envelope {env:?} at {la}x{lb} (L {})",
                    plan.len
                );
            }
        }
        for &la in &[
            3 * lb,
            3 * lb + 1,
            4 * lb,
            5 * lb,
            6 * lb + 7,
            7 * lb,
            9 * lb + 3,
            12 * lb,
            17 * lb + 1,
            25 * lb,
            40 * lb + 13,
        ] {
            if let Some(plan) = plan_chunked_8(la, lb) {
                let exact = memory_requirement_chunked_plan(&plan, la, lb);
                let env = memory_requirement_chunked_envelope(lb);
                assert!(
                    exact.size() <= env.size(),
                    "chunked: exact {exact:?} > envelope {env:?} at {la}x{lb} (W {}, L {})",
                    plan.chunk_words,
                    plan.len
                );
            }
        }
    }
    // The sweep reached both planners' whole-divisor plans and the
    // eight-prime plans at the tiny caps the tuning feature can route.
    assert!(plan_chunked_8(120, 40).is_some());
    assert!(plan_chunked_8(3 * 410, 410).is_some());
    assert!(plan_eight_prime(2, 1, Op::Mul).is_some());
}
