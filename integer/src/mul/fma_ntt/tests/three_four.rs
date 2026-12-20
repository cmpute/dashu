use super::*;

fn run_mul_3p(a: &[Word], b: &[Word]) -> Vec<Word> {
    let plan = plan_three_prime(a.len(), b.len(), Op::Mul).expect("3-prime plan feasible");
    let layout = memory_requirement_plan(&plan, a.len() + b.len());
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut c = vec![0 as Word; a.len() + b.len()];
    let carry = add_signed_product(&mut c, Sign::Positive, a, b, &plan, &mut memory);
    assert_eq!(carry, 0);
    c
}

fn run_sqr_3p(a: &[Word]) -> Vec<Word> {
    let plan = plan_three_prime(a.len(), a.len(), Op::Sqr).expect("3-prime plan feasible");
    let layout = memory_requirement_plan(&plan, 2 * a.len());
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut out = vec![0 as Word; 2 * a.len()];
    let carry = square_into_zeroed(&mut out, a, &plan, &mut memory);
    assert_eq!(carry, 0);
    out
}

#[test]
fn test_plan_three_prime_shapes() {
    // Whole-word digits: digit counts equal word counts, len is the pure
    // power of two covering t = m + n - 1.
    let p = plan_three_prime(2, 2, Op::Mul).unwrap();
    assert_eq!(
        (p.packing.bits(), p.m, p.n, p.t, p.len, p.packing.primes()),
        (64, 2, 2, 3, 4, 3)
    );

    // Just below / above the len-32768 boundary (t = 2n - 1): past
    // it the mixed length 3 * 2^14 = 49152 covers t with a far
    // better fill than the doubled power of two.
    let p = plan_three_prime(16_384, 16_384, Op::Mul).unwrap();
    assert_eq!((p.t, p.len), (32_767, 32_768));
    let p = plan_three_prime(16_385, 16_385, Op::Mul).unwrap();
    assert_eq!((p.t, p.len), (32_769, 49_152));

    // Zero operands plan to nothing.
    assert!(plan_three_prime(0, 5, Op::Mul).is_none());
    assert!(plan_three_prime(5, 0, Op::Mul).is_none());

    // Capacity: the smaller side may not exceed
    // (P0*P1*P2 - 1) / (2^64 - 1)^2 words, and the bound must be sane:
    // the coefficient products of a `bound x bound`-shaped multiply
    // stay below the 150-bit capacity, one more word breaks it.
    let bound = three_prime_coeff_bound();
    assert!(bound > 1 << 21, "unexpectedly small 3-prime bound: {bound}");
    assert!(bound < 1 << 23);
    assert!(plan_three_prime(10, bound as usize, Op::Mul).is_some());
    assert!(plan_three_prime(bound as usize, bound as usize, Op::Mul).is_some());
    assert!(plan_three_prime(bound as usize + 1, bound as usize + 1, Op::Mul).is_none());
}

fn run_mul_4p(a: &[Word], b: &[Word]) -> Vec<Word> {
    let plan = plan_four_prime(a.len(), b.len(), Op::Mul).expect("4-prime plan feasible");
    let layout = memory_requirement_plan(&plan, a.len() + b.len());
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut c = vec![0 as Word; a.len() + b.len()];
    let carry = add_signed_product(&mut c, Sign::Positive, a, b, &plan, &mut memory);
    assert_eq!(carry, 0);
    c
}

#[test]
fn test_plan_four_prime_shapes() {
    // 92-bit digits: digit counts at ceil(words * 64 / 92), lengths
    // from the mixed lattice {2^j} ∪ {3·2^j} (every prime carries an
    // order-3 root), k = 4.
    let p = plan_four_prime(2, 2, Op::Mul).unwrap();
    assert_eq!((p.packing.bits(), p.packing.primes(), p.len), (92, 4, 4));
    let p = plan_four_prime(1000, 1000, Op::Mul).unwrap();
    assert_eq!((p.packing.bits(), p.packing.primes(), p.m, p.n), (92, 4, 696, 696));
    assert_eq!(p.t, 1391);
    assert_eq!(p.len, 1536); // 3 * 512: mixed length under 2048
                             // The 92-bit width caps the smaller operand at 65454 digits
                             // (94090 words); one word more narrows the packing to whole
                             // 64-bit words, whose capacity (t < 2^72) covers every
                             // allocatable shape — the ceiling is `MAX_LEN_POINTS` instead.
    let words_max = (u128::from(four_prime_digit_bound(92)) * 92 / 64) as usize;
    let p = plan_four_prime(words_max, words_max, Op::Mul).unwrap();
    assert_eq!(p.packing.bits(), 92, "the bound's word count keeps the 92-bit width");
    let p = plan_four_prime(words_max + 1, words_max + 1, Op::Mul).unwrap();
    assert_eq!(p.packing.bits(), 64, "one word more narrows to whole-word digits");
    // Past `MAX_LEN_POINTS` (t = m + n - 1 over ~2^31-word operands)
    // no plan exists; the alternative there is the Toom-4 ladder.
    assert!(plan_four_prime(1 << 33, 1 << 33, Op::Mul).is_none());
    // Zero operands plan to nothing.
    assert!(plan_four_prime(0, 5, Op::Mul).is_none());
    assert!(plan_four_prime(5, 0, Op::Mul).is_none());
}

#[test]
fn test_four_prime_coeff_bound() {
    // The per-width bound must equal the safe floor(C / 2^(2b)), a
    // shade under the exact floor((C - 1) / (2^92 - 1)^2); verified in
    // u128 limb arithmetic: B * d <= C - 1 < (B + 1) * d with
    // d = (2^92 - 1)^2 = 2^184 - 2^93 + 1, four limbs.
    let b92 = four_prime_digit_bound(92);
    let d = mul_limbs(&[u64::MAX, (1u64 << 28) - 1], &[u64::MAX, (1u64 << 28) - 1]);
    // C = P0 * P1 * P2 * P3, built by repeated limbs-times-prime (the
    // same region pattern as `reconstruct4`).
    let p01 = u128::from(P0) * u128::from(P1);
    let m0 = u128::from(p01 as u64) * u128::from(P2);
    let m1w = (m0 >> 64) + u128::from((p01 >> 64) as u64) * u128::from(P2);
    let l = [m0 as u64, m1w as u64, (m1w >> 64) as u64];
    let r0v = u128::from(l[0]) * u128::from(P3);
    let r1v = u128::from(l[1]) * u128::from(P3) + (r0v >> 64);
    let r2v = u128::from(l[2]) * u128::from(P3) + (r1v >> 64);
    let c_limbs = [r0v as u64, r1v as u64, r2v as u64, (r2v >> 64) as u64];
    let c_minus_1 = sub_one(c_limbs);
    // B * d, four limbs (B < 2^16, d spans three limbs, d[3] = 0).
    let p0 = u128::from(b92) * u128::from(d[0]);
    let p1 = u128::from(b92) * u128::from(d[1]);
    let p2 = u128::from(b92) * u128::from(d[2]);
    let r1 = (p0 >> 64) + p1;
    let r2 = (r1 >> 64) + p2;
    let bd = [p0 as u64, r1 as u64, r2 as u64, (r2 >> 64) as u64];
    // compare limb-wise
    let ge = |a: &[u64], b: &[u64]| -> bool {
        for i in (0..a.len().max(b.len())).rev() {
            let av = a.get(i).copied().unwrap_or(0);
            let bv = b.get(i).copied().unwrap_or(0);
            if av != bv {
                return av > bv;
            }
            if av > 0 || bv > 0 {
                // keep scanning
            }
        }
        true // equal
    };
    assert!(ge(&c_minus_1, &bd), "B * d <= C - 1 must hold");
    // (B + 1) * d = bd + d, four-limb addition.
    let mut bd1 = [0u64; 4];
    let mut carry = 0u128;
    for i in 0..4 {
        let s = u128::from(bd[i]) + u128::from(d[i]) + carry;
        bd1[i] = s as u64;
        carry = s >> 64;
    }
    assert!(ge(&bd1, &c_minus_1), "(B + 1) * d > C - 1 must hold");
}

/// (2-limb × 2-limb) product into four limbs.
fn mul_limbs(a: &[u64; 2], b: &[u64; 2]) -> [u64; 4] {
    let mut out = [0u64; 4];
    for i in 0..2 {
        let mut carry = 0u128;
        for j in 0..2 {
            let t = u128::from(a[i]) * u128::from(b[j]) + u128::from(out[i + j]) + carry;
            out[i + j] = t as u64;
            carry = t >> 64;
        }
        out[i + 2] = carry as u64;
    }
    out
}

/// Subtract one from a little-endian limb slice (the value is > 0).
fn sub_one(mut v: [u64; 4]) -> [u64; 4] {
    for limb in v.iter_mut() {
        if *limb > 0 {
            *limb -= 1;
            break;
        }
        *limb = u64::MAX;
    }
    v
}

#[test]
fn test_four_prime_fallback_width_pipeline() {
    // The b = 64 capacity fallback only triggers past the 92-bit
    // capacity; run its pipeline directly against the schoolbook at
    // shapes small enough for a fast reference.
    for &(la, lb) in &[
        (8usize, 8),
        (8, 17),
        (17, 17),
        (23, 17),
        (40, 17),
        (23, 40),
        (40, 40),
        (64, 64),
        (100, 37),
    ] {
        let plan = Plan {
            packing: Packing::Four64,
            m: la,
            n: lb,
            t: la + lb - 1,
            len: (la + lb - 1).max(2).next_power_of_two(),
            op: Op::Mul,
        };
        let a = pattern_words(la, 0x4b1d_5eaf_0000_0001u64);
        let bw = pattern_words(lb, 0x4b1d_5eaf_0000_0002u64);
        let layout = memory_requirement_plan(&plan, la + lb);
        let mut alloc = MemoryAllocation::new(layout);
        let mut memory = alloc.memory();
        let mut got = vec![0 as Word; la + lb];
        let carry = add_signed_product(&mut got, Sign::Positive, &a, &bw, &plan, &mut memory);
        assert_eq!(carry, 0, "4p b=64 {la}x{lb}");
        let expected = schoolbook_mul(&a, &bw);
        assert_eq!(got, words_from_digits(&expected), "4p b=64 {la}x{lb}");
    }
}

#[test]
fn test_four_prime_matches_schoolbook() {
    // Length-boundary shapes, unbalanced shapes, and the lane-batch
    // boundary; all far below the 92-bit capacity.
    let shapes: &[(usize, usize)] = &[
        (1, 1),
        (2, 2),
        (3, 5),
        (16, 16),   // t = 21, len 32
        (17, 17),   // t = 22, len 32
        (64, 64),   // t = 91, len 128
        (100, 37),  // unbalanced within one transform
        (256, 129), // t = 268, len 512
        (300, 300),
        (1000, 700),
    ];
    for (i, &(la, lb)) in shapes.iter().enumerate() {
        let a = pattern_words(la, 0x5678_9abc_def0_1235u64.wrapping_add(i as u64 * 2));
        let b = pattern_words(lb, 0x1234_5678_9abc_def1u64.wrapping_add(i as u64 * 2));
        let got = run_mul_4p(&a, &b);
        let expected = schoolbook_mul(&a, &b);
        assert_eq!(got, words_from_digits(&expected), "4p mul {la}x{lb}");
        // leading-zero high words must not matter
        let mut a_padded = a.clone();
        a_padded[la - 1] = 0;
        let got = run_mul_4p(&a_padded, &b);
        let expected = schoolbook_mul(&a_padded, &b);
        assert_eq!(got, words_from_digits(&expected), "4p mul {la}x{lb} padded");
    }
}

#[test]
fn test_three_prime_matches_schoolbook() {
    // Length-boundary shapes (t just under/over several powers of two),
    // unbalanced shapes, and sizes where the lane count forces batches.
    let shapes: &[(usize, usize)] = &[
        (1, 1),
        (2, 2),
        (3, 5),
        (16, 16),   // t = 31, len 32
        (17, 17),   // t = 33, len 64
        (64, 64),   // t = 127, len 128
        (100, 37),  // unbalanced within one transform
        (256, 129), // t = 384, len 512
        (300, 300),
        (1000, 700),
    ];
    for (i, &(la, lb)) in shapes.iter().enumerate() {
        let a = pattern_words(la, 0x1234_5678_9abc_def1u64.wrapping_add(i as u64 * 2));
        let b = pattern_words(lb, 0x9abc_def0_1234_5679u64.wrapping_add(i as u64 * 2));
        let got = run_mul_3p(&a, &b);
        let expected = schoolbook_mul(&a, &b);
        assert_eq!(got, words_from_digits(&expected), "3p mul {la}x{lb}");
        // leading-zero high words must not matter
        let mut a_padded = a.clone();
        a_padded[la - 1] = 0;
        let got = run_mul_3p(&a_padded, &b);
        let expected = schoolbook_mul(&a_padded, &b);
        assert_eq!(got, words_from_digits(&expected), "3p mul {la}x{lb} padded");
    }
    // all-ones operands stress the coefficient carry chains (the top
    // convolution coefficient stays a single product, the middle ones
    // overflow 128 bits into the three-limb write-back)
    for &(la, lb) in &[(64usize, 64usize), (100, 35), (130, 130)] {
        let a = vec![Word::MAX; la];
        let b = vec![Word::MAX; lb];
        let got = run_mul_3p(&a, &b);
        assert_eq!(got, words_from_digits(&schoolbook_mul(&a, &b)));
    }
    // squaring
    for (i, &n) in [1usize, 16, 17, 100, 257].iter().enumerate() {
        let a = pattern_words(n, 0x1234_5678_9abc_def3u64.wrapping_add(i as u64 * 2));
        let got = run_sqr_3p(&a);
        assert_eq!(got, words_from_digits(&schoolbook_sqr(&a)), "3p sqr {n}");
    }
    let ones = vec![Word::MAX; 70];
    assert_eq!(run_sqr_3p(&ones), words_from_digits(&schoolbook_sqr(&ones)));
}

/// `pack92`/`pack64` must emit canonical residues for every word:
/// the low 50 bits of a 92-bit slice can already reach `p`, and the
/// folded combinations can land in `[p, 2p)` — one conditional
/// subtraction past the pre-reduced parts has to suffice. The first
/// case per field is the deterministic counterexample of the old
/// single-subtraction form (high half `p / d`, low half `2^50 - 1`).
#[test]
fn test_pack92_pack64_canonical() {
    for field in [Field::P0, Field::P1, Field::P2, Field::P3] {
        let p = field.modulus_u64();
        let d = (1u64 << 50) - p;
        let a = p / d;
        let lo = (1u64 << 50) - 1;
        // digit 0 = a * 2^50 + lo, spread over two words
        let words = vec![lo | ((a & ((1 << 14) - 1)) << 50), a >> 14];
        let mut out = [0.0f64; 4];
        pack_operand(&mut out, &words, Packing::Four92, field);
        let want = ((u128::from(a) << 50 | u128::from(lo)) % u128::from(p)) as f64;
        assert_eq!(out[0], want, "pack92 counterexample high={a}");
        assert!(out[0] < p as f64);

        // fixed full-slice cases against the per-digit oracle
        // (a * d + b0) mod p with the u128 intermediate the
        // implementation itself uses.
        let mut cases = vec![
            [0u64, 0, 0],
            [u64::MAX, u64::MAX, u64::MAX],
            [1, 0, 0],
            [0, 1, 0],
            [0, 0, 1],
            [(1 << 50) - 1, (1 << 50) - 1, (1 << 50) - 1],
            [1 << 63, 1 << 32, 1 << 49],
        ];
        for step in 0..32u64 {
            cases.push([
                fixed_word(step, 0x501),
                fixed_word(step + 32, 0x502),
                fixed_word(step + 64, 0x503),
            ]);
        }
        for &[w0, w1, w2] in &cases {
            let words = vec![w0, w1, w2];
            pack_operand(&mut out, &words, Packing::Four92, field);
            for (i, &r) in out.iter().enumerate().take(2) {
                // digit i covers bits [92i, 92i + 92) — both digits
                // are complete within the three words
                let digit = if i == 0 {
                    (u128::from(w0) | (u128::from(w1) << 64)) & ((1u128 << 92) - 1)
                } else {
                    ((u128::from(w0) | (u128::from(w1) << 64)) >> 92)
                        | ((u128::from(w2) & ((1u128 << 56) - 1)) << 36)
                };
                let a = (digit >> 50) as u64;
                let mut b0 = (digit & ((1u128 << 50) - 1)) as u64;
                if b0 >= p {
                    b0 -= p;
                }
                let want =
                    ((u128::from(a) * u128::from(d) % u128::from(p)) + u128::from(b0)) as u64;
                let want = if want >= p { want - p } else { want };
                assert_eq!(r, want as f64, "pack92 digit {i}");
                assert!(r < p as f64);
            }
        }

        // pack64 corners: u64::MAX and values straddling p
        for &x in &[
            u64::MAX,
            (1 << 50) - 1,
            1 << 50,
            p - 1,
            p,
            p + 1,
            u64::MAX - 1,
            13 * (1 << 32),
            (1 << 63) + (1 << 49),
        ] {
            let mut out64 = [0.0f64; 1];
            pack_operand(&mut out64, &[x], Packing::Three64, field);
            assert_eq!(out64[0], (x % p) as f64, "pack64 x={x:#x}");
            assert!(out64[0] < p as f64);
        }
    }
}

#[test]
fn test_three_prime_matches_default_dispatch() {
    // Shapes past the two-prime capacity (short side over ~10.7K words):
    // the forced three-prime path must agree bitwise with whatever the
    // default dispatch runs there. Balanced and chunked-band shapes
    // both covered.
    let shapes: &[(usize, usize)] = &[
        (12_000, 12_000),
        (13_001, 13_001), // t = 26001, len 32768
        (16_384, 16_384), // t = 32767, len 32768 (full transform)
        (16_385, 16_385), // t = 32769, len 65536
        (49_152, 16_384), // 3:1 band past 2-prime reach (a >= b)
        (37_500, 12_500), // 3:1, chunked on the default side
    ];
    for (i, &(la, lb)) in shapes.iter().enumerate() {
        debug_assert!(la >= lb);
        let a = pattern_words(la, 0xfeed_beef_face_c0dfu64.wrapping_add(i as u64 * 2));
        let b = pattern_words(lb, 0xface_c0de_feed_beefu64.wrapping_add(i as u64 * 2));
        let got = run_mul_3p(&a, &b);
        let mut alloc = MemoryAllocation::new(crate::mul::memory_chain_budget(la, lb));
        let mut mem = alloc.memory();
        let mut expected = vec![0 as Word; la + lb];
        let carry = crate::mul::add_signed_mul(&mut expected, Sign::Positive, &a, &b, &mut mem);
        assert_eq!(carry, 0);
        assert_eq!(got, expected, "3p vs default {la}x{lb}");
    }
}
