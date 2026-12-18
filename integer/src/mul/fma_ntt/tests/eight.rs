use super::*;

fn run_mul_8p(a: &[Word], b: &[Word]) -> Vec<Word> {
    let plan = plan_eight_prime(a.len(), b.len(), Op::Mul).expect("8-prime plan feasible");
    let layout = memory_requirement_plan(&plan, a.len() + b.len());
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut c = vec![0 as Word; a.len() + b.len()];
    let carry = add_signed_product(&mut c, Sign::Positive, a, b, &plan, &mut memory);
    assert_eq!(carry, 0);
    c
}

/// Forced eight-prime multiplication against schoolbook: small and
/// boundary shapes (every `t % 8` remainder rides the scalar CRT
/// tail), unbalanced shapes, all-ones operands, and leading-zero
/// high words.
#[test]
fn test_eight_prime_matches_schoolbook() {
    let mut state = 0x8bad_f00d_5eed_c0deu64;
    let shapes: &[(usize, usize)] = &[
        (1, 1),
        (2, 2),
        (3, 5),
        (6, 6),   // digit boundary: m = n = 2, t = 3
        (7, 7),   // m = n = 3 (partial top digit)
        (16, 16), // t = 10
        (31, 17), // unbalanced within one transform
        (64, 64),
        (100, 37),
        (256, 129),
        (300, 300),
        (1000, 700),
    ];
    for &(la, lb) in shapes {
        let a = random_words(la, &mut state);
        let b = random_words(lb, &mut state);
        let got = run_mul_8p(&a, &b);
        let expected = schoolbook_mul(&a, &b);
        assert_eq!(got, words_from_digits(&expected), "8p mul {la}x{lb}");
        // leading-zero high words must not matter
        let mut a_padded = a.clone();
        a_padded[la - 1] = 0;
        let got = run_mul_8p(&a_padded, &b);
        let expected = schoolbook_mul(&a_padded, &b);
        assert_eq!(got, words_from_digits(&expected), "8p mul {la}x{lb} padded");
    }
    // all-ones operands stress the coefficient carry chains
    for &(la, lb) in &[(6usize, 6usize), (16, 16), (70, 35)] {
        let a = vec![Word::MAX; la];
        let b = vec![Word::MAX; lb];
        let got = run_mul_8p(&a, &b);
        assert_eq!(got, words_from_digits(&schoolbook_mul(&a, &b)), "8p ones {la}x{lb}");
    }
    // A dense sweep over the small shapes: every `len % 3` (partial
    // top digits), every pack-group boundary (`len % 24`), every
    // product length against the `3 * t` commit boundary (`prod.len()`
    // runs from `3t - 1` to `3t + 3`, i.e. every flush width and the
    // straddling coefficient), and the `t % 8` remainders of the
    // export's lane tail — random and all-ones operands both.
    for la in 1..=76usize {
        for lb in [1usize, 2, 3, 4, 5, 8, 13, 21, la] {
            let a = random_words(la, &mut state);
            let b = random_words(lb, &mut state);
            let got = run_mul_8p(&a, &b);
            assert_eq!(got, words_from_digits(&schoolbook_mul(&a, &b)), "8p mul {la}x{lb}");
            let ones_a = vec![Word::MAX; la];
            let ones_b = vec![Word::MAX; lb];
            let got = run_mul_8p(&ones_a, &ones_b);
            assert_eq!(
                got,
                words_from_digits(&schoolbook_mul(&ones_a, &ones_b)),
                "8p ones {la}x{lb}"
            );
        }
    }
    // Larger shapes: pack-group tails inside long operands, every
    // transform family, and unbalanced pairs.
    for &(la, lb) in &[
        (125usize, 125usize),
        (191, 500),
        (1200, 3001),
        (3001, 1200),
        (2048, 2047),
        (4095, 4096),
    ] {
        let a = random_words(la, &mut state);
        let b = random_words(lb, &mut state);
        let got = run_mul_8p(&a, &b);
        assert_eq!(got, words_from_digits(&schoolbook_mul(&a, &b)), "8p mul {la}x{lb}");
    }
}

/// `base^e mod p` by square-and-multiply (u128 intermediates): the
/// exact-integer oracle for `pack192`'s fold constants.
fn pow_mod(mut base: u64, mut e: u64, p: u64) -> u64 {
    let mut acc: u128 = 1;
    base %= p;
    while e > 0 {
        if e & 1 == 1 {
            acc = acc * u128::from(base) % u128::from(p);
        }
        base = (u128::from(base) * u128::from(base) % u128::from(p)) as u64;
        e >>= 1;
    }
    acc as u64
}

/// Exact-integer oracle for `pack192`: every 192-bit digit's residue
/// from its four 48-bit halves and `pow_mod` fold constants.
fn pack192_reference(src: &[Word], p: u64) -> Vec<u64> {
    let mask48 = (1u64 << 48) - 1;
    let folds: Vec<u64> = (1..=3).map(|j| pow_mod(1 << 48, j, p)).collect();
    (0..(src.len() + 2) / 3)
        .map(|i| {
            let w = |k: usize| -> u64 { src.get(3 * i + k).copied().unwrap_or(0) };
            let (x0, x1, x2) = (w(0), w(1), w(2));
            let mut acc = u128::from(x0 & mask48);
            for (j, &d) in [
                (x0 >> 48) | ((x1 << 16) & mask48),
                (x1 >> 32) | ((x2 << 32) & mask48),
                x2 >> 16,
            ]
            .iter()
            .enumerate()
            {
                acc = (acc + u128::from(d) * u128::from(folds[j])) % u128::from(p);
            }
            acc as u64
        })
        .collect()
}

/// The lane form of `pack192` must be bit-exact against the integer
/// oracle on every prime — across the eight-digit group boundary
/// (`len % 24`), the partial top digit (`len % 3`) and all-ones words
/// (every half at its maximum) — with the fold constants themselves
/// pinned against independently computed values.
#[test]
fn test_pack192_matches_reference() {
    // `2^(48j) mod p` for j = 2, 3 on the eight primes, in field
    // order: 2^96 and 2^144 mod p.
    const R2: [u64; 8] = [
        585_383_372_741_624,
        824_551_310_777_318,
        211_089_048_468_480,
        162_699_748_458_827,
        11_919_013_061_147,
        424_982_364_916_553,
        703_600_640_500_219,
        199_552_934_611_986,
    ];
    const R3: [u64; 8] = [
        59_350_062_683_154,
        991_919_767_792_564,
        1_072_839_879_819_265,
        21_274_001_298_052,
        610_888_624_647_144,
        933_032_119_844_877,
        488_075_932_133_466,
        252_936_372_648_633,
    ];
    let mut state = 0x1921_9219_2192_0192u64;
    for (pi, field) in FIELDS.iter().enumerate() {
        let p = field.modulus_u64();
        assert_eq!(pow_mod(1 << 48, 2, p), R2[pi], "2^96 mod p{pi}");
        assert_eq!(pow_mod(1 << 48, 3, p), R3[pi], "2^144 mod p{pi}");
        // the production fold constants are two lane products off 2^48
        let r1 = (1u64 << 48) as f64;
        assert_eq!(field.to_u64(field.mulmod(r1, r1)), R2[pi]);
        assert_eq!(field.to_u64(field.mulmod(R2[pi] as f64, r1)), R3[pi]);

        for n in 1..=100usize {
            let mut operand = random_words(n, &mut state);
            // every all-ones length up to and past the group boundaries
            let ones = vec![Word::MAX; n];
            for src in [&operand, &ones] {
                let mut out = [1.0f64; 104];
                pack192(&mut out, src, *field);
                let want = pack192_reference(src, p);
                let digits = (n + 2) / 3;
                for (i, (&got, &w)) in out[..digits].iter().zip(&want).enumerate() {
                    assert_eq!(got, w as f64, "pack192 p{pi} len {n} digit {i}");
                    assert!(got < p as f64 && got >= 0.0);
                }
                assert!(out[digits..].iter().all(|&x| x == 0.0), "zero tail p{pi} len {n}");
            }
            operand[0] = 0; // a zero low word exercises the bias's exact zero
            operand[n - 1] = 0;
            let mut out = [1.0f64; 104];
            pack192(&mut out, &operand, *field);
            let want = pack192_reference(&operand, p);
            for (i, (&got, &w)) in out[..(n + 2) / 3].iter().zip(&want).enumerate() {
                assert_eq!(got, w as f64, "pack192 p{pi} len {n} digit {i} (zeroed)");
            }
        }
    }
}

/// The pre-optimization direct CRT — serial limb ripple per prime,
/// `4P`/`2P`/`P` conditional subtractions, generic shifted add — as the
/// oracle for the column-accumulating, rolling-carry `crt_write_back_8`.
fn crt_write_back_8_reference(residues: &[u64], t: usize, prod: &mut [Word]) {
    for j in 0..t {
        let u: [u64; 8] = [0, 1, 2, 3, 4, 5, 6, 7].map(|i| residues[i * t + j]);
        let mut acc = [0u64; 7];
        for (qi, &ui) in CRT_Q_LIMBS.iter().zip(&u) {
            let mut carry: u128 = 0;
            for k in 0..6 {
                let cur = u128::from(acc[k]) + u128::from(ui) * u128::from(qi[k]) + carry;
                acc[k] = cur as u64;
                carry = cur >> 64;
            }
            let cur = u128::from(acc[6]) + carry;
            acc[6] = cur as u64;
            assert_eq!(cur >> 64, 0);
        }
        for limbs in [CRT_4P_LIMBS, CRT_2P_LIMBS, CRT_P_LIMBS] {
            if ge_limbs(&acc, &limbs) {
                sub_limbs_in_place(&mut acc, &limbs);
            }
        }
        crate::arch::shift_add::add_shifted_bits(prod, &acc, j as u64 * 192);
    }
}

/// The rolling-carry CRT must agree with the shifted-add reference on
/// the words a real product can occupy (`3 * t + 3`): every flush
/// width and the straddling coefficient, lane-tail remainders, and
/// residue patterns at both ends of the residue range (where the
/// quotient estimate's two outcomes and the final conditional
/// subtraction fall).
#[test]
fn test_crt_write_back_8_matches_reference() {
    let mut state = 0x0c17_8c17_0c17_8c17u64;
    let primes: Vec<u64> = FIELDS.iter().map(|f| f.modulus_u64()).collect();
    for t in [1usize, 2, 3, 5, 7, 8, 9, 15, 16, 17, 31, 32, 33, 64, 100] {
        let mut patterns: Vec<Vec<u64>> = Vec::new();
        // structured: constants, range ends, alternating extremes
        for r in [0u64, 1, 2, 3, 5, 7, 11, 19, 31_111] {
            let mut v = vec![0u64; 8 * t];
            for i in 0..8 {
                for j in 0..t {
                    v[i * t + j] = match j % 4 {
                        0 => r,
                        1 => primes[i] - 1 - r,
                        2 => lcg(&mut state) % primes[i],
                        _ => primes[i] - 1,
                    };
                }
            }
            patterns.push(v);
        }
        for _ in 0..12 {
            patterns.push(
                (0..8 * t)
                    .map(|i| lcg(&mut state) % primes[i / t])
                    .collect(),
            );
        }
        for residues in &patterns {
            for len in [3 * t + 3, 3 * t, (3 * t).saturating_sub(1)] {
                // the poison in `got` must be overwritten everywhere:
                // unlike the reference's shifted adds, the rolling
                // carry writes every word
                let mut got = vec![0xdead_beefu64; len];
                crt_write_back_8(residues, t, &mut got);
                let mut want = vec![0u64; 3 * t + 7];
                crt_write_back_8_reference(residues, t, &mut want);
                // a real product leaves nothing past `3 * t + 3`
                // words; only the reference's dropped high words may
                // differ, and only when the input is not such a product
                assert_eq!(got[..], want[..len], "crt t={t} len={len}");
            }
        }
    }
}

/// The eight-prime plan's shape arithmetic at fixed widths: whole
/// 192-bit digits (three words), the mixed-radix length for small
/// shapes, and the capacity boundary.
#[test]
fn test_plan_eight_prime_shapes() {
    let p = plan_eight_prime(3, 3, Op::Mul).unwrap();
    assert_eq!((p.packing.bits(), p.packing.primes(), p.m, p.n, p.t), (192, 8, 1, 1, 1));
    let p = plan_eight_prime(1000, 1000, Op::Mul).unwrap();
    assert_eq!((p.packing.bits(), p.packing.primes(), p.m, p.n), (192, 8, 334, 334));
    assert_eq!(p.t, 667);
    assert_eq!(p.len, 768); // 3 * 256: the mixed length over t = 667
    let p = plan_eight_prime(100_000, 100_000, Op::Mul).unwrap();
    assert_eq!((p.m, p.n), (33_334, 33_334)); // ceil(100000/3)
    assert_eq!(p.t, 66_667);
    assert_eq!(p.len, 98_304); // 3 * 32768: the mixed length wins here
                               // squares are rejected (the squaring table is not calibrated)
    assert!(plan_eight_prime(100, 100, Op::Sqr).is_none());
    // capacity boundary: 65166 digits = 195498 words admit, one word
    // more is refused (the bound is digits-exact here)
    let words_max = (EIGHT_PRIME_COEFF_BOUND * 192 / 64) as usize;
    assert_eq!(words_max, 195_498);
    assert!(plan_eight_prime(words_max, words_max, Op::Mul).is_some());
    assert!(plan_eight_prime(words_max + 1, words_max + 1, Op::Mul).is_none());
}

fn run_mul_8p_chunked(a: &[Word], b: &[Word]) -> Vec<Word> {
    let plan = plan_chunked_8(a.len(), b.len()).expect("8-prime chunked plan feasible");
    assert_eq!(plan.packing.bits(), 192);
    assert_eq!(a.len() % plan.chunk_words, 0, "whole-divisor chunks only");
    let layout = memory_requirement_chunked_plan(&plan, a.len(), b.len());
    let mut alloc = MemoryAllocation::new(layout);
    let mut memory = alloc.memory();
    let mut c = vec![0 as Word; a.len() + b.len()];
    let carry = add_signed_product_chunked_8(&mut c, Sign::Positive, a, b, &plan, &mut memory);
    assert_eq!(carry, 0);
    c
}

/// Forced eight-prime chunked multiplication against schoolbook:
/// whole-divisor shapes across the candidate chunkings (the `2 * lb`
/// scheme, the length's full capacity, and aligned splits), including
/// all-ones operands (coefficient carry chains).
#[test]
fn test_eight_prime_chunked_matches_schoolbook() {
    let mut state = 0x0dd_ba11_5d1e_d1e5u64;
    let shapes: &[(usize, usize)] = &[
        (12, 3),
        (24, 6),
        (48, 12),
        (96, 24),
        (1200, 300),
        (4000, 1000),  // 4:1, two chunks at L = 1024
        (12000, 4000), // the doc's 3-chunk sample (W = 4000, L = 3072)
        (16000, 4000), // 4:1, two chunks at L = 4096
        (48000, 8000), // 6:1, three chunks, no tail
    ];
    for &(la, lb) in shapes {
        let a = random_words(la, &mut state);
        let b = random_words(lb, &mut state);
        let got = run_mul_8p_chunked(&a, &b);
        let expected = schoolbook_mul(&a, &b);
        assert_eq!(got, words_from_digits(&expected), "8p chunked {la}x{lb}");
    }
    let ones = vec![Word::MAX; 4000];
    let small_ones = vec![Word::MAX; 1000];
    let got = run_mul_8p_chunked(&ones, &small_ones);
    assert_eq!(
        got,
        words_from_digits(&schoolbook_mul(&ones, &small_ones)),
        "8p chunked all-ones"
    );
}

/// The eight-prime chunked planner's shape arithmetic: whole-divisor
/// chunk widths, the capacity gate on the short side, and the 3:1
/// band gate.
#[test]
fn test_plan_chunked_8_shapes() {
    let plan = plan_chunked_8(16_000, 4_000).unwrap();
    assert_eq!(plan.packing.primes(), 8);
    assert_eq!(plan.packing.bits(), 192);
    assert_eq!(16_000 % plan.chunk_words, 0);
    assert!(plan.chunk_words >= 4_000);
    assert_eq!(plan.chunk_words, 8_000); // the doc's two-chunk split
    let plan = plan_chunked_8(48_000, 8_000).unwrap();
    assert_eq!(plan.chunk_words, 16_000); // three chunks, no tail
                                          // below the 3:1 band: not an eight-prime chunked shape
    assert!(plan_chunked_8(100, 40).is_none());
    // short side past the eight-prime capacity
    assert!(plan_chunked_8(600_000, 200_000).is_none());
    // whole-divisor shape from the aligned candidate family
    let plan = plan_chunked_8(7000, 1000).expect("7000x1000 has an aligned split");
    assert_eq!(7000 % plan.chunk_words, 0);
    assert_eq!(plan.chunk_words, 1750);
}

/// The 192-bit capacity bound must equal the exact
/// `floor((C - 1) / (2^192 - 1)^2)` and `floor(C / 2^384)`: recomputed
/// in limb arithmetic, mirroring `test_four_prime_coeff_bound`.
#[test]
fn test_eight_prime_coeff_bound() {
    // C = P0 * .. * P7 built by repeated limb-times-prime products
    // (little-endian; the product spans 401 bits, seven limbs).
    let primes = [P0, P1, P2, P3, P4, P5, P6, P7];
    let mut c = [0u64; 7];
    c[0] = 1;
    for &prime in &primes {
        let mut carry: u128 = 0;
        for limb in c.iter_mut() {
            let cur = u128::from(*limb) * u128::from(prime) + carry;
            *limb = cur as u64;
            carry = cur >> 64;
        }
        assert_eq!(carry, 0, "product overflows the 7-limb bound");
    }
    // floor(C / 2^384) is the top limb alone.
    assert_eq!(c[6], EIGHT_PRIME_COEFF_BOUND);
    assert_eq!(c[6] * 192 / 64, 195_498);
    // The bound is also the exact floor((C - 1) / (2^192 - 1)^2):
    // verify B * d <= C - 1 < (B + 1) * d with d = (2^192 - 1)^2 =
    // 2^384 - 2^65 + 1, in eight limbs.
    let d = [1u64, 1u64 << 63, 0, 0, 0, 0, 1, 0];
    let mul_bound = |s: u64| -> [u64; 8] {
        let mut out = [0u64; 8];
        for k in 0..7 {
            let cur = u128::from(out[k]) + u128::from(s) * u128::from(d[k]);
            out[k] = cur as u64;
            let mut carry = cur >> 64;
            let mut m = k + 1;
            while carry != 0 && m < 8 {
                let cur2 = u128::from(out[m]) + carry;
                out[m] = cur2 as u64;
                carry = cur2 >> 64;
                m += 1;
            }
            assert!(carry == 0 || m < 8);
        }
        out
    };
    let ge = |a: &[u64], b: &[u64]| -> bool {
        for i in (0..a.len().max(b.len())).rev() {
            let av = a.get(i).copied().unwrap_or(0);
            let bv = b.get(i).copied().unwrap_or(0);
            if av != bv {
                return av > bv;
            }
        }
        true
    };
    let mut c_minus_1 = [0u64; 8];
    c_minus_1[..7].copy_from_slice(&c);
    for limb in c_minus_1.iter_mut() {
        if *limb != 0 {
            *limb -= 1;
            break;
        }
        *limb = u64::MAX;
    }
    let bd = mul_bound(EIGHT_PRIME_COEFF_BOUND);
    assert!(ge(&c_minus_1, &bd), "B * d exceeds C - 1");
    let bd1 = mul_bound(EIGHT_PRIME_COEFF_BOUND + 1);
    assert!(!ge(&c_minus_1, &bd1), "(B + 1) * d fits below C - 1");
}
