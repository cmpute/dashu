use alloc::vec;
use alloc::vec::Vec;

use super::*;
use crate::UBig;

use crate::mul::ss::testing::{fixed_residue, pattern_words, Ref, W, WORD_BITS};

#[test]
fn test_params_constraints() {
    // a spread of operand sizes: check the structural invariants
    for &l in &[
        100u64,
        1 << 10,
        (1 << 10) + 1,
        1 << 11,
        1 << 14,
        1 << 16,
        (1 << 20) + 123,
        1 << 21,
    ] {
        let p = Params::select(l as usize, l as usize);
        let w = WORD_BITS;
        assert_eq!((p.s * w) % p.k, 0usize, "K | N for l={l}");
        assert!(p.s > 2 * p.m, "s bound for l={l}");
        assert!(p.k * p.m >= l as usize, "covers l for l={l}");
        assert!(p.k_log >= MIN_LOG_K && p.k_log <= MAX_LOG_K);
    }
}

#[test]
#[cfg(not(all(
    feature = "fma-ntt",
    any(
        target_feature = "fma",
        all(target_arch = "aarch64", target_feature = "neon")
    )
)))]
fn test_candidate_constraints() {
    // every candidate must cover the product and keep the signed
    // coefficients inside the residue; and the shortest transform is
    // always available
    for &total in &[81usize, 1000, 34001, 136001, 545001, 1 << 20, 1 << 24] {
        let mut count = 0;
        for k_log in MIN_LOG_K..=MAX_LOG_K {
            let p = match Params::candidate(k_log, total) {
                Some(p) => p,
                None => continue,
            };
            count += 1;
            assert_eq!((p.s * WORD_BITS) % p.k, 0, "K | N (total={total}, k_log={k_log})");
            assert!(p.k * p.m >= total, "coverage (total={total}, k_log={k_log})");
            assert!(
                2 * p.m * WORD_BITS + k_log < p.s * WORD_BITS,
                "coefficient bound (total={total}, k_log={k_log})"
            );
            assert!(
                p.s as u64 <= MAX_RESIDUE_SLACK * (2 * p.m as u64 + 1),
                "residue slack (total={total}, k_log={k_log})"
            );
            // narrowest: one alignment step less must break the bound
            let step = p.k / (p.k as u64).gcd(W) as usize;
            if p.s > step {
                assert!(
                    2 * p.m * WORD_BITS + k_log + 1 > (p.s - step) * WORD_BITS,
                    "narrower would do (total={total}, k_log={k_log})"
                );
            }
        }
        assert!(count >= 1, "candidates at total={total}");
    }
    // wide enough products only take blocks of at least MIN_BLOCK_WORDS
    for &words in &[2_048usize, 34_000, 545_000] {
        let p = Params::select(words, words);
        assert!(p.m as u64 >= MIN_BLOCK_WORDS, "block floor at {words}: m={}", p.m);
    }
    // the scratch bounds cover the planner's choice, tightly
    for &words in &[16_400usize, 68_000, 545_000] {
        let total = 2 * words + 1;
        let need = memory_requirement_exact(words, words).size();
        let bound = memory_requirement_up_to(total, Op::Mul).size();
        assert!(bound >= need, "bound {bound} < need {need} at {words}");
        assert!(bound <= 4 * need, "bound {bound} is loose at {words} (need {need})");
        let need = memory_requirement_sqr(words).size();
        let bound = memory_requirement_up_to(total, Op::Sqr).size();
        assert!(bound >= need, "square bound {bound} < need {need} at {words}");
        assert!(bound <= 4 * need, "square bound {bound} is loose at {words} (need {need})");
    }
}

#[test]
fn test_planner_choices() {
    if W != 64 {
        // pinned for 64-bit words only
        return;
    }
    // the choices that a forced-parameter sweep measured fastest on the
    // calibration machine (64-bit words; one point per sweep size); pin
    // them so that a change to the model or the kernel ladder shows up
    // as a diff
    let pick = |words: usize| {
        let p = Params::select(words, words);
        (p.k, p.s)
    };
    let expected: &[(usize, usize, usize)] = &[
        (8_000, 512, 72),
        (17_000, 1024, 80),
        (34_000, 1024, 144),
        (68_000, 2048, 160),
        (136_000, 2048, 288),
        (272_000, 4096, 320),
        (545_000, 4096, 576),
    ];
    for &(words, k, s) in expected {
        assert_eq!(pick(words), (k, s), "planner choice at {words} words");
    }
}

#[test]
#[cfg(not(all(
    feature = "fma-ntt",
    any(
        target_feature = "fma",
        all(target_arch = "aarch64", target_feature = "neon")
    )
)))]
fn test_envelope_covers_exact() {
    // the shape-agnostic envelope must dominate the exact budget of every
    // routed shape it covers, whichever way the total splits
    let shapes: Vec<(usize, usize)> = [
        (20_000usize, 20_000usize),
        (32_769, 16_385),
        (32_768, 16_384),
        (100_000, 50_000),
        (49_150, 16_384),
    ]
    .into_iter()
    .filter(|&(a, b)| a < CHUNKING_RATIO * b)
    .collect();
    for (a, b) in shapes {
        // the backend's own share of the envelope, checked in isolation
        let bound = memory_requirement_up_to(a + b, Op::Mul).size();
        let need = memory_requirement_exact(a, b).size();
        assert!(bound >= need, "({a}, {b}): bound {bound} < need {need}");
        assert!(bound <= 2 * need, "({a}, {b}): bound {bound} is loose (need {need})");

        let envelope = mul::memory_chain_budget_envelope(a + b, b).size();
        let exact = memory_requirement_exact(a, b).size();
        assert!(envelope >= exact, "({a}, {b}): envelope {envelope} < exact {exact}");
    }
}

#[test]
#[cfg(not(all(
    feature = "fma-ntt",
    any(
        target_feature = "fma",
        all(target_arch = "aarch64", target_feature = "neon")
    )
)))]
fn test_squaring_budget_covers_shorter_operands() {
    // One allocation sized by `sqr::memory_requirement_envelope(len)` serves
    // every operand of at most `len` words, as exponentiation needs it.
    // The exact budget cannot stand in: this backend's planner is not
    // monotone in the length — some lengths pick a transform whose
    // scratch is wider than a longer operand's.
    let ss = threshold::ss();
    let lens = [
        ss - 1,
        ss,
        ss + 1,
        ss + 100,
        ss + 1_000,
        ss + 6_000,
        ss + 12_000,
        ss + 60_000,
    ];
    let mut widest = sqr::memory_requirement_exact(ss - 1).size();
    for len in lens {
        let need = memory_requirement_sqr(len).size();
        widest = widest.max(need);
        let up_to = sqr::memory_requirement_envelope(len).size();
        assert!(up_to >= need, "squaring {len} words");
        assert!(up_to >= widest, "a shorter operand than {len} words");
    }
}

#[test]
#[cfg(not(all(
    feature = "fma-ntt",
    any(
        target_feature = "fma",
        all(target_arch = "aarch64", target_feature = "neon")
    )
)))]
fn test_pointwise_budget_below_backend() {
    // Residues at or past the threshold make the pointwise product
    // `(2s, s)` a shape the dispatcher would route back to the backend.
    // Its budget must come from the kernels below: asking the dispatcher
    // for it recursed without end.
    let ss = threshold::ss();
    for s in [ss - 1, ss, ss + 1, 2 * ss] {
        let budget = pointwise_budget(s).size();
        let product = mul::memory_requirement_exact_below_fft(2 * s, s).size();
        let square = sqr::memory_requirement_exact_below_fft(s).size();
        assert_eq!(budget, product.max(square), "residue of {s} words");
    }
}

#[test]
fn test_pointwise_matches_ref() {
    // random canonical spectra; pointwise must equal ã·b̃ (and ã²) mod (2^N+1)
    for square in [false, true] {
        let p = Params {
            k_log: 2,
            k: 4,
            m: 2,
            s: 6,
        };
        let r = Ref::new(p.s);
        let stride = p.s + 1;
        let mut a_t: Vec<Word> = Vec::new();
        let mut b_t: Vec<Word> = Vec::new();
        let mut av: Vec<UBig> = Vec::new();
        let mut bv: Vec<UBig> = Vec::new();
        // fixed dense operands with sentinels and zeros taking part too
        let mut residues: Vec<Vec<Word>> = (0..p.k).map(|j| fixed_residue(&r, j, 0xD1B5)).collect();
        residues[1] = r.pack(&(&r.m - UBig::from(1u8)));
        let mut residues_b: Vec<Vec<Word>> = (0..p.k)
            .map(|j| fixed_residue(&r, j + p.k, 0xD1B5))
            .collect();
        residues_b[2] = r.pack(&UBig::from(0u8));
        residues_b[3] = r.pack(&(&r.m - UBig::from(1u8)));
        for j in 0..p.k {
            av.push(r.unpack(&residues[j]));
            bv.push(if square {
                av[j].clone()
            } else {
                r.unpack(&residues_b[j])
            });
            a_t.extend_from_slice(&residues[j]);
            if square {
                b_t.extend_from_slice(&residues[j]);
            } else {
                b_t.extend_from_slice(&residues_b[j]);
            }
        }
        let mut pw = vec![0 as Word; 2 * p.s + 2];
        let pw_scratch = pointwise_budget(p.s).size() / core::mem::size_of::<Word>();
        let mut alloc =
            crate::memory::MemoryAllocation::new(memory::array_layout::<Word>(pw_scratch + 16));
        let mut pw_mem = alloc.memory();
        let b_ref: Option<&[Word]> = if square { None } else { Some(&b_t) };
        pointwise_mul(&mut a_t, b_ref, &p, &mut pw, &mut pw_mem);
        for j in 0..p.k {
            let want = (&av[j] * &bv[j]) % &r.m;
            let got = r.unpack(&a_t[j * stride..(j + 1) * stride]);
            assert_eq!(got, want, "pointwise j={j} (a={} b={}) square={square}", av[j], bv[j]);
        }
    }
}

#[test]
fn test_fold_product() {
    // the lo − hi fold against the reference reduction
    for s in [2usize, 5, 9] {
        let r = Ref::new(s);
        let values = [
            UBig::ZERO,
            UBig::ONE,
            UBig::from(2u8),
            &r.m - UBig::from(2u8),
            &r.m - UBig::from(3u8),
            UBig::from_words(&pattern_words(s, 0x0123_4567_89ab_cdef)),
            UBig::from_words(&pattern_words(s, 0xfedc_ba98_7654_3211)),
            UBig::from_words(&alloc::vec![Word::MAX; s]),
        ];
        for a in &values {
            for b in &values {
                let product = a * b;
                let mut pw = vec![0 as Word; 2 * s];
                let w = product.as_words();
                pw[..w.len()].copy_from_slice(w); // leading zeros stay zero-filled
                let mut out = vec![0xCD as Word; s + 1];
                fold_product(&mut out, &pw, s);
                assert_eq!(r.unpack(&out), &product % &r.m, "fold s={s}");
            }
        }
    }
}

#[test]
fn test_ss_mul_matches_scalar() {
    // Direct kernel comparison against the schoolbook backend: sizes
    // across the K-selection steps (K = 8 … 64), odd lengths, unequal
    // operands within the balanced window, and bit-trimmed tops.
    let sizes: &[(usize, usize)] = &[
        (40, 40),
        (41, 40),
        (100, 100),
        (333, 333),
        (1000, 1000),
        (2561, 2561),
        (5000, 4000),
        (12001, 12000),
    ];
    for (i, &(la, lb)) in sizes.iter().enumerate() {
        let mut a = pattern_words(la, 0x5eed_1234_0000_0001u64.wrapping_add(i as u64 * 2));
        let mut b = pattern_words(lb, 0xbeef_5678_0000_0001u64.wrapping_add(i as u64 * 2));
        // trim top words so bit lengths are not always word-aligned
        a[la - 1] %= 1 << (Word::BITS - 7);
        b[lb - 1] %= 1 << (Word::BITS - 7);
        if a[la - 1] == 0 {
            a[la - 1] = 1;
        }
        if b[lb - 1] == 0 {
            b[lb - 1] = 1;
        }

        let mut want = vec![0 as Word; la + lb];
        {
            // sizes here stay below the default SS threshold, so the
            // dispatcher itself is an independent oracle
            let mut alloc =
                crate::memory::MemoryAllocation::new(mul::memory_requirement_exact(la + lb, lb));
            let mut mem = alloc.memory();
            mul::multiply(&mut want, &a, &b, &mut mem);
        }

        let mut got = vec![0 as Word; la + lb];
        let mut alloc = crate::memory::MemoryAllocation::new(memory_requirement_exact(la, lb));
        let mut mem = alloc.memory();
        let carry = add_signed_mul(&mut got, crate::Sign::Positive, &a, &b, &mut mem);
        debug_assert!(carry == 0, "the product fits the result buffer");
        assert_eq!(got, want, "ss mul {la}×{lb}");
    }
}

/// The wrapped product against the full product folded at the width:
/// operands that leave most of the ring empty, a product that wraps, an
/// unbalanced pair, and a pair filling the width.
#[test]
fn test_mul_wrapped() {
    for (i, &(la, lb, cover)) in [
        (40usize, 30usize, 300usize),
        (100, 50, 101),
        (200, 130, 130),
        (600, 300, 700),
        (2500, 2000, 3000),
        (5000, 5000, 5001),
        (20000, 3000, 20001),
    ]
    .iter()
    .enumerate()
    {
        let a = pattern_words(la, 0x005e_1fc0_c11c_0001u64.wrapping_add(i as u64));
        let b = pattern_words(lb, 0x005e_1fc0_c11c_0002u64.wrapping_add(i as u64));
        let plan = WrappedPlan::new(cover);
        let width = plan.width();
        assert!(width >= cover);
        let mut out = vec![0 as Word; width];
        {
            let mut alloc = crate::memory::MemoryAllocation::new(plan.memory_requirement());
            let mut mem = alloc.memory();
            plan.mul(&mut out, &a, &b, &mut mem);
        }

        let full = UBig::from_words(&a) * UBig::from_words(&b);
        let modulus = (UBig::from(1u32) << (W as usize * width)) - UBig::from(1u32);
        assert_eq!(UBig::from_words(&out), &full % &modulus, "{la}x{lb} at {width}");
    }
}

#[test]
fn test_ss_sqr_matches_scalar() {
    // the squaring entry: one forward transform and a squaring kernel in
    // every pointwise step, on the single-spectrum budget
    let sizes = [40usize, 41, 333, 2561];
    for (i, &n) in sizes.iter().enumerate() {
        let mut a = pattern_words(n, 0xd00d_0000_0000_0001u64.wrapping_add(i as u64 * 2));
        a[n - 1] %= 1 << (Word::BITS - 5);
        if a[n - 1] == 0 {
            a[n - 1] = 1;
        }
        let mut want = vec![0 as Word; 2 * n];
        {
            // sizes here stay below the default SS threshold, so the
            // dispatcher itself is an independent oracle
            let mut alloc =
                crate::memory::MemoryAllocation::new(mul::memory_requirement_exact(2 * n, n));
            let mut mem = alloc.memory();
            mul::multiply(&mut want, &a, &a, &mut mem);
        }
        let mut got = vec![0 as Word; 2 * n];
        let mut alloc = crate::memory::MemoryAllocation::new(memory_requirement_sqr(n));
        let mut mem = alloc.memory();
        let carry = add_signed_sqr_same_len(&mut got, crate::Sign::Positive, &a, &mut mem);
        debug_assert!(carry == 0, "the product fits the result buffer");
        assert_eq!(got, want, "ss sqr {n}");
    }
}

/// The squaring and the prepared-operand budgets are the product's less
/// the spectrum they do not hold.
#[test]
fn test_single_spectrum_budgets() {
    let word = core::mem::size_of::<Word>();
    for &n in &[333usize, 2561, 8000] {
        let spectrum = {
            let p = Params::select(n, n);
            p.k * (p.s + 1) * word
        };
        let product = memory_requirement_exact(n, n).size();
        assert_eq!(product - memory_requirement_sqr(n).size(), spectrum, "square {n}");
        assert_eq!(product - memory_requirement_prepared(n, n).size(), spectrum, "prepared {n}");
        assert!(memory_requirement_prepared(n + 1, n).size() < product, "prepared ({n}+1, {n})");
    }
}

#[test]
fn test_ss_zero_operands() {
    let a = pattern_words(100, 0x0000_0000_0000_0007);
    let zero = vec![0 as Word; 100];
    let mut alloc = crate::memory::MemoryAllocation::new(memory_requirement_exact(100, 100));
    let mut mem = alloc.memory();
    let mut got = vec![9 as Word; 200]; // non-zero fill: must stay untouched
    let carry = add_signed_mul(&mut got, crate::Sign::Positive, &a, &zero, &mut mem);
    assert_eq!(carry, 0);
    assert!(got.iter().all(|&v| v == 9));
    let carry = add_signed_mul(&mut got, crate::Sign::Positive, &zero, &zero, &mut mem);
    assert_eq!(carry, 0);
    assert!(got.iter().all(|&v| v == 9));
}

#[test]
fn test_ss_leading_zero_words() {
    // Operands are not always normalized: exponentiation squares
    // fixed-size windows of a result buffer whose top words are zero.
    // The parameters follow the word lengths, as the scratch budgets do,
    // so the product covers the result buffer even when the significant
    // bits would fit fewer blocks.
    let cases: &[(usize, usize, usize)] = &[
        // (words of a, words of b, leading zero words of each)
        (1000, 1000, 1),
        (5000, 4000, 7),
        (12001, 12000, 300),
    ];
    for (i, &(la, lb, zeros)) in cases.iter().enumerate() {
        let mut a = pattern_words(la, 0x1ead_0000_0000_0001u64.wrapping_add(i as u64 * 2));
        let mut b = pattern_words(lb, 0x1ead_0000_0000_0002u64.wrapping_add(i as u64 * 2));
        a[la - zeros..].fill(0);
        b[lb - zeros..].fill(0);

        // the dispatcher is the oracle: these sizes stay below the
        // default SS threshold
        let mut want = vec![0 as Word; la + lb];
        {
            let mut alloc =
                crate::memory::MemoryAllocation::new(mul::memory_requirement_exact(la + lb, lb));
            let mut mem = alloc.memory();
            mul::multiply(&mut want, &a, &b, &mut mem);
        }
        let mut want_sqr = vec![0 as Word; 2 * la];
        {
            let mut alloc =
                crate::memory::MemoryAllocation::new(mul::memory_requirement_exact(2 * la, la));
            let mut mem = alloc.memory();
            mul::multiply(&mut want_sqr, &a, &a, &mut mem);
        }

        // the scratch exactly as a caller sizes it, from the word lengths
        let mut alloc = crate::memory::MemoryAllocation::new(memory_requirement_exact(la, lb));
        let mut mem = alloc.memory();
        let mut got = vec![0 as Word; la + lb];
        let carry = add_signed_mul(&mut got, crate::Sign::Positive, &a, &b, &mut mem);
        assert_eq!((carry, got), (0, want), "ss mul {la}×{lb} with {zeros} leading zero words");

        let mut alloc = crate::memory::MemoryAllocation::new(memory_requirement_sqr(la));
        let mut mem = alloc.memory();
        let mut got = vec![0 as Word; 2 * la];
        let carry = add_signed_sqr_same_len(&mut got, crate::Sign::Positive, &a, &mut mem);
        assert_eq!((carry, got), (0, want_sqr), "ss sqr {la} with {zeros} leading zero words");
    }
}
