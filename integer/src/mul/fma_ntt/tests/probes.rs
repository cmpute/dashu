//! Experimental whole-chunk pipelines used only by tests and benchmarks.

use super::*;

/// The four-prime 92-bit chunked candidate (probe-only): whole-
/// divisor chunks, scoring 4*(1+2F)*transform_mulmods, capacity
/// 65166 digits.
pub(super) fn plan_chunked_4_probe(la: usize, lb: usize) -> Option<ChunkedPlan> {
    if la == 0 || lb == 0 || la < 3 * lb {
        return None;
    }
    let (la64, lb64) = (la as u64, lb as u64);
    let n = (lb64 * 64 + 91) / 92;
    if n > four_prime_digit_bound(92) {
        return None;
    }
    let m_base = (2 * lb64 * 64 + 91) / 92;
    let t_base = m_base.checked_add(n)?.checked_sub(1)?;
    if t_base > MAX_LEN_POINTS {
        return None;
    }
    let len_max = plan_len(t_base)? as u64;
    let mut best: Option<(u64, ChunkedPlan)> = None;
    let mut consider = |len: u64, chunk: u64| -> Option<()> {
        if chunk < lb64 || chunk > la64 || la64 % chunk != 0 {
            return None;
        }
        let m = (chunk * 64 + 91) / 92;
        let t = m.checked_add(n)?.checked_sub(1)?;
        if t > len {
            return None;
        }
        let fulls = la64 / chunk;
        let score = 4u64
            .saturating_mul(1u64.saturating_add(2u64.saturating_mul(fulls)))
            .saturating_mul(transform_mulmods(len as usize));
        let plan = ChunkedPlan {
            packing: Packing::Four92,
            m: m as usize,
            n: n as usize,
            t: t as usize,
            len: len as usize,
            chunk_words: chunk as usize,
        };
        let better = match &best {
            None => true,
            Some((bs, bp)) => score < *bs || (score == *bs && plan.chunk_words > bp.chunk_words),
        };
        if better {
            best = Some((score, plan));
        }
        Some(())
    };
    let mut p2 = 2u64;
    let mut p3 = 6u64;
    loop {
        let len = p2.min(p3);
        if len > len_max {
            break;
        }
        if len + 1 > n {
            // Maximum words one chunk may hold at this length:
            // `ceil(64 * W / 92) <= len + 1 - n` iff
            // `W <= floor((len + 1 - n) * 92 / 64)`.
            let cap = (len + 1 - n) * 92 / 64;
            let _ = consider(len, 2 * lb64);
            let _ = consider(len, cap);
            let fulls = (la64 + cap - 1) / cap;
            let _ = consider(len, la64 / fulls);
        }
        if p2 == len {
            p2 *= 2;
        }
        if p3 == len {
            p3 *= 2;
        }
    }
    best.map(|(_, plan)| plan)
}

/// The four-prime chunked executor (probe-only): 92-bit packing, the
/// four-prime lane Garner.
pub(super) fn add_signed_product_chunked_4_probe(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    plan: &ChunkedPlan,
    memory: &mut Memory<'_>,
) -> SignedWord {
    debug_assert_eq!(plan.packing.bits(), 92);
    if crate::mul::helpers::is_zero(a) || crate::mul::helpers::is_zero(b) {
        return 0;
    }
    let k = 4usize;
    let prod_words = plan.chunk_words + b.len();
    let (b_hat, mut mem) = memory.allocate_slice_fill::<f64>(k * plan.len, 0.0);
    let (tables, mut mem) = mem.allocate_slice_fill::<f64>(k * 2 * (plan.len - 1), 0.0);
    let (residues, mut mem) = mem.allocate_slice_fill::<u64>(k * plan.t, 0);
    let (prod, mut mem) = mem.allocate_slice_fill::<Word>(prod_words, 0);
    let (work_a, mut mem) = mem.allocate_slice_fill::<f64>(plan.len, 0.0);
    let mut rest = &mut tables[..];
    for (pi, field) in FIELDS.iter().enumerate().take(k) {
        let (fwd, r) = rest.split_at_mut(plan.len - 1);
        let (inv, r2) = r.split_at_mut(plan.len - 1);
        rest = r2;
        ntt::build_stage_table(fwd, plan.len, *field, OMEGAS[pi] as f64, false);
        ntt::build_stage_table(inv, plan.len, *field, OMEGA_INVS[pi] as f64, true);
        let b_hat_pi = &mut b_hat[pi * plan.len..(pi + 1) * plan.len];
        pack_operand(b_hat_pi, b, plan.packing, plan.len, *field);
        ntt::forward_with_table(b_hat_pi, plan.len, *field, fwd);
    }
    let mut chunk_loop = |c_slice: &mut [Word],
                          sign: Sign,
                          a_chunk: &[Word],
                          _b: &[Word],
                          _mem: &mut Memory|
     -> SignedWord {
        if crate::mul::helpers::is_zero(a_chunk) {
            return 0;
        }
        for (pi, field) in FIELDS.iter().enumerate().take(k) {
            pack_operand(work_a, a_chunk, plan.packing, plan.len, *field);
            let fwd = &tables[(2 * pi) * (plan.len - 1)..(2 * pi + 1) * (plan.len - 1)];
            ntt::forward_with_table(work_a, plan.len, *field, fwd);
            let b_hat_pi = &b_hat[pi * plan.len..(pi + 1) * plan.len];
            ntt::pointwise_mul(work_a, b_hat_pi, plan.len, *field);
            let inv = &tables[(2 * pi + 1) * (plan.len - 1)..(2 * pi + 2) * (plan.len - 1)];
            ntt::inverse_with_table(work_a, plan.len, *field, inv);
            debug_assert!(work_a[plan.t..plan.len].iter().all(|&x| x == 0.0));
            for (kk, slot) in residues[pi * plan.t..(pi + 1) * plan.t]
                .iter_mut()
                .enumerate()
            {
                *slot = field.to_u64(work_a[kk]);
            }
        }
        prod.fill(0);
        write_back(residues, plan.t, plan.packing, prod);
        add::add_signed_in_place(c_slice, sign, prod)
    };
    helpers::add_signed_mul_split_into_chunks(
        c,
        sign,
        a,
        b,
        plan.chunk_words,
        &mut mem,
        false,
        &mut chunk_loop,
    )
}

/// Correctness gate for the probe executor: forced three-prime
/// chunked multiplies against schoolbook.
#[test]
fn test_chunked_3_probe_matches_schoolbook() {
    let mut state = 0x3c_04_9e_5f_u64.wrapping_mul(3);
    let mut words = |n: usize| -> Vec<Word> {
        (0..n)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(7);
                state.rotate_right(16)
            })
            .collect()
    };
    for &(la, lb) in &[
        (12usize, 3usize),
        (24, 6),
        (600, 100),
        (1200, 300),
        (4000, 1000),
        (12000, 3000),
        (12000, 4000),
    ] {
        let (a, b) = (words(la), words(lb));
        let plan = plan_chunked_3_probe(la, lb).expect("3p chunked plan");
        let layout = memory_requirement_chunked_plan(&plan, la, lb);
        let mut alloc = MemoryAllocation::new(layout);
        let mut mem = alloc.memory();
        let mut c = vec![0 as Word; la + lb];
        let carry =
            add_signed_product_chunked_3_probe(&mut c, Sign::Positive, &a, &b, &plan, &mut mem);
        assert_eq!(carry, 0, "3p chunked {la}x{lb}");
        let expected = schoolbook_mul(&a, &b);
        assert_eq!(c, words_from_digits(&expected), "3p chunked {la}x{lb}");
    }
    // four-prime chunked (92-bit) correctness
    for &(la, lb) in &[(12usize, 3usize), (600, 100), (4000, 1000), (12000, 4000)] {
        let (a, b) = (words(la), words(lb));
        let plan = plan_chunked_4_probe(la, lb).expect("4p chunked plan");
        let layout = memory_requirement_chunked_plan(&plan, la, lb);
        let mut alloc = MemoryAllocation::new(layout);
        let mut mem = alloc.memory();
        let mut c = vec![0 as Word; la + lb];
        let carry =
            add_signed_product_chunked_4_probe(&mut c, Sign::Positive, &a, &b, &plan, &mut mem);
        assert_eq!(carry, 0, "4p chunked {la}x{lb}");
        assert_eq!(c, words_from_digits(&schoolbook_mul(&a, &b)), "4p chunked {la}x{lb}");
    }
    // all-ones operands (coefficient carry chains)
    let ones = vec![Word::MAX; 1200];
    let small_ones = vec![Word::MAX; 300];
    let plan = plan_chunked_3_probe(1200, 300).expect("plan");
    let layout = memory_requirement_chunked_plan(&plan, 1200, 300);
    let mut alloc = MemoryAllocation::new(layout);
    let mut mem = alloc.memory();
    let mut c = vec![0 as Word; 1500];
    let _ = add_signed_product_chunked_3_probe(
        &mut c,
        Sign::Positive,
        &ones,
        &small_ones,
        &plan,
        &mut mem,
    );
    assert_eq!(c, words_from_digits(&schoolbook_mul(&ones, &small_ones)));
}

/// The three-prime whole-word chunked candidate (probe-only): the
/// 8x192 chunked planner's twin at b = 64 — whole-divisor chunks,
/// scoring 3*(1+2F)*transform_mulmods, capacity ~2^150.
pub(super) fn plan_chunked_3_probe(la: usize, lb: usize) -> Option<ChunkedPlan> {
    if la == 0 || lb == 0 || la < 3 * lb {
        return None;
    }
    let (la64, lb64) = (la as u64, lb as u64);
    let n = lb64;
    if n > three_prime_coeff_bound() {
        return None;
    }
    let m_base = 2 * lb64;
    let t_base = m_base.checked_add(n)?.checked_sub(1)?;
    if t_base > MAX_LEN_POINTS {
        return None;
    }
    let len_max = plan_len(t_base)? as u64;
    let mut best: Option<(u64, ChunkedPlan)> = None;
    let mut consider = |len: u64, chunk: u64| -> Option<()> {
        if chunk < lb64 || chunk > la64 || la64 % chunk != 0 {
            return None;
        }
        let m = chunk;
        let t = m.checked_add(n)?.checked_sub(1)?;
        if t > len {
            return None;
        }
        let fulls = la64 / chunk;
        let score = 3u64
            .saturating_mul(1u64.saturating_add(2u64.saturating_mul(fulls)))
            .saturating_mul(transform_mulmods(len as usize));
        let plan = ChunkedPlan {
            packing: Packing::Three64,
            m: m as usize,
            n: n as usize,
            t: t as usize,
            len: len as usize,
            chunk_words: chunk as usize,
        };
        let better = match &best {
            None => true,
            Some((bs, bp)) => score < *bs || (score == *bs && plan.chunk_words > bp.chunk_words),
        };
        if better {
            best = Some((score, plan));
        }
        Some(())
    };
    let mut p2 = 2u64;
    let mut p3 = 6u64;
    loop {
        let len = p2.min(p3);
        if len > len_max {
            break;
        }
        if len + 1 > n {
            let cap = len + 1 - n;
            let _ = consider(len, 2 * lb64);
            let _ = consider(len, cap);
            let fulls = (la64 + cap - 1) / cap;
            let _ = consider(len, la64 / fulls);
        }
        if p2 == len {
            p2 *= 2;
        }
        if p3 == len {
            p3 *= 2;
        }
    }
    best.map(|(_, plan)| plan)
}

/// The three-prime chunked executor (probe-only): the eight-prime
/// one's twin at k = 3 with whole-word packing and the lane Garner.
pub(super) fn add_signed_product_chunked_3_probe(
    c: &mut [Word],
    sign: Sign,
    a: &[Word],
    b: &[Word],
    plan: &ChunkedPlan,
    memory: &mut Memory<'_>,
) -> SignedWord {
    debug_assert_eq!(plan.packing.bits(), 64);
    if crate::mul::helpers::is_zero(a) || crate::mul::helpers::is_zero(b) {
        return 0;
    }
    let k = 3usize;
    let prod_words = plan.chunk_words + b.len();
    let (b_hat, mut mem) = memory.allocate_slice_fill::<f64>(k * plan.len, 0.0);
    let (tables, mut mem) = mem.allocate_slice_fill::<f64>(k * 2 * (plan.len - 1), 0.0);
    let (residues, mut mem) = mem.allocate_slice_fill::<u64>(k * plan.t, 0);
    let (prod, mut mem) = mem.allocate_slice_fill::<Word>(prod_words, 0);
    let (work_a, mut mem) = mem.allocate_slice_fill::<f64>(plan.len, 0.0);
    let mut rest = &mut tables[..];
    for (pi, field) in FIELDS.iter().enumerate().take(k) {
        let (fwd, r) = rest.split_at_mut(plan.len - 1);
        let (inv, r2) = r.split_at_mut(plan.len - 1);
        rest = r2;
        ntt::build_stage_table(fwd, plan.len, *field, OMEGAS[pi] as f64, false);
        ntt::build_stage_table(inv, plan.len, *field, OMEGA_INVS[pi] as f64, true);
        let b_hat_pi = &mut b_hat[pi * plan.len..(pi + 1) * plan.len];
        pack_operand(b_hat_pi, b, plan.packing, plan.len, *field);
        ntt::forward_with_table(b_hat_pi, plan.len, *field, fwd);
    }
    let mut chunk_loop = |c_slice: &mut [Word],
                          sign: Sign,
                          a_chunk: &[Word],
                          _b: &[Word],
                          _mem: &mut Memory|
     -> SignedWord {
        if crate::mul::helpers::is_zero(a_chunk) {
            return 0;
        }
        for (pi, field) in FIELDS.iter().enumerate().take(k) {
            pack_operand(work_a, a_chunk, plan.packing, plan.len, *field);
            let fwd = &tables[(2 * pi) * (plan.len - 1)..(2 * pi + 1) * (plan.len - 1)];
            ntt::forward_with_table(work_a, plan.len, *field, fwd);
            let b_hat_pi = &b_hat[pi * plan.len..(pi + 1) * plan.len];
            ntt::pointwise_mul(work_a, b_hat_pi, plan.len, *field);
            let inv = &tables[(2 * pi + 1) * (plan.len - 1)..(2 * pi + 2) * (plan.len - 1)];
            ntt::inverse_with_table(work_a, plan.len, *field, inv);
            debug_assert!(work_a[plan.t..plan.len].iter().all(|&x| x == 0.0));
            for (kk, slot) in residues[pi * plan.t..(pi + 1) * plan.t]
                .iter_mut()
                .enumerate()
            {
                *slot = field.to_u64(work_a[kk]);
            }
        }
        prod.fill(0);
        write_back(residues, plan.t, plan.packing, prod);
        add::add_signed_in_place(c_slice, sign, prod)
    };
    helpers::add_signed_mul_split_into_chunks(
        c,
        sign,
        a,
        b,
        plan.chunk_words,
        &mut mem,
        false,
        &mut chunk_loop,
    )
}
