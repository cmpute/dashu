use super::super::*;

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
    let shapes: alloc::vec::Vec<(usize, usize)> = [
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
    let mut lens: alloc::vec::Vec<usize> = (ss - 1..ss + 6_000).collect();
    lens.extend((ss + 6_000..ss + 60_000).step_by(13));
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
fn test_single_spectrum_budgets_fixed() {
    let word = core::mem::size_of::<Word>();
    for &n in &[333usize, 8000] {
        let spectrum = {
            let p = Params::select(n, n);
            p.k * (p.s + 1) * word
        };
        let product = memory_requirement_exact(n, n).size();
        assert_eq!(product - memory_requirement_sqr(n).size(), spectrum);
        assert_eq!(product - memory_requirement_prepared(n, n).size(), spectrum);
        assert!(memory_requirement_prepared(n + 1, n).size() < product);
    }
}
