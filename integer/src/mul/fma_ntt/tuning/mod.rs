//! Co-located tuning bodies for the FMA-NTT backend. These call private
//! kernels directly and are routed by `crate::tuning_bench`; run them with
//! `cargo bench -p dashu-int --features tuning,fma-ntt --bench tuning -- <name>`
//! on a fused 64-bit target. The probe self-check is explicitly a tuning-tool
//! self-check, not a production correctness gate.

mod bench_eight;
mod bench_kernels;
mod benches;
mod probes;

use super::*;
use super::{
    cost::transform_mulmods, crt8::*, field::*, layout::memory_requirement_chunked_envelope,
    pack::*, plan::*,
};
use crate::memory::MemoryAllocation;
use crate::mul::helpers;
use alloc::vec;
use alloc::vec::Vec;

fn lcg(state: &mut u64) -> u64 {
    *state = state
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    state.rotate_right(16)
}

fn random_words(len: usize, state: &mut u64) -> Vec<Word> {
    (0..len).map(|_| lcg(state)).collect()
}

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

/// Reference schoolbook product as little-endian 64-bit digits for the probe
/// self-check (each u128 entry is kept below 2^64).
fn schoolbook_mul(a: &[Word], b: &[Word]) -> Vec<u128> {
    const MASK: u128 = u64::MAX as u128;
    let mut out = vec![0u128; a.len() + b.len()];
    for (i, &x) in a.iter().enumerate() {
        let mut carry: u128 = 0;
        for (j, &y) in b.iter().enumerate() {
            let prod = u128::from(x) * u128::from(y);
            let cur = out[i + j] + (prod & MASK) + carry;
            out[i + j] = cur & MASK;
            carry = (prod >> 64) + (cur >> 64);
        }
        let mut k = i + b.len();
        loop {
            let sum = out[k] + carry;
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

fn words_from_digits(digits: &[u128]) -> Vec<Word> {
    digits
        .iter()
        .map(|&d| {
            debug_assert!(d <= u64::MAX as u128);
            d as u64
        })
        .collect()
}

pub(crate) fn run(name: &str) -> Result<(), String> {
    match name {
        "crossover_fma_ntt_8x192" => bench_eight::crossover_fma_ntt_8x192(),
        "crossover_fma_ntt_8x192_dispatch" => bench_eight::crossover_fma_ntt_8x192_dispatch(),
        "crossover_fma_ntt_8x192_stages" => bench_eight::crossover_fma_ntt_8x192_stages(),
        "crossover_fma_ntt" => benches::crossover_fma_ntt(),
        "crossover_fma_ntt_window" => benches::crossover_fma_ntt_window(),
        "crossover_fma_ntt_three_prime" => benches::crossover_fma_ntt_three_prime(),
        "crossover_fma_ntt_sqr_pipelines" => benches::crossover_fma_ntt_sqr_pipelines(),
        "bench_eight_prime_kernels" => bench_kernels::bench_eight_prime_kernels(),
        "bench_transform_kernels" => bench_kernels::bench_transform_kernels(),
        "probe_chunked_3_schoolbook" => probes::probe_chunked_3_schoolbook(),
        _ => return Err(format!("{name} is unavailable on this target or feature set")),
    }
    Ok(())
}
