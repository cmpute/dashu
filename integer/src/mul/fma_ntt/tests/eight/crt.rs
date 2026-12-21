use super::super::common::*;
use super::super::*;
use alloc::vec;
use alloc::vec::Vec;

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
    let primes: Vec<u64> = FIELDS.iter().map(|f| f.modulus_u64()).collect();
    for t in [1usize, 2, 3, 5, 7, 8, 9, 15, 16, 17, 31, 32, 33, 64, 100] {
        let mut patterns: Vec<Vec<u64>> = Vec::new();
        // structured: constants, range ends, alternating extremes, and fixed
        // deterministic mixes over both ends of the residue range
        for r in [0u64, 1, 2, 3, 5, 7, 11, 19, 31_111] {
            let mut v = vec![0u64; 8 * t];
            for i in 0..8 {
                for j in 0..t {
                    v[i * t + j] = match j % 4 {
                        0 => r,
                        1 => primes[i] - 1 - r,
                        2 => fixed_word((i * t + j) as u64, 0x0c17 + r) % primes[i],
                        _ => primes[i] - 1,
                    };
                }
            }
            patterns.push(v);
        }
        for seed in [7u64, 19, 31, 111, 999, 12_345] {
            patterns.push(
                (0..8 * t)
                    .map(|i| fixed_word(i as u64, 0x8c17 + seed) % primes[i / t])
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
