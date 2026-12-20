use super::super::common::*;
use super::super::*;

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

#[test]
fn test_crt_write_back_8_matches_reference_fixed() {
    let primes: Vec<u64> = FIELDS.iter().map(|f| f.modulus_u64()).collect();
    for t in [1usize, 3, 8] {
        for pattern in 0..2 {
            let residues: Vec<u64> = (0..8 * t)
                .map(|i| match pattern {
                    0 => {
                        if i % 2 == 0 {
                            0
                        } else {
                            primes[i / t] - 1
                        }
                    }
                    _ => fixed_word(i as u64, 0x8c17) % primes[i / t],
                })
                .collect();
            let len = 3 * t + 3;
            let mut got = vec![0xdead_beefu64; len];
            crt_write_back_8(&residues, t, &mut got);
            let mut want = vec![0u64; 3 * t + 7];
            crt_write_back_8_reference(&residues, t, &mut want);
            assert_eq!(got[..], want[..len]);
        }
    }
}
