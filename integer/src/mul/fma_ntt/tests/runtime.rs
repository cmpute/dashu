use super::common::*;
use super::*;
use alloc::vec;

#[test]
fn test_garner_lane_matches_scalar_fixed() {
    let t = 4usize;
    let b = 45u32;
    let residues = [P0 - 1, P1, 0, P1 - 1, P1 - 1, 0, 1, 12_345];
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
fn test_garner_three_congruences_fixed() {
    let reduce = |limbs: &[u64; 3], m: u64| -> u64 {
        let t1 = ((1u128 << 64) % u128::from(m)) as u64;
        let t2 = ((u128::from(t1) * u128::from(t1)) % u128::from(m)) as u64;
        let v = u128::from(limbs[0])
            + u128::from(limbs[1]) * u128::from(t1)
            + u128::from(limbs[2]) * u128::from(t2);
        (v % u128::from(m)) as u64
    };
    for (r0, r1, r2) in [(0, 0, 0), (P0 - 1, P1 - 1, P2 - 1), (1, 2, 3)] {
        let limbs = garner_three(r0, r1, r2);
        assert!(limbs[2] < 1 << 30);
        assert_eq!(reduce(&limbs, P0), r0);
        assert_eq!(reduce(&limbs, P1), r1);
        assert_eq!(reduce(&limbs, P2), r2);
    }
}

#[test]
fn test_garner_two_boundaries() {
    let p0 = u128::from(P0);
    let p1 = u128::from(P1);
    let capacity = p0 * p1;
    assert_eq!(garner_two(0, 0), 0);
    assert_eq!(garner_two(P0 - 1, P1 - 1), capacity - 1);
    assert_eq!(garner_two(0, (p0 % p1) as u64), p0);
    assert_eq!(garner_two((p1 % p0) as u64, 0), p1);
    for i in 0..64u64 {
        let r0 = fixed_word(i, 0x401) % P0;
        let r1 = fixed_word(i + 64, 0x402) % P1;
        let v = garner_two(r0, r1);
        assert!(v < capacity);
        assert_eq!(v % u128::from(P0), u128::from(r0));
        assert_eq!(v % u128::from(P1), u128::from(r1));
    }
}
