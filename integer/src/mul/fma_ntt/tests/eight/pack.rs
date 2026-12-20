use super::super::common::*;
use super::super::*;
use alloc::vec;
use alloc::vec::Vec;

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
    for (pi, field) in FIELDS.iter().enumerate() {
        let p = field.modulus_u64();
        assert_eq!(pow_mod(1 << 48, 2, p), R2[pi], "2^96 mod p{pi}");
        assert_eq!(pow_mod(1 << 48, 3, p), R3[pi], "2^144 mod p{pi}");
        // the production fold constants are two lane products off 2^48
        let r1 = (1u64 << 48) as f64;
        assert_eq!(field.to_u64(field.mulmod(r1, r1)), R2[pi]);
        assert_eq!(field.to_u64(field.mulmod(R2[pi] as f64, r1)), R3[pi]);

        // Boundary lengths covering `len % 3`, `len % 24`, and single/multi group shapes.
        for &n in &[
            1usize, 2, 3, 4, 5, 6, 7, 8, 9, 15, 16, 17, 23, 24, 25, 47, 48, 49, 95, 96, 97,
        ] {
            let operand = pattern_words(n, 0x1921_9219_2192_0193u64.wrapping_add(n as u64));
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
            let mut operand = operand;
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
