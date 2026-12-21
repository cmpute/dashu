use super::super::*;
use alloc::vec;

#[test]
fn test_pack92_pack64_canonical_fixed() {
    for field in [Field::P0, Field::P1, Field::P2, Field::P3] {
        let p = field.modulus_u64();
        let d = (1u64 << 50) - p;
        let a = p / d;
        let lo = (1u64 << 50) - 1;
        let words = vec![lo | ((a & ((1 << 14) - 1)) << 50), a >> 14];
        let mut out = [0.0f64; 4];
        pack_operand(&mut out, &words, Packing::Four92, field);
        let want = ((u128::from(a) << 50 | u128::from(lo)) % u128::from(p)) as f64;
        assert_eq!(out[0], want, "pack92 counterexample high={a}");
        assert!(out[0] < p as f64);

        let cases = [
            [0u64, 0, 0],
            [u64::MAX, u64::MAX, u64::MAX],
            [(1 << 50) - 1, (1 << 50) - 1, (1 << 50) - 1],
            [1 << 63, 1 << 32, 1 << 49],
        ];
        for &[w0, w1, w2] in &cases {
            let words = vec![w0, w1, w2];
            pack_operand(&mut out, &words, Packing::Four92, field);
            for (i, &r) in out.iter().enumerate().take(2) {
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

        for &x in &[u64::MAX, p - 1, p, p + 1, (1 << 63) + (1 << 49)] {
            let mut out64 = [0.0f64; 1];
            pack_operand(&mut out64, &[x], Packing::Three64, field);
            assert_eq!(out64[0], (x % p) as f64);
            assert!(out64[0] < p as f64);
        }
    }
}
