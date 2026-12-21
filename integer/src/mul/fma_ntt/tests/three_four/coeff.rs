use super::super::*;

fn mul_limbs(a: &[u64; 2], b: &[u64; 2]) -> [u64; 4] {
    let mut out = [0u64; 4];
    for i in 0..2 {
        let mut carry = 0u128;
        for j in 0..2 {
            let t = u128::from(a[i]) * u128::from(b[j]) + u128::from(out[i + j]) + carry;
            out[i + j] = t as u64;
            carry = t >> 64;
        }
        out[i + 2] = carry as u64;
    }
    out
}

fn sub_one(mut v: [u64; 4]) -> [u64; 4] {
    for limb in v.iter_mut() {
        if *limb > 0 {
            *limb -= 1;
            break;
        }
        *limb = u64::MAX;
    }
    v
}

#[test]
fn test_four_prime_coeff_bound() {
    let b92 = four_prime_digit_bound(92);
    let d = mul_limbs(&[u64::MAX, (1u64 << 28) - 1], &[u64::MAX, (1u64 << 28) - 1]);
    let p01 = u128::from(P0) * u128::from(P1);
    let m0 = u128::from(p01 as u64) * u128::from(P2);
    let m1w = (m0 >> 64) + u128::from((p01 >> 64) as u64) * u128::from(P2);
    let l = [m0 as u64, m1w as u64, (m1w >> 64) as u64];
    let r0v = u128::from(l[0]) * u128::from(P3);
    let r1v = u128::from(l[1]) * u128::from(P3) + (r0v >> 64);
    let r2v = u128::from(l[2]) * u128::from(P3) + (r1v >> 64);
    let c_limbs = [r0v as u64, r1v as u64, r2v as u64, (r2v >> 64) as u64];
    let c_minus_1 = sub_one(c_limbs);
    let p0 = u128::from(b92) * u128::from(d[0]);
    let p1 = u128::from(b92) * u128::from(d[1]);
    let p2 = u128::from(b92) * u128::from(d[2]);
    let r1 = (p0 >> 64) + p1;
    let r2 = (r1 >> 64) + p2;
    let bd = [p0 as u64, r1 as u64, r2 as u64, (r2 >> 64) as u64];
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
    assert!(ge(&c_minus_1, &bd), "B * d <= C - 1 must hold");
    let mut bd1 = [0u64; 4];
    let mut carry = 0u128;
    for i in 0..4 {
        let s = u128::from(bd[i]) + u128::from(d[i]) + carry;
        bd1[i] = s as u64;
        carry = s >> 64;
    }
    assert!(ge(&bd1, &c_minus_1), "(B + 1) * d > C - 1 must hold");
}
