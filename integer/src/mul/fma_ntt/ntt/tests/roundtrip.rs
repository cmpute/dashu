use super::super::*;
use super::common::*;
#[cfg(not(feature = "std"))]
use alloc::vec;

#[test]
fn test_inverse_roundtrip_fixed() {
    for field in [Field::P0, Field::P1] {
        let (omega, omega_inv) = omega_of(field);
        for (i, &len) in [4usize, 24, 64].iter().enumerate() {
            let input = pattern_input(field, len, 0xdead_beef_cafe_0002u64.wrapping_add(i as u64));
            let buf = at_test_levels!(simd => {
                let mut buf = as_f64(&input);
                let mut scratch = vec![0.0; table_scratch_len(len)];
                forward_impl(simd, &mut buf, len, field, omega, &mut scratch);
                inverse_impl(simd, &mut buf, len, field, omega_inv, &mut scratch);
                buf
            });
            for (i, &x) in input.iter().enumerate() {
                assert_eq!(buf[i], x as f64);
            }
        }
    }
}

#[test]
fn test_table_transforms_match_oneshot_fixed() {
    let field = Field::P0;
    let (omega, omega_inv) = omega_of(field);
    for (i, &len) in [8usize, 32].iter().enumerate() {
        let input = pattern_input(field, len, 0xdead_beef_cafe_0005u64.wrapping_add(i as u64));
        let (buf1, buf2) = at_test_levels!(simd => {
            let mut scratch = vec![0.0; table_scratch_len(len)];
            let mut buf1 = as_f64(&input);
            forward_impl(simd, &mut buf1, len, field, omega, &mut scratch);
            inverse_impl(simd, &mut buf1, len, field, omega_inv, &mut scratch);
            let mut fwd_table = vec![0.0; len - 1];
            let mut inv_table = vec![0.0; len - 1];
            build_stage_table_impl(simd, &mut fwd_table, len, field, omega, false);
            build_stage_table_impl(simd, &mut inv_table, len, field, omega_inv, true);
            let mut buf2 = as_f64(&input);
            forward_with_table_impl(simd, &mut buf2, len, field, &fwd_table);
            inverse_with_table_impl(simd, &mut buf2, len, field, &inv_table);
            (buf1, buf2)
        });
        assert_eq!(buf1, buf2);
    }
}

#[test]
fn test_impulse_and_constant_fixed() {
    let field = Field::P0;
    let (omega, omega_inv) = omega_of(field);
    let p = field.modulus_u64();
    let len = 16;
    let mut scratch = vec![0.0; table_scratch_len(len)];
    let mut buf = vec![0.0f64; len];
    buf[0] = 1.0;
    forward(&mut buf, len, field, omega, &mut scratch);
    assert!(buf.iter().all(|&x| x == 1.0));

    let c = 123_456_789u64;
    let mut buf = vec![c as f64; len];
    forward(&mut buf, len, field, omega, &mut scratch);
    assert_eq!(buf[0], ((c as u128 * len as u128) % p as u128) as f64);
    assert!(buf[1..].iter().all(|&x| x == 0.0));
    inverse(&mut buf, len, field, omega_inv, &mut scratch);
    assert!(buf.iter().all(|&x| x == c as f64));
}

#[test]
fn test_inverse_power_of_two_mod_p_fixed() {
    let field = Field::P0;
    let p = field.modulus_u64();
    for k in [1u32, 16, 32] {
        let inv = inverse_power_of_two_mod_p(k, p);
        assert_eq!((inv as u128 * (1u128 << k)) % p as u128, 1);
        assert!(inv < p);
    }
}
