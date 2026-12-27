use super::super::*;
use super::common::*;
#[cfg(not(feature = "std"))]
use alloc::vec;
#[cfg(not(feature = "std"))]
use alloc::vec::Vec;

#[test]
fn test_fused_tail_matches_scalar_stages_fixed() {
    let field = Field::P0;
    let (omega, omega_inv) = omega_of(field);
    let p = field.modulus_u64();
    for &len in &[16usize, 256] {
        let input: Vec<f64> = pattern_input(field, len, 0x0ddb_a115)
            .into_iter()
            .map(|x| (x % p) as f64)
            .collect();
        for inverse in [false, true] {
            let mut table = vec![0.0; len - 1];
            build_stage_table(
                &mut table,
                len,
                field,
                if inverse { omega_inv } else { omega },
                inverse,
            );
            // Each level starts from its own copy of the input.
            let fused = at_test_levels!(simd => {
                let mut fused = input.clone();
                if inverse {
                    tail_dit(simd, &mut fused, len, &table, field);
                } else {
                    tail_dif(simd, &mut fused, len, &table, field);
                }
                fused
            });
            let mut scalar = input.clone();
            if inverse {
                for (m, h) in [(2usize, 1usize), (4, 2), (8, 4)] {
                    scalar_stage_dit(&mut scalar, len, m, h, field, &table[h - 1..2 * h - 1]);
                }
            } else {
                for (m, h) in [(8usize, 4usize), (4, 2), (2, 1)] {
                    scalar_stage_dif(&mut scalar, None, len, m, h, field, &table[h - 1..2 * h - 1]);
                }
            }
            assert_eq!(fused, scalar);
            assert!(fused.iter().all(|&v| (0.0..field.modulus()).contains(&v)));
        }
    }
}

#[test]
fn test_forward_matches_naive_dft_fixed() {
    for field in [Field::P0, Field::P1] {
        for (i, &len) in [4usize, 8, 24].iter().enumerate() {
            let input = pattern_input(field, len, 0xdead_beef_cafe_0001u64.wrapping_add(i as u64));
            let expected = naive_dft(&input, field);
            let buf = at_test_levels!(simd => {
                let mut buf = as_f64(&input);
                forward_impl(
                    simd,
                    &mut buf,
                    len,
                    field,
                    omega_of(field).0,
                    &mut vec![0.0; table_scratch_len(len)],
                );
                buf
            });
            let freq_at = |i: usize| -> usize {
                if len % 3 == 0 {
                    let s = len / 3;
                    3 * rev_index(i % s, s) + i / s
                } else {
                    rev_index(i, len)
                }
            };
            for i in 0..len {
                assert_eq!(buf[i], expected[freq_at(i)] as f64);
            }
        }
    }
}

#[test]
fn test_convolution_via_pointwise_fixed() {
    let field = Field::P0;
    let (omega, omega_inv) = omega_of(field);
    for (i, &len) in [8usize, 24].iter().enumerate() {
        let a = pattern_input(field, len, 0xdead_beef_cafe_0003u64.wrapping_add(i as u64));
        let b = pattern_input(field, len, 0xdead_beef_cafe_0004u64.wrapping_add(i as u64));
        let expected = naive_cyclic_conv(&a, &b, field);
        let fa = at_test_levels!(simd => {
            let mut fa = as_f64(&a);
            let mut fb = as_f64(&b);
            let mut scratch = vec![0.0; table_scratch_len(len)];
            forward_pair_impl(simd, &mut fa, &mut fb, len, field, omega, &mut scratch);
            pointwise_mul_impl(simd, &mut fa, &fb, len, field);
            inverse_impl(simd, &mut fa, len, field, omega_inv, &mut scratch);
            fa
        });
        for (i, &e) in expected.iter().enumerate() {
            assert_eq!(fa[i], e as f64);
        }
    }
}

#[test]
fn test_transform_short_stages_below_simd_width_fixed() {
    let field = Field::P0;
    let (omega, omega_inv) = omega_of(field);
    let len = 4;
    let input = pattern_input(field, len, 0xdead_beef_cafe_0006);
    let expected = naive_dft(&input, field);
    let buf = at_test_levels!(simd => {
        let mut buf = as_f64(&input);
        let mut scratch = vec![0.0; table_scratch_len(len)];
        forward_impl(simd, &mut buf, len, field, omega, &mut scratch);
        let forward = buf.clone();
        inverse_impl(simd, &mut buf, len, field, omega_inv, &mut scratch);
        (forward, buf)
    });
    for (i, &e) in expected.iter().enumerate() {
        assert_eq!(buf.0[rev_index(i, len)], e as f64);
    }
    assert_eq!(&buf.1[..len], &as_f64(&input)[..len]);
}
