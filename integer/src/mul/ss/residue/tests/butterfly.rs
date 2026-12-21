use super::*;

#[test]
fn test_butterfly() {
    for s in [2usize, 3, 5, 9] {
        let r = Ref::new(s);
        let n = (s as u64) * W;
        let exponents: Vec<u64> = [
            0,
            1,
            63,
            W,
            65,
            n / 2,
            n / 2 + 1,
            n - 1,
            n,
            n + 1,
            2 * n - 1,
            2 * n,
            2 * n + 1,
            4 * n + 5,
        ]
        .to_vec();
        let pairs = [
            (0usize, 1usize),
            (1, 2),
            (2, 3),
            (3, 0),
            (4, 5),
            (5, 6),
            (6, 7),
            (7, 4),
        ];

        for &(ua, vb) in &pairs {
            let mut u = fixed_residue(&r, ua + 8, 0xF00D);
            let mut v = fixed_residue(&r, vb + 8, 0xF00D);
            let (uv, vv) = (r.unpack(&u), r.unpack(&v));
            for &t in &exponents {
                let (mut tmp, mut unit) = scratch(s);
                tmp.fill(0xAB);
                let (u0, v0) = (u.clone(), v.clone());
                butterfly(&mut u, &mut v, t, &mut tmp, &mut unit);
                let x = r.rot(&vv, t);
                let want_u = (&uv + &x) % &r.m;
                let want_v = (&uv + &r.m - &x) % &r.m;
                assert_eq!(r.unpack(&u), want_u, "u' u={uv} v={vv} t={t} (s={s})");
                assert_eq!(r.unpack(&v), want_v, "v' u={uv} v={vv} t={t} (s={s})");
                // the inputs are consumed: restore for the next exponent
                u = u0;
                v = v0;
            }
        }
    }
}

/// Boundary exponents at widths straddling [`BLOCK`]: the shape of the
/// pass follows `t mod W` (word shift and bit shift), and `s` decides
/// where the block loops end and the word-at-a-time tails begin.
#[test]
fn test_butterfly_exponent_sweep() {
    for s in [3usize, 4, 5, 9] {
        let r = Ref::new(s);
        let n = (s as u64) * W;
        let one = UBig::from(1u8);
        let operands = [
            UBig::from(0u8),
            one.clone(),
            &r.m - &one,
            // top-biased: the additions carry out of the low words
            (&r.m >> 1) + one.clone(),
            r.unpack(&fixed_residue(&r, 5, 0xB10C)),
        ];
        let exponents: Vec<u64> = vec![
            0,
            1,
            2,
            3,
            W / 4,
            W / 2,
            W - 3,
            W - 2,
            W - 1,
            W,
            W + 1,
            2 * W - 1,
            2 * W,
            2 * W + 1,
            n / 2,
            n - 1,
            n,
            n + 1,
            2 * n - 2,
            2 * n - 1,
            2 * n,
            2 * n + 1,
            4 * n + 5,
        ];
        for b in &operands {
            let v = r.pack(b);
            for &t in &exponents {
                let x = r.rot(b, t);
                for a in &operands {
                    let (mut u, mut v) = (r.pack(a), v.clone());
                    let (mut tmp, mut unit) = scratch(s);
                    butterfly(&mut u, &mut v, t, &mut tmp, &mut unit);
                    let want_u = (a + &x) % &r.m;
                    let want_v = (a + &r.m - &x) % &r.m;
                    assert_eq!(r.unpack(&u), want_u, "u' a={a} b={b} t={t} (s={s})");
                    assert_eq!(r.unpack(&v), want_v, "v' a={a} b={b} t={t} (s={s})");
                }
            }
        }
    }
}
