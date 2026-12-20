//! Integration tests for `MontgomeryRepr::lucas_uv`.

mod helpers;
use dashu_base::{BitTest, DivRemEuclid};
use dashu_int::{monty::MontgomeryRepr, IBig, UBig, Word};
use helpers::{lucas_by_value_api, monty_residues as residues};

/// Reduced Lucas terms `(U_k, V_k, Q^k) mod n` computed directly from the defining recurrence
/// `X_{k+1} = P·X_k − Q·X_{k−1}` in exact `IBig` arithmetic.
fn lucas_by_recurrence(n: &UBig, p: i32, q: i32, max_k: usize) -> Vec<(UBig, UBig, UBig)> {
    let n_ibig = IBig::from(n.clone());
    let rem = |x: &IBig| -> UBig { x.div_rem_euclid(&n_ibig).1 };
    let p_mod = IBig::from(rem(&IBig::from(p)));
    let q_mod = IBig::from(rem(&IBig::from(q)));

    let mut out = Vec::with_capacity(max_k + 1);
    let (mut u_cur, mut u_next) = (IBig::ZERO, IBig::ONE);
    let (mut v_cur, mut v_next) = (IBig::from(2u8) % &n_ibig, p_mod.clone());
    let mut qk = IBig::ONE;

    for _ in 0..=max_k {
        out.push((rem(&u_cur), rem(&v_cur), rem(&qk)));
        let u_after = IBig::from(rem(&(&p_mod * &u_next - &q_mod * &u_cur)));
        let v_after = IBig::from(rem(&(&p_mod * &v_next - &q_mod * &v_cur)));
        u_cur = u_next;
        u_next = u_after;
        v_cur = v_next;
        v_next = v_after;
        qk = IBig::from(rem(&(&qk * &q_mod)));
    }
    out
}

/// Fixed small-index values across the three representation classes, independent of word
/// width: Fibonacci `U_k(1,-1)`/`V_k(1,-1)` and Pell `U_k(2,-1)`/`V_k(2,-1)` modulo a
/// single-word, double-word and multi-word modulus.
#[test]
fn lucas_small_indices_across_size_classes() {
    const FIBONACCI: [u32; 13] = [0, 1, 1, 2, 3, 5, 8, 13, 21, 34, 55, 89, 144];
    const LUCAS: [u32; 13] = [2, 1, 3, 4, 7, 11, 18, 29, 47, 76, 123, 199, 322];
    const PELL: [u32; 6] = [0, 1, 2, 5, 12, 29];
    const PELL_LUCAS: [u32; 6] = [2, 2, 6, 14, 34, 82];

    let word_bits = Word::BITS as usize;
    let moduli = [
        UBig::from(101u8),
        (UBig::ONE << (word_bits * 3 / 2)) | UBig::ONE,
        (UBig::ONE << (3 * word_bits)) + UBig::from(19u8),
    ];

    for m in &moduli {
        let ring = MontgomeryRepr::new(m.clone());
        // k = 0 and k = 1
        assert_eq!(
            residues(ring.lucas_uv(1, -1, &UBig::ZERO)),
            (UBig::ZERO, UBig::from(2u8), UBig::ONE)
        );
        assert_eq!(
            residues(ring.lucas_uv(1, -1, &UBig::ONE)),
            (UBig::ONE, UBig::ONE, m - UBig::ONE)
        );
        assert_eq!(
            residues(ring.lucas_uv(-2, 7, &UBig::ONE)),
            (UBig::ONE, m - UBig::from(2u8), UBig::from(7u8))
        );

        // Fibonacci & Pell across k = 2..
        for k in 2..13 {
            let expected = (
                UBig::from(FIBONACCI[k]) % m,
                UBig::from(LUCAS[k]) % m,
                if k % 2 == 0 { UBig::ONE } else { m - UBig::ONE },
            );
            assert_eq!(
                residues(ring.lucas_uv(1, -1, &UBig::from(k as u32))),
                expected,
                "m = {m:?}, k = {k}"
            );
        }
        for k in 2..6 {
            let expected = (
                UBig::from(PELL[k]) % m,
                UBig::from(PELL_LUCAS[k]) % m,
                if k % 2 == 0 { UBig::ONE } else { m - UBig::ONE },
            );
            assert_eq!(
                residues(ring.lucas_uv(2, -1, &UBig::from(k as u32))),
                expected,
                "m = {m:?}, k = {k}"
            );
        }
    }
}

/// Against the defining linear recurrence on small prime and composite moduli, hitting V-chain,
/// ladder fallback (`gcd(D, m) > 1`), `D ≡ 0`, and extreme `i32` parameters.
#[test]
fn lucas_matches_defining_recurrence_small() {
    let moduli: [u32; 9] = [3, 5, 9, 15, 77, 101, 105, 505, 1155];
    let params = [
        (0, 0),
        (0, 1),
        (0, -1),
        (0, 3),
        (1, 0),
        (1, 1),
        (1, -1),
        (1, 2),
        (1, -2),
        (1, 3),
        (1, -3),
        (1, 4),
        (1, -4),
        (1, -6), // D = 25 -> shares factor 5 with 5, 15, 105, 505, 1155
        (-1, -1),
        (-1, 2),
        (2, 1),  // D = 0
        (2, -1), // Pell
        (-2, 3),
        (3, 5),
        (-5, 7),
        (100_000, -70_000),
        (i32::MIN, i32::MIN),
        (i32::MIN, i32::MAX),
        (i32::MAX, i32::MIN),
        (i32::MAX, i32::MAX),
    ];

    for m in moduli {
        let m_big = UBig::from(m);
        let ring = MontgomeryRepr::new(m_big.clone());
        for &(p, q) in &params {
            let expected = lucas_by_recurrence(&m_big, p, q, 32);
            for (k, exp) in expected.iter().enumerate() {
                let got = residues(ring.lucas_uv(p, q, &UBig::from(k as u32)));
                assert_eq!(&got, exp, "m = {m}, p = {p}, q = {q}, k = {k}");
            }
        }
    }
}

/// Against the defining recurrence across Single, Double, and Large moduli, including composites
/// sharing factors with `D`, extreme normalization shifts, and large `i32` parameters.
#[test]
fn lucas_matches_defining_recurrence_large() {
    let word_bits = Word::BITS as usize;
    let m127 = (UBig::ONE << 127) - UBig::ONE;
    let m521 = (UBig::ONE << 521) - UBig::ONE;
    let moduli = [
        UBig::from(u64::MAX),
        UBig::from(u128::MAX),
        m127.clone(),
        &m127 * 5u8,
        &m127 * 15u8,
        m127.sqr(),
        (UBig::ONE << (3 * word_bits)) - UBig::ONE, // norm_shift == 0
        (UBig::ONE << (3 * word_bits)) + UBig::ONE, // norm_shift == WORD_BITS - 1
        m521,
    ];
    let params = [
        (0, 0),
        (1, 0),
        (1, 1),
        (1, -1),
        (1, 2),
        (1, -3),
        (1, 4),
        (1, -6),
        (-1, 2),
        (2, 1),
        (2, -1),
        (-2, -3),
        (7, -11),
        (100_000, -70_000),
        (i32::MIN, i32::MAX),
        (i32::MAX, i32::MIN),
    ];

    for m in &moduli {
        let ring = MontgomeryRepr::new(m.clone());
        for &(p, q) in &params {
            let expected = lucas_by_recurrence(m, p, q, 24);
            for (k, exp) in expected.iter().enumerate() {
                let got = residues(ring.lucas_uv(p, q, &UBig::from(k as u32)));
                assert_eq!(&got, exp, "m = {m:?}, p = {p}, q = {q}, k = {k}");
            }
        }
    }
}

/// Cross-check against the independent value-API ladder on large multi-word indices `k`
/// (sparse, dense, alternating, and `(m + 1) >> s`).
#[test]
fn lucas_matches_value_api_large_indices() {
    let m127 = (UBig::ONE << 127) - UBig::ONE;
    let m521 = (UBig::ONE << 521) - UBig::ONE;
    let moduli = [
        UBig::from(1_000_000_007u32),
        UBig::from(u64::MAX),
        UBig::from(u128::MAX),
        m127.clone(),
        &m127 * 15u8,
        (UBig::ONE << 256) - UBig::from(189u8),
        m521,
    ];
    let params = [
        (1, -1),
        (1, 2),
        (1, -3),
        (1, 4),
        (1, -6),
        (2, -1),
        (-1, 5),
        (13, -17),
        (100_000, -70_000),
        (i32::MIN, i32::MAX),
    ];

    for m in &moduli {
        let ring = MontgomeryRepr::new(m.clone());
        let n_plus_1 = m + UBig::ONE;
        let s = n_plus_1.trailing_zeros().unwrap();
        let indices = [
            UBig::from(0x5555_5555_aaaa_aaaau64),
            (UBig::ONE << 64) - UBig::ONE,
            (UBig::ONE << 128) + UBig::from(0xdead_beefu32),
            &n_plus_1 >> s,
            (UBig::ONE << 257) - UBig::from(17u8),
        ];

        for &(p, q) in &params {
            for k in &indices {
                let got = residues(ring.lucas_uv(p, q, k));
                let exp = residues(lucas_by_value_api(&ring, p, q, k));
                assert_eq!(got, exp, "m = {m:?}, p = {p}, q = {q}, k = {k:?}");
            }
        }
    }
}

/// Strong Lucas probable-prime check built directly on `MontgomeryRepr::lucas_uv`: primes pass
/// and known Carmichael numbers, base-2 pseudoprimes, and large composites fail.
#[test]
fn strong_lucas_primality_sanity() {
    use dashu_base::{Gcd, SquareRootRem};
    use num_modular::ModularSymbols;

    fn strong_lucas(n: &UBig) -> bool {
        if n.sqrt_rem().1.is_zero() {
            return false;
        }
        let minus_one: i8 = if n.bit(1) { -1 } else { 1 };
        let (mut d_abs, mut neg) = (5u32, false);
        let q: i32 = loop {
            let j = UBig::from(d_abs).checked_jacobi(n).unwrap();
            let signed = if neg { minus_one * j } else { j };
            if signed == -1 {
                let d = if neg { -(d_abs as i32) } else { d_abs as i32 };
                break (1 - d) / 4;
            }
            if signed == 0 && Gcd::gcd(&UBig::from(d_abs), n) < *n {
                return false;
            }
            d_abs += 2;
            neg = !neg;
        };

        let ring = MontgomeryRepr::new(n.clone());
        let n_plus_1 = n + UBig::ONE;
        let s = n_plus_1.trailing_zeros().unwrap();
        let (u, mut v, mut qk) = ring.lucas_uv(1, q, &(&n_plus_1 >> s));
        if u.is_zero() {
            return true;
        }
        for _ in 0..s {
            if v.is_zero() {
                return true;
            }
            let (v2, qk2) = (v.sqr(), qk.sqr());
            v = v2 - qk.dbl();
            qk = qk2;
        }
        false
    }

    let m61 = (UBig::ONE << 61) - UBig::ONE;
    let m89 = (UBig::ONE << 89) - UBig::ONE;
    let m127 = (UBig::ONE << 127) - UBig::ONE;
    let m521 = (UBig::ONE << 521) - UBig::ONE;
    let m607 = (UBig::ONE << 607) - UBig::ONE;

    for p in [
        UBig::from(101u32),
        UBig::from(1_000_000_007u32),
        m61,
        m89.clone(),
        m127.clone(),
        m521,
        m607,
    ] {
        assert!(strong_lucas(&p), "prime {p:?} failed strong Lucas");
    }

    for c in [
        UBig::from(561u32),
        UBig::from(1105u32),
        UBig::from(1729u32),
        UBig::from(2047u32),
        UBig::from(3277u32),
        UBig::from(4033u32),
        m89.sqr(),
        &m127 * &m89,
    ] {
        assert!(!strong_lucas(&c), "composite {c:?} passed strong Lucas");
    }
}
