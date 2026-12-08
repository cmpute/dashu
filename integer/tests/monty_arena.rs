//! The arena of the Montgomery module: its operations against exact integer arithmetic, and
//! its Lucas sequences against the defining recurrence and a ladder written on the value API.

use dashu_base::{BitTest, DivRemEuclid};
use dashu_int::{
    monty::{MontgomeryArena, MontgomeryRepr},
    IBig, UBig,
};
use proptest::prelude::*;

/// Odd moduli covering the single-word, double-word and multi-word rings on every word size.
fn moduli() -> Vec<UBig> {
    vec![
        UBig::from(3u8),
        UBig::from(101u8),
        UBig::from(0x1234_5679u32),
        UBig::from(u64::MAX),
        UBig::from(u128::MAX),
        (UBig::ONE << 127) - UBig::ONE,
        (UBig::ONE << 160) + UBig::ONE,
        (UBig::ONE << 521) - UBig::ONE,
        // enough words for the sub-quadratic multiplication kernels
        (UBig::ONE << 3904) + UBig::ONE,
    ]
}

/// Representative residues for a modulus: the small ones, the edges of the range, and a few
/// interior values with different word lengths.
fn values(m: &UBig) -> Vec<UBig> {
    let half = m.clone() / 2u8;
    vec![
        UBig::ZERO,
        UBig::ONE,
        UBig::from(2u8),
        UBig::from(7u8),
        UBig::from(123u32),
        m.clone() - UBig::ONE,
        m.clone() - UBig::from(2u8),
        &half + UBig::ONE,
        &half / 3u8,
        m.clone() / 3u8,
        (&half / 8u8) * 5u8 + UBig::from(7u8),
    ]
}

/// `(p - k * c) mod m` for `p` and `c` below the modulus.
fn minus(p: &UBig, c: &UBig, k: u8, m: &UBig) -> UBig {
    (p + k * m - k * c) % m
}

/// Every operation of the arena on one triple of operands, against exact integer arithmetic.
/// The in-place forms run on a copy of their first operand.
fn check_operations(arena: &mut MontgomeryArena<'_>, m: &UBig, a: &UBig, b: &UBig, c: &UBig) {
    let (ra, rb, rc) = (a % m, b % m, c % m);
    let (product, square) = (&ra * &rb, ra.sqr());
    let (va, vb, vc) = (arena.value(a.clone()), arena.value(b.clone()), arena.value(c.clone()));
    let mut x = arena.new_value();

    arena.sqr_into(&mut x, &va);
    assert_eq!(x.residue(), &square % m, "sqr_into, a = {a}, m = {m}");
    let mut y = va.clone();
    arena.sqr_in_place(&mut y);
    assert_eq!(y.residue(), &square % m, "sqr_in_place, a = {a}, m = {m}");

    arena.mul_into(&mut x, &va, &vb);
    assert_eq!(x.residue(), &product % m, "mul_into, a = {a}, b = {b}, m = {m}");
    // the same value twice takes the squaring kernel
    arena.mul_into(&mut x, &va, &va);
    assert_eq!(x.residue(), &square % m, "mul_into, a = a, m = {m}");
    let mut y = va.clone();
    arena.mul_in_place(&mut y, &vb);
    assert_eq!(y.residue(), &product % m, "mul_in_place, a = {a}, b = {b}, m = {m}");

    arena.mul_sub_into(&mut x, &va, &vb, &vc);
    assert_eq!(x.residue(), minus(&product, &rc, 1, m), "mul_sub_into, m = {m}");
    arena.mul_sub_into(&mut x, &va, &va, &vc);
    assert_eq!(x.residue(), minus(&square, &rc, 1, m), "mul_sub_into square, m = {m}");
    let mut y = va.clone();
    arena.mul_sub_in_place(&mut y, &vb, &vc);
    assert_eq!(y.residue(), minus(&product, &rc, 1, m), "mul_sub_in_place, m = {m}");
    let mut y = va.clone();
    arena.sqr_sub_in_place(&mut y, &vc);
    assert_eq!(y.residue(), minus(&square, &rc, 1, m), "sqr_sub_in_place, m = {m}");

    arena.sqr_sub_dbl_into(&mut x, &va, &vc);
    assert_eq!(x.residue(), minus(&square, &rc, 2, m), "sqr_sub_dbl_into, m = {m}");
    let mut y = va.clone();
    arena.sqr_sub_dbl_in_place(&mut y, &vc);
    assert_eq!(y.residue(), minus(&square, &rc, 2, m), "sqr_sub_dbl_in_place, m = {m}");

    arena.add_into(&mut x, &va, &vb);
    assert_eq!(x.residue(), (&ra + &rb) % m, "add_into, m = {m}");
    arena.add_into(&mut x, &va, &va);
    assert_eq!(x.residue(), (&ra + &ra) % m, "add_into doubled, m = {m}");
    let mut y = va.clone();
    arena.add_in_place(&mut y, &vb);
    assert_eq!(y.residue(), (&ra + &rb) % m, "add_in_place, m = {m}");
    let mut y = va.clone();
    arena.dbl_in_place(&mut y);
    assert_eq!(y.residue(), (&ra + &ra) % m, "dbl_in_place, m = {m}");

    arena.sub_into(&mut x, &va, &vb);
    assert_eq!(x.residue(), (&ra + m - &rb) % m, "sub_into, m = {m}");
    let mut y = va.clone();
    arena.sub_in_place(&mut y, &vb);
    assert_eq!(y.residue(), (&ra + m - &rb) % m, "sub_in_place, m = {m}");
    let mut y = va.clone();
    arena.neg_in_place(&mut y);
    assert_eq!(y.residue(), (m - &ra) % m, "neg_in_place, m = {m}");

    // comparison, the zero test and copying
    arena.sqr_into(&mut x, &va);
    let mut y = arena.new_value();
    y.clone_from(&x);
    assert_eq!(y, x, "clone_from, m = {m}");
    assert_eq!(x.is_zero(), ra.is_zero(), "is_zero, m = {m}");
    arena.sub_in_place(&mut x, &y);
    assert!(x.is_zero(), "sub_in_place, m = {m}");
}

#[test]
fn operations_match_exact_arithmetic() {
    for m in moduli() {
        let ring = MontgomeryRepr::new(m.clone());
        let mut arena = ring.arena();
        let vs = values(&m);
        for a in &vs {
            for b in &vs {
                for c in vs.iter().take(4) {
                    check_operations(&mut arena, &m, a, b, c);
                }
            }
        }
    }
}

/// An odd modulus of 2 to 12 words.
fn odd_modulus() -> impl Strategy<Value = UBig> {
    prop::collection::vec(any::<dashu_int::Word>(), 2..12).prop_map(|mut words| {
        *words.last_mut().unwrap() |= 1;
        words[0] |= 1;
        UBig::from_words(&words)
    })
}

/// A number of at most 12 words.
fn operand() -> impl Strategy<Value = UBig> {
    prop::collection::vec(any::<dashu_int::Word>(), 0..12)
        .prop_map(|words| UBig::from_words(&words))
}

proptest! {
    #![proptest_config(ProptestConfig { cases: 128, ..Default::default() })]

    /// The operations on random operands: every ring size class, and operands from a single
    /// word up to the full length of the ring.
    #[test]
    fn operations_match_exact_arithmetic_random(
        m in odd_modulus(),
        a in operand(),
        b in operand(),
        c in operand(),
    ) {
        let ring = MontgomeryRepr::new(m.clone());
        check_operations(&mut ring.arena(), &m, &a, &b, &c);
    }
}

/// `(U_k, V_k, Q^k)` by the `(U, V)` ladder on the value API: the second opinion, which takes
/// any index. It starts from `(U_1, V_1, Q)` and reads the index from the top.
fn lucas_by_value_api(ring: &MontgomeryRepr, p: i64, q: i64, k: &UBig) -> (UBig, UBig, UBig) {
    let (mut u, mut v, mut qk) = (ring.reduce(1u8), ring.reduce(p), ring.reduce(q));
    let (pp, d) = (ring.reduce(p), ring.reduce(p as i128 * p as i128 - 4 * q as i128));
    // 2^-1 = (n + 1) / 2
    let n = ring.reduce(1u8).modulus();
    let (half, qq) = (ring.reduce(&(&n + UBig::ONE) >> 1usize), ring.reduce(q));
    for i in (0..k.bit_len() - 1).rev() {
        let (v_squared, qk_squared) = (v.sqr(), qk.sqr());
        u = &u * &v;
        v = v_squared - qk.dbl();
        qk = qk_squared;
        if k.bit(i) {
            // U_{2j+1} = (P·U_{2j} + V_{2j}) / 2 and V_{2j+1} = (D·U_{2j} + P·V_{2j}) / 2
            let sum = &pp * &u + &v;
            let mixed = &d * &u + &pp * &v;
            u = &sum * &half;
            v = &mixed * &half;
            qk = &qk * &qq;
        }
    }
    (u.residue(), v.residue(), qk.residue())
}

/// Assert that the arena's Lucas terms are the residues `(u, v, qk)` modulo its ring's modulus.
fn check_lucas(
    arena: &mut MontgomeryArena<'_>,
    p: i64,
    q: i64,
    k: &UBig,
    (u, v, qk): (UBig, UBig, UBig),
) {
    let (got_u, got_v, got_qk) = arena.lucas_uv(p, q, k);
    let modulus = arena.ring().reduce(1u8).modulus();
    assert_eq!(
        (got_u.residue(), got_v.residue(), got_qk.residue()),
        (u, v, qk),
        "P = {p}, Q = {q}, k = {k}, n = {modulus}"
    );
}

/// `(x mod n, y mod n, z mod n)` in `[0, n)`, for terms of any sign.
fn reduced_terms(x: &IBig, y: &IBig, z: &IBig, n: &IBig) -> (UBig, UBig, UBig) {
    (x.div_rem_euclid(n).1, y.div_rem_euclid(n).1, z.div_rem_euclid(n).1)
}

/// The terms `(U_k, V_k, Q^k)` of the recurrence with `k` from 0 to `k_max`, reduced by `n`.
///
/// The state is `(X_i, X_{i+1})` for both sequences: the step consumes the older term.
fn recurrence_reduced(p: i64, q: i64, k_max: usize, n: &IBig) -> Vec<(UBig, UBig, UBig)> {
    let (mut u, mut u_next) = (IBig::ZERO, IBig::ONE);
    let (mut v, mut v_next) = (IBig::from(2), IBig::from(p));
    let mut qk = IBig::ONE;
    let mut terms = Vec::with_capacity(k_max + 1);
    for _ in 0..=k_max {
        terms.push(reduced_terms(&u, &v, &qk, n));
        (u, u_next) = (u_next.clone(), &u_next * p - &u * q);
        (v, v_next) = (v_next.clone(), &v_next * p - &v * q);
        qk *= q;
    }
    terms
}

/// The Lucas terms against the defining recurrence over the integers, for small moduli —
/// primes and composites, so that the discriminant is sometimes a unit and sometimes shares a
/// factor with the modulus — and every shape of the parameters: `P = ±1`, a larger `|P|`, a
/// positive or negative `Q`, and the degenerate discriminant `D = 0` of `(P, Q) = (2, 1)`.
#[test]
fn lucas_matches_the_defining_recurrence() {
    let parameters = [
        (1, -1),
        (1, 1),
        (1, 2),
        (1, 0),
        (2, -1),
        (2, 1),
        (-1, 3),
        (3, 2),
        (-5, -7),
        (7, -4),
        (12, 9),
        (-13, -11),
    ];
    // 105 = 3·5·7 and 1155 = 3·5·7·11 share factors with the discriminants 5, 8 and 21.
    for n in [101u64, 15, 105, 9, 505, 77, 1155] {
        let ring = MontgomeryRepr::new(UBig::from(n));
        let mut arena = ring.arena();
        let terms = |p, q| recurrence_reduced(p, q, 100, &IBig::from(n));
        for (p, q) in parameters {
            for (k, expected) in terms(p, q).into_iter().enumerate() {
                check_lucas(&mut arena, p, q, &UBig::from(k as u32), expected);
            }
        }
    }
}

/// The Lucas terms in the multi-word rings against the defining recurrence: primes, and
/// composites whose factor 5 or 8 is shared with the discriminant of the first parameter sets.
#[test]
fn lucas_matches_the_defining_recurrence_large() {
    let m127 = (UBig::ONE << 127) - UBig::ONE;
    for m in [
        (UBig::ONE << 160) + UBig::ONE,
        m127.clone(),
        &m127 * 5u8,
        &m127 * 15u8,
        m127.sqr(),
    ] {
        let ring = MontgomeryRepr::new(m.clone());
        let mut arena = ring.arena();
        for (p, q) in [(1, -1), (2, -1), (3, 2), (-5, -7), (1, 2)] {
            let terms = recurrence_reduced(p, q, 100, &IBig::from(m.clone()));
            for k in [0usize, 1, 2, 3, 17, 64, 65, 100] {
                check_lucas(&mut arena, p, q, &UBig::from(k as u32), terms[k].clone());
            }
        }
    }
}

/// Indices of several words, beyond what the recurrence reaches in reasonable time, against
/// the ladder on the value API.
#[test]
fn lucas_matches_the_value_api_ladder() {
    let m521 = (UBig::ONE << 521) - UBig::ONE;
    let indices = [
        UBig::from(1u32 << 20),
        UBig::from(u64::MAX) - UBig::ONE,
        UBig::from(10u8).pow(40),
        &m521 / 3u8,
        (&m521 >> 7usize) * 9u8 + UBig::from(5u8),
    ];
    for m in [
        (UBig::ONE << 160) + UBig::ONE,
        m521,
        (UBig::ONE << 3904) + UBig::ONE,
    ] {
        let ring = MontgomeryRepr::new(m.clone());
        let mut arena = ring.arena();
        for (p, q) in [(1, -1), (-1, 2), (4, 3), (-7, -5)] {
            for k in &indices {
                check_lucas(&mut arena, p, q, k, lucas_by_value_api(&ring, p, q, k));
            }
        }
    }
}

/// The chain a strong Lucas test walks after the ladder — `V ← V² − 2Q^k` and `Q^k ← (Q^k)²`,
/// on the arena's fused operations — reaches the terms of the doubled index, and the terms
/// keep the identity `V_k² − D·U_k² = 4Q^k` at every step.
#[test]
fn strong_lucas_chain() {
    let m127 = (UBig::ONE << 127) - UBig::ONE;
    for m in [
        UBig::from(317u32),
        UBig::from(505u32),
        (&m127 << 1usize) + UBig::ONE,
    ] {
        let ring = MontgomeryRepr::new(m.clone());
        let mut arena = ring.arena();
        // n - 1 = d·2^s with d odd
        let n_minus_1 = m.clone() - UBig::ONE;
        let s = n_minus_1.trailing_zeros().unwrap();
        let d = &n_minus_1 >> s;
        for (p, q) in [(1, -1), (1, 2), (2, -1), (-5, -7)] {
            let d_value = arena.value(p as i128 * p as i128 - 4 * q as i128);
            let (mut u, mut v, mut qk) = arena.lucas_uv(p, q, &d);
            let (mut left, mut right, mut aux) =
                (arena.new_value(), arena.new_value(), arena.new_value());
            let mut index = d.clone();
            for k in 0..=s {
                // V_k² − D·U_k² = 4·Q^k
                arena.sqr_into(&mut left, &v);
                arena.sqr_into(&mut right, &u);
                arena.mul_in_place(&mut right, &d_value);
                arena.sub_in_place(&mut left, &right);
                aux.clone_from(&qk);
                arena.dbl_in_place(&mut aux);
                arena.dbl_in_place(&mut aux);
                assert_eq!(left, aux, "identity at index {index}, P = {p}, Q = {q}, m = {m}");

                if k < s {
                    // (U_k, V_k, Q^k) → (U_{2k}, V_{2k}, Q^{2k})
                    arena.mul_into(&mut aux, &u, &v);
                    arena.sqr_sub_dbl_in_place(&mut v, &qk);
                    arena.sqr_in_place(&mut qk);
                    u.clone_from(&aux);
                    index = &index + &index;
                    assert_eq!(
                        arena.lucas_uv(p, q, &index),
                        (u.clone(), v.clone(), qk.clone()),
                        "chain at index {index}, P = {p}, Q = {q}, m = {m}"
                    );
                }
            }
        }
    }
}

/// Values move between the arena and the value API, and a ring accepts the values of its own
/// Montgomery form only.
#[test]
fn conversion_with_montgomery_values() {
    for m in moduli() {
        let ring = MontgomeryRepr::new(m.clone());
        let mut arena = ring.arena();
        assert!(std::ptr::eq(arena.ring(), &ring));

        let a = ring.reduce(12345u32);
        // Montgomery → Value → Montgomery keeps the value
        let v = arena.value(a.clone());
        assert_eq!(v.to_montgomery(), a);
        assert_eq!(v.ring().reduce(1u8).modulus(), m);
        // a value already in the ring is left as it is
        assert_eq!(ring.reduce(a.clone()), a);
        // the value API continues from an arena value
        let cube = v.to_montgomery().pow(&UBig::from(3u8));
        assert_eq!(cube.residue(), UBig::from(12345u32).pow(3) % &m);
        assert_eq!(arena.value(cube.clone()).to_montgomery(), cube);

        // `set` replaces the value in place, and `clone_from` copies into the storage
        let b = ring.reduce(&m - UBig::ONE);
        let (mut v, mut w) = (v, arena.new_value());
        arena.set(&mut v, b.clone());
        assert_eq!(v.to_montgomery(), b);
        w.clone_from(&v);
        assert_eq!(w, v);
    }
}

/// The formatting of a value shows its residue and the modulus, like a `Montgomery` value.
#[test]
fn formatting() {
    let ring = MontgomeryRepr::new(UBig::from(101u8));
    let arena = ring.arena();
    let v = arena.value(96u8);
    assert_eq!(format!("{v}"), "96 (mod 101)");
    assert_eq!(format!("{v:?}"), "96 (mod 101)");
    assert_eq!(
        format!("{v:#?}"),
        "Montgomery {\n    residue: 96 (digits: 2, bits: 7),\n    modulus: 101 (digits: 3, bits: 7),\n}"
    );
    assert_eq!(format!("{arena:?}"), "MontgomeryArena { modulus: 101 }");
}

/// An operation on a value of another ring panics, on every size class.
#[test]
fn mixed_rings_panic() {
    let (r1, r2) = (MontgomeryRepr::new(UBig::from(101u8)), MontgomeryRepr::new(UBig::from(103u8)));
    let (mut a1, a2) = (r1.arena(), r2.arena());
    let (mut x, y) = (a1.value(5u8), a2.value(6u8));
    macro_rules! assert_panics {
        ($e:expr) => {
            assert!(std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                let _ = $e;
            }))
            .is_err())
        };
    }

    assert_panics!(a1.mul_in_place(&mut x, &y));
    assert_panics!(a1.mul_into(&mut x, &y, &y));
    assert_panics!(a1.add_in_place(&mut x, &y));
    assert_panics!(a1.set(&mut x, y.to_montgomery()));
    assert_panics!(x == y);
    assert_panics!(r1.reduce(y.to_montgomery()));
    // a value is unaffected by a rejected operation
    assert_eq!(x.residue(), UBig::from(5u8));
}
