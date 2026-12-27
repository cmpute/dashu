use super::*;
use crate::mul::ss::testing::{fixed_residue, scratch, Ref, W};
use crate::test_utils::pattern_words;
use crate::UBig;
use alloc::vec;
use alloc::vec::Vec;

#[test]
fn test_negate_mod() {
    for s in [2usize, 5] {
        let r = Ref::new(s);
        let mut cases: Vec<UBig> = vec![
            UBig::ZERO,
            UBig::ONE,
            UBig::from(2u8),
            &r.m - UBig::ONE,
            &r.m - UBig::from(2u8),
        ];
        for i in 0..24 {
            cases.push(r.unpack(&fixed_residue(&r, i, 0xA11CE)));
        }
        for a in &cases {
            if a.is_zero() {
                continue;
            }
            let mut out = r.pack(a);
            negate_in_place(&mut out);
            assert_eq!(r.unpack(&out), &(&r.m - a) % &r.m, "neg {a} (s={s})");
        }
    }
}

#[test]
fn test_mul_pow2() {
    for s in [2usize, 3, 5, 9] {
        let r = Ref::new(s);
        let n = (s as u64) * W;
        let exponents: Vec<u64> = [
            0,
            1,
            2,
            7,
            W - 1,
            W,
            W + 1,
            2 * W - 1,
            2 * W,
            2 * W + 1,
            n / 2,
            n / 2 + 1,
            n - W - 1,
            n - W,
            n - 1,
            n,
            n + 1,
            n + W - 1,
            n + W,
            2 * n - W,
            2 * n - 1,
            2 * n,
            2 * n + 1,
            3 * n + 17,
        ]
        .to_vec();

        // full residues: boundary values and fixed dense patterns
        let mut cases: Vec<Vec<Word>> = vec![
            r.pack(&UBig::ZERO),
            r.pack(&UBig::ONE),
            r.pack(&(&r.m - UBig::ONE)),
            r.pack(&(&r.m - UBig::from(2u8))),
        ];
        for i in 0..12 {
            cases.push(fixed_residue(&r, i + 8, 0xB0B));
        }
        for res in &cases {
            let v = r.unpack(res);
            for &t in &exponents {
                let mut out = vec![0xCD as Word; s + 1];
                let (mut unit, _) = scratch(s);
                mul_pow2(&mut out, res, t, &mut unit);
                assert_eq!(r.unpack(&out), r.rot(&v, t), "mul_pow2 v={v} t={t} (s={s})");
            }
        }

        // short operand blocks (zero-extended), fixed lengths and patterns
        for l in [1usize, 2, s / 2, s] {
            for step in [0x0101_0101_0101_0101u64, 0xfefc_badc_0de1_2345] {
                let w = pattern_words(l, step);
                let v = UBig::from_words(&w);
                for &t in &exponents {
                    let mut out = vec![0xCD as Word; s + 1];
                    let (mut unit, _) = scratch(s);
                    mul_pow2(&mut out, &w, t, &mut unit);
                    assert_eq!(r.unpack(&out), r.rot(&v, t), "mul_pow2 block v={v} t={t} (s={s})");
                }
            }
        }
    }
}

#[test]
fn test_sqrt2_mul_pow2() {
    for s in [2usize, 3, 5] {
        let r = Ref::new(s);
        let n = (s as u64) * W;
        let quarter = n / 4;
        let sqrt2 = (UBig::ONE << (3 * quarter as usize)) - (UBig::ONE << (quarter as usize));
        assert_eq!((&sqrt2 * &sqrt2) % &r.m, UBig::from(2u8), "sqrt2^2 (s={s})");
        let exponents: &[u64] = &[
            0,
            1,
            2,
            W - 1,
            W,
            quarter - 1,
            quarter,
            3 * quarter,
            n - 1,
            n,
            n + 1,
            2 * n - W,
            2 * n + 1,
            3 * n + 7,
        ];
        let mut cases: Vec<Vec<Word>> = vec![
            r.pack(&UBig::ZERO),
            r.pack(&UBig::ONE),
            r.pack(&(&r.m - UBig::ONE)),
            r.pack(&(&r.m - UBig::from(2u8))),
        ];
        for i in 0..8 {
            cases.push(fixed_residue(&r, i + 4, 0x5C47));
        }
        for res in &cases {
            let v = r.unpack(res);
            for &t in exponents {
                let mut out = vec![0xCD as Word; s + 1];
                let mut aux = vec![0xAB as Word; s + 1];
                let (mut unit, _) = scratch(s);
                sqrt2_mul_pow2(&mut out, res, t, &mut aux, &mut unit);
                let want = (r.rot(&v, t) * &sqrt2) % &r.m;
                assert_eq!(r.unpack(&out), want, "sqrt2 v={v} t={t} (s={s})");
            }
        }
        // short zero-extended operand blocks
        for l in [1usize, s / 2, s] {
            let w = pattern_words(l, 0x0123_4567_89ab_cdef);
            let v = UBig::from_words(&w);
            for &t in exponents {
                let mut out = vec![0xCD as Word; s + 1];
                let mut aux = vec![0xAB as Word; s + 1];
                let (mut unit, _) = scratch(s);
                sqrt2_mul_pow2(&mut out, &w, t, &mut aux, &mut unit);
                let want = (r.rot(&v, t) * &sqrt2) % &r.m;
                assert_eq!(r.unpack(&out), want, "sqrt2 block v={v} t={t} (s={s})");
            }
        }
    }
}

#[test]
fn test_add_mod_in_place() {
    for s in [2usize, 5] {
        let r = Ref::new(s);
        let values = [
            UBig::ZERO,
            UBig::ONE,
            UBig::from(2u8),
            &r.m - UBig::ONE,
            &r.m - UBig::from(2u8),
            UBig::from_words(&pattern_words(s, 0x0123_4567)),
        ];
        for a in &values {
            for b in &values {
                let mut out = r.pack(a);
                add_mod_in_place(&mut out, &r.pack(b));
                assert_eq!(r.unpack(&out), (a + b) % &r.m, "{a} + {b} (s={s})");
            }
        }
    }
}

mod butterfly;
