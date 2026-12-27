use super::super::testing::{fixed_residue, Ref};
use super::super::*;
use crate::test_utils::pattern_words;
use crate::UBig;
use alloc::vec;
use alloc::vec::Vec;

#[test]
fn test_pointwise_matches_ref() {
    // random canonical spectra; pointwise must equal ã·b̃ (and ã²) mod (2^N+1)
    for square in [false, true] {
        let p = Params {
            k_log: 2,
            k: 4,
            m: 2,
            s: 6,
        };
        let r = Ref::new(p.s);
        let stride = p.s + 1;
        let mut a_t: Vec<Word> = Vec::new();
        let mut b_t: Vec<Word> = Vec::new();
        let mut av: Vec<UBig> = Vec::new();
        let mut bv: Vec<UBig> = Vec::new();
        // fixed dense operands with sentinels and zeros taking part too
        let mut residues: Vec<Vec<Word>> = (0..p.k).map(|j| fixed_residue(&r, j, 0xD1B5)).collect();
        residues[1] = r.pack(&(&r.m - UBig::from(1u8)));
        let mut residues_b: Vec<Vec<Word>> = (0..p.k)
            .map(|j| fixed_residue(&r, j + p.k, 0xD1B5))
            .collect();
        residues_b[2] = r.pack(&UBig::from(0u8));
        residues_b[3] = r.pack(&(&r.m - UBig::from(1u8)));
        for j in 0..p.k {
            av.push(r.unpack(&residues[j]));
            bv.push(if square {
                av[j].clone()
            } else {
                r.unpack(&residues_b[j])
            });
            a_t.extend_from_slice(&residues[j]);
            if square {
                b_t.extend_from_slice(&residues[j]);
            } else {
                b_t.extend_from_slice(&residues_b[j]);
            }
        }
        let mut pw = vec![0 as Word; 2 * p.s + 2];
        let pw_scratch = pointwise_budget(p.s).size() / core::mem::size_of::<Word>();
        let mut alloc =
            crate::memory::MemoryAllocation::new(memory::array_layout::<Word>(pw_scratch + 16));
        let mut pw_mem = alloc.memory();
        let b_ref: Option<&[Word]> = if square { None } else { Some(&b_t) };
        pointwise_mul(&mut a_t, b_ref, &p, &mut pw, &mut pw_mem);
        for j in 0..p.k {
            let want = (&av[j] * &bv[j]) % &r.m;
            let got = r.unpack(&a_t[j * stride..(j + 1) * stride]);
            assert_eq!(got, want, "pointwise j={j} (a={} b={}) square={square}", av[j], bv[j]);
        }
    }
}

#[test]
fn test_fold_product() {
    // the lo − hi fold against the reference reduction
    for s in [2usize, 5, 9] {
        let r = Ref::new(s);
        let values = [
            UBig::ZERO,
            UBig::ONE,
            UBig::from(2u8),
            &r.m - UBig::from(2u8),
            &r.m - UBig::from(3u8),
            UBig::from_words(&pattern_words(s, 0x0123_4567_89ab_cdef)),
            UBig::from_words(&pattern_words(s, 0xfedc_ba98_7654_3211)),
            UBig::from_words(&alloc::vec![Word::MAX; s]),
        ];
        for a in &values {
            for b in &values {
                let product = a * b;
                let mut pw = vec![0 as Word; 2 * s];
                let w = product.as_words();
                pw[..w.len()].copy_from_slice(w); // leading zeros stay zero-filled
                let mut out = vec![0xCD as Word; s + 1];
                fold_product(&mut out, &pw, s);
                assert_eq!(r.unpack(&out), &product % &r.m, "fold s={s}");
            }
        }
    }
}
