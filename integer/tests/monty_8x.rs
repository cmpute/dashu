//! End-to-end tests of the batched Montgomery type through the public API.
//!
//! The type is always compiled: on an x86-64 build with the `ifma-monty`
//! feature and an IFMA-capable CPU these tests exercise the SIMD kernel;
//! every other configuration runs the same assertions through the scalar
//! fallback, so the file stays green and meaningful on all targets.

use dashu_int::{monty::MontgomeryRepr, UBig};

/// Modulus bit sizes across the kernel dispatch table and outside it
/// (8/64 bit fall back to the scalar path, 155 bit is the smallest
/// unrolled shape, 3000 bit exceeds the largest one).
const NBIT_SIZES: &[usize] = &[
    8, 64, 155, 208, 413, 517, 621, 829, 1037, 1245, 1661, 2077, 3000,
];

/// Little-endian words -> hex -> UBig (keeps the harness independent of the
/// arithmetic under test).
fn ubig(words: &[u64]) -> UBig {
    let mut hex = String::with_capacity(words.len() * 16);
    for w in words.iter().rev() {
        hex.push_str(&format!("{w:016x}"));
    }
    UBig::from_str_radix(&hex, 16).unwrap()
}

fn gen_words(n: usize, seed: u64) -> Vec<u64> {
    let mut s = seed | 1;
    (0..n)
        .map(|_| {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            s
        })
        .collect()
}

fn odd_modulus(nbits: usize, seed: u64) -> UBig {
    let mut words = gen_words((nbits + 63) / 64, seed);
    words.truncate((nbits + 63) / 64);
    let last = words.len() - 1;
    let top_bit_pos = nbits - 1 - 64 * last;
    let top_mask = if top_bit_pos == 63 {
        u64::MAX
    } else {
        (1u64 << (top_bit_pos + 1)) - 1
    };
    words[last] = (words[last] | 1u64 << top_bit_pos) & top_mask;
    words[0] |= 1;
    ubig(&words)
}

fn random_lt(n_ub: &UBig, seed: u64) -> UBig {
    let len = n_ub.as_words().len();
    let n_top = *n_ub.as_words().last().unwrap();
    loop {
        let mut words = gen_words(len, seed.wrapping_add(1));
        // clamp the top word so the retry below succeeds quickly even for
        // tiny moduli
        let last = len - 1;
        words[last] %= n_top.max(1);
        let cand = ubig(&words);
        if cand < *n_ub {
            return cand;
        }
    }
}

/// reduce8 -> mul -> sqr -> pow must match the same chain on single lanes.
#[test]
fn chain_matches_single_lanes() {
    for (i, &nbits) in NBIT_SIZES.iter().enumerate() {
        let m = odd_modulus(nbits, 0x1000 + i as u64);
        let ring = MontgomeryRepr::new(m.clone());
        let xs: [UBig; 8] =
            core::array::from_fn(|j| random_lt(&m, 0x2000 + i as u64 * 31 + j as u64));
        let ys: [UBig; 8] =
            core::array::from_fn(|j| random_lt(&m, 0x3000 + i as u64 * 31 + j as u64));
        let es: [UBig; 8] =
            core::array::from_fn(|j| random_lt(&m, 0x4000 + i as u64 * 31 + j as u64));

        let mut vals = ring.reduce8(core::array::from_fn(|j| &xs[j]));
        vals.mul(&ring.reduce8(core::array::from_fn(|j| &ys[j])));
        vals.sqr();
        vals.pow(core::array::from_fn(|j| &es[j]));

        let got = vals.residues();
        for lane in 0..8 {
            let want = (ring.reduce(xs[lane].clone()) * ring.reduce(ys[lane].clone()))
                .sqr()
                .pow(&es[lane])
                .residue();
            assert_eq!(got[lane], want, "chain @{nbits} lane {lane}");
        }
    }
}

/// reduce8 reduces its inputs modulo the ring modulus.
#[test]
fn reduce_wraps_oversized_inputs() {
    let m = odd_modulus(413, 0x5000);
    let ring = MontgomeryRepr::new(m.clone());
    let x = &m * 3u32 + UBig::from(123u8);
    let vals = ring.reduce8([&x; 8]);
    assert!(vals.residues().iter().all(|r| r == &UBig::from(123u8)));
}

/// Ladder edge cases: zero and one exponents, small mixed exponents.
#[test]
fn pow_edge_cases() {
    let m = odd_modulus(517, 0x6000);
    let ring = MontgomeryRepr::new(m.clone());
    let xs: [UBig; 8] = core::array::from_fn(|j| random_lt(&m, 0x7000 + j as u64));
    let xr: [&UBig; 8] = core::array::from_fn(|j| &xs[j]);

    let mut vals = ring.reduce8(xr);
    vals.pow([&UBig::ZERO; 8]);
    assert!(vals.residues().iter().all(|r| r == &UBig::ONE));

    let mut vals = ring.reduce8(xr);
    vals.pow([&UBig::ONE; 8]);
    let got = vals.residues();
    for lane in 0..8 {
        assert_eq!(got[lane], xs[lane]);
    }

    let es: [UBig; 8] = core::array::from_fn(|i| UBig::from(i as u32));
    let mut vals = ring.reduce8(xr);
    vals.pow(core::array::from_fn(|i| &es[i]));
    let got = vals.residues();
    for lane in 0..8 {
        let mut want = UBig::ONE;
        let e = usize::try_from(es[lane].clone()).unwrap();
        for _ in 0..e {
            want = want * xs[lane].clone() % m.clone();
        }
        assert_eq!(got[lane], want, "small exponent lane {lane}");
    }
}

/// one8() starts at the identity; a mul chain accumulates the product.
#[test]
fn one8_identity_chain() {
    let m = odd_modulus(621, 0x8000);
    let ring = MontgomeryRepr::new(m.clone());
    let xs: [UBig; 8] = core::array::from_fn(|j| random_lt(&m, 0x9000 + j as u64));
    let xr: [&UBig; 8] = core::array::from_fn(|j| &xs[j]);

    let mut acc = ring.one8();
    for _ in 0..4 {
        acc.mul(&ring.reduce8(xr));
    }
    let got = acc.residues();
    for lane in 0..8 {
        let want = xs[lane].clone().pow(4) % m.clone();
        assert_eq!(got[lane], want, "identity chain lane {lane}");
    }
}

/// Independent exponents must not leak across lanes (the masked ladder's
/// whole point).
#[test]
fn lanes_stay_independent() {
    let m = odd_modulus(829, 0xa000);
    let ring = MontgomeryRepr::new(m.clone());
    let x = UBig::from(3u8);
    // lane j gets exponent j*2+1: distinct results, each checked exactly.
    let es: [UBig; 8] = core::array::from_fn(|j| UBig::from(j as u64 * 2 + 1));
    let mut vals = ring.reduce8([&x; 8]);
    vals.pow(core::array::from_fn(|j| &es[j]));
    let got = vals.residues();
    for (lane, g) in got.iter().enumerate() {
        let mut want = UBig::ONE;
        for _ in 0..(lane * 2 + 1) {
            want = want * x.clone() % m.clone();
        }
        assert_eq!(g, &want, "independence lane {lane}");
    }
}

/// Multiplying two batches from different rings panics.
#[test]
#[should_panic]
fn mul_cross_ring_panics() {
    let m1 = odd_modulus(413, 0xb000);
    let m2 = odd_modulus(413, 0xb001);
    let ring1 = MontgomeryRepr::new(m1);
    let ring2 = MontgomeryRepr::new(m2);
    let x = UBig::from(7u8);
    let mut a = ring1.reduce8([&x; 8]);
    let b = ring2.reduce8([&x; 8]);
    a.mul(&b);
}
