//! The two transform sweeps over the spectrum of residues.
//!
//! The forward transform is a decimation-in-frequency sweep: natural order
//! in, bit-reversed order out. The inverse is a decimation-in-time sweep:
//! bit-reversed order in (matching the forward transform's output), natural
//! order out. Composed around the pointwise products, the bit-reversals
//! cancel.
//!
//! # Memory traffic
//!
//! A level of a transform streams the whole spectrum, so once the spectra
//! outgrow the caches every level would cost a pass through main memory. The
//! levels are therefore visited in a cache-blocked order ([`fuse_levels`]):
//! those pairing residues from all over the spectrum run on groups that stay
//! cached, the others on blocks of neighbours.

use crate::arch::word::Word;

use super::{residue::butterfly_at, Params, BLOCK_WORDS};

/// `j` with its low `bits` bits reversed (`0 < bits < usize::BITS`).
#[inline]
fn bitrev(j: usize, bits: u32) -> usize {
    debug_assert!(bits > 0);
    j.reverse_bits() >> (usize::BITS - bits)
}

/// Forward transform: natural order in, bit-reversed order out. Level `ℓ`
/// pairs residues `K/2^ℓ` apart; the pair indexed `j` within its sub-transform
/// is combined as `(u, v) ← (u + v·ω^bitrev(j), u − v·ω^bitrev(j))`, so the
/// first level (half of all butterflies) has unit twiddles.
///
/// The levels run in two passes over the spectrum ([`fuse_levels`]): the
/// strided ones visit groups of residues spread over the whole spectrum,
/// the others blocks of neighbours.
pub(super) fn forward_transform(
    spec: &mut [Word],
    p: &Params,
    tmp: &mut [Word],
    unit: &mut [Word],
) {
    forward_transform_with(spec, p, tmp, unit, fuse_levels(p));
}

/// [`forward_transform`] with an explicit number of strided levels.
fn forward_transform_with(
    spec: &mut [Word],
    p: &Params,
    tmp: &mut [Word],
    unit: &mut [Word],
    fuse: usize,
) {
    let stride = p.s + 1;
    let two_n = 2 * p.modulus_bits();
    debug_assert!(fuse <= p.k_log);
    let groups = p.k >> fuse; // number of groups, and residues per block

    // strided levels first: group `start` holds the residues
    // `start + j·groups`. The pairs of level `ℓ` open at `i ≡ start` with
    // `i mod 2·dist < dist`, i.e. at `start + (q·2·dist + r·groups)` for
    // `r < dist/groups`, and their index within the sub-transform is `q`.
    for start in 0..groups {
        for level in 1..=fuse {
            let dist = p.k >> level;
            let sub = 2 * dist; // sub-transform length
            for q in 0..p.k / sub {
                let t = forward_twiddle(two_n, level, q);
                for r in 0..dist / groups {
                    let iu = (start + q * sub + r * groups) * stride;
                    butterfly_at(spec, stride, iu, iu + dist * stride, t, tmp, unit);
                }
            }
        }
    }

    // The remaining levels pair residues less than `groups` apart, which
    // puts every pair inside one block `[b·groups, (b+1)·groups)` of
    // consecutive residues.
    for b in 0..(1 << fuse) {
        let lo = b * groups;
        for level in fuse + 1..=p.k_log {
            let dist = p.k >> level;
            let sub = 2 * dist; // sub-transform length
            for x in 0..groups / sub {
                let t = forward_twiddle(two_n, level, lo / sub + x);
                for start in 0..dist {
                    let iu = (lo + x * sub + start) * stride;
                    butterfly_at(spec, stride, iu, iu + dist * stride, t, tmp, unit);
                }
            }
        }
    }
}

/// Twiddle exponent of pair `j` at forward level `level`: `bitrev(j)` steps
/// of `2N/2^level`. The first level has unit twiddles.
#[inline]
fn forward_twiddle(two_n: u64, level: usize, j: usize) -> u64 {
    if level == 1 {
        0
    } else {
        (two_n >> level) * bitrev(j, (level - 1) as u32) as u64
    }
}

/// Inverse transform, decimation in time: bit-reversed order in (matching the
/// forward transform's output), natural order out. Butterfly:
/// `(u, v) ← (u + v·ω^(−j·K/len), u − v·ω^(−j·K/len))`.
/// The result carries a factor `K` and the `θ^j` negacyclic twist, both
/// removed while the coefficients are recovered (see
/// [`super::unwrap_and_accumulate`]).
///
/// Mirrors the forward transform: levels whose sub-transforms fit a block of
/// consecutive residues come first, the strided ones last
/// ([`fuse_levels`]).
pub(super) fn inverse_transform(
    spec: &mut [Word],
    p: &Params,
    tmp: &mut [Word],
    unit: &mut [Word],
) {
    inverse_transform_with(spec, p, tmp, unit, fuse_levels(p));
}

/// [`inverse_transform`] with an explicit number of strided levels.
fn inverse_transform_with(
    spec: &mut [Word],
    p: &Params,
    tmp: &mut [Word],
    unit: &mut [Word],
    fuse: usize,
) {
    let stride = p.s + 1;
    let two_n = 2 * p.modulus_bits();
    debug_assert!(fuse <= p.k_log);
    let groups = p.k >> fuse;
    let nested = p.k_log - fuse; // levels whose sub-transforms fit a block

    for b in 0..(1 << fuse) {
        for level in 1..=nested {
            let len = 1 << level;
            let half = len / 2;
            let j_step = two_n >> level;
            for y in 0..groups / len {
                let base = (b * groups + y * len) * stride;
                for j in 0..half {
                    // inverse twiddle: ω^(−j·K/len) = 2^(2N − j·2N/len)
                    let iu = base + j * stride;
                    butterfly_at(
                        spec,
                        stride,
                        iu,
                        iu + half * stride,
                        two_n - (j as u64) * j_step,
                        tmp,
                        unit,
                    );
                }
            }
        }
    }

    // strided levels last: group `start` holds the residues `start + j·groups`.
    // The pairs of a level with sub-transforms of `len` residues open at
    // `start + (q·len + r·groups)` for `r < len/2/groups`, and their index
    // within the sub-transform is `start + r·groups`.
    for start in 0..groups {
        for level in nested + 1..=p.k_log {
            let len = 1 << level;
            let half = len / 2;
            let j_step = two_n >> level;
            for r in 0..half / groups {
                // inverse twiddle: ω^(−j·K/len) = 2^(2N − j·2N/len)
                let j = start + r * groups;
                let t = two_n - (j as u64) * j_step;
                for q in 0..p.k / len {
                    let iu = (start + q * len + r * groups) * stride;
                    butterfly_at(spec, stride, iu, iu + half * stride, t, tmp, unit);
                }
            }
        }
    }
}

/// Levels of the transforms processed per group of residues spread over the
/// whole spectrum, so that a pass over the spectrum — which streams it from
/// main memory once it outgrows the caches — wraps work that stays cached:
///
/// * the forward transform starts with them, the inverse ends with them;
/// * a group holds `2^fuse` residues `K/2^fuse` apart and is closed under
///   those levels, so it is read and written once;
/// * every pair of the other levels is `K/2^(fuse+1)` apart at most, hence
///   inside one block of `K/2^fuse` consecutive residues, and the levels run
///   per block.
///
/// `fuse` is the smallest count that fits a block into [`super::BLOCK_WORDS`].
fn fuse_levels(p: &Params) -> usize {
    let stride = p.s + 1;
    let mut fuse = 0;
    while fuse < p.k_log && (p.k >> fuse) * stride > BLOCK_WORDS {
        fuse += 1;
    }
    fuse
}

#[cfg(test)]
mod tests {
    use alloc::vec::Vec;

    use super::*;
    use crate::mul::ss::testing::{fixed_residue, scratch, Ref, W};
    use crate::UBig;

    #[test]
    fn test_forward_matches_dft() {
        // the spectrum is the naive DFT in bit-reversed order; covers whole-word
        // and bit-granular twiddles, unit twiddles and negated ones
        for (k_log, s) in [(1usize, 3usize), (2, 5), (3, 7), (4, 12), (5, 20)] {
            let p = Params {
                k_log,
                k: 1 << k_log,
                m: 4,
                s,
            };
            let r = Ref::new(s);
            let stride = s + 1;
            let x: Vec<UBig> = (0..p.k)
                .map(|j| r.unpack(&fixed_residue(&r, j, 0x5EED_1234)))
                .collect();
            let mut spec: Vec<Word> = Vec::new();
            for v in &x {
                spec.extend_from_slice(&r.pack(v));
            }
            let w_bits = 2 * s as u64 * W / p.k as u64; // 2N/K
            let bitrev = |mut v: usize| -> usize {
                let mut out = 0;
                for _ in 0..k_log {
                    out = (out << 1) | (v & 1);
                    v >>= 1;
                }
                out
            };
            let expected: Vec<UBig> = (0..p.k)
                .map(|j| {
                    let mut acc = UBig::from(0u8);
                    for (i, v) in x.iter().enumerate() {
                        let e = (w_bits * i as u64 * j as u64) % (2 * s as u64 * W);
                        acc += (v << (e as usize)) % &r.m;
                    }
                    acc % &r.m
                })
                .collect();
            let (mut tmp, mut unit) = scratch(s);
            let input = spec.clone();
            // every split of the levels into strided and blocked ones
            for fuse in 0..=k_log {
                spec.copy_from_slice(&input);
                forward_transform_with(&mut spec, &p, &mut tmp, &mut unit, fuse);
                for chunk in spec.chunks_exact(stride) {
                    assert!(chunk[s] <= 1, "canonical top word");
                }
                for (j, want) in expected.iter().enumerate() {
                    let got = r.unpack(&spec[bitrev(j) * stride..(bitrev(j) + 1) * stride]);
                    assert_eq!(got, *want, "DFT k_log={k_log} s={s} fuse={fuse} j={j}");
                }
            }
        }
    }

    #[test]
    fn test_forward_inverse_roundtrip() {
        // inverse ∘ forward = K·diag(θ^(−j)) on pseudo-random canonical residues
        for (k_log, s) in [(1usize, 3usize), (2, 5), (3, 7), (4, 12), (5, 20)] {
            let p = Params {
                k_log,
                k: 1 << k_log,
                m: 4,
                s,
            };
            let r = Ref::new(s);
            let stride = s + 1;
            let mut spec: Vec<Word> = Vec::new();
            let mut original: Vec<UBig> = Vec::new();
            for j in 0..p.k {
                let res = fixed_residue(&r, j, 0x5EED_5678);
                original.push(r.unpack(&res));
                spec.extend_from_slice(&res);
            }
            let (mut tmp, mut unit) = scratch(s);
            let input = spec.clone();
            // the two transforms choose their split independently
            for fuse_fwd in 0..=k_log {
                for fuse_inv in 0..=k_log {
                    spec.copy_from_slice(&input);
                    forward_transform_with(&mut spec, &p, &mut tmp, &mut unit, fuse_fwd);
                    inverse_transform_with(&mut spec, &p, &mut tmp, &mut unit, fuse_inv);
                    for (j, (got, want)) in
                        spec.chunks_exact(stride).zip(original.iter()).enumerate()
                    {
                        // the inverse transform is the unnormalized inverse DFT: K·x_j
                        let expected = (want * UBig::from(p.k as u64)) % &r.m;
                        assert_eq!(
                            r.unpack(got),
                            expected,
                            "roundtrip k_log={k_log} s={s} fuse=({fuse_fwd}, {fuse_inv}) at j={j}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn test_fuse_levels() {
        // the split is the smallest that fits a block, and never needs more
        // levels than the transform has
        for (k_log, s) in [
            (7usize, 12usize),
            (9, 136),
            (10, 160),
            (11, 320),
            (12, 576),
            (13, 640),
            (16, 1024),
        ] {
            let p = Params {
                k_log,
                k: 1 << k_log,
                m: 16,
                s,
            };
            let fuse = fuse_levels(&p);
            let block = |fuse: usize| (p.k >> fuse) * (p.s + 1);
            assert!(
                fuse == p.k_log || block(fuse) <= BLOCK_WORDS,
                "k_log={k_log} s={s}: block of {} words",
                block(fuse)
            );
            assert!(
                fuse == 0 || block(fuse - 1) > BLOCK_WORDS,
                "k_log={k_log} s={s}: {fuse} strided levels are not the fewest"
            );
        }
    }
}

#[cfg(feature = "tuning")]
pub(crate) mod tuning {
    use super::*;
    use crate::arch::word::Word;
    use crate::mul::ss::testing::{random_residue, scratch, Ref, TestRng};
    use crate::mul::ss::Params;
    use alloc::vec::Vec;

    /// Transform timing per split of the levels, in cycles per residue
    /// word; best of several runs. Run with:
    ///   cargo bench -p dashu-int --features tuning --bench tuning -- bench_transform_split
    #[allow(clippy::let_underscore_must_use)]
    fn bench_transform_split() {
        use crate::mul::ss::testing::clock_hz;
        let now = || std::time::Instant::now();
        let ms = |t: std::time::Duration| t.as_secs_f64() * 1e3;
        println!("estimated clock: {:.2} GHz", clock_hz() / 1e9);
        for la in [17_000usize, 34_000, 68_000, 136_000, 272_000, 545_000] {
            let p = Params::select(la, la);
            let r = Ref::new(p.s);
            let mut rng = TestRng(0x5EED);
            let mut spec: Vec<Word> = Vec::new();
            for _ in 0..p.k {
                spec.extend_from_slice(&random_residue(&mut rng, &r));
            }
            let (mut tmp, mut unit) = scratch(p.s);
            let mut work = spec.clone();
            let splits = [
                0,
                fuse_levels(&p).max(1),
                fuse_levels(&p),
                fuse_levels(&p) + 2,
            ];
            for fuse in splits {
                // (cycles, time) of the best run of each transform
                let mut best = ((f64::MAX, f64::MAX), (f64::MAX, f64::MAX));
                for _ in 0..5 {
                    work.copy_from_slice(&spec);
                    let t0 = now();
                    forward_transform_with(&mut work, &p, &mut tmp, &mut unit, fuse);
                    let fwd = ms(t0.elapsed());
                    // the clock rate right after the run
                    let scale = clock_hz() / 1e9;
                    work.copy_from_slice(&spec);
                    let t1 = now();
                    inverse_transform_with(&mut work, &p, &mut tmp, &mut unit, fuse);
                    let inv = ms(t1.elapsed());
                    best.0 = if fwd * scale < best.0 .0 {
                        (fwd * scale, fwd)
                    } else {
                        best.0
                    };
                    best.1 = if inv * scale < best.1 .0 {
                        (inv * scale, inv)
                    } else {
                        best.1
                    };
                }
                let words = (p.k / 2 * p.k_log * p.s) as f64;
                let ((fwd_cycles, fwd), (inv_cycles, inv)) = best;
                println!(
                    "la={la} K={} s={} fuse={fuse} | fwd {:.2}ms ({:.2} cyc/word) inv {:.2}ms ({:.2} cyc/word)",
                    p.k,
                    p.s,
                    fwd,
                    fwd_cycles * 1e6 / words,
                    inv,
                    inv_cycles * 1e6 / words
                );
            }
        }
    }

    pub(crate) fn run(name: &str) -> Result<(), String> {
        match name {
            "bench_transform_split" => bench_transform_split(),
            _ => return Err(format!("{name} is unavailable on this target or feature set")),
        }
        Ok(())
    }
}
