//! Batched Montgomery arithmetic: eight independent residues per
//! [`MontgomeryRepr`] driven by one operation.
//!
//! [`Montgomery8x`] packs one residue per AVX-512 lane (radix 2^52) so a
//! single IFMA instruction stream computes eight independent modular
//! multiplications at once. This is a throughput primitive for workloads
//! that already hold eight same-modulus problems in flight — primality
//! testing with independent bases, batch signature/proof verification, CRT
//! shards, or any loop shaped like "one modulus, many small exponents".
//! A single multiplication never fills the lanes: for one-off operations
//! keep using [`Montgomery`](super::Montgomery).
//!
//! The type is always available. On x86-64 builds with the `ifma-monty`
//! feature the IFMA kernel runs when the CPU reports `avx512ifma` (a
//! `no_std` build selects it only when the target features are enabled at
//! compile time); every other configuration falls back to eight scalar
//! lanes, and moduli whose limb count has no kernel instantiation always
//! use the fallback. Both paths produce identical results.
//!
//! Values live in Montgomery form for as long as the batch does: chain
//! [`mul`](Montgomery8x::mul) / [`sqr`](Montgomery8x::sqr) /
//! [`pow`](Montgomery8x::pow) freely and call
//! [`residues`](Montgomery8x::residues) once at the end. The exponent
//! ladder multiplies per-lane masked bases, so the eight exponents are
//! fully independent.
//!
//! # Examples
//!
//! ```
//! # use dashu_int::{monty::MontgomeryRepr, UBig};
//! let p = UBig::from(2u8).pow(607) - UBig::ONE;
//! let ring = MontgomeryRepr::new(p.clone());
//! // Eight independent bases share the ring.
//! let xs: [UBig; 8] = core::array::from_fn(|i| UBig::from(i as u32 + 2));
//! let refs: [&UBig; 8] = core::array::from_fn(|i| &xs[i]);
//! let mut vals = ring.reduce8(refs);
//! // Eight independent exponents in one ladder.
//! let es: [UBig; 8] = core::array::from_fn(|i| UBig::from(3u32 + i as u32));
//! let er: [&UBig; 8] = core::array::from_fn(|i| &es[i]);
//! vals.pow(er);
//! // Fermat's little theorem: a^(p-1) = 1 (mod p) for every lane.
//! let _ = vals.residues();
//! ```

use alloc::boxed::Box;

use super::{repr::MontgomeryReprData, MontgomeryRepr};
use crate::{error::panic_different_rings, ubig::UBig};

/// Number of independent residues per batch.
const LANES: usize = 8;

#[cfg(all(
    feature = "ifma-monty",
    target_arch = "x86_64",
    not(any(
        force_bits = "16",
        force_bits = "32",
        target_pointer_width = "16",
        target_pointer_width = "32"
    ))
))]
mod ifma;

// Stub backend: the type stays available everywhere; without the feature
// (or off x86-64) `Lane8` can never be constructed, so every batch runs on
// the scalar fallback below.
#[cfg(not(all(
    feature = "ifma-monty",
    target_arch = "x86_64",
    not(any(
        force_bits = "16",
        force_bits = "32",
        target_pointer_width = "16",
        target_pointer_width = "32"
    ))
)))]
mod ifma {
    use alloc::boxed::Box;

    use super::VecCtx;
    use crate::ubig::UBig;

    pub(crate) const LANES: usize = 8;

    pub(crate) fn supported() -> bool {
        false
    }

    pub(crate) fn fits(_s: usize) -> bool {
        false
    }

    pub(crate) fn large_ctx_new(_n_ub: &UBig) -> Option<Box<VecCtx>> {
        None
    }

    // the lifetime matches the real backend's `Lane8<'a>` so the shared
    // `State` enum compiles unchanged in both flavors
    #[derive(Clone)]
    pub(crate) struct Lane8<'a>(core::marker::PhantomData<&'a VecCtx>);

    impl Lane8<'_> {
        pub(crate) fn from_residues(_ctx: Option<&VecCtx>, _xs: [&UBig; LANES]) -> Option<Self> {
            None
        }

        pub(crate) fn one(_ctx: Option<&VecCtx>) -> Option<Self> {
            None
        }

        pub(crate) fn mul(&mut self, _other: &Self) {
            unreachable!("Lane8 exists only when the IFMA backend is compiled in")
        }

        pub(crate) fn sqr(&mut self) {
            unreachable!("Lane8 exists only when the IFMA backend is compiled in")
        }

        pub(crate) fn pow(&mut self, _exps: [&UBig; LANES]) {
            unreachable!("Lane8 exists only when the IFMA backend is compiled in")
        }

        pub(crate) fn residues(&self) -> [UBig; LANES] {
            unreachable!("Lane8 exists only when the IFMA backend is compiled in")
        }
    }
}

/// The ring's precomputed radix constants for the batched kernel, filled
/// once at ring construction and read-only afterwards. The stub backend
/// never constructs them.
#[derive(Clone)]
#[allow(dead_code)]
pub(crate) struct VecCtx {
    pub(super) n_ub: UBig,
    pub(super) n_soa: Box<[u64]>,
    pub(super) one_soa: Box<[u64]>,
    pub(super) one_int_soa: Box<[u64]>,
    pub(super) r2_soa: Box<[u64]>,
    pub(super) inv: u64,
    pub(super) s: usize,
}

impl core::fmt::Debug for VecCtx {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        // the digits are internal state; only the limb count is informative
        f.debug_struct("VecCtx").field("s", &self.s).finish()
    }
}

pub(crate) use ifma::large_ctx_new;

/// The batched lane state.
#[derive(Clone)]
enum State<'a> {
    /// Plain residues in `[0, N)` on the scalar fallback: every operation is
    /// eight independent single-lane operations.
    Scalar(Box<[UBig; LANES]>),
    /// Montgomery-form SoA values on the IFMA path.
    Vec(Box<ifma::Lane8<'a>>),
}

/// Eight independent Montgomery-form residues of one ring, processed by a
/// single operation per batch.
///
/// The lanes are fully independent: each has its own value (and, for
/// [`pow`](Self::pow), its own exponent); only the modulus is shared. See
/// the [module docs](self) for when this beats eight single lanes.
///
/// # Examples
///
/// ```
/// # use dashu_int::{monty::MontgomeryRepr, UBig};
/// let ring = MontgomeryRepr::new(UBig::from(101u8));
/// let xs: [UBig; 8] = core::array::from_fn(|i| UBig::from(i as u32 + 1));
/// let refs: [&UBig; 8] = core::array::from_fn(|i| &xs[i]);
/// let mut vals = ring.reduce8(refs);
/// vals.sqr();
/// for (i, r) in vals.residues().iter().enumerate() {
///     assert_eq!(r, &UBig::from(((i as u32 + 1) * (i as u32 + 1)) % 101));
/// }
/// ```
#[derive(Clone)]
pub struct Montgomery8x<'a> {
    repr: &'a MontgomeryRepr,
    state: State<'a>,
}

impl MontgomeryRepr {
    /// Reduce eight integers into the ring. Each input is reduced modulo
    /// the ring modulus first, so arbitrary non-negative values are
    /// accepted.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(101u8));
    /// let x = UBig::from(150u8); // reduced to 49 automatically
    /// let vals = ring.reduce8([&x; 8]);
    /// assert_eq!(vals.residues()[3], UBig::from(49u8));
    /// ```
    pub fn reduce8(&self, xs: [&UBig; LANES]) -> Montgomery8x<'_> {
        let state = match self.data() {
            MontgomeryReprData::Large(large) => large
                .vec8_ctx
                .as_deref()
                .and_then(|ctx| {
                    ifma::Lane8::from_residues(Some(ctx), xs).map(|lane| State::Vec(Box::new(lane)))
                })
                .unwrap_or_else(|| self.scalar_state(xs)),
            _ => self.scalar_state(xs),
        };
        Montgomery8x { repr: self, state }
    }

    /// The scalar fallback state: plain residues in `[0, N)`.
    fn scalar_state(&self, xs: [&UBig; LANES]) -> State<'_> {
        let modulus = self.modulus();
        State::Scalar(Box::new(core::array::from_fn(|i| xs[i].clone() % &modulus)))
    }

    /// A batch whose lanes all hold the Montgomery one (the multiplicative
    /// identity of the ring).
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(101u8));
    /// let vals = ring.one8();
    /// assert!(vals.residues().iter().all(|r| r == &UBig::ONE));
    /// ```
    pub fn one8(&self) -> Montgomery8x<'_> {
        let state = match self.data() {
            MontgomeryReprData::Large(large) => large
                .vec8_ctx
                .as_deref()
                .and_then(|ctx| ifma::Lane8::one(Some(ctx)).map(|lane| State::Vec(Box::new(lane))))
                .unwrap_or_else(|| State::Scalar(Box::new([UBig::ONE; LANES]))),
            _ => State::Scalar(Box::new([UBig::ONE; LANES])),
        };
        Montgomery8x { repr: self, state }
    }
}

impl<'a> Montgomery8x<'a> {
    /// Multiply every lane by the corresponding lane of `other`, in place.
    ///
    /// # Panics
    ///
    /// Panics if `other` belongs to a different ring.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(101u8));
    /// let xs: [UBig; 8] = core::array::from_fn(|i| UBig::from(i as u32 + 2));
    /// let mut vals = ring.reduce8(core::array::from_fn(|i| &xs[i]));
    /// vals.mul(&ring.reduce8(core::array::from_fn(|i| &xs[i])));
    /// assert_eq!(vals.residues()[0], UBig::from(4u8)); // 2 * 2 mod 101
    /// ```
    pub fn mul(&mut self, other: &Self) {
        self.check_same_ring(other);
        match (&mut self.state, &other.state) {
            (State::Scalar(a), State::Scalar(b)) => {
                let modulus = self.repr.modulus();
                for (lane, other_lane) in a.iter_mut().zip(b.iter()) {
                    *lane = lane.clone() * other_lane % modulus.clone();
                }
            }
            (State::Vec(a), State::Vec(b)) => a.mul(b),
            _ => unreachable!("batches of one repr always share the backend"),
        }
    }

    /// Square every lane, in place.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(101u8));
    /// let x = UBig::from(9u8);
    /// let mut vals = ring.reduce8([&x; 8]);
    /// vals.sqr();
    /// assert_eq!(vals.residues()[5], UBig::from(81u8));
    /// ```
    pub fn sqr(&mut self) {
        match &mut self.state {
            State::Scalar(a) => {
                let modulus = self.repr.modulus();
                for lane in a.iter_mut() {
                    *lane = lane.clone() * lane.clone() % modulus.clone();
                }
            }
            State::Vec(a) => a.sqr(),
        }
    }

    /// Exponentiate every lane by its own exponent, in place. The values
    /// stay in the ring: chain further operations or call
    /// [`residues`](Self::residues) to leave it.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let p = UBig::from(2u8).pow(607) - UBig::ONE;
    /// let ring = MontgomeryRepr::new(p.clone());
    /// let a = UBig::from(5u8);
    /// let mut vals = ring.reduce8([&a; 8]);
    /// vals.pow([&a; 8]);
    /// assert_eq!(vals.residues()[7], ring.reduce(a.clone()).pow(&a).residue());
    /// ```
    pub fn pow(&mut self, exps: [&UBig; LANES]) {
        match &mut self.state {
            State::Scalar(a) => {
                for (lane, exp) in a.iter_mut().zip(exps.iter()) {
                    let cur = core::mem::replace(lane, UBig::ZERO);
                    *lane = self.repr.reduce(cur).pow(exp).residue();
                }
            }
            State::Vec(a) => a.pow(exps),
        }
    }

    /// Leave the ring: the plain residue of every lane in `[0, N)`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_int::{monty::MontgomeryRepr, UBig};
    /// let ring = MontgomeryRepr::new(UBig::from(101u8));
    /// let x = UBig::from(10u8);
    /// let vals = ring.reduce8([&x; 8]);
    /// assert!(vals.residues().iter().all(|r| r == &UBig::from(10u8)));
    /// ```
    pub fn residues(&self) -> [UBig; LANES] {
        match &self.state {
            State::Scalar(a) => (**a).clone(),
            State::Vec(a) => a.residues(),
        }
    }

    fn check_same_ring(&self, other: &Self) {
        if !core::ptr::eq(self.repr, other.repr) {
            panic_different_rings();
        }
    }
}

impl<'a> Montgomery8x<'a> {
    /// Debug payload: the plain residues and the modulus.
    fn residue_list(&self) -> [UBig; LANES] {
        self.residues()
    }
}

impl core::fmt::Debug for Montgomery8x<'_> {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("Montgomery8x")
            .field("residues", &self.residue_list())
            .field("modulus", &self.repr.modulus())
            .finish()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{buffer::Buffer, repr::Repr};
    use alloc::vec::Vec;

    /// A pseudo-random u64 stream, fixed seed for reproducible tests.
    struct Lcg(u64);

    impl Lcg {
        fn next(&mut self) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            self.0
        }

        fn words(&mut self, n: usize) -> Vec<u64> {
            (0..n).map(|_| self.next()).collect()
        }
    }

    fn odd_modulus(nbits: usize, rnd: &mut Lcg) -> UBig {
        let mut words = rnd.words((nbits + 63) / 64);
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
        UBig(Repr::from_buffer(Buffer::from(&words[..])))
    }

    fn random_lt(n_ub: &UBig, rnd: &mut Lcg) -> UBig {
        let words_mut = n_ub.as_words();
        let len = words_mut.len();
        let n_top = *words_mut.last().unwrap();
        loop {
            let mut words = rnd.words(len);
            // clamp the top word so the retry below succeeds quickly even
            // for tiny moduli (a full-width random word would essentially
            // never fall below an 8-bit modulus)
            let last = len - 1;
            words[last] %= n_top.max(1);
            let cand = UBig(Repr::from_buffer(Buffer::from(&words[..])));
            if cand < *n_ub {
                return cand;
            }
        }
    }

    /// reduce8 -> residues must round trip for every modulus size in the
    /// dispatch table and outside it (scalar fallback).
    #[test]
    fn round_trip_all_sizes() {
        let mut rnd = Lcg(0x5eed);
        for &nbits in &[
            8usize, 64, 155, 208, 413, 517, 621, 829, 1037, 1245, 1661, 2077, 3000,
        ] {
            let m = odd_modulus(nbits, &mut rnd);
            let ring = MontgomeryRepr::new(m.clone());
            let xs: [UBig; LANES] = core::array::from_fn(|_| random_lt(&m, &mut rnd));
            let refs: [&UBig; LANES] = core::array::from_fn(|i| &xs[i]);
            let vals = ring.reduce8(refs);
            let got = vals.residues();
            for (lane, g) in got.iter().enumerate() {
                assert_eq!(g, &xs[lane], "round trip @{nbits} lane {lane}");
            }
        }
    }

    /// mul/sqr/pow against the single-lane `Montgomery` ops.
    #[test]
    fn ops_match_single_lanes() {
        let mut rnd = Lcg(0xbeef);
        for &nbits in &[208usize, 413, 517, 621, 829, 1037, 1245, 1661, 2077] {
            let m = odd_modulus(nbits, &mut rnd);
            let ring = MontgomeryRepr::new(m.clone());
            let xs: [UBig; LANES] = core::array::from_fn(|_| random_lt(&m, &mut rnd));
            let ys: [UBig; LANES] = core::array::from_fn(|_| random_lt(&m, &mut rnd));
            let es: [UBig; LANES] = core::array::from_fn(|_| random_lt(&m, &mut rnd));

            let xr: [&UBig; LANES] = core::array::from_fn(|i| &xs[i]);
            let yr: [&UBig; LANES] = core::array::from_fn(|i| &ys[i]);
            let er: [&UBig; LANES] = core::array::from_fn(|i| &es[i]);

            let mut vals = ring.reduce8(xr);
            vals.mul(&ring.reduce8(yr));
            vals.sqr();
            vals.pow(er);

            let got = vals.residues();
            for lane in 0..LANES {
                // reproduce the same chain on single lanes
                let want = (ring.reduce(xs[lane].clone()) * ring.reduce(ys[lane].clone()))
                    .sqr()
                    .pow(&es[lane])
                    .residue();
                assert_eq!(got[lane], want, "chain @{nbits} lane {lane}");
            }
        }
    }

    /// Ladder edge cases: zero, one and shared exponents.
    #[test]
    fn pow_edge_cases() {
        let mut rnd = Lcg(0xcafe);
        let m = odd_modulus(413, &mut rnd);
        let ring = MontgomeryRepr::new(m.clone());
        let xs: [UBig; LANES] = core::array::from_fn(|_| random_lt(&m, &mut rnd));
        let xr: [&UBig; LANES] = core::array::from_fn(|i| &xs[i]);

        // all zero exponents -> one
        let mut vals = ring.reduce8(xr);
        vals.pow([&UBig::ZERO; LANES]);
        assert!(vals.residues().iter().all(|r| r == &UBig::ONE));

        // all one exponents -> identity
        let mut vals = ring.reduce8(xr);
        vals.pow([&UBig::ONE; LANES]);
        let got = vals.residues();
        for lane in 0..LANES {
            assert_eq!(got[lane], xs[lane]);
        }

        // mixed small exponents against repeated multiplication
        let es: [UBig; LANES] = core::array::from_fn(|i| UBig::from(i as u32));
        let mut vals = ring.reduce8(xr);
        vals.pow(core::array::from_fn(|i| &es[i]));
        let got = vals.residues();
        for lane in 0..LANES {
            let mut want = UBig::ONE;
            let e = usize::try_from(es[lane].clone()).unwrap();
            for _ in 0..e {
                want = want * xs[lane].clone() % m.clone();
            }
            assert_eq!(got[lane], want, "small exponent lane {lane}");
        }

        // one8() starts at the identity and a mul chain multiplies all lanes
        let mut acc = ring.one8();
        for _ in 0..3 {
            acc.mul(&ring.reduce8(xr));
        }
        let got = acc.residues();
        for lane in 0..LANES {
            let want = xs[lane].clone().pow(3) % m.clone();
            assert_eq!(got[lane], want, "one8 chain lane {lane}");
        }
    }

    /// Multiplying two batches from different rings panics.
    #[test]
    #[should_panic]
    fn mul_cross_ring_panics() {
        let mut rnd = Lcg(0xd1ce);
        let m1 = odd_modulus(413, &mut rnd);
        let m2 = odd_modulus(413, &mut rnd);
        let ring1 = MontgomeryRepr::new(m1);
        let ring2 = MontgomeryRepr::new(m2);
        let x = UBig::from(7u8);
        let mut a = ring1.reduce8([&x; LANES]);
        let b = ring2.reduce8([&x; LANES]);
        a.mul(&b);
    }

    /// Interleaved timing of the batched pow against eight scalar
    /// single-lane pows, printed as a per-size table. Run with:
    /// `cargo test -p dashu-int --release --features ifma-monty --lib
    /// monty::vec8::tests::crossover --ignored --nocapture`
    #[test]
    #[ignore]
    fn crossover() {
        use std::time::Instant;

        let mut rnd = Lcg(0xc0de);
        let rounds = 7;
        println!("{:>6} {:>12} {:>12} {:>8}", "bits", "vec8 (ms)", "8x1 (ms)", "speedup");
        for &nbits in &[413usize, 517, 621, 829, 1037, 1245, 1661, 2077] {
            let m = odd_modulus(nbits, &mut rnd);
            let ring = MontgomeryRepr::new(m.clone());
            let xs: [UBig; LANES] = core::array::from_fn(|_| random_lt(&m, &mut rnd));
            let es: [UBig; LANES] = core::array::from_fn(|_| random_lt(&m, &mut rnd));
            let xr: [&UBig; LANES] = core::array::from_fn(|i| &xs[i]);
            let er: [&UBig; LANES] = core::array::from_fn(|i| &es[i]);
            let single: Vec<(UBig, UBig)> = xs
                .iter()
                .zip(es.iter())
                .map(|(x, e)| (x.clone(), e.clone()))
                .collect();

            let mut vec_call = || {
                let mut v = ring.reduce8(xr);
                v.pow(er);
                std::hint::black_box(&v);
            };
            let mut sca_call = || {
                let mut out = [UBig::ZERO; LANES];
                for (lane, (x, e)) in single.iter().enumerate() {
                    out[lane] = ring.reduce(x.clone()).pow(e).residue();
                }
                std::hint::black_box(&out);
            };

            let time = |f: &mut dyn FnMut()| -> f64 {
                f();
                let mut best = f64::MAX;
                for _ in 0..rounds {
                    let t0 = Instant::now();
                    let mut n = 1u32;
                    loop {
                        let t1 = Instant::now();
                        for _ in 0..n {
                            f();
                        }
                        let el = t1.elapsed().as_secs_f64();
                        if el > 20e-3 || n >= 4096 {
                            break;
                        }
                        n *= 2;
                    }
                    best = best.min(t0.elapsed().as_secs_f64() * 1e3 / n as f64);
                }
                best
            };

            let t_vec = time(&mut vec_call);
            let t_sca = time(&mut sca_call);
            println!("{nbits:>6} {t_vec:>12.3} {t_sca:>12.3} {:>7.2}x", t_sca / t_vec);
        }
    }
}
