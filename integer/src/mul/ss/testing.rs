//! Test helpers shared by the unit tests of the backend's modules: a
//! deterministic generator, the `UBig`-backed reference for the residues and
//! small conveniences around them.

use alloc::vec;
use alloc::vec::Vec;

use crate::arch::word::Word;
use crate::UBig;

/// Bits per word, as `usize` and as `u64` (the tests run with every
/// word width).
pub(crate) const WORD_BITS: usize = Word::BITS as usize;
pub(crate) const W: u64 = Word::BITS as u64;

/// xorshift64* for deterministic test operands
pub(crate) struct TestRng(pub(crate) u64);
impl TestRng {
    pub(crate) fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545F4914F6CDD1D)
    }
    pub(crate) fn words(&mut self, n: usize) -> Vec<Word> {
        (0..n).map(|_| self.next() as Word).collect()
    }
    pub(crate) fn below(&mut self, bound: u64) -> u64 {
        self.next() % bound
    }
}

/// A canonical residue: mostly random, sometimes 0, ±1, ±2 or the
/// top-biased values that exercise the carry/borrow corrections.
pub(crate) fn random_residue(rng: &mut TestRng, r: &Ref) -> Vec<Word> {
    let s = r.s;
    let v = match rng.below(12) {
        0 => UBig::from(0u8),
        1 => UBig::from(1u8),
        2 => &r.m - UBig::from(1u8),
        3 => &r.m - UBig::from(2u8),
        4 => UBig::from(2u8),
        _ => {
            let mut w = rng.words(s);
            w[s - 1] %= 1 << 20;
            if rng.below(4) == 0 {
                w[s - 1] = Word::MAX - rng.below(3) as Word;
            }
            UBig::from_words(&w)
        }
    };
    let v = v % &r.m;
    r.pack(&v)
}

/// Scratch pair (`tmp`, `unit`) for residues of `s + 1` words.
pub(crate) fn scratch(s: usize) -> (Vec<Word>, Vec<Word>) {
    (vec![0 as Word; s + 1], vec![0 as Word; s + 1])
}

/// Reference arithmetic via `UBig` on the modulus `2^(s·W) + 1`.
pub(crate) struct Ref {
    pub(crate) s: usize,
    pub(crate) m: UBig,
}

impl Ref {
    pub(crate) fn new(s: usize) -> Self {
        Ref {
            s,
            m: (UBig::ONE << (s * WORD_BITS)) + UBig::from(1u8),
        }
    }
    pub(crate) fn pack(&self, v: &UBig) -> Vec<Word> {
        let mut out = vec![0 as Word; self.s + 1];
        if v == &(&self.m - UBig::from(1u8)) {
            // sentinel: value 2^N
            out[self.s] = 1;
            return out;
        }
        let words = v.as_words();
        debug_assert!(
            words.len() <= self.s,
            "pack overflow: v={v} s={} len={}",
            self.s,
            words.len()
        );
        out[..words.len()].copy_from_slice(words);
        out
    }
    pub(crate) fn unpack(&self, x: &[Word]) -> UBig {
        let mut v = UBig::from_words(&x[..self.s]);
        if x[self.s] == 1 {
            v += UBig::ONE << (self.s * WORD_BITS);
        }
        v
    }
    pub(crate) fn rot(&self, v: &UBig, t: u64) -> UBig {
        (v << (t as usize)) % &self.m
    }
}

/// Clock rate estimated from a squaring dependency chain: one multiply
/// of three cycles latency per link on the common x86-64 and AArch64
/// cores, and (unlike a product by a constant) no closed form the
/// compiler could replace the loop by. Powersave governors scale the
/// rate with the load, so the calibration benches compare cycles rather
/// than time.
#[cfg(feature = "std")]
pub(crate) fn clock_hz() -> f64 {
    let links = 20_000_000;
    let mut x = 3u64; // odd, so the squares never vanish
    let t = std::time::Instant::now();
    for _ in 0..links {
        x = x.wrapping_mul(x);
    }
    assert_ne!(x, 0);
    3.0 * links as f64 / t.elapsed().as_secs_f64()
}
