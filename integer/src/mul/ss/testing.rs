//! Test and tuning helpers shared by the SS backend's modules, split by
//! consumer: test-only deterministic operand builders, tuning-only
//! generators/clock probe, and dual-use reference helpers.

use alloc::vec;
use alloc::vec::Vec;

use crate::arch::word::Word;
use crate::UBig;

// ---- dual-use helpers: compiled for unit tests and for the tuning harness ----

/// Bits per word, as `usize` and as `u64` (the tests run with every
/// word width).
#[cfg(any(test, feature = "tuning"))]
pub(crate) const WORD_BITS: usize = Word::BITS as usize;
#[cfg(test)]
pub(crate) const W: u64 = Word::BITS as u64;

/// Scratch pair (`tmp`, `unit`) for residues of `s + 1` words.
#[cfg(any(test, feature = "tuning"))]
pub(crate) fn scratch(s: usize) -> (Vec<Word>, Vec<Word>) {
    (vec![0 as Word; s + 1], vec![0 as Word; s + 1])
}

/// Reference arithmetic via `UBig` on the modulus `2^(s·W) + 1`.
#[cfg(any(test, feature = "tuning"))]
pub(crate) struct Ref {
    pub(crate) s: usize,
    pub(crate) m: UBig,
}

#[cfg(any(test, feature = "tuning"))]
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
    #[cfg(test)]
    pub(crate) fn unpack(&self, x: &[Word]) -> UBig {
        let mut v = UBig::from_words(&x[..self.s]);
        if x[self.s] == 1 {
            v += UBig::ONE << (self.s * WORD_BITS);
        }
        v
    }
    #[cfg(test)]
    pub(crate) fn rot(&self, v: &UBig, t: u64) -> UBig {
        (v << (t as usize)) % &self.m
    }
}

// ---- test-only helpers: fixed deterministic operand patterns ----

/// Fixed dense operand pattern (no generator state): the i-th word is
/// `(i+1)·step + i`, wrapping; the top word is kept nonzero.
#[cfg(test)]
pub(crate) fn pattern_words(len: usize, step: u64) -> Vec<Word> {
    (0..len)
        .map(|i| {
            let w = (i as u64 + 1).wrapping_mul(step).wrapping_add(i as u64) as Word;
            if i + 1 == len && w == 0 {
                1
            } else {
                w
            }
        })
        .collect()
}

/// A fixed canonical residue for tests: cycles through the boundary values
/// (0, 1, ±1, ±2) and deterministic dense patterns.
#[cfg(test)]
pub(crate) fn fixed_residue(r: &Ref, index: usize, salt: u64) -> Vec<Word> {
    let s = r.s;
    let step = 0x9e37_79b9_7f4a_7c15u64
        .wrapping_mul(salt.wrapping_add(1))
        .wrapping_add(index as u64 * 2 + 1);
    let v = match index % 8 {
        0 => UBig::from(0u8),
        1 => UBig::from(1u8),
        2 => &r.m - UBig::from(1u8),
        3 => &r.m - UBig::from(2u8),
        4 => UBig::from(2u8),
        _ => UBig::from_words(&pattern_words(s, step)) % &r.m,
    };
    r.pack(&v)
}

// ---- tuning-only helpers ----

/// xorshift64* for deterministic calibration operands.
#[cfg(feature = "tuning")]
pub(crate) struct TestRng(pub(crate) u64);

#[cfg(feature = "tuning")]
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

/// A canonical residue: mostly pseudo-random, sometimes 0, ±1, ±2 or the
/// top-biased values that exercise the carry/borrow corrections.
#[cfg(feature = "tuning")]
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

/// Clock rate estimated from a squaring dependency chain: one multiply
/// of three cycles latency per link on the common x86-64 and AArch64
/// cores, and (unlike a product by a constant) no closed form the
/// compiler could replace the loop by. Powersave governors scale the
/// rate with the load, so the calibration benches compare cycles rather
/// than time.
#[cfg(feature = "tuning")]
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
