//! x86-64 kernels for BMI2 and ADX, written in inline assembly.
//!
//! The kernels accelerate the multiply-accumulate sweeps of `mul::simple` and the
//! basecase squaring of `sqr::simple`. Each `try_*` entry checks that the CPU
//! supports BMI2 and ADX (probed once and cached; a build that enables both at
//! compile time needs no runtime probe and works without `std`) and then calls a
//! private `#[target_feature]` kernel. The length thresholds that decide when to
//! try the assembly live in the calling operation modules, not here.

use core::sync::atomic::{AtomicU8, Ordering};

use static_assertions::const_assert_eq;

use crate::arch::word::Word;

// The assembly moves 64-bit words.
const_assert_eq!(core::mem::size_of::<Word>(), core::mem::size_of::<u64>());

/// Result of the CPU feature probe: 0 = not probed, 1 = unavailable, 2 = available.
static FEATURES: AtomicU8 = AtomicU8::new(0);

/// Whether the current CPU has BMI2 and ADX.
///
/// A build that enabled both features at compile time needs no runtime probe, so this
/// also works without `std`; otherwise the probe needs `std`.
#[inline]
fn detect() -> bool {
    #[cfg(all(target_feature = "adx", target_feature = "bmi2"))]
    {
        true
    }
    #[cfg(not(all(target_feature = "adx", target_feature = "bmi2")))]
    {
        #[cfg(feature = "std")]
        {
            std::is_x86_feature_detected!("adx") && std::is_x86_feature_detected!("bmi2")
        }
        #[cfg(not(feature = "std"))]
        {
            false
        }
    }
}

/// Whether the kernels in this module run on the current CPU (BMI2 and ADX present).
///
/// The CPU is probed once and the answer cached.
#[inline]
pub(crate) fn available() -> bool {
    let probed = FEATURES.load(Ordering::Relaxed);
    if probed == 0 {
        let detected = detect();
        FEATURES.store(if detected { 2 } else { 1 }, Ordering::Relaxed);
        return detected;
    }
    probed == 2
}

/// Overrides [`available`] from now on, so that one binary can be timed on both paths.
/// Only for the tuning harness.
///
/// # Safety
/// `enabled` must not be `true` on a CPU without BMI2 and ADX: the kernels would then
/// run without the instructions they execute.
#[cfg(feature = "tuning")]
pub(crate) unsafe fn force_available(enabled: bool) {
    FEATURES.store(if enabled { 2 } else { 1 }, Ordering::Relaxed);
}

/// One column of the four-word sweep.
///
/// `A,B,C,D` hold the carry words `c0..c3` going in and `P` is scratch; coming out the
/// new `c0..c3` sit in `(P, A, B, C)` and `D` is free. The OF chain carries each line's
/// own carry and the CF chain the carry of the `c_j` addition, so a column is five
/// one-cycle lines while its four multiplies overlap them.
///
/// `rdx` holds the operand word (dead after the fourth product), `rax` the product's
/// low half or the updated accumulator word, and `r8, r9, r10, rcx` the four multipliers.
macro_rules! qword_column {
    ($offset:expr, $a:literal, $b:literal, $c:literal, $d:literal, $p:literal) => {
        concat!(
            "mov rdx, qword ptr [rsi + ",
            $offset,
            "]\n",
            "mulx ",
            $p,
            ", rax, r8\n",
            "adox rax, qword ptr [rdi + ",
            $offset,
            "]\n", // x + L0
            "adcx rax, ",
            $a,
            "\n", // + c0 -> x'
            "mov qword ptr [rdi + ",
            $offset,
            "], rax\n",
            "mulx ",
            $a,
            ", rax, r9\n",
            "adox ",
            $p,
            ", rax\n", // H0 + L1 + e0
            "adcx ",
            $p,
            ", ",
            $b,
            "\n", // + c1 -> c0'
            "mulx ",
            $b,
            ", rax, r10\n",
            "adox ",
            $a,
            ", rax\n", // H1 + L2 + e1
            "adcx ",
            $a,
            ", ",
            $c,
            "\n", // + c2 -> c1'
            "mulx ",
            $c,
            ", rax, rcx\n",
            "adox ",
            $b,
            ", rax\n", // H2 + L3 + e2
            "adcx ",
            $b,
            ", ",
            $d,
            "\n",              // + c3 -> c2'
            "mov edx, 0\n",    // rdx is dead: reuse it as the zero register
            "adox rdx, rdx\n", // rdx = e3; OF = 0
            "adcx ",
            $c,
            ", rdx\n" // H3 + e3 + carry -> c3'; CF = 0
        )
    };
}

mod mul;
#[cfg(target_feature = "sse2")]
mod sqr;

/// Adds `mult * rhs` to `words` with the assembly sweep when BMI2 and ADX are
/// available; returns the carry into position `words.len()`.
///
/// Returns `None` if the CPU lacks the features.
#[inline]
pub(crate) fn try_add_mul_word(words: &mut [Word], mult: Word, rhs: &[Word]) -> Option<Word> {
    if !available() {
        return None;
    }
    assert_eq!(words.len(), rhs.len());
    assert!(!words.is_empty());
    // SAFETY: the CPU supports BMI2 and ADX (just checked); the lengths match and
    // `words` is non-empty.
    Some(unsafe { mul::add_mul_word(words, mult, rhs) })
}

/// Subtracts `mult * rhs` from `words` with the assembly sweep when BMI2 and ADX
/// are available; returns the borrow out of position `words.len()`.
///
/// Returns `None` if the CPU lacks the features.
#[inline]
pub(crate) fn try_sub_mul_word(words: &mut [Word], mult: Word, rhs: &[Word]) -> Option<Word> {
    if !available() {
        return None;
    }
    assert_eq!(words.len(), rhs.len());
    assert!(!words.is_empty());
    // SAFETY: the CPU supports BMI2 and ADX (just checked); the lengths match and
    // `words` is non-empty.
    Some(unsafe { mul::sub_mul_word(words, mult, rhs) })
}

/// Adds `rhs * (mult0 + mult1 * B)` to `words` with the assembly sweep when BMI2
/// and ADX are available; returns the two words above the sweep.
///
/// Returns `None` if the CPU lacks the features.
#[inline]
pub(crate) fn try_add_mul_dword(
    words: &mut [Word],
    rhs: &[Word],
    mult0: Word,
    mult1: Word,
) -> Option<(Word, Word)> {
    if !available() {
        return None;
    }
    assert_eq!(words.len(), rhs.len());
    assert!(!words.is_empty());
    // SAFETY: the CPU supports BMI2 and ADX (just checked); the lengths match and
    // `words` is non-empty.
    Some(unsafe { mul::add_mul_dword(words, rhs, mult0, mult1) })
}

/// Subtracts `rhs * (mult0 + mult1 * B)` from `words` with the assembly sweep when
/// BMI2 and ADX are available; returns the two words still owed above the sweep.
///
/// Returns `None` if the CPU lacks the features.
#[inline]
pub(crate) fn try_sub_mul_dword(
    words: &mut [Word],
    rhs: &[Word],
    mult0: Word,
    mult1: Word,
) -> Option<(Word, Word)> {
    if !available() {
        return None;
    }
    assert_eq!(words.len(), rhs.len());
    assert!(!words.is_empty());
    // SAFETY: the CPU supports BMI2 and ADX (just checked); the lengths match and
    // `words` is non-empty.
    Some(unsafe { mul::sub_mul_dword(words, rhs, mult0, mult1) })
}

/// Adds `rhs * (q0 + q1 * B + q2 * B^2 + q3 * B^3)` to `words` with the assembly
/// sweep when BMI2 and ADX are available; returns the four carry words.
///
/// Returns `None` if the CPU lacks the features.
#[inline]
pub(crate) fn try_add_mul_qword(
    words: &mut [Word],
    rhs: &[Word],
    q: [Word; 4],
) -> Option<[Word; 4]> {
    if !available() {
        return None;
    }
    assert_eq!(words.len(), rhs.len());
    assert!(!words.is_empty());
    // SAFETY: the CPU supports BMI2 and ADX (just checked); the lengths match and
    // `words` is non-empty.
    Some(unsafe { mul::add_mul_qword(words, rhs, q) })
}

/// Squares `a` into the pre-zeroed `b` (twice `a`'s length, at least two words)
/// with the assembly kernel; returns whether the kernel ran.
///
/// The kernel uses XMM registers for two loop bounds, so it is compiled only when
/// the target has SSE2; other targets return `false` and stay on the portable path.
#[inline]
pub(crate) fn try_square(b: &mut [Word], a: &[Word]) -> bool {
    #[cfg(target_feature = "sse2")]
    {
        if !available() {
            return false;
        }
        assert_eq!(b.len(), 2 * a.len());
        assert!(a.len() >= 2);
        // SAFETY: the CPU supports BMI2 and ADX (just checked); `b` is twice `a`'s
        // length, at least four words, and zero on entry (the contract of
        // `simple::square`).
        unsafe { sqr::square(b, a) };
        true
    }
    #[cfg(not(target_feature = "sse2"))]
    {
        let _ = (b, a);
        false
    }
}
