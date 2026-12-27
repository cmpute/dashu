//! x86-64 kernels for BMI2 and ADX, written in inline assembly.
//!
//! The kernels accelerate the multiply-accumulate sweeps of `mul::simple` and the
//! basecase squaring of `sqr::simple`. Each `try_*` entry checks that the CPU
//! supports BMI2 and ADX through [`crate::arch::features`] (and, for the kernels
//! that use XMM registers, that the target compiles with SSE2) and then calls a
//! private `#[target_feature]` kernel. The length thresholds that decide when to
//! try the assembly live in the calling operation modules, not here.

use static_assertions::const_assert_eq;

use crate::arch::word::Word;

// The assembly moves 64-bit words and passes 64-bit pointers and lengths.
const_assert_eq!(core::mem::size_of::<Word>(), core::mem::size_of::<u64>());
const_assert_eq!(core::mem::size_of::<usize>(), core::mem::size_of::<u64>());

/// One column of the four-word sweep.
///
/// `A,B,C,D` hold the carry words `c0..c3` going in and `P` is scratch; coming out the
/// new `c0..c3` sit in `(P, A, B, C)` and `D` is free. The OF chain carries each line's
/// own carry and the CF chain the carry of the `c_j` addition, so a column is five
/// one-cycle lines while its four multiplies overlap them.
///
/// `rdx` holds the operand word (dead after the fourth product), `rax` the product's
/// low half or the updated accumulator word, and `r8, r9, r10, rcx` the four multipliers.
#[cfg(target_feature = "sse2")]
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

/// Five consecutive columns of the four-word sweep. The carry words rotate
/// through the five registers and come back in place after the fifth column, so
/// the sequence can repeat every pass of the main loop.
#[cfg(target_feature = "sse2")]
macro_rules! qword_columns_5 {
    () => {
        concat!(
            qword_column!("0", "r12", "r13", "r14", "r15", "r11"),
            qword_column!("8", "r11", "r12", "r13", "r14", "r15"),
            qword_column!("16", "r15", "r11", "r12", "r13", "r14"),
            qword_column!("24", "r14", "r15", "r11", "r12", "r13"),
            qword_column!("32", "r13", "r14", "r15", "r11", "r12"),
        )
    };
}

mod mul;
#[cfg(target_feature = "sse2")]
mod sqr;

/// Whether the assembly kernels that keep loop bounds in XMM registers — the
/// four-word sweep and the basecase square — can run: the CPU has BMI2 and ADX
/// and the target is compiled with SSE2.
#[inline]
pub(crate) fn has_xmm_kernels() -> bool {
    cfg!(target_feature = "sse2") && crate::arch::features::has_bmi2_adx()
}

/// Adds `mult * rhs` to `words` with the assembly sweep when BMI2 and ADX are
/// available; returns the carry into position `words.len()`.
///
/// Returns `None` if the CPU lacks the features.
#[inline]
pub(crate) fn try_add_mul_word(words: &mut [Word], mult: Word, rhs: &[Word]) -> Option<Word> {
    if !crate::arch::features::has_bmi2_adx() {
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
    if !crate::arch::features::has_bmi2_adx() {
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
    if !crate::arch::features::has_bmi2_adx() {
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
    if !crate::arch::features::has_bmi2_adx() {
        return None;
    }
    assert_eq!(words.len(), rhs.len());
    assert!(!words.is_empty());
    // SAFETY: the CPU supports BMI2 and ADX (just checked); the lengths match and
    // `words` is non-empty.
    Some(unsafe { mul::sub_mul_dword(words, rhs, mult0, mult1) })
}

/// Adds `rhs * (q0 + q1 * B + q2 * B^2 + q3 * B^3)` to `words` with the assembly
/// sweep when BMI2 and ADX are available and the target has SSE2; returns the
/// four carry words.
///
/// Returns `None` if the CPU lacks the features or SSE2 is disabled.
#[inline]
pub(crate) fn try_add_mul_qword(
    words: &mut [Word],
    rhs: &[Word],
    q: [Word; 4],
) -> Option<[Word; 4]> {
    #[cfg(target_feature = "sse2")]
    {
        if !has_xmm_kernels() {
            return None;
        }
        assert_eq!(words.len(), rhs.len());
        assert!(!words.is_empty());
        // SAFETY: the CPU supports BMI2 and ADX and the target has SSE2 (just
        // checked); the lengths match and `words` is non-empty.
        Some(unsafe { mul::add_mul_qword(words, rhs, q) })
    }
    #[cfg(not(target_feature = "sse2"))]
    {
        let _ = (words, rhs, q);
        None
    }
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
        if !has_xmm_kernels() {
            return false;
        }
        assert_eq!(b.len(), 2 * a.len());
        assert!(a.len() >= 2);
        // SAFETY: the CPU supports BMI2 and ADX and the target has SSE2 (just
        // checked); `b` is twice `a`'s length, at least four words, and zero on
        // entry (the contract of `simple::square`).
        unsafe { sqr::square(b, a) };
        true
    }
    #[cfg(not(target_feature = "sse2"))]
    {
        let _ = (b, a);
        false
    }
}
