//! Multiply-accumulate sweeps for x86-64 with BMI2 and ADX, written in inline
//! assembly.
//!
//! A portable sweep serializes multiply, add and carry, which costs several cycles per
//! word. With `mulx` (a widening multiply that leaves the flags alone) and the two
//! independent carry chains of `adcx`/`adox`, one column of `words += mult * rhs` is two
//! one-cycle lines, so the sweep runs at the multiplier's throughput: about 1.5 cycles
//! per word on Zen 3, against 3 to 4 for the portable loops.
//!
//! The four-word sweep folds its four product rows per column instead of running four
//! row sweeps: the accumulator word is loaded and stored once per column and the four
//! multiplies overlap the column's carry chains. It keeps its loop bounds in XMM
//! registers, so it is compiled only when the target has SSE2.
//!
//! The kernels are reached through the safe `try_*` entries in the parent module (see
//! [`crate::arch::features::has_bmi2_adx`]), so a baseline build stays portable. A build that enables
//! `adx` and `bmi2` at compile time needs no runtime support and also works without
//! `std`.

use core::arch::asm;

use crate::{
    arch::word::Word,
    primitive::{double_word, extend_word, split_dword},
};

/// One column of the add sweep.
///
/// `$h` receives the product's high half and `$l` its low half; `$hp` holds the high
/// half of the previous product. The CF chain forms `L + H_prev + carry`, the OF chain
/// adds the accumulator word: `words[k] += mult * rhs[k] + carry`.
macro_rules! add_column {
    ($offset:expr, $h:literal, $l:literal, $hp:literal) => {
        concat!(
            "mulx ",
            $h,
            ", ",
            $l,
            ", qword ptr [rsi + ",
            $offset,
            "]\n",
            "adcx ",
            $l,
            ", ",
            $hp,
            "\n",
            "adox ",
            $l,
            ", qword ptr [rdi + ",
            $offset,
            "]\n",
            "mov qword ptr [rdi + ",
            $offset,
            "], ",
            $l,
            "\n",
        )
    };
}

/// One column of the sub sweep: `words[k] -= mult * rhs[k] + borrow`.
///
/// The OF chain forms `L + H_prev + borrow` as in [`add_column!`]. Its complement is
/// added to the accumulator word on the CF chain, which the sweep enters with a carry
/// of 1, so the column computes `words - (L + H_prev + borrow)`.
macro_rules! sub_column {
    ($offset:expr, $h:literal, $l:literal, $hp:literal) => {
        concat!(
            "mulx ",
            $h,
            ", ",
            $l,
            ", qword ptr [rsi + ",
            $offset,
            "]\n",
            "adox ",
            $l,
            ", ",
            $hp,
            "\n",
            "not ",
            $l,
            "\n",
            "adcx ",
            $l,
            ", qword ptr [rdi + ",
            $offset,
            "]\n",
            "mov qword ptr [rdi + ",
            $offset,
            "], ",
            $l,
            "\n",
        )
    };
}

// Unrolled column blocks. The high halves alternate between the register pairs
// (r10, r11) and (r12, r13), so an even-sized block starts and ends with the previous
// high half in r12.
macro_rules! add_columns_16 {
    () => {
        concat!(
            add_column!("0", "r10", "r11", "r12"),
            add_column!("8", "r12", "r13", "r10"),
            add_column!("16", "r10", "r11", "r12"),
            add_column!("24", "r12", "r13", "r10"),
            add_column!("32", "r10", "r11", "r12"),
            add_column!("40", "r12", "r13", "r10"),
            add_column!("48", "r10", "r11", "r12"),
            add_column!("56", "r12", "r13", "r10"),
            add_column!("64", "r10", "r11", "r12"),
            add_column!("72", "r12", "r13", "r10"),
            add_column!("80", "r10", "r11", "r12"),
            add_column!("88", "r12", "r13", "r10"),
            add_column!("96", "r10", "r11", "r12"),
            add_column!("104", "r12", "r13", "r10"),
            add_column!("112", "r10", "r11", "r12"),
            add_column!("120", "r12", "r13", "r10"),
        )
    };
}
macro_rules! add_columns_4 {
    () => {
        concat!(
            add_column!("0", "r10", "r11", "r12"),
            add_column!("8", "r12", "r13", "r10"),
            add_column!("16", "r10", "r11", "r12"),
            add_column!("24", "r12", "r13", "r10"),
        )
    };
}
macro_rules! sub_columns_16 {
    () => {
        concat!(
            sub_column!("0", "r10", "r11", "r12"),
            sub_column!("8", "r12", "r13", "r10"),
            sub_column!("16", "r10", "r11", "r12"),
            sub_column!("24", "r12", "r13", "r10"),
            sub_column!("32", "r10", "r11", "r12"),
            sub_column!("40", "r12", "r13", "r10"),
            sub_column!("48", "r10", "r11", "r12"),
            sub_column!("56", "r12", "r13", "r10"),
            sub_column!("64", "r10", "r11", "r12"),
            sub_column!("72", "r12", "r13", "r10"),
            sub_column!("80", "r10", "r11", "r12"),
            sub_column!("88", "r12", "r13", "r10"),
            sub_column!("96", "r10", "r11", "r12"),
            sub_column!("104", "r12", "r13", "r10"),
            sub_column!("112", "r10", "r11", "r12"),
            sub_column!("120", "r12", "r13", "r10"),
        )
    };
}
macro_rules! sub_columns_4 {
    () => {
        concat!(
            sub_column!("0", "r10", "r11", "r12"),
            sub_column!("8", "r12", "r13", "r10"),
            sub_column!("16", "r10", "r11", "r12"),
            sub_column!("24", "r12", "r13", "r10"),
        )
    };
}

/// `words[k] += mult * rhs[k]` for all `k`; returns the carry into position `words.len()`.
///
/// The sweep takes sixteen columns per pass of its main loop, then four, then one, so
/// the columns left over by each loop cost as little as the unrolled passes.
///
/// # Safety
/// The CPU must support BMI2 and ADX (see [`crate::arch::features::has_bmi2_adx`]), and `words` must not be empty.
#[target_feature(enable = "bmi2,adx")]
#[inline]
pub(super) unsafe fn add_mul_word(words: &mut [Word], mult: Word, rhs: &[Word]) -> Word {
    debug_assert!(words.len() == rhs.len());
    debug_assert!(!words.is_empty());
    let words_ptr = words.as_mut_ptr();
    let rhs_ptr = rhs.as_ptr();
    let n = words.len();
    let carry: Word;
    asm!(
        concat!(
            "mov r9, rcx\n", "and r9, 15\n",            // r9 = n % 16
            "mov r14, r9\n", "shr r14, 2\n",           // r14 = (n % 16) / 4
            "and r9, 3\n",                             // r9 = n % 4
            "shr rcx, 4\n",                            // rcx = n / 16
            "xor r8d, r8d\n",                          // r8 = 0; CF = OF = 0
            "xor r12d, r12d\n",                        // r12 = high half of the previous product
            "test rcx, rcx\n", "jz 3f\n",
            ".p2align 5\n",
            "2:\n",
            add_columns_16!(),
            "lea rsi, [rsi + 128]\n", "lea rdi, [rdi + 128]\n",
            "lea rcx, [rcx - 1]\n", "jrcxz 9f\n", "jmp 2b\n", "9:\n",
            "3:\n", "mov rcx, r14\n", "jrcxz 5f\n",
            "4:\n",
            add_columns_4!(),
            "lea rsi, [rsi + 32]\n", "lea rdi, [rdi + 32]\n", "loop 4b\n",
            "5:\n", "mov rcx, r9\n", "jrcxz 7f\n", "6:\n",
            add_column!("0", "r10", "r11", "r12"), "mov r12, r10\n",
            "lea rsi, [rsi + 8]\n", "lea rdi, [rdi + 8]\n", "loop 6b\n",
            // carry out = last high half + CF + OF
            "7:\n", "adcx r12, r8\n", "adox r12, r8\n", "mov rax, r12\n"
        ),
        inout("rdi") words_ptr => _,
        inout("rsi") rhs_ptr => _,
        inout("rcx") n => _,
        in("rdx") mult,
        out("rax") carry,
        out("r8") _, out("r9") _, out("r10") _, out("r11") _, out("r12") _, out("r13") _, out(
            "r14"
        ) _,
        options(nostack)
    );
    carry
}

/// `words[k] -= mult * rhs[k]` for all `k`; returns the borrow out of position `words.len()`.
///
/// The borrow is the amount still owed above the sweep: the true value is
/// `words - mult * rhs = words' - borrow * B^n` for the updated `words'` and `B = 2^64`.
///
/// # Safety
/// The CPU must support BMI2 and ADX (see [`crate::arch::features::has_bmi2_adx`]), and `words` must not be empty.
#[target_feature(enable = "bmi2,adx")]
#[inline]
pub(super) unsafe fn sub_mul_word(words: &mut [Word], mult: Word, rhs: &[Word]) -> Word {
    debug_assert!(words.len() == rhs.len());
    debug_assert!(!words.is_empty());
    let words_ptr = words.as_mut_ptr();
    let rhs_ptr = rhs.as_ptr();
    let n = words.len();
    let borrow: Word;
    asm!(
        concat!(
            "mov r9, rcx\n", "and r9, 15\n",            // r9 = n % 16
            "mov r14, r9\n", "shr r14, 2\n",           // r14 = (n % 16) / 4
            "and r9, 3\n",                             // r9 = n % 4
            "shr rcx, 4\n",                            // rcx = n / 16
            "xor r8d, r8d\n",                          // r8 = 0; OF = 0
            "xor r12d, r12d\n",                        // r12 = high half of the previous product
            "test rcx, rcx\n", "jz 3f\n",
            "stc\n",                                  // first column: subtract `L + 0 + 0`
            ".p2align 5\n",
            "2:\n",
            sub_columns_16!(),
            "lea rsi, [rsi + 128]\n", "lea rdi, [rdi + 128]\n",
            // the exit must skip the `stc`: the carry out of the last column is live
            "lea rcx, [rcx - 1]\n", "jrcxz 5f\n", "jmp 2b\n",
            "3:\n", "stc\n",
            "5:\n", "mov rcx, r14\n", "jrcxz 7f\n",
            "4:\n",
            sub_columns_4!(),
            "lea rsi, [rsi + 32]\n", "lea rdi, [rdi + 32]\n", "loop 4b\n",
            "7:\n", "mov rcx, r9\n", "jrcxz 9f\n", "8:\n",
            sub_column!("0", "r10", "r11", "r12"), "mov r12, r10\n",
            "lea rsi, [rsi + 8]\n", "lea rdi, [rdi + 8]\n", "loop 8b\n",
            // borrow = last high half + OF + (1 - CF)
            "9:\n", "setnc r9b\n", "adox r12, r8\n", "add r12, r9\n", "mov rax, r12\n"
        ),
        inout("rdi") words_ptr => _,
        inout("rsi") rhs_ptr => _,
        inout("rcx") n => _,
        in("rdx") mult,
        out("rax") borrow,
        out("r8") _, out("r9") _, out("r10") _, out("r11") _, out("r12") _, out("r13") _, out(
            "r14"
        ) _,
        options(nostack)
    );
    borrow
}

/// `words[k] += rhs[k] * (mult0 + mult1 * B)`; returns the two words above the sweep.
///
/// One sweep runs per multiplier word, the second offset by one word so that its
/// products land one position higher. Both carries leave at position `n`, where the
/// last product of the second sweep lands as well.
///
/// # Safety
/// The CPU must support BMI2 and ADX (see [`crate::arch::features::has_bmi2_adx`]), and `words` must not be empty.
#[target_feature(enable = "bmi2,adx")]
#[inline]
pub(super) unsafe fn add_mul_dword(
    words: &mut [Word],
    rhs: &[Word],
    mult0: Word,
    mult1: Word,
) -> (Word, Word) {
    debug_assert!(words.len() == rhs.len());
    debug_assert!(!words.is_empty());
    let n = words.len();
    let carry0 = if mult0 != 0 {
        add_mul_word(words, mult0, rhs)
    } else {
        0
    };
    let carry1 = if mult1 != 0 && n > 1 {
        add_mul_word(&mut words[1..], mult1, &rhs[..n - 1])
    } else {
        0
    };
    // leaving at position n: carry0 + carry1 + mult1 * rhs[n - 1]
    let sum = double_word(carry0, 0)
        + double_word(carry1, 0)
        + extend_word(mult1) * extend_word(rhs[n - 1]);
    split_dword(sum)
}

/// `words[k] -= rhs[k] * (mult0 + mult1 * B)`; returns the two words still owed above
/// the sweep, to be subtracted from `words[n..]`.
///
/// # Safety
/// The CPU must support BMI2 and ADX (see [`crate::arch::features::has_bmi2_adx`]), and `words` must not be empty.
#[target_feature(enable = "bmi2,adx")]
#[inline]
pub(super) unsafe fn sub_mul_dword(
    words: &mut [Word],
    rhs: &[Word],
    mult0: Word,
    mult1: Word,
) -> (Word, Word) {
    debug_assert!(words.len() == rhs.len());
    debug_assert!(!words.is_empty());
    let n = words.len();
    let borrow0 = if mult0 != 0 {
        sub_mul_word(words, mult0, rhs)
    } else {
        0
    };
    let borrow1 = if mult1 != 0 && n > 1 {
        sub_mul_word(&mut words[1..], mult1, &rhs[..n - 1])
    } else {
        0
    };
    // owed above position n: borrow0 + borrow1 + mult1 * rhs[n - 1]
    let owed = double_word(borrow0, 0)
        + double_word(borrow1, 0)
        + extend_word(mult1) * extend_word(rhs[n - 1]);
    split_dword(owed)
}

/// `words[k] += rhs[k] * (q0 + q1 * B + q2 * B^2 + q3 * B^3)`; returns the four carry
/// words, which the caller adds to `words[n..]`.
///
/// The main loop takes five columns per pass: the carry words rotate through five
/// registers and are back in place after a pass. It keeps the loop bounds in XMM
/// registers, so it is compiled only when the target has SSE2.
///
/// # Safety
/// The CPU must support BMI2 and ADX (see [`crate::arch::features::has_bmi2_adx`]), and `words` must not be empty.
#[cfg(target_feature = "sse2")]
#[target_feature(enable = "bmi2,adx")]
#[inline]
pub(super) unsafe fn add_mul_qword(words: &mut [Word], rhs: &[Word], q: [Word; 4]) -> [Word; 4] {
    debug_assert!(words.len() == rhs.len());
    debug_assert!(!words.is_empty());
    let words_ptr = words.as_mut_ptr();
    let rhs_ptr = rhs.as_ptr();
    let n = words.len();
    let (c0, c1, c2, c3): (Word, Word, Word, Word);
    asm!(
        concat!(
            // n / 5 and n % 5 through a 128-bit multiply. All thirteen usable general
            // registers are taken, so the loop's end pointer and the tail count live in
            // xmm0 and xmm1.
            "mov rax, rcx\n",
            "movq xmm1, rcx\n",                   // n
            "mov rdx, 0xCCCCCCCCCCCCCCCD\n",
            "mul rdx\n",                          // rdx:rax = n * M,  M / 2^66 = 1/5
            "shr rdx, 2\n",                       // rdx = n / 5
            "mov rcx, r11\n",                     // fourth multiplier word into place
            "lea rax, [rdx + rdx*4]\n",            // 5 * (n / 5)
            "movq r11, xmm1\n",
            "sub r11, rax\n",                     // r11 = n % 5
            "movq xmm1, r11\n",                   // tail count
            "lea rax, [rax*8]\n",                  // 40 * (n / 5)
            "add rax, rdi\n",
            "movq xmm0, rax\n",                   // end of the main loop
            "xor r11d, r11d\n",
            "xor r12d, r12d\n",
            "xor r13d, r13d\n",
            "xor r14d, r14d\n",
            "xor r15d, r15d\n",                   // carry words = 0; CF = OF = 0
            // `test` leaves CF = OF = 0 (the first column consumes both) while setting
            // ZF from the comparison; `cmp` would leave a borrow in CF.
            "sub rax, rdi\n",
            "test rax, rax\n",
            "jz 3f\n",
            ".p2align 5\n",
            "2:\n",
            qword_columns_5!(),
            "lea rsi, [rsi + 40]\n",
            "lea rdi, [rdi + 40]\n",
            "movq rax, xmm0\n",
            "sub rax, rdi\n",                     // rdx is dead here, rax after the store
            "test rax, rax\n",
            "jne 2b\n",
            "3:\n",
            "movq rax, xmm1\n",                   // tail: n % 5 single columns
            "test rax, rax\n",                    // CF = OF = 0
            "jz 5f\n",
            "4:\n",
            qword_column!("0", "r12", "r13", "r14", "r15", "r11"),
            "mov r15, r14\n",                     // back to (c0,c1,c2,c3) = (r12,r13,r14,r15)
            "mov r14, r13\n",
            "mov r13, r12\n",
            "mov r12, r11\n",
            "lea rsi, [rsi + 8]\n",
            "lea rdi, [rdi + 8]\n",
            "movq rax, xmm1\n",
            "lea rax, [rax - 1]\n",
            "movq xmm1, rax\n",
            "test rax, rax\n",                    // CF = OF = 0
            "jnz 4b\n",
            "5:\n"
        ),
        inout("rdi") words_ptr => _,
        inout("rsi") rhs_ptr => _,
        inout("rcx") n => _,
        in("r8") q[0],
        in("r9") q[1],
        in("r10") q[2],
        // r11 is the ring's fifth slot: its input is consumed in the prologue
        inout("r11") q[3] => _,
        out("rax") _,
        out("rdx") _,
        out("xmm0") _,
        out("xmm1") _,
        out("r12") c0,
        out("r13") c1,
        out("r14") c2,
        out("r15") c3,
        options(nostack)
    );
    [c0, c1, c2, c3]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::arch::features::has_bmi2_adx;
    use crate::{
        arch::word::DoubleWord,
        primitive::{extend_word, split_dword},
    };
    use alloc::vec;
    use alloc::vec::Vec;

    /// Fixed word patterns covering the carry and borrow edge cases.
    fn pattern(n: usize, kind: usize) -> Vec<Word> {
        (0..n)
            .map(|i| match kind {
                0 => 0,
                1 => Word::MAX,
                // alternates 0x5555.. and 0xAAAA..
                2 => (Word::MAX / 3) << (i % 2),
                _ => (i as u64 + 1)
                    .wrapping_mul(0x9e37_79b9_7f4a_7c15)
                    .rotate_left(23) as Word,
            })
            .collect()
    }

    /// All `words.len() + mults.len()` limbs of `words + rhs * (mults[0] + mults[1] * B + ...)`.
    fn add_mul_ref(words: &[Word], rhs: &[Word], mults: &[Word]) -> Vec<Word> {
        let n = words.len();
        let mut col: Vec<DoubleWord> = words.iter().map(|&w| extend_word(w)).collect();
        col.resize(n + mults.len(), 0);
        for (j, &m) in mults.iter().enumerate() {
            for (i, &r) in rhs.iter().enumerate() {
                let (lo, hi) = split_dword(extend_word(r) * extend_word(m));
                col[i + j] += extend_word(lo);
                col[i + j + 1] += extend_word(hi);
            }
        }
        let mut carry = 0 as Word;
        for c in col.iter_mut() {
            let (word, next) = split_dword(*c + extend_word(carry));
            *c = extend_word(word);
            carry = next;
        }
        assert_eq!(carry, 0);
        col.iter().map(|&c| split_dword(c).0).collect()
    }

    /// The updated words and the words still owed above them after
    /// `words -= rhs * (mults[0] + mults[1] * B + ...)`.
    fn sub_mul_ref(words: &[Word], rhs: &[Word], mults: &[Word]) -> (Vec<Word>, Vec<Word>) {
        let n = words.len();
        let zeros = vec![0 as Word; n];
        let product = add_mul_ref(&zeros, rhs, mults);
        let mut owed = product[n..].to_vec();
        // Limbs are little-endian, so compare the low halves from the top.
        if crate::cmp::cmp_same_len(words, &product[..n]).is_lt() {
            // The subtraction below wraps, which owes one more at position n.
            let mut carry = true;
            for word in &mut owed {
                let (sum, overflow) = word.overflowing_add(Word::from(carry));
                *word = sum;
                carry = overflow;
                if !carry {
                    break;
                }
            }
            assert!(!carry, "the extra borrow overflows the returned carry words");
        }
        let mut borrow = false;
        let updated: Vec<Word> = words
            .iter()
            .zip(&product[..n])
            .map(|(&word, &product_word)| {
                let (diff, under1) = word.overflowing_sub(product_word);
                let (diff, under2) = diff.overflowing_sub(Word::from(borrow));
                borrow = under1 | under2;
                diff
            })
            .collect();
        (updated, owed)
    }

    /// Lengths around every unroll boundary of the sweeps: 4, 5 and 16.
    const LENGTHS: &[usize] = &[
        1, 2, 3, 4, 5, 6, 7, 8, 9, 15, 16, 17, 19, 20, 21, 31, 32, 33, 47, 48, 49, 63, 64, 65, 79,
        80, 81, 159, 160, 161,
    ];

    /// Inputs for one case: the accumulator, the operand and four multiplier words.
    fn inputs(n: usize, kind: usize) -> (Vec<Word>, Vec<Word>, [Word; 4]) {
        let words = pattern(n, kind);
        let rhs = pattern(n, (kind + 2) % 5);
        let m = pattern(4, (kind + 1) % 5);
        // one kind keeps a zero multiplier word in every other position
        let mults = [
            m[0],
            if kind == 1 { 0 } else { m[1] },
            m[2],
            if kind == 1 { 0 } else { m[3] },
        ];
        (words, rhs, mults)
    }

    #[test]
    fn add_sweeps_match_reference() {
        if !has_bmi2_adx() {
            return;
        }
        for &n in LENGTHS {
            for kind in 0..5 {
                let (words, rhs, m) = inputs(n, kind);

                let expected = add_mul_ref(&words, &rhs, &m[..1]);
                let mut w = words.clone();
                // SAFETY: the CPU supports BMI2 and ADX (checked above); `w` is not empty.
                let carry = unsafe { add_mul_word(&mut w, m[0], &rhs) };
                assert_eq!(w[..], expected[..n], "add word: n={n} kind={kind}");
                assert_eq!(carry, expected[n], "add word carry: n={n} kind={kind}");

                let expected = add_mul_ref(&words, &rhs, &m[..2]);
                let mut w = words.clone();
                // SAFETY: as above.
                let (c0, c1) = unsafe { add_mul_dword(&mut w, &rhs, m[0], m[1]) };
                assert_eq!(w[..], expected[..n], "add dword: n={n} kind={kind}");
                assert_eq!(
                    [c0, c1],
                    [expected[n], expected[n + 1]],
                    "add dword carries: n={n} kind={kind}"
                );
            }
        }
    }

    #[cfg(target_feature = "sse2")]
    #[test]
    fn add_mul_qword_matches_reference() {
        if !has_bmi2_adx() {
            return;
        }
        for &n in LENGTHS {
            for kind in 0..5 {
                let (words, rhs, m) = inputs(n, kind);
                let expected = add_mul_ref(&words, &rhs, &m);
                let mut w = words.clone();
                // SAFETY: the CPU supports BMI2 and ADX (checked above); `w` is not empty.
                let c = unsafe { add_mul_qword(&mut w, &rhs, m) };
                assert_eq!(w[..], expected[..n], "add qword: n={n} kind={kind}");
                assert_eq!(
                    c,
                    [
                        expected[n],
                        expected[n + 1],
                        expected[n + 2],
                        expected[n + 3]
                    ],
                    "add qword carries: n={n} kind={kind}"
                );
            }
        }
    }

    #[test]
    fn sub_sweeps_match_reference() {
        if !has_bmi2_adx() {
            return;
        }
        for &n in LENGTHS {
            for kind in 0..5 {
                let (words, rhs, m) = inputs(n, kind);

                let (updated, owed) = sub_mul_ref(&words, &rhs, &m[..1]);
                let mut w = words.clone();
                // SAFETY: the CPU supports BMI2 and ADX (checked above); `w` is not empty.
                let borrow = unsafe { sub_mul_word(&mut w, m[0], &rhs) };
                assert_eq!(w[..], updated[..], "sub word: n={n} kind={kind}");
                assert_eq!(borrow, owed[0], "sub word borrow: n={n} kind={kind}");

                let (updated, owed) = sub_mul_ref(&words, &rhs, &m[..2]);
                let mut w = words.clone();
                // SAFETY: as above.
                let (b0, b1) = unsafe { sub_mul_dword(&mut w, &rhs, m[0], m[1]) };
                assert_eq!(w[..], updated[..], "sub dword: n={n} kind={kind}");
                assert_eq!([b0, b1], [owed[0], owed[1]], "sub dword: n={n} kind={kind}");
            }
        }
    }
}
