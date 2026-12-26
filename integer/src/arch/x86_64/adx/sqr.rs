//! Squaring for x86-64 with BMI2 and ADX, written in inline assembly.
//!
//! A square is the diagonal `a[i] * a[i]` plus twice the off-diagonal products
//! `a[i] * a[j]` with `i < j`. The off-diagonal half is added by strips of four
//! rows, each against the words above it in the operand: a strip is the
//! four-word multiply-accumulate column shared with the multiply sweeps, so every
//! off-diagonal product is computed once and the accumulator word of a column
//! is loaded and stored once per four products. The first three columns of a
//! strip have one, two and three rows; they are taken by three short one-row
//! sweeps whose leftover halves become the first carry words. One strip call
//! replaces four row sweeps, which matters at the small operand lengths the
//! Karatsuba and Toom recursions bottom out at. The carry words leaving a strip
//! go to words that are still zero, so the strip stores them and no carry is
//! passed between strips. A final pass doubles the off-diagonal half and adds
//! the diagonal squares.
//!
//! The kernel uses XMM registers for two loop bounds, so it is compiled only on
//! targets with SSE2 (see the parent module's `try_square`). The CPU features
//! are probed through the parent module, so a baseline build stays portable; a
//! build that enables `adx` and `bmi2` at compile time needs no runtime support
//! and also works without `std`.

use core::arch::asm;

use crate::{arch::word::Word, helper_macros::debug_assert_zero};

use super::mul::add_mul_word;

/// Adds the products of four rows with the words above them in the operand.
///
/// Taking `rhs[k]` with row `j` puts the low half of the product at column
/// `k + j` and the high half at column `k + j + 1`; a row above the word has no
/// product, which leaves the first three columns with one, two and three rows.
/// The carry words of the last column land in the last four words of `words`,
/// which must be zero: the sweep stores them instead of adding them.
///
/// # Safety
/// The CPU must support BMI2 and ADX (see [`crate::arch::features::has_bmi2_adx`]), `rhs`
/// must have at least three words, and the last four words of `words` must be
/// zero.
#[target_feature(enable = "bmi2,adx")]
#[inline]
unsafe fn add_rows_above(words: &mut [Word], rhs: &[Word], rows: [Word; 4]) {
    debug_assert!(words.len() == rhs.len() + 4);
    debug_assert!(rhs.len() >= 3);
    let words_ptr = words.as_mut_ptr();
    let rhs_ptr = rhs.as_ptr();
    // after the first three columns: whole passes of five, then the remaining columns
    let main = (rhs.len() - 3) / 5;
    // SAFETY: `3 + 5 * main` is at most `rhs.len()`, which is `words.len() - 4`.
    let main_end = unsafe { words_ptr.add(3 + 5 * main) };
    // SAFETY: `rhs.len()` is `words.len() - 4`.
    let end = unsafe { words_ptr.add(rhs.len()) };
    asm!(
        concat!(
            // r11 stays zero through the first three columns. CF = OF = 0.
            "xor r11d, r11d\n",
            // Row 0 takes the first three words: columns 0, 1 and 2. The carry
            // word it leaves (r12) is the first contribution to column 3.
            "mov rdx, r8\n",
            "mulx r12, r13, qword ptr [rsi]\n",
            "adcx r13, r11\n",
            "adox r13, qword ptr [rdi]\n",
            "mov qword ptr [rdi], r13\n",
            "mulx r14, r15, qword ptr [rsi + 8]\n",
            "adcx r15, r12\n",
            "adox r15, qword ptr [rdi + 8]\n",
            "mov qword ptr [rdi + 8], r15\n",
            "mulx r12, r13, qword ptr [rsi + 16]\n",
            "adcx r13, r14\n",
            "adox r13, qword ptr [rdi + 16]\n",
            "mov qword ptr [rdi + 16], r13\n",
            "adcx r12, r11\n",
            "adox r12, r11\n",
            // Row 1 finishes column 2 with its first product. The high half of
            // that product and the low half of its second product go to column 3,
            // the high half of the second product and row 2's low half to column
            // 4, and row 2's high half to column 5.
            "mov rdx, r9\n",
            "mulx r15, r14, qword ptr [rsi + 8]\n",
            "adcx r14, r11\n",
            "adox r14, qword ptr [rdi + 16]\n",       // column 2 is complete
            "mov qword ptr [rdi + 16], r14\n",         // OF = carry into column 3
            "mulx r13, r14, qword ptr [rsi + 16]\n",  // r13 = high, r14 = low
            "mov rdx, r10\n",
            "mulx rdx, rax, qword ptr [rsi + 16]\n",  // rdx = high, rax = low
            "adox r14, r11\n",                        // low half + the carry into column 3
            "adox r13, r11\n",                        // high half + the overflow of that sum
            // Column 3: row 0's carry word, the high half of (1, 1) and the low
            // half of (1, 2). r15 counts its overflow into column 4.
            "add r12, r15\n",
            "mov r15d, 0\n",                          // leaves the carry flag alone
            "adc r15, 0\n",
            "add r12, r14\n",
            "adc r15, 0\n",
            // Column 4: the high half of (1, 2), the low half of (2, 2) and that
            // overflow; the high half of (2, 2) takes column 4's own carry.
            "add r13, rax\n",
            "adc rdx, 0\n",
            "add r13, r15\n",
            "adc rdx, 0\n",
            "mov r14, rdx\n",
            "mov r15d, 0\n",                          // carry words = (r12, r13, r14, r15)
            "lea rsi, [rsi + 24]\n",
            "lea rdi, [rdi + 24]\n",
            "movq rax, xmm0\n",
            "sub rax, rdi\n",
            // The adds above set the flags freely: `test` leaves CF = OF = 0,
            // which the first column consumes.
            "test rax, rax\n",
            "jz 3f\n",
            ".p2align 5\n",
            "2:\n",
            qword_column!("0", "r12", "r13", "r14", "r15", "r11"),
            qword_column!("8", "r11", "r12", "r13", "r14", "r15"),
            qword_column!("16", "r15", "r11", "r12", "r13", "r14"),
            qword_column!("24", "r14", "r15", "r11", "r12", "r13"),
            qword_column!("32", "r13", "r14", "r15", "r11", "r12"),
            "lea rsi, [rsi + 40]\n",
            "lea rdi, [rdi + 40]\n",
            "movq rax, xmm0\n",
            "sub rax, rdi\n",
            "test rax, rax\n",
            "jne 2b\n",
            "3:\n",
            "movq rax, xmm1\n",                      // the remaining single columns
            "sub rax, rdi\n",
            "test rax, rax\n",                       // CF = OF = 0
            "jz 5f\n",
            "4:\n",
            qword_column!("0", "r12", "r13", "r14", "r15", "r11"),
            // back to (carry words, scratch) = (r12..r15, r11)
            "mov r15, r14\n",
            "mov r14, r13\n",
            "mov r13, r12\n",
            "mov r12, r11\n",
            "lea rsi, [rsi + 8]\n",
            "lea rdi, [rdi + 8]\n",
            "movq rax, xmm1\n",
            "sub rax, rdi\n",
            "test rax, rax\n",
            "jne 4b\n",
            "5:\n",
            // the carry words are the last four columns, still zero
            "mov qword ptr [rdi], r12\n",
            "mov qword ptr [rdi + 8], r13\n",
            "mov qword ptr [rdi + 16], r14\n",
            "mov qword ptr [rdi + 24], r15\n"
        ),
        inout("rdi") words_ptr => _,
        inout("rsi") rhs_ptr => _,
        in("r8") rows[0],
        in("r9") rows[1],
        in("r10") rows[2],
        in("rcx") rows[3],
        // all thirteen usable general registers are taken, so the two loop ends
        // live in xmm0 and xmm1
        in("xmm0") main_end as u64,
        in("xmm1") end as u64,
        out("rax") _,
        out("rdx") _,
        out("r11") _,
        out("r12") _,
        out("r13") _,
        out("r14") _,
        out("r15") _,
        options(nostack)
    );
}

/// `words[2 * i]` and `words[2 * i + 1]` become twice themselves plus the two
/// halves of `squares[i] * squares[i]`; returns the carry out of the last word.
///
/// Each word is doubled through the CF chain (`w + w + CF`), so the bit shifted
/// out is the chain's next carry, and the product half is added through the OF
/// chain. A word's carry out is thus split over the two flags, and both are
/// consumed by the next word. The loop takes two words per pass, with an odd
/// word count handled by one word in front.
///
/// # Safety
/// The CPU must support BMI2 and ADX (see [`crate::arch::features::has_bmi2_adx`]).
#[target_feature(enable = "bmi2,adx")]
#[inline]
unsafe fn double_add_squares(words: &mut [Word], squares: &[Word]) -> Word {
    debug_assert!(words.len() == 2 * squares.len());
    let words_ptr = words.as_mut_ptr();
    let squares_ptr = squares.as_ptr();
    let carry: Word;
    asm!(
        concat!(
            "mov rax, rcx\n",
            "and rax, 1\n",                        // an odd word count leaves one word in front of the pairs
            "shr rcx, 1\n",                        // pairs
            // `test` leaves CF = OF = 0, which both chains start from
            "test rax, rax\n",
            "jz 8f\n",
            "mov rdx, qword ptr [rsi]\n",
            "mulx r9, rax, rdx\n",
            "mov r10, qword ptr [rdi]\n",
            "adcx r10, r10\n",
            "adox rax, r10\n",
            "mov qword ptr [rdi], rax\n",
            "mov r10, qword ptr [rdi + 8]\n",
            "adcx r10, r10\n",
            "adox r9, r10\n",
            "mov qword ptr [rdi + 8], r9\n",
            "lea rsi, [rsi + 8]\n",
            "lea rdi, [rdi + 16]\n",
            "8:\n",
            "jrcxz 7f\n",
            ".p2align 4\n",
            "6:\n",
            "mov rdx, qword ptr [rsi]\n",
            "mulx r9, rax, rdx\n",                // r9 = high half, rax = low half
            "mov r10, qword ptr [rdi]\n",
            "adcx r10, r10\n",                    // 2 * word + the bit shifted out of the word before
            "adox rax, r10\n",                    // low half + 2 * word + the carry of the word before
            "mov qword ptr [rdi], rax\n",
            "mov r10, qword ptr [rdi + 8]\n",
            "adcx r10, r10\n",
            "adox r9, r10\n",
            "mov qword ptr [rdi + 8], r9\n",
            "mov rdx, qword ptr [rsi + 8]\n",
            "mulx r9, rax, rdx\n",
            "mov r10, qword ptr [rdi + 16]\n",
            "adcx r10, r10\n",
            "adox rax, r10\n",
            "mov qword ptr [rdi + 16], rax\n",
            "mov r10, qword ptr [rdi + 24]\n",
            "adcx r10, r10\n",
            "adox r9, r10\n",
            "mov qword ptr [rdi + 24], r9\n",
            "lea rsi, [rsi + 16]\n",
            "lea rdi, [rdi + 32]\n",
            // both chains are live here: count without touching the flags
            "lea rcx, [rcx - 1]\n",
            "jrcxz 7f\n",
            "jmp 6b\n",
            "7:\n",
            "setc al\n",
            "seto r9b\n",
            "movzx eax, al\n",
            "movzx r9d, r9b\n",
            "add eax, r9d\n"
        ),
        inout("rdi") words_ptr => _,
        inout("rsi") squares_ptr => _,
        inout("rcx") squares.len() => _,
        out("rax") carry,
        out("rdx") _,
        out("r9") _,
        out("r10") _,
        options(nostack)
    );
    carry
}

/// `b = a * a`, where `b` is zero on entry (the contract of `simple::square`).
///
/// Up to three rows in front of the first full strip go through the one-word
/// sweep.
///
/// # Safety
/// The CPU must support BMI2 and ADX (see [`crate::arch::features::has_bmi2_adx`]), `b`
/// must be twice the length of `a` and zero on entry, and `a` must not be
/// shorter than two words.
#[target_feature(enable = "bmi2,adx")]
#[inline]
pub(super) unsafe fn square(b: &mut [Word], a: &[Word]) {
    debug_assert!(a.len() >= 2 && b.len() == 2 * a.len());
    let n = a.len();

    let first = (n - 1) % 4;
    for row in 0..first {
        // the carry leaves at column n + row, which is still zero
        let carry = add_mul_word(&mut b[2 * row + 1..n + row], a[row], &a[row + 1..]);
        b[n + row] = carry;
    }

    // Strip i covers rows i..i + 3 against a[i + 1..]: columns 2i + 1 to n + i + 3,
    // where the last four are the carry words. The strip before wrote up to
    // column n + i - 1, so those four are still zero. The last row, n - 1, has
    // no words above it and belongs to no strip.
    let mut i = first;
    while i + 3 <= n - 2 {
        let rows = [a[i], a[i + 1], a[i + 2], a[i + 3]];
        add_rows_above(&mut b[2 * i + 1..n + i + 4], &a[i + 1..], rows);
        i += 4;
    }

    // no carry can leave: a * a < B^(2n)
    debug_assert_zero!(double_add_squares(b, a));
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::arch::features::has_bmi2_adx;
    use crate::test_utils::schoolbook_mul;
    use alloc::vec;
    use alloc::vec::Vec;

    /// Fixed word patterns covering the carry edge cases.
    fn pattern(n: usize, kind: usize) -> Vec<Word> {
        (0..n)
            .map(|i| match kind {
                0 => 0,
                1 => Word::MAX,
                // alternates 0x5555.. and 0xAAAA..
                2 => (Word::MAX / 3) << (i % 2),
                3 => (Word::MAX / 5) << (i % 2),
                _ => (i as u64 + 1)
                    .wrapping_mul(0x9e37_79b9_7f4a_7c15)
                    .rotate_left(23) as Word,
            })
            .collect()
    }

    /// Operand lengths around every boundary of the strips: up to three leading
    /// one-word rows (n mod 4), the first strip at 5 words, whole passes of five
    /// columns behind a strip's staircase, and zero to four leftover columns.
    const LENGTHS: &[usize] = &[
        2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25,
    ];

    #[test]
    fn square_matches_schoolbook() {
        if !has_bmi2_adx() {
            return;
        }
        for &n in LENGTHS {
            for kind in 0..5 {
                let a = pattern(n, kind);
                let mut b = vec![0 as Word; 2 * n];
                // SAFETY: the CPU supports BMI2 and ADX (checked above); `b` is twice
                // `a`'s length and zero on entry.
                unsafe { square(&mut b, &a) };
                assert_eq!(b[..], schoolbook_mul(&a, &a)[..], "n={n} kind={kind}");
            }
        }
    }
}
