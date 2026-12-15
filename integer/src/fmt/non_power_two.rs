//! Format in a non-power-of-two radix.

use super::{digit_writer::DigitWriter, DoubleEnd, InRadixWriter, PreparedForFormatting};
use crate::{
    arch::word::{DoubleWord, Word},
    buffer::Buffer,
    div::{self, barrett},
    helper_macros::debug_assert_zero,
    log,
    math::{bit_len, shl_dword},
    memory::{self, Memory, MemoryAllocation},
    ops::DivRem,
    primitive::{double_word, shrink_dword, split_dword},
    radix::{self, Digit},
    repr::{
        Repr,
        TypedReprRef::{self, *},
    },
    shift,
};
use alloc::{alloc::Layout, vec::Vec};
use core::{
    fmt::{self, Formatter},
    mem,
};

/// Format in chunks of CHUNK_LEN * digits_per_word.
const CHUNK_LEN: usize = 16;

/// Decimal digit pairs packed as [tens, ones], indexed by a two-digit value.
///
/// Extracting two digits per division halves the serial division chain in the
/// base-10 digit loops (the divisor 100 rides the same per-word reciprocal as
/// the single digit 10, at the same cost per step).
static DECIMAL_PAIRS: [(u8, u8); 100] = {
    let mut table = [(0u8, 0u8); 100];
    let mut i = 0;
    while i < 100 {
        table[i] = (((i / 10) as u8), ((i % 10) as u8));
        i += 1;
    }
    table
};

/// Writes `word` in base 10 padded with zeros to exactly `width` digits.
///
/// `word` must fit in `width` digits.
fn write_word_decimal_padded(dw: &mut DigitWriter, word: Word, width: usize) -> fmt::Result {
    let mut buf = [0u8; 20];
    let mut w = word;
    let mut i = buf.len();
    while w >= 100 {
        let q = w / 100;
        let (tens, ones) = DECIMAL_PAIRS[(w - q * 100) as usize];
        buf[i - 1] = ones;
        buf[i - 2] = tens;
        i -= 2;
        w = q;
    }
    if w >= 10 {
        let (tens, ones) = DECIMAL_PAIRS[w as usize];
        buf[i - 1] = ones;
        buf[i - 2] = tens;
        i -= 2;
    } else {
        i -= 1;
        buf[i] = w as u8;
    }
    // zero-pad to the requested width
    let digits = buf.len() - i;
    debug_assert!(width >= digits, "word does not fit the requested width");
    let pad = width - digits;
    if pad > 0 {
        dw.write(&[0u8; 20][..pad])?;
    }
    dw.write(&buf[i..])
}

impl InRadixWriter<'_> {
    pub fn fmt_non_power_two(&self, f: &mut Formatter) -> fmt::Result {
        debug_assert!(radix::is_radix_valid(self.radix) && !self.radix.is_power_of_two());

        if let RefSmall(dword) = self.magnitude {
            if let Some(word) = shrink_dword(dword) {
                let mut prepared = PreparedWord::new(word, self.radix, 1);
                return self.format_prepared(f, &mut prepared);
            } else {
                let mut prepared = PreparedDword::new(dword, self.radix);
                return self.format_prepared(f, &mut prepared);
            }
        }

        let radix_info = radix::radix_info(self.radix);
        let max_digits = self.magnitude.len() * (radix_info.digits_per_word + 1);
        if max_digits <= CHUNK_LEN * radix_info.digits_per_word {
            let mut prepared = PreparedMedium::new(self.magnitude, self.radix);
            self.format_prepared(f, &mut prepared)
        } else {
            let mut prepared = PreparedLarge::new(self.magnitude, self.radix);
            self.format_prepared(f, &mut prepared)
        }
    }
}

impl DoubleEnd<'_> {
    pub fn fmt_non_power_two(&self, f: &mut Formatter) -> fmt::Result {
        match self.magnitude {
            RefSmall(dword) => {
                // if the number is small enough, we directly prepare all digits
                if let Some(word) = shrink_dword(dword) {
                    let mut prepared = PreparedWord::new(word, 10, 1);
                    let digits = match word {
                        0 => 0,
                        _ => prepared.width(),
                    };
                    self.format_prepared(f, digits, &mut prepared, None)
                } else {
                    let mut prepared = PreparedDword::new(dword, 10);
                    self.format_prepared(f, prepared.width(), &mut prepared, None)
                }
            }
            RefLarge(words) => {
                // otherwise, find the least and most significant digits that fit in a word.
                // for the least significant digits, use the normal remainder algorithm
                // for most significant digits, use the logarithm to find the top bits
                let low_digits = div::rem_by_word(words, radix::RADIX10_INFO.range_per_word);
                let mut prepared_low =
                    PreparedWord::new(low_digits, 10, radix::RADIX10_INFO.digits_per_word);

                let (exp, pow) = log::repr::log_word_base(words, 10);
                let mut pow = pow.into_buffer();
                // there are exp + 1 digits, pow = 10^exp, we need to divide the target number
                // by 10^(exp + 1 - digits_per_word) = pow / 10^(digits_per_word-1) to get the high digits
                debug_assert_zero!(div::div_by_word_in_place(
                    &mut pow,
                    radix::RADIX10_INFO.range_per_word / 10
                ));
                pow.pop_zeros();
                debug_assert!(pow.len() > 1);

                let mut words = Buffer::from(words);
                let (shift, fast_div_pow) = div::normalize(&mut pow);
                let words_top = shift::shl_in_place(&mut words, shift);
                let (words_top, words_lo) = if words_top == 0 {
                    let (words_top, words_lo) = words.split_last_mut().unwrap();
                    (*words_top, words_lo)
                } else {
                    (words_top, &mut words[..])
                };
                let high_digits =
                    div::div_rem_highest_word(words_top, words_lo, &pow, fast_div_pow);
                let mut prepared_high =
                    PreparedWord::new(high_digits, 10, radix::RADIX10_INFO.digits_per_word);

                self.format_prepared(f, exp + 1, &mut prepared_high, Some(&mut prepared_low))
            }
        }
    }
}

/// A `Word` prepared for formatting.
struct PreparedWord {
    // digits[start_index..] actually used.
    digits: [u8; radix::MAX_WORD_DIGITS_NON_POW_2],
    start_index: usize,
}

impl PreparedWord {
    /// Prepare a `Word` for formatting.
    ///
    /// If the input has less digits than min_digits, then zero padding will be appended.
    fn new(mut word: Word, radix: Digit, min_digits: usize) -> PreparedWord {
        debug_assert!(radix::is_radix_valid(radix) && !radix.is_power_of_two());
        let radix_info = radix::radix_info(radix);

        let mut prepared = PreparedWord {
            digits: [0; radix::MAX_WORD_DIGITS_NON_POW_2],
            start_index: radix::MAX_WORD_DIGITS_NON_POW_2,
        };

        let max_start = radix::MAX_WORD_DIGITS_NON_POW_2 - min_digits;
        while prepared.start_index > max_start || word != 0 {
            let (new_word, d) = radix_info.fast_div_radix.div_rem(word, radix as _);
            word = new_word;
            prepared.start_index -= 1;
            prepared.digits[prepared.start_index] = d as u8;
        }

        prepared
    }
}

impl PreparedForFormatting for PreparedWord {
    fn width(&self) -> usize {
        radix::MAX_WORD_DIGITS_NON_POW_2 - self.start_index
    }

    fn write(&mut self, digit_writer: &mut DigitWriter) -> fmt::Result {
        digit_writer.write(&self.digits[self.start_index..])
    }
}

/// A `DoubleWord` prepared for formatting.
struct PreparedDword {
    // digits[start_index..] actually used.
    digits: [u8; radix::MAX_DWORD_DIGITS_NON_POW_2],
    start_index: usize,
}

impl PreparedDword {
    /// Prepare a `DoubleWord` for formatting.
    fn new(dword: DoubleWord, radix: Digit) -> PreparedDword {
        debug_assert!(radix::is_radix_valid(radix) && !radix.is_power_of_two());
        debug_assert!(dword > Word::MAX as DoubleWord);
        let radix_info = radix::radix_info(radix);

        let mut prepared = PreparedDword {
            digits: [0; radix::MAX_DWORD_DIGITS_NON_POW_2],
            start_index: radix::MAX_DWORD_DIGITS_NON_POW_2,
        };

        // extract digits from three parts separated by range_per_word
        let shift = radix_info.range_per_word.leading_zeros();
        let range_div = &radix_info.fast_div_range_per_word;

        let (lo, mid, hi) = shl_dword(dword, shift);
        let (q1, r) = range_div.div_rem_2by1(double_word(mid, hi));
        let (q0, mut p0) = range_div.div_rem_2by1(double_word(lo, r));
        p0 >>= shift;

        // since: hi < 2^shift, range_per_word < 2^(WORD_BITS - shift),
        // we have: q1 = [hi, mid] / range_per_word < 2^(2*shift)
        // meanwhile, for radix 2~36 it can be verified that: shift <= 4 for WORD_BITS = 16 or 32 or 64
        // so q1 * 2^shift < 2^(3*shift) < 2^16, the shifting below won't overflow
        let q = double_word(q0, q1) << shift;
        let (mut p2, mut p1) = range_div.div_rem_2by1(q);
        p1 >>= shift;

        // extract digits from each part
        let mut get_digit = |p: &mut Word| {
            let (new_p, d) = radix_info.fast_div_radix.div_rem(*p, radix as _);
            *p = new_p;
            prepared.start_index -= 1;
            prepared.digits[prepared.start_index] = d as u8;
        };
        for _ in 0..radix_info.digits_per_word {
            get_digit(&mut p0);
        }
        for _ in 0..radix_info.digits_per_word {
            if p1 == 0 && p2 == 0 {
                break;
            }
            get_digit(&mut p1);
        }
        while p2 != 0 {
            get_digit(&mut p2);
        }

        prepared
    }
}

impl PreparedForFormatting for PreparedDword {
    fn width(&self) -> usize {
        radix::MAX_DWORD_DIGITS_NON_POW_2 - self.start_index
    }

    fn write(&mut self, digit_writer: &mut DigitWriter) -> fmt::Result {
        digit_writer.write(&self.digits[self.start_index..])
    }
}

/// A medium number prepared for formatting.
/// Must have no more than CHUNK_LEN * digits_per_word digits.
struct PreparedMedium {
    top_group: PreparedWord,
    // Little endian in groups of digits_per_word.
    low_groups: [Word; CHUNK_LEN],
    num_low_groups: usize,
    radix: Digit,
}

impl PreparedMedium {
    /// Prepare a medium number for formatting.
    fn new(number: TypedReprRef<'_>, radix: Digit) -> PreparedMedium {
        debug_assert!(radix::is_radix_valid(radix) && !radix.is_power_of_two());
        let radix_info = radix::radix_info(radix);

        let (mut buffer, mut buffer_len) = repr_to_chunk_buffer(number);

        let mut low_groups = [0; CHUNK_LEN];
        let mut num_low_groups = 0;

        let shift = radix_info.range_per_word.leading_zeros();
        while buffer_len > 1 {
            let rem = div::fast_div_by_word_in_place(
                &mut buffer[..buffer_len],
                shift,
                radix_info.fast_div_range_per_word,
            );
            low_groups[num_low_groups] = rem;
            num_low_groups += 1;

            while buffer[buffer_len - 1] == 0 {
                buffer_len -= 1;
            }
        }
        debug_assert!(buffer_len == 1);
        PreparedMedium {
            top_group: PreparedWord::new(buffer[0], radix, 1),
            low_groups,
            num_low_groups,
            radix,
        }
    }
}

impl PreparedForFormatting for PreparedMedium {
    fn width(&self) -> usize {
        let radix_info = radix::radix_info(self.radix);
        self.top_group.width() + self.num_low_groups * radix_info.digits_per_word
    }

    fn write(&mut self, digit_writer: &mut DigitWriter) -> fmt::Result {
        let radix_info = radix::radix_info(self.radix);

        self.top_group.write(digit_writer)?;

        if self.radix == 10 {
            // fast path: two-digit table extraction, no per-digit division
            for group_word in self.low_groups[..self.num_low_groups].iter().rev() {
                write_word_decimal_padded(digit_writer, *group_word, radix_info.digits_per_word)?;
            }
            return Ok(());
        }

        for group_word in self.low_groups[..self.num_low_groups].iter().rev() {
            let mut prepared =
                PreparedWord::new(*group_word, self.radix, radix_info.digits_per_word);
            prepared.write(digit_writer)?;
        }
        Ok(())
    }
}

/// A large number prepared for formatting.
struct PreparedLarge {
    top_chunk: PreparedMedium,
    // radix^((digits_per_word * CHUNK_LEN) << i)
    radix_powers: Vec<Repr>,
    // a reciprocal per power for the splits (see `div::barrett`), aligned
    // with radix_powers: `None` below the reciprocal floor
    reciprocals: Vec<Option<barrett::PreparedDivisor>>,
    // scratch of a split through the largest of them
    split_layout: Layout,
    // little endian chunks: (i, (digits_per_word * CHUNK_LEN)<<i digit number)
    // decreasing in size, so there is a logarithmic number of them
    big_chunks: Vec<(usize, Repr)>,
    radix: Digit,
}

impl PreparedLarge {
    /// Prepare a medium number for formatting in a non-power-of-2 radix.
    fn new(number: TypedReprRef<'_>, radix: Digit) -> PreparedLarge {
        debug_assert!(radix::is_radix_valid(radix) && !radix.is_power_of_two());
        let radix_info = radix::radix_info(radix);

        let chunk_power = Repr::from_word(radix_info.range_per_word)
            .as_typed()
            .pow(CHUNK_LEN);
        if chunk_power.as_typed() > number {
            return PreparedLarge {
                top_chunk: PreparedMedium::new(number, radix),
                radix_powers: Vec::new(),
                reciprocals: Vec::new(),
                split_layout: memory::zero_layout(),
                big_chunks: Vec::new(),
                radix,
            };
        }

        // Each successive radix_power is ~2x the length of the previous (built
        // by repeated squaring), so the number of powers is logarithmic in the
        // ratio of the number's length to the chunk length. big_chunks has at
        // most one entry per power, so it shares the same capacity. Preallocate
        // once to avoid regrowing the vectors during the loop.
        let capacity = bit_len(number.len() / chunk_power.len()) as usize + 2;
        let mut radix_powers = Vec::with_capacity(capacity);
        let mut big_chunks = Vec::with_capacity(capacity);
        radix_powers.push(chunk_power);
        loop {
            let prev = radix_powers.last().unwrap();
            // Avoid multiplication if we know prev * prev > number just by looking at lengths.
            if 2 * prev.len() - 1 > number.len() {
                break;
            }

            // 2 * prev.len() is at most 1 larger than number.len().
            let new = prev.as_typed().sqr();
            if new.as_typed() > number {
                break;
            }
            radix_powers.push(new);
        }

        let mut power_iter = radix_powers.iter().enumerate().rev();
        let mut x = {
            let (i, p) = power_iter.next().unwrap();
            let (q, r) = number.div_rem(p.as_typed());
            big_chunks.push((i, r));
            q
        };
        for (i, p) in power_iter {
            if x.as_typed() >= p.as_typed() {
                let (q, r) = x.into_typed().div_rem(p.as_typed());
                big_chunks.push((i, r));
                x = q;
            }
        }

        // A reciprocal for every power the chunks are divided by, from the
        // floor up (see `dividing_powers`), the top power included: it faces
        // a single division, the largest of them all, which repays it.
        let floor = div::threshold::barrett_split();
        let dividing = dividing_powers(&big_chunks, &radix_powers);
        let reciprocals: Vec<Option<barrett::PreparedDivisor>> = radix_powers
            .iter()
            .enumerate()
            .map(|(j, p)| {
                let words = p.as_slice();
                (floor != 0 && words.len() >= floor && matches!(dividing, Some(top) if j <= top))
                    .then(|| barrett::PreparedDivisor::new(words, 2 * words.len()))
            })
            .collect();
        let split_layout = reciprocals
            .iter()
            .flatten()
            .map(|reciprocal| reciprocal.memory_requirement())
            .fold(memory::zero_layout(), memory::max_layout);

        PreparedLarge {
            top_chunk: PreparedMedium::new(x.as_typed(), radix),
            radix_powers,
            reciprocals,
            split_layout,
            big_chunks,
            radix,
        }
    }

    /// Write (digits_per_word * CHUNK_LEN) << i digits.
    ///
    /// `memory` is the scratch of the reciprocal splits, shared by the
    /// whole tree below (the splits run one at a time).
    fn write_big_chunk(
        &self,
        digit_writer: &mut DigitWriter,
        i: usize,
        x: Repr,
        memory: &mut Memory<'_>,
    ) -> fmt::Result {
        if i == 0 {
            self.write_chunk(digit_writer, x)
        } else if let Some(reciprocal) = &self.reciprocals[i - 1] {
            let (q, r) = barrett::div_rem_power(x.as_slice(), reciprocal, memory);
            self.write_big_chunk(digit_writer, i - 1, q, memory)?;
            self.write_big_chunk(digit_writer, i - 1, r, memory)
        } else {
            let (q, r) = x.into_typed().div_rem(self.radix_powers[i - 1].as_typed());
            self.write_big_chunk(digit_writer, i - 1, q, memory)?;
            self.write_big_chunk(digit_writer, i - 1, r, memory)
        }
    }

    /// Write digits_per_word * CHUNK_LEN digits.
    fn write_chunk(&self, digit_writer: &mut DigitWriter, x: Repr) -> fmt::Result {
        let radix_info = radix::radix_info(self.radix);
        let (mut buffer, mut buffer_len) = repr_to_chunk_buffer(x.as_typed());

        let mut groups = [0; CHUNK_LEN];

        let shift = radix_info.range_per_word.leading_zeros();
        for group in groups.iter_mut() {
            *group = div::fast_div_by_word_in_place(
                &mut buffer[..buffer_len],
                shift,
                radix_info.fast_div_range_per_word,
            );
            while buffer_len != 0 && buffer[buffer_len - 1] == 0 {
                buffer_len -= 1;
            }
        }
        assert_eq!(buffer_len, 0);

        if self.radix == 10 {
            for group in groups.iter().rev() {
                write_word_decimal_padded(digit_writer, *group, radix_info.digits_per_word)?;
            }
            return Ok(());
        }

        for group in groups.iter().rev() {
            let mut prepared = PreparedWord::new(*group, self.radix, radix_info.digits_per_word);
            prepared.write(digit_writer)?;
        }

        Ok(())
    }
}

impl PreparedForFormatting for PreparedLarge {
    fn width(&self) -> usize {
        let mut num_digits = self.top_chunk.width();
        let radix_info = radix::radix_info(self.radix);
        for (i, _) in &self.big_chunks {
            num_digits += (radix_info.digits_per_word * CHUNK_LEN) << i;
        }
        num_digits
    }

    fn write(&mut self, digit_writer: &mut DigitWriter) -> fmt::Result {
        self.top_chunk.write(digit_writer)?;

        // Nothing is allocated when no power has a reciprocal.
        let mut allocation = MemoryAllocation::new(self.split_layout);
        let mut memory = allocation.memory();
        let mut big_chunks = mem::take(&mut self.big_chunks);
        for (i, val) in big_chunks.drain(..).rev() {
            self.write_big_chunk(digit_writer, i, val, &mut memory)?;
        }
        Ok(())
    }
}

/// The largest of the radix powers that the chunks are divided by when they
/// are written, or `None` when every chunk is below the smallest power, so
/// that none of them divides.
///
/// A chunk at level `i` is below `radix_powers[i]`. It is written by dividing
/// it by the largest power not above it, and each of the two parts by the
/// power below that, down to the smallest: the powers that divide run from
/// the smallest up to that largest one, and none above it ever does.
fn dividing_powers(big_chunks: &[(usize, Repr)], radix_powers: &[Repr]) -> Option<usize> {
    big_chunks
        .iter()
        .filter_map(|&(level, ref chunk)| {
            (0..level)
                .rev()
                .find(|&j| chunk.as_typed() >= radix_powers[j].as_typed())
        })
        .max()
}

fn repr_to_chunk_buffer(x: TypedReprRef<'_>) -> ([Word; CHUNK_LEN], usize) {
    let mut buffer = [0; CHUNK_LEN];

    match x {
        TypedReprRef::RefSmall(dword) => {
            let (lo, hi) = split_dword(dword);
            buffer[0] = lo;
            if hi != 0 {
                buffer[1] = hi;
                (buffer, 2)
            } else {
                (buffer, 1)
            }
        }
        TypedReprRef::RefLarge(words) => {
            let buffer_len = words.len();
            buffer[..buffer_len].copy_from_slice(words);
            (buffer, buffer_len)
        }
    }
}

/// Utility function to print usize in decimal digits
pub fn write_usize_decimals(f: &mut fmt::Formatter, u: usize) -> fmt::Result {
    let mut prepared = PreparedWord::new(u as Word, 10, 1);
    let mut writer = DigitWriter::new(f, radix::DigitCase::NoLetters);
    prepared.write(&mut writer)?;
    writer.flush()
}

#[cfg(test)]
mod tests {
    use super::*;
    use alloc::vec;

    /// `β^n`, so that powers compare by their exponents.
    fn power(n: usize) -> Repr {
        let mut words = vec![0 as Word; n + 1];
        words[n] = 1;
        Repr::from_buffer(Buffer::from(&words[..]))
    }

    #[test]
    fn test_dividing_powers() {
        // radix^(16·2^i) words: 16, 32, 64, 128
        let radix_powers: Vec<Repr> = (0..4).map(|i| power(16 << i)).collect();
        let chunk = |n: usize, level: usize| (level, power(n));

        // between the 32-word and the 64-word power: divided by the 32-,
        // 16-word and smallest powers
        assert_eq!(dividing_powers(&[chunk(33, 2)], &radix_powers), Some(1));
        assert_eq!(dividing_powers(&[chunk(63, 3)], &radix_powers), Some(1));
        // at the power itself it counts; the power of its own level does not
        assert_eq!(dividing_powers(&[chunk(32, 2)], &radix_powers), Some(1));
        assert_eq!(dividing_powers(&[chunk(64, 2)], &radix_powers), Some(1));
        // a top chunk below every power leaves the lower chunks to decide
        assert_eq!(dividing_powers(&[chunk(1, 3), chunk(40, 2)], &radix_powers), Some(1));
        assert_eq!(
            dividing_powers(&[chunk(1, 3), chunk(70, 2), chunk(20, 1)], &radix_powers),
            Some(1)
        );
        // every chunk below the smallest power: none divides
        assert_eq!(dividing_powers(&[chunk(1, 3), chunk(0, 1)], &radix_powers), None);
        assert_eq!(dividing_powers(&[], &radix_powers), None);
    }
}
