use crate::arch::word::Word;

/// Min length for the basecase square to take the x86-64 assembly kernels (see
/// [`crate::arch::adx`]). Below it the portable code is as fast: a short square
/// has no full strip, so the assembly only saves the final pass while paying
/// a call per one-word row. Basecase time in nanoseconds on an AMD Ryzen 5
/// 7535U (Zen 3, native codegen, assembly forced), portable / assembly:
/// 3 words 10.9 / 11.6, 4 words 14.4 / 14.9, 5 words 21.0 / 15.5, 8 words
/// 36.3 / 28.5, 16 words
/// 107.6 / 73.6, 32 words 395.0 / 232.0, 96 words 3477.0 / 1826.7 (measured
/// with `crossover_adx_sqr`).
#[cfg(all(target_arch = "x86_64", not(any(force_bits = "16", force_bits = "32"))))]
const THRESHOLD_ADX_SQR_MIN_LEN: usize = 5;

pub fn square(b: &mut [Word], a: &[Word]) {
    debug_assert!(b.len() == a.len() * 2);

    #[cfg(all(target_arch = "x86_64", not(any(force_bits = "16", force_bits = "32"))))]
    if a.len() >= THRESHOLD_ADX_SQR_MIN_LEN && crate::arch::adx::try_square(b, a) {
        return;
    }

    crate::arch::generic::sqr::square(b, a);
}
