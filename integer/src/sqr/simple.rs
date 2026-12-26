use crate::arch::word::Word;

/// Min length for the basecase square to take the x86-64 assembly kernels (see
/// [`crate::arch::adx`], which needs SSE2 for the square). Below it the portable
/// code is about as fast (at 3-4 words the assembly is slightly slower): a short
/// square has no full strip, so the assembly only saves the final pass while paying
/// a call per one-word row. Basecase time in nanoseconds on an AMD Ryzen 5
/// 7535U (Zen 3, native codegen), portable / assembly:
/// 3 words 11.1 / 11.5, 4 words 14.3 / 15.3, 5 words 18.9 / 15.8, 8 words
/// 36.5 / 29.5, 16 words
/// 110.3 / 77.7, 32 words 403.8 / 249.2, 96 words 3289.3 / 1924.3 (measured
/// with `crossover_adx_sqr`).
#[cfg(all(
    target_arch = "x86_64",
    target_pointer_width = "64",
    not(any(force_bits = "16", force_bits = "32"))
))]
const THRESHOLD_ADX_SQR_MIN_LEN: usize = 5;

pub fn square(b: &mut [Word], a: &[Word]) {
    debug_assert!(b.len() == a.len() * 2);

    #[cfg(all(
        target_arch = "x86_64",
        target_pointer_width = "64",
        not(any(force_bits = "16", force_bits = "32"))
    ))]
    if a.len() >= THRESHOLD_ADX_SQR_MIN_LEN && crate::arch::adx::try_square(b, a) {
        return;
    }

    crate::arch::generic::sqr::square(b, a);
}
