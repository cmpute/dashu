//! Square.

use alloc::alloc::Layout;
use static_assertions::const_assert;

use crate::{
    arch::word::Word,
    div,
    memory::{self, Memory},
};
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
use crate::{helper_macros::debug_assert_zero, Sign};

mod karatsuba;
mod simple;
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
mod ss;
pub(crate) mod toom_3;
mod toom_4;

/// If operand length <= this, simple squaring will be used.
const THRESHOLD_SIMPLE_SQR_DEFAULT: usize = 30;
const_assert!(THRESHOLD_SIMPLE_SQR_DEFAULT >= MIN_THRESHOLD_SIMPLE_SQR);

/// Smallest usable value of the simple squaring threshold: the Karatsuba kernel squares
/// both halves of its operand through [`sqr`], which takes at least two words, so it
/// must not be entered below four words. Used to clamp runtime tuning values.
const MIN_THRESHOLD_SIMPLE_SQR: usize = 3;
const_assert!(MIN_THRESHOLD_SIMPLE_SQR + 1 >= karatsuba::MIN_LEN);

/// If operand length <= this, Karatsuba squaring will be used.
const THRESHOLD_KARATSUBA_SQR_DEFAULT: usize = 96;
const_assert!(THRESHOLD_KARATSUBA_SQR_DEFAULT + 1 >= toom_3::MIN_LEN);

/// If operand length <= this, Toom-4 squaring will be used.
const THRESHOLD_TOOM4_SQR_DEFAULT: usize = 1000;
const_assert!(THRESHOLD_TOOM4_SQR_DEFAULT + 1 >= toom_4::MIN_LEN);
const_assert!(THRESHOLD_TOOM4_SQR_DEFAULT > THRESHOLD_KARATSUBA_SQR_DEFAULT);

/// Environment-variable overrides for squaring thresholds.
///
/// When the `tuning` feature is active the user may set `DASHU_THRESHOLD_SIMPLE_SQR`,
/// `DASHU_THRESHOLD_KARATSUBA_SQR` or `DASHU_THRESHOLD_TOOM4_SQR` to override the
/// compile-time defaults. As for the multiplication thresholds, each value is
/// clamped so that no kernel is entered below its minimum length. Unlike the
/// multiplication's schoolbook kernel, the squaring one has no length limit, so
/// the base-case threshold carries no upper bound. Above the Toom-4 threshold the
/// transform entry follows the multiplication's SS threshold
/// (`DASHU_THRESHOLD_SS_NTT`), so there is no squaring-specific knob for it.
mod threshold {
    #[inline]
    pub fn simple() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_SIMPLE_SQR") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(super::MIN_THRESHOLD_SIMPLE_SQR);
                }
            }
        }
        super::THRESHOLD_SIMPLE_SQR_DEFAULT
    }
    #[inline]
    pub fn karatsuba() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_KARATSUBA_SQR") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(super::toom_3::MIN_LEN - 1);
                }
            }
        }
        super::THRESHOLD_KARATSUBA_SQR_DEFAULT
    }
    #[inline]
    pub fn toom4() -> usize {
        #[cfg(feature = "tuning")]
        {
            if let Ok(s) = std::env::var("DASHU_THRESHOLD_TOOM4_SQR") {
                if let Ok(v) = s.parse::<usize>() {
                    return v.max(super::toom_4::MIN_LEN - 1);
                }
            }
        }
        super::THRESHOLD_TOOM4_SQR_DEFAULT
    }
}

/// Temporary scratch space required to square an operand of exactly `len`
/// words.
///
/// The budget is not monotone in `len` above the integer-FFT threshold: the
/// planner may switch to a transform length whose scratch is wider. An
/// allocation shared by operands of several lengths must be sized with
/// [`memory_requirement_up_to`] instead.
pub fn memory_requirement_exact(len: usize) -> Layout {
    memory_requirement_dispatch(len, true)
}

/// Temporary scratch space sufficient for squaring any operand of at most
/// `len` words: an allocation sized by it serves every shorter operand too.
pub fn memory_requirement_up_to(len: usize) -> Layout {
    #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
    {
        if len >= crate::mul::threshold::ss() {
            // every window past the FFT threshold, whatever its length; the
            // shorter ones stay on the ladder, whose budgets are monotone
            // already
            return ss::memory_requirement_up_to(len);
        }
    }
    #[cfg(any(force_bits = "16", target_pointer_width = "16"))]
    let _ = len;
    memory_requirement_dispatch(len, true)
}

/// Scratch for squaring when the dispatcher is barred from the integer-FFT
/// backend, as it is for the backend's own pointwise squares
/// ([`sqr_below_fft`]).
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
pub(crate) fn memory_requirement_exact_below_fft(len: usize) -> Layout {
    memory_requirement_dispatch(len, false)
}

fn memory_requirement_dispatch(len: usize, allow_fft: bool) -> Layout {
    if len <= threshold::simple() {
        memory::zero_layout()
    } else if len <= threshold::karatsuba() {
        karatsuba::memory_requirement_up_to(len)
    } else if len <= threshold::toom4() {
        toom_3::memory_requirement_up_to(len)
    } else if len <= crate::mul::threshold::ss() {
        toom_4::memory_requirement_up_to(len)
    } else {
        #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
        {
            // Above the SS threshold the square runs on the Schönhage–Strassen
            // FFT (one transform); barred from it, it decomposes through the
            // same-length product on the Toom-4 ladder.
            if allow_fft {
                return ss::memory_requirement(len);
            }
            toom_4::memory_requirement_up_to(len)
        }
        #[cfg(any(force_bits = "16", target_pointer_width = "16"))]
        {
            let _ = (len, allow_fft);
            unreachable!("the FFT backend is unavailable on 16-bit targets");
        }
    }
}

/// Scratch memory required to square an `n`-word operand and reduce the `2n`-word
/// product back to `n` words (i.e. square then divide, as the modular arithmetic does).
///
/// This is the squaring analogue of `mul::memory_requirement_exact(2n, n)` augmented
/// for the reduction step: it covers the `2n`-word product buffer and the larger of the
/// squaring scratch and the reduction scratch. Squaring needs more scratch than
/// multiplication in the Karatsuba band, so the modular code must use this rather than
/// the multiplication budget (otherwise the bump allocator is exhausted mid-recursion).
pub(crate) fn sqr_memory_requirement(n: usize) -> Layout {
    memory::add_layout(
        memory::array_layout::<Word>(2 * n),
        memory::max_layout(memory_requirement_exact(n), div::memory_requirement_exact(2 * n, n)),
    )
}

/// b = a * a. b must be filled with zeros. a.len() >= 2.
pub fn sqr(b: &mut [Word], a: &[Word], memory: &mut Memory) {
    square_dispatch(b, a, true, memory)
}

/// `sqr` without the integer-FFT backend, for the pointwise step of that
/// backend (see [`crate::mul::add_signed_mul_below_fft`]).
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
pub(crate) fn sqr_below_fft(b: &mut [Word], a: &[Word], memory: &mut Memory) {
    square_dispatch(b, a, false, memory)
}

fn square_dispatch(b: &mut [Word], a: &[Word], allow_fft: bool, memory: &mut Memory) {
    debug_assert!(a.len() >= 2, "use native multiplication when a is small");
    debug_assert!(b.len() == a.len() * 2);
    debug_assert!(b.iter().all(|&v| v == 0));

    if a.len() <= threshold::simple() {
        simple::square(b, a);
    } else if a.len() <= threshold::karatsuba() {
        karatsuba::square(b, a, memory);
    } else if a.len() <= threshold::toom4() {
        toom_3::square(b, a, memory);
    } else if a.len() <= crate::mul::threshold::ss() {
        toom_4::square(b, a, memory);
    } else {
        #[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
        {
            // Above the SS threshold: one forward transform, the pointwise
            // products square in place. Barred from the FFT, the square
            // decomposes through the same-length product on the Toom-4 ladder.
            if allow_fft {
                debug_assert_zero!(ss::add_signed_sqr_same_len(b, Sign::Positive, a, memory));
            } else {
                debug_assert_zero!(crate::mul::add_signed_mul_same_len_dispatch(
                    b,
                    Sign::Positive,
                    a,
                    a,
                    allow_fft,
                    memory
                ));
            }
        }
        #[cfg(any(force_bits = "16", target_pointer_width = "16"))]
        {
            let _ = (b, a, allow_fft, memory);
            unreachable!("the FFT backend is unavailable on 16-bit targets");
        }
    }
}

#[cfg(all(test, feature = "std"))]
mod threshold_tests {
    use super::*;
    use crate::arch::word::Word;
    #[cfg(all(
        feature = "std",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    use crate::Sign::Positive;

    /// Compare toom-3 vs toom-4 squaring to find [`THRESHOLD_TOOM4_SQR`].
    /// Run with:
    ///   DASHU_THRESHOLD_TOOM4_SQR=99999999 cargo test -p dashu-int --features tuning --release \
    ///     -- sqr::threshold_tests::crossover_toom4_sqr --ignored --nocapture
    #[test]
    #[ignore]
    fn crossover_toom4_sqr() {
        use std::time::Instant;

        let sizes: &[usize] = &[400, 640, 800, 1000, 1300, 1600, 2000, 2600, 3200, 4000];

        println!("{:>8} {:>14} {:>14} {:>10}", "words", "toom-3(µs)", "toom-4(µs)", "ratio");
        println!("{}", "-".repeat(50));

        for &n in sizes {
            let a: Vec<Word> = (0..n)
                .map(|i| (i as Word + 1).wrapping_mul(0x9E3779B97F4A7C15u64 as Word))
                .collect();
            let mut b3 = vec![0 as Word; 2 * n];
            let mut b4 = vec![0 as Word; 2 * n];
            let l3 = toom_3::memory_requirement_up_to(n);
            let l4 = toom_4::memory_requirement_up_to(n);
            let layout = if l3.size() > l4.size() { l3 } else { l4 };
            let warmup = 5;
            let iters = 20;

            let time = |f: &mut dyn FnMut(&mut Memory)| {
                let mut best = f64::MAX;
                for _ in 0..warmup {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    f(&mut mem);
                }
                for _ in 0..iters {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    let start = Instant::now();
                    f(&mut mem);
                    let elapsed = start.elapsed().as_secs_f64() * 1_000_000.0;
                    if elapsed < best {
                        best = elapsed;
                    }
                }
                best
            };

            let t3 = time(&mut |mem| {
                b3.fill(0);
                toom_3::square(&mut b3, &a, mem);
            });
            let t4 = time(&mut |mem| {
                b4.fill(0);
                toom_4::square(&mut b4, &a, mem);
            });

            assert_eq!(&b3[..], &b4[..], "mismatch at n={n}");
            println!("{:>8} {:>14.1} {:>14.1} {:>9.2}x", n, t3, t4, t4 / t3);
        }
    }

    /// Compare the Toom-4 ladder against the SS FFT at balanced word counts
    /// around the transform threshold, to tune the squaring side of the FFT
    /// threshold (it follows [`crate::mul::threshold::ss`]). Run with:
    /// ```sh
    /// cargo test -p dashu-int --release \
    ///   -- sqr::threshold_tests::crossover_ss_sqr --ignored --nocapture
    /// ```
    #[test]
    #[ignore]
    #[allow(clippy::let_underscore_must_use)]
    #[cfg(all(
        feature = "std",
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    ))]
    fn crossover_ss_sqr() {
        use std::time::Instant;

        let sizes: &[usize] = &[
            1_000, 1_500, 2_000, 2_500, 3_000, 4_000, 5_000, 6_000, 8_000, 12_000, 16_000, 24_000,
        ];

        println!(
            "{:>10} {:>4} {:>8} {:>14} {:>12} {:>10}",
            "words", "K", "s", "toom-4(µs)", "ss(µs)", "ratio"
        );
        println!("{}", "-".repeat(64));

        for &n in sizes {
            let a: Vec<Word> = (0..n)
                .map(|i| (i as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15))
                .collect();
            let mut c_toom = vec![0u64; 2 * n];
            let mut c_ss = vec![0u64; 2 * n];

            let layout_toom = toom_4::memory_requirement_up_to(n);
            let layout_ss = ss::memory_requirement(n);
            let layout = if layout_toom.size() > layout_ss.size() {
                layout_toom
            } else {
                layout_ss
            };
            let warmup = 2;
            let iters = 5;

            let time = |f: &mut dyn FnMut(&mut Memory)| {
                let mut best = f64::MAX;
                for _ in 0..warmup {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    f(&mut mem);
                }
                for _ in 0..iters {
                    let mut alloc = crate::memory::MemoryAllocation::new(layout);
                    let mut mem = alloc.memory();
                    let start = Instant::now();
                    f(&mut mem);
                    let elapsed = start.elapsed().as_secs_f64() * 1_000_000.0;
                    if elapsed < best {
                        best = elapsed;
                    }
                }
                best
            };

            let t_toom = time(&mut |mem| {
                c_toom.fill(0);
                toom_4::square(&mut c_toom, &a, mem);
            });
            let t_ss = time(&mut |mem| {
                c_ss.fill(0);
                let _ = ss::add_signed_sqr_same_len(&mut c_ss, Positive, &a, mem);
            });

            assert_eq!(&c_ss[..], &c_toom[..], "mismatch at n={n}");

            let (k, s) = crate::mul::ss::Params::selected_params(n, n);
            println!(
                "{:>10} {:>4} {:>8} {:>14.1} {:>12.1} {:>9.2}x",
                n,
                k,
                s,
                t_toom,
                t_ss,
                t_toom / t_ss
            );
        }
    }
}
