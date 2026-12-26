//! Architecture dependent functionality.

use cfg_if::cfg_if;

pub(crate) use arch_impl::add;
pub(crate) use arch_impl::digits;
pub(crate) use arch_impl::word;

/// Portable kernels shared by every target.
pub(crate) mod generic;

/// x86-64 runtime CPU feature detection, shared by the BMI2 fallback and the ADX
/// assembly kernels. Mounted here rather than under the `arch_impl` word-type
/// selection so `force_bits = "64"` (which selects `generic_64_bit`) keeps it
/// available; the probes themselves are independent of the word width.
#[cfg(all(
    target_arch = "x86_64",
    any(
        feature = "std",
        all(
            target_pointer_width = "64",
            not(any(force_bits = "16", force_bits = "32"))
        )
    )
))]
#[path = "x86_64/features.rs"]
pub(crate) mod features;

/// x86-64 BMI2/ADX assembly kernels. Mounted here rather than under the
/// `arch_impl` word-type selection so `force_bits = "64"` (which selects
/// `generic_64_bit`) still compiles them; the module itself asserts 64-bit
/// words and pointers (the x32 ABI stays on the portable kernels).
#[cfg(all(
    target_arch = "x86_64",
    target_pointer_width = "64",
    not(any(force_bits = "16", force_bits = "32"))
))]
#[path = "x86_64/adx/mod.rs"]
pub(crate) mod adx;

// Only the FMA-NTT uses the bit-offset helpers. The architecture layer
// also builds them on 32-bit words and on targets without fused operations.
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
#[cfg_attr(
    not(all(
        feature = "fma-ntt",
        any(
            target_feature = "fma",
            all(target_arch = "aarch64", target_feature = "neon")
        ),
        not(any(
            force_bits = "16",
            force_bits = "32",
            target_pointer_width = "16",
            target_pointer_width = "32"
        ))
    )),
    allow(unused_imports)
)]
pub(crate) use arch_impl::shift_add;

#[cfg(test)]
mod tests;

// Architecture choice. The logic works like this:
// 1. If the configuration option force_bits is set to 16, 32 or 64, use generic_<n>_bit.
// 2. Otherwise if target_arch is known, select that architecture.
// 3. Otherwise target_pointer_width is 16 or 32, use generic_<n>_bit.
// 4. Otherwise, use generic_64_bit.
cfg_if! {
    // Step 1. Check force_bits.
    if #[cfg(force_bits = "16")] {
        #[path = "generic_16_bit/mod.rs"]
        mod arch_impl;
    }
    else if #[cfg(force_bits = "32")] {
        #[path = "generic_32_bit/mod.rs"]
        mod arch_impl;
    }
    else if #[cfg(force_bits = "64")] {
        #[path = "generic_64_bit/mod.rs"]
        mod arch_impl;
    }
    // Step 2. Specific architectures.
    else if #[cfg(target_arch = "x86")] {
        #[path = "x86/mod.rs"]
        mod arch_impl;
    }
    else if #[cfg(target_arch = "x86_64")] {
        #[path = "x86_64/mod.rs"]
        mod arch_impl;
    }
    else if #[cfg(any(
            target_arch = "arm",
            target_arch = "mips",
            target_arch = "powerpc",
            target_arch = "sparc",
            target_arch = "wasm32"))] {
        #[path = "generic_32_bit/mod.rs"]
        mod arch_impl;
    }
    else if #[cfg(any(
            target_arch = "aarch64",
            target_arch = "mips64",
            target_arch = "powerpc64"))] {
        #[path = "generic_64_bit/mod.rs"]
        mod arch_impl;
    }
    // Step 3. target_pointer_width 16 or 32.
    else if #[cfg(target_pointer_width = "16")] {
        #[path = "generic_16_bit/mod.rs"]
        mod arch_impl;
    }
    else if #[cfg(target_pointer_width = "32")] {
        #[path = "generic_32_bit/mod.rs"]
        mod arch_impl;
    }
    // Step 4. Fall back on generic_64_bit.
    else {
        #[path = "generic_64_bit/mod.rs"]
        mod arch_impl;
    }
}
