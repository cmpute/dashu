pub(crate) mod add;

#[path = "../generic/digits.rs"]
pub(crate) mod digits;
#[path = "../generic/shift_add.rs"]
#[cfg(all(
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
))]
pub(crate) mod shift_add;

#[path = "../generic_32_bit/word.rs"]
pub(crate) mod word;
