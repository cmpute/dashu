pub(crate) mod add;

#[path = "../generic/digits.rs"]
pub(crate) mod digits;
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
#[path = "../generic/shift_add.rs"]
pub(crate) mod shift_add;

#[path = "../generic_64_bit/ntt.rs"]
pub(crate) mod ntt;

#[path = "../generic_64_bit/word.rs"]
pub(crate) mod word;
