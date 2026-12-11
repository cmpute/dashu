#[path = "../generic/add.rs"]
pub(crate) mod add;

#[path = "../generic/digits.rs"]
pub(crate) mod digits;
#[cfg(not(any(force_bits = "16", target_pointer_width = "16")))]
#[path = "../generic/shift_add.rs"]
pub(crate) mod shift_add;

pub(crate) mod ntt;
pub(crate) mod word;
