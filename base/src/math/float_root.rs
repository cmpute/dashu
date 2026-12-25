//! Table-assisted fixed-width binary float helper for nth-root seeding.
//!
//! The tables index the high 8 fractional bits of a normalized 64-bit binary
//! significand (and the high 8 fractional bits of a base-2 logarithm); they do
//! not depend on the root order or on the integer width, so they cover every
//! order without growing.

/// Rounded `log2(1 + i / 256) * 256`, clamped to `u8`.
const LOG2_FRAC_TAB: [u8; 256] = [
    0, 1, 3, 4, 6, 7, 9, 10, 11, 13, 14, 16, 17, 18, 20, 21, 22, 24, 25, 26, 28, 29, 30, 32, 33,
    34, 36, 37, 38, 40, 41, 42, 44, 45, 46, 47, 49, 50, 51, 52, 54, 55, 56, 57, 59, 60, 61, 62, 63,
    65, 66, 67, 68, 69, 71, 72, 73, 74, 75, 77, 78, 79, 80, 81, 82, 84, 85, 86, 87, 88, 89, 90, 92,
    93, 94, 95, 96, 97, 98, 99, 100, 102, 103, 104, 105, 106, 107, 108, 109, 110, 111, 112, 113,
    114, 116, 117, 118, 119, 120, 121, 122, 123, 124, 125, 126, 127, 128, 129, 130, 131, 132, 133,
    134, 135, 136, 137, 138, 139, 140, 141, 142, 143, 144, 145, 146, 147, 148, 149, 150, 151, 152,
    153, 154, 155, 155, 156, 157, 158, 159, 160, 161, 162, 163, 164, 165, 166, 167, 168, 169, 169,
    170, 171, 172, 173, 174, 175, 176, 177, 178, 178, 179, 180, 181, 182, 183, 184, 185, 185, 186,
    187, 188, 189, 190, 191, 192, 192, 193, 194, 195, 196, 197, 198, 198, 199, 200, 201, 202, 203,
    203, 204, 205, 206, 207, 208, 208, 209, 210, 211, 212, 212, 213, 214, 215, 216, 216, 217, 218,
    219, 220, 220, 221, 222, 223, 224, 224, 225, 226, 227, 228, 228, 229, 230, 231, 231, 232, 233,
    234, 234, 235, 236, 237, 238, 238, 239, 240, 241, 241, 242, 243, 244, 244, 245, 246, 247, 247,
    248, 249, 249, 250, 251, 252, 252, 253, 254, 255, 255,
];

/// Rounded `(2^(i / 256) - 1) * 256`, clamped to `u8`.
const EXP2_FRAC_TAB: [u8; 256] = [
    0, 1, 1, 2, 3, 3, 4, 5, 6, 6, 7, 8, 8, 9, 10, 11, 11, 12, 13, 14, 14, 15, 16, 16, 17, 18, 19,
    19, 20, 21, 22, 22, 23, 24, 25, 25, 26, 27, 28, 29, 29, 30, 31, 32, 32, 33, 34, 35, 36, 36, 37,
    38, 39, 40, 40, 41, 42, 43, 44, 44, 45, 46, 47, 48, 48, 49, 50, 51, 52, 53, 53, 54, 55, 56, 57,
    58, 58, 59, 60, 61, 62, 63, 64, 65, 65, 66, 67, 68, 69, 70, 71, 72, 72, 73, 74, 75, 76, 77, 78,
    79, 80, 81, 81, 82, 83, 84, 85, 86, 87, 88, 89, 90, 91, 92, 93, 94, 94, 95, 96, 97, 98, 99,
    100, 101, 102, 103, 104, 105, 106, 107, 108, 109, 110, 111, 112, 113, 114, 115, 116, 117, 118,
    119, 120, 121, 122, 123, 124, 125, 126, 127, 128, 129, 130, 131, 132, 133, 135, 136, 137, 138,
    139, 140, 141, 142, 143, 144, 145, 146, 147, 149, 150, 151, 152, 153, 154, 155, 156, 157, 159,
    160, 161, 162, 163, 164, 165, 166, 168, 169, 170, 171, 172, 173, 175, 176, 177, 178, 179, 180,
    182, 183, 184, 185, 186, 188, 189, 190, 191, 192, 194, 195, 196, 197, 198, 200, 201, 202, 203,
    205, 206, 207, 208, 210, 211, 212, 214, 215, 216, 217, 219, 220, 221, 222, 224, 225, 226, 228,
    229, 230, 232, 233, 234, 236, 237, 238, 240, 241, 242, 244, 245, 246, 248, 249, 250, 252, 253,
    255,
];

/// Estimate `(mantissa * 2^exponent)^(1 / n)` for a normalized binary float.
///
/// `mantissa` must lie in `[2^63, 2^64)`, so the value is `mantissa * 2^exponent`.
/// The returned `(root_mantissa, root_exponent)` follows the same convention:
/// `root_mantissa` is normalized in `[2^63, 2^64)` and the result approximates
/// `(mantissa * 2^exponent)^(1 / n)` with about 8 bits of relative accuracy.
///
/// The computation uses two 256-byte tables and integer arithmetic only; it is
/// `no_std` compatible and independent of `n` (any positive order is accepted).
/// The tables are sampled at the lower endpoint of each interval, so exact
/// powers of two (mantissa `2^63` and an integral root exponent) are reproduced
/// exactly.
///
/// # Panics
///
/// Debug builds panic if `mantissa` is not normalized (`mantissa < 2^63`) or if
/// `n == 0`.
///
/// # Examples
///
/// ```
/// use dashu_base::nth_root_approx;
///
/// // 4 = (1 << 63) * 2^(-61); its square root is 2.
/// let (mantissa, exponent) = nth_root_approx(1 << 63, -61, 2);
/// assert_eq!(mantissa, 1 << 63);
/// assert_eq!(exponent, -62); // 2^63 * 2^-62 = 2
/// ```
#[inline]
pub fn nth_root_approx(mantissa: u64, exponent: i128, n: usize) -> (u64, i128) {
    debug_assert!(mantissa >= 1 << 63, "mantissa must be normalized");
    debug_assert!(n > 0, "root order must be nonzero");

    let idx = ((mantissa >> 55) & 0xff) as usize;
    // Q8 fixed point of log2(mantissa / 2^63) in [0, 1).
    let log2_q8 = LOG2_FRAC_TAB[idx] as i128;
    // Q8 fixed point of log2(value) = (exponent + 63) + log2(mantissa / 2^63).
    let total_q8 = exponent
        .saturating_add(63)
        .saturating_mul(256)
        .saturating_add(log2_q8);
    let l_q8 = total_q8.div_euclid(n as i128);
    let q = l_q8.div_euclid(256);
    let frac_idx = l_q8.rem_euclid(256) as usize;

    let root_mantissa = (1u64 << 63) | ((EXP2_FRAC_TAB[frac_idx] as u64) << 55);
    // root ≈ (root_mantissa / 2^63) * 2^q = root_mantissa * 2^(q - 63).
    (root_mantissa, q.saturating_sub(63))
}
