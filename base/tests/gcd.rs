// Tests for the greatest-common-divisor traits on primitive types.

use dashu_base::{ExtendedGcd, Gcd};

#[test]
fn test_simple() {
    assert_eq!(12u8.gcd(18), 6);
    assert_eq!(16u16.gcd(2032), 16);
    assert_eq!(0x40000000u32.gcd(0xcfd41b91), 1);
    assert_eq!(
        0x80000000000000000000000000000000u128.gcd(0x6f32f1ef8b18a2bc3cea59789c79d441),
        1
    );
    assert_eq!(
        79901280795560547607793891992771245827u128.gcd(27442821378946980402542540754159585749),
        1
    );

    let result = 12u8.gcd_ext(18);
    assert_eq!(result, (6, -1, 1));
    let result = 16u16.gcd_ext(2032);
    assert_eq!(result, (16, 1, 0));
    let result = 0x40000000u32.gcd_ext(0xcfd41b91);
    assert_eq!(result, (1, -569926925, 175506801));
    let result = 0x80000000000000000000000000000000u128.gcd_ext(0x6f32f1ef8b18a2bc3cea59789c79d441);
    assert_eq!(
        result,
        (
            1,
            59127885930508821681098646892310825630,
            -68061485417298041807799738471800882239
        )
    );
}
