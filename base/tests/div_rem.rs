// Tests for the division-and-remainder traits on primitive types.

use dashu_base::{DivRem, DivRemAssign, DivRemEuclid};

#[test]
fn test_simple() {
    assert_eq!(7u32.div_rem(4), (1, 3));
    assert_eq!(7u32.div_rem_euclid(4), (1, 3));
    assert_eq!(7i32.div_rem(-4), (-1, 3));
    assert_eq!(7i32.div_rem_euclid(-4), (-1, 3));
    assert_eq!((-7i32).div_rem(4), (-1, -3));
    assert_eq!((-7i32).div_rem_euclid(4), (-2, 1));
    assert_eq!((-7i32).div_rem(-4), (1, -3));
    assert_eq!((-7i32).div_rem_euclid(-4), (2, 1));

    let mut n = 7u32;
    let r = n.div_rem_assign(4);
    assert!(n == 1 && r == 3);
}
