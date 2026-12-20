// Tests for the `Approximation` enum.

use dashu_base::Approximation;

#[test]
fn value_with_exact() {
    assert_eq!(Approximation::<i32, ()>::Exact(3).value_with_exact(), (3, true));
    assert_eq!(Approximation::<i32, ()>::Inexact(3, ()).value_with_exact(), (3, false));
    // `value()` and `error()` are consistent with the split
    let (v, is_exact) = Approximation::<i32, &str>::Inexact(7, "err").value_with_exact();
    assert_eq!(v, 7);
    assert!(!is_exact);
}
