//! Fixed tests for complex addition and subtraction.

mod helpers;

#[test]
fn add_componentwise() {
    let z = cbig!(3, 4);
    let w = cbig!(1, 2);
    let r = &z + &w;
    assert_eq!(r.re().significand(), &4.into());
    assert_eq!(r.im().significand(), &6.into());
}

#[test]
fn add_all_ref_val_combinations() {
    let z = cbig!(1, 2);
    let w = cbig!(3, 4);
    // val + val, val + ref, ref + val, ref + ref
    assert_eq!((z.clone() + w.clone()).im().significand(), &6.into());
    assert_eq!((z.clone() + &w).im().significand(), &6.into());
    assert_eq!((&z + w.clone()).im().significand(), &6.into());
    assert_eq!((&z + &w).im().significand(), &6.into());
}

#[test]
fn add_assign_val_and_ref() {
    let z = cbig!(1, 2);
    let w = cbig!(3, 4);

    let mut acc = z.clone();
    acc += w.clone();
    assert_eq!(acc.re().significand(), &4.into());
    assert_eq!(acc.im().significand(), &6.into());

    let mut acc = z.clone();
    acc += &w;
    assert_eq!(acc.re().significand(), &4.into());
}

#[test]
fn sub_componentwise() {
    let z = cbig!(3, 4);
    let w = cbig!(1, 2);
    let r = &z - &w;
    assert_eq!(r.re().significand(), &2.into());
    assert_eq!(r.im().significand(), &2.into());
}

#[test]
fn sub_all_ref_val_combinations() {
    let z = cbig!(5, 6);
    let w = cbig!(2, 1);
    assert_eq!((z.clone() - w.clone()).re().significand(), &3.into());
    assert_eq!((z.clone() - &w).re().significand(), &3.into());
    assert_eq!((&z - w.clone()).re().significand(), &3.into());
    assert_eq!((&z - &w).re().significand(), &3.into());
}

#[test]
fn z_minus_z_is_zero() {
    let z = cbig!(7, 9);
    let r = &z - &z;
    assert!(r.is_zero());
}

#[test]
fn sub_assign_val_and_ref() {
    let z = cbig!(5, 6);
    let w = cbig!(2, 1);

    let mut acc = z.clone();
    acc -= w.clone();
    assert_eq!(acc.re().significand(), &3.into());
    assert_eq!(acc.im().significand(), &5.into());

    let mut acc = z.clone();
    acc -= &w;
    assert_eq!(acc.re().significand(), &3.into());
}
