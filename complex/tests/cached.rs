//! Fixed tests for `CachedCBig`: constructors, accessors, formatting, parsing,
//! conversions, ordering, arithmetic, transcendentals and cache sharing/clearing.

mod helpers;
use core::str::FromStr;
use dashu_base::{AbsOrd, Inverse};
use dashu_cmplx::{CBig, CachedCBig, ConstCache, FBig};
use dashu_float::round::mode;
use dashu_int::{IBig, UBig};
use helpers::c;
use std::cell::RefCell;
use std::rc::Rc;

type F = FBig<mode::HalfAway, 10>;
type C = CBig<mode::HalfAway, 10>;
type CC = CachedCBig<mode::HalfAway, 10>;

fn handle() -> Rc<RefCell<ConstCache>> {
    Rc::new(RefCell::new(ConstCache::new()))
}

/// A cached `re+im·i` at precision 53 sharing `h`.
fn cached(re: i32, im: i32, h: &Rc<RefCell<ConstCache>>) -> CC {
    let mk = |v: i32| -> F { F::from(v).with_precision(53).value() };
    CachedCBig::new(CBig::from_parts(mk(re), mk(im)), h.clone())
}

fn cc(re: i32, im: i32) -> CC {
    CachedCBig::from(c(re, im))
}

/// Assert a CachedCBig equals the matching CBig by value.
fn eq(ccval: CC, expected: &C) {
    assert_eq!(ccval.as_cbig(), expected);
}

// --- constructors / accessors / conversions ---

#[test]
fn constructors_and_accessors() {
    let h = handle();
    let z = cached(3, 4, &h);
    assert_eq!(z.as_cbig().re().significand(), &3.into());
    assert_eq!(z.as_cbig().im().significand(), &4.into());
    assert_eq!(z.precision(), 53);
    assert_eq!(z.context().precision(), 53);
    assert!(!z.is_zero());
    assert!(!z.is_infinite());
    assert!(z.is_finite());

    // Default = 0+0i; From<CBig> / into_cbig round-trip; from_parts attaches a fresh cache.
    assert!(CC::default().is_zero());
    let plain = cbig!(3, 4);
    assert_eq!(CC::from(plain.clone()).into_cbig(), plain);
    let fp = CC::from(cbig!(3, 4));
    assert_eq!(fp.as_cbig().re().significand(), &3.into());
    let (re, im) = cbig!(3, 4).into_parts();
    let fp_parts = CC::from_parts(re, im);
    assert_eq!(fp_parts.as_cbig().re().significand(), &3.into());
    assert_eq!(fp_parts.as_cbig().im().significand(), &4.into());
}

#[test]
fn fmt_matches_cbig() {
    for &(re, im) in &[
        (0, 0),
        (5, 0),
        (0, 1),
        (0, -1),
        (1, 2),
        (-3, -4),
        (1, 1),
        (2, -1),
    ] {
        let cval = c(re, im);
        let ccval = cached(re, im, &handle());
        assert_eq!(format!("{}", ccval), format!("{}", cval), "Display {re}+{im}i");
        assert_eq!(format!("{:?}", ccval), format!("{:?}", cval), "Debug {re}+{im}i");
    }
}

#[test]
fn fromstr_matches_cbig() {
    for s in &["0", "1", "i", "-i", "3+4i", "-3-4i", "1+i", "2-i"] {
        assert_eq!(CC::from_str(s).unwrap().as_cbig(), &C::from_str(s).unwrap());
    }
}

#[test]
fn ordering_matches_cbig() {
    let (a, b) = (cbig!(1, 9), cbig!(2, 0));
    let (ca, cb) = (cached(1, 9, &handle()), cached(2, 0, &handle()));
    assert_eq!(ca.cmp(&cb), a.cmp(&b));
    assert_eq!(ca.partial_cmp(&cb), a.partial_cmp(&b));
    assert_eq!(AbsOrd::abs_cmp(&ca, &cb), AbsOrd::abs_cmp(&a, &b));
    // PartialEq / Eq
    assert!(cached(3, 4, &handle()) == cached(3, 4, &handle()));
    assert!(cached(3, 4, &handle()) != cached(3, 5, &handle()));
}

#[test]
fn conversions_match_cbig() {
    // From<FBig> / From<UBig> / From<IBig> / From<primitive>
    assert_eq!(CC::from(F::from(7)).as_cbig(), &C::from(F::from(7)));
    assert_eq!(CC::from(UBig::from(123u32)).as_cbig(), &C::from(UBig::from(123u32)));
    assert_eq!(CC::from(IBig::from(-456)).as_cbig(), &C::from(IBig::from(-456)));
    assert_eq!(CC::from(7u8).as_cbig(), &C::from(7u8));
    assert_eq!(CC::from(-9i32).as_cbig(), &C::from(-9i32));

    // TryFrom<CachedCBig> for ints / FBig delegates to the inner CBig.
    let ccval = cached(9, 0, &handle());
    let cval = cbig!(9, 0);
    assert_eq!(IBig::try_from(ccval.clone()).ok(), IBig::try_from(cval.clone()).ok());
    assert_eq!(i32::try_from(ccval.clone()).ok(), i32::try_from(cval.clone()).ok());
    assert_eq!(F::try_from(ccval).ok(), F::try_from(cval).ok());
    // nonzero imaginary → LossOfPrecision on both.
    assert_eq!(F::try_from(cached(9, 1, &handle())).err(), F::try_from(cbig!(9, 1)).err());
}

#[test]
fn float_conversions_match_cbig() {
    // TryFrom<f64> / TryFrom<CachedCBig<R,2>> for f64 (base 2 only).
    type C2 = CBig<mode::HalfAway, 2>;
    type CC2 = CachedCBig<mode::HalfAway, 2>;
    let cv = C2::try_from(2.5f64).unwrap();
    let ccv = CC2::try_from(2.5f64).unwrap();
    assert_eq!(ccv.as_cbig(), &cv);
    assert_eq!(f64::try_from(ccv).unwrap(), 2.5f64);
    assert!(CC2::try_from(f32::NAN).is_err());
}

#[test]
fn into_parts_shares_cache() {
    let h = handle();
    let z = cached(2, 3, &h);
    // populate the cache, then decompose — both parts must carry the shared handle
    let _ = z.clone().ln();
    let (re, im) = z.into_parts();
    assert!(re.cache().total_terms() > 0);
    assert!(im.cache().total_terms() > 0);
    // and the parts' values match CBig::into_parts
    let (cre, cim) = cbig!(2, 3).into_parts();
    assert_eq!(re.as_fbig(), &cre);
    assert_eq!(im.as_fbig(), &cim);
}

#[test]
fn cache_clear_zeros_and_recomputes() {
    let h = handle();
    // 23 (not 2): a unit-binade input needs no cached constant at all (the reduction onto
    // [1, 2) is exact and the reconstruction scale is zero), while a larger integer part
    // reconstructs through the cached ln(2)/ln(10).
    let z = cached(23, 0, &h);
    let before = z.ln().into_cbig();
    assert!(z.cache().total_terms() > 0);

    z.clear_cache();
    assert_eq!(z.cache().total_terms(), 0);
    assert_eq!(z.cache().total_words(), 0);

    // After clearing, recomputation still produces the same result.
    assert_eq!(z.ln().into_cbig(), before);
}

// --- operators / transcendentals ---

#[test]
fn arithmetic_matches_cbig() {
    let (a, b) = (cbig!(2, 1), cbig!(3, 4));
    let (ca, cb) = (cc(2, 1), cc(3, 4));
    eq(ca.clone() + cb.clone(), &(&a + &b));
    eq(ca.clone() - cb.clone(), &(&a - &b));
    eq(ca.clone() * cb.clone(), &(&a * &b));
    eq(ca.clone() / cb.clone(), &(&a / &b));

    // Cross-type with CBig (both directions): ca == a by value, so ca + a == a + a.
    eq(ca.clone() + a.clone(), &(&a + &a));
    eq(a.clone() + ca.clone(), &(&a + &a));

    // Scalar Mul/Div with FBig.
    let s = F::from(2);
    eq(ca.clone() * s.clone(), &(&a * &s));
    eq(s.clone() * ca.clone(), &(&s * &a));
    eq(ca.clone() / s.clone(), &(&a / &s));
}

#[test]
fn neg_inverse_matches_cbig() {
    let (a, ca) = (cbig!(2, 1), cc(2, 1));
    eq(-ca.clone(), &(-&a));
    eq(Inverse::inv(ca.clone()), &Inverse::inv(&a));
}

#[test]
fn sum_product_matches_cbig() {
    let vals = [(1, 2), (3, 4), (-1, 1)];
    let cvals: Vec<C> = vals.iter().map(|&(r, i)| c(r, i)).collect();
    let ccvals: Vec<CC> = vals.iter().map(|&(r, i)| cc(r, i)).collect();

    eq(ccvals.iter().sum::<CC>(), &cvals.iter().sum::<C>());
    eq(ccvals.clone().into_iter().sum::<CC>(), &cvals.clone().into_iter().sum::<C>());
    eq(ccvals.iter().product::<CC>(), &cvals.iter().product::<C>());
    eq(
        ccvals.clone().into_iter().product::<CC>(),
        &cvals.clone().into_iter().product::<C>(),
    );
    // Empty iterator → Default (0+0i).
    eq(core::iter::empty::<CC>().sum::<CC>(), &C::default());
}

#[test]
fn transcendentals_match_cbig() {
    let (a, ca) = (cbig!(2, 1), cc(2, 1));
    // cache-threading transcendentals
    eq(ca.clone().ln(), &a.clone().ln());
    eq(ca.clone().exp(), &a.clone().exp());
    eq(ca.clone().sin(), &a.clone().sin());
    eq(ca.clone().cos(), &a.clone().cos());
    eq(ca.clone().tan(), &a.clone().tan());
    eq(ca.clone().asin(), &a.clone().asin());
    eq(ca.clone().acos(), &a.clone().acos());
    eq(ca.clone().atan(), &a.clone().atan());
    eq(ca.clone().sinh(), &a.clone().sinh());
    eq(ca.clone().cosh(), &a.clone().cosh());
    eq(ca.clone().tanh(), &a.clone().tanh());
    eq(ca.clone().asinh(), &a.clone().asinh());
    eq(ca.clone().acosh(), &a.clone().acosh());
    eq(ca.clone().atanh(), &a.clone().atanh());
    eq(ca.clone().powf(&ca.clone()), &a.clone().powf(&a));

    let (s_c, c_c) = ca.clone().sin_cos();
    let (s, c) = a.clone().sin_cos();
    eq(s_c, &s);
    eq(c_c, &c);

    let (s_c, c_c) = ca.clone().sinh_cosh();
    let (s, c) = a.clone().sinh_cosh();
    eq(s_c, &s);
    eq(c_c, &c);

    // non-cache delegations
    eq(ca.clone().sqr(), &a.clone().sqr());
    eq(ca.clone().sqrt(), &a.clone().sqrt());
    eq(ca.clone().conj(), &a.clone().conj());
    eq(ca.clone().proj(), &a.clone().proj());
    eq(ca.clone().powi(3.into()), &a.clone().powi(3.into()));

    // real-valued decompositions (return FBig, match CBig exactly)
    assert_eq!(ca.norm(), a.norm());
    assert_eq!(ca.abs(), a.abs());
    assert_eq!(ca.arg(), a.arg());
}

#[test]
fn cache_populated_and_survives_arithmetic() {
    // Transcendentals populate the shared cache (the whole point of the wrapper).
    let z = cc(2, 1);
    assert_eq!(z.cache().total_terms(), 0);
    let _ = z.clone().ln();
    assert!(z.cache().total_terms() > 0);
    assert!(z.cache().total_words() > 0);

    // a and b share one handle; the sum keeps it so the subsequent ln() reuses it,
    // and the value still matches the CBig computation.
    let mk = |v: i32| -> F { F::from(v).with_precision(53).value() };
    let h = Rc::new(RefCell::new(ConstCache::new()));
    let a = CC::new(C::from_parts(mk(2), mk(0)), h.clone());
    let b = CC::new(C::from_parts(mk(3), mk(0)), h.clone());
    let sum_ln = (a.clone() + b.clone()).ln().into_cbig();
    let expected = (C::from_parts(mk(2), F::ZERO) + C::from_parts(mk(3), F::ZERO)).ln();
    assert_eq!(sum_ln, expected);
    assert!(h.borrow().total_terms() > 0);
}
