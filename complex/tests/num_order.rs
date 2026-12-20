//! Fixed tests for `NumOrd` / `NumHash` on `CBig` (behind the `num-order` feature).

mod helpers;
use dashu_cmplx::{CBig, Context, Repr};
use dashu_float::round::mode;
use num_order::{NumHash, NumOrd};

type C = CBig<mode::HalfAway, 10>;

#[test]
fn num_ord_agrees_with_ord() {
    let a = C::from_parts(1.into(), 9.into());
    let b = C::from_parts(2.into(), 0.into());
    assert_eq!(a.num_cmp(&b), a.cmp(&b));
    assert!(a.num_lt(&b));

    let neg_inf = C::new(Repr::neg_infinity(), Repr::zero(), Context::new(0));
    let inf = C::new(Repr::infinity(), Repr::zero(), Context::new(0));
    for (x, y) in [(&neg_inf, &a), (&a, &inf), (&neg_inf, &inf)] {
        assert_eq!(x.num_cmp(y), x.cmp(y));
        assert_eq!(x.num_partial_cmp(y), Some(x.cmp(y)));
    }
}

#[test]
fn num_hash_consistent_with_eq() {
    fn hash_of<T: NumHash>(v: &T) -> u64 {
        use std::hash::DefaultHasher;
        let mut h = DefaultHasher::new();
        v.num_hash(&mut h);
        std::hash::Hasher::finish(&h)
    }
    let a = C::from_parts(3.into(), 4.into());
    let b = C::from_parts(3.into(), 4.into());
    assert_eq!(hash_of(&a), hash_of(&b));

    // +0 and -0 compare equal, so they must hash equal as well
    let pos = C::new(Repr::zero(), Repr::zero(), Context::new(0));
    let neg = C::new(Repr::neg_zero(), Repr::neg_zero(), Context::new(0));
    assert_eq!(hash_of(&pos), hash_of(&neg));
}

/// i128 residue a `NumHash` impl writes (captured via `Hasher::write_i128`).
fn residue<T: NumHash>(v: &T) -> i128 {
    struct Collector(i128);
    impl core::hash::Hasher for Collector {
        fn write_i128(&mut self, v: i128) {
            self.0 = v;
        }
        fn write(&mut self, _: &[u8]) {}
        fn finish(&self) -> u64 {
            0
        }
    }
    let mut c = Collector(0);
    v.num_hash(&mut c);
    c.0
}

#[test]
fn cbig_num_hash_matches_num_complex() {
    // The base-2 CBig residue must equal num-order's `Complex<f64>` hash. Uses
    // `num_complex::Complex64` as the live reference — it delegates to num-order's actual
    // `NumHash` implementation (not a manually-transcribed formula), so if num-order ever
    // changes the hash algorithm the test automatically tracks it.
    // Relies on dashu-float's Repr residue equalling f64's `fhash` — see float's
    // `test_fbig_num_hash_matches_f64`.
    use dashu_float::FBig;
    use num_complex_v04::Complex64;
    type CF = CBig<mode::Zero, 2>;

    for (re, im) in [
        (3.0_f64, 4.0),
        (1.0, 0.0),
        (0.0, 1.0),
        (-2.0, 0.5),
        (0.0, 0.0),
        (1.5, -2.25),
        (100.0, -0.0625),
    ] {
        let z = CF::from_parts(FBig::try_from(re).unwrap(), FBig::try_from(im).unwrap());
        let expected = residue(&Complex64::new(re, im));
        assert_eq!(
            residue(&z),
            expected,
            "CBig num_hash disagrees with num-complex hash for {re}+{im}i"
        );
    }
}
