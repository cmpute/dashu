#![cfg(any(feature = "rkyv_v07", feature = "rkyv_v08"))]

mod helpers;

#[cfg(feature = "rkyv_v07")]
mod v07 {
    use crate::cbig;
    use dashu_cmplx::CBig;
    use dashu_float::round::mode::HalfAway;
    use rkyv_v07::{from_bytes_unchecked, to_bytes};

    type C = CBig<HalfAway, 10>;

    #[test]
    fn cbig_rkyv_roundtrip() {
        let values = [
            cbig!(0, 0),
            cbig!(1.5, -2.25),
            cbig!(3.14159, -2.5e100),
            cbig!(123, -7),
        ];
        for z in &values {
            let bytes = to_bytes::<_, 1024>(z).unwrap();
            // SAFETY: `bytes` came from `rkyv::to_bytes` on the same value, so it is a valid
            // archived object with the root at the end.
            let z2 = unsafe { from_bytes_unchecked::<C>(&bytes) }.unwrap();
            assert_eq!(z2, *z, "CBig round-trip failed for {z}");
            assert_eq!(z2.precision(), z.precision(), "CBig precision round-trip failed");
        }
    }
}

// The derives are gated on `all(rkyv_v08, not(rkyv_v07))` so that 0.7 wins
// when both features are on.
#[cfg(all(feature = "rkyv_v08", not(feature = "rkyv_v07")))]
mod v08 {
    use crate::cbig;
    use dashu_cmplx::CBig;
    use dashu_float::round::mode::HalfAway;
    use rkyv_v08::{from_bytes_unchecked, to_bytes};

    type C = CBig<HalfAway, 10>;

    #[test]
    fn cbig_roundtrip() {
        let values = [
            cbig!(0, 0),
            cbig!(1.5, -2.25),
            cbig!(3.14159, -2.5e100),
            cbig!(123, -7),
        ];
        for z in &values {
            let bytes = to_bytes::<rkyv_v08::rancor::Error>(z).unwrap();
            // SAFETY: `bytes` came from `rkyv::to_bytes` on the same value, so it is a valid
            // archived object with the root at the end.
            let z2 = unsafe { from_bytes_unchecked::<C, rkyv_v08::rancor::Error>(&bytes) }.unwrap();
            assert_eq!(z2, *z, "CBig round-trip failed for {z}");
            assert_eq!(z2.precision(), z.precision());
        }
    }
}
