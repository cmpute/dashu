//! Conversions between [`CBig`] and `num-complex`'s `Complex<f32>`/`Complex<f64>` (behind the
//! `num-complex` feature).
//!
//! Mirroring `dashu-float`'s primitive-float conversions, both directions are restricted to base 2
//! and compose through [`FBig`]: a `Complex<f64>` splits into two `f64`s, each lifted to an exact
//! base-2 [`FBig`] (NaN → [`ConversionError::OutOfBounds`]; infinities and signed zeros preserved);
//! a base-2 [`CBig`] rounds each part back to `f32`/`f64`, erroring on overflow or inexactness. The
//! pair is therefore the exact-into / rounding-out-of split that [`FBig`] uses for `f64`.

use crate::cbig::CBig;
use dashu_base::ConversionError;
use dashu_float::round::Round;
use dashu_float::FBig;
use num_complex_v04::{Complex32, Complex64};

macro_rules! impl_complex_conversions {
    ($cx:ty, $f:ty) => {
        impl<R: Round> TryFrom<$cx> for CBig<R, 2> {
            type Error = ConversionError;

            /// Lift a primitive-float `Complex` to an exact base-2 [`CBig`]. A `NaN` part is
            /// unmappable (`CBig` has no NaN) and yields [`ConversionError::OutOfBounds`];
            /// infinities and signed zeros are preserved, exactly as for `FBig: TryFrom<f64>`.
            #[inline]
            fn try_from(c: $cx) -> Result<Self, Self::Error> {
                let re = FBig::try_from(c.re)?;
                let im = FBig::try_from(c.im)?;
                Ok(CBig::from_parts(re, im))
            }
        }

        impl<R: Round> TryFrom<CBig<R, 2>> for $cx {
            type Error = ConversionError;

            /// Round a base-2 [`CBig`] back to a primitive-float `Complex`, composing
            /// [`CBig`] → [`FBig`] → `f32`/`f64` per part. Errors on overflow or inexactness, and
            /// also when a part is already infinite — mirroring `FBig: TryFrom<FBig> for f64`.
            #[inline]
            fn try_from(z: CBig<R, 2>) -> Result<Self, Self::Error> {
                let fctx = z.context.float();
                let re = <$f>::try_from(FBig::from_repr(z.re, fctx))?;
                let im = <$f>::try_from(FBig::from_repr(z.im, fctx))?;
                Ok(<$cx>::new(re, im))
            }
        }
    };
}

impl_complex_conversions!(Complex32, f32);
impl_complex_conversions!(Complex64, f64);
