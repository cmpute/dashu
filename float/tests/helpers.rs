//! Helpers shared by the integration-test files.
//!
//! Each integration-test target includes this file with `mod helpers;` and
//! uses only part of it, so unused items are expected in every target.
#![allow(dead_code)]
use dashu_base::{
    Approximation::{Exact, Inexact},
    DivRem, EstimatedLog2, UnsignedAbs,
};
use dashu_float::{
    round::{Round, Rounded},
    Context, DBig, FBig, Repr, Word,
};
use dashu_int::{IBig, UBig};
use proptest::prelude::*;

pub fn significand(words: &[Word]) -> IBig {
    IBig::from(UBig::from_words(words))
}

/// Scale the exact rational to p significant digits, then classify its exact
/// remainder. No floating-point division or high-precision self-oracle is used.
pub fn quotient_oracle<R: Round, const B: Word>(
    p: usize,
    a: &Repr<B>,
    b: &Repr<B>,
) -> Rounded<Repr<B>> {
    let sign = a.significand().sign() * b.significand().sign();
    let mut numer = a.significand().unsigned_abs();
    let mut denom = b.significand().unsigned_abs();
    assert!(!numer.is_zero() && !denom.is_zero());
    let base = UBig::from(B);
    let mut order = numer.ilog(&base) as isize - denom.ilog(&base) as isize;
    let below = if order >= 0 {
        numer < &denom * base.pow(order as usize)
    } else {
        &numer * base.pow((-order) as usize) < denom
    };
    if below {
        order -= 1;
    }
    let scale = p as isize - 1 - order;
    if scale >= 0 {
        numer *= base.pow(scale as usize);
    } else {
        denom *= base.pow((-scale) as usize);
    }
    let (q, rem) = numer.div_rem(&denom);
    let q = sign * IBig::from(q);
    let exp = a.exponent() - b.exponent() - scale;
    if rem.is_zero() {
        return Exact(Repr::new(q, exp));
    }
    let adjust = R::round_low_part(&q, sign, || (&rem << 1).cmp(&denom));
    Inexact(Repr::new(q + adjust, exp), adjust)
}

/// Words a p-digit significand occupies in base B (one spare word for the
/// guard digit a previous rounding may have left).
pub fn words_for_precision(p: usize, base: Word) -> usize {
    let (_, lb) = base.log2_bounds();
    let bits = p as f32 * lb + Word::BITS as f32;
    (bits as usize) / (Word::BITS as usize) + 2
}

/// Scale a word count tuned for 64-bit words to preserve the operand's bit
/// length on every target.
pub fn scale(n: usize) -> usize {
    n * (64 / Word::BITS as usize).max(1)
}

pub fn check_mul<R: Round, const B: Word>(p: usize, a: &Repr<B>, b: &Repr<B>) {
    let expected = Context::<R>::new(0)
        .mul(a, b)
        .unwrap()
        .value()
        .with_precision(p);
    assert_eq!(
        Context::<R>::new(p).mul(a, b).unwrap().map(FBig::into_repr),
        expected.map(FBig::into_repr)
    );
}

pub fn check_sqr<R: Round, const B: Word>(p: usize, a: &Repr<B>) {
    let expected = Context::<R>::new(0)
        .sqr(a)
        .unwrap()
        .value()
        .with_precision(p);
    assert_eq!(
        Context::<R>::new(p).sqr(a).unwrap().map(FBig::into_repr),
        expected.map(FBig::into_repr)
    );
}

pub fn check_cubic<R: Round, const B: Word>(p: usize, a: &Repr<B>) {
    let expected = Context::<R>::new(0)
        .cubic(a)
        .unwrap()
        .value()
        .with_precision(p);
    assert_eq!(
        Context::<R>::new(p).cubic(a).unwrap().map(FBig::into_repr),
        expected.map(FBig::into_repr)
    );
}

pub fn check_products<R: Round, const B: Word>(p: usize, a: &Repr<B>, b: &Repr<B>, f: &Repr<B>) {
    check_mul::<R, B>(p, a, b);
    check_sqr::<R, B>(p, f);
    check_cubic::<R, B>(p, f);
}

/// Shared proptest configuration: `base_cases` is calibrated per block (see
/// the test migration notes); `DASHU_PROPTEST_SCALE` scales every block by
/// the same factor (default 1.0). Do not set `PROPTEST_CASES` in CI: the
/// proptest 1.7 macro contextualizes the supplied config and would overwrite
/// these cases with the absolute environment value.
pub fn proptest_config(base_cases: u32) -> proptest::test_runner::Config {
    let scale = std::env::var("DASHU_PROPTEST_SCALE")
        .ok()
        .and_then(|s| s.parse::<f64>().ok())
        .filter(|s| s.is_finite() && *s > 0.0)
        .unwrap_or(1.0);
    let cases = ((base_cases as f64) * scale).round().max(1.0) as u32;
    proptest::test_runner::Config {
        cases,
        max_shrink_iters: 1024,
        ..Default::default()
    }
}

#[macro_export]
macro_rules! ubig {
    ($val:tt) => {{
        const STR: &::core::primitive::str = ::core::stringify!($val);
        ::core::result::Result::expect(
            ::dashu_int::UBig::from_str_with_radix_prefix(STR),
            "invalid number",
        )
        .0
    }};
    ($val:tt base $radix:literal) => {{
        const STR: &::core::primitive::str = ::core::stringify!($val);
        let s =
            ::core::option::Option::unwrap_or(::core::primitive::str::strip_prefix(STR, "_"), STR);
        ::core::result::Result::expect(
            ::dashu_int::UBig::from_str_radix(s, $radix),
            "invalid number",
        )
    }};
}

#[macro_export]
macro_rules! ibig {
    (- $val:tt) => {
        - <::dashu_int::IBig as ::core::convert::From<::dashu_int::UBig>>::from($crate::ubig!($val))
    };
    (- $val:tt base $radix:literal) => {
        - <::dashu_int::IBig as ::core::convert::From<::dashu_int::UBig>>::from(
            $crate::ubig!($val base $radix)
        )
    };
    ($val:tt) => {
        <::dashu_int::IBig as ::core::convert::From<::dashu_int::UBig>>::from($crate::ubig!($val))
    };
    ($val:tt base $radix:literal) => {
        <::dashu_int::IBig as ::core::convert::From<::dashu_int::UBig>>::from(
            $crate::ubig!($val base $radix)
        )
    };
}

/// Create a FBig instance with base 2 from literal, note that this macro doesn't support the float point.
#[macro_export]
macro_rules! fbig {
    ($val:tt) => {{
        const STR: &::core::primitive::str = ::core::stringify!($val);
        let stripped = STR.strip_prefix('_').unwrap_or(STR);
        ::core::result::Result::expect(
            <::dashu_float::FBig as ::core::str::FromStr>::from_str(stripped),
            "invalid number",
        )
    }};
    ($val:tt - $exp:literal) => {{
        const VAL_STR: &::core::primitive::str = ::core::stringify!($val);
        const EXP_STR: &::core::primitive::str = ::core::stringify!($exp);
        let stripped = VAL_STR.strip_prefix('_').unwrap_or(VAL_STR);
        let concat = [stripped, &"-", EXP_STR].concat();
        ::core::result::Result::expect(
            <::dashu_float::FBig as ::core::str::FromStr>::from_str(&concat),
            "invalid number",
        )
    }};
    (-$val:tt) => {{
        const STR: &::core::primitive::str = ::core::stringify!($val);
        let stripped = STR.strip_prefix('_').unwrap_or(STR);
        -::core::result::Result::expect(
            <::dashu_float::FBig as ::core::str::FromStr>::from_str(stripped),
            "invalid number",
        )
    }};
    (-$val:tt - $exp:literal) => {{
        const VAL_STR: &::core::primitive::str = ::core::stringify!($val);
        const EXP_STR: &::core::primitive::str = ::core::stringify!($exp);
        let stripped = VAL_STR.strip_prefix('_').unwrap_or(VAL_STR);
        let concat = [stripped, &"-", EXP_STR].concat();
        -::core::result::Result::expect(
            <::dashu_float::FBig as ::core::str::FromStr>::from_str(&concat),
            "invalid number",
        )
    }};
}

/// Create a DBig instance from literal, note that this macro doesn't support the float point.
#[macro_export]
macro_rules! dbig {
    ($val:tt) => {{
        const STR: &::core::primitive::str = ::core::stringify!($val);
        ::core::result::Result::expect(
            <::dashu_float::DBig as ::core::str::FromStr>::from_str(STR),
            "invalid number",
        )
    }};
    ($val:tt - $exp:literal) => {{
        const VAL_STR: &::core::primitive::str = ::core::stringify!($val);
        const EXP_STR: &::core::primitive::str = ::core::stringify!($exp);
        let concat = [VAL_STR, &"-", EXP_STR].concat();
        ::core::result::Result::expect(
            <::dashu_float::DBig as ::core::str::FromStr>::from_str(&concat),
            "invalid number",
        )
    }};
    (-$val:tt) => {{
        const STR: &::core::primitive::str = ::core::stringify!($val);
        -::core::result::Result::expect(
            <::dashu_float::DBig as ::core::str::FromStr>::from_str(STR),
            "invalid number",
        )
    }};
    (-$val:tt - $exp:literal) => {{
        const VAL_STR: &::core::primitive::str = ::core::stringify!($val);
        const EXP_STR: &::core::primitive::str = ::core::stringify!($exp);
        let concat = [VAL_STR, &"-", EXP_STR].concat();
        -::core::result::Result::expect(
            <::dashu_float::DBig as ::core::str::FromStr>::from_str(&concat),
            "invalid number",
        )
    }};
}

/// Precision in decimal digits for the transcendental identity properties: `10^50` is about
/// 166 bits, so the significand exceeds the native `u128` width and exercises the true
/// arbitrary-precision paths.
pub const PROP_PRECISION: usize = 50;

/// `10^(-P + slack)` — a tolerance measured in ulp at precision `P` (base 10).
pub fn tol(slack: isize) -> DBig {
    DBig::from_parts(IBig::from(1), -(PROP_PRECISION as isize) + slack)
}

/// A precision-`P` `DBig` with value `m * 10^-4`.
pub fn x_from(m: i64) -> DBig {
    DBig::from_parts(IBig::from(m), -4)
        .with_precision(PROP_PRECISION)
        .value()
}

/// Random `DBig` at precision `P` with value `m * 10^-4` for `m in [min, max]`.
pub fn x_in(min: i64, max: i64) -> impl Strategy<Value = DBig> {
    (min..=max).prop_map(x_from)
}

/// Random positive precision-`P` `DBig` with value `m * 10^-4`, `m in 1..=max_m`.
pub fn pos_x(max_m: i64) -> impl Strategy<Value = DBig> {
    (1..=max_m).prop_map(x_from)
}

/// Random nonzero precision-`P` `DBig` with value `m * 10^-4`, `m in -max_m..=max_m`.
pub fn signed_x(max_m: i64) -> impl Strategy<Value = DBig> {
    (-max_m..=max_m)
        .prop_map(x_from)
        .prop_filter("nonzero", |x| *x != DBig::ZERO)
}

/// One at precision `P` (base 10).
pub fn one() -> DBig {
    DBig::ONE.with_precision(PROP_PRECISION).value()
}
