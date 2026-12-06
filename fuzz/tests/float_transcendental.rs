//! Differential / fuzz tests for dashu-float's non-trig transcendentals against `rug::Float` (MPFR).
//!
//! Companion to `float_trig_random.rs` (which covers sin/cos/tan/atan2/asin/acos/π). Here: exp, exp_m1,
//! ln, ln_1p, sqrt, cbrt, nth_root, hypot, atan, powf, powi, sinh, cosh, sinh_cosh, tanh, asinh, acosh, atanh,
//! and the error function family erf/erfc/erfcx/erfi.
//! Proptest-driven so a mismatch shrinks to a minimal counterexample; all `#[ignore]`d (manual,
//! release-time — they link `rug` and run long). Tolerance is [`fuzz::CLOSE_K`] (2 ulps, the
//! shared nearest-mode budget — the complex differentials use the same constant): dashu is
//! near-correctly-rounded (guard digits), MPFR is Ziv-correct, so a ≤1-ulp divergence is legitimate
//! and `k=2` leaves margin; a larger divergence is a real bug to investigate.
//!
//! Run with: `cargo test --manifest-path fuzz/Cargo.toml --test float_transcendental -- --ignored --nocapture`

use core::str::FromStr;
use dashu::base::EstimatedLog2;
use dashu::float::round::Round;
use dashu::float::round::mode::{Away, Down, HalfAway, HalfEven, Up, Zero};
use dashu::float::{Context, DBig, FBig, Repr};
use dashu::integer::IBig;
use fuzz::{CLOSE_K, within_k_ulps};
use proptest::prelude::*;
use rug::Float;
use rug::ops::{MulAssignRound, Pow};

/// MPFR working precision (bits) sufficient to hold `x` and a `prec`-digit result with margin.
fn rug_bits(x: &Repr<10>, prec: usize) -> u32 {
    let x_mag = (x.exponent().unsigned_abs() + x.digits()) as f64;
    let x_bits = (x_mag * 3.322).ceil() as u32 + 500;
    let p_bits = ((prec.max(100) as f64) * 3.322).ceil() as u32;
    p_bits + x_bits
}

/// The working precision of the error-function references (bits): [`rug_bits`], and beyond the
/// cancellation of `erfc(x) ≈ e^(−x²)/(x√π)` — which is what `erf(x) = 1 − erfc(x)` and its
/// directed roundings next to `1` hang on — by its `1.44·x²` bits, with 6% and 400 to spare.
fn rug_bits_erf(x: &Repr<10>, prec: usize) -> u32 {
    let x2 = 2f64.powf(2.0 * x.log2_bounds().1 as f64);
    rug_bits(x, prec).max((1.53 * x2) as u32 + 400)
}

/// The sampled precisions of a case, and its argument in the reference library at the precision
/// that covers them all: the approximations are evaluated once and shared, then rounded to each
/// precision on use. (A far-out argument costs seconds per approximation there.)
fn erf_setup(x: &DBig) -> (Vec<usize>, Float) {
    let precs: Vec<usize> = fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])).collect();
    let bits = precs
        .iter()
        .map(|&prec| rug_bits_erf(x.repr(), prec))
        .max()
        .unwrap_or(1);
    let xr = rug_at(&format!("{x:e}"), bits).unwrap();
    (precs, xr)
}

/// Dashu's mode-`R` result equals the `R`-rounding of one of the two approximations (see
/// [`directed_eq`]); the name of the case is part of the message.
macro_rules! directed_shared_check {
    ($op:ident, $up:ident, $down:ident, $mode:ident, $x:ident, $prec:ident, $xs:ident) => {{
        let d = Context::<$mode>::new($prec)
            .$op::<10>($x.repr(), None)
            .unwrap()
            .value();
        prop_assert!(
            directed_eq::<$mode>(&d, &$up, &$down, $prec),
            concat!(stringify!($op), " ", stringify!($mode), " x={} prec={}: dashu={}"),
            $xs,
            $prec,
            d
        );
    }};
}

/// A bound of `erfcx(x) = e^(x²)·erfc(x)` from the side `round` rounds towards, at the precision
/// of `xr` (the reference library has no scaled complementary error function): both factors are
/// positive and evaluated in that direction, on `x²` bounded in it as well, so their product
/// bounds the value.
fn erfcx_bound(xr: &Float, round: rug::float::Round) -> Float {
    let mut x2 = xr.clone();
    x2.mul_assign_round(xr, round);
    x2.exp_round(round);
    let mut erfc = xr.clone();
    erfc.erfc_round(round);
    x2.mul_assign_round(&erfc, round);
    x2
}

/// Unwrap a `FpResult<FBig>` to its `FBig` value, or skip the whole case (`return Ok(())`) on error.
macro_rules! dashu_ok {
    ($e:expr) => {
        match $e {
            Ok(v) => v.value(),
            Err(_) => return Ok(()),
        }
    };
}

/// `x ∈ [-100, 100]` as `n/100` — bounded magnitude for exp/exp_m1/sinh/cosh/tanh so the result
/// doesn't overflow to infinity (which would skip the comparison).
fn small_x() -> impl Strategy<Value = DBig> {
    (-10000i32..=10000)
        .prop_map(|n| DBig::from_repr(Repr::<10>::new(n.into(), -2), Context::<HalfAway>::new(0)))
}

/// `x ∈ [−6, 6]` as `n/1000` — where `erf` and `erfc` are not saturated yet.
fn erf_x() -> impl Strategy<Value = DBig> {
    (-6000i32..=6000)
        .prop_map(|n| DBig::from_repr(Repr::<10>::new(n.into(), -3), Context::<HalfAway>::new(0)))
}

/// `x ∈ [−30, 30]` as `n/10` — wide enough for `erfi` to reach its asymptotic kernel, whose series
/// reference takes about `2x²` terms.
fn erfi_x() -> impl Strategy<Value = DBig> {
    (-300i32..=300)
        .prop_map(|n| DBig::from_repr(Repr::<10>::new(n.into(), -1), Context::<HalfAway>::new(0)))
}

/// `x ∈ (lo, lo + 100]` — for ln_1p (lo = -1) so the domain `x > -1` holds.
fn small_x_above(lo: i32) -> impl Strategy<Value = DBig> {
    let lo = lo * 100;
    (1 + lo..=10000 + lo)
        .prop_map(|n| DBig::from_repr(Repr::<10>::new(n.into(), -2), Context::<HalfAway>::new(0)))
}

fn rug_at(x_str: &str, bits: u32) -> Option<Float> {
    match Float::parse(x_str) {
        Ok(p) => Some(Float::with_val(bits, p)),
        Err(_) => None,
    }
}

/// Round the high-precision MPFR value to `prec` decimal digits under `R`, via dashu's
/// `with_precision` (a trusted, separately-validated rounding primitive) on an unlimited-precision
/// parse of the full decimal expansion. This avoids the double-rounding hazard of formatting a
/// bit-rounded value to decimal digits — exact → digits directly, so a digit-level tie is resolved
/// correctly.
fn round_to_prec<R: Round>(rug_hi: &Float, prec: usize) -> FBig<R, 10> {
    let hi = FBig::<R, 10>::from_str(&rug_hi.to_string_radix(10, None)).unwrap();
    hi.with_precision(prec).value()
}

/// Is dashu's `prec`-digit result under a directed mode the correct rounding of the exact value?
///
/// `up` / `down` are MPFR's upward- and downward-rounded approximations at `rug_bits ≫ prec`
/// digits. Each is rounded to `prec` digits under `R` via [`round_to_prec`]. For a value that is
/// exactly a `prec`-digit number, or exactly at a digit-level tie, the two approximations both
/// land on the same digit value (the value is representable at `rug_bits`), so dashu must match it
/// exactly; in the rare straddle (both give adjacent digits) either is accepted.
fn directed_eq<R: Round>(d: &FBig<R, 10>, up: &Float, down: &Float, prec: usize) -> bool {
    let r_up = round_to_prec::<R>(up, prec);
    let r_down = round_to_prec::<R>(down, prec);
    d.repr() == r_up.repr() || (r_up.repr() != r_down.repr() && d.repr() == r_down.repr())
}


/// Compare one cache-taking transcendental under one directed mode against MPFR's `*_round`
/// (computing both the `Up` and `Down` approximations). Skips (via `continue`) a result that
/// overflows to infinity.
macro_rules! directed_check {
    ($op:ident, $rug_method:ident, $mode:ident, $x:ident, $xr:ident, $prec:ident, $xs:ident) => {
        {
            let d = dashu_ok!(Context::<$mode>::new($prec).$op::<10>($x.repr(), None));
            if d.repr().is_infinite() {
                continue;
            }
            let mut up = $xr.clone();
            up.$rug_method(rug::float::Round::Up);
            let mut down = $xr.clone();
            down.$rug_method(rug::float::Round::Down);
            prop_assert!(
                directed_eq::<$mode>(&d, &up, &down, $prec),
                concat!(stringify!($op), " ", stringify!($mode), " x={} prec={}: dashu={}"),
                $xs,
                $prec,
                d
            );
        }
    };
}

/// The same comparison for `sqrt`, whose context method takes no cache argument.
macro_rules! directed_check_sqrt {
    ($mode:ident, $x:ident, $xr:ident, $prec:ident, $xs:ident) => {
        {
            let d = dashu_ok!(Context::<$mode>::new($prec).sqrt::<10>($x.repr()));
            if d.repr().is_infinite() {
                continue;
            }
            let mut up = $xr.clone();
            up.sqrt_round(rug::float::Round::Up);
            let mut down = $xr.clone();
            down.sqrt_round(rug::float::Round::Down);
            prop_assert!(
                directed_eq::<$mode>(&d, &up, &down, $prec),
                concat!("sqrt ", stringify!($mode), " x={} prec={}: dashu={}"),
                $xs,
                $prec,
                d
            );
        }
    };
}

proptest! {
    #![proptest_config(fuzz::fuzz_config())]

    /// exp(x) ≈ MPFR exp(x).
    #[test]
    #[ignore]
    fn fbig_exp_fuzz(x in small_x()) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])) {
            let ctx = Context::<HalfAway>::new(prec);
            let d = dashu_ok!(ctx.exp::<10>(x.repr(), None));
            if d.repr().is_infinite() { continue; }
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            let r: DBig = DBig::from_str(&xr.exp().to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d, &r, CLOSE_K), "exp x={xs} prec={prec}: dashu={d} rug={r}");
        }
    }


    /// exp(x) − 1 ≈ MPFR exp_m1 (cancellation-free near zero).
    #[test]
    #[ignore]
    fn fbig_exp_m1_fuzz(x in small_x()) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])) {
            let ctx = Context::<HalfAway>::new(prec);
            let d = dashu_ok!(ctx.exp_m1::<10>(x.repr(), None));
            if d.repr().is_infinite() { continue; }
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            let r: DBig = DBig::from_str(&xr.exp_m1().to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d, &r, CLOSE_K), "exp_m1 x={xs} prec={prec}: dashu={d} rug={r}");
        }
    }


    /// ln(x) ≈ MPFR ln(x), x > 0.
    #[test]
    #[ignore]
    fn fbig_ln_fuzz(x in fuzz::pos_dbig_strategy(-50..=50)) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])) {
            let ctx = Context::<HalfAway>::new(prec);
            let d = dashu_ok!(ctx.ln::<10>(x.repr(), None));
            if d.repr().is_infinite() { continue; }
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            let r: DBig = DBig::from_str(&xr.ln().to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d, &r, CLOSE_K), "ln x={xs} prec={prec}: dashu={d} rug={r}");
        }
    }


    /// ln(1 + x) ≈ MPFR ln_1p, x > −1.
    #[test]
    #[ignore]
    fn fbig_ln_1p_fuzz(x in small_x_above(-1)) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])) {
            let ctx = Context::<HalfAway>::new(prec);
            let d = dashu_ok!(ctx.ln_1p::<10>(x.repr(), None));
            if d.repr().is_infinite() { continue; }
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            let r: DBig = DBig::from_str(&xr.ln_1p().to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d, &r, CLOSE_K), "ln_1p x={xs} prec={prec}: dashu={d} rug={r}");
        }
    }


    /// log2(x) == MPFR log2(x), x > 0.
    ///
    /// Unlike the other transcendentals here (which use the lenient `within_k_ulps(2)`) this
    /// asserts bit-exact agreement: dashu's `log2` is Ziv-correct (via the Ball-based pilot) and
    /// MPFR is Ziv-correct, so correctly rounded means identical. For non-power-of-two `x` the
    /// result is irrational, so the HalfAway/nearest-even rounding-mode difference at exact ties
    /// never arises. This is the independent soundness net for the Ball error propagation.
    #[test]
    #[ignore]
    fn fbig_log2_fuzz(x in fuzz::pos_dbig_strategy(-200..=200)) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])) {
            let ctx = Context::<HalfAway>::new(prec);
            let d = dashu_ok!(ctx.log2::<10>(x.repr(), None));
            if d.repr().is_infinite() { continue; }
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            let r: DBig = DBig::from_str(&xr.log2().to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(d == r, "log2 x={xs} prec={prec}: dashu={d} rug={r}");
        }
    }


    /// log10(x) == MPFR log10(x), x > 0. Bit-exact like `log2` (both dashu and MPFR are
    /// Ziv-correct; for non-power-of-ten `x` the result is irrational so the HalfAway/nearest-even
    /// difference at exact ties never arises). Exact powers of ten are covered by the shortcut.
    #[test]
    #[ignore]
    fn fbig_log10_fuzz(x in fuzz::pos_dbig_strategy(-200..=200)) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])) {
            let ctx = Context::<HalfAway>::new(prec);
            let d = dashu_ok!(ctx.log10::<10>(x.repr(), None));
            if d.repr().is_infinite() { continue; }
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            let r: DBig = DBig::from_str(&xr.log10().to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(d == r, "log10 x={xs} prec={prec}: dashu={d} rug={r}");
        }
    }


    /// sqrt(x) ≈ MPFR sqrt(x), x ≥ 0.
    #[test]
    #[ignore]
    fn fbig_sqrt_fuzz(x in fuzz::pos_dbig_strategy(-50..=50)) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])) {
            let ctx = Context::<HalfAway>::new(prec);
            let d = dashu_ok!(ctx.sqrt::<10>(x.repr()));
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            let r: DBig = DBig::from_str(&xr.sqrt().to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d, &r, CLOSE_K), "sqrt x={xs} prec={prec}: dashu={d} rug={r}");
        }
    }


    /// cbrt(x) ≈ MPFR cbrt(x), all real.
    #[test]
    #[ignore]
    fn fbig_cbrt_fuzz(x in fuzz::dbig_strategy(-50..=50)) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])) {
            let ctx = Context::<HalfAway>::new(prec);
            let d = dashu_ok!(ctx.cbrt::<10>(x.repr()));
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            let r: DBig = DBig::from_str(&xr.cbrt().to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d, &r, CLOSE_K), "cbrt x={xs} prec={prec}: dashu={d} rug={r}");
        }
    }


    /// nth_root(n, x) ≈ MPFR root(n), x > 0, n ∈ 2..=6.
    #[test]
    #[ignore]
    fn fbig_nth_root_fuzz(x in fuzz::pos_dbig_strategy(-50..=50), n in 2u32..=6) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x, &n])) {
            let ctx = Context::<HalfAway>::new(prec);
            let d = dashu_ok!(ctx.nth_root::<10>(n as usize, x.repr()));
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            let r: DBig = DBig::from_str(&xr.root(n).to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d, &r, CLOSE_K), "nth_root n={n} x={xs} prec={prec}: dashu={d} rug={r}");
        }
    }


    /// hypot(a, b) = sqrt(a² + b²) ≈ MPFR (computed as such; inputs bounded so no overflow).
    #[test]
    #[ignore]
    fn fbig_hypot_fuzz(a in small_x(), b in small_x()) {
        let (as_, bs) = (format!("{a:e}"), format!("{b:e}"));
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&a, &b])) {
            let ctx = Context::<HalfAway>::new(prec);
            let d = dashu_ok!(ctx.hypot::<10>(a.repr(), b.repr()));
            let bits = rug_bits(a.repr(), prec).max(rug_bits(b.repr(), prec));
            let ar = rug_at(&as_, bits).unwrap();
            let br = rug_at(&bs, bits).unwrap();
            let hr = (ar.pow(2u32) + br.pow(2u32)).sqrt();
            let r: DBig = DBig::from_str(&hr.to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d, &r, CLOSE_K), "hypot a={as_} b={bs} prec={prec}: dashu={d} rug={r}");
        }
    }


    /// atan(x) ≈ MPFR atan(x), all real.
    #[test]
    #[ignore]
    fn fbig_atan_fuzz(x in fuzz::dbig_strategy(-50..=50)) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])) {
            let ctx = Context::<HalfAway>::new(prec);
            let d = dashu_ok!(ctx.atan::<10>(x.repr(), None));
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            let r: DBig = DBig::from_str(&xr.atan().to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d, &r, CLOSE_K), "atan x={xs} prec={prec}: dashu={d} rug={r}");
        }
    }


    /// base^exp ≈ MPFR pow, base > 0.
    #[test]
    #[ignore]
    fn fbig_powf_fuzz(base in fuzz::pos_dbig_strategy(-5..=5), exp in small_x()) {
        let (bs, es) = (format!("{base:e}"), format!("{exp:e}"));
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&base, &exp])) {
            let ctx = Context::<HalfAway>::new(prec);
            let d = dashu_ok!(ctx.powf::<10>(base.repr(), exp.repr(), None));
            if d.repr().is_infinite() { continue; }
            let bits = rug_bits(base.repr(), prec).max(rug_bits(exp.repr(), prec));
            let br = rug_at(&bs, bits).unwrap();
            let er = rug_at(&es, bits).unwrap();
            let r: DBig = DBig::from_str(&br.pow(&er).to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d, &r, CLOSE_K), "powf base={bs} exp={es} prec={prec}: dashu={d} rug={r}");
        }
    }


    /// base^n ≈ MPFR pow(n), n ∈ 0..=16 (rug takes u32).
    #[test]
    #[ignore]
    fn fbig_powi_fuzz(base in fuzz::dbig_strategy(-20..=20), n in 0u32..=16) {
        let bs = format!("{base:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&base, &n])) {
            let ctx = Context::<HalfAway>::new(prec);
            let d = dashu_ok!(ctx.powi::<10>(base.repr(), IBig::from(n)));
            if d.repr().is_infinite() { continue; }
            let br = rug_at(&bs, rug_bits(base.repr(), prec)).unwrap();
            let r: DBig = DBig::from_str(&br.pow(n).to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d, &r, CLOSE_K), "powi base={bs} n={n} prec={prec}: dashu={d} rug={r}");
        }
    }


    /// sinh(x) ≈ MPFR sinh(x).
    #[test]
    #[ignore]
    fn fbig_sinh_fuzz(x in small_x()) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])) {
            let ctx = Context::<HalfAway>::new(prec);
            let d = dashu_ok!(ctx.sinh::<10>(x.repr(), None));
            if d.repr().is_infinite() { continue; }
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            let r: DBig = DBig::from_str(&xr.sinh().to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d, &r, CLOSE_K), "sinh x={xs} prec={prec}: dashu={d} rug={r}");
        }
    }


    /// cosh(x) ≈ MPFR cosh(x).
    #[test]
    #[ignore]
    fn fbig_cosh_fuzz(x in small_x()) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])) {
            let ctx = Context::<HalfAway>::new(prec);
            let d = dashu_ok!(ctx.cosh::<10>(x.repr(), None));
            if d.repr().is_infinite() { continue; }
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            let r: DBig = DBig::from_str(&xr.cosh().to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d, &r, CLOSE_K), "cosh x={xs} prec={prec}: dashu={d} rug={r}");
        }
    }


    /// tanh(x) ≈ MPFR tanh(x).
    #[test]
    #[ignore]
    fn fbig_tanh_fuzz(x in small_x()) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])) {
            let ctx = Context::<HalfAway>::new(prec);
            let d = dashu_ok!(ctx.tanh::<10>(x.repr(), None));
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            let r: DBig = DBig::from_str(&xr.tanh().to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d, &r, CLOSE_K), "tanh x={xs} prec={prec}: dashu={d} rug={r}");
        }
    }


    /// sinh_cosh(x) ≈ (MPFR sinh(x), MPFR cosh(x)).
    #[test]
    #[ignore]
    fn fbig_sinh_cosh_fuzz(x in small_x()) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])) {
            let ctx = Context::<HalfAway>::new(prec);
            let (ds, dc) = ctx.sinh_cosh::<10>(x.repr(), None);
            let d_sinh = dashu_ok!(ds);
            let d_cosh = dashu_ok!(dc);
            if d_sinh.repr().is_infinite() || d_cosh.repr().is_infinite() { continue; }
            let bits = rug_bits(x.repr(), prec);
            let r_sinh: DBig =
                DBig::from_str(&rug_at(&xs, bits).unwrap().sinh().to_string_radix(10, Some(prec))).unwrap();
            let r_cosh: DBig =
                DBig::from_str(&rug_at(&xs, bits).unwrap().cosh().to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d_sinh, &r_sinh, CLOSE_K), "sinh_cosh sinh x={xs} prec={prec}: dashu={d_sinh} rug={r_sinh}");
            prop_assert!(within_k_ulps(&d_cosh, &r_cosh, CLOSE_K), "sinh_cosh cosh x={xs} prec={prec}: dashu={d_cosh} rug={r_cosh}");
        }
    }


    /// asinh(x) ≈ MPFR asinh(x), all real.
    #[test]
    #[ignore]
    fn fbig_asinh_fuzz(x in fuzz::dbig_strategy(-50..=50)) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])) {
            let ctx = Context::<HalfAway>::new(prec);
            let d = dashu_ok!(ctx.asinh::<10>(x.repr(), None));
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            let r: DBig = DBig::from_str(&xr.asinh().to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d, &r, CLOSE_K), "asinh x={xs} prec={prec}: dashu={d} rug={r}");
        }
    }


    /// acosh(x) ≈ MPFR acosh(x), x ≥ 1 (pos_dbig_strategy(0..=50) keeps x ≥ 1).
    #[test]
    #[ignore]
    fn fbig_acosh_fuzz(x in fuzz::pos_dbig_strategy(0..=50)) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])) {
            let ctx = Context::<HalfAway>::new(prec);
            let d = dashu_ok!(ctx.acosh::<10>(x.repr(), None));
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            let r: DBig = DBig::from_str(&xr.acosh().to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d, &r, CLOSE_K), "acosh x={xs} prec={prec}: dashu={d} rug={r}");
        }
    }


    /// atanh(x) ≈ MPFR atanh(x), |x| < 1 (unit_dbig is [-1,1]; the ±1 endpoints yield ±∞ and are
    /// skipped by the `is_infinite` check inside the loop).
    #[test]
    #[ignore]
    fn fbig_atanh_fuzz(x in fuzz::unit_dbig()) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])) {
            let ctx = Context::<HalfAway>::new(prec);
            let d = dashu_ok!(ctx.atanh::<10>(x.repr(), None));
            if d.repr().is_infinite() { continue; }
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            let r: DBig = DBig::from_str(&xr.atanh().to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d, &r, CLOSE_K), "atanh x={xs} prec={prec}: dashu={d} rug={r}");
        }
    }

    // ---- directed rounding modes (bit-exact vs MPFR under the same mode) ----
    //
    // The HalfAway tests above only exercise the Ziv loop under nearest. These check that the
    // loop certifies correctly under Up / Down / Zero / HalfEven too, compared bit-exactly against
    // MPFR rounded in the matching direction.

    #[test]
    #[ignore]
    fn fbig_exp_directed_fuzz(x in small_x()) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])) {
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            directed_check!(exp, exp_round, Up, x, xr, prec, xs);
            directed_check!(exp, exp_round, Down, x, xr, prec, xs);
            directed_check!(exp, exp_round, Zero, x, xr, prec, xs);
            directed_check!(exp, exp_round, HalfEven, x, xr, prec, xs);
        }
    }

    #[test]
    #[ignore]
    fn fbig_ln_directed_fuzz(x in fuzz::pos_dbig_strategy(-50..=50)) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])) {
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            directed_check!(ln, ln_round, Up, x, xr, prec, xs);
            directed_check!(ln, ln_round, Down, x, xr, prec, xs);
            directed_check!(ln, ln_round, Zero, x, xr, prec, xs);
            directed_check!(ln, ln_round, HalfEven, x, xr, prec, xs);
        }
    }

    #[test]
    #[ignore]
    fn fbig_log2_directed_fuzz(x in fuzz::pos_dbig_strategy(-200..=200)) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])) {
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            directed_check!(log2, log2_round, Up, x, xr, prec, xs);
            directed_check!(log2, log2_round, Down, x, xr, prec, xs);
            directed_check!(log2, log2_round, Zero, x, xr, prec, xs);
            directed_check!(log2, log2_round, HalfEven, x, xr, prec, xs);
        }
    }

    #[test]
    #[ignore]
    fn fbig_log10_directed_fuzz(x in fuzz::pos_dbig_strategy(-200..=200)) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])) {
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            directed_check!(log10, log10_round, Up, x, xr, prec, xs);
            directed_check!(log10, log10_round, Down, x, xr, prec, xs);
            directed_check!(log10, log10_round, Zero, x, xr, prec, xs);
            directed_check!(log10, log10_round, HalfEven, x, xr, prec, xs);
        }
    }

    #[test]
    #[ignore]
    fn fbig_sqrt_directed_fuzz(x in fuzz::pos_dbig_strategy(-50..=50)) {
        let xs = format!("{x:e}");
        for prec in fuzz::sampled_precisions_decimal(fuzz::case_key(&[&x])) {
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            directed_check_sqrt!(Up, x, xr, prec, xs);
            directed_check_sqrt!(Down, x, xr, prec, xs);
            directed_check_sqrt!(Zero, x, xr, prec, xs);
            directed_check_sqrt!(HalfEven, x, xr, prec, xs);
        }
    }

    /// `sin_pi`/`cos_pi` under directed modes vs MPFR's `sin_pi_round`/`cos_pi_round`. The
    /// strategy hits the exact-case lattice (n/100 with n ≡ 25 mod 50 are quarter-integers),
    /// which resolves exactly outside the Ziv loop on every mode.
    #[test]
    #[ignore]
    fn fbig_sin_pi_directed_fuzz(x in small_x()) {
        let xs = format!("{x:e}");
        for prec in fuzz::fuzz_precisions_decimal() {
            let xr = rug_at(&xs, rug_bits(x.repr(), prec)).unwrap();
            directed_check!(sin_pi, sin_pi_round, Up, x, xr, prec, xs);
            directed_check!(sin_pi, sin_pi_round, Down, x, xr, prec, xs);
            directed_check!(sin_pi, sin_pi_round, Zero, x, xr, prec, xs);
            directed_check!(sin_pi, sin_pi_round, HalfEven, x, xr, prec, xs);
            directed_check!(cos_pi, cos_pi_round, Up, x, xr, prec, xs);
            directed_check!(cos_pi, cos_pi_round, Down, x, xr, prec, xs);
            directed_check!(cos_pi, cos_pi_round, Zero, x, xr, prec, xs);
            directed_check!(cos_pi, cos_pi_round, HalfEven, x, xr, prec, xs);
        }
    }

    // ---- error function family: erf, erfc, erfcx, erfi ----
    //
    // The arguments are drawn half from [−6, 6] and half from the saturated region beyond, where
    // `erf` and `erfc` are decided by a residual as small as `e^(−x²)`. The reference library has
    // `erf` and `erfc`; `erfcx` and `erfi` are compared with directed bounds built from them and
    // from the (positive-term) series of `erfi`.

    /// erf(x) ≈ reference erf(x).
    #[test]
    #[ignore]
    fn fbig_erf_fuzz(x in prop_oneof![erf_x(), small_x()]) {
        let (precs, xr) = erf_setup(&x);
        let r = xr.erf();
        for prec in precs {
            let ctx = Context::<HalfAway>::new(prec);
            let d = ctx.erf::<10>(x.repr(), None).unwrap().value();
            let r: DBig = DBig::from_str(&r.to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d, &r, CLOSE_K), "erf x={x:e} prec={prec}: dashu={d} rug={r}");
        }
    }

    /// erfc(x) ≈ reference erfc(x).
    #[test]
    #[ignore]
    fn fbig_erfc_fuzz(x in prop_oneof![erf_x(), small_x()]) {
        let (precs, xr) = erf_setup(&x);
        let r = xr.erfc();
        for prec in precs {
            let ctx = Context::<HalfAway>::new(prec);
            let d = ctx.erfc::<10>(x.repr(), None).unwrap().value();
            let r: DBig = DBig::from_str(&r.to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d, &r, CLOSE_K), "erfc x={x:e} prec={prec}: dashu={d} rug={r}");
        }
    }

    /// erfcx(x) ≈ `e^(x²)·erfc(x)` (see [`erfcx_bound`]).
    #[test]
    #[ignore]
    fn fbig_erfcx_fuzz(x in prop_oneof![erf_x(), small_x()]) {
        let (precs, xr) = erf_setup(&x);
        let r = erfcx_bound(&xr, rug::float::Round::Nearest);
        for prec in precs {
            let ctx = Context::<HalfAway>::new(prec);
            let d = ctx.erfcx::<10>(x.repr(), None).unwrap().value();
            let r: DBig = DBig::from_str(&r.to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d, &r, CLOSE_K), "erfcx x={x:e} prec={prec}: dashu={d} rug={r}");
        }
    }

    /// erfi(x) ≈ the series (see [`fuzz::erfi_bound`]).
    #[test]
    #[ignore]
    fn fbig_erfi_fuzz(x in prop_oneof![erf_x(), erfi_x()]) {
        let (precs, xr) = erf_setup(&x);
        let r = fuzz::erfi_bound(&xr, rug::float::Round::Nearest);
        for prec in precs {
            let ctx = Context::<HalfAway>::new(prec);
            let d = ctx.erfi::<10>(x.repr(), None).unwrap().value();
            let r: DBig = DBig::from_str(&r.to_string_radix(10, Some(prec))).unwrap();
            prop_assert!(within_k_ulps(&d, &r, CLOSE_K), "erfi x={x:e} prec={prec}: dashu={d} rug={r}");
        }
    }

    /// erf(x) and erfc(x): **directed, bit-exact vs the reference library** in all six modes —
    /// the saturated region included, where `±1` and `2` are placed by the sign of the residual.
    #[test]
    #[ignore]
    fn fbig_erf_directed_fuzz(x in prop_oneof![erf_x(), small_x()]) {
        let xs = format!("{x:e}");
        let (precs, xr) = erf_setup(&x);
        let mut erf_up = xr.clone();
        erf_up.erf_round(rug::float::Round::Up);
        let mut erf_down = xr.clone();
        erf_down.erf_round(rug::float::Round::Down);
        let mut erfc_up = xr.clone();
        erfc_up.erfc_round(rug::float::Round::Up);
        let mut erfc_down = xr;
        erfc_down.erfc_round(rug::float::Round::Down);
        for prec in precs {
            directed_shared_check!(erf, erf_up, erf_down, Up, x, prec, xs);
            directed_shared_check!(erf, erf_up, erf_down, Down, x, prec, xs);
            directed_shared_check!(erf, erf_up, erf_down, Zero, x, prec, xs);
            directed_shared_check!(erf, erf_up, erf_down, HalfEven, x, prec, xs);
            directed_shared_check!(erf, erf_up, erf_down, HalfAway, x, prec, xs);
            directed_shared_check!(erf, erf_up, erf_down, Away, x, prec, xs);
            directed_shared_check!(erfc, erfc_up, erfc_down, Up, x, prec, xs);
            directed_shared_check!(erfc, erfc_up, erfc_down, Down, x, prec, xs);
            directed_shared_check!(erfc, erfc_up, erfc_down, Zero, x, prec, xs);
            directed_shared_check!(erfc, erfc_up, erfc_down, HalfEven, x, prec, xs);
            directed_shared_check!(erfc, erfc_up, erfc_down, HalfAway, x, prec, xs);
            directed_shared_check!(erfc, erfc_up, erfc_down, Away, x, prec, xs);
        }
    }

    /// erfcx(x): **directed, bit-exact against directed bounds** in all six modes — dashu's
    /// mode-`R` result must be the `R`-rounding of either bound of the value ([`erfcx_bound`]).
    #[test]
    #[ignore]
    fn fbig_erfcx_directed_fuzz(x in prop_oneof![erf_x(), small_x()]) {
        let xs = format!("{x:e}");
        let (precs, xr) = erf_setup(&x);
        let hi = erfcx_bound(&xr, rug::float::Round::Up);
        let lo = erfcx_bound(&xr, rug::float::Round::Down);
        for prec in precs {
            directed_shared_check!(erfcx, hi, lo, Up, x, prec, xs);
            directed_shared_check!(erfcx, hi, lo, Down, x, prec, xs);
            directed_shared_check!(erfcx, hi, lo, Zero, x, prec, xs);
            directed_shared_check!(erfcx, hi, lo, HalfEven, x, prec, xs);
            directed_shared_check!(erfcx, hi, lo, HalfAway, x, prec, xs);
            directed_shared_check!(erfcx, hi, lo, Away, x, prec, xs);
        }
    }

    /// erfi(x): **directed, bit-exact against directed bounds** in all six modes, against
    /// [`fuzz::erfi_bound`].
    #[test]
    #[ignore]
    fn fbig_erfi_directed_fuzz(x in prop_oneof![erf_x(), erfi_x()]) {
        let xs = format!("{x:e}");
        let (precs, xr) = erf_setup(&x);
        let hi = fuzz::erfi_bound(&xr, rug::float::Round::Up);
        let lo = fuzz::erfi_bound(&xr, rug::float::Round::Down);
        for prec in precs {
            directed_shared_check!(erfi, hi, lo, Up, x, prec, xs);
            directed_shared_check!(erfi, hi, lo, Down, x, prec, xs);
            directed_shared_check!(erfi, hi, lo, Zero, x, prec, xs);
            directed_shared_check!(erfi, hi, lo, HalfEven, x, prec, xs);
            directed_shared_check!(erfi, hi, lo, HalfAway, x, prec, xs);
            directed_shared_check!(erfi, hi, lo, Away, x, prec, xs);
        }
    }

}
