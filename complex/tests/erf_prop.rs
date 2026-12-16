//! Property tests for the complex error function family against a certified oracle.
//!
//! The oracle is independent of the implementation's kernels and of any external reference. The
//! argument is a Gaussian rational `z = (a + bi)/m`, exactly representable, so the value under
//! test is the one the oracle encloses: the power series `Σ(−z²)ⁿ/(n!(2n+1))` is summed *exactly*
//! over a common denominator — plain integer arithmetic on Gaussian integers — and its geometric
//! tail bound is kept as an exact rational. The `2/√π` factor and the remaining algebra
//! (`1 − erf`, `−i·erf(iz)`) are evaluated outward with directed rounding at a working precision
//! that covers the cancellation of the series, whose terms reach `e^|z|²`.
//!
//! `erfcx` has no such enclosure (it needs a complex exponential); it is covered by the
//! identities at the end, together with the other relations among the four functions.

use dashu_base::{Sign, SquareRoot};
use dashu_cmplx::{CBig, Context, FBig, Repr, Round, Word};
use dashu_float::round::mode;
use dashu_float::Context as FloatCtxt;
use dashu_int::IBig;
use proptest::prelude::*;

mod helpers;

type Down = FBig<mode::Down, 2>;
type Up = FBig<mode::Up, 2>;

/// A rigorous enclosure `lo ≤ v ≤ hi` at the working precision (signed).
#[derive(Clone)]
struct Enclosure {
    lo: Down,
    hi: Up,
}

fn repr(n: IBig) -> Repr<2> {
    Repr::<2>::new(n, 0)
}

/// `num/den` for integers with `den > 0`, rounded outward.
fn ratio(num: IBig, den: IBig, w: usize) -> Enclosure {
    let (num, den) = (repr(num), repr(den));
    Enclosure {
        lo: FloatCtxt::<mode::Down>::new(w)
            .div::<2>(&num, &den)
            .unwrap()
            .value(),
        hi: FloatCtxt::<mode::Up>::new(w)
            .div::<2>(&num, &den)
            .unwrap()
            .value(),
    }
}

/// `−a`.
fn neg(a: &Enclosure) -> Enclosure {
    Enclosure {
        lo: (-a.hi.clone()).with_rounding::<mode::Down>(),
        hi: (-a.lo.clone()).with_rounding::<mode::Up>(),
    }
}

/// `1 − a` (`a` real).
fn one_minus(a: &Enclosure, w: usize) -> Enclosure {
    let one = repr(IBig::ONE);
    Enclosure {
        lo: FloatCtxt::<mode::Down>::new(w)
            .sub::<2>(&one, a.hi.repr())
            .unwrap()
            .value(),
        hi: FloatCtxt::<mode::Up>::new(w)
            .sub::<2>(&one, a.lo.repr())
            .unwrap()
            .value(),
    }
}

/// `2/√π`, from the directed roundings of π.
fn two_over_sqrt_pi(w: usize) -> Enclosure {
    let pi = Enclosure {
        lo: FloatCtxt::<mode::Down>::new(w).pi::<2>(None).value(),
        hi: FloatCtxt::<mode::Up>::new(w).pi::<2>(None).value(),
    };
    let sqrt_pi = Enclosure {
        lo: FloatCtxt::<mode::Down>::new(w)
            .sqrt::<2>(pi.lo.repr())
            .unwrap()
            .value(),
        hi: FloatCtxt::<mode::Up>::new(w)
            .sqrt::<2>(pi.hi.repr())
            .unwrap()
            .value(),
    };
    let two = repr(IBig::from(2u8));
    Enclosure {
        lo: FloatCtxt::<mode::Down>::new(w)
            .div::<2>(&two, sqrt_pi.hi.repr())
            .unwrap()
            .value(),
        hi: FloatCtxt::<mode::Up>::new(w)
            .div::<2>(&two, sqrt_pi.lo.repr())
            .unwrap()
            .value(),
    }
}

/// A rigorous enclosure of the real and the imaginary part of `erf((a + bi)/m)` for integers
/// `a`, `b` and `m > 0`, by the power series `erf(z) = (2/√π)·z·Σₙ(−z²)ⁿ/(n!(2n+1))`.
fn erf_enclosure(a: &IBig, b: &IBig, m: &IBig, w: usize) -> (Enclosure, Enclosure) {
    let m2 = IBig::from(m.sqr());
    let (a2, b2) = (a.sqr(), b.sqr());
    let g = IBig::from(&a2 + &b2); // g = |a + bi|²
                                   // G = −(a + bi)², so that (−1)ⁿz^(2n) = Gⁿ/m^(2n)
    let (gr, gi): (IBig, IBig) = (IBig::from(b2) - IBig::from(a2), -(a * b) * 2);

    // Terms are summed for `n = 0..N`. Their magnitudes shrink by the factor
    // `g(2n+1)/(m²(n+1)(2n+3))`, which decreases in `n`, from
    // `|tₙ| = gⁿ/(m^(2n)·n!(2n+1))`. `n_terms = N + 1` is the first index past which that factor
    // stays below `1/2` and the first omitted term is below `2^(−w−32)`. The estimate only picks
    // `N`; the tail bound below is exact.
    let u = {
        let (af, bf, mf) = (a.to_f64().value(), b.to_f64().value(), m.to_f64().value());
        (af * af + bf * bf) / (mf * mf)
    };
    let mut n = (2.0 * u) as usize + 4;
    let mut log2_fact = 0.0;
    for i in 1..=n {
        log2_fact += (i as f64).log2();
    }
    loop {
        let log2_term = n as f64 * u.log2() - log2_fact - (2.0 * n as f64 + 1.0).log2();
        if log2_term <= -(w as f64) - 32.0 {
            break;
        }
        n += 1;
        log2_fact += (n as f64).log2();
    }
    let n_terms = n;

    // S_N = Σ_{n=0}^{N} Gⁿ/(m^(2n)·n!(2n+1)) is the exact rational Num/D over the common
    // denominator D = m^(2N)·N!(2N+1)!!. It is evaluated by Horner's rule from the top term:
    // with X_N = 1 and Xₙ₋₁ = 1 + G(2n−1)·Xₙ/fₙ for fₙ = m²·n·(2n+1), S_N = X₀ where
    //   Qₙ₋₁ = fₙ·Qₙ,   Pₙ₋₁ = fₙ·Qₙ + (2n−1)·G·Pₙ     from (P_N, Q_N) = (1, 1),
    // so that D = Q₀ and Num = P₀. Every step multiplies the growing integers by small ones
    // only; accumulating `Gⁿ` and `(2n−1)!!` alongside instead multiplies two large ones at
    // every step.
    let (mut num_r, mut num_i, mut den) = (IBig::ONE, IBig::ZERO, IBig::ONE);
    for n in (1..n_terms).rev() {
        let f = &m2 * n * (2 * n + 1);
        let (gr, gi) = (&gr * (2 * n - 1), &gi * (2 * n - 1));
        // (2n−1)·G·P
        let (prod_r, prod_i) = (&num_r * &gr - &num_i * &gi, &num_r * &gi + &num_i * &gr);
        num_r = &den * &f + prod_r;
        num_i = prod_i;
        den = &den * &f;
    }

    // The tail from the first omitted term `tₙ` (`n = n_terms`) is at most `|tₙ|/(1 − ρ)` with
    // `ρ = g(2n+1)/(m²(n+1)(2n+3))` — as exact rationals.
    let n = n_terms;
    let y = &m2 * (n + 1) * (2 * n + 3);
    let x = &y - &g * (2 * n + 1); // m²(n+1)(2n+3) − g(2n+1) > 0 ⟺ ρ < 1
    assert!(x.sign() == Sign::Positive, "the tail ratio must be below one");
    let mut fact = IBig::ONE;
    for i in 1..=n {
        fact *= i;
    }
    let tail = ratio(g.pow(n) * &y, m2.pow(n) * &fact * (2 * n + 1) * &x, w).hi;

    // |erf(z) − (2/√π)·z·S_N| ≤ (2/√π)·|z|·|R_N| with |z| ≤ (⌈√g⌉)/m
    let c = two_over_sqrt_pi(w);
    let up = FloatCtxt::<mode::Up>::new(w);
    let radius = ratio(IBig::from(g.sqrt()) + IBig::from(1u8), m.clone(), w).hi;
    let scaled = up.mul::<2>(tail.repr(), radius.repr()).unwrap().value();
    let err = up.mul::<2>(scaled.repr(), c.hi.repr()).unwrap().value();

    // z·S_N = ((a·Num_r − b·Num_i) + (a·Num_i + b·Num_r)·i)/(m·D)
    let (p, q) = (a * &num_r - b * &num_i, a * &num_i + b * &num_r);
    let den = repr(&den * m);
    let part = |num: &IBig| -> Enclosure {
        if num.is_zero() {
            return Enclosure {
                lo: Down::ZERO,
                hi: Up::ZERO,
            };
        }
        // c·num/(m·D) with c ∈ [c.lo, c.hi] and m·D > 0
        let negative = num.sign() == Sign::Negative;
        let (c_lo, c_hi) = (c.lo.repr(), c.hi.repr());
        let (low_edge, high_edge) = if negative { (c_hi, c_lo) } else { (c_lo, c_hi) };
        let num = repr(num.clone());
        let down = FloatCtxt::<mode::Down>::new(w);
        let low = down
            .div::<2>(down.mul::<2>(low_edge, &num).unwrap().value().repr(), &den)
            .unwrap()
            .value();
        let high = up
            .div::<2>(up.mul::<2>(high_edge, &num).unwrap().value().repr(), &den)
            .unwrap()
            .value();
        Enclosure {
            lo: down.sub::<2>(low.repr(), err.repr()).unwrap().value(),
            hi: up.add::<2>(high.repr(), err.repr()).unwrap().value(),
        }
    };
    (part(&p), part(&q))
}

/// Enclosures of `(erf, erfc, erfcx, erfi)` of `z = (a + bi)/m`: `erfcx` has none.
fn enclosures(a: &IBig, b: &IBig, m: &IBig, w: usize) -> [Option<(Enclosure, Enclosure)>; 4] {
    let erf = erf_enclosure(a, b, m, w);
    // erfi(z) = −i·erf(iz) with iz = (−b + ai)/m: the real part of erfi is the imaginary part
    // of erf(iz), its imaginary part the negated real part
    let (rot_re, rot_im) = erf_enclosure(&(-b), a, m, w);
    [
        Some(erf.clone()),
        Some((one_minus(&erf.0, w), neg(&erf.1))),
        None,
        Some((rot_im, neg(&rot_re))),
    ]
}

/// An enclosure moved to base `B` at `digits` digits: the bounds keep their directed modes, so
/// the conversion rounds outward and the new enclosure still contains the value.
fn to_base<const B: Word>(
    e: &Enclosure,
    digits: usize,
) -> (FBig<mode::Down, B>, FBig<mode::Up, B>) {
    (
        e.lo.clone().with_base_and_precision::<B>(digits).value(),
        e.hi.clone().with_base_and_precision::<B>(digits).value(),
    )
}

/// The `p`-digit rounding in mode `R` of the enclosed value, if the enclosure is tight enough to
/// decide it: rounding is monotone, so `R(lo) = R(hi)` pins `R(v)` down.
fn certified<R: Round, const B: Word>(
    e: &(FBig<mode::Down, B>, FBig<mode::Up, B>),
    p: usize,
) -> Option<FBig<R, B>> {
    let lo = e.0.clone().with_rounding::<R>().with_precision(p).value();
    let hi = e.1.clone().with_rounding::<R>().with_precision(p).value();
    (lo <= hi && hi <= lo).then_some(lo)
}

/// Check the four functions of `(a + bi)·B^(−k)` against their enclosures in all six modes,
/// returning the number of `(function, mode)` pairs the enclosures were tight enough to decide.
fn check_all_modes<const B: Word>(
    enclosures: &[Option<(Enclosure, Enclosure)>; 4],
    a: &IBig,
    b: &IBig,
    k: usize,
    p: usize,
    digits: usize,
) -> Result<usize, TestCaseError> {
    let in_base: Vec<_> = enclosures
        .iter()
        .map(|e| {
            e.as_ref()
                .map(|(re, im)| (to_base::<B>(re, digits), to_base::<B>(im, digits)))
        })
        .collect();
    let mut decided = 0;
    macro_rules! all {
        ($mode:ty) => {{
            let ctx = Context::<$mode>::new(p);
            let fctx = FloatCtxt::<$mode>::new(p);
            let part = |n: &IBig| FBig::<$mode, B>::from_repr(Repr::<B>::new(n.clone(), -(k as isize)), fctx);
            let z = CBig::<$mode, B>::from_parts(part(a), part(b));
            macro_rules! one {
                ($name:literal, $f:ident, $i:expr) => {
                    if let Some(e) = &in_base[$i] {
                        if let (Some(want_re), Some(want_im)) = (
                            certified::<$mode, B>(&e.0, p),
                            certified::<$mode, B>(&e.1, p),
                        ) {
                            decided += 1;
                            let got = ctx.$f::<B>(&z, None).unwrap().value();
                            prop_assert!(
                                *got.re() == *want_re.repr() && *got.im() == *want_im.repr(),
                                "{}::{}({z:?}) at p = {p}: got {got:?}, certified {want_re:?} + {want_im:?}i",
                                stringify!($mode),
                                $name
                            );
                        }
                    }
                };
            }
            one!("erf", erf, 0);
            one!("erfc", erfc, 1);
            one!("erfcx", erfcx, 2);
            one!("erfi", erfi, 3);
        }};
    }
    all!(mode::HalfEven);
    all!(mode::HalfAway);
    all!(mode::Zero);
    all!(mode::Down);
    all!(mode::Up);
    all!(mode::Away);
    Ok(decided)
}

/// Run the oracle on `z = (a + bi)·B^(−k)` and check `z` in every mode.
fn oracle_case<const B: Word>(a: i64, b: i64, k: usize, p: usize) -> Result<(), TestCaseError> {
    // The oracle works in binary: 64 bits beyond the `p` digits of base `B`, *and* beyond the
    // cancellation of the complement. The terms of the series cancel exactly (plain integers),
    // but `erfc(z) = 1 − erf(z)` is evaluated as a difference: `erfc` is as small as
    // `e^(−|z|²)`, so an absolute error of `2^(−w)` in `erf` leaves `erfc` the relative error
    // `2^(−w)·e^|z|²`. The conversion back to base `B` keeps that resolution.
    let u = (a as f64 * a as f64 + b as f64 * b as f64) / (B as f64).powi(2 * k as i32);
    let w = (p as f64 * (B as f64).log2()) as usize + (1.5 * u) as usize + 96;
    let digits = (w as f64 / (B as f64).log2()).ceil() as usize + 16;
    let (ia, ib, m) = (IBig::from(a), IBig::from(b), IBig::from(B).pow(k));
    let decided = check_all_modes::<B>(&enclosures(&ia, &ib, &m, w), &ia, &ib, k, p, digits)?;
    // The margin leaves less than a `2^-70` chance per value of an undecidable rounding; none
    // occurs with the inputs drawn here, so an oracle looser than intended cannot slip through
    // unnoticed.
    prop_assert_eq!(decided, 18);
    Ok(())
}

/// `z = (a + bi)·B^(−k)` over both bases, with `|a|, |b| ≤ 12·Bᵏ` in binary (so `|z| ≤ 17`) but
/// only `6·Bᵏ` in decimal (so `|z| ≤ 8.5`): the cost of an evaluation grows with `|z|²` — its
/// power series cancels `e^|z|²` — and decimal arithmetic multiplies that by about six. The
/// fixed-point suites sweep the larger regimes in both bases.
///
/// With words narrower than 64 bits an operation costs an order of magnitude more again, and
/// the sampling stays binary: base 10 is covered at every word width by the fixed-point suites.
fn gaussian(k_max: usize) -> impl Strategy<Value = (i64, i64, usize, usize)> {
    let bases: Vec<u64> = if Word::BITS == 64 {
        vec![2, 10]
    } else {
        vec![2]
    };
    (prop::sample::select(bases), 1..=k_max).prop_flat_map(move |(base, k)| {
        let reach = if base == 10 { 6 } else { 12 };
        let bound = reach * base.pow(k as u32) as i64;
        (-bound..=bound, -bound..=bound).prop_map(move |(a, b)| (a, b, base as usize, k))
    })
}

proptest! {
    #![proptest_config(ProptestConfig { cases: 64, ..Default::default() })]

    /// The series oracle decides `erf`, `erfc` and `erfi` in every mode.
    #[test]
    fn maclaurin_oracle(
        (a, b, base, k) in gaussian(5),
        p in prop_oneof![Just(16usize), Just(24), Just(40)],
    ) {
        prop_assume!(a != 0 || b != 0);
        // decimal arithmetic is slow in a debug build; the 40-digit level stays binary
        prop_assume!(base == 2 || p < 40);
        if base == 2 {
            oracle_case::<2>(a, b, k, p)?;
        } else {
            oracle_case::<10>(a, b, k, p)?;
        }
    }
}

/// Saturated points, where a directed mode's answer hangs on a residual as small as `e^(−72)`,
/// and one where the complement's own rounding needs the oracle to resolve a `2^(−62)` residual:
/// the oracle decides all of them.
#[test]
fn oracle_decides_saturated_points() {
    oracle_case::<10>(0, -85, 1, 16).unwrap();
    oracle_case::<2>(12, 1, 0, 20).unwrap();
    oracle_case::<2>(0, 12, 0, 20).unwrap();
    oracle_case::<2>(-12, -1, 0, 24).unwrap();
    oracle_case::<2>(13, 0, 1, 40).unwrap();
}

const P: usize = 40;

type H = CBig<mode::HalfEven, 2>;

/// `z = (a + bi)/16` with `|a|, |b| ≤ bound`, at precision `P`.
fn grid(bound: i64) -> impl Strategy<Value = H> {
    let fctx = FloatCtxt::<mode::HalfEven>::new(P);
    (-bound..=bound, -bound..=bound).prop_map(move |(a, b)| {
        let part =
            |n: i64| FBig::<mode::HalfEven, 2>::from_repr(Repr::new(IBig::from(n), -4), fctx);
        CBig::<mode::HalfEven, 2>::from_parts(part(a), part(b))
    })
}

/// `1` at precision `P`.
fn one() -> H {
    CBig::<mode::HalfEven, 2>::from_parts(
        FBig::<mode::HalfEven, 2>::ONE.with_precision(P).value(),
        FBig::<mode::HalfEven, 2>::ZERO.with_precision(P).value(),
    )
}

proptest! {
    #![proptest_config(ProptestConfig { cases: 48, ..Default::default() })]

    /// `erf(z) + erfc(z) = 1` to within a few ulps (both sides are correctly rounded).
    #[test]
    fn complement(z in grid(240)) {
        let ctx = Context::<mode::HalfEven>::new(P);
        let erf = helpers::eval::<mode::HalfEven, 2>(0, &z);
        let erfc = helpers::eval::<mode::HalfEven, 2>(1, &z);
        let sum = ctx.add(&erf, &erfc).unwrap().value();
        let ulps = |r: &Repr<2>, k: usize| helpers::ulps::<mode::HalfEven, 2>(r, P, k);
        helpers::within(
            "erf + erfc, real part",
            sum.re(),
            one().re(),
            &(ulps(one().re(), 2) + ulps(erf.re(), 2) + ulps(erfc.re(), 2)),
        );
        helpers::within(
            "erf + erfc, imaginary part",
            sum.im(),
            one().im(),
            &(ulps(erf.im(), 4) + ulps(erfc.im(), 4)),
        );
    }

    /// `erfcx(z)·e^(−z²) = erfc(z)` to within a few ulps of every operand.
    #[test]
    fn scaled(z in grid(240)) {
        let ctx = Context::<mode::HalfEven>::new(P);
        let erfc = helpers::eval::<mode::HalfEven, 2>(1, &z);
        let erfcx = helpers::eval::<mode::HalfEven, 2>(2, &z);
        let z2 = ctx.mul(&z, &z).unwrap().value();
        let e = ctx.exp(&(-z2), None).unwrap().value();
        let scaled = ctx.mul(&erfcx, &e).unwrap().value();
        let ulps = |r: &Repr<2>, k: usize| helpers::ulps::<mode::HalfEven, 2>(r, P, k);
        for (part, got, want) in [
            ("real", scaled.re(), erfc.re()),
            ("imaginary", scaled.im(), erfc.im()),
        ] {
            let tol = &(ulps(got, 16) + ulps(want, 16))
                + &(ulps(erfcx.re(), 16) + ulps(erfcx.im(), 16))
                + &(ulps(e.re(), 16) + ulps(e.im(), 16));
            helpers::within(&format!("erfcx·e^(−z²), {part} part"), got, want, &tol);
        }
    }

    /// `erfi(z) = −i·erf(iz)`, exactly: the results are the same rounded parts, turned.
    #[test]
    fn rotation(z in grid(240)) {
        let fctx = FloatCtxt::<mode::HalfEven>::new(P);
        let iz = CBig::<mode::HalfEven, 2>::from_parts(
            FBig::<mode::HalfEven, 2>::from_repr(-z.im().clone(), fctx),
            FBig::<mode::HalfEven, 2>::from_repr(z.re().clone(), fctx),
        );
        let erfi = helpers::eval::<mode::HalfEven, 2>(3, &z);
        let erf = helpers::eval::<mode::HalfEven, 2>(0, &iz);
        prop_assert!(*erfi.re() == *erf.im(), "erfi(z).re vs erf(iz).im: {erfi:?} vs {erf:?}");
        let mirrored = (-helpers::val::<mode::HalfEven, 2>(erf.re())).into_repr();
        prop_assert!(
            *erfi.im() == mirrored,
            "erfi(z).im vs −erf(iz).re: {erfi:?} vs {erf:?}"
        );
    }

    /// `f(conj z) = conj f(z)`, exactly, for all four functions.
    #[test]
    fn conjugate_symmetry(z in grid(240)) {
        for fun in 0..4 {
            let f = helpers::eval::<mode::HalfEven, 2>(fun, &z);
            let fc = helpers::eval::<mode::HalfEven, 2>(fun, &z.conj());
            let mirrored = (-helpers::val::<mode::HalfEven, 2>(fc.im())).into_repr();
            prop_assert!(
                *f.re() == *fc.re() && *f.im() == mirrored,
                "{}: {f:?} vs conj {fc:?}",
                helpers::FUNCTIONS[fun]
            );
        }
    }

    /// Each result is the re-rounding of the same function at a higher precision.
    #[test]
    fn consistent_with_higher_precision(z in grid(240)) {
        let fctx = FloatCtxt::<mode::HalfEven>::new(P + 80);
        let hi = CBig::<mode::HalfEven, 2>::from_parts(
            FBig::<mode::HalfEven, 2>::from_repr(z.re().clone(), fctx),
            FBig::<mode::HalfEven, 2>::from_repr(z.im().clone(), fctx),
        );
        for fun in 0..4 {
            let got = helpers::eval::<mode::HalfEven, 2>(fun, &z);
            let (re, im) = helpers::eval::<mode::HalfEven, 2>(fun, &hi).into_parts();
            let (re, im) = (
                helpers::reround::<mode::HalfEven, 2>(&re, P),
                helpers::reround::<mode::HalfEven, 2>(&im, P),
            );
            prop_assert!(
                *got.re() == *re.repr() && *got.im() == *im.repr(),
                "{}: {got:?} vs {re:?} + {im:?}i",
                helpers::FUNCTIONS[fun]
            );
        }
    }
}
