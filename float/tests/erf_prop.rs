//! Property tests for the error functions against certified oracles.
//!
//! Both oracles are independent of the implementation's kernels and of any external reference.
//! The argument is a `B`-adic rational `x = m·B^(−k)`, exactly representable, so the value under
//! test is the one the oracle encloses:
//!
//! * **Maclaurin oracle** (`0 ≤ x ≤ 2`): `Σ(∓x²)ⁿ/(n!(2n+1))` is summed *exactly* over a common
//!   denominator, and the geometric tail bound is kept as an exact rational. The `2/√π` factor
//!   and the remaining algebra (`1 − erf`, `e^{x²}`) are evaluated outward with directed rounding
//!   at `p + 64` bits.
//! * **Continued-fraction oracle** (`2 ≤ x ≤ 8`): `x√π·erfcx(x)` is a continued fraction with
//!   positive elements, `1/(1 + v/(1 + 2v/(1 + 3v/(…))))` for `v = 1/(2x²)`, so its even and odd
//!   convergents bracket the value; for a rational `x` the convergents are ratios of integers.
//!
//! Either way the result is an enclosure `[lo, hi]` at the working precision. A case is asserted
//! only when both ends re-round to the same `p`-digit value under the mode under test — by
//! monotonicity of rounding that value is then the correctly rounded one, whatever the
//! implementation does.

use dashu_base::BitTest;
use dashu_float::{
    ops::Abs,
    round::{mode, Round},
    Context, FBig, Repr, Word,
};
use dashu_int::IBig;
use proptest::prelude::*;

type F = FBig<mode::HalfEven, 2>;
type Down = FBig<mode::Down, 2>;
type Up = FBig<mode::Up, 2>;

/// A rigorous enclosure `lo ≤ v ≤ hi` at the working precision. The arithmetic below is written
/// for nonnegative enclosures; `neg` is applied last, to the finished ones.
#[derive(Clone)]
struct Enclosure {
    lo: Down,
    hi: Up,
}

fn int(n: usize, w: usize) -> Enclosure {
    Enclosure {
        lo: Context::<mode::Down>::new(w)
            .convert_int::<2>(IBig::from(n))
            .value(),
        hi: Context::<mode::Up>::new(w)
            .convert_int::<2>(IBig::from(n))
            .value(),
    }
}

/// `num/den` for integers with `den > 0`, rounded outward.
fn ratio(num: IBig, den: IBig, w: usize) -> Enclosure {
    let (num, den) = (Repr::<2>::new(num, 0), Repr::<2>::new(den, 0));
    Enclosure {
        lo: Context::<mode::Down>::new(w)
            .div::<2>(&num, &den)
            .unwrap()
            .value(),
        hi: Context::<mode::Up>::new(w)
            .div::<2>(&num, &den)
            .unwrap()
            .value(),
    }
}

/// `a + b`.
fn add(a: &Enclosure, b: &Enclosure, w: usize) -> Enclosure {
    Enclosure {
        lo: Context::<mode::Down>::new(w)
            .add::<2>(a.lo.repr(), b.lo.repr())
            .unwrap()
            .value(),
        hi: Context::<mode::Up>::new(w)
            .add::<2>(a.hi.repr(), b.hi.repr())
            .unwrap()
            .value(),
    }
}

/// `n − a` for an integer `n ≥ a.hi`.
fn int_minus(n: usize, a: &Enclosure, w: usize) -> Enclosure {
    sub(&int(n, w), a, w)
}

/// `a − b` for `a.lo ≥ b.hi` (or `a` the upper and `b` the lower bound of one interval).
fn sub(a: &Enclosure, b: &Enclosure, w: usize) -> Enclosure {
    Enclosure {
        lo: Context::<mode::Down>::new(w)
            .sub::<2>(a.lo.repr(), b.hi.repr())
            .unwrap()
            .value(),
        hi: Context::<mode::Up>::new(w)
            .sub::<2>(a.hi.repr(), b.lo.repr())
            .unwrap()
            .value(),
    }
}

/// `a·b`.
fn mul(a: &Enclosure, b: &Enclosure, w: usize) -> Enclosure {
    Enclosure {
        lo: Context::<mode::Down>::new(w)
            .mul::<2>(a.lo.repr(), b.lo.repr())
            .unwrap()
            .value(),
        hi: Context::<mode::Up>::new(w)
            .mul::<2>(a.hi.repr(), b.hi.repr())
            .unwrap()
            .value(),
    }
}

/// `a/b` for `b.lo > 0`.
fn div(a: &Enclosure, b: &Enclosure, w: usize) -> Enclosure {
    Enclosure {
        lo: Context::<mode::Down>::new(w)
            .div::<2>(a.lo.repr(), b.hi.repr())
            .unwrap()
            .value(),
        hi: Context::<mode::Up>::new(w)
            .div::<2>(a.hi.repr(), b.lo.repr())
            .unwrap()
            .value(),
    }
}

/// `e^a` (monotone, so any interval works).
fn exp(a: &Enclosure, w: usize) -> Enclosure {
    Enclosure {
        lo: Context::<mode::Down>::new(w)
            .exp::<2>(a.lo.repr(), None)
            .unwrap()
            .value(),
        hi: Context::<mode::Up>::new(w)
            .exp::<2>(a.hi.repr(), None)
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

/// `(√π, 2/√π)` as enclosures, from the directed roundings of π.
fn error_constants(w: usize) -> (Enclosure, Enclosure) {
    let pi = Enclosure {
        lo: Context::<mode::Down>::new(w).pi::<2>(None).value(),
        hi: Context::<mode::Up>::new(w).pi::<2>(None).value(),
    };
    let sqrt_pi = Enclosure {
        lo: Context::<mode::Down>::new(w)
            .sqrt::<2>(pi.lo.repr())
            .unwrap()
            .value(),
        hi: Context::<mode::Up>::new(w)
            .sqrt::<2>(pi.hi.repr())
            .unwrap()
            .value(),
    };
    let two_over_sqrt_pi = div(&int(2, w), &sqrt_pi, w);
    (sqrt_pi, two_over_sqrt_pi)
}

/// `(x², e^{x²})` for `x = m·d^(−1) ≥ 0` with integers `m`, `d`.
fn square_exp(m: &IBig, d: &IBig, w: usize) -> (Enclosure, Enclosure) {
    let x2 = ratio(IBig::from(m.sqr()), IBig::from(d.sqr()), w);
    let e = exp(&x2, w);
    (x2, e)
}

/// `(erf, erfc, erfcx, erfi)` of `x = m·B^(−k) ∈ [0, 2]` by the Maclaurin oracle.
fn maclaurin<const B: Word>(m: usize, k: usize, w: usize) -> [Enclosure; 4] {
    // `K + 1` terms are summed; at `x = 2` the first omitted term is ≈ 2^-310, far below the
    // working precision.
    const K: usize = 96;
    let n = K + 1;
    let (m, d) = (IBig::from(m), IBig::from(B).pow(k));
    let (m2, d2) = (IBig::from(m.sqr()), IBig::from(d.sqr()));

    // Common denominator D = d^(2K)·K!·(2K+1)!!; the i-th term over it is
    //   (±m²)^i·d^(2(K−i))·(K!/i!)·((2K+1)!!/(2i+1)).
    let (mut fact, mut dbl_fact) = (IBig::ONE, IBig::ONE);
    for i in 1..=K {
        fact *= i;
        dbl_fact *= 2 * i + 1;
    }
    let big_d = d2.pow(K) * &fact * &dbl_fact;
    let (mut even, mut odd) = (IBig::ZERO, IBig::ZERO);
    let (mut pow_m2, mut pow_d2, mut ki) = (IBig::ONE, d2.pow(K), fact.clone());
    for i in 0..=K {
        let term = &pow_m2 * &pow_d2 * &ki * (&dbl_fact / (2 * i + 1));
        if i % 2 == 0 {
            even += &term;
        } else {
            odd += &term;
        }
        pow_m2 = &pow_m2 * &m2;
        if i < K {
            pow_d2 = &pow_d2 / &d2;
            ki = &ki / (i + 1);
        }
    }

    // The tail from the first omitted term t_N: the term ratio decreases, so the tail is at most
    // |t_N|/(1 − r_N) with r_N = x²(2N+1)/((N+1)(2N+3)) — as exact rationals tn/td.
    let tn = &m2.pow(n) * ((n + 1) * (2 * n + 3)) * &d2;
    let td = d2.pow(n)
        * (&fact * n)
        * (2 * n + 1)
        * (IBig::from((n + 1) * (2 * n + 3)) * &d2 - &m2 * (2 * n + 1));
    // x·(S ± tail) = m·(sum·td ± tn·D)/(d·D·td)
    let common = &d * &big_d * &td;
    let center = |sum: &IBig| &m * &(sum * &td);
    let spread = &m * &tn * &big_d;
    let scaled = |sum: &IBig| Enclosure {
        lo: ratio(&center(sum) - &spread, common.clone(), w).lo,
        hi: ratio(&center(sum) + &spread, common.clone(), w).hi,
    };
    let (_, c) = error_constants(w);
    let erf = mul(&scaled(&(&even - &odd)), &c, w);
    let erfi = mul(&scaled(&(&even + &odd)), &c, w);
    let erfc = int_minus(1, &erf, w);
    let (_, e) = square_exp(&m, &d, w);
    let erfcx = mul(&e, &erfc, w);
    [erf, erfc, erfcx, erfi]
}

/// `(erf, erfc, erfcx)` of `x = m·B^(−k) ∈ [2, 8]` by the continued-fraction oracle.
fn continued_fraction<const B: Word>(m: usize, k: usize, w: usize) -> [Enclosure; 3] {
    // S = x√π·erfcx(x) = 1/(1 + v/(1 + 2v/(1 + 3v/(…)))) with v = p/q, p = B^(2k), q = 2m².
    // Clearing the denominators turns the convergent recurrence into integer arithmetic:
    // Pₙ = q·Pₙ₋₁ + (n−1)·pq·Pₙ₋₂ for P ∈ {A, B}, from (A₋₁, A₀, A₁; B₋₁, B₀, B₁) =
    // (1, 0, q; 0, 1, q), and Cₙ = Aₙ/Bₙ. The elements are positive, so C₂ⱼ ≤ S ≤ C₂ⱼ₊₁.
    let m0 = m;
    let m = IBig::from(m);
    let (p, q) = (IBig::from(B).pow(2 * k), IBig::from(m.sqr()) * 2u8);
    let c = &p * &q;
    let (mut am1, mut a0) = (IBig::ONE, IBig::ZERO);
    let (mut bm1, mut b0) = (IBig::ZERO, IBig::ONE);
    // When to stop: the bracket Cₙ₋₁ ≤ S ≤ Cₙ has the relative width
    // (a₁·…·aₙ)/(Aₙ·Bₙ₋₁) — the continuant identity BₙAₙ₋₁ − Bₙ₋₁Aₙ = ±a₁·…·aₙ over Cₙ ≈ Aₙ/Bₙ
    // — with a₁ = q and aₖ = (k−1)·pq. Its log₂ is tracked in floating point (p and q are small
    // integers, so their logs are exact to double precision) against the bit lengths of Aₙ and
    // Bₙ₋₁, an over-estimate to within a few bits, which keeps the loop in integer arithmetic.
    let (log2_p, log2_q) =
        ((B as f64).powi(2 * k as i32).log2(), (2.0 * (m0 as f64).powi(2)).log2());
    let mut log2_product = log2_q;
    for n in 1..=4000 {
        let (a, b) = if n == 1 {
            (q.clone(), q.clone())
        } else {
            (
                &q * &a0 + &(IBig::from(n - 1) * &c) * &am1,
                &q * &b0 + &(IBig::from(n - 1) * &c) * &bm1,
            )
        };
        (am1, a0, bm1, b0) = (a0, a, b0, b);
        // Cₙ₋₁ (even) bounds S from below and Cₙ (odd) from above; x = 2 converges slowest, at
        // about 0.2 bits per level, which 4000 levels cover for the precisions used here.
        if n % 2 == 1 {
            let log2_width = log2_product + 2.0 - (a0.bit_len() + bm1.bit_len()) as f64;
            if log2_width < -(w as f64) - 12.0 {
                break;
            }
            // the next pair of elements is n·pq and (n+1)·pq
            log2_product += 2.0 * (log2_p + log2_q) + (n as f64).log2() + ((n + 1) as f64).log2();
        }
    }
    let s = Enclosure {
        lo: ratio(am1, bm1, w).lo,
        hi: ratio(a0, b0, w).hi,
    };
    let (sqrt_pi, _) = error_constants(w);
    let (x2, _) = square_exp(&m, &IBig::from(B).pow(k), w);
    // erfcx = S/(x√π), erfc = e^{−x²}·erfcx, erf = 1 − erfc
    let erfcx = mul(&s, &div(&ratio(IBig::from(B).pow(k), m.clone(), w), &sqrt_pi, w), w);
    let erfc = mul(&exp(&neg(&x2), w), &erfcx, w);
    let erf = int_minus(1, &erfc, w);
    [erf, erfc, erfcx]
}

/// The enclosures of `(erf, erfc, erfcx, erfi)` at `−x` from those at `x ≥ 0`:
/// `erf` and `erfi` are odd, `erfc(−x) = 2 − erfc(x)`, `erfcx(−x) = 2e^{x²} − erfcx(x)`.
fn reflect(pos: [Option<Enclosure>; 4], e: &Enclosure, w: usize) -> [Option<Enclosure>; 4] {
    let two_e = add(e, e, w);
    [
        pos[0].as_ref().map(neg),
        pos[1].as_ref().map(|erfc| int_minus(2, erfc, w)),
        pos[2].as_ref().map(|erfcx| sub(&two_e, erfcx, w)),
        pos[3].as_ref().map(neg),
    ]
}

/// Whether two values are numerically equal (sign included).
fn same<R1: Round, R2: Round, const B: Word>(a: &FBig<R1, B>, b: &FBig<R2, B>) -> bool {
    a.repr().sign() == b.repr().sign() && a <= b && b <= a
}

/// An enclosure moved to base `B` at `p + 16` digits: the bounds keep their directed modes, so
/// the conversion rounds outward and the new enclosure still contains the value.
fn to_base<const B: Word>(e: &Enclosure, p: usize) -> (FBig<mode::Down, B>, FBig<mode::Up, B>) {
    let digits = p + 16;
    (
        e.lo.clone().with_base_and_precision::<B>(digits).value(),
        e.hi.clone().with_base_and_precision::<B>(digits).value(),
    )
}

/// The `p`-digit rounding of the enclosed value under `R`, if the enclosure is tight enough to
/// decide it: rounding is monotone, so `R(lo) = R(hi)` pins `R(v)` down.
fn certified<R: Round, const B: Word>(
    e: &(FBig<mode::Down, B>, FBig<mode::Up, B>),
    p: usize,
) -> Option<FBig<R, B>> {
    let (lo, hi) = (
        e.0.clone().with_rounding::<R>().with_precision(p).value(),
        e.1.clone().with_rounding::<R>().with_precision(p).value(),
    );
    (lo <= hi && hi <= lo).then_some(lo)
}

/// Check the four functions at `x` against their enclosures in all six modes, returning the
/// number of checks the enclosures were tight enough to decide.
fn check_all_modes<const B: Word>(
    enclosures: &[Option<Enclosure>; 4],
    x: &Repr<B>,
    p: usize,
) -> Result<usize, TestCaseError> {
    let in_base: Vec<_> = enclosures
        .iter()
        .map(|e| e.as_ref().map(|e| to_base::<B>(e, p)))
        .collect();
    let mut decided = 0;
    macro_rules! one {
        ($ctx:expr, $mode:ty, $name:literal, $f:ident, $i:expr) => {
            if let Some(e) = &in_base[$i] {
                if let Some(want) = certified::<$mode, B>(e, p) {
                    decided += 1;
                    let got = $ctx.$f::<B>(x, None).unwrap().value();
                    prop_assert!(
                        same(&got, &want),
                        "{}::{}({x:?}) at p={p}: got {:?}, certified {:?}",
                        stringify!($mode),
                        $name,
                        got,
                        want
                    );
                }
            }
        };
    }
    macro_rules! all {
        ($mode:ty) => {{
            let ctx = Context::<$mode>::new(p);
            one!(ctx, $mode, "erf", erf, 0);
            one!(ctx, $mode, "erfc", erfc, 1);
            one!(ctx, $mode, "erfcx", erfcx, 2);
            one!(ctx, $mode, "erfi", erfi, 3);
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

fn maclaurin_enclose<const B: Word>(m: usize, k: usize, w: usize) -> [Option<Enclosure>; 4] {
    maclaurin::<B>(m, k, w).map(Some)
}

fn continued_fraction_enclose<const B: Word>(
    m: usize,
    k: usize,
    w: usize,
) -> [Option<Enclosure>; 4] {
    let [erf, erfc, erfcx] = continued_fraction::<B>(m, k, w);
    [Some(erf), Some(erfc), Some(erfcx), None]
}

/// Run the oracle `enclose` on `|x|` and check `x` in every mode.
fn oracle_case<const B: Word>(
    enclose: fn(usize, usize, usize) -> [Option<Enclosure>; 4],
    expected_decisions: usize,
    m: usize,
    k: usize,
    negative: bool,
    p: usize,
) -> Result<(), TestCaseError> {
    // The oracle works in binary: 64 bits beyond the `p` digits of base `B`, and beyond
    // `1/erfc(x)` too — `erf = 1 − erfc` must not collapse onto `1` before the working precision
    // resolves it.
    let x2 = (m as f64).powi(2) / (B as f64).powi(2 * k as i32);
    let w = ((p as f32 * (B as f32).log2()) as usize + 64).max((1.5 * x2) as usize + 32);
    let pos = enclose(m, k, w);
    let (_, e) = square_exp(&IBig::from(m), &IBig::from(B).pow(k), w);
    let enclosures = if negative { reflect(pos, &e, w) } else { pos };
    let significand = if negative {
        -IBig::from(m)
    } else {
        IBig::from(m)
    };
    let decided =
        check_all_modes::<B>(&enclosures, &Repr::<B>::new(significand, -(k as isize)), p)?;
    // 64 bits of margin leave a `2^-59` chance per value of an undecidable rounding; none occurs
    // with the inputs drawn here, so an oracle looser than intended cannot slip through unnoticed.
    prop_assert_eq!(decided, expected_decisions);
    Ok(())
}

/// `x = ±m·B^(−k)` with `lo·Bᵏ ≤ m ≤ hi·Bᵏ`, over both bases — binary only where words are
/// narrower than 64 bits: decimal arithmetic costs an order of magnitude more per operation
/// there, and the fixed-point suites cover base 10 at every word width.
fn rational(
    lo: usize,
    hi: usize,
    k_max: usize,
) -> impl Strategy<Value = (usize, (usize, usize, bool))> {
    let bases: Vec<usize> = if Word::BITS == 64 {
        vec![2, 10]
    } else {
        vec![2]
    };
    (prop::sample::select(bases), 0..=k_max, any::<bool>()).prop_flat_map(
        move |(b, k, negative)| {
            let unit = b.pow(k as u32);
            (lo * unit..=hi * unit, Just((b, k, negative)))
        },
    )
}

proptest! {
    #![proptest_config(ProptestConfig { cases: 48, ..Default::default() })]

    /// `0 < |x| ≤ 2`: the Maclaurin oracle decides all four functions in every mode.
    #[test]
    fn maclaurin_oracle(
        (m, (b, k, negative)) in rational(1, 2, 6),
        p in prop_oneof![Just(20usize), Just(50), Just(100)],
    ) {
        // decimal arithmetic is slow in a debug build; the 100-digit level stays binary
        prop_assume!(b == 2 || p < 100);
        if b == 2 {
            oracle_case::<2>(maclaurin_enclose::<2>, 24, m, k, negative, p)?;
        } else {
            oracle_case::<10>(maclaurin_enclose::<10>, 24, m, k, negative, p)?;
        }
    }

    /// `2 ≤ |x| ≤ 8`: the continued-fraction oracle decides erf, erfc and erfcx in every mode.
    #[test]
    fn continued_fraction_oracle(
        (m, (b, k, negative)) in rational(2, 8, 3),
        p in prop_oneof![Just(20usize), Just(50)],
    ) {
        if b == 2 {
            oracle_case::<2>(continued_fraction_enclose::<2>, 18, m, k, negative, p)?;
        } else {
            oracle_case::<10>(continued_fraction_enclose::<10>, 18, m, k, negative, p)?;
        }
    }
}

const P: usize = 50;

/// `2^(-P + slack)` — a tolerance in ulp at precision `P` (base 2).
fn tol(slack: isize) -> F {
    F::from_parts(IBig::ONE, -(P as isize) + slack)
}

/// Random binary value at precision `P`: `m·2^-6` for `m in [min, max]`.
fn x_in(min: i64, max: i64) -> impl Strategy<Value = F> {
    (min..=max).prop_map(|m| F::from_parts(IBig::from(m), -6).with_precision(P).value())
}

proptest! {
    #![proptest_config(ProptestConfig { cases: 64, ..Default::default() })]

    /// erf(x) + erfc(x) = 1 to within one ulp of 1 (both sides are correctly rounded).
    #[test]
    fn complement(x in x_in(-1200, 1200)) {
        let wide = Context::<mode::HalfEven>::new(60);
        let sum = wide.add::<2>(x.erf().repr(), x.erfc().repr()).unwrap().value();
        let one = F::ONE.with_precision(60).value();
        prop_assert!((sum - one).abs() < tol(1));
    }

    /// erfcx(x)·e^{−x²} = erfc(x) to within a few ulps, on both sides of zero.
    #[test]
    fn scaled(x in x_in(-640, 640)) {
        let wide = Context::<mode::HalfEven>::new(60);
        let neg_x = -x.clone();
        let neg_x2 = wide.mul::<2>(neg_x.repr(), x.repr()).unwrap().value();
        let e = wide.exp::<2>(neg_x2.repr(), None).unwrap().value();
        let prod = wide.mul::<2>(x.erfcx().repr(), e.repr()).unwrap().value();
        let erfc = x.erfc();
        let resid = wide.sub::<2>(prod.repr(), erfc.repr()).unwrap().value().abs();
        let limit = wide
            .mul::<2>(erfc.repr(), &Repr::<2>::new(IBig::ONE, -47))
            .unwrap()
            .value();
        prop_assert!(resid < limit, "resid = {resid}, erfc(x) = {erfc}");
    }

    /// The two sides of the odd functions are exact mirrors: `f(−x)` under a mode is the
    /// negation of `f(x)` under the mode that rounds the magnitude the same way. (`|x| < 10`
    /// stays below the saturation cutoff at `P` bits.)
    #[test]
    fn odd_functions_mirror(x in x_in(-600, 600)) {
        macro_rules! check {
            ($pos:ty, $neg:ty) => {{
                let pos = x.clone().with_rounding::<$pos>();
                let neg = (-x.clone()).with_rounding::<$neg>();
                prop_assert!(same(&pos.erf(), &(-neg.clone().erf())), "{} erf", stringify!($pos));
                prop_assert!(same(&pos.erfi(), &(-neg.erfi())), "{} erfi", stringify!($pos));
            }};
        }
        check!(mode::Zero, mode::Zero);
        check!(mode::Away, mode::Away);
        check!(mode::Up, mode::Down);
        check!(mode::Down, mode::Up);
        check!(mode::HalfEven, mode::HalfEven);
        check!(mode::HalfAway, mode::HalfAway);
    }
}
