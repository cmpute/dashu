//! Complex error functions — `erf`, `erfc`, `erfcx` and `erfi` of a [`CBig`]:
//!
//! | function | definition | note |
//! |---|---|---|
//! | `erf(z)` | `(2/√π)·∫₀ᶻ e^{−t²}dt` | entire, odd |
//! | `erfc(z)` | `1 − erf(z)` | entire |
//! | `erfcx(z)` | `e^{z²}·erfc(z)` | *scaled* complementary, entire |
//! | `erfi(z)` | `−i·erf(iz)` | imaginary error function, entire, odd |
//!
//! Each is evaluated through the Ziv loop with mechanically tracked ball radii, so the results
//! are correctly rounded in every mode. The symmetries do the first step of the work: `erfi` is
//! the rotation `−i·erf(iz)`, a point in the left half-plane is reflected
//! (`erf(−z) = −erf(z)`, `erfc(−z) = 2 − erfc(z)`, `erfcx(−z) = 2e^{z²} − erfcx(z)`), and the
//! axes are delegated to `dashu-float`'s real kernels, which are correctly rounded and give the
//! axis results their exact zeros — all but `erfcx` on the imaginary axis, which is split into
//! two real evaluations of its own (see `erfcx_imag_axis`). What remains is the open right
//! half-plane.
//!
//! A symmetry is always applied to the *ball*, inside the loop, never to the rounded result: a
//! sign flip or a quarter turn of an already rounded value would round the affected part in the
//! mirrored direction under `Up`/`Down`. Where the loop cannot be entered at all — the result
//! saturates onto an integer (`erf(12 + i) = 1 − 10⁻⁶² + …`) — the integer is placed by a verdict
//! of the rounding mode on the sign of the residual, which is read off the complementary
//! function.
//!
//! # Kernels
//!
//! The anti-diagonals `Re(z²) = 0` (`arg z = ±π/4`) split that half-plane into a sector about
//! the real axis and one about the imaginary axis; they are where both asymptotic series below
//! change character, so a kernel is only used on the side its remainder bound was proven for.
//! * **Power series** (always valid): `erf(z) = (2/√π)·z·T`, `T = Σ(−z²)ⁿ/(n!(2n+1))`, with a
//!   geometric tail bound. Its terms reach `e^{|z|²}` while `erf` and `erfc` keep a moderate
//!   size, so it runs at an elevated precision that budgets the cancellation.
//! * **Asymptotic series** `U(y) = Σ(½)ₖyᵏ = 1 + ½y + ¾y² + …`, truncated at or before the least
//!   term (about `2^(−1.44·|z|²)`):
//!   `z√π·erfcx(z) ≈ U(−1/z²)` in the real-axis sector, where the remainder never exceeds the
//!   first omitted term, and `z√π·e^{−z²}·erfi(z) ≈ U(1/z²)` for the quarter-turned argument in
//!   the imaginary-axis sector, with the Poisson-tail remainder bound derived on the kernel.
//!
//! # Out of reach
//!
//! The power series is the fallback wherever neither asymptotic series applies, at a working
//! precision raised by its cancellation budget — at most 32 768 bits, roughly
//! enough for `|Re z| ≤ 106`. Past that, a point the asymptotic series cannot resolve either is
//! reported as [`FpError::Indeterminate`]. With `ν = (Im z)² − (Re z)²` and `c = |z|²/ν` the
//! imaginary-axis series delivers about `1.2·ν − log₂ c` bits, so at the usual precisions those
//! are the wedges around the diagonals `Re z = ±Im z`, narrowing as the precision grows:
//! `erf(200 + 200.3i)` at 200 bits is beyond reach, `erf(200 + 200.5i)` is not.
//!
//! ```
//! # use core::str::FromStr;
//! # use dashu_base::ParseError;
//! # use dashu_cmplx::CBig;
//! # use dashu_float::{DBig, round::mode::HalfAway};
//! # type C = CBig<HalfAway, 10>;
//! let z = C::from_parts(DBig::from_str("0.5000000")?, DBig::from_str("0.2500000")?);
//! assert_eq!(
//!     z.erf(),
//!     C::from_parts(DBig::from_str("0.54868936")?, DBig::from_str("0.22199095")?)
//! );
//! # Ok::<(), ParseError>(())
//! ```

use crate::ball::CBall;
use crate::cbig::CBig;
use crate::repr::{combine_parts, exact, reborrow_cache, riemann, CfpResult, Context};
use dashu_base::{Approximation, EstimatedLog2, Sign};
use dashu_float::round::{mode, ErrorBounds, Rounded, Rounding};
use dashu_float::{ulp_mag, Ball, ConstCache, Context as FloatCtxt, FBig, FpError, Mag, Repr};
use dashu_int::{IBig, Word};

/// Guard digits (base-B) for the error functions: the constants, the final `1 − erfc`, the
/// exponential and the series tail each cost a few work-ulps.
const ERF_GUARD: usize = 16;

/// The largest cancellation budget, in bits, the power series is run with. Past it the argument
/// sits in the wedge around an anti-diagonal at a magnitude where neither asymptotic series
/// applies, and the series would need an infeasible working precision: the functions report
/// [`FpError::Indeterminate`] for such arguments instead.
const MAX_SERIES_EXTRA_BITS: usize = 1 << 15;

/// `ln 2` at `f64` precision (the gate arithmetic is carried out in `f64`).
const LN_2: f64 = core::f64::consts::LN_2;

// ========================================================================
// Kernels — balls at the precision passed in, no rounding mode involved
// ========================================================================

/// The exact integer `k` as a ball.
fn int_ball<const B: Word>(k: u64) -> Ball<B> {
    Ball::exact(Repr::<B>::new(IBig::from(k), 0))
}

/// The exact integer `k` as a magnitude bound.
fn mag_int<const B: Word>(k: u64) -> Mag {
    Mag::from_repr(&Repr::<B>::new(IBig::from(k), 0))
}

/// The exact integer `k` as a magnitude bound from below — for the denominator of a ratio,
/// where an upper bound would shrink the quotient.
fn mag_int_lower<const B: Word>(k: u64) -> Mag {
    Mag::from_repr_lower(&Repr::<B>::new(IBig::from(k), 0))
}

/// `B^e` as a magnitude bound.
fn mag_pow<const B: Word>(e: isize) -> Mag {
    Mag::from_repr(&Repr::<B>::new(IBig::ONE, e))
}

/// `(√π, 2/√π)` as balls at precision `prec`, as `dashu-float`'s `erf` builds them: an inexact π
/// is granted an 8-ulp radius rather than the single ulp its rounding flag suggests, since that
/// is the bound the cached value is guaranteed to hold.
fn error_constants<R: ErrorBounds, const B: Word>(
    prec: usize,
    fctx: &FloatCtxt<R>,
    mut cache: Option<&mut ConstCache>,
) -> Result<[Ball<B>; 2], FpError> {
    let sqrt_pi = match fctx.pi::<B>(reborrow_cache(&mut cache)) {
        Approximation::Exact(f) => Ball::exact(f.into_repr()).sqrt(prec)?,
        Approximation::Inexact(f, _) => {
            let rad = mag_int::<B>(8).mul(&ulp_mag::<B>(f.repr(), prec));
            Ball::with_error(f.into_repr(), rad).sqrt(prec)?
        }
    };
    let two_over_sqrt_pi = int_ball(2).div(&sqrt_pi, prec)?;
    Ok([sqrt_pi, two_over_sqrt_pi])
}

/// `e^{x}` as a ball: the real kernel on the midpoint, then the input fold
/// `|e^{x+θ} − e^{x}| ≤ ‖result‖·e^{θ}·θ`.
fn exp_ball<R: ErrorBounds, const B: Word>(
    x: &Ball<B>,
    prec: usize,
    fctx: &FloatCtxt<R>,
    mut cache: Option<&mut ConstCache>,
) -> Result<Ball<B>, FpError> {
    let mut e = Ball::from_rounded(
        fctx.exp::<B>(&x.mid, reborrow_cache(&mut cache))?
            .map(FBig::into_repr),
        prec,
    );
    if !x.rad.is_zero() {
        e.add_error(e.mag().mul(&x.rad.exp_upper()).mul(&x.rad));
    }
    Ok(e)
}

/// The sector of the plane a point lies in, split by the anti-diagonals `Re(z²) = 0`: about the
/// real axis (`Re(z²) ≥ 0`) or about the imaginary axis (`Re(z²) < 0`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Sector {
    Real,
    Imag,
}

/// The sector of the ball `z`, whose square is `z2`: `None` when a ball carrying a radius reaches
/// across an anti-diagonal (each asymptotic remainder needs the point on one side of it).
fn sector<const B: Word>(z: &CBall<B>, z2: &CBall<B>) -> Option<Sector> {
    if z.re.rad.is_zero() && z.im.rad.is_zero() {
        // An exact point is classified on its exact parts, so that a `z²` which merely *rounds*
        // onto the line is not taken for a straddling one.
        let unlim = FloatCtxt::<mode::HalfEven>::new(0);
        let sq = |v: &Repr<B>| FBig::<mode::HalfEven, B>::from_repr(v.clone(), unlim).sqr();
        let d = sq(&z.re.mid) - sq(&z.im.mid);
        return Some(if d.repr().sign() == Sign::Negative {
            Sector::Imag
        } else {
            Sector::Real
        });
    }
    let re = &z2.re;
    let from_line = Mag::from_repr_lower(&re.mid).sub_down(&re.rad);
    match re.mid.sign() {
        Sign::Positive if !from_line.is_zero() => Some(Sector::Real),
        Sign::Negative if !from_line.is_zero() => Some(Sector::Imag),
        _ => None,
    }
}

/// Whether the least term of an asymptotic series, about `2^(−1.44·|z|²)`, can possibly reach the
/// working precision — decided on a lower bound of `|z|²` built from lower bounds of the two
/// logarithms, so a borderline point is still attempted and merely fails inside the kernel.
fn asymptotic_may_reach<const B: Word>(z: &CBall<B>, prec: usize) -> bool {
    let sq = |v: &Repr<B>| square_lb(v.log2_bounds().0);
    1.44 * (sq(&z.re.mid) + sq(&z.im.mid)) >= prec as f64
}

/// An upper bound of `|c|` for a complex ball, tight to a work-ulp. (The 1-norm [`CBall::mag`]
/// is up to `√2` too large — harmless once, not when a series compounds it at every term.)
fn norm_ub<const B: Word>(c: &CBall<B>, prec: usize) -> Result<Mag, FpError> {
    let n = c.norm_sqr(prec)?.sqrt(prec)?;
    Ok(Mag::from_repr(&n.mid).add(&n.rad))
}

/// The 1-norm of the midpoints, ignoring the radii — the "size of the term" a series compares
/// to detect its least term.
fn mid_mag<const B: Word>(c: &CBall<B>) -> Mag {
    Mag::from_repr(&c.re.mid).add(&Mag::from_repr(&c.im.mid))
}

/// One step of a power series: the next term is `term·factor·numer/denom` for an exact integer
/// ratio and a ball `factor`. Returns the new term and its error *disk*.
///
/// The previous term's error is supplied as a bound `disk` on its Euclidean error and carried as
/// a disk: an error of magnitude at most `ρ`, multiplied by a complex number, keeps that
/// magnitude up to a factor `|factor|`. Propagating component boxes instead would scale the
/// radius by `(|Re factor| + |Im factor|)/|factor|` — up to `√2` — at every term, and the
/// error-function series run through thousands of them. The midpoint is fed in as exact, so the
/// radii the tracked product reports are this step's own rounding errors alone; folded into the
/// disk they are summed, `|Δre| + |Δim| ≥ √(|Δre|² + |Δim|²)`, never maximized — the larger
/// component alone would under-state a diagonal error by up to `√2`.
fn series_step<const B: Word>(
    term: &CBall<B>,
    factor: &CBall<B>,
    factor_mag: &Mag,
    numer: u64,
    denom: u64,
    disk: &Mag,
    prec: usize,
) -> Result<(CBall<B>, Mag), FpError> {
    let mid = CBall {
        re: Ball::exact(term.re.mid.clone()),
        im: Ball::exact(term.im.mid.clone()),
    };
    let fresh = mid
        .mul(factor, prec)?
        .mul_by_real(&int_ball(numer), prec)?
        .div_by_real(&int_ball(denom), prec)?;
    let carried = disk
        .mul(factor_mag)
        .mul(&mag_int::<B>(numer))
        .div(&mag_int_lower::<B>(denom));
    let CBall { re, im } = fresh;
    // The product's own rounding errors, component by component: their combination is the
    // hypotenuse, which the sum of the two bounds covers.
    let fresh = re.rad.add(&im.rad);
    let disk = carried.add(&fresh);
    Ok((
        CBall {
            re: Ball::with_error(re.mid, disk),
            im: Ball::with_error(im.mid, disk),
        },
        disk,
    ))
}

/// The partial sum of `U(y) = Σ(½)ₖyᵏ = 1 + ½y + ¾y² + …` that stops just before the first term
/// `t_N` with `2|t_N|` below a work-ulp of the sum, folding `|t_N|` as the error; `None` once the
/// terms start growing (the least term is past, and the bound can only grow from there). The
/// caller supplies the remainder bound, which must be at most `|t_N|`.
fn u_series<const B: Word>(y: &CBall<B>, prec: usize) -> Result<Option<CBall<B>>, FpError> {
    let one = CBall::exact(Repr::one(), Repr::zero());
    let y_mag = norm_ub(y, prec)?;
    let mut term = one.clone();
    let mut sum = one;
    let mut disk = Mag::ZERO;
    let mut k = 0u64;
    loop {
        let (next, carried) = series_step(&term, y, &y_mag, 2 * k + 1, 2, &disk, prec)?;
        // past the least term the bound can only grow
        if mid_mag(&next) > mid_mag(&term) {
            return Ok(None);
        }
        if next.mag().mul2() <= sum.ulp_mag(prec) {
            sum.add_error(next.mag());
            return Ok(Some(sum));
        }
        sum = sum.add(&next, prec)?;
        term = next;
        disk = carried;
        k += 1;
    }
}

/// Near-correct `G(v) = v√π·erfcx(v)` for a ball `v` in the closed right half-plane whose square
/// `v2` (the second argument) has `Re(v²) ≥ 0`, by the asymptotic series `U(−1/v²)`, or `None`
/// when its terms start growing before the working precision is reached.
///
/// # Remainder
/// For `Re(v) > 0` and `Re(v²) ≥ 0`, substituting `t² = v² + ρ` in `erfc` gives
/// `G(v) = ∫₀^∞ e^{−ρ}(1 + ρ/v²)^(−½) dρ`. The Taylor integral remainder of
/// `s ↦ (1 − s)^(−½)` at `s = −ρ/v²` is bounded by `(½)ₙ|s|ⁿ/n!` because
/// `|1 − us| = |1 + uρ/v²| ≥ 1`, and integrating that against `e^{−ρ}`
/// (`∫₀^∞ e^{−ρ}ρⁿdρ = n!`) gives **`|R_N| ≤ |t_N|`**: the remainder never exceeds the first
/// omitted term. This is the real kernel's bound, and no sector-dependent constant appears in
/// it. The same integral gives `|G(v)| ≤ 1`, hence `|erfcx(v)| ≤ 1/(|v|√π)` there.
///
/// `y` is built from `1/v²`, so an astronomically large `v` is never squared again.
fn g_asymptotic<const B: Word>(v2: &CBall<B>, prec: usize) -> Result<Option<CBall<B>>, FpError> {
    u_series(&v2.neg().inv(prec)?, prec)
}

/// Near-correct `F(v) = v√π·e^{−v²}·erfi(v)` for a ball whose square `v2` (the argument) has a
/// proven positive real part, by the asymptotic series `U(1/v²)`, or `None` when its remainder
/// bound cannot be brought below the working precision.
///
/// # Remainder
/// With `μ = v²`, the substitution `ρ = 1 − s²` in `erfi(v) = (2v/√π)∫₀¹e^{vs²}ds` gives
/// `F = μ∫₀¹e^{−μρ}(1 − ρ)^(−½)dρ`, while `tₖ = (½)ₖμ^(−k)` is `μ·(½)ₖ/k!` times the same
/// integrand integrated over `[0, ∞)` instead. The remainder is the difference of two positive
/// quantities. Write `ν = Re μ`, `c = |μ|/ν`, `r_N(ρ) = Σ_{k≥N}(½)ₖρᵏ/k!` (positive on `[0, 1]`)
/// and assume `2N + 1 ≤ ν`:
/// * `B_N = μΣ_{k<N}(½)ₖ/k!·∫₁^∞e^{−μρ}ρᵏdρ`, so `|B_N| ≤ c·Σ_{k<N}τₖQₖ` with `τₖ = (½)ₖν^(−k)`
///   and `Qₖ = e^{−ν}Σ_{j≤k}νʲ/j!` the lower Poisson tail. Comparing that tail with its largest
///   term, `Qₖ ≤ e^{−ν}νᵏ/k!·ν/(ν − k) ≤ 2e^{−ν}νᵏ/k!` for `k < N`, and `(½)ₖ/k! ≤ 1/√(πk)`
///   summing to `1 + 2√(N/π)`, gives `|B_N| ≤ 2e^{−ν}(1 + 2√(N/π)) ≤ 4(ν + 1)e^{−ν}`.
/// * `A_N = μ∫₀¹e^{−μρ}r_N(ρ)dρ`, so `|A_N| ≤ c·Σ_{k≥N}τₖ(1 − Qₖ)`. For `N ≤ k < ν` only
///   `1 − Qₖ ≤ 1` is used: `τ_{N+m}/τ_N ≤ 2^{−m}e^{m(m−1)/ν}`, whose sum over `m < ν − N` is
///   below 3.5. For `k ≥ ν` the upper tail `1 − Qₖ ≤ e^{−ν}ν^(k+1)/(k+1)!·(k+2)/(k+2 − ν)` and
///   `(½)ₖ/(k+1)! ≤ 1/(√π·k^(3/2))` bound the terms by `e^{−ν}/(√π·k^(3/2))·ν(k+2)/(k+2 − ν)`,
///   which sum to at most `2(ν + 1)²e^{−ν}`. So `|A_N| ≤ 4τ_N + 2(ν + 1)²e^{−ν}`.
///
/// Assembling, with `c·τ_N = c^(N+1)|t_N|`: **`|R_N| ≤ 4c^(N+1)|t_N| + 4c(ν + 1)²e^{−ν}` for
/// `2N + 1 ≤ ν`.**
///
/// Unlike the `erfcx` series this one has same-sign terms, and its least term does not bound the
/// remainder: the piece in `e^{−ν}` — the contribution that the algebraic expansion cannot
/// see — has to be carried explicitly. Both pieces shrink with `ν` alone, so near an
/// anti-diagonal (`ν` small, `c` large) the kernel gives up and the power series takes over.
fn f_asymptotic<R: ErrorBounds, const B: Word>(
    v2: &CBall<B>,
    prec: usize,
    fctx: &FloatCtxt<R>,
    mut cache: Option<&mut ConstCache>,
) -> Result<Option<CBall<B>>, FpError> {
    if v2.re.mid.sign() != Sign::Positive {
        return Ok(None);
    }
    let nu_lb = Mag::from_repr_lower(&v2.re.mid).sub_down(&v2.re.rad);
    if nu_lb.is_zero() {
        return Ok(None);
    }
    // The bound delivers about `1.2·ν` bits (N ≤ (ν − 1)/2 and 4|t_N| below an ulp): do not
    // start when ν cannot get anywhere near.
    if v2.re.mid.log2_bounds().0 < (prec as f32).log2_bounds().0 - 1.0 {
        return Ok(None);
    }
    let c_ub = v2.mag().div(&nu_lb);
    let y = v2.inv(prec)?;
    let one = CBall::exact(Repr::one(), Repr::zero());
    let mut term = one.clone();
    let mut sum = one;
    let mut cfac = c_ub; // c^(k+1)
    let mut k = 0u64;
    loop {
        let next = term
            .mul(&y, prec)?
            .mul_by_real(&int_ball(2 * k + 1), prec)?
            .div_by_real(&int_ball(2), prec)?;
        if next.mag() > term.mag() {
            return Ok(None);
        }
        let n = k + 1;
        // the remainder bound is proven for 2N + 1 ≤ ν; once violated it stays violated
        if nu_lb < mag_int::<B>(2 * n + 1) {
            return Ok(None);
        }
        cfac = cfac.mul(&c_ub);
        let ulp = sum.ulp_mag(prec);
        // |R_N| ≤ 4c^(N+1)|t_N| + 4c(ν+1)²e^(−ν): each piece below half a work-ulp
        let tail = next.mag().mul(&cfac).mul2().mul2();
        if tail.mul2() <= ulp {
            // e^(−ν): the bound needs the upper end of ν, which the ball's magnitude gives
            let stokes = match exp_ball(&-v2.re.clone(), prec, fctx, reborrow_cache(&mut cache)) {
                Ok(e) => {
                    let nu1 = v2.re.mag().add(&Mag::ONE); // ν + 1, from above
                    Some(e.mag().mul(&nu1).mul(&nu1).mul(&c_ub).mul2().mul2())
                }
                // Below the exponent range, i.e. below `B^(−E)` for `E = isize::MAX − 1`. With
                // `ν ≥ 3` the piece is then below `4B^(−E)·|μ|³`, which `B^(−prec − 1)` still
                // covers as long as `|μ| ≤ B^((E − prec − 3)/3)`; beyond that the kernel gives
                // up and the caller takes its fallback.
                Err(FpError::Underflow(_)) => {
                    let limit = isize::MAX - prec as isize - 3;
                    if v2.mag() <= mag_pow::<B>(limit / 3) {
                        Some(mag_pow::<B>(-(prec as isize) - 1))
                    } else {
                        None
                    }
                }
                Err(e) => return Err(e),
            };
            if let Some(stokes) = stokes.filter(|stokes| stokes.mul2() <= ulp) {
                sum.add_error(tail);
                sum.add_error(stokes);
                return Ok(Some(sum));
            }
        }
        sum = sum.add(&next, prec)?;
        term = next;
        k += 1;
    }
}

/// Near-correct `erfcx(±0 + iy) = e^{−y²}·(1 − i·erfi(y)) = e^{−y²} − i·e^{−y²}·erfi(y)` for the
/// ball `y` and its square `y2`, as two real evaluations.
///
/// The sector formula `e^{z²} + F(iz)/(z√π)` holds on the axis too, but its two terms are of
/// order `1/y` while their sum has the real part `e^{−y²}`: `1.44·y²` bits cancel, more than any
/// working precision the loop can afford, so the loop never certified the real part and ended in
/// the power series at full cancellation budget. Split along the axis nothing cancels:
/// `e^{−y²}` is an exponential, and `e^{−y²}·erfi(y) = F(y²)/(y√π)` is the asymptotic kernel —
/// which needs no rotation — wherever that series reaches the precision; elsewhere it is the
/// Maclaurin series of `erfi` times the exponential, whose positive terms keep the relative
/// precision.
fn erfcx_imag_axis<R: ErrorBounds, const B: Word>(
    y: &Ball<B>,
    y2: &Ball<B>,
    prec: usize,
    fctx: &FloatCtxt<R>,
    mut cache: Option<&mut ConstCache>,
) -> Result<CBall<B>, FpError> {
    let zero = || Ball::exact(Repr::zero());
    let neg_y2 = -y2.clone();
    let exponential = match exp_ball(&neg_y2, prec, fctx, reborrow_cache(&mut cache)) {
        Ok(e) => e,
        // Below the exponent range, hence far below an ulp of the other part (of order 1/|y|)
        Err(FpError::Underflow(_)) => zero(),
        Err(e) => return Err(e),
    };
    let [sqrt_pi, two_over_sqrt_pi] = error_constants(prec, fctx, reborrow_cache(&mut cache))?;
    let scaled = match f_asymptotic(
        &CBall {
            re: y2.clone(),
            im: zero(),
        },
        prec,
        fctx,
        reborrow_cache(&mut cache),
    )? {
        // e^{−y²}·erfi(y) = F(y²)/(y√π), a real function of the real argument `y²`
        Some(f) => f.re.div(&y.mul(&sqrt_pi, prec)?, prec)?,
        // e^{−y²}·erfi(y) = e^{−y²}·(2/√π)·y·Σy²ⁿ/(n!(2n+1))
        None => {
            let t = erf_series(
                &CBall {
                    re: neg_y2,
                    im: zero(),
                },
                prec,
            )?;
            exponential
                .clone()
                .mul(&y.mul(&t.re, prec)?, prec)?
                .mul(&two_over_sqrt_pi, prec)?
        }
    };
    Ok(CBall {
        re: exponential,
        im: -scaled,
    })
}

/// Near-correct `T = Σ(−z²)ⁿ/(n!(2n+1))`, with `erf(z) = (2/√π)·z·T`, for the ball `z2 = z²`.
///
/// # Tail bound
/// `|tₘ₊₁/tₘ| = |z²|(2m+1)/((m+1)(2m+3))`, and the rational factor decreases in `m`, so for
/// `m ≥ k` every ratio is at most `rₖ = |z²|(2k+1)/((k+1)(2k+3))` and the terms from `tₖ` on
/// sum to at most `|tₖ|/(1 − rₖ)`.
///
/// That bound is compared against a work-ulp of the largest partial sum seen so far rather than
/// of the final sum: the tail is then a sixteenth of the noise the summation itself has already
/// accumulated, and whatever cancellation the series suffers is left to the caller's elevated
/// precision (which checks its own budget).
fn erf_series<const B: Word>(z2: &CBall<B>, prec: usize) -> Result<CBall<B>, FpError> {
    let arg = z2.neg(); // −z²
    let arg_mag = norm_ub(&arg, prec)?;
    let z2_mag = z2.mag();
    let one = CBall::exact(Repr::one(), Repr::zero());
    let mut term = one.clone();
    let mut sum = one;
    let mut disk = Mag::ZERO;
    let mut peak = Mag::ONE;
    let b_pow_prec =
        Mag::from_repr(&Repr::<B>::new(IBig::ONE, prec.min(isize::MAX as usize) as isize));
    let mut k = 0u64;
    loop {
        k += 1;
        // tₖ = tₖ₋₁ · (−z²) · (2k − 1) / (k(2k + 1))
        let (next, carried) =
            series_step(&term, &arg, &arg_mag, 2 * k - 1, k * (2 * k + 1), &disk, prec)?;
        term = next;
        disk = carried;
        let ratio = z2_mag
            .mul(&mag_int::<B>(2 * k + 1))
            .div(&mag_int_lower::<B>((k + 1) * (2 * k + 3)));
        let rest = Mag::ONE.sub_down(&ratio);
        let tail = if rest.is_zero() {
            Mag::INFINITY
        } else {
            term.mag().div(&rest)
        };
        if tail.mul2().mul2().mul2().mul2() <= peak.div(&b_pow_prec) {
            sum.add_error(tail);
            return Ok(sum);
        }
        sum = sum.add(&term, prec)?;
        let magnitude = sum.mag();
        if peak <= magnitude {
            peak = magnitude;
        }
    }
}

/// `2^e` for an integer `e`, assembled from the bit pattern: `core` has no floating-point powers.
fn two_pow_f64(e: i32) -> f64 {
    if e > 1023 {
        f64::INFINITY
    } else if e >= -1022 {
        f64::from_bits(((e + 1023) as u64) << 52)
    } else if e >= -1074 {
        f64::from_bits(1u64 << (e + 1074))
    } else {
        0.0
    }
}

/// `⌊t⌋` as an `i32`, saturating: `core` has no `floor`. The cast truncates toward zero, so a
/// negative non-integer is one too high.
fn floor_i32(t: f32) -> i32 {
    let e = t as i32;
    if (e as f32) > t {
        e.saturating_sub(1)
    } else {
        e
    }
}

/// `2^(2t)` bounded from below, for `t` a `log₂` bound: `2^⌊2t⌋`.
fn square_lb(t: f32) -> f64 {
    two_pow_f64(floor_i32(2.0 * t))
}

/// An upper bound of `x²` as an `f64` (infinite once out of range): the power series' budget.
/// It is `2^(2·log₂|x|)` rather than a square of the significand, which would not fit a double
/// once the significand is wider than 512 bits. The integer part of `2·log₂|x|` goes through
/// [`two_pow_f64`] and the fraction `f` through `2^f ≤ 1 + f` on `[0, 1)`.
fn sqr_f64<const B: Word>(x: &Repr<B>) -> f64 {
    let t = 2.0 * x.log2_bounds().1;
    if t == f32::NEG_INFINITY {
        return 0.0; // x = 0
    }
    let e = floor_i32(t);
    two_pow_f64(e) * (1.0 + (t - e as f32) as f64) * (1.0 + 1e-6)
}

/// The first cancellation budget, in bits, of the power series at `z`.
///
/// Its largest term is about `e^{|z|²}` while `|erfc(z)| ≈ e^(−Re z²)/(|z|√π)` and `erf(z)` is
/// either of order 1 or of that same size: at most `2.88·(Re z)²` bits are lost, to which the
/// summation's own noise adds a few times the number of terms. The engine verifies the budget
/// on its result and doubles it when it falls short.
fn series_extra_bits<const B: Word>(x: &Repr<B>) -> Result<usize, FpError> {
    let extra = 2.9 * sqr_f64::<B>(x) + 48.0;
    if extra <= MAX_SERIES_EXTRA_BITS as f64 {
        Ok(extra as usize)
    } else {
        Err(FpError::Indeterminate)
    }
}

/// Re-round both components of a wide-precision ball to `prec` digits, keeping its radius and
/// adding `extra`; the second component of the result is the larger of the two radii the ball
/// carried *before* — the wide evaluation's own noise, which is what tells whether the
/// cancellation budget sufficed (`extra` is the input radius folded in analytically; it does not
/// shrink with a wider budget).
fn reround<const B: Word>(c: CBall<B>, prec: usize, extra: Mag) -> (CBall<B>, Mag) {
    let unlim = FloatCtxt::<mode::HalfEven>::new(0);
    let part = |b: Ball<B>| {
        let native = b.rad;
        let rooted = FBig::<mode::HalfEven, B>::from_repr(b.mid, unlim).with_precision(prec);
        let mut out = Ball::from_rounded(rooted.map(FBig::into_repr), prec);
        out.rad = out.rad.add(&native).add(&extra);
        (out, native)
    };
    let (re, re_inherited) = part(c.re);
    let (im, im_inherited) = part(c.im);
    let inherited = if re_inherited <= im_inherited {
        im_inherited
    } else {
        re_inherited
    };
    (CBall { re, im }, inherited)
}

/// Which of `erf`, `erfc` and `erfcx` the caller wants; the engine builds only those (and what
/// they need).
#[derive(Clone, Copy)]
struct Wants {
    erf: bool,
    erfc: bool,
    erfcx: bool,
}

/// The lower bound of `log₂(Re z²)` for an exact point `z` with `Re z² > 0`, from the parts'
/// exact squares; `None` on the other side of the anti-diagonals.
fn real_sector_log2<R: ErrorBounds, const B: Word>(z: &CBig<R, B>) -> Option<f32> {
    let unlim = FloatCtxt::<mode::HalfEven>::new(0);
    let sq = |v: &Repr<B>| FBig::<mode::HalfEven, B>::from_repr(v.clone(), unlim).sqr();
    let d = sq(z.re()) - sq(z.im());
    if d.repr().sign() == Sign::Negative || d.repr().significand().is_zero() {
        None
    } else {
        Some(d.repr().log2_bounds().0)
    }
}

impl<R: ErrorBounds> Context<R> {
    /// The requested subset of `(erf(z), erfc(z), erfcx(z))` as balls at precision `prec` for a
    /// ball `z` in the closed right half-plane, off the axes.
    ///
    /// The asymptotic regimes build `erfcx` first and derive `erfc = e^{−z²}·erfcx` and
    /// `erf = 1 − erfc` from it, so that the tiny `erfc` never passes through the huge `e^{z²}`
    /// (which would overflow long before `erfcx` becomes small). The power series builds `erf`
    /// and its complement at an elevated precision instead.
    fn erf_engine<const B: Word>(
        &self,
        z: &CBall<B>,
        prec: usize,
        fctx: &FloatCtxt<R>,
        mut cache: Option<&mut ConstCache>,
        wants: Wants,
    ) -> Result<[Option<CBall<B>>; 3], FpError> {
        let one = CBall::exact(Repr::one(), Repr::zero());
        let z2 = match z.sqr(prec) {
            Ok(z2) => z2,
            // |z|² below the smallest exponent: every term of T but the first is below it too,
            // so T = 1 as far as any representable value is concerned.
            Err(FpError::Underflow(_)) => {
                let [_, c] = error_constants(prec, fctx, reborrow_cache(&mut cache))?;
                let erf = z.mul_by_real(&c, prec)?;
                let erfc = if wants.erfc || wants.erfcx {
                    Some(one.sub(&erf, prec)?)
                } else {
                    None
                };
                return Ok([
                    wants.erf.then_some(erf),
                    if wants.erfc { erfc.clone() } else { None },
                    if wants.erfcx { erfc } else { None },
                ]);
            }
            Err(e) => return Err(e),
        };

        // Exactly on the imaginary axis, erfcx is two real functions (see `erfcx_imag_axis`):
        // the sector formula below would cancel `1.44·y²` bits in its real part.
        if wants.erfcx
            && !wants.erf
            && !wants.erfc
            && z.re.mid.significand().is_zero()
            && z.re.rad.is_zero()
        {
            let erfcx =
                erfcx_imag_axis(&z.im, &-z2.re.clone(), prec, fctx, reborrow_cache(&mut cache))?;
            return Ok([None, None, Some(erfcx)]);
        }

        // Asymptotic regimes.
        if let Some(sec) = sector(z, &z2) {
            if asymptotic_may_reach(z, prec) {
                let erfcx = match sec {
                    // erfcx(z) = G(z)/(z√π)
                    Sector::Real => match g_asymptotic(&z2, prec)? {
                        Some(g) => {
                            let [sqrt_pi, _] =
                                error_constants(prec, fctx, reborrow_cache(&mut cache))?;
                            Some(g.div(&z.mul_by_real(&sqrt_pi, prec)?, prec)?)
                        }
                        None => None,
                    },
                    Sector::Imag => {
                        // erfcx(z) = e^{z²} + F(iz)/(z√π) with (iz)² = −z²
                        match f_asymptotic(&z2.neg(), prec, fctx, reborrow_cache(&mut cache))? {
                            Some(f) => {
                                let [sqrt_pi, _] =
                                    error_constants(prec, fctx, reborrow_cache(&mut cache))?;
                                let scaled = f.div(&z.mul_by_real(&sqrt_pi, prec)?, prec)?;
                                let exponential =
                                    match z2.exp(fctx, prec, reborrow_cache(&mut cache)) {
                                        Ok(e) => e,
                                        // Below the exponent range, hence far below an ulp of the
                                        // algebraic piece (of order `1/|z|`, with `z²` still inside
                                        // the exponent range): it contributes nothing.
                                        Err(FpError::Underflow(_)) => {
                                            CBall::exact(Repr::zero(), Repr::zero())
                                        }
                                        Err(e) => return Err(e),
                                    };
                                Some(exponential.add(&scaled, prec)?)
                            }
                            None => None,
                        }
                    }
                };
                if let Some(erfcx) = erfcx {
                    // `e^{−z²}` only when `erfc` or `erf` is asked for: far out it is below the
                    // exponent range while `erfcx` itself is an ordinary number.
                    let erfc = if wants.erf || wants.erfc {
                        let e = z2.neg().exp(fctx, prec, reborrow_cache(&mut cache))?;
                        Some(e.mul(&erfcx, prec)?)
                    } else {
                        None
                    };
                    let erf = match (&erfc, wants.erf) {
                        (Some(erfc), true) => Some(one.sub(erfc, prec)?),
                        _ => None,
                    };
                    return Ok([
                        erf,
                        if wants.erfc { erfc } else { None },
                        wants.erfcx.then_some(erfcx),
                    ]);
                }
            }
        }

        // Power series. erf = (2/√π)·z·T and its complement are formed at the wide precision:
        // rounding `erf ≈ 1` first and subtracting afterwards would throw away the bits the
        // elevation just paid for.
        let mut extra = series_extra_bits::<B>(&z.re.mid)?;
        loop {
            let wide = prec + extra;
            let wctx = FloatCtxt::<R>::new(wide);
            let [_, c_wide] = error_constants(wide, &wctx, reborrow_cache(&mut cache))?;
            // The series runs from the exact midpoint; the input radii are folded analytically
            // below, where the function's own conditioning prices them.
            let z_mid = CBall::exact(z.re.mid.clone(), z.im.mid.clone());
            let t = erf_series(&z_mid.sqr(wide)?, wide)?;
            let erf_w = z_mid.mul(&t, wide)?.mul_by_real(&c_wide, wide)?;
            let erfc_w = one.sub(&erf_w, wide)?;
            // |erf′(ζ)| = (2/√π)·e^{−Re ζ²} (and |erfc′| is the same). Over the input ball,
            // −Re(ζ²) ≤ −Re(z²) + ρ₂ + 2‖z‖·ρ + ρ², with ρ = ‖δz‖₁ and ρ₂ the radius of
            // Re(z²): the decay e^{−Re(z²)} is what keeps a radius on `z` affordable far out
            // in the right half-plane.
            let rho = z.re.rad.add(&z.im.rad);
            let fold = if rho.is_zero() {
                Mag::ZERO
            } else {
                let spread = z2.re.rad.add(&z.mag().mul(&rho).mul2()).add(&rho.mul(&rho));
                let decay = exp_ball(
                    &Ball::exact(-z2.re.mid.clone()),
                    prec,
                    fctx,
                    reborrow_cache(&mut cache),
                )?;
                rho.mul2().mul(&spread.exp_upper()).mul(&decay.mag())
            };
            let (erf, erf_inherited) = reround(erf_w, prec, fold);
            let (erfc, erfc_inherited) = reround(erfc_w, prec, fold);
            // The budget is an estimate: what the wide evaluation left unresolved must be a
            // quarter of a work-ulp at each result's own scale, or the cancellation was worse
            // than estimated and the budget is doubled.
            let settled = (!wants.erf || erf_inherited.mul2().mul2() <= erf.ulp_mag(prec))
                && (!(wants.erfc || wants.erfcx)
                    || erfc_inherited.mul2().mul2() <= erfc.ulp_mag(prec));
            if settled {
                let erfcx = match wants.erfcx {
                    true => Some(
                        z2.exp(fctx, prec, reborrow_cache(&mut cache))?
                            .mul(&erfc, prec)?,
                    ),
                    false => None,
                };
                return Ok([wants.erf.then_some(erf), wants.erfc.then_some(erfc), erfcx]);
            }
            match extra.checked_mul(2) {
                Some(e) if e <= MAX_SERIES_EXTRA_BITS => extra = e,
                _ => return Err(FpError::Indeterminate),
            }
        }
    }

    /// Whether `erfc(w)` is below half an ulp of `1` at this context's precision, for the exact
    /// point `w` in the right half-plane: there `|erfcx(w)| ≤ 1/(|w|√π)` whenever `Re(w²) > 0`,
    /// so `|erfc(w)| ≤ e^{−d}/(|w|√π)` with `d = Re(w²)`. A lower bound of `log₂ d` is compared
    /// against an upper bound of the cutoff so a borderline point still falls through to the
    /// Ziv loop, which converges there.
    fn erfc_below_ulp<const B: Word>(&self, w: &CBig<R, B>) -> bool {
        let d_l2 = match real_sector_log2(w) {
            Some(v) => v,
            None => return false,
        };
        // ln|w| ≤ (log₂ max(|x|, |y|) + 1)·ln 2, the estimate's own slack included
        let ln_w = (w.re().log2_bounds().1.max(w.im().log2_bounds().1) as f64 + 2.0) * LN_2;
        // |erfc(w)| < ½ulp(1) ⟸ d > p·ln B + ln|w| + ln(2√π)
        let thresh = self.precision() as f64 * (B.log2_est() as f64) * LN_2 + ln_w + 2.0;
        d_l2 as f64 > thresh.log2_bounds().1 as f64 + 0.05
    }

    /// The two pieces of a *saturated* evaluation at `w`, a point of the open right half-plane
    /// whose `erfc(w) = ε₁ + iε₂` is below half an ulp of `1` (see [`Self::erfc_below_ulp`]):
    /// the sign of `δ = −ε₁`, which decides a directed endpoint (built by the caller with
    /// `saturated_integer_endpoint`), and the directed rounding of `±ε₂` (negated when `negate`
    /// is set) — a genuine tiny value, which keeps flowing through a single-part Ziv loop.
    ///
    /// `erfc(w) = e^{−d}·(e^{iψ}·erfcx(w))` is factored in two, with `d = Re(w²)` and `ψ = −Im(w²)`:
    /// the phase and `erfcx(w)` are of order one, so the signs survive even when `e^{−d}` is
    /// below the smallest representable value — then `±ε₂` is a signed zero, and its sign is
    /// still the true one.
    ///
    /// The Ziv loop cannot certify an endpoint (its mid collapses onto the integer, which sits on
    /// a directed rounding boundary), so the endpoint is decided by the sign of `δ` instead. When
    /// that sign is not resolved at the working precision, the unaltered [`FpError::Indeterminate`]
    /// is returned as a signal for the caller to take the general path.
    fn saturated_half_plane<const B: Word>(
        &self,
        w: &CBig<R, B>,
        negate: bool,
        mut cache: Option<&mut ConstCache>,
    ) -> Result<(Sign, Rounded<FBig<R, B>>), FpError> {
        let p = self.precision();
        let f = self.float();
        // (sign of ε₁, sign of ε₂), from the latest attempt
        let mut residual = (Sign::Positive, Sign::Positive);
        let attempt = self.ziv::<B, 1>(ERF_GUARD, |guard| {
            let pw = p + guard;
            let gctx = FloatCtxt::<R>::new(pw);
            let wb = CBall::from_parts(w.re(), w.im(), pw);
            let [_, _, erfcx] = self.erf_engine::<B>(
                &wb,
                pw,
                &gctx,
                reborrow_cache(&mut cache),
                Wants {
                    erf: false,
                    erfc: false,
                    erfcx: true,
                },
            )?;
            let erfcx = erfcx.expect("erfcx was requested");
            let w2 = wb.sqr(pw)?;
            let phase = CBall {
                re: Ball::exact(Repr::zero()),
                im: -w2.im.clone(),
            }
            .exp(&gctx, pw, reborrow_cache(&mut cache))?;
            let scaled = phase.mul(&erfcx, pw)?;
            residual = (scaled.re.mid.sign(), scaled.im.mid.sign());
            // the sign of δ is the one thing this path exists to decide
            if scaled.re.rad >= Mag::from_repr_lower(&scaled.re.mid) {
                return Err(FpError::Indeterminate);
            }
            let e = exp_ball(&-w2.re, pw, &gctx, reborrow_cache(&mut cache))?;
            let erfc = scaled.mul_by_real(&e, pw)?;
            let tiny = if negate { -erfc.im } else { erfc.im };
            Ok([tiny.to_value_radius(&gctx)])
        });
        let tiny = match attempt {
            Ok([tiny]) => tiny,
            // e^{−d} is below the smallest representable value, hence so is ε₂: a zero that
            // carries the true sign
            Err(FpError::Underflow(_)) => {
                let sign = if negate { -residual.1 } else { residual.1 };
                let flag = if sign == Sign::Positive {
                    Rounding::AddOne
                } else {
                    Rounding::SubOne
                };
                Approximation::Inexact(FBig::from_repr(Repr::zero_with_sign(sign), f), flag)
            }
            Err(e) => return Err(e),
        };
        Ok((-residual.0, tiny))
    }

    /// Complex error function (context layer)
    /// `erf(z) = (2/√π)·∫₀ᶻ e^{−t²}dt`, correctly rounded via a Ziv loop.
    ///
    /// `erf` is odd and conjugate-symmetric. On the axes the result is delegated to
    /// `dashu-float`: `erf(x ± i·0) = erf(x) ± i·0` and `erf(±0 + iy) = ±0 + i·erfi(y)`.
    ///
    /// Special values: `erf(±∞ + iy) = ±1 ± i·0` (the zero carrying the sign of `y`); an
    /// infinite imaginary part has no limit and maps to [`FpError::Indeterminate`], like `exp`.
    /// Arguments too deep in the wedge around `Re z = ±Im z` are rejected with
    /// [`FpError::Indeterminate`] as well (see the module notes).
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// use dashu_cmplx::{CBig, Context};
    /// use dashu_float::{round::mode::HalfAway, DBig};
    ///
    /// let context = Context::<HalfAway>::new(8);
    /// let z = CBig::from_parts(DBig::from_str("0.5")?, DBig::from_str("0.25")?);
    /// let erf = context.erf(&z, None).unwrap().value();
    /// assert!(
    ///     erf == CBig::from_parts(DBig::from_str("0.54868936")?, DBig::from_str("0.22199095")?)
    /// );
    /// # Ok::<(), ParseError>(())
    /// ```
    /// # Panics
    ///
    /// Panics if the context precision is unlimited.
    pub fn erf<const B: Word>(
        &self,
        z: &CBig<R, B>,
        mut cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        if z.is_infinite() {
            if z.im().is_infinite() {
                return Err(FpError::Indeterminate);
            }
            let f = self.float();
            let one = if z.re().sign() == Sign::Negative {
                Repr::neg_one()
            } else {
                Repr::one()
            };
            return Ok(exact(
                FBig::from_repr(one, f),
                FBig::from_repr(Repr::zero_with_sign(z.im().sign()), f),
            ));
        }
        let (re_in, im_in) = (z.re(), z.im());
        let f = self.float();
        if im_in.significand().is_zero() {
            // erf(x ± i·0) = erf(x) ± i·0
            let re = f.erf::<B>(re_in, reborrow_cache(&mut cache))?;
            let im = Approximation::Exact(FBig::from_repr(Repr::zero_with_sign(im_in.sign()), f));
            return Ok(combine_parts(re, im));
        }
        if re_in.significand().is_zero() {
            // erf(±0 + iy) = ±0 + i·erfi(y)
            let im = f.erfi::<B>(im_in, reborrow_cache(&mut cache))?;
            let re = Approximation::Exact(FBig::from_repr(Repr::zero_with_sign(re_in.sign()), f));
            return Ok(combine_parts(re, im));
        }
        self.assert_limited();
        let p = self.precision();
        // erf(−w) = −erf(w). The reflection is applied to the ball inside the loop, never to the
        // rounded result: a negated rounded part would be rounded in the mirrored direction
        // under the directed modes.
        let reflected = re_in.sign() == Sign::Negative;
        let negated;
        let w: &CBig<R, B> = if reflected {
            negated = CBig::new(-re_in.clone(), -im_in.clone(), *self);
            &negated
        } else {
            z
        };
        if self.erfc_below_ulp::<B>(w) {
            // erf(w) = 1 + δ − iε₂, with δ = −Re(erfc(w)) below half an ulp
            match self.saturated_half_plane::<B>(w, !reflected, reborrow_cache(&mut cache)) {
                Err(FpError::Indeterminate) => {}
                Ok((delta_sign, tiny)) => {
                    let (value, res_sign) = if reflected {
                        (IBig::from(-1i8), -delta_sign)
                    } else {
                        (IBig::from(1u8), delta_sign)
                    };
                    let re = f.saturated_integer_endpoint::<B>(&value, res_sign);
                    return Ok(combine_parts(re, tiny));
                }
                Err(e) => return Err(e),
            }
        }
        let [re, im] = self.ziv(ERF_GUARD, |guard| {
            let pw = p + guard;
            let gctx = FloatCtxt::<R>::new(pw);
            let wb = CBall::from_parts(w.re(), w.im(), pw);
            let [erf, _, _] = self.erf_engine::<B>(
                &wb,
                pw,
                &gctx,
                reborrow_cache(&mut cache),
                Wants {
                    erf: true,
                    erfc: false,
                    erfcx: false,
                },
            )?;
            let erf = erf.expect("erf was requested");
            let out = if reflected { erf.neg() } else { erf };
            Ok(out.to_parts_radius(&gctx))
        })?;
        Ok(combine_parts(re, im))
    }

    /// Complex complementary error function (context layer)
    /// `erfc(z) = 1 − erf(z)`, correctly rounded via a Ziv loop.
    ///
    /// On the axes the result is delegated to `dashu-float`: `erfc(x ± i·0) = erfc(x) ∓ i·0` and
    /// `erfc(±0 + iy) = 1 − i·erfi(y)`. In the left half-plane `erfc(−w) = 2 − erfc(w)` is
    /// formed on the ball inside the loop, so that the tiny `erfc(w)` keeps its flags and each
    /// part is rounded as the value it finally is.
    ///
    /// Special values: `erfc(−∞ + iy) = 2 − i·0`, `erfc(+∞ + iy) = +0 − i·0` (the zero carrying
    /// the negated sign of `y`); an infinite imaginary part maps to [`FpError::Indeterminate`].
    /// Arguments too deep in the wedge around `Re z = ±Im z` are rejected with
    /// [`FpError::Indeterminate`] as well (see the module notes).
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// use dashu_cmplx::{CBig, Context};
    /// use dashu_float::{round::mode::HalfAway, DBig};
    ///
    /// let context = Context::<HalfAway>::new(8);
    /// let z = CBig::from_parts(DBig::from_str("0.5")?, DBig::from_str("0.25")?);
    /// let erfc = context.erfc(&z, None).unwrap().value();
    /// assert!(
    ///     erfc == CBig::from_parts(DBig::from_str("0.45131064")?, DBig::from_str("-0.22199095")?)
    /// );
    /// # Ok::<(), ParseError>(())
    /// ```
    /// # Panics
    ///
    /// Panics if the context precision is unlimited.
    pub fn erfc<const B: Word>(
        &self,
        z: &CBig<R, B>,
        mut cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        if z.is_infinite() {
            if z.im().is_infinite() {
                return Err(FpError::Indeterminate);
            }
            let f = self.float();
            let re = if z.re().sign() == Sign::Negative {
                FBig::from_repr(Repr::<B>::new(IBig::from(2u8), 0), f)
            } else {
                FBig::from_repr(Repr::zero(), f)
            };
            return Ok(exact(re, FBig::from_repr(Repr::zero_with_sign(-z.im().sign()), f)));
        }
        let (re_in, im_in) = (z.re(), z.im());
        let f = self.float();
        if im_in.significand().is_zero() {
            // erfc(x ± i·0) = erfc(x) ∓ i·0
            let re = f.erfc::<B>(re_in, reborrow_cache(&mut cache))?;
            let im = Approximation::Exact(FBig::from_repr(Repr::zero_with_sign(-im_in.sign()), f));
            return Ok(combine_parts(re, im));
        }
        if re_in.significand().is_zero() {
            // erfc(±0 + iy) = 1 − i·erfi(y). The part `−erfi(y)` is `erfi` at the negated
            // argument, evaluated by the float kernel there so that it is directed-rounded as
            // the value it is (negating the rounded `erfi(y)` would mirror the rounding).
            let im = f.erfi::<B>(&(-im_in.clone()), reborrow_cache(&mut cache))?;
            let re = Approximation::Exact(FBig::from_repr(Repr::one(), f));
            return Ok(combine_parts(re, im));
        }
        self.assert_limited();
        let p = self.precision();
        // erfc(−w) = 2 − erfc(w), formed on the ball inside the loop
        let reflected = re_in.sign() == Sign::Negative;
        let negated;
        let w: &CBig<R, B> = if reflected {
            negated = CBig::new(-re_in.clone(), -im_in.clone(), *self);
            &negated
        } else {
            z
        };
        if reflected && self.erfc_below_ulp::<B>(w) {
            // erfc(−w) = 2 − erfc(w) = (2 + δ) − iε₂, with δ = −Re(erfc(w)) below half an ulp
            match self.saturated_half_plane::<B>(w, true, reborrow_cache(&mut cache)) {
                Err(FpError::Indeterminate) => {}
                Ok((delta_sign, tiny)) => {
                    let re = f.saturated_integer_endpoint::<B>(&IBig::from(2u8), delta_sign);
                    return Ok(combine_parts(re, tiny));
                }
                Err(e) => return Err(e),
            }
        }
        let [re, im] = self.ziv(ERF_GUARD, |guard| {
            let pw = p + guard;
            let gctx = FloatCtxt::<R>::new(pw);
            let wb = CBall::from_parts(w.re(), w.im(), pw);
            let [_, erfc, _] = self.erf_engine::<B>(
                &wb,
                pw,
                &gctx,
                reborrow_cache(&mut cache),
                Wants {
                    erf: false,
                    erfc: true,
                    erfcx: false,
                },
            )?;
            let erfc = erfc.expect("erfc was requested");
            let out = if reflected {
                CBall::exact(Repr::<B>::new(IBig::from(2u8), 0), Repr::zero()).sub(&erfc, pw)?
            } else {
                erfc
            };
            Ok(out.to_parts_radius(&gctx))
        })?;
        Ok(combine_parts(re, im))
    }

    /// Complex scaled complementary error function (context layer)
    /// `erfcx(z) = e^{z²}·erfc(z)`, correctly rounded via a Ziv loop.
    ///
    /// On the real axis the result is delegated to `dashu-float`:
    /// `erfcx(x ± i·0) = erfcx(x) ∓ i·0`: `erfcx` decreases along the whole real axis, so the
    /// imaginary part always carries the negated sign of `y`. On the imaginary axis
    /// `erfcx(±0 + iy) = e^{−y²} − i·e^{−y²}·erfi(y)` is evaluated as the two real functions it
    /// is (see `erfcx_imag_axis`). In the left half-plane `erfcx(−w) = 2e^{w²} − erfcx(w)` is
    /// formed on the ball inside the loop.
    ///
    /// Special values: `erfcx(−∞ + iy) = ∞` and `erfcx(+∞ + iy) = +0 − i·0`; an infinite
    /// imaginary part maps to [`FpError::Indeterminate`]. Arguments too deep in the wedge around
    /// `Re z = ±Im z` are rejected with [`FpError::Indeterminate`] as well (see the module
    /// notes).
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// use dashu_cmplx::{CBig, Context};
    /// use dashu_float::{round::mode::HalfAway, DBig};
    ///
    /// let context = Context::<HalfAway>::new(8);
    /// let z = CBig::from_parts(DBig::from_str("0.5")?, DBig::from_str("0.25")?);
    /// let erfcx = context.erfcx(&z, None).unwrap().value();
    /// assert!(
    ///     erfcx == CBig::from_parts(DBig::from_str("0.59370885")?, DBig::from_str("-0.12476492")?)
    /// );
    /// # Ok::<(), ParseError>(())
    /// ```
    /// # Panics
    ///
    /// Panics if the context precision is unlimited.
    pub fn erfcx<const B: Word>(
        &self,
        z: &CBig<R, B>,
        mut cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        if z.is_infinite() {
            if z.im().is_infinite() {
                return Err(FpError::Indeterminate);
            }
            if z.re().sign() == Sign::Negative {
                return Ok(riemann(*self));
            }
            let f = self.float();
            return Ok(exact(
                FBig::from_repr(Repr::zero(), f),
                FBig::from_repr(Repr::zero_with_sign(-z.im().sign()), f),
            ));
        }
        let (re_in, im_in) = (z.re(), z.im());
        let f = self.float();
        if im_in.significand().is_zero() {
            // erfcx(x + i·y) has the sign of erfcx′(x)·y for a small `y`, and erfcx′(x) =
            // 2x·erfcx(x) − 2/√π < 0 for every real x: x·erfcx(x) < 1/√π there, being at most
            // ∫₀^∞e^{−ρ}(1 + ρ/x²)^(−½)dρ < 1 for x > 0 and negative for x < 0. So the zero is
            // always the negated sign of y.
            let re = f.erfcx::<B>(re_in, reborrow_cache(&mut cache))?;
            let im = Approximation::Exact(FBig::from_repr(Repr::zero_with_sign(-im_in.sign()), f));
            return Ok(combine_parts(re, im));
        }
        self.assert_limited();
        let p = self.precision();
        // erfcx(−w) = 2e^{w²} − erfcx(w), with (−w)² = w². A negative zero real part is
        // reflected too, which is exact: the reflection of a point on the imaginary axis is its
        // conjugate.
        let reflected = re_in.sign() == Sign::Negative;
        let negated;
        let w: &CBig<R, B> = if reflected {
            negated = CBig::new(-re_in.clone(), -im_in.clone(), *self);
            &negated
        } else {
            z
        };
        let [re, im] = self.ziv(ERF_GUARD, |guard| {
            let pw = p + guard;
            let gctx = FloatCtxt::<R>::new(pw);
            let wb = CBall::from_parts(w.re(), w.im(), pw);
            let [_, _, erfcx] = self.erf_engine::<B>(
                &wb,
                pw,
                &gctx,
                reborrow_cache(&mut cache),
                Wants {
                    erf: false,
                    erfc: false,
                    erfcx: true,
                },
            )?;
            let erfcx = erfcx.expect("erfcx was requested");
            let out = if reflected {
                let e = wb.sqr(pw)?.exp(&gctx, pw, reborrow_cache(&mut cache))?;
                let two = CBall::exact(Repr::<B>::new(IBig::from(2u8), 0), Repr::zero());
                two.mul(&e, pw)?.sub(&erfcx, pw)?
            } else {
                erfcx
            };
            Ok(out.to_parts_radius(&gctx))
        })?;
        Ok(combine_parts(re, im))
    }

    /// Complex imaginary error function (context layer) `erfi(z) = −i·erf(iz)`, correctly rounded
    /// via a Ziv loop.
    ///
    /// The identity turns the argument by `i` (`w = −iz = y − ix`) and the result by `−i`
    /// (`i·(a + bi) = −b + ai`). The rotation of the result is applied to the ball inside the
    /// loop, never to the rounded parts: a rotated rounded part would be rounded in the mirrored
    /// direction under the directed modes. On the axes the result is delegated to `dashu-float`:
    /// `erfi(x ± i·0) = erfi(x) ± i·0` and `erfi(±0 + iy) = ±0 + i·erf(y)`.
    ///
    /// Special values: `erfi(±∞ + iy) = ∞`; an infinite imaginary part has no limit and maps to
    /// [`FpError::Indeterminate`]. Arguments too deep in the wedge around `Re z = ±Im z` are
    /// rejected with [`FpError::Indeterminate`] as well (see the module notes).
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// use dashu_cmplx::{CBig, Context};
    /// use dashu_float::{round::mode::HalfAway, DBig};
    ///
    /// let context = Context::<HalfAway>::new(8);
    /// let z = CBig::from_parts(DBig::from_str("0.5")?, DBig::from_str("0.25")?);
    /// let erfi = context.erfi(&z, None).unwrap().value();
    /// assert!(
    ///     erfi == CBig::from_parts(DBig::from_str("0.57128662")?, DBig::from_str("0.35118666")?)
    /// );
    /// # Ok::<(), ParseError>(())
    /// ```
    /// # Panics
    ///
    /// Panics if the context precision is unlimited.
    pub fn erfi<const B: Word>(
        &self,
        z: &CBig<R, B>,
        mut cache: Option<&mut ConstCache>,
    ) -> CfpResult<R, B> {
        if z.is_infinite() {
            if z.im().is_infinite() {
                return Err(FpError::Indeterminate);
            }
            return Ok(riemann(*self));
        }
        let (re_in, im_in) = (z.re(), z.im());
        let f = self.float();
        if im_in.significand().is_zero() {
            // erfi(x ± i·0) = erfi(x) ± i·0
            let re = f.erfi::<B>(re_in, reborrow_cache(&mut cache))?;
            let im = Approximation::Exact(FBig::from_repr(Repr::zero_with_sign(im_in.sign()), f));
            return Ok(combine_parts(re, im));
        }
        if re_in.significand().is_zero() {
            // erfi(±0 + iy) = ±0 + i·erf(y)
            let im = f.erf::<B>(im_in, reborrow_cache(&mut cache))?;
            let re = Approximation::Exact(FBig::from_repr(Repr::zero_with_sign(re_in.sign()), f));
            return Ok(combine_parts(re, im));
        }
        self.assert_limited();
        let p = self.precision();
        // erfi(z) = i·erf(w) with w = y − ix. A `w` in the left half-plane is reflected first
        // (erf(−w) = −erf(w), so erfi(z) = −i·erf(−w)).
        let reflected = im_in.sign() == Sign::Negative;
        let w = if reflected {
            CBig::new(-im_in.clone(), re_in.clone(), *self)
        } else {
            CBig::new(im_in.clone(), -re_in.clone(), *self)
        };
        if self.erfc_below_ulp::<B>(&w) {
            // erf(w) = 1 + δ − iε₂, with δ = −Re(erfc(w)) below half an ulp; i·erf(w) = ε₂ + (1 + δ)i
            match self.saturated_half_plane::<B>(&w, reflected, reborrow_cache(&mut cache)) {
                Err(FpError::Indeterminate) => {}
                Ok((delta_sign, tiny)) => {
                    // i·erf(w) = ε₂ + i(1 + δ) and −i·erf(w) = −ε₂ − i(1 + δ)
                    let (value, res_sign) = if reflected {
                        (IBig::from(-1i8), -delta_sign)
                    } else {
                        (IBig::from(1u8), delta_sign)
                    };
                    let im = f.saturated_integer_endpoint::<B>(&value, res_sign);
                    return Ok(combine_parts(tiny, im));
                }
                Err(e) => return Err(e),
            }
        }
        let [re, im] = self.ziv(ERF_GUARD, |guard| {
            let pw = p + guard;
            let gctx = FloatCtxt::<R>::new(pw);
            let wb = CBall::from_parts(w.re(), w.im(), pw);
            let [erf, _, _] = self.erf_engine::<B>(
                &wb,
                pw,
                &gctx,
                reborrow_cache(&mut cache),
                Wants {
                    erf: true,
                    erfc: false,
                    erfcx: false,
                },
            )?;
            let erf = erf.expect("erf was requested");
            // i·(a + bi) = −b + ai and −i·(a + bi) = b − ai
            let out = if reflected {
                CBall {
                    re: erf.im,
                    im: -erf.re,
                }
            } else {
                CBall {
                    re: -erf.im,
                    im: erf.re,
                }
            };
            Ok(out.to_parts_radius(&gctx))
        })?;
        Ok(combine_parts(re, im))
    }
}

impl<R: ErrorBounds, const B: Word> CBig<R, B> {
    /// Calculate the error function `erf(z) = (2/√π)·∫₀ᶻ e^{−t²}dt`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_cmplx::CBig;
    /// # use dashu_float::{DBig, round::mode::HalfAway};
    /// # type C = CBig<HalfAway, 10>;
    /// let z = C::from_parts(DBig::from_str("0.5000000")?, DBig::from_str("0.2500000")?);
    /// assert_eq!(
    ///     z.erf(),
    ///     C::from_parts(DBig::from_str("0.54868936")?, DBig::from_str("0.22199095")?)
    /// );
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn erf(&self) -> Self {
        self.context().unwrap_cfp(self.context().erf(self, None))
    }

    /// Calculate the complementary error function `erfc(z) = 1 − erf(z)`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_cmplx::CBig;
    /// # use dashu_float::{DBig, round::mode::HalfAway};
    /// # type C = CBig<HalfAway, 10>;
    /// let z = C::from_parts(DBig::from_str("0.5000000")?, DBig::from_str("0.2500000")?);
    /// assert_eq!(
    ///     z.erfc(),
    ///     C::from_parts(DBig::from_str("0.45131064")?, DBig::from_str("-0.22199095")?)
    /// );
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn erfc(&self) -> Self {
        self.context().unwrap_cfp(self.context().erfc(self, None))
    }

    /// Calculate the scaled complementary error function `erfcx(z) = e^{z²}·erfc(z)`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_cmplx::CBig;
    /// # use dashu_float::{DBig, round::mode::HalfAway};
    /// # type C = CBig<HalfAway, 10>;
    /// let z = C::from_parts(DBig::from_str("0.5000000")?, DBig::from_str("0.2500000")?);
    /// assert_eq!(
    ///     z.erfcx(),
    ///     C::from_parts(DBig::from_str("0.59370885")?, DBig::from_str("-0.12476492")?)
    /// );
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn erfcx(&self) -> Self {
        self.context().unwrap_cfp(self.context().erfcx(self, None))
    }

    /// Calculate the imaginary error function `erfi(z) = −i·erf(iz)`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_cmplx::CBig;
    /// # use dashu_float::{DBig, round::mode::HalfAway};
    /// # type C = CBig<HalfAway, 10>;
    /// let z = C::from_parts(DBig::from_str("0.5000000")?, DBig::from_str("0.2500000")?);
    /// assert_eq!(
    ///     z.erfi(),
    ///     C::from_parts(DBig::from_str("0.57128662")?, DBig::from_str("0.35118666")?)
    /// );
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn erfi(&self) -> Self {
        self.context().unwrap_cfp(self.context().erfi(self, None))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[cfg(feature = "std")]
    use crate::ziv::LAST_ZIV_RETRIES;
    use alloc::format;
    use core::str::FromStr;
    use dashu_float::DBig;

    type F = FBig<mode::HalfEven, 2>;
    type C = CBig<mode::HalfEven, 2>;

    // Reference values: `(name, x, y, [erf, erfc, erfcx, erfi])`, each component with 75
    // significant digits. Every entry was produced by three evaluations that agree: a convergent
    // power series at a precision above the series' cancellation, the asymptotic sums of this
    // module's two forms taken to their least terms, and — where the magnitude allows it — a
    // numerical quadrature of the defining integral.
    type Case<'a> = (&'a str, &'a str, &'a str, [(&'a str, &'a str); 4]);

    const CASES: &[Case<'_>] = &[
        (
            "0.5+0.25j",
            "0.5",
            "0.25",
            [
                ("0.5486893605537621841459188407003773513330147083086002242979935596520553613963", "0.2219909542883733480840717883018321329488884548569543448750452503110791661707"),
                ("0.4513106394462378158540811592996226486669852916913997757020064403479446386037", "-0.2219909542883733480840717883018321329488884548569543448750452503110791661707"),
                ("0.593708851505215809567680520208735285836122447855645805392980503135735328087", "-0.1247649229640297415096637786217556709373326508097285913979603139426772730520"),
                ("0.5712866223943341933131310563445095224597771509488794957622459279278042620854", "0.3511866593813804545271396460341682925124152890697437085821034594502758444125"),
            ],
        ),
        (
            "1+1j",
            "1",
            "1",
            [
                ("1.31615128169794764488027108024367036902770652925201637814733976262254313921", "0.1904534692378346862841088619691624424377773097507147313458981700299831323078"),
                ("-0.3161512816979476448802710802436703690277065292520163781473397626225431392103", "-0.1904534692378346862841088619691624424377773097507147313458981700299831323078"),
                ("0.3047442052569125924571388410695949601341383405176884388644274268505289147308", "-0.2082189382028316272874373472547156139414587207273875186148615702906255952336"),
                ("0.1904534692378346862841088619691624424377773097507147313458981700299831323078", "1.316151281697947644880271080243670369027706529252016378147339762622543139210"),
            ],
        ),
        (
            "3+4j",
            "3",
            "4",
            [
                ("-120.1869913950794440981449593575874867137497025048443203042891956515810123359", "-27.75033729362390249813368160608139592833027636970527147367763605904342309669"),
                ("121.1869913950794440981449593575874867137497025048443203042891956515810123359", "27.75033729362390249813368160608139592833027636970527147367763605904342309669"),
                ("0.06979096164964831005232526179802665684663964120684806488803423021110745674205", "-0.08934000024036491536236007277794224111331185954759350357583092252104836540356"),
                ("-0.0000497202605449660364603929910409074208736919550685603198121593829455340426508", "0.9999106617853916823638994116292742876373605054769849517263141928271631957210"),
            ],
        ),
        (
            "5+4.9j",
            "5",
            "4.9",
            [
                ("0.9737377637919214158053976940732385193998765179419809156040946070630145407466", "-0.01435945332464692894892598879765664745649172016141004296368434204689820771779"),
                ("0.02626223620807858419460230592676148060012348205801908439590539293698545925336", "0.01435945332464692894892598879765664745649172016141004296368434204689820771779"),
                ("0.05810267330643596137957836804018709135940340948305342106409368377444015434943", "-0.05579287762158677044056172798974090877436575491070691022577592654103147718224"),
                ("-0.1001835007836538593394399546356304892841104692711035676666927825038026461473", "0.8076504796772307189039493701101118821978943757613082886696546151441892524681"),
            ],
        ),
        (
            "8+2j",
            "8",
            "2",
            [
                ("0.9999999999999999999999999995963790435174768233845596004348878470517334708728", "4.375392149609585500928052637042395320719368615796472624174474643756586444373e-28"),
                ("4.03620956482523176615440399565112152948266529127188337537397688796054094895e-28", "-4.375392149609585500928052637042395320719368615796472624174474643756586444373e-28"),
                ("0.06600583766412597363721466687956907733425842892347446046509627042866962616961", "-0.01626653282402791448632564768653699095369283148028419776182649531263205098034"),
                ("7426300199756909156161099.953097264307509111868805084961071460863578331626098", "2589559182765393146817129.147362255086507672628499684748684782576791576803566"),
            ],
        ),
        (
            "10+0.1j",
            "10",
            "0.1",
            [
                ("1.000000000000000000000000000000000000000000000896759015371304649092131578747", "1.909263035043711025398334814921200573592530046941197551905067256367090296930e-45"),
                ("-8.967590153713046490921315787473191610150651478124442325282835957645583171238e-46", "-1.909263035043711025398334814921200573592530046941197551905067256367090296930e-45"),
                ("0.05613551456287314961285849460095726427952013319689133245314335429235973540274", "-0.0005558774892126872069367174675844982588054378128234311611301480976939510456692"),
                ("-614097612850154739242636049707594870919023.395254725597652609686908646391687", "1378460641385044290058495853109585107498036.166254604466695269529902581056741"),
            ],
        ),
        (
            "1+20j",
            "1",
            "20",
            [
                ("4.213371392464069789145667504771157510476200019348544937318256439698064961791e+171", "-3.407248393563625866295540358237233404908392310493473251406164890963710896369e+171"),
                ("-4.213371392464069789145667504771157510476200019348544937318256439698064961791e+171", "3.407248393563625866295540358237233404908392310493473251406164890963710896369e+171"),
                ("0.001412234766392966132038055086564210763700570073156015357917951433426942460752", "-0.02817399566752198251112957758959095562275421771978014321920850801975233131066"),
                ("1.041515507328203619601570199625610843125742857082885991980477285345721838262e-175", "1.000000000000000000000000000000000000000000000000000000000000000000000000000"),
            ],
        ),
        (
            "3+10j",
            "3",
            "10",
            [
                ("-2826768466046060074526863090058988187.558168890269390559629718739797740898107", "-179940190351432919122372907219321191173.0340886135380385224083787636745022250"),
                ("2826768466046060074526863090058988188.558168890269390559629718739797740898107", "179940190351432919122372907219321191173.0340886135380385224083787636745022250"),
                ("0.01572177869915237185641447740749662110798206757301775808876057195573558217777", "-0.05191987608830616261821045978414097975458776683703032873707104020904371030523"),
                ("-9.145738843473024889367214405253016656352832194534157507563348340046180831115e-42", "1.000000000000000000000000000000000000000013405118438474571635890832688009777"),
            ],
        ),
        (
            "30+30j",
            "30",
            "30",
            [
                ("1.010565986974549564739450751403577851876902909434587918364251747463743998909", "-0.008074569752417389919816203667115660059457519454427744109069044566961936538694"),
                ("-0.01056598697454956473945075140357785187690290943458791836425174746374399890902", "0.008074569752417389919816203667115660059457519454427744109069044566961936538694"),
                ("0.009405769534934073044743854587339206966305395591420923061943192988148942035448", "-0.009400545563354871865451167442042329696936559524701090097298499887336401807928"),
                ("-0.008074569752417389919816203667115660059457519454427744109069044566961936538694", "1.010565986974549564739450751403577851876902909434587918364251747463743998909"),
            ],
        ),
        (
            "40+40.5j",
            "40",
            "40.5",
            [
                ("-708092359051883.1947495097113738729264092046068139440153107226862293825024437", "-2910748962027931.630626193292978775930284690874499837632234204723574483892143"),
                ("708092359051884.1947495097113738729264092046068139440153107226862293825024437", "2910748962027931.630626193292978775930284690874499837632234204723574483892143"),
                ("0.006965867037452615424854098034502727646750545129206615232870965035963004178325", "-0.007050764029689196191948209910789659850295428418099198393392016033965274666022"),
                ("-0.00000000000000000003195760889411833664527507504595291889943975526914852717630836594908457817363", "0.9999999999999999999926449649737925751538015207925933729867708285986355729522"),
            ],
        ),
        (
            "0.3-0.2j",
            "0.3",
            "-0.2",
            [
                ("0.3412374814721385962835893284192520653213605225859946240371412593018249406381", "-0.2085288378827688631175979501347533069965944174776678655947739887611314590811"),
                ("0.6587625185278614037164106715807479346786394774140053759628587406981750593619", "0.2085288378827688631175979501347533069965944174776678655947739887611314590811"),
                ("0.7138010529836518932441741430078451466519446614802241298729951134781896928547", "0.1347385947082944266793426634934281760288599571751885343091916571226691303032"),
                ("0.3344433234430449342513689309535360150733646859950158905902157269461553732702", "-0.2430972537076181552461008063496497288647753562483965389337266735639488676484"),
            ],
        ),
        (
            "2j",
            "0",
            "2",
            [
                ("0.0", "18.56480241457555259870429191324101719885800172608340681930081872293634170146"),
                ("1.0", "-18.56480241457555259870429191324101719885800172608340681930081872293634170146"),
                ("0.01831563888873418029371802127324124221191206755347559476959992743925043159811", "-0.3400262170660662012804678971234003512111040788754868554043907364835260477883"),
                ("0.0", "0.9953222650189527341620692563672529286108917970400600767383523262004372807200"),
            ],
        ),
        (
            "12+0.5j",
            "12",
            "0.5",
            [
                ("0.999999999999999999999999999999999999999999999999999999999999999849435108158", "-8.721252708374338129901049628692939570099907718488405766932345383837316440550e-65"),
                ("1.505648918420165885808000985211550749805170079177424543632542134389158473807e-64", "8.721252708374338129901049628692939570099907718488405766932345383837316440550e-65"),
                ("0.04677438842174911835088613361155884575309631191979580783769142807123898277568", "-0.001935649789262779363390498421464287074188042439537555953056960990414296706825"),
                ("10407648272737806550386821331663886523056706735700404948477384.28248679079037", "-7247899952390414269277929318555980325488456644638979494613769.776728704165762"),
            ],
        ),
        (
            "-2+1.5j",
            "-2",
            "1.5",
            [
                ("-0.9636175808572928274644078057723165801770782073741770360912563520582267233101", "0.01100337385213795020215164482153356157499169413985821198954689053941264869205"),
                ("1.96361758085729282746440780577231658017707820737417703609125635205822672331", "-0.01100337385213795020215164482153356157499169413985821198954689053941264869205"),
                ("10.86746223957762117149678878286097261026671248777291175506354479637315509843", "3.096552114299753422968065847702423648808661949841726743764932238605785796097"),
                ("-0.6995116861631244569491713711073172948210732603430620791373483153758485148753", "-0.1050492897740175326636645712030953052622441530503653692940946890887134791916"),
            ],
        ),
        (
            "-10+2j",
            "-10",
            "2",
            [
                ("-1.000000000000000000000000000000000000000000089390342298729391500990675955525", "6.726890020663826593855558699738134707450629868418264733031244577070577581672e-44"),
                ("2.000000000000000000000000000000000000000000089390342298729391500990675955525", "-6.726890020663826593855558699738134707450629868418264733031244577070577581672e-44"),
                ("-656728345179729926826727996979237601180769.7643512909061619195765101605783125", "-733706712795736477906071102419109385438225.1432278690353120115128346725735029"),
                ("13850635147966990559690770828381412532516.50560299213037973195615098682602794", "23595685996611597820610676485998363073550.45223233845592569794986934278801251"),
            ],
        ),
        (
            "10-0.1j",
            "10",
            "-0.1",
            [
                ("1.000000000000000000000000000000000000000000000896759015371304649092131578747", "-1.909263035043711025398334814921200573592530046941197551905067256367090296930e-45"),
                ("-8.967590153713046490921315787473191610150651478124442325282835957645583171238e-46", "1.909263035043711025398334814921200573592530046941197551905067256367090296930e-45"),
                ("0.05613551456287314961285849460095726427952013319689133245314335429235973540274", "0.0005558774892126872069367174675844982588054378128234311611301480976939510456692"),
                ("-614097612850154739242636049707594870919023.395254725597652609686908646391687", "-1378460641385044290058495853109585107498036.166254604466695269529902581056741"),
            ],
        ),
        (
            "6+1j",
            "6",
            "1",
            [
                ("0.9999999999999999469220019939195899054300918292944486989655838879256611178637", "-0.00000000000000002277635033369248985669327443062235551207774617021901474137431451883630817699"),
                ("0.00000000000000005307799800608041009456990817070555130103441611207433888213628239822999471513", "0.00000000000000002277635033369248985669327443062235551207774617021901474137431451883630817699"),
                ("0.0904206118105999192330118055490479821267332093094291267826449474475905148102", "-0.01468696493570315247307122002137683778368795616914642077674448099433675157630"),
                ("110452521878623.1773369235261721219433799512276745355044828129326212359065538", "-100088241618363.9892677927906990573667922010903015276138497940080479335873675"),
            ],
        ),
        (
            "100+1j",
            "100",
            "1",
            [
                ("1.0", "-1.512056974518750090051744465512029466364058001475656041301741303129530970020e-4345"),
                ("8.634691205220880932557110442941800564078760617904352192440116422493363549041e-4346", "1.512056974518750090051744465512029466364058001475656041301741303129530970020e-4345"),
                ("0.005641049818970358777324692614541278221396546729811113485431493509633797215977", "-0.00005640485911316692061285736957390754092810416904703745619791220023150014437641"),
                ("8.745163384481899227490720469870667092999050728976357832102576018935076088726e+4339", "-1.605115626114326383105777043842328881282523989837579514126157841104626650635e+4340"),
            ],
        ),
        (
            "1+100j",
            "1",
            "100",
            [
                ("-1.605115626114326383105777043842328881282523989837579514126157841104626650635e+4340", "8.745163384481899227490720469870667092999050728976357832102576018935076088726e+4339"),
                ("1.605115626114326383105777043842328881282523989837579514126157841104626650635e+4340", "-8.745163384481899227490720469870667092999050728976357832102576018935076088726e+4339"),
                ("0.00005642177916144133467444444465869886467329140572467338445970444093393644084157", "-0.005641613670145866964917615095382232053748618604516007180272946942182015575521"),
                ("-1.51205697451875009005174446551202946636405800147565604130174130312953097002e-4345", "1.000000000000000000000000000000000000000000000000000000000000000000000000000"),
            ],
        ),
        (
            "10+0.125j",
            "10",
            "0.125",
            [
                ("1.000000000000000000000000000000000000000000001714980678222777878348943825367", "1.248357573541988674102449466171934540619291640476656296546864206032795436717e-45"),
                ("-1.714980678222777878348943825367294508034608450765559358547487410840946349744e-45", "-1.248357573541988674102449466171934540619291640476656296546864206032795436717e-45"),
                ("0.05613243354708039267195592414460885229273813457560505153385832271331863003427", "-0.0006948090863156984399443375174870645489354047691349200703996361327055186624585"),
                ("-1190723930229902422835444961486923402696161.134213549683059880258804607323567", "913148299960438182659511142557367997766910.2783549443736249680258379757395474"),
            ],
        ),
        (
            "0.125+10j",
            "0.125",
            "10",
            [
                ("913148299960438182659511142557367997766910.2783549443736249680258379757395474", "-1190723930229902422835444961486923402696161.134213549683059880258804607323567"),
                ("-913148299960438182659511142557367997766909.2783549443736249680258379757395474", "1190723930229902422835444961486923402696161.134213549683059880258804607323567"),
                ("0.0007159737036314496293103578882009650996294675904048133987444443130877172833365", "-0.05669630538697268949601479265678595784365131759941602318369446295281032483100"),
                ("1.248357573541988674102449466171934540619291640476656296546864206032795436717e-45", "1.000000000000000000000000000000000000000000001714980678222777878348943825367"),
            ],
        ),
    ];

    /// A decimal literal as a binary value with `prec` significant bits.
    fn f<M: ErrorBounds>(lit: &str, prec: usize) -> FBig<M, 2> {
        DBig::from_str(lit)
            .unwrap()
            .with_rounding::<M>()
            .with_base_and_precision::<2>(prec)
            .value()
    }

    fn c<M: ErrorBounds>(re: &str, im: &str, prec: usize) -> CBig<M, 2> {
        CBig::from_parts(f::<M>(re, prec), f::<M>(im, prec))
    }

    /// The index of the case called `name`.
    fn idx(name: &str) -> usize {
        CASES.iter().position(|e| e.0 == name).unwrap()
    }

    /// The reference value of function `fun` (`0`: `erf`, `1`: `erfc`, `2`: `erfcx`, `3`: `erfi`)
    /// of `CASES[case]`, as a `prec`-bit number.
    fn reference(case: usize, fun: usize, prec: usize) -> C {
        c(CASES[case].3[fun].0, CASES[case].3[fun].1, prec)
    }

    /// An exact ball for the point given by decimal literals.
    fn point(re: &str, im: &str) -> CBall<2> {
        CBall::exact(
            f::<mode::HalfEven>(re, 256).into_repr(),
            f::<mode::HalfEven>(im, 256).into_repr(),
        )
    }

    /// An exact ball for the point of `CASES[case]`.
    fn case_ball(case: usize) -> CBall<2> {
        point(CASES[case].1, CASES[case].2)
    }

    /// `|a − b|` as a magnitude.
    fn dist(a: &Repr<2>, b: &Repr<2>) -> Mag {
        Mag::from_repr(&(a - b))
    }

    /// Assert that the ball covers the value, allowing for the value's own rounding.
    fn covers(name: &str, got: &CBall<2>, want: &C) {
        let slack =
            |v: &Repr<2>| Mag::from_repr(v).mul(&Mag::from_repr(&Repr::<2>::new(IBig::ONE, -240)));
        assert!(
            dist(&got.re.mid, want.re()) <= got.re.rad.add(&slack(want.re())),
            "{name}: real part {:?} ± {:?}, expected {:?}",
            got.re.mid,
            got.re.rad,
            want.re()
        );
        assert!(
            dist(&got.im.mid, want.im()) <= got.im.rad.add(&slack(want.im())),
            "{name}: imaginary part {:?} ± {:?}, expected {:?}",
            got.im.mid,
            got.im.rad,
            want.im()
        );
    }

    /// Assert that both parts of `got` are within `2^(−bits)` of `want` (exactly, where `want` is
    /// zero).
    fn close(name: &str, got: &C, want: &C, bits: isize) {
        let tol =
            |v: &Repr<2>| Mag::from_repr(v).mul(&Mag::from_repr(&Repr::<2>::new(IBig::ONE, -bits)));
        if want.re().significand().is_zero() {
            assert!(
                got.re().significand().is_zero(),
                "{name}: real part {:?}, expected 0",
                got.re()
            );
        } else {
            assert!(
                dist(got.re(), want.re()) <= tol(want.re()),
                "{name}: real part {:?}, expected {:?}",
                got.re(),
                want.re()
            );
        }
        if want.im().significand().is_zero() {
            assert!(
                got.im().significand().is_zero(),
                "{name}: imaginary part {:?}, expected 0",
                got.im()
            );
        } else {
            assert!(
                dist(got.im(), want.im()) <= tol(want.im()),
                "{name}: imaginary part {:?}, expected {:?}",
                got.im(),
                want.im()
            );
        }
    }

    /// `√π` as a real complex number at precision `prec`.
    fn sqrt_pi(prec: usize) -> C {
        let ctx = Context::<mode::HalfEven>::new(prec);
        let pi = ctx.float().pi::<2>(None).value().into_repr();
        let root = Ball::<2>::exact(pi).sqrt(prec).unwrap().mid;
        C::from_parts(F::from_repr(root, ctx.float()), F::ZERO)
    }

    /// `G(v) = v√π·erfcx(v)` at precision `prec`, from the reference `erfcx`.
    fn g_reference(case: usize, prec: usize) -> C {
        let ctx = Context::<mode::HalfEven>::new(prec);
        let z = c::<mode::HalfEven>(CASES[case].1, CASES[case].2, prec);
        let prod = ctx.mul(&z, &reference(case, 2, prec)).unwrap().value();
        ctx.mul(&prod, &sqrt_pi(prec)).unwrap().value()
    }

    /// `F(v) = v√π·e^(−v²)·erfi(v)` at `v = iz`, from the reference identity
    /// `erfcx(z) = e^(z²) + F(iz)/(z√π)`.
    fn f_reference(case: usize, prec: usize) -> C {
        let ctx = Context::<mode::HalfEven>::new(prec);
        let z = c::<mode::HalfEven>(CASES[case].1, CASES[case].2, prec);
        let e = ctx
            .exp(&ctx.mul(&z, &z).unwrap().value(), None)
            .unwrap()
            .value();
        let diff = ctx.sub(&reference(case, 2, prec), &e).unwrap().value();
        let prod = ctx.mul(&diff, &z).unwrap().value();
        ctx.mul(&prod, &sqrt_pi(prec)).unwrap().value()
    }

    /// `T = Σ(−z²)ⁿ/(n!(2n+1))` at precision `prec`, from `erf(z) = (2/√π)·z·T`.
    fn t_reference(case: usize, prec: usize) -> C {
        let ctx = Context::<mode::HalfEven>::new(prec);
        let z = c::<mode::HalfEven>(CASES[case].1, CASES[case].2, prec);
        let num = ctx
            .mul(&reference(case, 0, prec), &sqrt_pi(prec))
            .unwrap()
            .value();
        let den = ctx.mul_real(&z, &F::from(2u8)).unwrap().value();
        ctx.div(&num, &den).unwrap().value()
    }

    #[test]
    fn sector_is_decided_on_the_exact_point() {
        let square = |z: &CBall<2>| z.sqr(64).unwrap();
        // on an anti-diagonal the point belongs to the real-axis side: the side the first
        // remainder bound was proven for
        let on_line = point("3", "3");
        assert_eq!(sector(&on_line, &square(&on_line)), Some(Sector::Real));
        let real_side = point("5", "4.9");
        assert_eq!(sector(&real_side, &square(&real_side)), Some(Sector::Real));
        let imag_side = point("4.9", "5");
        assert_eq!(sector(&imag_side, &square(&imag_side)), Some(Sector::Imag));

        // a ball whose radius reaches across the line is undecided; one clearly on a side is not
        let mut straddle = point("3", "3");
        straddle.re.rad = Mag::from_repr(&Repr::<2>::new(IBig::ONE, -8));
        assert_eq!(sector(&straddle, &square(&straddle)), None);
        let mut clear = point("3", "2");
        clear.im.rad = Mag::from_repr(&Repr::<2>::new(IBig::ONE, -8));
        assert_eq!(sector(&clear, &square(&clear)), Some(Sector::Real));
    }

    #[test]
    fn erfcx_series_engages_by_size() {
        // |z|² ≈ 49 puts the least term near 2^−70: out of reach at 160 bits, in reach at 53
        let case = idx("5+4.9j");
        assert!(g_asymptotic(&case_ball(case).sqr(160).unwrap(), 160)
            .unwrap()
            .is_none());
        let g = g_asymptotic(&case_ball(case).sqr(53).unwrap(), 53)
            .unwrap()
            .expect("converges at 53 bits");
        covers("G(5 + 4.9i)", &g, &g_reference(case, 93));

        // |z|² ≈ 68 leaves about 98 bits
        let case = idx("8+2j");
        assert!(g_asymptotic(&case_ball(case).sqr(160).unwrap(), 160)
            .unwrap()
            .is_none());
        let g = g_asymptotic(&case_ball(case).sqr(53).unwrap(), 53)
            .unwrap()
            .expect("converges at 53 bits");
        covers("G(8 + 2i)", &g, &g_reference(case, 93));

        // a large argument is in reach at any precision, on the anti-diagonal included
        let case = idx("30+30j");
        let g = g_asymptotic(&case_ball(case).sqr(400).unwrap(), 400)
            .unwrap()
            .expect("converges at 400 bits");
        covers("G(30 + 30i)", &g, &g_reference(case, 440));
    }

    #[test]
    fn erfi_series_engages_by_size() {
        // ν = Re(μ) = 399: the remainder bound delivers about 365 bits
        let case = idx("1+20j");
        let v2 = case_ball(case).sqr(69).unwrap().neg();
        let fctx = FloatCtxt::<mode::HalfEven>::new(69);
        let f = f_asymptotic(&v2, 69, &fctx, None)
            .unwrap()
            .expect("converges at 69 bits");
        covers("F(i·(1 + 20i))", &f, &f_reference(case, 109));
        let wide = FloatCtxt::<mode::HalfEven>::new(500);
        assert!(f_asymptotic(&v2, 500, &wide, None).unwrap().is_none());

        // ν = 91: about 79 bits
        let case = idx("3+10j");
        let v2 = case_ball(case).sqr(160).unwrap().neg();
        let wide = FloatCtxt::<mode::HalfEven>::new(160);
        assert!(f_asymptotic(&v2, 160, &wide, None).unwrap().is_none());

        // just across an anti-diagonal (ν ≈ 1) there is nothing to gain
        let v2 = point("4.9", "5").sqr(69).unwrap().neg();
        let fctx = FloatCtxt::<mode::HalfEven>::new(69);
        assert!(f_asymptotic(&v2, 20, &fctx, None).unwrap().is_none());
    }

    #[test]
    fn power_series_tail_covers_references() {
        for name in ["0.5+0.25j", "1+1j", "0.3-0.2j", "3+4j"] {
            let case = idx(name);
            let t = erf_series(&case_ball(case).sqr(69).unwrap(), 69).unwrap();
            covers(name, &t, &t_reference(case, 109));
        }
    }

    #[test]
    fn engine_covers_references() {
        // The callers run the engine with a guard (its kernels are near-correct at the working
        // precision); the guard is reproduced here.
        let p = 85;
        let ctx = Context::<mode::HalfEven>::new(p);
        let fctx = ctx.float();
        for (case, (name, x, _, _)) in CASES.iter().enumerate() {
            // the engine takes the (closed) right half-plane
            if x.starts_with('-') {
                continue;
            }
            let [erf, erfc, erfcx] = ctx
                .erf_engine::<2>(
                    &case_ball(case),
                    p,
                    &fctx,
                    None,
                    Wants {
                        erf: true,
                        erfc: true,
                        erfcx: true,
                    },
                )
                .unwrap();
            covers(&format!("erf({name})"), &erf.unwrap(), &reference(case, 0, 125));
            covers(&format!("erfc({name})"), &erfc.unwrap(), &reference(case, 1, 125));
            covers(&format!("erfcx({name})"), &erfcx.unwrap(), &reference(case, 2, 125));
        }
    }

    #[test]
    fn engine_folds_input_radius() {
        let p = 85;
        let ctx = Context::<mode::HalfEven>::new(p);
        let fctx = ctx.float();
        let rad = Mag::from_repr(&Repr::<2>::new(IBig::ONE, -40));
        let bound = Mag::from_repr(&Repr::<2>::new(IBig::ONE, -30));
        for name in ["0.5+0.25j", "8+2j", "1+20j", "30+30j"] {
            let case = idx(name);
            let mut z = case_ball(case);
            z.re.rad = rad;
            z.im.rad = rad;
            let [erf, erfc, erfcx] = ctx
                .erf_engine::<2>(
                    &z,
                    p,
                    &fctx,
                    None,
                    Wants {
                        erf: true,
                        erfc: true,
                        erfcx: true,
                    },
                )
                .unwrap();
            let results = [
                ("erf", 0, erf.unwrap()),
                ("erfc", 1, erfc.unwrap()),
                ("erfcx", 2, erfcx.unwrap()),
            ];
            for (what, fun, out) in results {
                covers(&format!("{what}({name})"), &out, &reference(case, fun, 125));
                // An input radius of 2^−40 is priced by the function's own conditioning — far
                // below what a mechanical propagation through the series' cancellation gives.
                assert!(
                    out.re.rad <= bound.mul(&Mag::from_repr(&out.re.mid)),
                    "{what}({name}): real radius {:?}",
                    out.re.rad
                );
                assert!(
                    out.im.rad <= bound.mul(&Mag::from_repr(&out.im.mid)),
                    "{what}({name}): imaginary radius {:?}",
                    out.im.rad
                );
            }
        }
    }

    #[test]
    fn saturation_gate_needs_the_real_axis_side() {
        for (p, x, y, expected) in [
            (20usize, "10", "0.1", true),
            (53usize, "10", "0.1", true),
            (53, "12", "0.5", true),
            (20, "6", "1", true),
            // e^−35/(|w|√π) is still far above half an ulp of 1 at 53 bits
            (53, "6", "1", false),
            (20, "2", "0.1", false),
            // on an anti-diagonal Re(w²) = 0
            (53, "3", "3", false),
            // the imaginary-axis side has no such bound
            (53, "0.1", "10", false),
        ] {
            let ctx = Context::<mode::HalfEven>::new(p);
            let w = c::<mode::HalfEven>(x, y, p);
            assert_eq!(
                ctx.erfc_below_ulp::<2>(&w),
                expected,
                "erfc({x} + {y}i) below half an ulp at p = {p}"
            );
        }
    }

    fn public_values_match_references_at(p: usize, bits: isize) {
        let ctx = Context::<mode::HalfEven>::new(p);
        for (case, (name, x, y, _)) in CASES.iter().enumerate() {
            let z = c::<mode::HalfEven>(x, y, p);
            for (fun, what) in ["erf", "erfc", "erfcx", "erfi"].iter().enumerate() {
                let got = match fun {
                    0 => ctx.erf::<2>(&z, None),
                    1 => ctx.erfc::<2>(&z, None),
                    2 => ctx.erfcx::<2>(&z, None),
                    _ => ctx.erfi::<2>(&z, None),
                }
                .unwrap()
                .value();
                close(&format!("{what}({name}) at p = {p}"), &got, &reference(case, fun, p), bits);
            }
        }
    }

    #[test]
    fn public_values_match_references() {
        public_values_match_references_at(200, 185);
    }

    /// Past 512 bits the square of an inexact input's significand no longer fits a double: the
    /// series budget must be estimated from the argument's magnitude, not rejected as unbounded.
    #[test]
    fn wide_significands_are_not_mistaken_for_huge_arguments() {
        public_values_match_references_at(600, 240);
    }

    /// The verdict of each rounding mode on `s·n + σ·δ`: a nonzero integer `n` (`1` or `2`) plus
    /// a residual `δ > 0` of sign `σ` below half an ulp. Stated from the order of the candidates
    /// alone — the integer and its two `p`-bit neighbors — independently of the implementation.
    fn endpoint(tag: &str, n: i64, s: Sign, sigma: Sign, p: usize) -> Repr<2> {
        let unlim = FloatCtxt::<mode::HalfEven>::new(0);
        let sum = |terms: &[(i64, isize)]| -> Repr<2> {
            terms
                .iter()
                .fold(F::ZERO, |acc, &(m, e)| {
                    acc + FBig::<mode::HalfEven, 2>::from_repr(
                        Repr::<2>::new(IBig::from(m), e),
                        unlim,
                    )
                })
                .into_repr()
        };
        let (signed, sign) = (n * s, 1i64 * s);
        // the spacing is 2^(lead − p) away from zero and one power narrower toward it
        let lead = if n == 1 { 1 } else { 2 };
        let integer = sum(&[(signed, 0)]);
        let away = sum(&[(signed, 0), (sign, lead - p as isize)]);
        let toward = sum(&[(signed, 0), (-sign, lead - 1 - p as isize)]);
        match tag {
            "HalfEven" | "HalfAway" => integer,
            "Up" => match (sigma, s) {
                (Sign::Positive, Sign::Positive) => away,
                (Sign::Positive, _) => toward,
                _ => integer,
            },
            "Down" => match (sigma, s) {
                (Sign::Negative, Sign::Positive) => toward,
                (Sign::Negative, _) => away,
                _ => integer,
            },
            "Zero" => match (sigma, s) {
                (a, b) if a != b => toward,
                _ => integer,
            },
            "Away" => match (sigma, s) {
                (a, b) if a == b => away,
                _ => integer,
            },
            _ => unreachable!(),
        }
    }

    fn saturation_endpoints_in<M: ErrorBounds>() {
        let tag = core::any::type_name::<M>();
        let tag = tag.rsplit(':').next().unwrap();
        let p = 53;
        let ctx = Context::<M>::new(p);
        let lit = |s: &str| f::<M>(s, p).into_repr();
        let check = |what: &str, got: &CBig<M, 2>, re: Repr<2>, im: Repr<2>| {
            assert_eq!(*got.re(), re, "{tag} {what}: real part");
            assert_eq!(*got.im(), im, "{tag} {what}: imaginary part");
        };
        let plus = Sign::Positive;
        let minus = Sign::Negative;

        // erf(10 + 0.125i) = (1 + δ) + 1.248…e−45·i
        let z = c::<M>("10", "0.125", p);
        check(
            "erf(10 + 0.125i)",
            &ctx.erf::<2>(&z, None).unwrap().value(),
            endpoint(tag, 1, plus, plus, p),
            lit(
                "1.248357573541988674102449466171934540619291640476656296546864206032795436717e-45",
            ),
        );
        // erf(−10 − 0.125i) = −erf(10 + 0.125i): the odd image is rounded as its own value
        let z = c::<M>("-10", "-0.125", p);
        check(
            "erf(-10 - 0.125i)",
            &ctx.erf::<2>(&z, None).unwrap().value(),
            endpoint(tag, 1, minus, minus, p),
            lit("-1.248357573541988674102449466171934540619291640476656296546864206032795436717e-45"),
        );
        // erf(12 + 0.5i) = (1 − δ) − 8.721…e−65·i
        let z = c::<M>("12", "0.5", p);
        check(
            "erf(12 + 0.5i)",
            &ctx.erf::<2>(&z, None).unwrap().value(),
            endpoint(tag, 1, plus, minus, p),
            lit("-8.721252708374338129901049628692939570099907718488405766932345383837316440550e-65"),
        );

        // erfc(−w) = 2 − erfc(w)
        let z = c::<M>("-10", "-0.125", p);
        check(
            "erfc(-10 - 0.125i)",
            &ctx.erfc::<2>(&z, None).unwrap().value(),
            endpoint(tag, 2, plus, plus, p),
            lit(
                "1.248357573541988674102449466171934540619291640476656296546864206032795436717e-45",
            ),
        );
        let z = c::<M>("-12", "-0.5", p);
        check(
            "erfc(-12 - 0.5i)",
            &ctx.erfc::<2>(&z, None).unwrap().value(),
            endpoint(tag, 2, plus, minus, p),
            lit("-8.721252708374338129901049628692939570099907718488405766932345383837316440550e-65"),
        );

        // erfi(0.125 + 10i) = −i·erf(−10 + 0.125i) = 1.248…e−45 + (1 + δ)·i
        let z = c::<M>("0.125", "10", p);
        check(
            "erfi(0.125 + 10i)",
            &ctx.erfi::<2>(&z, None).unwrap().value(),
            lit(
                "1.248357573541988674102449466171934540619291640476656296546864206032795436717e-45",
            ),
            endpoint(tag, 1, plus, plus, p),
        );
        // erfi(−0.125 − 10i) = −erfi(0.125 + 10i)
        let z = c::<M>("-0.125", "-10", p);
        check(
            "erfi(-0.125 - 10i)",
            &ctx.erfi::<2>(&z, None).unwrap().value(),
            lit("-1.248357573541988674102449466171934540619291640476656296546864206032795436717e-45"),
            endpoint(tag, 1, minus, minus, p),
        );
        // erfi(0.5 + 12i) = i·conj(erf(12 + 0.5i)) = −8.721…e−65 + (1 − δ)·i
        let z = c::<M>("0.5", "12", p);
        check(
            "erfi(0.5 + 12i)",
            &ctx.erfi::<2>(&z, None).unwrap().value(),
            lit("-8.721252708374338129901049628692939570099907718488405766932345383837316440550e-65"),
            endpoint(tag, 1, plus, minus, p),
        );
        // erfi(−0.5 − 12i) = −erfi(0.5 + 12i)
        let z = c::<M>("-0.5", "-12", p);
        check(
            "erfi(-0.5 - 12i)",
            &ctx.erfi::<2>(&z, None).unwrap().value(),
            lit(
                "8.721252708374338129901049628692939570099907718488405766932345383837316440550e-65",
            ),
            endpoint(tag, 1, minus, plus, p),
        );
    }

    #[test]
    fn saturation_endpoints_in_every_mode() {
        saturation_endpoints_in::<mode::HalfEven>();
        saturation_endpoints_in::<mode::HalfAway>();
        saturation_endpoints_in::<mode::Zero>();
        saturation_endpoints_in::<mode::Down>();
        saturation_endpoints_in::<mode::Up>();
        saturation_endpoints_in::<mode::Away>();
    }

    /// A reflection or a rotation applied to the rounded result would round the affected part in
    /// the mirrored direction under `Up`/`Down`: the mode-`M` result must be the per-part `M`
    /// re-rounding of a high-precision value of the *final* function.
    fn symmetries_round_the_final_value_in<M: ErrorBounds>() {
        let p = 20;
        let ctx = Context::<M>::new(p);
        let conv = |v: &F| {
            FBig::<M, 2>::from_repr(v.repr().clone(), FloatCtxt::<M>::new(0))
                .with_precision(p)
                .value()
        };
        macro_rules! check {
            ($f:ident, $x:expr, $y:expr) => {{
                let got = ctx.$f::<2>(&c::<M>($x, $y, p), None).unwrap().value();
                let hi = c::<mode::HalfEven>($x, $y, 400).$f();
                let (re, im) = hi.into_parts();
                let expect = CBig::<M, 2>::from_parts(conv(&re), conv(&im));
                assert!(
                    got == expect,
                    "{}({} + {}i) in {}: {got:?}, expected {expect:?}",
                    stringify!($f),
                    $x,
                    $y,
                    core::any::type_name::<M>()
                );
            }};
        }
        // erf: reflection; erfc, erfcx: reflection and the imaginary axis; erfi: rotation,
        // reflected rotation, and the imaginary axis
        for (x, y) in [
            ("-0.5", "0.25"),
            ("-0.5", "-0.25"),
            ("-2", "1.5"),
            ("-0.125", "3"),
        ] {
            check!(erf, x, y);
            check!(erfc, x, y);
            check!(erfcx, x, y);
            check!(erfi, x, y);
        }
        for (x, y) in [
            ("0", "1.5"),
            ("-0", "-2.5"),
            ("0.5", "0.25"),
            ("0.5", "-0.25"),
        ] {
            check!(erf, x, y);
            check!(erfc, x, y);
            check!(erfcx, x, y);
            check!(erfi, x, y);
        }
    }

    #[test]
    fn symmetries_round_the_final_value_in_every_mode() {
        symmetries_round_the_final_value_in::<mode::HalfEven>();
        symmetries_round_the_final_value_in::<mode::HalfAway>();
        symmetries_round_the_final_value_in::<mode::Zero>();
        symmetries_round_the_final_value_in::<mode::Down>();
        symmetries_round_the_final_value_in::<mode::Up>();
        symmetries_round_the_final_value_in::<mode::Away>();
    }

    #[test]
    fn special_values() {
        let ctx = Context::<mode::HalfEven>::new(53);
        let tiny = f::<mode::HalfEven>("0.1", 53);
        let mk = |re: F, im: F| C::from_parts(re, im);
        let sign = |v: &Repr<2>| v.sign();

        // erf(±∞ + iy) = ±1 + i·0 (the zero carries the sign of y), exact
        for (z, one, y_sign) in [
            (mk(F::INFINITY, tiny.clone()), F::ONE, Sign::Positive),
            (mk(F::INFINITY, -tiny.clone()), F::ONE, Sign::Negative),
            (mk(F::NEG_INFINITY, tiny.clone()), -F::ONE, Sign::Positive),
            (mk(F::NEG_INFINITY, -tiny.clone()), -F::ONE, Sign::Negative),
        ] {
            let Approximation::Exact(v) = ctx.erf::<2>(&z, None).unwrap() else {
                panic!("erf at an infinite real part must be exact")
            };
            assert_eq!(v.re(), one.repr());
            assert!(v.im().significand().is_zero() && sign(v.im()) == y_sign);

            // erfc: 0 on the right, 2 on the left; the zero carries the negated sign of y
            let Approximation::Exact(v) = ctx.erfc::<2>(&z, None).unwrap() else {
                panic!("erfc at an infinite real part must be exact")
            };
            let expected = if one == F::ONE { F::ZERO } else { F::from(2u8) };
            assert_eq!(v.re(), expected.repr());
            assert!(v.im().significand().is_zero() && sign(v.im()) == -y_sign);

            // erfcx: +0 − i·0 on the right, ∞ on the left
            match ctx.erfcx::<2>(&z, None).unwrap() {
                Approximation::Exact(v) if one == F::ONE => {
                    assert!(v.re().significand().is_zero() && sign(v.re()) == Sign::Positive);
                    assert!(v.im().significand().is_zero() && sign(v.im()) == -y_sign);
                }
                Approximation::Exact(v) => {
                    assert!(v.re().is_infinite() && v.im().significand().is_zero())
                }
                other => panic!("erfcx at an infinite real part must be exact: {other:?}"),
            }

            // erfi(±∞ + iy) = ∞
            let Approximation::Exact(v) = ctx.erfi::<2>(&z, None).unwrap() else {
                panic!("erfi at an infinite real part must be exact")
            };
            assert!(v.re().is_infinite() && v.im().significand().is_zero());
        }

        // an infinite imaginary part has no limit
        for z in [
            mk(tiny.clone(), F::INFINITY),
            mk(tiny.clone(), F::NEG_INFINITY),
            mk(F::INFINITY, F::INFINITY),
            mk(F::ZERO, F::INFINITY),
        ] {
            assert_eq!(ctx.erf::<2>(&z, None), Err(FpError::Indeterminate));
            assert_eq!(ctx.erfc::<2>(&z, None), Err(FpError::Indeterminate));
            assert_eq!(ctx.erfcx::<2>(&z, None), Err(FpError::Indeterminate));
            assert_eq!(ctx.erfi::<2>(&z, None), Err(FpError::Indeterminate));
        }

        // zero, through the float kernels' own exact values
        let zero = c::<mode::HalfEven>("0", "0", 53);
        assert!(zero.erf() == zero && zero.erfi() == zero);
        assert!(zero.erfc() == C::ONE && zero.erfcx() == C::ONE);
    }

    /// Only the requested function is built: `erfcx` of a large argument is an ordinary number
    /// even though the `e^{−z²}` that `erfc` and `erf` are made from is below the exponent range.
    #[test]
    fn erfcx_does_not_need_the_underflowing_exponential() {
        let p = 53;
        let ctx = Context::<mode::HalfEven>::new(p);
        let z = C::from_parts(
            F::from_repr(Repr::<2>::new(IBig::ONE, 80), ctx.float()),
            f::<mode::HalfEven>("1", p),
        );
        let erfcx = ctx.erfcx::<2>(&z, None).unwrap().value();
        // erfcx(z) = G(z)/(z√π) with G(z) = 1 − O(1/z²)
        let one = c::<mode::HalfEven>("1", "0", p);
        let want = ctx
            .div(&one, &ctx.mul(&z, &sqrt_pi(p)).unwrap().value())
            .unwrap()
            .value();
        close("erfcx(2^80 + i)", &erfcx, &want, 50);
        assert!(matches!(ctx.erfc::<2>(&z, None), Err(FpError::Underflow(_))));
    }

    /// The exponentially small pieces of the asymptotic regime can be below the exponent range:
    /// they are negligible then, not errors.
    #[test]
    fn vanishing_exponentials_are_not_errors() {
        let p = 53;
        let ctx = Context::<mode::HalfEven>::new(p);
        let huge = F::from_repr(Repr::<2>::new(IBig::ONE, 40), ctx.float());
        let one = f::<mode::HalfEven>("1", p);
        // the remainder piece e^(N − ν) of the imaginary-axis kernel: erfi(2^40 + i) is of
        // size e^(2^80) and overflows
        let z = C::from_parts(huge.clone(), one.clone());
        assert_eq!(ctx.erfi::<2>(&z, None), Err(FpError::Overflow(Sign::Positive)));
        // erfcx(1 − 2^40·i) = e^(z²) + F(iz)/(z√π): the exponential is gone, the algebraic piece
        // is about i/(2^40·√π)
        let z = C::from_parts(one, -huge);
        let erfcx = ctx.erfcx::<2>(&z, None).unwrap().value();
        // (4.67e−25 + 5.13e−13·i, against an independent evaluation)
        let (re, im) = (erfcx.re().log2_bounds(), erfcx.im().log2_bounds());
        assert!(-81.5 < re.0 && re.1 < -80.5 && -41.5 < im.0 && im.1 < -40.5, "{erfcx:?}");
    }

    #[test]
    fn axis_results_come_from_the_float_kernels() {
        let ctx = Context::<mode::HalfEven>::new(53);
        let fctx = ctx.float();
        // split a complex result into its two float results, flags included
        let parts = |r: CfpResult<mode::HalfEven, 2>| -> (Rounded<F>, Rounded<F>) {
            match r.unwrap() {
                Approximation::Exact(v) => {
                    let (re, im) = v.into_parts();
                    (Approximation::Exact(re), Approximation::Exact(im))
                }
                Approximation::Inexact(v, (a, b)) => {
                    let (re, im) = v.into_parts();
                    (Approximation::Inexact(re, a), Approximation::Inexact(im, b))
                }
            }
        };
        // (only the values are compared: `combine_parts` reports an all-`NoOp` pair as `Exact`)
        let run = |r: Result<Rounded<F>, FpError>| r.unwrap().value();

        // the real axis: z = x ± i·0
        for x in ["0.75", "2", "-3", "-0.125"] {
            for zero in [Repr::zero(), Repr::neg_zero()] {
                let xf = f::<mode::HalfEven>(x, 53);
                let z = C::from_parts(xf.clone(), F::from_repr(zero.clone(), ctx.float()));

                let (re, im) = parts(ctx.erf::<2>(&z, None));
                assert_eq!(re.value(), run(fctx.erf::<2>(xf.repr(), None)));
                assert_eq!(*im.value().repr(), zero);

                let (re, im) = parts(ctx.erfc::<2>(&z, None));
                assert_eq!(re.value(), run(fctx.erfc::<2>(xf.repr(), None)));
                assert_eq!(*im.value().repr(), -zero.clone());

                let (re, im) = parts(ctx.erfcx::<2>(&z, None));
                assert_eq!(re.value(), run(fctx.erfcx::<2>(xf.repr(), None)));
                // erfcx decreases along the whole real axis (erfcx′ = 2x·erfcx − 2/√π < 0 on
                // either side of zero), so the imaginary part always carries −sign(y)
                assert_eq!(*im.value().repr(), -zero.clone());

                let (re, im) = parts(ctx.erfi::<2>(&z, None));
                assert_eq!(re.value(), run(fctx.erfi::<2>(xf.repr(), None)));
                assert_eq!(*im.value().repr(), zero);
            }
        }

        // the imaginary axis: z = ±0 + iy
        for y in ["1.5", "-2.5"] {
            for zero in [Repr::zero(), Repr::neg_zero()] {
                let yf = f::<mode::HalfEven>(y, 53);
                let z = C::from_parts(F::from_repr(zero.clone(), ctx.float()), yf.clone());

                let (re, im) = parts(ctx.erf::<2>(&z, None));
                assert_eq!(*re.value().repr(), zero);
                assert_eq!(im.value(), run(fctx.erfi::<2>(yf.repr(), None)));

                // erfc(iy) = 1 − i·erfi(y): the part −erfi(y) is erfi evaluated at −y
                let (re, im) = parts(ctx.erfc::<2>(&z, None));
                assert_eq!(re.value(), F::ONE);
                assert_eq!(im.value(), run(fctx.erfi::<2>((-yf.clone()).repr(), None)));

                let (re, im) = parts(ctx.erfi::<2>(&z, None));
                assert_eq!(*re.value().repr(), zero);
                assert_eq!(im.value(), run(fctx.erf::<2>(yf.repr(), None)));
            }
        }

        // erfcx on the imaginary axis has no real-axis counterpart; it agrees with the table
        let case = idx("2j");
        let z = C::from_parts(F::ZERO, f::<mode::HalfEven>("2", 53));
        close(
            "erfcx(2i)",
            &ctx.erfcx::<2>(&z, None).unwrap().value(),
            &reference(case, 2, 93),
            48,
        );
    }

    /// `erfcx` exactly on the imaginary axis is evaluated as `e^{−y²} − i·F(y²)/(y√π)`: the
    /// sector formula cannot certify the real part there (its two terms are of order `1/y` and
    /// cancel down to `e^{−y²}`), which used to send the evaluation into the power series at its
    /// full cancellation budget. One attempt of the loop now, and the values against an
    /// independent evaluation. A negative zero real part is the same point (through the
    /// reflection branch of the loop); `−iy` is the conjugate.
    #[cfg(feature = "std")]
    #[test]
    fn erfcx_on_the_imaginary_axis_needs_no_cancellation_budget() {
        use crate::ziv::LAST_ZIV_RETRIES;
        let p = 53;
        let ctx = Context::<mode::HalfEven>::new(p);
        // (|y|, Re erfcx(iy), −Im erfcx(iy)) for y > 0
        for (y, re, mag) in [
            ("4", "0.000000112535174719259114513775", "0.145953589900152783265217"),
            ("20", "1.91516959671400569501984e-174", "0.028244874092056703036084"),
            ("60", "3.46629202763342179281765e-1564", "0.00940446626474489440116096"),
        ] {
            for (neg_zero, neg_y) in [(false, false), (true, false), (false, true)] {
                let zero = if neg_zero {
                    Repr::neg_zero()
                } else {
                    Repr::zero()
                };
                let yv = if neg_y {
                    format!("-{y}")
                } else {
                    y.to_string()
                };
                let z = C::from_parts(F::from_repr(zero, ctx.float()), f::<mode::HalfEven>(&yv, p));
                LAST_ZIV_RETRIES.with(|c| c.set(usize::MAX));
                let erfcx = ctx.erfcx::<2>(&z, None).unwrap().value();
                assert_eq!(LAST_ZIV_RETRIES.with(|c| c.get()), 0, "erfcx({yv}i) took retries");
                let im = if neg_y {
                    mag.to_string()
                } else {
                    format!("-{mag}")
                };
                let want = c::<mode::HalfEven>(re, &im, p);
                close(&format!("erfcx({yv}i)"), &erfcx, &want, 46);
            }
        }
    }

    #[cfg(feature = "std")]
    #[test]
    fn ziv_few_retries_for_typical_inputs() {
        let ctx = Context::<mode::HalfEven>::new(53);
        // one point per regime: the power series, both asymptotic series, a reflection, a rotation
        for (x, y) in [
            ("0.5", "0.3"),
            ("5", "4.9"),
            ("8", "2"),
            ("1", "20"),
            ("-0.5", "0.25"),
            ("0.5", "-0.25"),
        ] {
            let z = c::<mode::HalfEven>(x, y, 53);
            macro_rules! few {
                ($f:ident) => {{
                    LAST_ZIV_RETRIES.with(|c| c.set(usize::MAX));
                    drop(ctx.$f::<2>(&z, None));
                    let retries = LAST_ZIV_RETRIES.with(|c| c.get());
                    assert!(
                        retries <= 1,
                        concat!(stringify!($f), "({} + {}i) took {} retries"),
                        x,
                        y,
                        retries
                    );
                }};
            }
            few!(erf);
            few!(erfc);
            few!(erfcx);
            few!(erfi);
        }
    }

    #[test]
    fn deep_wedge_arguments_are_rejected() {
        // 200 + 200.3i lies just across an anti-diagonal: the imaginary-axis series delivers
        // about 137 bits there (against 200 asked for), and the power series would need a
        // six-figure cancellation budget
        let ctx = Context::<mode::HalfEven>::new(200);
        let z = c::<mode::HalfEven>("200", "200.3", 200);
        assert_eq!(ctx.erf::<2>(&z, None), Err(FpError::Indeterminate));
        assert_eq!(ctx.erfc::<2>(&z, None), Err(FpError::Indeterminate));
        assert_eq!(ctx.erfcx::<2>(&z, None), Err(FpError::Indeterminate));
        // erfi turns the argument onto the other side of the diagonal, where the series applies
        assert!(ctx.erfi::<2>(&z, None).is_ok());
    }

    /// A point across the anti-diagonal whose `Re(iz)² = 200` is a fair fraction of the
    /// precision is still reached by the imaginary-axis series, far from the axis: its remainder
    /// is `4c^(N+1)|t_N| + 4c(ν+1)²e^(−ν)` with `c^(N+1)|t_N| = c·(½)_N/ν^N` (values against an
    /// independent evaluation).
    #[test]
    fn near_diagonal_arguments_are_reached_by_the_series() {
        let p = 200;
        let ctx = Context::<mode::HalfEven>::new(p);
        let z = c::<mode::HalfEven>("200", "200.5", p);
        let erf = ctx.erf::<2>(&z, None).unwrap().value();
        let want = c::<mode::HalfEven>(
            "1.101782950765189000494373135302549965295731710102949101843824534041728092208e84",
            "1.484194701029738711477834633316602264323568706940057456037740459583879504239e84",
            p,
        );
        close("erf(200 + 200.5i)", &erf, &want, 180);
        let erfc = ctx.erfc::<2>(&z, None).unwrap().value();
        let want = c::<mode::HalfEven>(
            "-1.101782950765189000494373135302549965295731710102949101843824534041728092208e84",
            "-1.484194701029738711477834633316602264323568706940057456037740459583879504239e84",
            p,
        );
        close("erfc(200 + 200.5i)", &erfc, &want, 180);
        let erfcx = ctx.erfcx::<2>(&z, None).unwrap().value();
        let want = c::<mode::HalfEven>(
            "0.0014069609968240026677436123927695679447666483482150762568201418915349574020347075",
            "-0.0014104608124669810568658349218290081003406687104644376096910449397226091663345085",
            p,
        );
        close("erfcx(200 + 200.5i)", &erfcx, &want, 180);
    }

    #[test]
    #[should_panic(expected = "precision cannot be 0")]
    fn unlimited_precision_panics() {
        let z = c::<mode::HalfEven>("0.5", "0.25", 53);
        let _result = Context::<mode::HalfEven>::new(0).erf::<2>(&z, None);
    }

    /// The bit-pattern powers behind the series budget, at their special bounds: the zero and
    /// infinite logarithms of `0` and `∞`, the subnormal range, and the negative fractions.
    #[test]
    fn power_helpers_cover_the_special_bounds() {
        assert_eq!(two_pow_f64(0), 1.0);
        assert_eq!(two_pow_f64(10), 1024.0);
        assert_eq!(two_pow_f64(-1), 0.5);
        assert_eq!(two_pow_f64(-1022), 2f64.powi(-1022));
        assert_eq!(two_pow_f64(-1074), f64::from_bits(1));
        assert_eq!(two_pow_f64(-1075), 0.0);
        assert!(two_pow_f64(1024).is_infinite());
        assert_eq!(floor_i32(3.75), 3);
        assert_eq!(floor_i32(-3.75), -4);
        assert_eq!(floor_i32(-4.0), -4);
        assert_eq!(floor_i32(f32::NEG_INFINITY), i32::MIN);
        assert_eq!(floor_i32(f32::INFINITY), i32::MAX);
        assert_eq!(square_lb(f32::NEG_INFINITY), 0.0);
        assert_eq!(sqr_f64::<2>(&Repr::<2>::zero()), 0.0);
        // 3 = 1.1b with log₂ 3 ∈ (1.5849622, 1.5849627): 9 ≤ 2^(2·3.1699254) ≤ 8·(1 + 0.1699254)
        let three = Repr::<2>::new(IBig::from(3u8), 0);
        let bound = sqr_f64::<2>(&three);
        assert!((9.0..=8.0 * 1.17).contains(&bound), "{bound}");
        assert_eq!(square_lb(three.log2_bounds().0), 8.0);
    }
}
