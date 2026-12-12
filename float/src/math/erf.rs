//! Error functions — `erf`, `erfc`, `erfcx` and `erfi`:
//!
//! | function | definition | note |
//! |---|---|---|
//! | `erf(x)` | `(2/√π)·∫₀ˣ e^{−t²}dt` | |
//! | `erfc(x)` | `1 − erf(x) = (2/√π)·∫ₓ^∞ e^{−t²}dt` | complementary |
//! | `erfcx(x)` | `e^{x²}·erfc(x)` | *scaled* complementary: stays in range where `erfc` underflows |
//! | `erfi(x)` | `−i·erf(ix) = (2/√π)·∫₀ˣ e^{t²}dt` | imaginary error function |
//!
//! `erf` and `erfi` are odd; all four are entire. Each is evaluated through the Ziv loop with mechanically
//! tracked ball radii, so the results are correctly rounded in every mode. Values that saturate
//! at `±1` (or at `2`, for `erfc` on the negative side) short-circuit to the mode-aware endpoint
//! before the loop, the way `tanh` does: the loop cannot certify a mid that collapses onto an
//! integer sitting on a directed rounding boundary.
//!
//! # Kernels
//!
//! * **Maclaurin series** (moderate `|x|`): `erf(x) = (2/√π)·x·T` and `erfi(x) = (2/√π)·x·T′`
//!   with `T = Σ(−x²)ⁿ/(n!(2n+1))` and `T′ = Σ(x²)ⁿ/(n!(2n+1))`. The term ratio decreases
//!   monotonically, which gives a geometric tail bound. The alternating series loses about
//!   `1.5·x²` bits to cancellation (its largest term is near `e^{x²}`), so when it stands in for
//!   an asymptotic kernel it runs at a correspondingly elevated precision.
//! * **Asymptotic series** (large `|x|`): with `U(y) = Σ(½)ₖyᵏ = 1 + ½y + ¾y² + …`,
//!   `erfcx(x) ≈ (1/(x√π))·U(−1/x²)` and `e^{−x²}·erfi(x) ≈ (1/(x√π))·U(1/x²)`. Both are
//!   divergent; each is truncated at or before its least term, with a proven remainder bound
//!   derived on the kernels. The bounds deliver about `1.44·x²` bits, so a kernel that cannot
//!   reach the working precision hands the argument back to the series.
//!
//! ```
//! # use core::str::FromStr;
//! # use dashu_base::ParseError;
//! # use dashu_float::DBig;
//! let x = DBig::from_str("0.5000000")?;
//! assert_eq!(x.erf(), DBig::from_str("0.52049988")?);
//! assert_eq!(x.erfc(), DBig::from_str("0.47950012")?);
//! # Ok::<(), ParseError>(())
//! ```

use crate::{
    ball::{ulp_mag, ulps, Ball},
    cmp::repr_cmp_same_base,
    error::{assert_limited_precision, FpError},
    fbig::FBig,
    mag::Mag,
    math::{
        cache::{reborrow_cache, ConstCache},
        FpResult,
    },
    repr::{Context, Repr, Word},
    round::{mode, ErrorBounds, Round},
};
use dashu_base::{Approximation::*, EstimatedLog2, Sign};
use dashu_int::IBig;

impl<R: Round> Context<R> {
    /// `(√π, 2/√π)` as balls at the working precision.
    ///
    /// π comes from the cache (or is computed once). Like `atan`, an inexact π is given an 8-ulp
    /// radius rather than the single ulp its rounding flag suggests: the bound is what the cached
    /// value is guaranteed to hold, independent of the flag.
    fn error_constants<const B: Word>(
        &self,
        mut cache: Option<&mut ConstCache>,
    ) -> Result<[Ball<B>; 2], FpError> {
        let wp = self.precision;
        let sqrt_pi = match self.pi::<B>(reborrow_cache(&mut cache)) {
            Exact(f) => Ball::exact(f.into_repr()).sqrt(wp)?,
            Inexact(f, _) => {
                let rad = ulps::<B>(&f.repr, wp, 8);
                Ball::with_error(f.into_repr(), rad).sqrt(wp)?
            }
        };
        let two = Ball::exact_int(IBig::from(2), wp);
        let two_over_sqrt_pi = two.div(&sqrt_pi, wp)?;
        Ok([sqrt_pi, two_over_sqrt_pi])
    }

    /// Near-correct Maclaurin sum `T` for `erf(x) = (2/√π)·x·T` (`minus`) or
    /// `erfi(x) = (2/√π)·x·T` (`!minus`): `T = Σ tₙ` with `t₀ = 1`,
    /// `tₙ₊₁ = tₙ·(∓x²)(2n+1)/((n+1)(2n+3))`.
    ///
    /// # Tail bound
    /// `|tₘ₊₁/tₘ| = |x²|·(2m+1)/((m+1)(2m+3))`, and `(2m+1)/((m+1)(2m+3))` decreases in `m`, so
    /// for `m ≥ k` every ratio is at most `rₖ = |x²|(2k+1)/((k+1)(2k+3))` and the terms from `tₖ`
    /// on sum to at most `|tₖ|·(1 + rₖ + rₖ² + …) = |tₖ|/(1 − rₖ)`.
    ///
    /// That bound is compared against the ulp of the *result* `v = x·T·(2/√π)`, not of `T`: for
    /// small `x` the result is far smaller than `T`. On the range the kernel is relied on for its
    /// accuracy (`|x| ≤ 2`), `T` lies in `[0.44, 1.13]`, so `|v| ≥ 0.44·|x|` and `v` keeps at
    /// least the leading digit of `x`, i.e. `ulp(v) ≥ B^(lead(x) − 1 − wp)` where `lead(x)` is
    /// `⌊log_B|x|⌋ + 1`. It therefore suffices that `4·|x|·|tₖ|/(1 − rₖ)` stays below that bound
    /// (the factor `2/√π < 2` is folded into the 4).
    fn erf_series_ball<const B: Word>(&self, x: &Ball<B>, minus: bool) -> Result<Ball<B>, FpError> {
        let wp = self.precision;
        let one = Ball::exact_int(IBig::ONE, wp);
        // An `x²` below the smallest exponent (so `|x| < B^(isize::MIN/2)`) makes every omitted
        // term smaller than any ulp of the result as well: `T = 1` is exact for all purposes.
        let x2 = match x.sqr(wp) {
            Ok(x2) => x2,
            Err(FpError::Underflow(_)) => return Ok(one),
            Err(e) => return Err(e),
        };
        let arg = if minus { -x2.clone() } else { x2.clone() };
        let x2_mag = x2.mag();
        let x_mag = x.mag();
        let lead = x.mid.exponent().saturating_add(x.mid.digits() as isize);
        let ulp_lb = Mag::from_repr_lower(&Repr::<B>::new(
            IBig::ONE,
            lead.saturating_sub(wp.saturating_add(1) as isize),
        ));
        let mut term = one.clone();
        let mut sum = one;
        let mut k = 0usize;
        loop {
            // tₖ = tₖ₋₁ · (∓x²) · (2k−1) / (k(2k+1))
            k += 1;
            term = term.mul(&arg, wp)?.scale_int(&IBig::from(2 * k - 1), wp)?;
            term = term.div_int_product(k, 2 * k + 1, wp)?;
            // rₖ = |x²|(2k+1)/((k+1)(2k+3)); a ratio of 1 or more gives an infinite tail: keep going.
            // The denominator is bounded from below, so that the quotient stays an upper bound
            // of the true ratio even when it is wider than a `Word`.
            let ratio = x2_mag
                .mul(&Mag::from_int(&IBig::from(2 * k + 1)))
                .div(&Mag::from_int_lower(&(IBig::from(k + 1) * (2 * k + 3))));
            let tail = term.mag().div(&Mag::ONE.sub_down(&ratio));
            if tail.mul(&x_mag).mul2().mul2() <= ulp_lb {
                sum.add_error(tail);
                return Ok(sum);
            }
            sum = sum.add(&term, wp)?;
        }
    }

    /// Near-correct `S = x√π·erfcx(x)` for `x > 0` by the asymptotic series
    /// `U(y) = 1 + ½y + ¾y² + …` with `y = −1/x²`, or `None` when its terms start growing
    /// before the working precision is reached.
    ///
    /// # Remainder
    /// Write `F(x) = x√π·erfcx(x)`. Substituting `t² = x² + ρ` in `erfc` gives, for `x > 0`,
    /// `F(x) = ∫₀^∞ e^{−ρ}(1 − yρ)^(−½) dρ`. Expanding `(1 − yρ)^(−½) = Σ (½)ₖ(yρ)ᵏ/k!` and
    /// integrating term by term (`∫₀^∞ e^{−ρ}ρᵏdρ = k!`) yields `F ~ Σ(½)ₖyᵏ`, i.e. the terms
    /// `tₖ` of this loop. For the remainder, the Taylor integral formula applied to
    /// `s ↦ (1 − s)^(−½)` gives
    /// `r_N(s) = (sᴺ/(N−1)!)∫₀¹(1−u)^(N−1)(½)ₙ(1−us)^(−N−½)du`, and `y < 0` makes
    /// `|1 − uyρ| ≥ 1` for `u, ρ ∈ [0,1]`, so `|r_N(yρ)| ≤ (½)ₙ|yρ|ᴺ/N!` and
    /// `|F − Σ_{k<N}tₖ| ≤ (½)ₙ|y|ᴺ = |t_N|`: **the remainder never exceeds the first omitted
    /// term**. (The terms alternate in sign, as a divergent series with this property must.)
    ///
    /// `y` is built from `1/x`, so an astronomically large `x` is never squared.
    fn erfcx_asymptotic_ball<const B: Word>(
        &self,
        x: &Ball<B>,
    ) -> Result<Option<Ball<B>>, FpError> {
        let wp = self.precision;
        let one = Ball::exact_int(IBig::ONE, wp);
        let inv = match one.div(x, wp) {
            Ok(inv) => inv,
            // 1/x² below the smallest exponent: the sum is 1 and the tail |t₁| = |y|/2 is below every ulp
            Err(FpError::Underflow(_)) => return Ok(Some(one)),
            Err(e) => return Err(e),
        };
        let y = match inv.sqr(wp) {
            Ok(inv2) => -inv2,
            Err(FpError::Underflow(_)) => return Ok(Some(one)),
            Err(e) => return Err(e),
        };
        let mut term = one.clone();
        let mut sum = one;
        let mut k = 0usize;
        loop {
            let next = term
                .mul(&y, wp)?
                .scale_int(&IBig::from(2 * k + 1), wp)?
                .div_int(2, wp)?;
            // past the least term the bound can only grow
            if next.mag() > term.mag() {
                return Ok(None);
            }
            if next.mag().mul2() <= ulp_mag(&sum.mid, wp) {
                sum.add_error(next.mag());
                return Ok(Some(sum));
            }
            sum = sum.add(&next, wp)?;
            term = next;
            k += 1;
        }
    }

    /// Near-correct `T = x√π·e^{−x²}·erfi(x)` for `x > 0` by the asymptotic series
    /// `U(y) = 1 + ½y + ¾y² + …` with `y = 1/x²`, or `None` when its remainder bound cannot be
    /// brought below the working precision.
    ///
    /// # Remainder
    /// With `μ = x²`, the substitution `ρ = 1 − s²` in `erfi(x) = (2x/√π)∫₀¹e^{μs²}ds` gives
    /// `T = μ∫₀¹e^{−μρ}(1 − ρ)^(−½)dρ`, while `tₖ = (½)ₖμ^(−k)` is `μ·(½)ₖ/k!` times the same
    /// integrand integrated over `[0, ∞)` instead. The remainder is the difference of two
    /// positive quantities. With `r_N(ρ) = Σ_{k≥N}(½)ₖρᵏ/k!` (positive on `[0, 1]`) and
    /// `2N + 1 ≤ μ`:
    ///
    /// * `B_N = μΣ_{k<N}(½)ₖ/k!·∫₁^∞e^{−μρ}ρᵏdρ = Σ_{k<N}tₖQₖ`, `Qₖ = e^{−μ}Σ_{j≤k}μʲ/j!` the
    ///   lower Poisson tail. Comparing that tail with its largest term,
    ///   `Qₖ ≤ e^{−μ}μᵏ/k!·μ/(μ − k) ≤ 2e^{−μ}μᵏ/k!` for `k < N`, and `(½)ₖ/k! ≤ 1/√(πk)`
    ///   summing to `1 + 2√(N/π)`, gives `B_N ≤ 2e^{−μ}(1 + 2√(N/π)) ≤ 4(μ + 1)e^{−μ}`.
    /// * `A_N = μ∫₀¹e^{−μρ}r_N(ρ)dρ = Σ_{k≥N}tₖ(1 − Qₖ)`. For `N ≤ k < μ` only `1 − Qₖ ≤ 1`
    ///   is used: `t_{N+m}/t_N ≤ 2^{−m}e^{m(m−1)/μ}`, whose sum over `m < μ − N` is below 3.5.
    ///   For `k ≥ μ` the upper tail `1 − Qₖ ≤ e^{−μ}μ^(k+1)/(k+1)!·(k+2)/(k+2 − μ)` and
    ///   `(½)ₖ/(k+1)! ≤ 1/(√π·k^(3/2))` bound the terms by
    ///   `e^{−μ}/(√π·k^(3/2))·μ(k+2)/(k+2 − μ)`, which sum to at most `2(μ + 1)²e^{−μ}`.
    ///   So `A_N ≤ 4t_N + 2(μ + 1)²e^{−μ}`.
    ///
    /// Assembling: **`|R_N| ≤ 4t_N + 4(μ + 1)²e^{−μ}` for `2N + 1 ≤ μ`.**
    ///
    /// Unlike the `erfcx` series this one has same-sign terms, and its least term does not bound
    /// the remainder: the piece in `e^{−μ}` — the exponentially small contribution that the
    /// algebraic expansion cannot see — has to be carried explicitly. The kernel is usable where
    /// `N` can be taken up to `(μ − 1)/2` with `4t_N` below a work-ulp, i.e. from roughly
    /// `μ ≈ 0.8·wp` on (in bits), against `0.7·wp` for the `erfcx` form.
    fn erfi_scaled_series_ball<const B: Word>(
        &self,
        x: &Ball<B>,
    ) -> Result<Option<Ball<B>>, FpError> {
        let wp = self.precision;
        let one = Ball::exact_int(IBig::ONE, wp);
        let inv = match one.div(x, wp) {
            Ok(inv) => inv,
            Err(FpError::Underflow(_)) => return Ok(Some(one)),
            Err(e) => return Err(e),
        };
        let y = match inv.sqr(wp) {
            Ok(inv2) => inv2,
            Err(FpError::Underflow(_)) => return Ok(Some(one)),
            Err(e) => return Err(e),
        };
        // μ = x²: only `E_N` reads it, and an overflowing μ makes `E_N` zero for all purposes.
        let mu = match x.sqr(wp) {
            Ok(mu) => Some(mu),
            Err(FpError::Overflow(_)) => None,
            Err(e) => return Err(e),
        };
        let mut term = one.clone();
        let mut sum = one;
        let mut k = 0usize;
        loop {
            let next = term
                .mul(&y, wp)?
                .scale_int(&IBig::from(2 * k + 1), wp)?
                .div_int(2, wp)?;
            if next.mag() > term.mag() {
                return Ok(None);
            }
            let ulp = ulp_mag(&sum.mid, wp);
            // |R_N| ≤ 4|t_N| + 4(μ + 1)²e^(−μ) for 2N + 1 ≤ μ: each piece below half a work-ulp
            let tail = next.mag().mul2().mul2();
            if tail.mul2() <= ulp {
                let n = k + 1;
                let stokes = match &mu {
                    None => Mag::ZERO,
                    Some(mu) => {
                        // the remainder bound is proven for 2N + 1 ≤ μ; keep a margin
                        let need = &IBig::from(n) * 2u8 + 1u8;
                        if Mag::from_repr_lower(&mu.mid).sub_down(&mu.rad) < Mag::from_int(&need) {
                            return Ok(None);
                        }
                        match self.exp_ball::<B>(&-mu.clone(), wp, None) {
                            Ok(e) => {
                                let m1 = mu.mag().add(&Mag::ONE); // μ + 1, from above
                                e.mag().mul(&m1).mul(&m1).mul2().mul2()
                            }
                            Err(FpError::Underflow(_)) => Mag::ZERO,
                            Err(e) => return Err(e),
                        }
                    }
                };
                if stokes.mul2() <= ulp {
                    sum.add_error(tail);
                    sum.add_error(stokes);
                    return Ok(Some(sum));
                }
                return Ok(None);
            }
            sum = sum.add(&next, wp)?;
            term = next;
            k += 1;
        }
    }

    /// `erf(a)` — or `1 − erf(a)` when `complement` — for a ball `a > 2` whose argument is too
    /// small for the asymptotic kernel, by the Maclaurin series at an elevated precision.
    ///
    /// The alternating series peaks near `e^{a²}` while the sum itself is `O(1)`, so about
    /// `1.44·a²` bits are lost to cancellation; the series runs `1.5·a² + 16` bits wide. The
    /// complement is formed at the wide precision too: rounding `erf(a) ≈ 1` first and subtracting
    /// afterwards would throw away exactly those bits. It is as small as `e^{−a²}/(a√π)` — another
    /// `1.44·a²` below the sum — so the complement gets twice the elevation. The kernel is only
    /// reached while the asymptotic one fails, i.e. for `1.44·a² < wp`, so the wide precision stays
    /// below about three times the working precision and the series takes on the order of `wp`
    /// terms.
    fn erf_series_elevated_ball<const B: Word>(
        &self,
        a: &Ball<B>,
        mut cache: Option<&mut ConstCache>,
        complement: bool,
    ) -> Result<Ball<B>, FpError> {
        let wp = self.precision;
        let extra = match series_cancellation_bits::<B>(&a.mid) {
            Some(bits) => bits + if complement { bits } else { 0 } + 16,
            // Unreachable through the dispatch (the asymptotic kernel takes over long before).
            None => return Err(FpError::Indeterminate),
        };
        let wide = Context::<mode::HalfEven>::new(wp + extra);
        let w = wide.precision;
        let a_wide = Ball::exact(a.mid.clone());
        let [_, c_wide] = wide.error_constants::<B>(reborrow_cache(&mut cache))?;
        let t = wide.erf_series_ball(&a_wide, true)?;
        let erf = a_wide.mul(&t, w)?.mul(&c_wide, w)?;
        let res = if complement {
            Ball::exact_int(IBig::ONE, w).sub(&erf, w)?
        } else {
            erf
        };
        // Back to the working precision; the input radius passes through |erf′| = (2/√π)e^{−x²} < 2
        // (and |erfc′| is the same).
        let mut out = Ball::from_rounded(self.repr_round_ref(&res.mid), wp);
        out.rad = out.rad.add(&res.rad);
        out.add_error(a.rad.mul2());
        Ok(out)
    }

    /// `erf(a)` for a ball `a ≥ 0`; the caller applies the sign.
    fn erf_pos_ball<const B: Word>(
        &self,
        a: &Ball<B>,
        k: &[Ball<B>; 2],
        mut cache: Option<&mut ConstCache>,
    ) -> Result<Ball<B>, FpError> {
        let wp = self.precision;
        let two = Ball::exact_int(IBig::from(2), wp);
        if repr_cmp_same_base::<B, true>(&a.mid, &two.mid, None).is_le() {
            let t = self.erf_series_ball(a, true)?;
            return a.mul(&t, wp)?.mul(&k[1], wp);
        }
        if let Some(s) = self.erfcx_asymptotic_ball(a)? {
            // erf(a) = 1 − erfc(a), erfc(a) = e^{−a²}·erfcx(a) = e^{−a²}·S/(a√π)
            let neg_a2 = match a.sqr(wp) {
                Ok(a2) => -a2,
                // a² beyond the exponent range: erfc(a) < e^{−a²} is below the smallest value
                Err(FpError::Overflow(_)) => return Err(FpError::Underflow(Sign::Positive)),
                Err(e) => return Err(e),
            };
            let e = self.exp_ball::<B>(&neg_a2, wp, reborrow_cache(&mut cache))?;
            let erfc = e.mul(&s, wp)?.div(&a.mul(&k[0], wp)?, wp)?;
            return Ball::exact_int(IBig::ONE, wp).sub(&erfc, wp);
        }
        self.erf_series_elevated_ball(a, reborrow_cache(&mut cache), false)
    }

    /// `erfc(a)` for a ball `a ≥ 0`.
    fn erfc_pos_ball<const B: Word>(
        &self,
        a: &Ball<B>,
        k: &[Ball<B>; 2],
        mut cache: Option<&mut ConstCache>,
    ) -> Result<Ball<B>, FpError> {
        let wp = self.precision;
        let one = Ball::exact_int(IBig::ONE, wp);
        let two = Ball::exact_int(IBig::from(2), wp);
        // The series range loses at most 8 bits in `1 − erf` (erfc(2) ≈ 2⁻⁷·⁷): the guard covers it.
        if repr_cmp_same_base::<B, true>(&a.mid, &two.mid, None).is_le() {
            let t = self.erf_series_ball(a, true)?;
            return one.sub(&a.mul(&t, wp)?.mul(&k[1], wp)?, wp);
        }
        if let Some(s) = self.erfcx_asymptotic_ball(a)? {
            let neg_a2 = match a.sqr(wp) {
                Ok(a2) => -a2,
                Err(FpError::Overflow(_)) => return Err(FpError::Underflow(Sign::Positive)),
                Err(e) => return Err(e),
            };
            let e = self.exp_ball::<B>(&neg_a2, wp, reborrow_cache(&mut cache))?;
            return e.mul(&s, wp)?.div(&a.mul(&k[0], wp)?, wp);
        }
        self.erf_series_elevated_ball(a, reborrow_cache(&mut cache), true)
    }

    /// `erfcx(a)` for a ball `a ≥ 0`.
    fn erfcx_pos_ball<const B: Word>(
        &self,
        a: &Ball<B>,
        k: &[Ball<B>; 2],
        mut cache: Option<&mut ConstCache>,
    ) -> Result<Ball<B>, FpError> {
        let wp = self.precision;
        let one = Ball::exact_int(IBig::ONE, wp);
        let two = Ball::exact_int(IBig::from(2), wp);
        let comp = if repr_cmp_same_base::<B, true>(&a.mid, &two.mid, None).is_le() {
            let t = self.erf_series_ball(a, true)?;
            one.sub(&a.mul(&t, wp)?.mul(&k[1], wp)?, wp)?
        } else if let Some(s) = self.erfcx_asymptotic_ball(a)? {
            return s.div(&a.mul(&k[0], wp)?, wp);
        } else {
            self.erf_series_elevated_ball(a, reborrow_cache(&mut cache), true)?
        };
        // erfcx(a) = e^{a²}·(1 − erf(a))
        let e = self.exp_ball::<B>(&square_for_exp(a, wp)?, wp, reborrow_cache(&mut cache))?;
        e.mul(&comp, wp)
    }

    /// `erfi(a)` for a ball `a ≥ 0`.
    fn erfi_pos_ball<const B: Word>(
        &self,
        a: &Ball<B>,
        k: &[Ball<B>; 2],
    ) -> Result<Ball<B>, FpError> {
        let wp = self.precision;
        // The series needs about a² terms; the asymptotic kernel becomes usable around
        // a² ≈ 0.8·wp (in bits) and takes over from 2.5·wp.
        let a2_log2 = 2.0 * a.mid.log2_bounds().0;
        if a2_log2 >= (2.5 * wp as f32).log2_bounds().1 {
            if let Some(t) = self.erfi_scaled_series_ball(a)? {
                // erfi(a) = e^{a²}·T/(a√π)
                let e = self.exp_ball::<B>(&a.sqr(wp)?, wp, None)?;
                return e.mul(&t, wp)?.div(&a.mul(&k[0], wp)?, wp);
            }
        }
        let t = self.erf_series_ball(a, false)?;
        a.mul(&t, wp)?.mul(&k[1], wp)
    }
}

/// `a²` as the argument of an exponential — the factor `e^{a²}` of `erfcx`. An `a²` below
/// `B⁻⁴` ulps of `1` at the working precision, or one that falls under the exponent range
/// altogether, is handed over as a bare radius around zero: it is below everything the
/// exponential of `1` resolves there, whereas an exponentially small *midpoint* would send the
/// exponential through a reduction quotient computed digit for digit.
fn square_for_exp<const B: Word>(a: &Ball<B>, wp: usize) -> Result<Ball<B>, FpError> {
    // `a.mag()` covers `a`, so its square covers `a²` whatever `sqr` reports
    let cover = || Ok(Ball::with_error(Repr::zero(), a.mag().mul(&a.mag())));
    match a.sqr(wp) {
        Ok(a2) => {
            // `lead` is one past the exponent of the leading digit: a² < B^(−wp−4) ⟺ lead + wp ≤ −3
            let lead = a2.mid.exponent().saturating_add(a2.mid.digits() as isize);
            if lead.saturating_add(wp as isize) <= -3 {
                cover()
            } else {
                Ok(a2)
            }
        }
        // |a|² below the smallest exponent
        Err(FpError::Underflow(_)) => cover(),
        Err(e) => Err(e),
    }
}

/// The number of bits the alternating Maclaurin series loses to cancellation at `a`: its largest
/// term is about `e^{a²}/a³`, i.e. `1.44·a²` bits above the `O(1)` sum, so `1.5·a²` bits cover
/// it with room for the polynomial factors. The `f32` estimate may fall short of `1.5·a²` by
/// less than one. `None` once `a²` is too large for any working precision.
fn series_cancellation_bits<const B: Word>(a: &Repr<B>) -> Option<usize> {
    let a2 = Repr::<B>::new(IBig::from(a.significand.sqr()), a.exponent().saturating_mul(2))
        .to_f32()
        .value();
    if a2.is_infinite() || a2 > 1e18 {
        None
    } else {
        Some((1.5 * a2) as usize)
    }
}

/// The `log₂|x|` beyond which `erf(x) = sign(x)·(1 − δ)` with `0 < δ < ½ulp(±1)` — the
/// short-circuit threshold shared by `erf` and `erfc`.
///
/// `erfcx(x) < 1` for `x > 0` (it decreases from `erfcx(0) = 1`), so `erfc(x) < e^{−x²}`. With
/// `x² > 1.05·(p·ln B + ln 2) + 0.1`, `e^{−x²} < 2^{−p−1}·e^{−0.1}`: below half an ulp of `±1`,
/// with the 5% and the `0.1` absorbing the `f32` rounding of the threshold itself. The returned
/// value is an upper bound of `log₂` of that cutoff, to be compared against a lower bound of
/// `log₂|x|`.
fn saturation_log2_threshold<const B: Word>(precision: usize) -> f32 {
    let thresh = (precision as f32 * B.log2_est() * core::f32::consts::LN_2
        + core::f32::consts::LN_2)
        * 1.05
        + 0.1;
    thresh.log2_bounds().1 / 2.0
}

impl<R: ErrorBounds> Context<R> {
    /// Calculate the error function `erf(x) = (2/√π)·∫₀ˣ e^{−t²}dt`.
    ///
    /// `erf(±∞) = ±1` and `erf(±0) = ±0`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// # use core::str::FromStr;
    /// use dashu_base::Approximation::*;
    /// use dashu_float::{Context, round::{mode::HalfAway, Rounding::*}};
    ///
    /// let context = Context::<HalfAway>::new(8);
    /// let a = DBig::from_str("1.25")?;
    /// assert_eq!(context.erf(&a.repr(), None), Ok(Inexact(DBig::from_str("0.92290013")?, AddOne)));
    /// # Ok::<(), ParseError>(())
    /// ```
    /// # Panics
    ///
    /// Panics if the context precision is unlimited.
    pub fn erf<const B: Word>(
        &self,
        x: &Repr<B>,
        mut cache: Option<&mut ConstCache>,
    ) -> FpResult<FBig<R, B>> {
        if x.is_infinite() {
            // erf(±inf) = ±1
            let one: FBig<R, B> = FBig::new(Repr::one(), *self);
            return Ok(Exact(one * x.sign()));
        }
        assert_limited_precision(self.precision);
        if x.significand.is_zero() {
            // erf(±0) = ±0
            return Ok(Exact(FBig::new(Repr::zero_with_sign(x.sign()), *self)));
        }

        // For sufficiently large |x|, erf(x) = sign(x)·(1 − erfc(|x|)) with 0 < erfc(|x|) < e^{−x²}
        // below half an ulp of ±1, so its rounding is fully determined by the mode — the same
        // situation, and the same short-circuit, as `tanh`. A lower bound of log₂|x| is compared
        // against an upper bound of the cutoff so a borderline input falls through to the loop.
        if x.log2_bounds().0 > saturation_log2_threshold::<B>(self.precision) {
            return Ok(self.near_one_endpoint::<B>(x.sign()));
        }

        // `+ 12`: the constants, the scaling and the series tail each cost a few work-ulps.
        let initial_guard = self.base_guard_digits::<B>() + 12;
        self.ziv(initial_guard, |guard| {
            let work = Context::<mode::HalfEven>::new(self.precision + guard);
            let wp = work.precision;
            let k = work.error_constants::<B>(reborrow_cache(&mut cache))?;
            let x_ball = Ball::from_rounded(work.repr_round_ref(x), wp);
            let res = if x.sign() == Sign::Negative {
                -work.erf_pos_ball(&-x_ball, &k, reborrow_cache(&mut cache))?
            } else {
                work.erf_pos_ball(&x_ball, &k, reborrow_cache(&mut cache))?
            };
            Ok(res.to_value_radius::<R>(&Context::<R>::new(wp)))
        })
    }

    /// Calculate the complementary error function
    /// `erfc(x) = 1 − erf(x) = (2/√π)·∫ₓ^∞ e^{−t²}dt`.
    ///
    /// `erfc(−∞) = 2`, `erfc(±0) = 1` and `erfc(+∞) = +0`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// # use core::str::FromStr;
    /// use dashu_base::Approximation::*;
    /// use dashu_float::{Context, round::{mode::HalfAway, Rounding::*}};
    ///
    /// let context = Context::<HalfAway>::new(8);
    /// let a = DBig::from_str("1.25")?;
    /// assert_eq!(context.erfc(&a.repr(), None), Ok(Inexact(DBig::from_str("0.077099872")?, AddOne)));
    /// # Ok::<(), ParseError>(())
    /// ```
    /// # Panics
    ///
    /// Panics if the context precision is unlimited.
    pub fn erfc<const B: Word>(
        &self,
        x: &Repr<B>,
        mut cache: Option<&mut ConstCache>,
    ) -> FpResult<FBig<R, B>> {
        if x.is_infinite() {
            // erfc(−inf) = 2, erfc(+inf) = +0
            return Ok(if x.sign() == Sign::Negative {
                Exact(FBig::new(Repr::<B>::new(IBig::from(2), 0), *self))
            } else {
                Exact(FBig::new(Repr::zero(), *self))
            });
        }
        assert_limited_precision(self.precision);
        if x.significand.is_zero() {
            // erfc(±0) = 1
            return Ok(Exact(FBig::new(Repr::one(), *self)));
        }

        // On the negative side erfc(x) = 2 − erfc(−x) saturates at 2 − δ, exactly as erf saturates
        // at ±1 (same cutoff, same reason).
        if x.sign() == Sign::Negative
            && x.log2_bounds().0 > saturation_log2_threshold::<B>(self.precision)
        {
            return Ok(self.near_two_endpoint::<B>(Sign::Negative));
        }

        // Range gate: a positive x this large puts e^{−x²} below the smallest representable value
        // (x² > 2^(2·62) dwarfs the exponent range), so the result underflows. Without the gate
        // the closure would reach the exponential with a reduction quotient too large to
        // materialize. (A negative x this large already saturated above.)
        if x.log2_bounds().0 > (isize::BITS - 1) as f32 {
            return Err(FpError::Underflow(Sign::Positive));
        }

        // `+ 12`: as in `erf`; on the series range `1 − erf` additionally loses up to 8 bits.
        let initial_guard = self.base_guard_digits::<B>() + 12;
        self.ziv(initial_guard, |guard| {
            let work = Context::<mode::HalfEven>::new(self.precision + guard);
            let wp = work.precision;
            let k = work.error_constants::<B>(reborrow_cache(&mut cache))?;
            let x_ball = Ball::from_rounded(work.repr_round_ref(x), wp);
            let res = if x.sign() == Sign::Negative {
                // erfc(−a) = 2 − erfc(a)
                let a = -x_ball;
                let erfc_a = work.erfc_pos_ball(&a, &k, reborrow_cache(&mut cache))?;
                two_ball(wp).sub(&erfc_a, wp)?
            } else {
                work.erfc_pos_ball(&x_ball, &k, reborrow_cache(&mut cache))?
            };
            Ok(res.to_value_radius::<R>(&Context::<R>::new(wp)))
        })
    }

    /// Calculate the scaled complementary error function `erfcx(x) = e^{x²}·erfc(x)`.
    ///
    /// `erfcx(−∞) = +∞`, `erfcx(±0) = 1` and `erfcx(+∞) = +0`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// # use core::str::FromStr;
    /// use dashu_base::Approximation::*;
    /// use dashu_float::{Context, round::{mode::HalfAway, Rounding::*}};
    ///
    /// let context = Context::<HalfAway>::new(8);
    /// let a = DBig::from_str("-0.75")?;
    /// assert_eq!(context.erfcx(&a.repr(), None), Ok(Inexact(DBig::from_str("3.0031717")?, AddOne)));
    /// # Ok::<(), ParseError>(())
    /// ```
    /// # Panics
    ///
    /// Panics if the context precision is unlimited.
    pub fn erfcx<const B: Word>(
        &self,
        x: &Repr<B>,
        mut cache: Option<&mut ConstCache>,
    ) -> FpResult<FBig<R, B>> {
        if x.is_infinite() {
            // erfcx(−inf) = +∞, erfcx(+inf) = +0
            return Ok(if x.sign() == Sign::Negative {
                Exact(FBig::new(Repr::infinity(), *self))
            } else {
                Exact(FBig::new(Repr::zero(), *self))
            });
        }
        assert_limited_precision(self.precision);
        if x.significand.is_zero() {
            // erfcx(±0) = 1
            return Ok(Exact(FBig::new(Repr::one(), *self)));
        }

        // Range gate on the growing side only: erfcx(−a) = 2e^{a²} − erfcx(a) overflows once a²
        // outruns the exponent range, and the exponential's reduction quotient could not be
        // materialized. The decaying side needs no gate — its kernel works from 1/x and never
        // squares x.
        if x.sign() == Sign::Negative && x.log2_bounds().0 > (isize::BITS - 1) as f32 {
            return Err(FpError::Overflow(Sign::Positive));
        }

        // `+ 12`: as in `erf`.
        let initial_guard = self.base_guard_digits::<B>() + 12;
        self.ziv(initial_guard, |guard| {
            let work = Context::<mode::HalfEven>::new(self.precision + guard);
            let wp = work.precision;
            let k = work.error_constants::<B>(reborrow_cache(&mut cache))?;
            let x_ball = Ball::from_rounded(work.repr_round_ref(x), wp);
            let res = if x.sign() == Sign::Negative {
                // erfcx(−a) = 2e^{a²} − erfcx(a)
                let a = -x_ball;
                let erfcx_a = work.erfcx_pos_ball(&a, &k, reborrow_cache(&mut cache))?;
                let e =
                    work.exp_ball::<B>(&square_for_exp(&a, wp)?, wp, reborrow_cache(&mut cache))?;
                two_ball(wp).mul(&e, wp)?.sub(&erfcx_a, wp)?
            } else {
                work.erfcx_pos_ball(&x_ball, &k, reborrow_cache(&mut cache))?
            };
            Ok(res.to_value_radius::<R>(&Context::<R>::new(wp)))
        })
    }

    /// Calculate the imaginary error function `erfi(x) = −i·erf(ix) = (2/√π)·∫₀ˣ e^{t²}dt`.
    ///
    /// `erfi(±∞) = ±∞` and `erfi(±0) = ±0`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// # use core::str::FromStr;
    /// use dashu_base::Approximation::*;
    /// use dashu_float::{Context, round::{mode::HalfAway, Rounding::*}};
    ///
    /// let context = Context::<HalfAway>::new(8);
    /// let a = DBig::from_str("1.25")?;
    /// assert_eq!(context.erfi(&a.repr(), None), Ok(Inexact(DBig::from_str("2.6691343")?, AddOne)));
    /// # Ok::<(), ParseError>(())
    /// ```
    /// # Panics
    ///
    /// Panics if the context precision is unlimited.
    pub fn erfi<const B: Word>(
        &self,
        x: &Repr<B>,
        mut cache: Option<&mut ConstCache>,
    ) -> FpResult<FBig<R, B>> {
        if x.is_infinite() {
            // erfi(±inf) = ±inf
            return Ok(Exact(FBig::new(Repr::infinity_with_sign(x.sign()), *self)));
        }
        assert_limited_precision(self.precision);
        if x.significand.is_zero() {
            // erfi(±0) = ±0
            return Ok(Exact(FBig::new(Repr::zero_with_sign(x.sign()), *self)));
        }

        // Range gate: erfi(x) grows like e^{x²}/(x√π), which overflows the exponent range long
        // before |x| reaches 2^63, and the closure's exponential could not materialize its
        // reduction quotient for such an argument.
        if x.log2_bounds().0 > (isize::BITS - 1) as f32 {
            return Err(FpError::Overflow(x.sign()));
        }

        // `+ 12`: as in `erf`.
        let initial_guard = self.base_guard_digits::<B>() + 12;
        let sign = x.sign();
        self.ziv(initial_guard, |guard| {
            let work = Context::<mode::HalfEven>::new(self.precision + guard);
            let wp = work.precision;
            let k = work.error_constants::<B>(reborrow_cache(&mut cache))?;
            let x_ball = Ball::from_rounded(work.repr_round_ref(x), wp);
            let a = if sign == Sign::Negative {
                -x_ball
            } else {
                x_ball
            };
            // e^{a²} overflows in the direction of x's sign
            let res = match work.erfi_pos_ball(&a, &k) {
                Ok(res) => res,
                Err(FpError::Overflow(_)) => return Err(FpError::Overflow(sign)),
                Err(e) => return Err(e),
            };
            let res = if sign == Sign::Negative { -res } else { res };
            Ok(res.to_value_radius::<R>(&Context::<R>::new(wp)))
        })
    }
}

/// The exact integer `2` as a ball at precision `wp`.
fn two_ball<const B: Word>(wp: usize) -> Ball<B> {
    Ball::exact_int(IBig::from(2), wp)
}

impl<R: ErrorBounds, const B: Word> FBig<R, B> {
    /// Calculate the error function `erf(x) = (2/√π)·∫₀ˣ e^{−t²}dt`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// let a = DBig::from_str("0.5000000")?;
    /// assert_eq!(a.erf(), DBig::from_str("0.52049988")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn erf(&self) -> Self {
        self.context.unwrap_fp(self.context.erf(&self.repr, None))
    }

    /// Calculate the complementary error function
    /// `erfc(x) = 1 − erf(x) = (2/√π)·∫ₓ^∞ e^{−t²}dt`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// let a = DBig::from_str("0.5000000")?;
    /// assert_eq!(a.erfc(), DBig::from_str("0.47950012")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn erfc(&self) -> Self {
        self.context.unwrap_fp(self.context.erfc(&self.repr, None))
    }

    /// Calculate the scaled complementary error function `erfcx(x) = e^{x²}·erfc(x)`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// let a = DBig::from_str("0.5000000")?;
    /// assert_eq!(a.erfcx(), DBig::from_str("0.61569034")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn erfcx(&self) -> Self {
        self.context.unwrap_fp(self.context.erfcx(&self.repr, None))
    }

    /// Calculate the imaginary error function `erfi(x) = −i·erf(ix) = (2/√π)·∫₀ˣ e^{t²}dt`.
    ///
    /// # Examples
    ///
    /// ```
    /// # use core::str::FromStr;
    /// # use dashu_base::ParseError;
    /// # use dashu_float::DBig;
    /// let a = DBig::from_str("0.5000000")?;
    /// assert_eq!(a.erfi(), DBig::from_str("0.61495209")?);
    /// # Ok::<(), ParseError>(())
    /// ```
    #[inline]
    pub fn erfi(&self) -> Self {
        self.context.unwrap_fp(self.context.erfi(&self.repr, None))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::DBig;
    use alloc::format;
    use alloc::string::String;
    use core::str::FromStr;

    // References with 70 significant digits.
    const ERF_HALF: &str =
        "0.5204998778130465376827466538919645287364515757579637000588057256471935";
    const ERF_1_234: &str =
        "0.9190394169576684157198123662625681813852872279006301692934294097696907";
    const ERF_2: &str = "0.9953222650189527341620692563672529286108917970400600767383523262004373";
    const ERF_2_5: &str =
        "0.9995930479825550410604357842600250872796513225962865798608792212309030";
    const ERF_3: &str = "0.9999779095030014145586272238704176796201522929126007503427610451570575";
    const ERF_5: &str = "0.9999999999984625402055719651498116565146166211098819496852766200693121";
    const ERF_10: &str = "0.9999999999999999999999999999999999999999999979115124162374552429992137";
    const ERF_NEG_0_1234: &str =
        "-0.1385384343564729890728811514372344936697587420142676966966440293211974";
    const ERF_NEG_1_5: &str =
        "-0.9661051464753107270669762616459478586814104792576367804499678464421329";
    const ERFC_HALF: &str =
        "0.4795001221869534623172533461080354712635484242420362999411942743528065";
    const ERFC_1_234: &str =
        "0.08096058304233158428018763373743181861471277209936983070657059023030927";
    const ERFC_2: &str =
        "0.004677734981047265837930743632747071389108202959939923261647673799562719";
    const ERFC_2_5: &str =
        "0.0004069520174449589395642157399749127203486774037134201391207787690970060";
    const ERFC_3: &str =
        "0.00002209049699858544137277612958232037984770708739924965723895484294245668";
    const ERFC_5: &str =
        "0.000000000001537459794428034850188343485383378890118050314723379930687914055920391";
    const ERFC_10: &str =
        "2.088487583762544757000786294957788611560818119321163727012213713938175e-45";
    const ERFC_30: &str =
        "2.564656203756111600033397277501447146548889722778617054122599586184239e-393";
    const ERFC_NEG_1_5: &str =
        "1.966105146475310727066976261645947858681410479257636780449967846442133";
    const ERFC_NEG_0_1234: &str =
        "1.138538434356472989072881151437234493669758742014267696696644029321197";
    const ERFCX_HALF: &str =
        "0.6156903441929258748707934226837419367823063912656316056908265890167099";
    const ERFCX_1_234: &str =
        "0.3711916132802694188666090647574801306276082173942826263530423570929428";
    const ERFCX_2: &str =
        "0.2553956763105057438650885809085427633025993052552420654479489936568564";
    const ERFCX_2_5: &str =
        "0.2108063640611435806471120484067023193383079571604570144749339935431080";
    const ERFCX_3: &str =
        "0.1790011511813899504192948153136209872279853641068542156627588395367197";
    const ERFCX_5: &str =
        "0.1107046377330686263702120864917530505889468618208519881185565845301338";
    const ERFCX_30: &str =
        "0.01879588886141675149712532904940620914998864955017621857301582961134989";
    const ERFCX_100: &str =
        "0.005641613782989432903556457006951550718706021244402940434087137078770745";
    const ERFCX_NEG_1_5: &str =
        "18.65388625626273393874641550130021127851120319405663701880037332023796";
    const ERFI_HALF: &str =
        "0.6149520946965109808396811856236413930513456178954035723266386934995888";
    const ERFI_1_234: &str =
        "2.584695902591370496873110460643042436215045781594067426018261043139938";
    const ERFI_2: &str = "18.56480241457555259870429191324101719885800172608340681930081872293634";
    const ERFI_2_5: &str =
        "130.3957550132469268137315308322899098275353223889881621708796595862923";
    const ERFI_5: &str = "8298273880.676803516146223190746919951872735737541398445643912895480973";
    const ERFI_20: &str =
        "1.474797539628786202447733153131835124599259283304477992733738579070741e+172";
    const ERFI_50: &str =
        "6.148182066605307873650573389667403148553872525953362890375206613034894e+1083";
    const ERFI_NEG_0_1234: &str =
        "-0.1399520015990676361787298229967514645055842514447317390802209367462886";
    const ERFI_NEG_1_5: &str =
        "-4.584733257284426942221381032382701256662242548351999108876627023744177";
    // T(x) = x√π·e^{−x²}·erfi(x): the quantity the `erfi` asymptotic kernel computes
    const SCALED_ERFI_12: &str =
        "1.0035090348957182476302988221314149437867660901795055523087136456459156";
    const SCALED_ERFI_17: &str =
        "1.0017391622191976166338253810504768360816251317997139277119693026397074";
    const SCALED_ERFI_18: &str =
        "1.001550410097875910949930831456723137068815978183653273044545409694276";
    const SCALED_ERFI_20: &str =
        "1.001254717056146877879798093912941274743132472347398785173342296182447";
    const SCALED_ERFI_50: &str =
        "1.00020012012016830306701493489455274496727897840722119672267171235685";

    /// A decimal literal as a binary `Repr` with `prec` significant bits.
    fn b2(literal: &str, prec: usize) -> Repr<2> {
        DBig::from_str(literal)
            .unwrap()
            .with_base_and_precision::<2>(prec)
            .value()
            .into_repr()
    }

    /// A short decimal literal as an exact ball (the literals used here terminate in binary well
    /// within 256 bits, so the ball carries no input error).
    fn xball(literal: &str) -> Ball<2> {
        Ball::exact(b2(literal, 256))
    }

    /// Whether two binary values are numerically equal (the results of special and saturated
    /// cases are bare integers rather than `p`-digit significands).
    fn same_value(a: &Repr<2>, b: &Repr<2>) -> bool {
        repr_cmp_same_base::<2, false>(a, b, None).is_eq()
    }

    /// The ball must contain the 70-digit reference value. The reference is rounded to 220 bits
    /// and granted a slack of `2^-200` for that rounding and for its own last digit; beyond the
    /// slack the ball's radius is what the kernel certifies, so this checks that its remainder
    /// bound is not optimistic.
    fn covers(ball: &Ball<2>, reference: &str) {
        let target = b2(reference, 220);
        let dist = Mag::from_repr(&(&ball.mid - &target));
        let slack = Mag::from_repr(&Repr::<2>::new(IBig::ONE, -200));
        assert!(
            dist <= ball.rad.add(&slack),
            "mid {:?} does not cover the reference {reference}",
            ball.mid
        );
    }

    /// Re-round a `p + 60`-bit `HalfEven` oracle under the mode under test.
    fn reround<R: Round>(hi: &FBig<mode::HalfEven, 2>, p: usize) -> FBig<R, 2> {
        let ctx = Context::<R>::new(p);
        FBig::new(ctx.repr_round_ref(hi.repr()).value(), ctx)
    }

    // A saturated result `sign·(n − δ)` with `δ` below half an ulp: `n` when the mode stays,
    // otherwise its neighbor on the inner side `below`; the flag is `NoOp` or the step's direction.
    #[cfg(any(feature = "std", feature = "tuning"))]
    fn check_endpoint(
        name: &str,
        f: &str,
        r: FpResult<FBig<impl Round, 2>>,
        stays: bool,
        sign: Sign,
        n: &Repr<2>,
        below: &Repr<2>,
    ) {
        use crate::round::Rounding;
        let r = r.unwrap_or_else(|e| panic!("{name} {f}: {e:?}"));
        let got_adj = match &r {
            Inexact(_, adj) => *adj,
            Exact(_) => panic!("{name} {f}: must be inexact"),
        };
        let got = r.value();
        let want = if stays { n } else { below };
        assert!(same_value(got.repr(), want), "{name} {f} = {:?}", got.repr());
        let expected_adj = if stays {
            Rounding::NoOp
        } else if sign == Sign::Positive {
            Rounding::SubOne
        } else {
            Rounding::AddOne
        };
        assert_eq!(got_adj, expected_adj, "{name} {f} flag");
    }

    // The Maclaurin sum covers the references on the range it is relied on for its accuracy
    // (`|x| ≤ 2`), with either sign of the squared argument.
    #[test]
    fn maclaurin_series_covers_references() {
        let ctx = Context::<mode::HalfEven>::new(160);
        let [_, c] = ctx.error_constants::<2>(None).unwrap();
        for (x, reference, minus) in [
            ("0.5", ERF_HALF, true),
            ("1.234", ERF_1_234, true),
            ("2", ERF_2, true),
            ("0.5", ERFI_HALF, false),
            ("2", ERFI_2, false),
        ] {
            let xb = xball(x);
            let t = ctx.erf_series_ball(&xb, minus).unwrap();
            let res = xb.mul(&t, 160).unwrap().mul(&c, 160).unwrap();
            covers(&res, reference);
        }
    }

    // The elevated-precision kernel covers the references for `a > 2` where the asymptotic series
    // cannot reach the working precision — directly and through the complement `1 − erf` — and
    // it carries an input radius through.
    #[test]
    fn elevated_series_covers_references() {
        let ctx = Context::<mode::HalfEven>::new(160);
        for (x, erf, erfc) in [
            ("2.5", ERF_2_5, ERFC_2_5),
            ("3", ERF_3, ERFC_3),
            ("5", ERF_5, ERFC_5),
            ("10", ERF_10, ERFC_10),
        ] {
            let xb = xball(x);
            covers(&ctx.erf_series_elevated_ball(&xb, None, false).unwrap(), erf);
            covers(&ctx.erf_series_elevated_ball(&xb, None, true).unwrap(), erfc);
        }
        // 2.5 + 1.125·2^-20 ± 2^-19 contains 2.5: erf(2.5) is covered only through the input radius
        let mid = &b2("2.5", 256) + &Repr::<2>::new(IBig::from(9u8), -23);
        let rad = Mag::from_repr(&Repr::<2>::new(IBig::from(2u8), -20));
        let ball = ctx
            .erf_series_elevated_ball(&Ball::with_error(mid, rad), None, false)
            .unwrap();
        covers(&ball, ERF_2_5);
    }

    // The `erfcx` asymptotic kernel stops at its least term and bails out when that is still
    // above the work-ulp (the caller then falls back to the series).
    #[test]
    fn erfcx_asymptotic_kernel_selects_by_size() {
        // x = 3: the least term is ≈ 2^-12.5, nowhere near 160 bits …
        let x3 = xball("3");
        assert!(Context::<mode::HalfEven>::new(160)
            .erfcx_asymptotic_ball(&x3)
            .unwrap()
            .is_none());
        // … but below an 8-bit ulp
        let ctx = Context::<mode::HalfEven>::new(8);
        let [sqrt_pi, _] = ctx.error_constants::<2>(None).unwrap();
        let s = ctx.erfcx_asymptotic_ball(&x3).unwrap().unwrap();
        covers(&s.div(&x3.mul(&sqrt_pi, 8).unwrap(), 8).unwrap(), ERFCX_3);
        // larger arguments reach the full working precision
        let ctx = Context::<mode::HalfEven>::new(160);
        let [sqrt_pi, _] = ctx.error_constants::<2>(None).unwrap();
        for (x, erfcx) in [("30", ERFCX_30), ("100", ERFCX_100)] {
            let xb = xball(x);
            let s = ctx.erfcx_asymptotic_ball(&xb).unwrap();
            assert!(s.is_some(), "x = {x}");
            let res = s
                .unwrap()
                .div(&xb.mul(&sqrt_pi, 160).unwrap(), 160)
                .unwrap();
            covers(&res, erfcx);
        }
    }

    // The `erfi` asymptotic kernel: its remainder bound carries the exponentially small piece in
    // `e^{−μ}` next to the first omitted term and needs `2N + 1 ≤ μ = x²`, so it refuses where
    // the terms alone would look sufficient.
    #[test]
    fn erfi_asymptotic_kernel_selects_by_size() {
        let ctx = Context::<mode::HalfEven>::new(160);
        // x = 3: the terms stop shrinking at ≈ 2^-12.5
        // x = 10: 4|t_N| would get under half a work-ulp from N = 50 on, but μ = 100 caps N at 49
        for x in ["3", "10"] {
            assert!(ctx.erfi_scaled_series_ball(&xball(x)).unwrap().is_none(), "x = {x}");
        }
        // x = 12 … 50: the precondition holds where 4|t_N| is small enough, and the piece in
        // e^(−μ) is far below the work-ulp
        for (x, t) in [
            ("12", SCALED_ERFI_12),
            ("17", SCALED_ERFI_17),
            ("18", SCALED_ERFI_18),
            ("20", SCALED_ERFI_20),
            ("50", SCALED_ERFI_50),
        ] {
            let ball = ctx.erfi_scaled_series_ball(&xball(x)).unwrap();
            assert!(ball.is_some(), "x = {x}");
            covers(&ball.unwrap(), t);
        }
    }

    // erf saturates at ±1 and erfc at 2 on the negative side once `erfc(|x|) < e^{−x²}` drops
    // below half an ulp: like `tanh`, the rounding is then decided by the mode alone, outside the
    // Ziv loop (whose mid would collapse onto the integer). `stays` is per mode: the nearest
    // modes and the outward-directed ones keep the integer, the others step one ulp in.
    #[test]
    #[cfg(any(feature = "std", feature = "tuning"))]
    fn erf_and_erfc_saturate_to_the_mode_aware_endpoint() {
        use crate::ziv::LAST_ZIV_RETRIES;
        // cutoffs: p = 20 → x² ≈ 15.4, p = 50 → ≈ 37, p = 500 → ≈ 364.7
        const UNTOUCHED: usize = 777;
        for &(mag, p) in &[(10i64, 20usize), (10, 50), (10, 100), (30, 500)] {
            for &sign in &[Sign::Positive, Sign::Negative] {
                let x = Repr::<2>::new(IBig::from(mag) * sign, 0);
                let below_one = Repr::<2>::new(IBig::ONE << p, -(p as isize))
                    - Repr::<2>::new(IBig::ONE, -(p as isize));
                // 2 = 1.0…0 × 2 has the narrower spacing on its inner side
                let below_two = Repr::<2>::new((IBig::ONE << p) - IBig::ONE, 1 - p as isize);
                let two = Repr::<2>::new(IBig::from(2u8), 0);
                let one = Repr::<2>::one();
                // erf(±x) = ±(1 − δ): the saturation points carry the sign of x
                let erf_one = if sign == Sign::Negative {
                    -one.clone()
                } else {
                    one.clone()
                };
                let erf_below = if sign == Sign::Negative {
                    -below_one.clone()
                } else {
                    below_one.clone()
                };
                macro_rules! check {
                    ($mode:ty, $erf_stays:expr, $erfc_stays:expr) => {{
                        let name = stringify!($mode);
                        let ctx = Context::<$mode>::new(p);
                        // the gate fires before the loop: the retry counter stays untouched
                        LAST_ZIV_RETRIES.with(|c| c.set(UNTOUCHED));
                        check_endpoint(
                            name,
                            "erf",
                            ctx.erf::<2>(&x, None),
                            $erf_stays,
                            sign,
                            &erf_one,
                            &erf_below,
                        );
                        if sign == Sign::Negative {
                            check_endpoint(
                                name,
                                "erfc",
                                ctx.erfc::<2>(&x, None),
                                $erfc_stays,
                                Sign::Positive,
                                &two,
                                &below_two,
                            );
                        }
                        assert_eq!(
                            LAST_ZIV_RETRIES.with(|c| c.get()),
                            UNTOUCHED,
                            "{name} entered the Ziv loop at p={p}"
                        );
                    }};
                }
                check!(mode::HalfEven, true, true);
                check!(mode::HalfAway, true, true);
                check!(mode::Away, true, true);
                check!(mode::Up, sign == Sign::Positive, true);
                check!(mode::Down, sign == Sign::Negative, false);
                check!(mode::Zero, false, false);
                if sign == Sign::Positive {
                    // erfc(x) itself is a tiny positive value — the exponent range is unbounded,
                    // so it never underflows — and it goes through the loop in every mode
                    macro_rules! check_positive {
                        ($mode:ty) => {{
                            let repr = Context::<$mode>::new(p)
                                .erfc::<2>(&x, None)
                                .unwrap()
                                .value();
                            assert!(
                                !repr.repr().significand().is_zero(),
                                "{} erfc(+{mag}) p={p}",
                                stringify!($mode)
                            );
                            assert!(repr.repr().log2_bounds().1 < -100.0);
                        }};
                    }
                    check_positive!(mode::HalfEven);
                    check_positive!(mode::HalfAway);
                    check_positive!(mode::Away);
                    check_positive!(mode::Up);
                    check_positive!(mode::Down);
                    check_positive!(mode::Zero);
                }
            }
        }
    }

    // Below the cutoff the value goes through the normal Ziv path — the gate must not over-fire.
    // Inputs just under the cutoff for their precision (p = 20 → x² ≈ 15.4, p = 500 → ≈ 364.7),
    // directed and nearest modes against a `p + 60`-bit `HalfEven` oracle.
    #[test]
    fn below_threshold_matches_oracle() {
        for &(mag, p) in &[(3i64, 20usize), (7, 50), (10, 100), (18, 500)] {
            for &sign in &[Sign::Positive, Sign::Negative] {
                let x = Repr::<2>::new(IBig::from(mag) * sign, 0);
                let hi = Context::<mode::HalfEven>::new(p + 60);
                let erf_hi = hi.erf::<2>(&x, None).unwrap().value();
                let erfc_hi = hi.erfc::<2>(&x, None).unwrap().value();
                macro_rules! check {
                    ($mode:ty) => {{
                        let name = stringify!($mode);
                        assert_eq!(
                            Context::<$mode>::new(p).erf::<2>(&x, None).unwrap().value(),
                            reround::<$mode>(&erf_hi, p),
                            "{name} erf(±{mag}) p={p}"
                        );
                        assert_eq!(
                            Context::<$mode>::new(p)
                                .erfc::<2>(&x, None)
                                .unwrap()
                                .value(),
                            reround::<$mode>(&erfc_hi, p),
                            "{name} erfc(±{mag}) p={p}"
                        );
                    }};
                }
                check!(mode::HalfEven);
                check!(mode::HalfAway);
                check!(mode::Zero);
                check!(mode::Down);
                check!(mode::Up);
            }
        }
    }

    // `erf(±∞) = ±1`, `erf(±0) = ±0`; `erfc(−∞) = 2`, `erfc(±0) = 1`, `erfc(+∞) = +0`;
    // `erfcx(−∞) = +∞`, `erfcx(±0) = 1`, `erfcx(+∞) = +0`; `erfi(±∞) = ±∞`, `erfi(±0) = ±0`.
    #[test]
    fn special_values() {
        let ctx = Context::<mode::HalfEven>::new(50);
        let pos_zero = Repr::<2>::zero();
        let neg_zero = Repr::<2>::neg_zero();
        let pos_inf = Repr::<2>::infinity();
        let neg_inf = Repr::<2>::neg_infinity();
        let value = |r: FpResult<FBig<mode::HalfEven, 2>>| {
            let r = r.unwrap();
            assert!(matches!(r, Exact(_)), "special values are exact");
            r.value().into_repr()
        };
        let one = Repr::<2>::one();

        assert!(same_value(&value(ctx.erf::<2>(&neg_inf, None)), &(-one.clone())));
        assert!(value(ctx.erf::<2>(&neg_zero, None)).is_neg_zero());
        assert!(value(ctx.erf::<2>(&pos_zero, None)).is_pos_zero());
        assert!(same_value(&value(ctx.erf::<2>(&pos_inf, None)), &one));

        assert!(same_value(
            &value(ctx.erfc::<2>(&neg_inf, None)),
            &Repr::<2>::new(IBig::from(2u8), 0)
        ));
        assert!(same_value(&value(ctx.erfc::<2>(&neg_zero, None)), &one));
        assert!(same_value(&value(ctx.erfc::<2>(&pos_zero, None)), &one));
        assert!(value(ctx.erfc::<2>(&pos_inf, None)).is_pos_zero());

        assert!(value(ctx.erfcx::<2>(&neg_inf, None)).is_infinite());
        assert!(value(ctx.erfcx::<2>(&neg_inf, None)).sign() == Sign::Positive);
        assert!(same_value(&value(ctx.erfcx::<2>(&neg_zero, None)), &one));
        assert!(same_value(&value(ctx.erfcx::<2>(&pos_zero, None)), &one));
        assert!(value(ctx.erfcx::<2>(&pos_inf, None)).is_pos_zero());

        assert!(value(ctx.erfi::<2>(&neg_inf, None)).sign() == Sign::Negative);
        assert!(value(ctx.erfi::<2>(&neg_zero, None)).is_neg_zero());
        assert!(value(ctx.erfi::<2>(&pos_zero, None)).is_pos_zero());
        assert!(value(ctx.erfi::<2>(&pos_inf, None)).sign() == Sign::Positive);
    }

    // |x| ≥ 2^(isize::MAX/8) leaves no room for `x²` in the exponent range: the growing functions
    // report the range error before any closure runs, while the decaying side of `erfcx` still
    // evaluates (from `1/x`, never squaring `x`).
    #[test]
    fn range_gates() {
        let ctx = Context::<mode::HalfEven>::new(50);
        let huge = Repr::<2>::new(IBig::ONE, isize::MAX / 8);
        let neg_huge = Repr::<2>::new(-IBig::ONE, isize::MAX / 8);
        assert_eq!(ctx.erfc::<2>(&huge, None), Err(FpError::Underflow(Sign::Positive)));
        assert_eq!(ctx.erfi::<2>(&huge, None), Err(FpError::Overflow(Sign::Positive)));
        assert_eq!(ctx.erfi::<2>(&neg_huge, None), Err(FpError::Overflow(Sign::Negative)));
        assert_eq!(ctx.erfcx::<2>(&neg_huge, None), Err(FpError::Overflow(Sign::Positive)));
        // erf and the negative side of erfc saturate first
        let one = Repr::<2>::one();
        let erf = ctx.erf::<2>(&neg_huge, None).unwrap().value();
        assert!(same_value(erf.repr(), &(-one.clone())));
        let erfc = ctx.erfc::<2>(&neg_huge, None).unwrap().value();
        assert!(same_value(erfc.repr(), &Repr::<2>::new(IBig::from(2u8), 0)));
        // erfcx(x) ≈ 1/(x√π) to full precision
        let got = ctx.erfcx::<2>(&huge, None).unwrap().value();
        let wide = Context::<mode::HalfEven>::new(150);
        let sqrt_pi = wide
            .sqrt::<2>(&wide.pi::<2>(None).value().into_repr())
            .unwrap()
            .value();
        let want = wide
            .div::<2>(&wide.inv::<2>(&huge).unwrap().value().into_repr(), &sqrt_pi.into_repr())
            .unwrap()
            .value()
            .with_precision(50)
            .value();
        assert_eq!(got, want);
    }

    // The public functions against the references at 160 bits, one value per kernel path: the
    // series (`|x| ≤ 2`), the elevated series (just above 2), both asymptotic forms, the
    // reflected branches, and the astronomically small exponent of `erfc(30)`.
    #[test]
    fn public_values_match_references() {
        type F = FBig<mode::HalfEven, 2>;
        let ctx = Context::<mode::HalfEven>::new(160);
        // The 70-digit references carry 232 bits, so their 160-bit rounding is the correctly
        // rounded value unless a tie sits within 2^-233 of the result — none of these does.
        let check = |name: String, got: F, want: &str| {
            assert!(
                same_value(got.repr(), &b2(want, 160)),
                "{name} = {:?}, want {want}",
                got.repr()
            );
        };
        type Fun = fn(&Context<mode::HalfEven>, &Repr<2>) -> FpResult<F>;
        type Cases = (&'static str, Fun, &'static [(&'static str, &'static str)]);
        let cases: [Cases; 4] = [
            (
                "erf",
                |ctx, x| ctx.erf::<2>(x, None),
                &[
                    ("0.5", ERF_HALF),
                    ("1.234", ERF_1_234),
                    ("2", ERF_2),
                    ("2.5", ERF_2_5),
                    ("3", ERF_3),
                    ("5", ERF_5),
                    ("10", ERF_10),
                    ("30", "1"),
                    ("-0.1234", ERF_NEG_0_1234),
                    ("-1.5", ERF_NEG_1_5),
                ],
            ),
            (
                "erfc",
                |ctx, x| ctx.erfc::<2>(x, None),
                &[
                    ("0.5", ERFC_HALF),
                    ("1.234", ERFC_1_234),
                    ("2", ERFC_2),
                    ("2.5", ERFC_2_5),
                    ("3", ERFC_3),
                    ("5", ERFC_5),
                    ("10", ERFC_10),
                    ("30", ERFC_30),
                    ("-1.5", ERFC_NEG_1_5),
                    ("-0.1234", ERFC_NEG_0_1234),
                ],
            ),
            (
                "erfcx",
                |ctx, x| ctx.erfcx::<2>(x, None),
                &[
                    ("0.5", ERFCX_HALF),
                    ("1.234", ERFCX_1_234),
                    ("2", ERFCX_2),
                    ("2.5", ERFCX_2_5),
                    ("5", ERFCX_5),
                    ("30", ERFCX_30),
                    ("100", ERFCX_100),
                    ("-1.5", ERFCX_NEG_1_5),
                ],
            ),
            (
                "erfi",
                |ctx, x| ctx.erfi::<2>(x, None),
                &[
                    ("0.5", ERFI_HALF),
                    ("1.234", ERFI_1_234),
                    ("2", ERFI_2),
                    ("2.5", ERFI_2_5),
                    ("5", ERFI_5),
                    ("20", ERFI_20),
                    ("50", ERFI_50),
                    ("-0.1234", ERFI_NEG_0_1234),
                    ("-1.5", ERFI_NEG_1_5),
                ],
            ),
        ];
        for (name, f, cases) in cases {
            for (x, want) in cases {
                check(format!("{name}({x})"), f(&ctx, &b2(x, 600)).unwrap().value(), want);
            }
        }
    }

    // The guard-digit heuristic should let all four functions converge in at most one retry for
    // typical inputs on every kernel path (series, elevated series, both asymptotic forms).
    #[test]
    #[cfg(any(feature = "std", feature = "tuning"))]
    fn ziv_few_retries_for_typical_inputs() {
        use crate::ziv::LAST_ZIV_RETRIES;
        const MAX_RETRIES: usize = 1;
        const UNTOUCHED: usize = usize::MAX;
        for p in [20usize, 50, 100, 500] {
            for literal in [
                "0.5", "1.234", "2", "2.5", "3", "6", "10", "26.5", "-0.1234", "-1.5",
            ] {
                let x = b2(literal, 600);
                type Fun =
                    fn(&Context<mode::HalfEven>, &Repr<2>) -> FpResult<FBig<mode::HalfEven, 2>>;
                let fs: [(&str, Fun); 4] = [
                    ("erf", |ctx, x| ctx.erf::<2>(x, None)),
                    ("erfc", |ctx, x| ctx.erfc::<2>(x, None)),
                    ("erfcx", |ctx, x| ctx.erfcx::<2>(x, None)),
                    ("erfi", |ctx, x| ctx.erfi::<2>(x, None)),
                ];
                for (name, f) in fs {
                    LAST_ZIV_RETRIES.with(|c| c.set(UNTOUCHED));
                    f(&Context::<mode::HalfEven>::new(p), &x).unwrap();
                    let retries = LAST_ZIV_RETRIES.with(|c| c.get());
                    // `UNTOUCHED`: the result was decided before the loop (saturation)
                    assert!(
                        retries == UNTOUCHED || retries <= MAX_RETRIES,
                        "{name}({literal}) at p={p} took {retries} retries"
                    );
                }
            }
        }
    }
}
