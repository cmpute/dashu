`FBig`/`DBig` and `CBig` provide the error function family. Like the other transcendentals, all four functions are correctly rounded in every rounding mode.

| function | definition | method |
|---|---|---|
| error function | $\mathrm{erf}(z) = \frac{2}{\sqrt\pi}\int_0^z e^{-t^2}\,dt$ | `.erf()` |
| complementary error function | $\mathrm{erfc}(z) = 1 - \mathrm{erf}(z)$ | `.erfc()` |
| scaled complementary error function | $\mathrm{erfcx}(z) = e^{z^2}\,\mathrm{erfc}(z)$ | `.erfcx()` |
| imaginary error function | $\mathrm{erfi}(z) = -i\,\mathrm{erf}(iz)$ | `.erfi()` |

```rust
use core::str::FromStr;
use dashu::float::DBig;

let x = DBig::from_str("1.25")?.with_precision(12).value();
assert_eq!(x.erf(), DBig::from_str("0.922900128256")?);
assert_eq!(x.erfc(), DBig::from_str("0.0770998717435")?);
assert_eq!(x.erfcx(), DBig::from_str("0.367822916452")?);
assert_eq!(x.erfi(), DBig::from_str("2.66913428868")?);
# Ok::<(), dashu_base::ParseError>(())
```

As for every inexact operation, the two layers apply: `Context::erf(&x, None)` returns the rounding result, the method `x.erf()` unwraps it.

## Why `erfcx`?

`erfc(x)` decays like $e^{-x^2}/(x\sqrt\pi)$: at `x = 28` it is down to `6.6 × 10⁻³⁴³`, beyond what an `f64` can hold, while `erfcx(x)` is `0.0201…` — a perfectly ordinary number. A formula that multiplies `erfc(x)` by something of size $e^{x^2}$ should therefore be rearranged around `erfcx`.

Converting Gaussian differential privacy to approximate differential privacy is a case in point. With $x = (\varepsilon/\mu - \mu/2)/\sqrt{2}$ and $y = (\varepsilon/\mu + \mu/2)/\sqrt{2}$,

$$\log \delta(\varepsilon) = -x^2 - \log 2 + \log\big(\mathrm{erfcx}(x) - \mathrm{erfcx}(y)\big),$$

and this form stays in range for every $x \ge 0$, whereas the same quantity written with `erfc` over- and underflows in its intermediate factors. Since underestimating $\delta$ would weaken the privacy guarantee, this is also a natural place for the directed rounding modes (see [Rounding](../float/rounding.md)): `mode::Down` for `erfcx(x)` and `mode::Up` for `erfcx(y)` make their difference a rigorous lower bound of the exact one, and with the remaining factors of the formula evaluated outward in the same way, the $\delta$ computed from it is a lower bound too.

## Special values

On the real line:

| | −∞ | −0 | +0 | +∞ |
|---|---|---|---|---|
| `erf` | −1 | −0 | +0 | +1 |
| `erfc` | 2 | 1 | 1 | +0 |
| `erfcx` | +∞ | 1 | 1 | +0 |
| `erfi` | −∞ | −0 | +0 | +∞ |

For complex arguments `erf` and `erfi` are odd and all four functions respect conjugation, `f(conj z) = conj f(z)`. Further, `erfc(−z) = 2 − erfc(z)`, `erfcx(−z) = 2e^{z²} − erfcx(z)` and `erfi(z) = −i·erf(iz)`; these identities are applied before rounding, so each part of the result is rounded as the value it finally is. An infinite real part gives the exact limit — `erf(±∞ + iy) = ±1`, `erfc(+∞ + iy) = 0`, `erfc(−∞ + iy) = 2`, `erfcx(+∞ + iy) = 0`, `erfcx(−∞ + iy) = ∞`, `erfi(±∞ + iy) = ∞` — while an infinite imaginary part has no limit and is reported as `Err(FpError::Indeterminate)`.

## Saturation and range

`erf` saturates quickly: for `x ≳ 6` it is `1` to double precision. The exact value stays short of `1` in magnitude, so the result is still correctly rounded: `1` under `HalfEven`, `HalfAway`, `Up` and `Away`, the value one ulp below `1` under `Down` and `Zero`. The complementary `erfc(x)` keeps its true (tiny) value instead of flushing to zero. In the complex plane the same holds for a large `|Re z|`: the real part of `erf(z)` collapses onto `±1` by the same rule while the other part keeps the tiny residual.

`erfcx` and `erfi` grow like $e^{\mathrm{Re}(z^2)}$, so for a large argument with `Re z < 0` (resp. `Re z > 0`) they exceed the exponent range and return `Err(FpError::Overflow)` at the `Context` layer (`erfc` returns `Err(FpError::Underflow)` on the other side).

**Known limitation.** For a large argument the complex functions are evaluated by asymptotic series. The series for the sector about the real axis reaches the precision (in bits) once `1.44·|z|²` is at least that large, the one for the sector about the imaginary axis once about `1.2·((Im z)² − (Re z)²) − log₂ c` is, with `c = |z|²/((Im z)² − (Re z)²)`. In the wedge around each diagonal `Re z = ±Im z` neither does, and the fallback power series has to cancel terms as large as $e^{|z|^2}$, which it does at an elevated precision of up to 32 768 extra bits, roughly enough for `|Re z| ≤ 106`. An argument beyond that which is still out of reach of the series (`erf(200 + 200.3i)` at 200 bits, for instance) returns `Err(FpError::Indeterminate)` instead of spending the time: `erf`, `erfc` and `erfcx` when it lies on the imaginary-axis side of a diagonal, `erfi` when it lies on the other side. The wedge narrows as the precision grows, and the real functions and the two axes of the complex plane are not affected.
