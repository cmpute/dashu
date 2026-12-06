`FBig`/`DBig` 和 `CBig` 提供误差函数族。与其他超越函数一样，这四个函数在每种舍入模式下都正确舍入。

| 函数 | 定义 | 方法 |
|---|---|---|
| 误差函数 | $\mathrm{erf}(z) = \frac{2}{\sqrt\pi}\int_0^z e^{-t^2}\,dt$ | `.erf()` |
| 互补误差函数 | $\mathrm{erfc}(z) = 1 - \mathrm{erf}(z)$ | `.erfc()` |
| 缩放互补误差函数 | $\mathrm{erfcx}(z) = e^{z^2}\,\mathrm{erfc}(z)$ | `.erfcx()` |
| 虚误差函数 | $\mathrm{erfi}(z) = -i\,\mathrm{erf}(iz)$ | `.erfi()` |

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

与所有不精确运算一样，这里也有两层 API：`Context::erf(&x, None)` 返回舍入结果，方法 `x.erf()` 则对其解包。

## 为什么需要 `erfcx`？

`erfc(x)` 的衰减速度约为 $e^{-x^2}/(x\sqrt\pi)$：在 `x = 28` 处它已经小到 `6.6 × 10⁻³⁴³`，超出了 `f64` 的表示范围，而 `erfcx(x)` 是 `0.0201…`——一个再普通不过的数。因此，凡是把 `erfc(x)` 与一个 $e^{x^2}$ 量级的因子相乘的公式，都应当改写成围绕 `erfcx` 的形式。

把高斯差分隐私转换为近似差分隐私就是一个例子。令 $x = (\varepsilon/\mu - \mu/2)/\sqrt{2}$、$y = (\varepsilon/\mu + \mu/2)/\sqrt{2}$，则

$$\log \delta(\varepsilon) = -x^2 - \log 2 + \log\big(\mathrm{erfcx}(x) - \mathrm{erfcx}(y)\big),$$

这一形式对任意 $x \ge 0$ 都不会超出表示范围；而同一量化成 `erfc` 时，中间因子会上溢和下溢。低估 $\delta$ 会削弱隐私保证，所以这里也正好用得上定向舍入模式（见[舍入](../float/rounding.md)）：对 `erfcx(x)` 用 `mode::Down`、对 `erfcx(y)` 用 `mode::Up`，二者之差就是精确差的下界；再把公式中其余因子同样向外舍入，由它算出的 $\delta$ 也是下界。

## 特殊值

在实数轴上：

| | −∞ | −0 | +0 | +∞ |
|---|---|---|---|---|
| `erf` | −1 | −0 | +0 | +1 |
| `erfc` | 2 | 1 | 1 | +0 |
| `erfcx` | +∞ | 1 | 1 | +0 |
| `erfi` | −∞ | −0 | +0 | +∞ |

对复数参数，`erf` 和 `erfi` 是奇函数，四个函数都满足共轭对称 `f(conj z) = conj f(z)`。此外还有 `erfc(−z) = 2 − erfc(z)`、`erfcx(−z) = 2e^{z²} − erfcx(z)` 和 `erfi(z) = −i·erf(iz)`；这些恒等式在舍入之前应用，因此结果的每一部分都是按它最终的值舍入的。实部为无穷时给出精确的极限——`erf(±∞ + iy) = ±1`、`erfc(+∞ + iy) = 0`、`erfc(−∞ + iy) = 2`、`erfcx(+∞ + iy) = 0`、`erfcx(−∞ + iy) = ∞`、`erfi(±∞ + iy) = ∞`——而虚部为无穷时极限不存在，返回 `Err(FpError::Indeterminate)`。

## 饱和与取值范围

`erf` 很快就饱和：当 `x ≳ 6` 时它在双精度下等于 `1`。结果仍然是正确舍入的——在 `HalfEven`、`Up` 和 `Zero` 下为 `1`，在 `Down` 下低一个 ulp，在 `Away` 下高一个 ulp——而互补的 `erfc(x)` 保留其真实的（极小的）值，不会下溢为零。在复平面上，`Re z` 很大时也是一样：`erf(z)` 坍缩到 `1`，而另一部分保留极小的残差。

`erfcx` 和 `erfi` 的增长速度约为 $e^{\mathrm{Re}(z^2)}$，因此当参数很大且 `Re z < 0`（对 `erfi` 是 `Re z > 0`）时，它们会超出指数范围，在 `Context` 层返回 `Err(FpError::Overflow)`（另一侧的 `erfc` 返回 `Err(FpError::Underflow)`）。

**已知限制。** 复数函数在参数较大时用渐近级数求值，每个级数都要求 `Re(z²)`（虚轴一侧则是 `Re((iz)²)`）相对于精度足够大。在对角线 `Re z = ±Im z` 附近两者都不满足，只能回退到幂级数，而幂级数必须消去大到 $e^{|z|^2}$ 的项。当这需要超过 32 768 位的额外精度时——大致对应 `|Re z| > 106` 且位于对角线上或其附近——`erf`、`erfc`、`erfcx` 和 `erfi` 会返回 `Err(FpError::Indeterminate)`，而不是为此花费时间。实数函数以及复平面的两条坐标轴不受影响。
