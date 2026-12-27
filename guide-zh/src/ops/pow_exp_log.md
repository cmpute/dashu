`dashu` 为整数、浮点数和复数类型提供幂、指数、对数和根函数族。对于 `FBig`/`DBig` 和 `CBig`，与所有不精确运算一样，它们以[两层形式](../types.md#两层-api)提供——返回舍入结果的 `Context` 层和解包结果的便捷层。

## 整数的幂与根

整数类型提供完整的幂与根函数族（根方法来自 `dashu-base` 中的 `SquareRoot` / `SquareRootRem` / `CubicRoot` / `CubicRootRem` / `NthRoot` / `NthRootRem` trait）：

- `pow(exp)` — 幂运算（`exp` 为 `usize`）。
- `sqr()` / `cubic()` — 平方 / 立方，比显式书写 `x * x` / `x * x * x` 更快。
- `sqrt()` / `sqrt_rem()`、`cbrt()` / `cbrt_rem()` — 平方 / 立方根，余数变体一次返回 `(根, 余数)`（对 `sqrt_rem`，`root² ≤ self < (root+1)²`）。
- `nth_root_rem(n)` — n 次方根连同余数，一次返回 `(根, 余数)`（对非负输入，`root^n ≤ self < (root+1)^n`）。
- `ilog(&base)` — 以 `base` 为底的对数（截断）。

`UBig` 和 `IBig` 还有一个固有方法 `nth_root(n)`，返回 `(根, exact)`——向零取整的下取整 n 次方根以及 `根^n == self` 是否成立；对复合次数，它既不物化余数也不多算一次幂。与所有固有方法一样，它在方法调用位置遮蔽 `NthRoot::nth_root`，只需要根时请显式调用 trait。对负的 `IBig`，固有 `nth_root` 与 trait 一样在偶数 `n` 时 panic。

`IBig::sqrt` 返回 `UBig`，对负值会 panic；对负的 `IBig` 取偶次 `nth_root` 也会 panic。`NthRoot` 为 `UBig` 和 `IBig` 实现，`NthRootRem` 为 `UBig` 和原始无符号整数实现。`ilog` 对零或以 0 或 1 为底会 panic。

```rust
use dashu::base::{CubicRoot, NthRoot, NthRootRem, SquareRoot, SquareRootRem};
use dashu::integer::{IBig, UBig};

let n = UBig::from(10u32);
assert_eq!(n.pow(3), UBig::from(1000u32));
assert_eq!(n.sqr(), UBig::from(100u32));
assert_eq!(n.cubic(), UBig::from(1000u32));
assert_eq!(UBig::from(1000u32).sqrt_rem(), (UBig::from(31u8), UBig::from(39u8)));
assert_eq!(UBig::from(27u8).cbrt(), UBig::from(3u8));
assert_eq!(UBig::from(1001u16).nth_root(3), (UBig::from(10u8), false));
assert_eq!(IBig::from(-1024).nth_root(5), (IBig::from(-4), true));
assert_eq!(NthRoot::nth_root(&UBig::from(1024u16), 5), UBig::from(4u8));
assert_eq!(
    NthRootRem::nth_root_rem(&UBig::from(1024u16), 5),
    (UBig::from(4u8), UBig::from(0u8))
);
```

## 实数函数

- 指数函数：`exp`、`exp_m1`（$e^x - 1$，在零附近精度更高）。
- 对数函数：`ln`、`ln_1p`（$\ln(1+x)$，在零附近精度更高），以及 2 和 10 为底的对数 `log2`、`log10`（正确舍入；对底数的精确幂返回精确整数）。
- 幂与根：`powi(IBig)`、`powf(&FBig)`、`sqr`、`cubic`、`sqrt`、`cbrt`、`nth_root(&n)` 以及 `hypot(&other)`（$\sqrt{x^2+y^2}$，不会溢出）。
- 常数：`FBig::pi(precision)` 计算 π，`FBig::e(precision)` 计算 *e*。π 可通过 [`CachedFBig`](../float/cached.md) 在多次调用间复用；*e* 自洽（不依赖其它常数），由 `Σ 1/k!` 的二分裂（binary splitting）直接求值，因此不缓存。

（`exp2`/`exp10` 将推迟到后续版本。）

## 复数函数

`CBig` 镜像了实数函数集，提供 `exp`、`ln`、`sqrt`、`powi` 和 `powf`，基于实数实现构建。其恒等式为

$$\exp(x+iy) = e^x(\cos y + i\sin y), \qquad \log z = \ln|z| + i\,\arg z,$$

其中 `ln` 的主支割线在 $(-\infty, 0]$ 上——因此虚部零的符号决定了支割线的一侧。完整的 C99 Annex G 特殊值和支割线表请参见[标准合规性](../compliance.md)。
