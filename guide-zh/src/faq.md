## 为什么这个库叫 `dashu`？

`dashu` 是"大数"（"dà shù"）的拼音罗马化。

<p align="center">
  <img src="./assets/dashu-logo.png" alt="dashu 标志：一棵风格化的榕树" width="200">
</p>

标志是一棵风格化的**榕树** 🌳——"大树"（"dà shù"）的原型形象。这是一个双关：大树（*big tree*）和大数（*big number*，即库的名字）在普通话中是同音词，因此一棵大树在视觉上代表了名字背后的"大数"。下垂的线条是榕树标志性的[气根](https://en.wikipedia.org/wiki/Aerial_root)。

## 为什么要使用 `dashu`？

`dashu` 的目标是成为 GNU GMP + MPFR + MPC 的 Rust 原生、符合人体工程学的替代品：任意精度整数、浮点数、有理数和复数，全部用纯 Rust 实现，完整支持 `no_std`，并提供任意基数的浮点数。

与其他 Rust crate 的对比：

| Crate | 纯 Rust | 完整 `no_std` | 整数 | 浮点数 | 有理数 | 复数 |
|-------|-----------|---------------|-----|-------|-------|---------|
| **dashu** | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| `num-bigint` | ✓ | ✗ | ✓ | ✗ | ✗ | ✗ |
| `ibig` | ✓ | ✓ | ✓ | ✗ | ✗ | ✗ |
| `rug` | ✗ (C/GMP) | ✗ | ✓ | ✓ | ✓ | ✓ |

`malachite` 也提供以性能为导向的纯 Rust 整数和有理数，但是面向 `std` 的，并且不涵盖任意精度浮点数或复数。与 `rug` 不同，`dashu` 没有 C 依赖——它在 Rust 能运行的任何地方构建和运行，包括 `no_std` 目标。

## 已知限制

- **没有 NaN。** 无效运算在便捷层会 panic，在上下文层返回 `Err(FpError)`。无穷是终态值，不是操作数——参见[标准合规性](./compliance.md)。
- **正确舍入的超越函数。** 实超越函数——`exp`、`exp_m1`、`ln`、`ln_1p`、三角与双曲函数族、`hypot`、`powi`、`powf`——均通过 Ziv 重试循环保证正确舍入。`dashu-cmplx` 的复数超越函数（`exp`、`log`、`powf`、`powi`、`sin`/`cos`/`tan`/`sin_cos`、`asin`/`acos`/`atan`、`sqrt`）经由其自身的 Ziv 循环正确舍入，同时认证实部与虚部；`tan` 采用免消去的双角公式（对所有有限 `|Im z|` 精确），`asin`/`acos` 采用因式分解的 $1-z^2=(1-z)(1+z)$（在 $z = \pm 1$ 处亦精确）。
- **复数功能覆盖。** `CBig` 提供域运算、`fma` 以及完整的初等与双曲超越函数族（双曲函数通过精确的旋转恒等式复用圆函数，共享其舍入认证）。
- **没有球体/区间运算。** 与 MPC 的实验性 `mpcb_t`（复数球体）不同，`dashu` 不提供区间或球体类型。这是一个刻意的范围选择：球体运算在上游仍是实验性的，如果/当它稳定后，最好由一个**独立的 crate** 在 `dashu-float`/`dashu-cmplx` 之上提供，而非耦合到核心类型。
## MSRV 与特性策略

当前 MSRV 为 **1.68**。这是**默认构建**（不启用任何可选特性）的 MSRV；某个可选特性可能要求更新的 Rust 版本。例如 `rkyv_v08` 需要 Rust ≥ 1.81（rkyv 0.8 的 MSRV），因此它被排除在 1.68 的 MSRV CI 构建之外，只在更新的工具链上可用。`dashu-int` 的 `simd` 特性更进一步：它需要 Rust ≥ 1.89（稳定的 AVX-512 intrinsics 与其 `wide` 依赖）且为 64 位字；与 crate 的所有 SIMD 后端一致，`simd` 从不在运行时探测 CPU：实际编译出哪个引擎、哪个 ISA 变体，由构建时启用的 target feature 决定（FMA 引擎对应 x86 `fma` 或 aarch64 NEON，IFMA 引擎对应 x86-64 上的 `avx512ifma` + `avx512f`，或 `avxifma` + `avx2` 的 256 位路径）。基线构建让所有 SIMD 引擎保持惰性、由整数算法处理全部乘积；启用了这些特性的构建产物在运行时需要匹配的 CPU。在其他平台上 `simd` 编译为空。第三方集成遵循带版本号的特性约定：稳定的依赖使用 `xxx_vYY`（例如 `rand_v08`），并附带一个指向某一版本的未编号 `xxx` 别名；而不稳定的依赖将 `xxx` 别名指向最新版本。完整解释请参阅 [Cargo 特性](./index.md#cargo-特性)。
