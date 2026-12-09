`dashu-int` 提供最大公约数和模运算原语。

## 最大公约数

`Gcd` trait（来自 `dashu-base`）提供 `gcd`，`ExtendedGcd` 提供 `gcd_ext`，后者返回 `(gcd, x, y)`，满足 $a\cdot x + b\cdot y = \gcd(a,b)$。

```rust
use dashu::base::Gcd;
use dashu::integer::UBig;

let a = UBig::from(12u8);
let b = UBig::from(8u8);
assert_eq!((&a).gcd(&b), UBig::from(4u8));
```

## 部分欧几里得算法

`PartialEuclid` trait（来自 `dashu-base`，已为 `UBig` 实现）在 `(a, b)` 上运行带提前中止的欧
几里得算法：返回标准欧几里得序列中首个满足 `curr <= bound` 的相邻余数对 `(prev, curr)`，即
`prev > bound >= curr`。若 `b` 本身已不超过界，则直接返回 `(a, b)`；若序列先终止，则返回
`(gcd, 0)`。当 `a <= b` 或 `a <= bound` 时 panic。

这是 [Cornacchia 方法]求解 $x^2 + d\,y^2 = m$ 所需的余数预言机：对 `(m, r)`——其中
$r^2 \equiv -d \pmod m$——以 `bound = √m` 运行部分欧几里得算法，然后检查 `m - curr²` 是否为
`d` 的完全平方倍数。

```rust
use dashu::base::PartialEuclid;
use dashu::integer::UBig;

// (34889, 12125) 的欧几里得序列为 34889, 12125, 10639, 1486, 237, 64, ...
let (prev, curr) = UBig::from(34889u32)
    .partial_euclid(UBig::from(12125u32), &UBig::from(186u32)); // bound = ⌊√34889⌋
assert_eq!(prev, UBig::from(237u32));
assert_eq!(curr, UBig::from(64u32));
```

多字核心与 `gcd` 共享 Lehmer 机制。由于单个 Lehmer 步会复合多个欧几里得子步，复合 guess 会
在真实余数可能触及界之前以认证余量中止，因此即使单步会跳过穿越点，返回的仍是精确的首个穿
越对。

[Cornacchia 方法]: https://en.wikipedia.org/wiki/Cornacchia%27s_algorithm

## 精确除法

`DivExact` / `DivExactAssign` trait（经由 `dashu-base` 从 `num-modular` 重新导出，预计算类型为空 `()`）计算精确商：`div_exact` 消费被除数，在 `rhs` 整除时返回 `Some(self / rhs)`，否则返回 `None`；`div_exact_assign` 原位替换被除数，成功时返回 `true`（否则保持原值不变）。两者都需要额外传入 `&()` 作为预计算参数。在 `UBig` 上，除以单字因子使用 Hensel（2-adic）除法，原位运行、无需临时分配。

```rust
use dashu::base::{DivExact, DivExactAssign};
use dashu::integer::UBig;

let a = UBig::from(10u32).pow(8) * 7u32; // 700000000
assert_eq!(a.clone().div_exact(UBig::from(10u32).pow(8), &()), Some(UBig::from(7u32)));
assert_eq!(a.div_exact(UBig::from(3u32), &()), None); // 3 不能整除

// 原位形式
let mut b = UBig::from(10u32).pow(8) * 7u32;
assert!(b.div_exact_assign(UBig::from(10u32).pow(8), &()));
assert_eq!(b, UBig::from(7u32));
```

## 整除性与因子移除

`is_multiple_of(&rhs)` 判断 `rhs` 是否恰好整除该值——比 `% rhs == 0` 更快。要剥离一个数的所有因子，可使用 `UBig::remove(&mut self, factor)`：它除掉 `factor` 的每一次出现，并返回其指数（即当 `self = factor^k · rest` 时返回 `Some(k)`），当 `factor` 为 0、1 或 `self` 为 0 时返回 `None`。`remove_word` 是单字因子的特化版本。

```rust
use dashu::integer::UBig;

let mut a = UBig::from(8u32) * 3u32; // 24 = 2³ · 3
assert_eq!(a.remove(&UBig::from(2u32)), Some(3));
assert_eq!(a, UBig::from(3u32));
assert!(UBig::from(10u32).is_multiple_of(&UBig::from(5u32)));
```

## 模运算

对于针对固定模数的重复运算，可预计算一个 `ConstDivisor` 并将值约化为 `Reduced`。加法、减法、乘法、幂运算、开平方和求逆随后基于预计算的模数运行，结果以 `(mod N)` 形式输出。

```rust
use dashu::integer::{UBig, fast_div::ConstDivisor};

let ring = ConstDivisor::new(UBig::from(10000u32));
let x = ring.reduce(12345);
let y = ring.reduce(55443);
assert_eq!(format!("{}", x - y), "6902 (mod 10000)");
```

当被除数远长于模数时（批量试除、乘积树与余数树），请用 `new_with_full_preinv` 构造除数：它预先计算一个除数长度的预逆元，使 `%`、`div_rem` 和 `reduce` 按模数长度的块逐块处理长被除数，而不是运行通用除法。一旦被除数达到模数的数倍长度，约化时间大约减半；代价是构造时多做一次两倍模数长度的除法。

```rust
use dashu::integer::{UBig, fast_div::ConstDivisor};

let m = UBig::from(2u8).pow(4096) - UBig::from(1u8);
let ring = ConstDivisor::new_with_full_preinv(m.clone());
let x = UBig::from(2u8).pow(65536);
assert_eq!(&x % &ring, ring.reduce(x).residue());
```

对于素数模数，`.sqrt()` 返回二次剩余的两个平方根中较小的那个，非剩余则返回 `None`：

```rust
use dashu::integer::{UBig, fast_div::ConstDivisor};

let ring = ConstDivisor::new(UBig::from(17u8));
assert_eq!(ring.reduce(4).sqrt().map(|r| r.residue()), Some(UBig::from(2u8))); // 13² = 4 (mod 17)
assert!(ring.reduce(3).sqrt().is_none()); // 3 是二次非剩余
```

模数不必是素数：返回的根一定是真正的平方根；只有当元素的 Jacobi 符号为 -1 时，`None` 才表示无根。

## Montgomery 约化器

对于**奇数模数**，`MontgomeryRepr` 提供 [Montgomery 形式]模运算——是上述 Barrett 式 `ConstDivisor`/`Reduced` 的替代方案。模乘法是普通乘法后接一次 Montgomery 约化（REDC），而非除法，因此当 REDC 的代价低于除法时，它比 Barrett 更快。

Montgomery 乘法、平方和幂运算在约 256–4096 位范围内优于 `Reduced`；超过约 8 kbits 时两者性能相当。**对于求逆密集型工作负载，请优先使用 `Reduced`**——Montgomery 求逆必须先退出 Montgomery 形式、运行扩展最大公约数算法、再重新进入，而 `Reduced` 可直接求逆。

```rust
use dashu::integer::{UBig, monty::MontgomeryRepr};

// 一个 Mersenne 素数（奇数）。
let p = UBig::from(2u8).pow(607) - UBig::ONE;
let ring = MontgomeryRepr::new(p.clone());

// 将值约化为 Montgomery 形式，然后进行模乘 / 平方 / 幂运算
let a = ring.reduce(123);
assert_eq!(a.pow(&(p - UBig::ONE)), ring.reduce(1)); // Fermat: a^(p-1) = 1 (mod p)
```

`MontgomeryRepr::new(m)` 要求 `m` 为奇数；`ring.reduce(x)` 将 `x` 转换为 Montgomery 形式，得到的 `Montgomery` 值支持 `+`、`-`、`*`、`.sqr()`、`.pow(&exp)`、`.sqrt()` 和 `.inv()`。

[Montgomery 形式]: https://en.wikipedia.org/wiki/Montgomery_modular_multiplication

## 丢番图逼近

实数的有理逼近——容差范围内的最简有理数、连分数——位于 `RBig` 上；关于 `simplest_in` / `nearest`，请参见[类型转换](../convert.md#转换到-rbig)。
