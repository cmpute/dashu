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

两者都以 Lehmer 轮运行欧几里得算法：每一轮读取两个操作数的高位字，在其上模拟若干个欧几里得步，再把得到的小矩阵作用到完整的操作数上，
因此一轮的代价是线性的，并使较小的操作数缩短约一个字。一旦较大的操作数达到 128 个字（64 位字长下即 8k bit），各轮就把工作交给递归的*半约减*（half reduction）：
先把操作数的高半部分单独约减到其一半大小，再把这一约减对应的矩阵——经由乘法内核作用——施加到完整的操作数对上，使其推进同样的幅度。
递归的每一层只有在其余数保持在自身矩阵的某个认证倍数以上时才信任截断操作数对的商，因此每个复合步都是序列中的真实一步。
对随机操作数，在大约 128k bit 以下 Lehmer 轮仍然更快（最多快约 1.2 倍）；超过之后递归领先（256k bit 时约 1.3–1.5 倍，一百万 bit 时约 2.1–2.9 倍）。

## 部分欧几里得算法

`PartialEuclid` trait（来自 `dashu-base`，已为 `UBig` 和 `IBig` 实现）在 `(a, b)` 的绝对值上
运行带提前中止的欧几里得算法：返回标准欧几里得序列中首个满足 `curr <= bound` 的相邻余数对 `(prev, curr)`，即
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

多字核心与 `gcd` 共享 Lehmer 机制，对大操作数同样走递归半约减。由于单个复合步会覆盖多个欧
几里得子步，guess 会在真实余数可能触及界之前以认证余量中止，并且递归的每一层都以该界为
下界，因此即使单步会跳过穿越点，返回的仍是精确的首个穿越对。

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

如果需要反复用同一个模数除较长的被除数（例如构建余数树），可以使用 `new_with_reciprocal`。字长为 64 位时，模数达到 760 个字就会默认预计算倒数，构造时可能需要额外做一次除法。对于长度为 `s` 个字的模数，`%`、`div_rem` 和 `reduce` 每个分块最多可以处理商的 `s - 1` 个字。低于该阈值时，或在使用更短字长的默认配置下，构造过程与 `ConstDivisor::new` 相同。

```rust
use dashu::integer::{UBig, fast_div::ConstDivisor};

let t = UBig::ONE << 49_152;
let ring = ConstDivisor::new_with_reciprocal(&t - 3u8);
assert_eq!(t.sqr() % &ring, UBig::from(9u8));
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
