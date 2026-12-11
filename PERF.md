# FMA-NTT 设计决策与遗留路线

> 本文只保留**已否决/待验证的设计决策**与**遗留验收项**。已落地工作的
> 实现记录见 CHANGELOG 与 git 历史；性能标定见 `crossover` 基准（入口命令
> 见下）。状态标记：`[ ]` 未做 · `[~]` 分析后暂缓 · `[x]` 已完成 · `[-]`
> 分析后否决。

## 性能基准入口（标定用）

Apple M1 实测基准（NEON，`RUSTFLAGS="-C target-cpu=native"`，best-of-5）。
**x86 机器上同命令重跑即为 ISA 确认**（AVX2/AVX-512 的常数重测待办见下）：

```sh
RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release \
  --features fma-ntt,tuning --lib mul::fma_ntt::tests::crossover_fma_ntt -- --ignored --nocapture --exact
RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release \
  --features fma-ntt,tuning --lib sqr::threshold_tests::crossover_fma_ntt_sqr -- --ignored --nocapture --exact
# three-prime window (the adopted multiplication window)
RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release \
  --features fma-ntt,tuning --lib mul::fma_ntt::tests::crossover_fma_ntt_three_prime -- --ignored --nocapture --exact
```

基准纪律：短形状（< 5 ms）必须在稳态时钟下测——冷启动首形状会慢 2-3×，
且不同后端受频率爬坡影响不对称，会翻转比较方向（2026-12-09 实测教训）。
每项改动后必须重跑对照 `fma` / `default` 列；默认阈值只有在端到端连续
区间胜出后才调整，并同步更新 lib 内 `test_fma_ntt_candidate_windows`。

## 已否决的设计（勿重新踩坑）

- [-] **归一化折进点乘**：模乘 L⁻¹ 无论折到哪（点乘前预缩放 b̂、打包时缩放
  digit、点乘后补乘），mulmod 总数不变，只能改变调度不减少工作量。L⁻¹ 是
  模逆常数而非 2 的幂，无法折进 pinv 或移位。
- [-] **radix-4 蝶形（模块域）**：复杂算术里 radix-4 的 25% 乘法节省来自
  复乘 = 4 次实乘的折叠；模块域每次 mulmod 就是一次乘法，融合两级 radix-2
  的 radix-4 蝶形需要 5 次 mulmod/4 点 vs 分开的 4 次，**乘法数反而更多**，
  只剩内存趟数减半（约 10-15%）。DIF/DIT 落地后每级已无位反转、且 m=2
  末级天然免费，边际收益进一步缩小。
- [-] **ZST 化 Field（每素数单元结构 + trait）**：release-fast 实测蝶形块
  （h=8192）ZST 泛型比值传递 `Field { p, pinv }` **慢 2.36×**（24.7µs vs
  10.5µs；trait 方法与自由泛型函数两种形态一致，`#[inline]` 均已加）。
  机制：值传递的 16 字节结构体经 SROA 拆为标量后，LLVM 把 block 循环内联
  融合成大单元（splat 外提 + 运算链跨调用融合）；ZST+trait 单态化体在
  opt-level=2 + codegen-units=256 下优化更差。**运行期结构体是正确设计**。

## 待验证/待办（按优先级）

- [ ] **x86 ISA 确认**：AVX2/AVX-512 上用上方入口重测两张表，按需调整
  默认阈值。当前值按 M1 NEON 写入；窗口是结构化的，但各 ISA 的常数不同。
  编译语义注记：后端只在融合 fma 目标上编译——`wide` 的 mul_add 泛型回退
  是不融合的 `(a*b)+c`，双重舍入会击穿 mulmod 预算（PR #159 CI 实测抓出）；
  无融合指令的目标上 feature 是 no-op，整数阶梯原样接管。
- [x] **NEON 反汇编验收**（2026-12-12，release-fast asm，M1）：蝶形热循环
  `simd_block_dif` 内 **零调用**（4 个 bl 全为越界 panic 冷路径）、**零 sp 相对
  向量溢出**、每 8-lane 批 **4 条 `fmla.2d`**（`e` 的单舍入计算确实走融合
  fma——精确性契约在 codegen 后成立）。舍入不用 `frintn`：wide 的
  round_ties_even 在 portable_simd/aarch64 上走 magic-number 技巧
  （`fadd 2^52`/`fsub 2^52` 对，q ∈ [0, 2⁵²) 值域内精确）+ 标量尾部
  `frintx`（FPCR.RMode 默认 ties-even）——与规格字面预期不同但行为等价
  （三变体输出逐位一致实测）。gen_twiddles 的 sp 访问密度 0.08%（冷路径）。
- [~] **延迟约减（lazy reduction）**：⚠️ 需要先解决证明问题。已核界：
  mulmod 输入放宽到 2p 时 `h·pinv` 的 f64 舍入误差涨到 1/4，单校正总偏差
  1/2 + 1/4 + 1/4 = 1.02 **恰好越界**（规范 [0,p) 输入是 0.8125）。可证
  方案是 mulmod 末尾双校正（|q−真值| < 2，r ∈ (−2p, 2p)），代价是每
  mulmod 多一个 select，换取加减层免条件约减。**点乘绝不能吃 ≥2p 输入**：
  16p² ≈ 2¹⁰⁴ 破坏 e 的可表示性，q 界直接崩。任何值域改动必须整层重写
  误差表（规格 §4 的要求）。
- [x] **3-prime 整字打包（2026-12-11 已采纳，乘法窗口）**：`p = 2⁵⁰ − d`
  （d = 13·2³²−1 / 19·2³²−1 / 21·2³²−1，对 P0/P1/P2 精确成立）的无损打包：
  pack = lo + (x>>50)·d，hi < 2¹⁴、v < 3p < 2⁵²，两次条件减法归范，全程
  u64 无除法。窗口谓词（`transform::fma_three_prime_candidate`，实测标定
  于 `crossover_fma_ntt_three_prime`）：**2-prime 规划拒绝 ∧ 整数 NTT 自身
  被选到 K=3（b_pack=64 档，N 与 3p 相同）∧ 3p 计划 ≥5/8 利用**。机理：
  int 的 b48 档系数数迫使 N 翻倍时它会改选 (b_pack=64, K=3)——与 3p 完全
  相同的 (N, 3 管线) 形状，f64 引擎实测快 1.6-1.7×（12300² −38%、24600²/
  26000² −41%、49200² −42%）；int 走 K=2 时同 N 下第三条管线输（12288²
  +10%），窗口必须关闭。b64 当选在数学上蕴含 3p 利用率 >75%（T > 0.75N），
  5/8 地板是形式保险。**未采纳的相邻区**：2p 仍接管的 2/3 长度步（32000²
  实测 +3%、同结构 64000² 却 −18%——不一致，保守不路由，放弃 16384²/32768²
  /64000² 的 −17~18% 满利用赢面）；chunked 带只测到 4:1 洞形单点 −37%，
  不构成连续区间，暂不路由；**sqr 表未标定，平方一律不走 3p**。多素数
  Garner 写回与 k 参数化管线随本窗口转正（P3 的 4-prime 档继续 banked：
  同 len 下 K=4 劣于 K=3，无容量动机——min 边 ≤ 2²² 词已覆盖全部可分配
  形状）。

## 已确认的边界与教训

- mulmod 误差预算（规范 [0,p) 输入）：q 偏差 ≤ 1/2 + 1/8 + 1/8 + 1/16 =
  0.8125 < 1。输入上限就是 p（2p 输入见延迟约减条）。
- len（车道系数）≤ 45-bit 数字、p < 2⁵⁰ < 2⁵³ 是 f64 精确表示的前提；
  车道余数宽度上限约 50 bit（q 界 1/2 + 3·2^(2b−103) < 1），但两素数容量
  在 b=46+ 时 min(m,n) < 16，无实用价值。**源数字宽度不受车道上限约束**
  （打包时先约减到素数域，见 3/4-prime 条）。
- 窗口维护纪律：lib 内 `test_fma_ntt_candidate_windows` 的每行用例都对应
  一行基准数据，改 len 枚举/窗口规则后须同步维护。
- 运行时 ISA 分派（若将来做）：变换层已收拢为 `mul::transform`（单分派位
  + TransformPlan 引擎枚举，candidate/execute/budget/envelope 四臂）——
  新引擎在该模块内加变体 + 窗口谓词 + 执行/预算臂即可，外部零改动；运行时
  检测意味着窗口谓词读运行时特征而非编译 cfg。
