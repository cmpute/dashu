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
# three-prime prototype window (proto/fma-ntt-3prime branch only)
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
- [ ] **NEON 反汇编验收**：主循环确认 `fmla`/`frintn` 融合指令、无寄存器
  溢出回写（规格 §3 验收项）。
- [~] **延迟约减（lazy reduction）**：⚠️ 需要先解决证明问题。已核界：
  mulmod 输入放宽到 2p 时 `h·pinv` 的 f64 舍入误差涨到 1/4，单校正总偏差
  1/2 + 1/4 + 1/4 = 1.02 **恰好越界**（规范 [0,p) 输入是 0.8125）。可证
  方案是 mulmod 末尾双校正（|q−真值| < 2，r ∈ (−2p, 2p)），代价是每
  mulmod 多一个 select，换取加减层免条件约减。**点乘绝不能吃 ≥2p 输入**：
  16p² ≈ 2¹⁰⁴ 破坏 e 的可表示性，q 界直接崩。任何值域改动必须整层重写
  误差表（规格 §4 的要求）。
- [~] **3/4-prime 整字打包候选**：`p = 2⁵⁰ − d`（d = 13·2³²−1 / 19·2³²−1 /
  21·2³²−1，对 P0/P1/P2 精确成立）的无损打包：pack = lo + (x>>50)·d，
  hi < 2¹⁴、v < 3p < 2⁵²，全程 u64 无除法。3-prime 容量 2¹⁵⁰ 下 64×64 位
  系数乘积要求 min 系数数 ≤ 2²² 词，全部现实形状可行——但整数 NTT 在
  chunked 形状按形状选 (b_pack=48/56, k=2)，同 len 下 fma 需 3 管线 vs
  整数 2 管线，~30% 每蝶形优势抵不过 +50% 蝶形；该候选只作为 2-prime
  容量（b=43 时短边 ≤ ~1.07 万词）溢出后的大短边备选，且须与整数侧
  (b_pack, k) 同台对比后再定。
  **[2026-12-11 原型实测（M1 NEON，`proto/fma-ntt-3prime` 分支，
  `crossover_fma_ntt_three_prime`）——b=64 整字打包在平衡带的结构化窗口
  有真实收益，但必须做成窗口路由而非容量兜底：**
  (a) 2-prime 利用率地板拒绝的形状（b=42 档落到 mixed 76% < 13/16 或
  pure 57% < 5/8，默认跌去整数 NTT），3p 的 t=2n 整字数字数使变换长度
  减半且满利用 → 端到端 **−38~42%**（12300²、24600²、49200²×..56000²）；
  (b) 恰好 t=len 满利用的 2^j 边界（16384、32768、64000~65536）→
  **−17~18%**（3 管线 × 半长 vs 2 管线 × 全长 ≈ 0.83× 实测）；
  (c) 2-prime 仍接管的形状 3p 不可路由（最差 +48%，65600²：同 len 下
  3 管线 vs 2 管线）；chunked 带 10:1 等形状同样完败（+27~49%），
  仅 4:1 洞形（13000×52000，fma chunked 被窗口排除、默认走整数）赢
  −37%。结论：候选成立，路由谓词 ≈ “b=43 容量边界 ≤ 短边 且 2p 规划
  拒绝 且 3p len < 2p 可行 len”（须与 crossover 表逐行标定，sqr 需
  另测）；原型含 plan_three_prime + pack64 + 强制路径对拍测试，未接线
  分派。若采纳：plan() 加 k=3 臂、envelope 补 3·t 残差项、阈值/窗口
  测试/CHANGELOG 同步。]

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
