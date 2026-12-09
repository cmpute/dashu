# FMA-NTT 性能优化路线图

状态标记：`[ ]` 未做 · `[~]` 进行中 · `[x]` 已完成 · `[-]` 分析后否决

测量基准：Apple M1（NEON，`RUSTFLAGS="-C target-cpu=native"`），best-of-5 release 计时。
运行入口：

```sh
RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release \
  --features fma-ntt,tuning --lib mul::fma_ntt::tests::crossover_fma_ntt -- --ignored --nocapture --exact
RUSTFLAGS="-C target-cpu=native" cargo test -p dashu-int --release \
  --features fma-ntt,tuning --lib sqr::threshold_tests::crossover_fma_ntt_sqr -- --ignored --nocapture --exact
```

每项改动后必须：重跑上述两张表对照 `fma(ms)` / `default(ms)` 列；默认阈值只有在
端到端连续区间胜出后才调整，并同步更新 lib 内 `test_fma_ntt_candidate_windows`
的窗口用例与 CHANGELOG。

## 第一批（流水线胶水，小改动）——已完成并重新标定窗口（2026-12-09）

实测收益：fma 列全面下降 21-31%；4000 词以上全部反超整数 NTT（8000: +17%，
16000: +16%，32000: +17%，10700/11000: +28%）；窗口边界大幅下移，默认阈值从
MUL=1400/BAL=2600/SQR=2600 重标定为 **MUL=700 / BAL=1300 / SQR=1340**。

- [x] **SIMD Garner**：每系数的 `d·inv01 mod p1` 是 u128 软除法（M1 无硬件 128 位除法，
  子程序调用 ~50+ 周期 × t 次 ≈ 接近一整趟变换）。`d`、`inv01` 均在 `[0,p1)` 内，正是
  `Field::P1::mulmod_lanes` 的规范输入域——8 系数一批向量化，u128 只剩 `r0 + p0·u`
  一次 50×50 位乘加（无除法）。标量尾部（t % 8）保留 `garner_two`。
- [x] **twiddle 步长向量化**：每层 W 表现在是顺序标量 mulmod 链（每次变换 L−1 次，
  完全依赖链、延迟为主）。步长技巧：`W[8q+r] = (w^8)^q · w^r`——基向量 w^0..w^7
  （7 次标量）+ 步长链 h/8 次标量 + 每块一次 `mulmod_lanes` 向量化装配。
  h 是 2 的幂且 ≥ 8 时无尾部；h < 8 保留顺序展开。
- [x] **A/B 交错扫描**：forward_pair 里 A、B 先后各扫一遍（每块 W 加载两次、内存过两趟）。
  改为逐块交错处理，W 寄存器复用、单趟内存。
- [x] **窗口重标定**（第一批后的必然步骤）：平衡窗口从 2600 下探到 1300（1340-1408 的
  len-4096 岛实测胜 32-34%，2048 胜 29%，1800 胜 21%）；带上窗口从 1400 下探到 700
  （700×2099 胜 37%）；新增"带上方 b≥BAL 免利用率"子句（1600×4799 胜 11%、1750×5249
  胜 37%——chunked-toom4 随长操作数增长而 fma 在崖间平坦）。sqr 独立标定：T_SQR=1340
  且利用率地板 7/10（sqr 的 fma 优势更小，1800-1900 段在 5/8 地板下仍输 8%）。
- [x] **架构修复：梯子递归子隔离**。tuning 全 0 测试暴露：toom-3/toom-4 的闭式预算
  归纳假设"递归子需求更小"（子集合 = kara/simple/toom3），fma 作为梯子递归子会击穿
  预算（实测 pow_word_base 在 1816 词 sqr 分配不足 panic）。整数 NTT 靠"变换阈值 ≥
  toom4 阈值"的结构不变量规避。修法：BAL/SQR 阈值 clamp ≥ ntt()/3+2（可证：toom3/toom4
  的递归子 ≤ ntt()/3+1，两种调参组合均成立；带窗口只作用于顶层且链式预算已镜像，无需
  clamp）。 mul 的 balanced 语义值 1300 在默认 ntt()=4000 下有效地板为 1335，
  1300-1334 区间未测、保守放弃。
- [-] ~~归一化折进点乘~~：**分析后否决**。模乘 L⁻¹ 无论折到哪（点乘前预缩放 b̂、打包时
  缩放 digit、点乘后补乘），mulmod 总数不变（恒为每元素一次），只能改变调度不减少工作量。
  L⁻¹ 是模逆常数而非 2 的幂，无法像 2^k 那样折进 pinv 或移位。

## 第二批（结构性收益，中等工作量）

- [ ] **混合基数 3·2^k**：纯 2^k len 的"倍增悬崖"是实测最大损失源（t 刚过 len/2 时
  -22% ~ -87%）。p0−1 = 2³²·3·23·29·131、p1−1 = 2³²·3²·5³·233，公共奇因子 **3**——
  len=3·2^k 合法（3·2^k 阶单位根存在，compute_constants.py 扩展生成）。8192→12288→16384
  的粒度把悬崖从 2 倍削到 1.5 倍，利用率窗口大宽。改动：plan 的 len 枚举 + radix-3 蝶形核 +
  常数生成 + 基准重测（窗口须重新标定）。
- [ ] **DIF(正)/DIT(逆) 约定**：正向自然序进→位反序出、点乘（顺序无关）、逆向位反序进→
  自然序出——所有显式 bit-reversal 消失，为点乘折进蝶形铺路。预估 5-10%。

## 第三批（稳态主力，大改动）

- [ ] **radix-4 蝶形**：每点 root 乘从 1 降到 0.75，级数减半，一次处理 4×8 lane 的
  寄存器阻塞。预估变换级 20-30%。
- [ ] **延迟约减**：⚠️ 需要重新证明。已核界：mulmod 输入放宽到 2p 时 `h·pinv` 的 f64
  舍入误差涨到 1/4，单校正总偏差 1/2+1/4+1/4 = 1.02 **恰好越界**（规范 [0,p) 输入是
  0.8125）。可证方案是 mulmod 末尾双校正（|q−真值|<2，r∈(−2p,2p)），代价是每 mulmod
  多一个 select，换来加减层免条件约减。**点乘绝不能吃 ≥2p 输入**：16p² ≈ 2¹⁰⁴ 破坏
  e 的可表示性，q 界直接崩。任何值域改动必须整层重写误差表（规格 §4 的要求）。
- [x] **chunked FMA-NTT**：基础设施已实现（plan_chunked/add_signed_product_chunked/
  预算含 tail 加性/分派与链/包络接入，默认阈值 usize::MAX 关闭，可经
  `DASHU_THRESHOLD_FMA_NTT_CHUNKED` 强制；复用 helpers::add_signed_mul_split_into_chunks
  的 carry 与尾块逻辑，bound 从 Fn 放宽为 FnMut）。**基准结论（M1 NEON）：3:1~20:1 ×
  1000-8000 词全面落败 25-52%，窗口保持关闭**——根因是结构性的：整数 NTT 的 chunked
  模式用 b_pack=64（每 word 一个系数、len 更短、Proth 归约廉价）且 twiddle 每素数只算
  一次，而 f64 域数字宽度 ≤45 使系数多 42%、len 常翻倍，且每分块重新生成 twiddle。
  重开此窗口的先决条件：(a) 3/4 素数模式把数字宽度提到 48-64；(b) stage-major twiddle
  缓存消除每分块重生成。在此之前不平衡领地属于整数 NTT——这正是替换边界的正确含义。

## 第四批（外围）

- [ ] **3 素数 planner 模式**：b≤45 是两枚 2⁵⁰ 素数 P≈2¹⁰⁰ 的硬约束（整数 NTT 用
  3×2⁵⁷ 素数可开 b=64，每 word 一个系数，打包/CRT 近零开销——这是我们的结构性劣势）。
  第三枚素数让 P₃≈2¹⁵⁰、b=48 恒可行，在悬崖边缘 len 可能降一个 2 的幂，用 +50% 变换
  代价换 len 减半。做成 planner 按形状选择（2p@b vs 3p@b′），CRT 侧 `TripleWord`
  可从 `crt.rs` 复用回来。
- [ ] **运行时 ISA 分派**：首版按编译目标选路径。x86 上可学 `mul/simple.rs` 的 BMI2
  运行时检测先例，AVX-512 ZMM 单寄存器路径（wide 的 f64x8 在 AVX-512 下一个 ZMM 装满）。
- [ ] **NEON 反汇编验收**：主循环确认 `fmla`/`frintn` 融合指令、无寄存器溢出回写
  （规格 §3 验收项，尚未执行）。
- [ ] **x86 基准**：AVX2/AVX-512 上重测并按需调整三枚默认阈值（当前值按 M1 NEON
  实测写入，窗口是结构化的，但各 ISA 的常数不同）。

## 已确认的边界与教训

- mulmod 误差预算（规范 [0,p) 输入）：q 偏差 ≤ 1/2 + 1/8 + 1/8 + 1/16 = 0.8125 < 1。
  输入上限就是 p：2p 输入时 h·pinv ≈ 2p ≈ 2⁵¹，f64 乘积舍入 1/4，总 1.02 越界。
- 点乘输入必须是规范值；两条延迟值若都接近 2p，16p² ≈ 2¹⁰⁴ 破坏 e 的可表示性。
- len ≤ 45-bit 数字、p < 2⁵⁰ < 2⁵³ 是 f64 精确表示的前提；b 的理论上限约 50
  （q 界 1/2 + 3·2^(2b−103) < 1），但两素数容量在 b=46+ 时 min(m,n) < 16，无实用价值。
- 每次改 len 枚举/窗口规则后：lib 内 `test_fma_ntt_candidate_windows` 的每行用例
  都对应一行基准数据，须同步维护。
