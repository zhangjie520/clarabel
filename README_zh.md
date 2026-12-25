# clarabel.mbt — 纯 MoonBit 高性能多锥凸优化内点法求解器

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel-38bdf8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](./LICENSE)
[![CI Matrix: 3 OS x 4 Targets](https://img.shields.io/badge/Matrix-Linux%20%7C%20macOS%20%7C%20Windows%20%C3%97%204%20Targets-success.svg)](#多后端验证与实测基准)
[![Coverage: 92.0% (Core 93.7%)](https://img.shields.io/badge/Coverage-92.0%25%20(Core%2093.7%25)-brightgreen.svg)](#多后端验证与实测基准)

[English README](./README.mbt.md) · [**纯 Wasm 浏览器在线交互演示**](https://zhangjie520.github.io/clarabel/demo/) · [**64 题工业级稀疏对拍报告 (最高 n=2,000)**](./INDUSTRIAL_BENCHMARKS.md) · [**微基准与三轮优化报告**](./BENCHMARKS.md) · [**已知数值边界与工程局限**](./LIMITATIONS.md) · [**Mooncakes 发包清单**](./RELEASE_CHECKLIST.md)

**`clarabel.mbt`**（`zhangjie520/clarabel`）是牛津大学 Oxford Control Group 知名凸优化求解器 [**Clarabel.rs**](https://github.com/oxfordcontrol/Clarabel.rs)（`v0.11.1`，`Apache-2.0`）的 **100% 纯 MoonBit 零 FFI 原生移植版**，求解标准形式凸锥规划问题：

$$
\begin{aligned}
\min_{x,\, s} \quad & \frac{1}{2} x^T P x + q^T x \\
\text{s.t.} \quad & A x + s = b, \quad s \in \mathcal{K}
\end{aligned}
$$

代码不依赖任何 C / BLAS / LAPACK 外部链接库，全部基于纯 MoonBit 数值线性代数实现，可在 **`wasm`、`wasm-gc`、`js`、`native`** 四大后端零警告编译与运行。

---

## 支持全部 7 类核心凸锥

| 锥类型 | MoonBit 构造器 | 数学定义与典型应用 |
| :--- | :--- | :--- |
| **零锥 (Zero)** | `ZeroConeT(dim)` | $s = 0$，线性等式约束 |
| **非负象限锥 (Nonnegative)** | `NonnegativeConeT(dim)` | $s \ge 0$，线性规划 (LP)、二次规划 (QP) 边界与 Box 约束 |
| **二阶锥 (Second-Order)** | `SecondOrderConeT(dim)` | $\|x_{1:}\|_2 \le x_0$，Markowitz 投资组合优化、鲁棒优化、QCQP（支持稀疏展开） |
| **指数锥 (Exponential)** | `ExponentialConeT` | $\operatorname{cl}\{(x,y,z): y e^{x/y}\le z,\,y>0\}$，最大熵模型、逻辑回归、KL 散度、几何规划 |
| **幂锥 (Power)** | `PowerConeT(alpha)` | $x^\alpha y^{1-\alpha} \ge \|z\|,\,x,y\ge 0$，$L_p$ 范数回归与分数幂目标 |
| **广义幂锥 (GenPower)** | `GenPowerConeT(alpha, dim2)` | $\prod u_i^{\alpha_i} \ge \|\mathbf{w}\|_2$，多资产效用函数与高维稀疏幂锥 |
| **半正定锥 (PSDTriangle)** | `PSDTriangleConeT(dim)` | 上三角向量化矩阵 $S \succeq 0$，**半定规划 (SDP)**、Max-Cut 松弛、LMI 特征值上界 |

---

## 核心技术与工程模块架构

- **纯 MoonBit 稀疏线性代数、稀疏 SDP 弦图分解与内点法底座**（`csc.mbt`、`amd.mbt`、`qdldl.mbt`、`chordal.mbt`、`dense.mbt`、`cones.mbt`、`kkt.mbt`、`equilibration.mbt`、`presolver.mbt`、`solver.mbt`、`json_io.mbt`）：
  - 自研 AMD 近似最小度重排 + **零遍历 CSR 预计算 QDLDL** 稀疏 $LDL^T$ 分解 + 参数化单位缩放因子缓存 + 静态/动态正则化 + 融合迭代精化
  - 自研 **稀疏 SDP 弦图分解（`chordal.mbt`）**：聚合稀疏掩码检测 + AMD/QDLDL 弦图补全 + Pothen-Sun 超节点团树 + 全 3 种团合并策略（`clique_graph` / `parent_child` / `none`）+ Compact/Standard 重写 + Vandenberghe-Andersen 对偶 PSD 矩阵补全（**30×30 稀疏 SDP 实测提速 176.7×，`100×100` SDP 仅 `4.14 ms` Native = `1.005×` 于 Rust、`8.67 ms` 纯 Wasm！**）
  - 自研 $n\times n$ Cholesky、Cyclic Jacobi 对称特征值求解器、One-Sided Jacobi SVD 与对称 Kronecker 积 `skron_triu`
  - 全 7 类锥核（含 Wright-$\omega$、三阶 Mehrotra 校正、SOC/GenPow 稀疏展开、Ruíz 均衡化、Presolver、齐次自对偶嵌入 HSDE 与 Clarabel.rs JSON 双向兼容 I/O）
- **易用三元组构建器与问题校验器（`builder.mbt`）**：
  - `CscBuilder`：支持 `(row, col, val)` 三元组自动排序、重复项累加合并、上三角过滤/严格校验（`push_triu` / `push_sym` / `build_triu`）、越界与非有限值检查，以及无 `abort` 的 `CscMatrix::try_from_triplets`
  - `ProblemBuilder`：按约束块增量建模，自动同步维护 `(P, q, A, b, cones)`，杜绝手写 `colptr/rowval` 错位
  - `validate_problem`：求解前结构与维度审计，输出含非致命建模告警的 `ProblemValidationReport`
- **独立原对偶证书与全 7 锥成员审计器（`diagnostics.mbt`）**：
  - `verify_solution`：脱离求解器内部缩放，独立校验原始残差 $\|Ax+s-b\|_\infty$、对偶残差 $\|Px+q+A^T z\|_\infty$、对偶间隙、互补间隙 $|s^T z|$、全部 7 类原始锥 $s \in \mathcal{K}$ 与对偶锥 $z \in \mathcal{K}^*$ 严格成员资格，以及 `PrimalInfeasible` / `DualInfeasible` 的 Farkas 不可行射线证书
- **工业标准格式解析器与 JSON I/O（`mps_parser.mbt`、`sdpa_parser.mbt`、`json_io.mbt`）**：
  - 零依赖纯 MoonBit **MPS / QPS 解析器**（`parse_mps`）：完整支持 Netlib / Maros-Meszaros LP/QP 标准段（`ROWS`、`COLUMNS`、`RHS`、`RANGES`、`BOUNDS`、`QUADOBJ`、`QMATRIX`、`OBJSENSE`）
  - 零依赖纯 MoonBit **SDPA `.dat-s` 解析器**（`parse_sdpa`）：完整支持 SDPLIB 多块半定规划（正 PSD 块 + 负对角线性块）及原/对偶矩阵块还原（`extract_slack_blocks` / `extract_dual_blocks`）
  - Clarabel.rs JSON 双向兼容 I/O（`from_json_str` / `to_json_str`）
- **参数化高频批量求解器与结构化迭代遥测（`parametric.mbt`）**：
  - `ParametricSolver`：一次构建符号分解与 KKT 稀疏骨架，通过零重分配原位更新（`ParametricUpdate`）高频复算多组 `(P, q, A, b)`，面向 MPC 滚动时域控制与量化有效前沿扫描（`sweep_markowitz_frontier`）
  - `TelemetryCollector` / `solve_with_telemetry`：结构化采集每轮迭代的 $\mu, \sigma, \alpha$、残差、目标值与耗时，支持 CSV 导出与自定义早停谓词组合

---

## 安装与引入 (`mooncakes.io`)

要求 `moonc >= 1.0.0-rc1`，通过 [mooncakes.io](https://mooncakes.io/docs/zhangjie520/clarabel) 一行引入：

```bash
moon add zhangjie520/clarabel
```

在你的包配置文件 `moon.pkg` 中导入即可使用：

```moonbit
import {
  "zhangjie520/clarabel",
}
```

---

## 四大完整真实场景示例（`scenarios.mbt` + `cmd/main`）

运行 `moon run cmd/main` 可一键演示以下 4 个完整真实工程场景并输出独立 `[CERTIFIED]` 审计证书：

### 场景 1：量化金融 — Markowitz 均值-方差组合优化（`SOCP`）

```moonbit
// 5 资产多因子波动率约束组合优化（波动率上限 12%，单资产权重上限 45%）
let port = @clarabel.solve_markowitz_portfolio(
  [0.11, 0.13, 0.06, 0.035, 0.075][:],
  risk_factor[:],
  risk_aversion=0.25,
  max_volatility=Some(0.12),
  max_weight=0.45,
)
// 实测：11 步收敛，ret = 10.06%，vol = 12.00%，Sharpe = 0.838，[CERTIFIED]

// 基于 ParametricSolver 原位热更新一键扫描 8 档风险厌恶系数有效前沿
let frontier = @clarabel.sweep_markowitz_frontier(
  [0.11, 0.13, 0.06, 0.035, 0.075][:],
  risk_factor[:],
  [0.05, 0.15, 0.3, 0.5, 0.8, 1.2, 2.0, 4.0][:],
  max_weight=0.5,
  collect_telemetry=true,
)
```

### 场景 2：信息论与机器学习 — 最大熵分布 & $L_2$ 正则化逻辑回归（`ExponentialCone`）

```moonbit
// 2A. 均值约束 E[X] = 4.0 的 5 状态离散最大熵分布（精确恢复 Boltzmann 指数族）
let maxent = @clarabel.solve_max_entropy_distribution(
  5,
  [[1.0, 2.0, 3.0, 4.0, 5.0]][:],
  [4.0][:],
)
// 实测：10 步收敛，Shannon 熵 = 1.34402268，[CERTIFIED]

// 2B. L2 正则化二分类逻辑回归（精确软加号 ExponentialCone 建模）
let logreg = @clarabel.solve_logistic_regression(
  features[:],
  labels[:],
  l2_reg=0.05,
)
// 实测：11 步收敛，train_accuracy = 1.0，一阶梯度残差 < 1e-5，[CERTIFIED]
```

### 场景 3：图论组合优化 — Goemans-Williamson Max-Cut 半定松弛与舍入（`PSDTriangleCone`）

```moonbit
// 5 阶奇环 C5 的 Max-Cut 半定规划松弛 + 确定性超平面舍入
let c5_edges = [(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (3, 4, 1.0), (4, 0, 1.0)]
let maxcut = @clarabel.solve_max_cut_sdp(5, c5_edges[:])
// 实测：5 步收敛，SDP 上界 = 4.52254247（理论精确值 5*(5+sqrt(5))/8），舍入整数割 = 4.0，[CERTIFIED]
```

### 场景 4：微观经济与资源分配 — Cobb-Douglas 生产函数最大化（`GenPowerCone`）

```moonbit
// 预算 10.0、价格 [2.0, 1.5, 1.0]、弹性 [0.4, 0.35, 0.25] 的多要素 Cobb-Douglas 广义幂锥优化
let alloc = @clarabel.solve_cobb_douglas_allocation(
  [0.4, 0.35, 0.25][:],
  [2.0, 1.5, 1.0][:],
  10.0,
)
// 精确恢复解析最优配置 x* = [2.0, 2.3333, 2.5]，[CERTIFIED]
```

### 易用建模与独立审计示例（`ProblemBuilder` + `verify_solution`）

```moonbit
let pb = @clarabel.ProblemBuilder::new(2)
pb.add_quad_term(0, 0, 4.0)
pb.add_quad_term(1, 0, 1.0) // 下三角自动折叠至上三角
pb.add_quad_term(1, 1, 2.0)
pb.set_q([1.0, 1.0][:])
pb.add_eq_constraint([(0, 1.0), (1, 1.0)][:], 1.0)
pb.add_box_bounds(0, Some(0.0), Some(0.7))
pb.add_box_bounds(1, Some(0.0), Some(0.7))

let (p, q, a, b, cones) = pb.build()
let solver = @clarabel.DefaultSolver::new(
  p, q[:], a, b[:], cones[:], @clarabel.DefaultSettings::default(),
)
solver.solve()
let cert = @clarabel.verify_solution(p, q[:], a, b[:], cones[:], solver.solution)
// cert.is_certified == true, x ~= [0.3, 0.7], obj_val ~= 1.88
```

---

## 快速体验命令

```bash
# 全量四后端零警告检查 + 125 组测试（--release）+ 真实场景 CLI + JS/ESM 示例 + 64 题工业稀疏基准套件
moon check --deny-warn --target all
moon test --target all --release
moon run cmd/main
node examples/js-esm/solve_qp_and_sdp.mjs
moon run --target native --release cmd/industrial_bench
moon bench --target native --release
```

---

## 多后端验证与实测基准

在 Linux / macOS / Windows 三大操作系统 × `wasm` / `wasm-gc` / `js` / `native` 四大后端（**12 / 12 全绿**）验证：
- [**64 题工业级稀疏大题对拍报告 (`INDUSTRIAL_BENCHMARKS.md`)**](./INDUSTRIAL_BENCHMARKS.md)：覆盖 Netlib 风格稀疏 LP（最高 `n=2,000, m=6,048`）、Maros-Mészáros 风格 QP（最高 `40×40` 2D PDE 拉普拉斯障碍 `n=1,600`）、大规模 SOCP / LQR-MPC、高维 `GenPowerCone (dim2=1..3)`、SDPLIB 风格 SDP（最高 `20×20` PSD）以及 $\kappa=10^{10}$ 病态 / 秩亏全 7 锥 / Farkas 压力题，与上游 Rust `Clarabel.rs v0.11.1` 达成 **64 / 64 状态 100% 一致**、**64 / 64 独立 KKT/Farkas 严格认证 (`tol=1e-6`)**、**`61 / 64`（95.3%）迭代步数精确一致**、**`max |Δobj| = 2.99e-09`**，**全套 64 题几何平均仅 `1.37×` 于 Rust**！
- [**稀疏 SDP 弦图分解实测突破 (`BENCHMARKS.md`)**](./BENCHMARKS.md)：`30×30` 稀疏链状 SDP 耗时由稠密 `211.99 ms` 骤降至 **`1.20 ms`（实测提速 `176.7×`，`1.02×` 于 Rust！）**，`60×60` 电网阶梯 SDP **`1.98 ms` Native / `4.21 ms` Wasm**，**`100×100` SDP（5,050 svec 维）仅 `4.14 ms` Native（`1.005×` 持平 Rust！）/ `8.67 ms` 纯 Wasm**！
- [**已知数值边界与工程局限 (`LIMITATIONS.md`)**](./LIMITATIONS.md)：坦诚量化汇报稀疏弦图分解 vs 不可分解稠密 SDP $O(n^4)$ 墙、单线程纯 MoonBit QDLDL 适用边界、IEEE-754 $\kappa > 10^{12}$ 精度极限与跨平台超越函数 1-ULP 漂移。

1. **全后端通过率与覆盖率**：四大后端下 **`125 / 125` 测试全绿**（0 警告 0 错误），整体行覆盖率达 **`92.0%`**（核心求解库 **`93.7%`**，`chordal.mbt` 达 `91.8%`），涵盖上游 `Clarabel.rs` 官方全量套件、稀疏 SDP 弦图分解全策略对拍（最高 `100×100` PSD）、`GenPowerCone (dim2=1..4)` 专项对拍、64 题工业稀疏回归套件、参数化流式热更新与高强度数值压力测试。
2. **旗舰 60fps 零依赖纯 Wasm 浏览器交互展台 v3（[`docs/demo/`](./docs/demo/) · [在线体验](https://zhangjie520.github.io/clarabel/demo/)）**：`466.3 KB` 零外部依赖纯 MoonBit WebAssembly 产物（附完整 TypeScript 声明 [`docs/demo/clarabel.d.ts`](./docs/demo/clarabel.d.ts) 与 Node.js ESM 示例 [`examples/js-esm/`](./examples/js-esm/)），首屏提供 **鼠标实时拖拽目标点与禁飞障碍物的 60fps 2D 无人机 MPC 轨迹规划（89 变量 / 243 约束，纯 Wasm 实测 `0.83 ms/帧 > 1,200 Hz`！）**、**在线稀疏 SDP 弦图分解实验室（最高 `100×100` PSD 约 `12 ms`、30×30 实时对比稠密加速 `56×`）**、实时滑块 Markowitz 有效前沿 SOCP、Max-Cut SDP、Max-Entropy、JSON/MPS/SDPA 自定义工作室及一键浏览器 12 题实时 Wasm 基准面板。
3. **四轮热点优化 + 弦图分解后 Release 性能对比（`clarabel.mbt v0.5.0` vs 上游 Rust `Clarabel.rs v0.11.1`）**：

| 基准问题 | 上游 Rust (`Clarabel.rs v0.11.1`) | `clarabel.mbt v0.5.0` Native | Native / Rust | `clarabel.mbt v0.5.0` Wasm |
| :--- | ---: | ---: | :---: | ---: |
| `bench_qp_3x3_full_solve`（建图+求解） | `25.68 µs` | **`24.09 µs`** | **0.94×** *(超越 Rust!)* | `71.05 µs` |
| `bench_sdp_maxcut_4x4`（SDP 4×4） | `74.25 µs` | **`66.78 µs`** | **0.90×** *(超越 Rust!)* | `142.18 µs` |
| **`bench_sdp_chordal_chain_n30`**（30×30 弦分解 **176.7× 提速!**） | `1.17 ms` | **`1.20 ms`** | **1.02×** | **`2.50 ms`** |
| **`bench_sdp_chordal_ladder_n60`**（60×60 电网 SDP） | `1.87 ms` | **`1.98 ms`** | **1.06×** | **`4.21 ms`** |
| **`bench_sdp_chordal_chain_n100`**（100×100 SDP, 5,050 维） | `4.12 ms` | **`4.14 ms`** | **1.005×** *(持平 Rust!)* | **`8.67 ms`** |
| `bench_sparse_lp_n200`（LP, 603 约束） | `1.05 ms` | **`1.08 ms`** | **1.03×** | `2.58 ms` |
| `lp_chain_n2000`（2,000 变量 / 6,048 约束 LP） | `11.62 ms` | **`13.02 ms`** | **1.12×** | — |
| `bench_tridiag_qp_n300`（QP, 605 约束） | `927.73 µs` | **`1.05 ms`** | **1.13×** | `2.51 ms` |
| `qp_tridiag_n1500`（1,500 变量 / 3,015 约束 QP） | `4.67 ms` | **`5.45 ms`** | **1.17×** | — |
| `qp_laplacian2d_40x40`（2D PDE, 1,600 变量） | `7.08 ms` | **`9.25 ms`** | **1.31×** | — |
| `bench_mpc_parametric_12step`（10 步 LQR-MPC） | `837.77 µs` | **`1.08 ms`** | **1.29×** | **`2.46 ms`** *(>4,060 Hz)* |
| `bench_parametric_frontier_10pt`（10 点 SOCP） | `354.32 µs` | **`470.92 µs`** | **1.33×** | `1.43 ms` |
| `bench_genpowercone_pnorm_8`（8×4D GenPow） | `138.61 µs` | **`266.92 µs`** | **1.93×** | `681.77 µs` |

> 完整 64 题工业稀疏大题对拍详见 [`INDUSTRIAL_BENCHMARKS.md`](./INDUSTRIAL_BENCHMARKS.md)，22 题多后端微基准与四轮优化对比详见 [`BENCHMARKS.md`](./BENCHMARKS.md)。

---

## 上游致谢与开源许可

- **开源协议**：[`Apache-2.0`](./LICENSE)
- **上游来源**：本项目为牛津大学 Oxford Control Group [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs)（`v0.11.1`）的纯 MoonBit 移植实现，详见 [`NOTICE`](./NOTICE)。
