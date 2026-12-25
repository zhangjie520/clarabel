# clarabel.mbt — 纯 MoonBit 高性能多锥凸优化内点法求解器

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](./LICENSE)
[![CI Matrix: 3 OS x 4 Targets](https://img.shields.io/badge/Matrix-Linux%20%7C%20macOS%20%7C%20Windows%20%C3%97%204%20Targets-success.svg)](#多后端验证与实测基准)
[![Coverage: 93.2%](https://img.shields.io/badge/Coverage-93.2%25-brightgreen.svg)](#多后端验证与实测基准)

[English README](./README.mbt.md) · [**纯 Wasm 浏览器在线交互演示**](https://zhangjie520.github.io/clarabel/demo/) · [**完整性能与精度对比报告**](./BENCHMARKS.md) · [**Mooncakes 发包清单**](./RELEASE_CHECKLIST.md)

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

- **纯 MoonBit 稀疏线性代数与内点法求解底座**（`csc.mbt`、`amd.mbt`、`qdldl.mbt`、`dense.mbt`、`cones.mbt`、`kkt.mbt`、`equilibration.mbt`、`presolver.mbt`、`solver.mbt`、`json_io.mbt`）：
  - 自研 AMD 近似最小度重排 + QDLDL 消元树与 $LDL^T$ 稀疏分解 + 静态/动态正则化 + 迭代精化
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

## 三大完整真实场景示例（`scenarios.mbt` + `cmd/main`）

运行 `moon run cmd/main` 可一键演示以下 3 个完整真实工程场景并输出独立 `[CERTIFIED]` 审计证书：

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
# 全量四后端零警告检查 + 113 组测试（--release）+ 真实场景 CLI + 18 组基准测试
moon check --deny-warn --target all
moon test --target all --release
moon run cmd/main
moon bench --target native --release
```

---

## 多后端验证与实测基准

在 Linux / macOS / Windows 三大操作系统 × `wasm` / `wasm-gc` / `js` / `native` 四大后端（**12 / 12 全绿**）验证，详见完整 20 题报告 [**`BENCHMARKS.md`**](./BENCHMARKS.md)：

1. **全后端通过率与覆盖率**：四大后端下 **`113 / 113` 测试全绿**（0 警告 0 错误），整体行覆盖率达 **`93.2%`**（核心求解库 **`94.3%`**），覆盖上游 `Clarabel.rs` 官方全量套件、**20 / 20 工业基准与 `Clarabel.rs v0.11.1` 精度对齐与 KKT 独立认证**（含全 7 类锥、n=600 稀疏 LP、LASSO、Huber、50 指数锥逻辑回归、8×8 SDP、12 步 LQR-MPC 与 QPS/SDPA 解析）、构造器/诊断审计/三大真实场景与高强度数值压力测试。
2. **零依赖纯 Wasm 浏览器交互工作台 v2（[`docs/demo/`](./docs/demo/)）**：`389.7 KB` 零外部依赖纯 MoonBit WebAssembly 产物，内置 Markowitz 组合优化（含 12 点有效前沿）、Max-Cut SDP 割图可视化、Max-Entropy 指数锥、**自定义工作台（Clarabel JSON · MPS/QPS · SDPA `.dat-s`）** 及 **一键浏览器实测 10 题多锥 Wasm 基准面板**，全程渲染 $\log_{10}$ 收敛曲线与独立 KKT 证书审计。
3. **两轮热点内核优化后 Release 性能对比（`clarabel.mbt v0.2.0` vs 上游 Rust `Clarabel.rs v0.11.1`）**：

| 基准问题 | 上游 Rust (`Clarabel.rs v0.11.1`) | `clarabel.mbt v0.2.0` Native | Native / Rust | `clarabel.mbt v0.2.0` Wasm |
| :--- | ---: | ---: | :---: | ---: |
| `bench_qp_3x3_full_solve`（建图+求解） | `25.68 µs` | **`24.09 µs`** | **0.94×** *(超越 Rust!)* | `71.05 µs` |
| `bench_sdp_maxcut_4x4`（SDP 4×4） | `74.25 µs` | **`66.78 µs`** | **0.90×** *(超越 Rust!)* | `142.18 µs` |
| `bench_sdp_maxcut_6x6`（SDP 6×6） | `142.00 µs` | **`150.00 µs`** | **1.06×** | `337.32 µs` |
| `bench_sparse_lp_n200`（LP, 603 约束） | `1.05 ms` | **`1.20 ms`** | **1.14×** | `2.69 ms` |
| `bench_sparse_socp_portfolio_10d`（SOCP） | `39.47 µs` | **`45.74 µs`** | **1.16×** | `129.65 µs` |
| `bench_sdp_mobius_8x8`（SDP 8×8） | `268.91 µs` | **`325.96 µs`** | **1.21×** | `799.88 µs` |
| `bench_sparse_lp_n600`（LP, 1,813 约束） | `3.11 ms` | **`3.78 ms`** | **1.22×** | `8.72 ms` |
| `bench_tridiag_qp_n300`（QP, 605 约束） | `927.73 µs` | **`1.14 ms`** | **1.23×** | `2.56 ms` |
| `bench_mpc_parametric_12step`（10 步 LQR-MPC） | `837.77 µs` | **`1.11 ms`** | **1.32×** | `2.78 ms` |
| `bench_expcone_max_entropy_5`（ExpCone） | `46.39 µs` | **`71.61 µs`** | **1.54×** | `160.53 µs` |
| `bench_powercone_pnorm_10`（10× PowerCone） | `144.00 µs` | **`248.15 µs`** | **1.72×** | `601.89 µs` |
| `bench_genpowercone_pnorm_8`（8×4D GenPow） | `138.61 µs` | **`311.06 µs`** | **2.24×** | `812.29 µs` |

> 完整 18 题实测（含 LASSO、Huber、50 指数锥逻辑回归、JS 后端实测）、20 题精度对齐表与两轮热点优化对比（相对初版 **Wasm 最高提速 1.63×、Native 最高提速 1.36×**）详见 [`BENCHMARKS.md`](./BENCHMARKS.md)。

---

## 上游致谢与开源许可

- **开源协议**：[`Apache-2.0`](./LICENSE)
- **上游来源**：本项目为牛津大学 Oxford Control Group [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs)（`v0.11.1`）的纯 MoonBit 移植实现，详见 [`NOTICE`](./NOTICE)。
