# clarabel.mbt — 纯 MoonBit 高性能多锥凸优化内点法求解器

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](./LICENSE)
[![Targets: wasm | wasm-gc | js | native](https://img.shields.io/badge/Targets-wasm%20%7C%20wasm--gc%20%7C%20js%20%7C%20native-success.svg)](#多后端验证与实测基准)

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
# 全量四后端零警告检查 + 95 组测试（--release）+ 真实场景 CLI + 基准测试
moon check --deny-warn --target all
moon test --target all --release
moon run cmd/main
moon bench --target native --release
```

---

## 多后端验证与实测基准

在 Apple Silicon macOS（`moon 0.1.20261207`）实测，详见完整报告 [**`BENCHMARKS.md`**](./BENCHMARKS.md)：

1. **全后端通过率**：`wasm` / `wasm-gc` / `js` / `native` 四大后端下 **`97 / 97` 全部测试通过**（0 警告 0 错误），涵盖上游 `Clarabel.rs` 官方全量套件、26 组 Rust 真二进制 Oracle 黄金测试（含 **10 / 10 工业基准与 `Clarabel.rs v0.11.1` 迭代步数完全一致、目标值误差 `≤ 1e-7`**）、构造器/诊断审计/三大真实场景/参数扫描与 8 组数值压力回归测试。
2. **零依赖纯 Wasm 交互式演示页（[`docs/demo/`](./docs/demo/)）**：基于本项目 `--target wasm --release` 编译的 `306.5 KB` 零依赖 WebAssembly 产物，可在浏览器实时求解 Portfolio SOCP（含 12 点有效前沿）、Max-Cut SDP、Max-Entropy 指数锥及自定义 Clarabel JSON，并动态渲染 $\log_{10}$ 收敛曲线与 KKT 证书审计（构建脚本：`bash scripts/build_wasm_demo.sh`）。
3. **热点优化后 Release 性能对比（`moon bench --release` vs 上游 Rust `Clarabel.rs v0.11.1`）**：

| 基准问题 | 上游 Rust (`Clarabel.rs v0.11.1`) | `clarabel.mbt` Native (`--release`) | Native / Rust | `clarabel.mbt` Wasm (`--release`) |
| :--- | ---: | ---: | :---: | ---: |
| `bench_sparse_lp_n200`（LP, n=200） | `1.01 ms` | **`1.34 ms`** | **1.33×** | `3.21 ms` |
| `bench_qp_3x3_full_solve`（建图+求解） | `25.21 µs` | **`26.92 µs`** | **1.07×** | `93.08 µs` |
| `bench_box_qp_n200`（QP, n=200, m=400） | `513.41 µs` | **`904.58 µs`** | **1.76×** | `2.39 ms` |
| `bench_sparse_socp_portfolio_10d`（SOCP） | `37.84 µs` | **`52.74 µs`** | **1.39×** | `157.26 µs` |
| `bench_sparse_multi_socp_n65`（5×13D SOCP） | `393.80 µs` | **`599.47 µs`** | **1.52×** | `1.61 ms` |
| `bench_expcone_max_entropy_5`（ExpCone） | `43.44 µs` | **`84.43 µs`** | **1.94×** | `241.54 µs` |
| `bench_powercone_pnorm_10`（PowerCone） | `133.49 µs` | **`323.97 µs`** | **2.43×** | `856.12 µs` |
| `bench_sdp_maxcut_4x4`（SDP 4×4） | `76.30 µs` | **`79.16 µs`** | **1.04×** | `201.72 µs` |
| `bench_sdp_maxcut_6x6`（SDP 6×6） | `144.22 µs` | **`166.09 µs`** | **1.15×** | `466.43 µs` |
| `bench_parametric_frontier_10pt`（10 点热更新） | `381.88 µs` | **`564.89 µs`** | **1.48×** | `1.82 ms` |

> 完整 JS 后端实测、10 题精度对齐表与热点优化前后对比（Wasm 最高提速 **1.30×**、Native 最高提速 **1.13×**）见 [`BENCHMARKS.md`](./BENCHMARKS.md)。

---

## 上游致谢与开源许可

- **开源协议**：[`Apache-2.0`](./LICENSE)
- **上游来源**：本项目为牛津大学 Oxford Control Group [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs)（`v0.11.1`）的纯 MoonBit 移植实现，详见 [`NOTICE`](./NOTICE)。
