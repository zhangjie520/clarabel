# clarabel.mbt — 纯 MoonBit 高性能多锥凸优化内点法求解器

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel-38bdf8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](./LICENSE)
[![CI Matrix: 3 OS x 4 Targets](https://img.shields.io/badge/Matrix-Linux%20%7C%20macOS%20%7C%20Windows%20%C3%97%204%20Targets-success.svg)](#多后端验证与实测基准)
[![Coverage: 92.2% (Core 93.5%)](https://img.shields.io/badge/Coverage-92.2%25%20(Core%2093.5%25)-brightgreen.svg)](#多后端验证与实测基准)

[English README](./README.mbt.md) · [**纯 Wasm 浏览器在线工作台**](https://zhangjie520.github.io/clarabel/demo/) · [**48 题真实第三方标准题库（独立外置校验）**](./THIRD_PARTY_BENCHMARKS.md) · [**3,000 例差分 + 10k 畸形 Fuzz**](./FUZZ_VERIFICATION.md) · [**认证口径定义**](./CERT_DEFINITION.md) · [**66 题合成压力与规模套件**](./INDUSTRIAL_BENCHMARKS.md) · [**多后端基准报告**](./BENCHMARKS.md) · [**已知数值边界与工程局限**](./LIMITATIONS.md) · [**发包清单**](./RELEASE_CHECKLIST.md)

**`clarabel.mbt`**（`zhangjie520/clarabel` **`v0.7.0`**）是牛津大学 Oxford Control Group 凸优化求解器 [**Clarabel.rs**](https://github.com/oxfordcontrol/Clarabel.rs)（`v0.11.1`，`Apache-2.0`）的 **100% 纯 MoonBit 零 FFI 原生实现**，求解标准形式凸锥规划问题：

$$
\begin{aligned}
\min_{x,\, s} \quad & \frac{1}{2} x^T P x + q^T x \\
\text{s.t.} \quad & A x + s = b, \quad s \in \mathcal{K}
\end{aligned}
$$

### 三项可验证的核心差异化价值

1. **零 FFI 纯 Wasm 全 7 锥 + 弦图分解 SDP（`484.6 KB` 原始 · `215.4 KB` gzip · `167.9 KB` Brotli）**：上游 `oxfordcontrol/Clarabel.rs/Cargo.toml` 定义 `sdp = ["blas", "lapack", "indexmap"]`，将 Rust 半定规划编译至 WebAssembly 需要跨编译外部 C/Fortran BLAS/LAPACK 工具链（如 Emscripten/OpenBLAS），无法零 FFI 直接构建 `wasm32-unknown-unknown`；`clarabel.mbt` 将全部 7 类锥、Jacobi 特征值/SVD、稀疏 SDP 弦图分解与 `.mps`/`.qps`/`.dat-s` 解析器编译为单个 `484.6 KB`（Brotli 传输 `167.9 KB`）纯 WebAssembly 文件，且支持 `wasm` / `wasm-gc` / `js` / `native` 零警告全后端构建。
2. **48 题真实第三方独立外置校验 + 3,000 例随机差分与 10,002 次畸形输入 Fuzz**：
   - **48 份未修改真实工业标准题**（16 Netlib LP + 16 Maros-Mészáros QP + 16 SDPLIB 1.2）经 100% 独立 Python/NumPy/SciPy 外置校验器核验（[`scripts/external_kkt_verifier.py`](./scripts/external_kkt_verifier.py)、[`CERT_DEFINITION.md`](./CERT_DEFINITION.md)，不引用任何 MoonBit/`clarabel` 代码）：**`42/48` 外置 `PASS`** vs 上游 Rust 默认 **`40/48` `PASS`**、**`0` `FAIL`**、**冷端到端几何平均 `1.32×` / 暖解 `1.30×`**（`n=5` 中位数与 p95）；所有非 `PASS` 样本按单调公式透明标注（含 `hinf12` 在双方均标为 `UNATT_INF`）。在 `control1` 上，非膨胀弦图门控避免枢纽星型图过度膨胀，恢复认证解 `17.7846270`（与上游 Rust 关闭弦分解 `chordal_decomposition_enable=false` 一致，而 Rust 默认配置 `chordal=true` 停在 `18.0658882` / `FAIL`）。
   - **3,000 例全 7 锥随机差分 Fuzz**（`seed = 20261226`，逐题 64-bit 矩阵校验和一致，[`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md)）：vs Rust `Clarabel.rs v0.11.1` 达成 **`2,991/3,000` (`99.70%`) 精确状态一致**、**`2,996/3,000` (`99.87%`) 等价一致**、`|Δobj|` **p50 = `1.69e-15` / p99 = `5.89e-09`**，全部 9 例差异 100% 归因；另完成 **10,002 次 `.mps`/`.qps`/`.dat-s`/JSON 畸形变异测试**，达成 **`0` panic / `0` 静默假 `Solved`**（并实抓修复了 `json_io.mbt` 的 CSC 越界 abort 缺陷）。
3. **浏览器零后端拖拽求解真实 `.mps`/`.qps`/`.dat-s` 文件 + 故障注入 MPC**：[在线工作台](https://zhangjie520.github.io/clarabel/demo/) 支持直接拖入本地标准文件离线纯 Wasm 求解并核对原始残差与发表参考值，MPC 演示独立实测 Wasm `solve_ms` 与浏览器 `frame_ms` (p50/p95)，并提供真实 `PrimalInfeasible` Farkas 故障注入停机演练。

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
  - 自研 AMD 近似最小度重排 + **零遍历 CSR 预计算 QDLDL** 稀疏 $LDL^T$ 分解 + **`v0.7.0` 连续超节点尾部 SAXPY（`l_tail_start`，使稠密 SDP 提速 21%–29%）** + 参数化单位缩放因子缓存 + 静态/动态正则化 + 融合迭代精化
  - 自研 **稀疏 SDP 弦图分解（`chordal.mbt`）**：聚合稀疏掩码检测 + AMD/QDLDL 弦图补全 + Pothen-Sun 超节点团树 + 全 3 种团合并策略（`clique_graph` / `parent_child` / `none`）+ Compact/Standard 重写 + Vandenberghe-Andersen 对偶 PSD 矩阵补全 + **非膨胀弦图门控**（`30×30` 稀疏链 SDP 由自身稠密路径 `211.99 ms` 降至 `1.20 ms`，对齐 Rust `1.17 ms`；`100×100` 稀疏链 SDP 仅 **`4.14 ms` Native = `1.005×` 于 Rust**、`8.67 ms` 纯 Wasm）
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
# 全量四后端零警告检查 + 130 组测试（--release）+ 真实场景 CLI + JS/ESM 示例 + 48 真实题 + 3k/10k Fuzz + 66 合成题
moon check --deny-warn --target all
moon test --target all --release
moon run cmd/main
node examples/js-esm/solve_qp_and_sdp.mjs
python3 scripts/run_third_party_suite.py
python3 scripts/run_differential_fuzz.py
moon run --target native --release cmd/industrial_bench
moon bench --target native --release
python3 scripts/check_docs_consistency.py
```

脱离本机源码、仅通过 `mooncakes.io` 安装 `zhangjie520/clarabel` 的独立下游消费者示例见 [`examples/mooncakes-consumer/`](./examples/mooncakes-consumer/)。

---

## 多后端验证与实测基准

在 Linux / macOS / Windows 三大操作系统 × `wasm` / `wasm-gc` / `js` / `native` 四大后端（**12 / 12 全绿**）及自动化文档一致性与外置认证单调性校验（`scripts/check_docs_consistency.py`）验证：
- [**48 题真实第三方未修改标准题库报告 (`THIRD_PARTY_BENCHMARKS.md`)**](./THIRD_PARTY_BENCHMARKS.md)：16 Netlib LP + 16 Maros-Mészáros QP + 16 SDPLIB 1.2，附完整 SHA256、独立 Python/NumPy/SciPy 外置校验器（[`CERT_DEFINITION.md`](./CERT_DEFINITION.md)）与 SciPy HiGHS 1.13.1 核验，**`42/48` 外置 `PASS`** vs Rust 默认 `40/48`、`0` `FAIL`、**冷端到端几何平均 `1.32×` / 暖解 `1.30×`**（`n=5` 中位数与 p95），完整公开 `truss2/6/7` / `hinf1` / `hinf10` (`REDUCED`) 与 `hinf12` (`UNATT_INF`) 归因及 4 处真实缺陷修复记录。
- [**3,000 例随机差分 + 10,002 次畸形输入 Fuzz 报告 (`FUZZ_VERIFICATION.md`)**](./FUZZ_VERIFICATION.md)：固定种子 `20261226` 逐题 64-bit 校验和比对，vs Rust `Clarabel.rs v0.11.1` 达成 **`2,991/3,000 (99.70%)` 精确状态一致**、`|Δobj|` p50 = `1.69e-15` / p99 = `5.89e-09`，9 例差异 100% 归因；10,002 次畸形文件变异 **`0` panic / `0` 静默假 `Solved`**。
- [**66 题合成压力与规模对拍报告 (`INDUSTRIAL_BENCHMARKS.md`)**](./INDUSTRIAL_BENCHMARKS.md)：最高 `n=2,000, m=6,048`，覆盖全部 7 类锥、`PrimalInfeasible` 与 `DualInfeasible`，**66 / 66 状态一致且严格认证**、**63 / 66 迭代精确一致**、暖解几何平均 **`1.31×`** 于 Rust（`sdp_maxcut_ring20` 较 `v0.6.0` 提速 **23.0%**）。
- [**多后端微基准与弦图分解报告 (`BENCHMARKS.md`)**](./BENCHMARKS.md)：严格区分冷建图+求解、暖重解与参数化热更新三类口径；`30×30` 稀疏链 SDP 由自身稠密路径 `211.99 ms` 降至 `1.20 ms`（对齐 Rust `1.17 ms`），`100×100` 稀疏链 SDP **`4.14 ms` Native（`1.005×` 于 Rust）/ `8.67 ms` 纯 Wasm**。
- [**已知数值边界与工程局限 (`LIMITATIONS.md`)**](./LIMITATIONS.md)：坦诚汇报真实大团/稠密 SDP（经 `v0.7.0` 超节点 SAXPY 优化后仍为 `2.27×–5.03×` vs Rust BLAS/LAPACK）、单线程纯 MoonBit QDLDL 适用边界、`GenPowerCone` 4/350 步长停滞及跨平台 1-ULP 漂移。

1. **全后端通过率与覆盖率**：四大后端下 **`130 / 130` 测试全绿**（0 警告 0 错误），整体行覆盖率 **`92.2%` (`7566/8207`)**（核心求解库 **`93.5%` (`5591/5979`)**），包含未修改 Netlib `afiro` / Maros-Mészáros `HS35` / SDPLIB `truss1` 回归测试、IBM 固定列嵌空格（`forplan` 模式）、畸形 JSON CSC 防崩溃回归、非膨胀弦图门控与 `DualInfeasible` Farkas 认证。
2. **纯 Wasm 浏览器交互工作台 v4（[`docs/demo/`](./docs/demo/) · [在线体验](https://zhangjie520.github.io/clarabel/demo/)）**：`484.6 KB` 原始（`215.4 KB` gzip / `167.9 KB` Brotli）零外部依赖纯 MoonBit WebAssembly 产物（附 TypeScript 声明 [`docs/demo/clarabel.d.ts`](./docs/demo/clarabel.d.ts) 与 Node.js ESM 示例 [`examples/js-esm/`](./examples/js-esm/)），提供 **2D 无人机 MPC 交互竞技场（分离展示 Wasm `solve_ms` 与真实浏览器 `frame_ms` p50/p95，内置 `Inject Infeasible Corridor` 故障注入停机与 `Trap Target in No-Fly` 测试）**、**本地 `.mps`/`.qps`/`.dat-s`/`.json` 文件拖拽离线求解 + 5 份未修改真实标准题一键跑分验真**、在线稀疏 SDP 弦图分解实验室（最高 `100×100` 稀疏链）及 12 题实时浏览器 Wasm 基准面板。
3. **核心实测对比（`clarabel.mbt v0.7.0` vs 上游 Rust `Clarabel.rs v0.11.1`，明确区分冷/暖/参数口径）**：

| 基准问题 | 测量口径 | 上游 Rust (`Clarabel.rs v0.11.1`) | `clarabel.mbt v0.7.0` Native | Native / Rust | `clarabel.mbt v0.7.0` Wasm |
| :--- | :---: | ---: | ---: | :---: | ---: |
| **48 题真实第三方标准库汇总**（16 Netlib · 16 MM · 16 SDPLIB） | **冷 E2E / 暖解几何平均** | `1.00×`（40/48 外置 PASS） | **`1.32×` / `1.30×`**（**42/48** PASS） | **`1.32×` / `1.30×`** | — |
| `SDPLIB control1`（真实 `.dat-s`，`17.7846` PASS；Rust `chordal=false` 亦一致） | 冷 / 暖解 | `6.05 ms` / `6.37 ms` | **`4.68 ms` / `4.25 ms`** | `0.77×` / `0.67×` | — |
| `Netlib bandm`（真实 `.mps`，472 变量，外置 PASS） | 冷 / 暖解 | `4.99 ms` / `4.23 ms` | **`7.11 ms` / `6.43 ms`** | `1.42×` / `1.52×` | — |
| `MM QAFIRO`（真实 `.qps`，32 变量，外置 PASS） | 冷 / 暖解 | `0.23 ms` / `0.16 ms` | **`0.23 ms` / `0.18 ms`** | `0.96×` / `1.12×` | — |
| `SDPLIB qap5`（真实 `.dat-s`，高树宽 SDP，外置 PASS） | 冷 / 暖解 | `24.88 ms` / `21.95 ms` | `77.86 ms` / `64.12 ms` | `3.13×` / `2.92×` | — |
| `SDPLIB mcp100`（真实 `.dat-s`，100×100 随机图，外置 PASS） | 冷 / 暖解 | `207.75 ms` / `185.01 ms` | `1046.99 ms` / `793.04 ms` | `5.04×` / `4.29×` | — |
| `bench_qp_3x3_full_solve` | 冷建图+求解 | `25.68 µs` | **`24.09 µs`** | `0.94×` | `71.05 µs` |
| `bench_sdp_maxcut_4x4`（SDP 4×4） | 暖解 | `74.25 µs` | **`66.78 µs`** | `0.90×` | `142.18 µs` |
| `bench_sdp_chordal_chain_n30`（30×30 带状；关闭弦分解为 `211.99 ms`） | 暖解 | `1.17 ms` | **`1.20 ms`** | `1.02×` | **`2.50 ms`** |
| `bench_sdp_chordal_ladder_n60`（60×60 稀疏阶梯 SDP） | 暖解 | `1.87 ms` | **`1.98 ms`** | `1.06×` | **`4.21 ms`** |
| `bench_sdp_chordal_chain_n100`（100×100 稀疏链，5,050 维） | 暖解 | `4.12 ms` | **`4.14 ms`** | `1.005×` | **`8.67 ms`** |
| `bench_sparse_lp_n200`（LP, 603 约束） | 暖解 | `1.05 ms` | **`1.08 ms`** | `1.03×` | `2.58 ms` |
| `lp_chain_n2000`（合成 LP, 2,000 变量 / 6,048 约束） | 暖解 | `11.62 ms` | **`13.02 ms`** | `1.12×` | — |
| `bench_mpc_parametric_12step`（10 步 LQR-MPC） | 10× 参数热更新 | `837.77 µs` | **`1.08 ms`** | `1.29×` | **`2.46 ms`** |
| `bench_parametric_frontier_10pt`（10 点 SOCP） | 10× 参数热更新 | `354.32 µs` | **`470.92 µs`** | `1.33×` | `1.43 ms` |
| `bench_genpowercone_pnorm_8`（8×4D GenPow） | 暖解 | `138.61 µs` | **`266.92 µs`** | `1.93×` | `681.77 µs` |

> 完整 48 题真实第三方外置核验详见 [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md)，3,000 例差分 + 10,002 次畸形 Fuzz 详见 [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md)，66 题合成压力与规模对拍详见 [`INDUSTRIAL_BENCHMARKS.md`](./INDUSTRIAL_BENCHMARKS.md)，22 题多后端微基准详见 [`BENCHMARKS.md`](./BENCHMARKS.md)。

---

## 上游致谢与开源许可

- **开源协议**：[`Apache-2.0`](./LICENSE)
- **上游来源**：本项目为牛津大学 Oxford Control Group [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs)（`v0.11.1`）的纯 MoonBit 移植实现，详见 [`NOTICE`](./NOTICE)。
