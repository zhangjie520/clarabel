# clarabel.mbt — 纯 MoonBit 高性能多锥凸优化内点法求解器

[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](./LICENSE)
[![Targets: wasm | wasm-gc | js | native](https://img.shields.io/badge/Targets-wasm%20%7C%20wasm--gc%20%7C%20js%20%7C%20native-success.svg)](#多后端与实测结果)

[English README](./README.mbt.md)

**`clarabel.mbt`** 是牛津大学 Oxford Control Group 知名凸优化求解器 [**Clarabel.rs**](https://github.com/oxfordcontrol/Clarabel.rs)（`v0.11.1`，`Apache-2.0`）的 **100% 纯 MoonBit 零 FFI 原生移植版**，求解标准形式凸锥规划问题：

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

## 核心技术模块架构

- **纯 MoonBit 稀疏求解器底座**：
  - `csc.mbt`：CSC 稀疏矩阵运算、`to_triu` 上三角提取、`dropzeros`、原位行列缩放与向量乘积
  - `amd.mbt`：Approximate Minimum Degree（近似最小度）消元重排算法
  - `qdldl.mbt`：QDLDL 消元树构建、$LDL^T$ 稀疏数值分解、动态正则化 (`dsigns`) 与迭代精化 (Iterative Refinement)
  - `kkt.mbt`：准定矩阵 KKT 装配、`SOC` / `GenPow` 稀疏扩展映射、静态正则化与重构更新
- **全自研稠密对称代数与 Nesterov-Todd / 非对称锥内核**：
  - `dense.mbt`：纯 MoonBit $n\times n$ **Cholesky 分解**、**Cyclic Jacobi 对称特征值求解器**、**One-Sided Jacobi SVD** 与对称 Kronecker 积 `skron_triu`
  - `cones.mbt`：支持全 7 类锥、Wright-$\omega$ 求解、牛顿重心搜索与三阶 Mehrotra 预测-校正高阶项
- **工业级求解流程与生态接口**：
  - `equilibration.mbt` + `presolver.mbt`：Ruíz $L_\infty$ 锥保持均衡化预处理、无界冗余约束消除与原对偶解还原
  - `solver.mbt`：齐次自对偶嵌入 (HSDE) 主循环、双策略回退检查点、热更新 (`update_P/A/q/b/data`) 与用户终止回调
  - `json_io.mbt`：与 Clarabel.rs `hs35.json` 格式双向兼容的问题序列化与反序列化

---

## 快速体验

```bash
# 全量四后端类型检查 + 测试 + 基准 + 示例运行
moon check --deny-warn --target all
moon test --target all --release
moon run cmd/main
moon bench --target native --release
```

### 代码示例

```moonbit
let p = @clarabel.CscMatrix::from_dense([[4.0, 1.0], [1.0, 2.0]])
let q = [1.0, 1.0]
let a = @clarabel.CscMatrix::from_dense([
  [-1.0, -1.0], [-1.0, 0.0], [0.0, -1.0],
  [ 1.0,  1.0], [ 1.0, 0.0], [0.0,  1.0],
])
let b = [-1.0, 0.0, 0.0, 1.0, 0.7, 0.7]
let cones = [@clarabel.NonnegativeConeT(6)]

let solver = @clarabel.DefaultSolver::new(
  p, q[:], a, b[:], cones[:], @clarabel.DefaultSettings::default(),
)
solver.solve()
// solver.solution.status == Solved
// solver.solution.x ~= [0.3, 0.7], obj_val ~= 1.88
```

---

## 多后端与实测结果

在 Apple Silicon macOS（`moon 0.1.20261207`）实测：

1. **全后端通过率**：`wasm` / `wasm-gc` / `js` / `native` 四大后端下 **`72 / 72` 全部测试通过**（包含上游 `Clarabel.rs` 全部 16 类基础测试套件 + 本地 `clarabel==0.11.1` 真二进制 Oracle 交叉验证的 25 组多锥/SDP/SOCP/指数锥/幂锥难题）。
2. **Release 性能对比（`moon bench --release` vs 上游 Rust 编译包 `clarabel==0.11.1`）**：

| 基准问题 | 上游 Rust (`clarabel==0.11.1`) | `clarabel.mbt` Native (`--release`) | `clarabel.mbt` Wasm (`--release`) |
| :--- | ---: | ---: | ---: |
| `qp_3x3` | 14.45 us（热重求解） | **30.12 us**（完整建图+求解） | 96.78 us |
| `socp_portfolio_10d` | 35.81 us | **58.53 us** | 176.15 us |
| `expcone_max_entropy_5` | 41.10 us | **85.45 us** | 243.14 us |
| `sdp_maxcut_4x4` | 70.68 us | **84.69 us**（接近 Rust 原生 1.2x） | 217.77 us |
| `box_qp_n200`（200 维，400 约束） | 496.36 us | **949.00 us** | 3.13 ms |

---

## 上游致谢与开源许可

- **开源协议**：[`Apache-2.0`](./LICENSE)
- **上游来源**：本项目为牛津大学 Oxford Control Group [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs)（`v0.11.1`）的纯 MoonBit 移植实现，详见 [`NOTICE`](./NOTICE)。
