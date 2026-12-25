# clarabel.mbt

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel-38bdf8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)

**`clarabel.mbt`**（`v0.8.0`，Apache-2.0）是 **100% 纯 MoonBit 零 FFI** 多锥凸优化内点法求解器（`LP · QP · SOCP · Exp · Power · GenPower · 弦图分解 SDP`），单代码库原生编译至 `wasm`、`wasm-gc`、`js` 与 `native`，移植并进阶自 [**Clarabel.rs v0.11.1**](https://github.com/oxfordcontrol/Clarabel.rs)。

- **`GenPowerCone` 原创算法突破**：实现任意维广义幂锥的稀疏 Rank-(3,3) Dahl-Andersen 原对偶缩放、精确 $O(d)$ 三阶 Mehrotra 校正与尺度归一化障碍（上游 Rust `Clarabel.rs v0.11.1` 均未实现且存在 `ζ > 0` panic）—— 在 500 例高维病态基准中达成 **`491/500` (`98.2%`) 外置 `PASS`、`0` panic、迭代数 `-24.5%`**，显著超越 Rust 默认 `425/500`（`19` panic）与 **Rust Best-of-4 调参 `456/500`**（`5` panic），附 [6 个可独立复现反超 JSON 算例](./examples/genpow_reversals/)（[`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md)）。
- **60 份未修改真实第三方标准题（原始残差 + Clarabel + 标准 DIMACS）**：**48 核心题 `42/48` `PASS`**（对齐 Rust Best-of-Config `44/48`，冷端到端 `1.31×` / 暖解 `1.28×`）+ **12 份高难大题 `9/12` `PASS`**（成功攻克 `pilot87`、`AUG2D` `n=20,200`、`maxG11` `800×800`，30 s 硬限时，`0` 崩溃；[`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md)）。
- **零 FFI 纯 Wasm 浏览器工作台（`503.4 KB` 原始 · `223.1 KB` gzip · `173.8 KB` Brotli）**：无需外部 C/Fortran BLAS 工具链，浏览器 100% 本地运行全 7 锥、弦图 SDP、120fps 无人机 MPC + Farkas 故障注入与 `.mps`/`.qps`/`.dat-s` 拖拽求解（[**立即体验在线工作台 →**](https://zhangjie520.github.io/clarabel/demo/)）。

[![clarabel.mbt 纯 Wasm 实时演示：120fps 无人机 MPC、PrimalInfeasible Farkas 熔断与浏览器求解 SDPLIB control1](./docs/demo/demo_preview.gif)](https://zhangjie520.github.io/clarabel/demo/)

### 3 行极速上手（`moonc >= 1.0.0-rc1`）

```bash
moon add zhangjie520/clarabel
```

```moonbit
let pb = @clarabel.ProblemBuilder::new(2)
pb.add_quad_term(0, 0, 4.0); pb.add_quad_term(1, 0, 1.0); pb.add_quad_term(1, 1, 2.0)
pb.set_q([1.0, 1.0][:]); pb.add_eq_constraint([(0, 1.0), (1, 1.0)][:], 1.0)
pb.add_box_bounds(0, Some(0.0), Some(0.7)); pb.add_box_bounds(1, Some(0.0), Some(0.7))
let (p, q, a, b, cones) = pb.build()
let solver = @clarabel.DefaultSolver::new(p, q[:], a, b[:], cones[:], @clarabel.DefaultSettings::default())
solver.solve() // x ≈ [0.3, 0.7], obj ≈ 1.88, verify_solution(...) == CERTIFIED
```

[English README](./README.mbt.md) · [**纯 Wasm 在线工作台**](https://zhangjie520.github.io/clarabel/demo/) · [**GenPow 500 + 3k 差分 Fuzz**](./FUZZ_VERIFICATION.md) · [**60 题真实第三方基准**](./THIRD_PARTY_BENCHMARKS.md) · [**认证口径定义**](./CERT_DEFINITION.md) · [**66 题合成压力套件**](./INDUSTRIAL_BENCHMARKS.md) · [**多后端基准**](./BENCHMARKS.md) · [**已知边界与局限**](./LIMITATIONS.md) · [**发包清单**](./RELEASE_CHECKLIST.md)

---

## 核心验证总览（`v0.8.0`）

通过 **3 操作系统（Linux / macOS / Windows）× 4 后端（`wasm` / `wasm-gc` / `js` / `native`）= 12/12 CI 全绿**，**`132 / 132` 单元测试全过**，**行覆盖率 `91.6%`（核心库 `92.7%`）**：

| 验证套件 | 规模与校验方式 | `clarabel.mbt v0.8.0` | 上游 Rust `Clarabel.rs v0.11.1` | 详细报告 |
| :--- | :--- | :---: | :---: | :--- |
| **500 例高维难 `GenPowerCone`** | `d2 ∈ [8,16]`、`α_min ≤ 0.03`、外置 KKT+DIMACS | **`491/500` `PASS`（`0` panic，迭代 `-24.5%`）** | `425/500` 默认（`19` panic）· **`456/500`** Best-of-4（`5` panic） | [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) |
| **48 题核心真实标准库** | 16 Netlib + 16 MM QP + 16 SDPLIB（`n=5` 中位/p95） | **`42/48` `PASS`**（冷 `1.31×` / 暖 `1.28×`） | `40/48` 默认 · **`44/48`** Best-of-Cfg | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **12 题高难大文件压力** *(30 s 限时)* | `pilot87`、`AUG2D`（`n=20,200`）、`theta1`、`maxG11`（`800×800`）、`theta6`、`maxG51` | **`9/12` `PASS`** · `1` `TIMEOUT` · `2` `MEM_LIMIT`（`0` 崩溃） | `10/12` `PASS` · `2` `TIMEOUT`（`theta6`、`maxG51`） | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **3,000 例全 7 锥随机差分 Fuzz** | `seed=20261226`、64-bit 矩阵校验和一致 | **`2,996/3,000` (`99.87%`) 精确** · **`3,000/3,000` (`100%`) 等价** | `genpow_high_dim2` `350/350` `Solved` vs Rust `347/350` | [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) |
| **10,002 次畸形输入变异 Fuzz** | `.mps` / `.qps` / `.dat-s` / JSON 破坏变异 | **`0` panic · `0` 静默假 `Solved`** | 实抓修复 `json_io.mbt` CSC 越界与 `maxG51` 32 位溢出 | [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) |
| **66 题合成规模与病态套件** | 最高 `n=2,000, m=6,048`、$\kappa=10^{10}$、Farkas | **`66/66` `PASS`**（暖解 `1.34×`） | `66/66`（`1.00×`） | [`INDUSTRIAL_BENCHMARKS.md`](./INDUSTRIAL_BENCHMARKS.md) |

> **坦诚边界声明（[`LIMITATIONS.md`](./LIMITATIONS.md)）**：单线程纯 MoonBit 在大规模稠密/高树宽 SDP 上慢于链接原生 BLAS/LAPACK + 多线程 `faer` 的 Rust（`control2`/`qap5`/`mcp100`/`control3` 约 `2.27×–5.03×`、`arch0` 触发 30 s `TIMEOUT`、弦分解后块维 `dim > 256` 的 `theta6`/`maxG51` 由内存保护优雅返回 `MEM_LIMIT`）。500 例高维病态 `GenPowerCone` 中仍有 9 例极端未达 `PASS`（`3` `REDUCED`、`4` `InsufficientProgress`、`2` `NumericalError`）。

---

## 支持全部 7 类核心凸锥与一键复现命令

- **全部 7 类锥**：`ZeroConeT`、`NonnegativeConeT`、`SecondOrderConeT`、`ExponentialConeT`、`PowerConeT`、`GenPowerConeT`、`PSDTriangleConeT`（含稀疏 SDP 弦图分解与非膨胀门控）。
- **完整工具链**：`CscBuilder` / `ProblemBuilder` / `validate_problem`、`verify_solution` 独立 KKT/Farkas 校验器、`ParametricSolver` 热更新与 `TelemetryCollector`、`parse_mps` / `parse_sdpa` / Clarabel JSON 双向 I/O、TypeScript 声明（`docs/demo/clarabel.d.ts`）、Node.js ESM 示例（`examples/js-esm/`）及独立 `mooncakes.io` 下游模板（`examples/mooncakes-consumer/`）。

```bash
moon check --deny-warn --target all && moon test --target all --release
moon run cmd/main && node examples/js-esm/solve_qp_and_sdp.mjs
python3 scripts/run_genpow_500_benchmark.py --export-showcase
python3 scripts/run_hard_suite_12.py && python3 scripts/run_third_party_suite.py
python3 scripts/run_differential_fuzz.py && python3 scripts/check_docs_consistency.py
```

---

## 开源协议与致谢

- **License**: [Apache-2.0](./LICENSE)
- **上游归属**：纯 MoonBit 移植自牛津大学 [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs)（`v0.11.1`，Apache-2.0），详见 [`NOTICE`](./NOTICE)。
