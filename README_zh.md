# clarabel.mbt

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel-38bdf8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)

[**English README**](./README.mbt.md) | **中文文档** · [**▶ 打开浏览器立即离线求解 →**](https://zhangjie520.github.io/clarabel/demo/)

**只需 `480.8 KB` 原始（`139.7 KB` Brotli）WebAssembly，就能在浏览器里离线运行一个完整的七锥凸优化求解器 — 100% 纯 MoonBit、零 FFI，一套源码编译至 `wasm`、`wasm-gc`、`js` 与 `native`。** 上游 Rust [`Clarabel.rs v0.11.1`](https://github.com/oxfordcontrol/Clarabel.rs) 的 `sdp` 特性因依赖 `lapack-sys` C/Fortran 工具链而无法直接编译至 `wasm32-unknown-unknown`；`clarabel.mbt`（`v0.12.0`，Apache-2.0）无需任何外部数值库即完整内置七类凸锥（`LP · QP · SOCP · Exp · Power · GenPower · SDP`）。

在移植 `Clarabel.rs` 基础上，本项目开发了**两套纯 MoonBit 数值引擎**（无矩阵 FKN Dual-Schur SDP 与任意维 `GenPowerCone` Rank-(3,3) 原对偶 + $O(d)$ 三阶校正）：
- 真实 SDPLIB `theta2`（`100×100`）单线程原生求解耗时从 Rust 的 **`14.81 s` 降至 `0.416 s`（快 `35.6×`）**，同时将 DIMACS 残差缩小 `198×`（`4.56e-10`）；`500×500` `mcp500-1` 以 `5.95 s` 达到 `CERT_1E8`（`2.94e-9`）。
- **78 份未改动真实第三方工业标准文件**：**`62 / 78` 通过 `STRICT_1E6`、`41 / 78` 通过最严 `CERT_1E8`**（Rust 默认 `55 / 37`，Rust 最优配置 `57 / 37`），其中预注册未见集 18 题（`f51554f`）达到 `10 / 18` `CERT_1E8`（Rust 最优 `7 / 18`）。
- 预注册广义幂锥盲测 90 道有界问题（`0b8d623`）：**`88 / 90`（`97.8%`）通过双重验证**，对比 Rust 最佳固定配置 **`59 / 90`（`65.6%`）**（$p = 2.98\times 10^{-8}$）。

> **`480.8 KB` 原始（`139.7 KB` Brotli）· `theta2` 快 `35.6×` · `GenPow` 盲测 `88 / 90` vs `59 / 90` · 78 题 `CERT_1E8` `41` vs `37`**

[**▶ 打开离线浏览器工作台**](https://zhangjie520.github.io/clarabel/demo/) · [**Dual-Schur SDP 白皮书**](./SCHUR_SDP_ALGORITHM.md) · [**GenPow 推导与 50 位审计**](./GENPOW_ALGORITHM.md) · [**78 题完整基准**](./THIRD_PARTY_BENCHMARKS.md)

[![clarabel.mbt 纯 Wasm GenPowerCone Reversal Lab、浏览器求解 SDPLIB control1 与无人机 MPC Farkas 熔断](./docs/demo/demo_preview.gif)](https://zhangjie520.github.io/clarabel/demo/)

---

### 核心突破一｜让过去装不下的大型 SDP 在纯 MoonBit 中可解（[`SCHUR_SDP_ALGORITHM.md`](./SCHUR_SDP_ALGORITHM.md)）

直接构造显式 $O(d^4)$ 对称 Kronecker 矩阵在 `300×300` `theta6` 上理论需要 **`15.19 GiB`**，在 `500×500` `mcp500-1` 上需要 **`116.88 GiB`**。我们的隐式 4 层 FKN Dual-Schur 引擎（`schur_kkt.mbt`）配合 Householder/Golub-Kahan 稠密核（`dense.mbt`）将存储压降至 $O(n^2 + d^2)$，并在高条件数区自动切换因子化同余 $R^{-T}(R^{-1} X R^{-T})R^{-1}$：

| 真实 SDPLIB 1.2 问题 | 过去瓶颈（`v0.11.1` / Rust） | **`clarabel.mbt v0.12.0`（单线程默认）** | 相对 Rust `Clarabel.rs v0.11.1` 对比 |
| :--- | :--- | :---: | :--- |
| **`theta2`**（`100×100`） | Rust `14.81 s`（`9.04e-8`） | **`0.416 s` · `CERT_1E8`（`4.56e-10`）** | **快 `35.6×`**，DIMACS 残差小 `198×` |
| **`arch0`**（`161×161`） | `v0.11.1` `>30 s` 超时；Rust `faer` `5.18 s` | **`3.53 s` · `CERT_1E8`（`2.5e-9`）** | **快 `1.47×`**，DIMACS 残差小 `40×` |
| **`mcp500-1`**（`500×500`） | `v0.11.1` 触发 `SIZE_GUARD`（`116.88 GiB` Kron.） | **`5.95 s` · `CERT_1E8`（`2.94e-9`）** | 比 Rust（`1.06 s`）慢 `5.6×`，精度高 `4×`，零 FFI |
| **`theta6`**（`300×300`）\* | `v0.11.1` `SIZE_GUARD`；Rust `>62 s` 超时 | **`43.0 s` · `CERT_1E8`（`2.92e-9`）** | 60 s 预算内攻克上游 Rust 超时大题 |

> \*在 Suite D 统一 30 s 限时下，双方在 `theta6` 与 `maxG51` 均触发 `TIMEOUT`；放宽至 60 s 后，`clarabel.mbt` 完成 `theta6`（建表 `28.7 ms`），而 Rust 超过 `62 s` 仍超时。在 48 题核心真实集上，单线程几何平均耗时为 Rust 的 **`1.16×` 冷 / `1.17×` 暖（`>1×` 表示更慢，即整体慢约 `16%`；其中 SDPLIB 为 `1.06×`，Maros-Mészáros QP 为 `1.00×` 持平）**。

---

### 核心突破二｜找到三阶校正真正生效的条件（[`GENPOW_ALGORITHM.md`](./GENPOW_ALGORITHM.md)）

在 500 道困难广义幂锥的同源码 5 路消融实验中（`FUZZ_VERIFICATION.md`），不配原对偶缩放单独加入三阶校正反而使通过数从 **`393` 跌至 `135`**；与 Rank-(3,3) 原对偶缩放配对后跃升至 **`491 / 500`**（`+318 / 500` 二阶交互效应，相对原版总耗时减少 `41.6%`）：

```text
500 道广义幂锥测试 · 同一求解器消融（BOTH_1E6）
  A  原始对偶缩放               ███████████████░░░░░  392 / 500 (78.4%)
  B  仅 Mz 尺度归一化           ███████████████░░░░░  393 / 500 (78.6%)
  C  归一化 + 原对偶缩放        █████████████████░░░  431 / 500 (86.2%)
  D  归一化 + 仅三阶校正        █████░░░░░░░░░░░░░░░  135 / 500 (27.0%)  <- 单加反退化
  E  完整：归一化+原对偶+三阶   ████████████████████  491 / 500 (98.2%)  <- +318 二阶交互
```

在**预注册盲测 100**（`seed = 20270601`，`d2 ∩ dev = ∅`，含 Linux CI 自动 Rust 对照产物，[`PREREGISTRATION_BLIND_100.md`](./PREREGISTRATION_BLIND_100.md)）上：**`88 / 90`（`97.8%`）** 通过 `BOTH_1E6`（`82 / 90` 通过 `CERT_1E8`），对比 Rust 默认 `52 / 90`（`57.8%`）、Rust 最佳固定配置 `59 / 90`（`65.6%`，$p = 2.98\times 10^{-8}$）及 Rust 四配置逐题择优 `67 / 90`（`74.4%`）。在 4 项真实数据应用中取得 **`4 / 4` `CERT_1E8`**（`<= 8.82e-9`，Rust 默认 `1 / 4` / BestFixed `2 / 4`），并通过 **100 点 50 位十进制独立稠密审计**（`100/100` $H_{\text{PD}} \succ 0$）。

---

### 78 份真实第三方工业标准文件汇总（`v0.12.0`，单线程）

全部 78 份未改动文件均固定 SHA256，并由零 MoonBit / 零求解器代码依赖的独立 Python/NumPy/SciPy 校验器核验（`scripts/external_kkt_verifier.py`，`220` 伪证书攻击 `0` 误判 + `36` 变形与拆分不变性检查）。四档统一定义见 [`CERT_DEFINITION.md`](./CERT_DEFINITION.md)：`KKT_1E6`（`max_rel ≤ 1e-6`）、`BOTH_1E6`（`KKT_1E6 ∧ DIMACS ≤ 1e-6`）、`STRICT_1E6`（`BOTH_1E6 ∧ 逐行后向误差 ≤ 1e-6`）、`CERT_1E8`（`STRICT_1E6 ∧ DIMACS ≤ 1e-8`）。

| 真实第三方标准集 | 题数 | `clarabel.mbt v0.12.0` (`KKT / BOTH / STRICT / CERT_1E8`) | Rust 默认 (`KKT / BOTH / STRICT / CERT_1E8`) | Rust 最优配置 (`KKT / BOTH / STRICT / CERT_1E8`) | 完整报告 |
| :--- | :-: | :---: | :---: | :---: | :--- |
| **核心标准集**（16 LP + 16 QP + 16 SDP） | 48 | **`46 / 42 / 41 / 26`**† | `40 / 37 / 36 / 27` | `44 / 38 / 37 / 27` | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **高难 / 大规模压力集**（30 s 限时） | 12 | **`10 / 9 / 8 / 5`** | `10 / 9 / 8 / 3` | `10 / 9 / 8 / 3` | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **预注册未见集**（冻结 `f51554f`，30 s 限时） | 18 | **`15 / 15 / 13 / 10`** | `14 / 13 / 11 / 7` | `16 / 14 / 12 / 7` | [`PREREGISTRATION_UNSEEN_18.md`](./PREREGISTRATION_UNSEEN_18.md) |
| **全部真实文件合计** | **78** | **`71 / 66 / 62 / 41`** | `64 / 59 / 55 / 37` | `70 / 61 / 57 / 37` | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |

> †48 题核心集中，`clarabel.mbt` 在 `CERT_1E8` 少 1 题（`26` vs `27`，`qap5` 处于阈值边界 `1.11e-8` vs `1.51e-9`），在 `KKT_1E6`（`+2`）、`BOTH_1E6`（`+4`）、`STRICT_1E6`（`+4`）以及 78 题合计全部四档（相对 Rust 最优 `+1 / +5 / +5 / +4`）领先。

---

### 独立 CLI 复验与开发者接入（`moonc >= 1.0.0-rc3`）

使用纯 MoonBit 零外部依赖原生 CLI 直接对任意未见 `.mps` / `.qps` / `.sif` / `.dat-s` / `.json` 文件或目录运行求解与残差核验：

```bash
moon run --target native --release cmd/judge_bench -- --input path/to/files --tol 1e-8 --time-limit 30 --json out.json
```

作为库引入（`141/141` 原生测试——含 `140` 项跨 4 后端测试与 `1` 项原生 `cmd/judge_bench` 测试；**行覆盖率 `90.8%` / 核心库 `91.8%`**；3 操作系统 × 4 后端 debug + release CI 全绿）：

```bash
moon add zhangjie520/clarabel
```

```moonbit
test "quickstart_qp" {
  let pb = @clarabel.ProblemBuilder::new(2)
  pb.add_quad_term(0, 0, 4.0); pb.add_quad_term(1, 0, 1.0); pb.add_quad_term(1, 1, 2.0)
  pb.set_q([1.0, 1.0][:]); pb.add_eq_constraint([(0, 1.0), (1, 1.0)][:], 1.0)
  pb.add_box_bounds(0, Some(0.0), Some(0.7)); pb.add_box_bounds(1, Some(0.0), Some(0.7))
  let (p, q, a, b, cones) = pb.build()
  let solver = @clarabel.DefaultSolver::new(p, q[:], a, b[:], cones[:], @clarabel.DefaultSettings::default())
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(@clarabel.verify_solution(p, q[:], a, b[:], cones[:], solver.solution).is_strict_certified)
}
```

---

### 性能与适用边界（[`LIMITATIONS.md`](./LIMITATIONS.md)）

- **单线程耗时对比**：48 题核心集单线程几何平均耗时为 Rust 的 **`1.16×` 冷 / `1.17×` 暖（`>1×` 表示更慢）**；高填充大稀疏 LP（`pilot87`：`19.77 s` vs `1.79 s`）及低树宽 `faer` 优势 SDP（`truss5`：`7.01 s` vs `0.39 s`，`mcp500-1`：`5.95 s` vs `1.06 s`）在标量单纯形 QDLDL 下仍慢于 Rust。
- **大规模稠密 SDP 30 s 限时上限**：在 `1000×1000` `maxG51` 与稠密 `500×500` `gpp500-1` 上，无矩阵 Dual-Schur 建表 `< 100 ms`，但单线程 $O(d^3)$ 迭代超过 30 s（双方均 `TIMEOUT`）。
- **混合锥大块 PSD 预算保护与浏览器堆限制**：纯 PSD 及 PSD + 非负问题走无矩阵 Dual-Schur（78 份真实文件 `0` 例 `SIZE_GUARD`）；若将不可分解 `PSD(dim > 256)` 与 `Zero`/`SOC`/`Exp`/`Power`/`GenPower` 混合建模，超出 `1.5 GiB` `Int64` 预分配预算时返回结构化 `BadInputData` 错误。浏览器 Wasm32 建议交互规模为 `n ≤ 1,500`、`d ≤ 160`。仅支持连续凸规划（不含 MILP/MIQP）。

---

### 文档导航

[**模块架构**](./ARCHITECTURE.md) · [**Dual-Schur SDP**](./SCHUR_SDP_ALGORITHM.md) · [**GenPow 推导**](./GENPOW_ALGORITHM.md) · [**60 题真实基准**](./THIRD_PARTY_BENCHMARKS.md) · [**预注册未见 18**](./PREREGISTRATION_UNSEEN_18.md) · [**预注册盲测 100**](./PREREGISTRATION_BLIND_100.md) · [**消融与 Fuzz**](./FUZZ_VERIFICATION.md) · [**认证规范**](./CERT_DEFINITION.md) · [**Wasm 对照**](./BENCHMARKS.md) · [**已知边界**](./LIMITATIONS.md) · [**开发复盘与 AI 协作说明**](./RETROSPECTIVE.md) · [**版本日志**](./CHANGELOG.md)

---

## 开源协议与致谢

- **License**: [Apache-2.0](./LICENSE)
- **上游归属**：纯 MoonBit 移植自牛津大学 [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs)（`v0.11.1`，Apache-2.0），详见 [`NOTICE`](./NOTICE)。
