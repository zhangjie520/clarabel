# clarabel.mbt

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel-38bdf8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)

**不只是移植 Clarabel：用 100% 纯 MoonBit 零 FFI 补全上游 `Clarabel.rs v0.11.1` 缺失的高维广义幂锥（`GenPowerCone`）求解算法，并让完整 7 锥凸优化求解器在浏览器离线运行**（`v0.9.1`，Apache-2.0，支持 `wasm` / `wasm-gc` / `js` / `native`）。

- **时间戳预注册盲测（`seed = 20270601`，`d2 ∩ 开发集 = ∅`，求解器冻结于 `6b54c32`）**：实现任意维稀疏 Rank-(3,3) Dahl-Andersen 原对偶缩放 + 精确 $O(d)$ 三阶 Mehrotra 校正（4 阶中心差分验证 `< 1e-10`），在先推仓库后执行的 100 题盲测中，90 题有界最优达成 **`88/90 (97.8%)` `BOTH_PASS`**（`124.3 ms`），显著超越同源码仅归一化 `51/90`（$p=1.46\times 10^{-11}$）与单线程 1× Rust `BestFixed 59/90`（`+32.2 pp`，双侧 `0` panic，$p=2.98\times 10^{-8}$），附 Linux CI 自动实跑 Rust 对照 Artifact；500 题 5 组消融揭示 **`+318/500 (+63.6 pp)`** 的原对偶×三阶二阶交互增益（总耗时 `A→E -41.6%` / `B→E -32.3%` / `C→E -29.7%`）。
- **60 份未修改真实标准库 + 双重尺度加固校验器**：48 核心题 **`42/48` `KKT_PASS`**（`39` `DIMACS`、`37` `BOTH`，冷 `1.36×` / 暖 `n=20` `1.30×`）对齐 Rust Best-of-Cfg `44/48` + 12 高难题 `9/12` `PASS`；双重尺度 Farkas 校验器通过 **`0/158`** 射线+数据尺度反向伪证书攻击单测。
- **零 FFI 纯 Wasm 浏览器工作台（`513.4 KB` raw · `227.8 KB` gz · `177.2 KB` Br）**：无需外部 C/Fortran BLAS 工具链即可在浏览器离线求解全 7 锥 + SDP（`gp500_112` `2.1 ms`、`control1` SDP `7.4 ms` E2E），并可实时拨动算法开关复现消融。

[**在线浏览器工作台 →**](https://zhangjie520.github.io/clarabel/demo/) · [**时间戳预注册盲测 100**](./PREREGISTRATION_BLIND_100.md) · [**60 题真实第三方基准**](./THIRD_PARTY_BENCHMARKS.md)

[![clarabel.mbt 纯 Wasm GenPowerCone Reversal Lab、浏览器求解 SDPLIB control1 与无人机 MPC Farkas 熔断](./docs/demo/demo_preview.gif)](https://zhangjie520.github.io/clarabel/demo/)

### 极速上手（`moonc >= 1.0.0-rc1`）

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
  assert_true(@clarabel.verify_solution(p, q[:], a, b[:], cones[:], solver.solution).is_certified)
}
```

[English README](./README.mbt.md) · [**GenPow 消融与 Fuzz 审计**](./FUZZ_VERIFICATION.md) · [**认证口径与 158 攻击单测**](./CERT_DEFINITION.md) · [**Wasm 4 列对照与多后端基准**](./BENCHMARKS.md) · [**已知边界与局限**](./LIMITATIONS.md) · [**66 题合成压力套件**](./INDUSTRIAL_BENCHMARKS.md) · [**发包清单**](./RELEASE_CHECKLIST.md)

---

## 核心验证总览（`v0.9.1`）

通过 **3 操作系统 × 4 后端 = 12/12 CI 全绿** + Linux CI 自动 Rust 对照 Artifact，**`135 / 135` 测试全过**（含编译运行的 `README.mbt.md` doctest），**行覆盖率 `91.9%`（核心库 `93.1%`）**，全量对比强制单线程：

| 验证套件 | 规模与校验方式 | `clarabel.mbt v0.9.1` | 上游 Rust `Clarabel.rs v0.11.1` | 详细报告 |
| :--- | :--- | :---: | :---: | :--- |
| **时间戳预注册盲测 `GenPow` (100)** | 先推 `0b8d623` 后执行 `seed=20270601`，`d2 ∩ dev = ∅` | **`88/90` (`97.8%`) 有界 `BOTH`** · `124.3 ms` *(对比 `B` `51/90`, $p=1.46\times 10^{-11}$)* | `52/90` 默认 · **`59/90`** BestFixed (`0` panic, $p=2.98\times 10^{-8}$) · `67/90` Oracle-4 | [`PREREGISTRATION_BLIND_100.md`](./PREREGISTRATION_BLIND_100.md) |
| **500 题 5 组同源码因果消融** | `A→B→C→D→E`，`+318/500` PD×3阶交互增益 | **`491/500` (`98.2%`)** (`A→E -41.6%`, `B→E -32.3%`, `C→E -29.7%` ms) | `425/500` 默认 (`19` panic) · **`447/500`** 单一最优 · `461/500` Oracle-4 | [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) |
| **300 题扩展分布留出 `GenPow`** | `seed=20270101`，`d2 ∈ [1, 128]`，285 有界 + 15 不可行 | **`286/300` (`95.3%`) `TASK_PASS`** *(对比 `B` `231/300`)* | `241/300` 默认 · **`259/300`** 单一最优 · `268/300` Oracle-4 | [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) |
| **48 题核心真实标准库** | 16 Netlib + 16 MM QP + 16 SDPLIB（冷 `n=5` / 暖 `n=20`） | **`42/48` `KKT`**（`39` `DIMACS`、`37` `BOTH`，冷 `1.36×` / 暖 `1.30×`） | `40/48` 默认 · **`44/48`** Best-of-Cfg | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **12 题高难大文件压力** *(30 s 限时)* | `pilot87`、`AUG2D`、`theta1`、`maxG11`、`theta6`、`maxG51` | **`9/12` `PASS`** · `1` `TIMEOUT` · `2` `SIZE_GUARD`（`0` 崩溃） | `10/12` `PASS` · `2` `TIMEOUT` | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **校验器反攻击与全 7 锥 Fuzz** | `158` 伪证书攻击 + `3,000` 差分 + `10,002` 畸形变异 | **`0/158` 假 `PASS`** · `2,998/3,000` 认证 · `8,909+899+194=10,002` | 射线+数据双重尺度数值 Farkas + `< 1e-10` 4 阶差分验证 | [`CERT_DEFINITION.md`](./CERT_DEFINITION.md) |

> **坦诚边界声明（[`LIMITATIONS.md`](./LIMITATIONS.md)）**：单线程纯 MoonBit 在大规模稠密/高树宽 SDP 上慢于链接原生 BLAS/LAPACK + `faer` 的 Rust（`control2`/`qap5`/`mcp100`/`control3` 约 `2.28×–3.85×`，`arch0` 触发 30 s `TIMEOUT`，弦分解后单块维 `dim > 256` 的 `theta6`/`maxG51` 由 `SIZE_GUARD` 能力边界优雅返回错误而非 OOM；Core SDPLIB 16 题中仅 5 题同时满足 `KKT` 与 `DIMACS`）。所有非 `PASS` 样本均已逐例公开原始残差。

---

## 开源协议与致谢

- **License**: [Apache-2.0](./LICENSE)
- **上游归属**：纯 MoonBit 移植自牛津大学 [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs)（`v0.11.1`，Apache-2.0），详见 [`NOTICE`](./NOTICE)。
