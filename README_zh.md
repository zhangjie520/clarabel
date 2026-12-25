# clarabel.mbt

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel-38bdf8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)

**`clarabel.mbt`**（`v0.9.0`，Apache-2.0）是 **100% 纯 MoonBit 零 FFI** 多锥凸优化内点法求解器（`LP · QP · SOCP · Exp · Power · GenPower · 弦图分解 SDP`），单代码库原生编译至 `wasm`、`wasm-gc`、`js` 与 `native`，移植并进阶自 [**Clarabel.rs v0.11.1**](https://github.com/oxfordcontrol/Clarabel.rs)。

- **`GenPowerCone` 算法突破（5 组同源码因果消融 + 300 题未见分布盲测）**：实现尺度归一化障碍、任意维稀疏 Rank-(3,3) Dahl-Andersen 原对偶缩放与精确 $O(d)$ 三阶 Mehrotra 校正（4 阶中心有限差分验证相对误差 `< 1e-10`）—— 在全新冻结的 300 题域外盲测集（`seed=20270101`、`d2 ∈ [2, 128]`、零回头调参）中达成 **`286/300` (`95.3%`) `BOTH_PASS`**（Rust 单一最优配置 `259/300` / 默认 `241/300`，同源码仅归一化 `231/300`），500 题因果消融 **`491/500` (`98.2%`)** 较仅归一化 `393/500` 净增 `+98` 且总耗时降 `-41.6%`，4 个真实数据应用 **`4/4` `PASS`**。
- **60 份未修改真实第三方标准题（原始残差 + Clarabel + DIMACS）**：单线程固定配置下，**48 核心题 `42/48` `KKT_PASS`**（`37/48` `BOTH_PASS`，对齐 Rust Best-of-Config `44/48`，冷 `1.36×` / 暖 `n=20` `1.30×`）+ **12 题高难大文件 `9/12` `PASS`**（`pilot87`、`AUG2D`、`maxG11` `800×800`），统一尺度校验器通过 **`0/122`** 反向伪证书攻击单测。
- **零 FFI 纯 Wasm 浏览器工作台（`511.5 KB` 原始 · `226.9 KB` gzip · `176.5 KB` Brotli）**：无需外部 C/Fortran BLAS 工具链，浏览器端到端实测 `gp500_112` `2.1 ms`、SDPLIB `control1` `7.4 ms`，并内置可实时拨动开关的 **GenPowerCone Reversal Lab**。

[**在线浏览器工作台 →**](https://zhangjie520.github.io/clarabel/demo/) · [**GenPow 消融与盲测报告**](./FUZZ_VERIFICATION.md) · [**60 题真实第三方基准**](./THIRD_PARTY_BENCHMARKS.md)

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

[English README](./README.mbt.md) · [**认证口径与反攻击单测**](./CERT_DEFINITION.md) · [**Wasm 4 列对照与多后端基准**](./BENCHMARKS.md) · [**已知边界与局限**](./LIMITATIONS.md) · [**66 题合成压力套件**](./INDUSTRIAL_BENCHMARKS.md) · [**发包清单**](./RELEASE_CHECKLIST.md)

---

## 核心验证总览（`v0.9.0`）

通过 **3 操作系统（Linux / macOS / Windows）× 4 后端（`wasm` / `wasm-gc` / `js` / `native`）= 12/12 CI 全绿**，**`135 / 135` 测试全过**，**行覆盖率 `91.9%`（核心库 `93.0%`）**，全量对比均强制单线程（`OPENBLAS_NUM_THREADS=1`, `RAYON_NUM_THREADS=1`）：

| 验证套件 | 规模与校验方式 | `clarabel.mbt v0.9.0` | 上游 Rust `Clarabel.rs v0.11.1` | 详细报告 |
| :--- | :--- | :---: | :---: | :--- |
| **300 题未见分布盲测 `GenPow`** | 全新 `seed=20270101`、`d2 ∈ [2, 128]`、零调参 | **`286/300` (`95.3%`)** · `0` panic *(同源码 `B` `231/300`)* | `241/300` 默认（`3` panic）· **`259/300`** 单一最优 · `268/300` Oracle-4 | [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) |
| **500 题 5 组同源码因果消融** | `A→B→C→D→E`、固定 `seed=20261226` | **`491/500` (`98.2%`)** · `-41.6%` 耗时 *(对比 `B` `393/500`)* | `425/500` 默认（`19` panic）· **`447/500`** 单一最优 · `461/500` Oracle-4 | [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) |
| **4 个真实数据 `GenPow` 应用** | 50 部门 BEA CD、CRRA-60、GP-40 结构、Group-$\ell_{1.15}$ | **`4 / 4` `PASS`** *(对比 `B` `1/4`)* | `1/4` 默认 · `2/4` Oracle-4 | [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) |
| **48 题核心真实标准库** | 16 Netlib + 16 MM QP + 16 SDPLIB（冷 `n=5` / 暖 `n=20`） | **`42/48` `KKT`**（`37/48` `BOTH`，冷 `1.36×` / 暖 `1.30×`） | `40/48` 默认 · **`44/48`** Best-of-Cfg | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **12 题高难大文件压力** *(30 s 限时)* | `pilot87`、`AUG2D`、`theta1`、`maxG11`、`theta6`、`maxG51` | **`9/12` `PASS`** · `1` `TIMEOUT` · `2` `SIZE_GUARD`（`0` 崩溃） | `10/12` `PASS` · `2` `TIMEOUT` | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **校验器反攻击与全 7 锥 Fuzz** | `122` 伪证书攻击 + `3,000` 差分 + `10,002` 畸形变异 | **`0/122` 假 `PASS`** · **`3,000/3,000` 等价** · **`0` panic** | 统一尺度 Farkas + `< 1e-10` 4 阶中心差分导数验证 | [`CERT_DEFINITION.md`](./CERT_DEFINITION.md) |

> **坦诚边界声明（[`LIMITATIONS.md`](./LIMITATIONS.md)）**：单线程纯 MoonBit 在大规模稠密/高树宽 SDP 上慢于链接原生 BLAS/LAPACK + `faer` 的 Rust（`control2`/`qap5`/`mcp100`/`control3` 约 `2.28×–3.85×`，`arch0` 触发 30 s `TIMEOUT`，弦分解后单块维 `dim > 256` 的 `theta6`/`maxG51` 由 **`SIZE_GUARD`** 能力边界保护优雅返回错误而非 OOM，Rust 在 30 s 上限亦 `TIMEOUT` 且更长限时可能求解）。300 题域外盲测中 `clarabel.mbt` 仍有 14 例未达 `PASS`（`9` `REDUCED`、`5` `FAIL`），500 题中仍有 9 例未达 `PASS`，全部残差量级已在 [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) 如实公开。

---

## 开源协议与致谢

- **License**: [Apache-2.0](./LICENSE)
- **上游归属**：纯 MoonBit 移植自牛津大学 [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs)（`v0.11.1`，Apache-2.0），详见 [`NOTICE`](./NOTICE)。
