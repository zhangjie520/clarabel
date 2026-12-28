# clarabel.mbt

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel-38bdf8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)

[**English README**](./README.mbt.md) | **中文文档** · [**打开离线浏览器 Wasm 工作台 →**](https://zhangjie520.github.io/clarabel/demo/)

**`clarabel.mbt`**（`v0.12.0`，Apache-2.0）是一个 **100% 纯 MoonBit、零 FFI** 的七类凸锥内点法求解器（`LP · QP · SOCP · Exp · Power · GenPower · SDP`），一套源码编译至 **`wasm` / `wasm-gc` / `js` / `native`**，无需任何 C/Fortran 工具链即可将全 7 锥离线打包进 **`480.8 KB` 原始（`139.7 KB` Brotli）WebAssembly**。项目移植自牛津大学 [`Clarabel.rs v0.11.1`](https://github.com/oxfordcontrol/Clarabel.rs) 并扩展了**两套原创纯 MoonBit 数值引擎**，在真实 `100×100–500×500` SDP 上比上游 Rust 快达 **`35.6×`**（`theta2`：`14.81 s → 0.416 s`），并在 **78 份未修改真实第三方工业标准文件**的四档严格认证口径上全面取得更高通过数（**`71/78` `KKT_1E6` · `66/78` `BOTH_1E6` · `62/78` `STRICT_1E6` · `41/78` `CERT_1E8`** 对比 Rust 默认 `64/59/55/37` 与最优配置 `70/61/57/37`；48 题核心集单线程几何平均耗时 `1.16×` 冷 / `1.17×` 暖，即整体慢约 `16%`，其中 SDPLIB 为 `1.06×`、QP 为 `1.00×` 持平）。

[**立即体验离线浏览器工作台 →**](https://zhangjie520.github.io/clarabel/demo/) · [**Dual-Schur SDP 白皮书**](./SCHUR_SDP_ALGORITHM.md) · [**GenPow 推导与 50 位审计**](./GENPOW_ALGORITHM.md)

[![clarabel.mbt 纯 Wasm GenPowerCone Reversal Lab、浏览器求解 SDPLIB control1 与无人机 MPC Farkas 熔断](./docs/demo/demo_preview.gif)](https://zhangjie520.github.io/clarabel/demo/)

### 真实 SDPLIB 1.2 核心突破对比（单线程，外部校验器逐题核验）

| 真实 SDPLIB 1.2 文件 | 维度 `(n, m, PSD)` | **`clarabel.mbt v0.12.0`（默认）** | 上游 Rust `Clarabel.rs v0.11.1` | 相对 Rust 实测提升 |
| :--- | :---: | :---: | :---: | :--- |
| **`theta2`** *(预注册未见 18)* | `(498, 5050, 100×100)` | **`415.8 ms` · `CERT_1E8` (`4.56e-10`)** | `14.81 s` · `STRICT_1E6` (`9.04e-8`) | **快 `35.6×`，精度高 `200×`** |
| **`arch0`** *(高难 12)* | `(174, 13215, 161×161)` | **`3.53 s` · `CERT_1E8` (`2.5e-9`)** | `5.18 s` (`faer`) · `STRICT_1E6` (`1.0e-7`) | **快 `1.47×`，精度高 `40×`** |
| **`mcp500-1`** *(预注册未见 18)* | `(500, 125250, 500×500)` | **`5.95 s` · `CERT_1E8` (`2.94e-9`)** | `1.06 s` · `STRICT_1E6` (`1.18e-8`) | **零 FFI，精度高 `4×`，`0` SIZE_GUARD** |
| **`theta6`** *(高难 12，60 s 预算\*)* | `(4375, 45150, 300×300)` | **`43.0 s` · `CERT_1E8` (`2.92e-9`)** | `> 62 s OS 超时`（`15.19 GiB` 显式 Kronecker） | **攻克上游 Rust 超时大题** |

> \*在 Suite D 统一 30 s 限时下，双方在 `theta6` 与 `1000×1000` `maxG51` 均触发 `TIMEOUT`；放宽至 60 s 后，`clarabel.mbt` 完成 `theta6`（建表 `28.7 ms`），而 Rust 超过 `62 s` 仍超时。

### 两套超越上游 `Clarabel.rs v0.11.1` 的原创数值引擎

1. **无矩阵 4 层 FKN Dual-Schur SDP + Householder/Golub-Kahan 稠密内核（[`SCHUR_SDP_ALGORITHM.md`](./SCHUR_SDP_ALGORITHM.md)）**
   以 $O(d^2)$ 隐式 $W^{-1} = R^{-T}R^{-1}$ 与 $O(n^2)$ Schur 补存储消除 $O(d^4)$ 显式 Kronecker 内存爆炸（`theta6` 需 `15.19 GiB`、`mcp500-1` 需 `116.88 GiB`），并结合高条件数因子化同余 $R^{-T}(R^{-1} X R^{-T})R^{-1}$ 与精确对偶行 Schur 迭代精化——将核心 SDPLIB 1.2 几何平均耗时从 `2.46×` 压低至 **`1.06×` 冷 / `1.12×` 暖**，核心 SDPLIB 通过数跃升至 **`14/16` `KKT_1E6`（`10/16` `STRICT_1E6`）**（Rust 默认 `8/16`/`5/16`，最优配置 `12/16`/`6/16`）。
2. **任意维 `GenPowerCone` Rank-(3,3) 原对偶 + 精确 $O(d)$ 三阶校正（[`GENPOW_ALGORITHM.md`](./GENPOW_ALGORITHM.md)）**
   将 Dahl-Andersen 缩放与解析三阶张量收缩推广至任意 $(d_1, d_2)$ 且局部保持 $O(d)$ 复杂度，通过 **100 点 50 位十进制独立稠密审计**（`100/100` $H_{\text{PD}} \succ 0$）。5 组同源码消融揭示反直觉机理：不配原对偶缩放单独加三阶反而**退化**（`393 → 135 / 500`），而配对组合则跃升至 **`491 / 500`**（`+318` 二阶交互，耗时 `-41.6%`）——4 项真实应用 **`4/4` `CERT_1E8`**（Rust 默认 `1/4` / BestFixed `2/4`），预注册盲测 100 达 **`88/90` `BOTH_1E6`（`82/90` `CERT_1E8`）** 对比 Rust BestFixed `59/90`（$p=2.98\times 10^{-8}$，`0` panic）。

### 评委 5 分钟独立自测 CLI 与极速上手（`moonc >= 1.0.0-rc3`）

```bash
# 纯 MoonBit 零外部依赖原生自测 CLI（支持任意未见 .mps/.qps/.sif/.dat-s/.json 文件或目录，严格区分四档认证）
moon run --target native --release cmd/judge_bench -- --input path/to/files --tol 1e-8 --time-limit 30 --json out.json

# 或使用零 MoonBit 依赖外部 Python/SciPy 校验器离线复验 Wasm 输出与任意证书
python3 scripts/judge_audit.py --file examples/genpow_reversals/gp500_112_high_dim1_dim2_illcond.json

# 作为 MoonBit 库引入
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

**完整文档导航**：[**模块架构设计**](./ARCHITECTURE.md) · [**预注册未见 18 题**](./PREREGISTRATION_UNSEEN_18.md) · [**60 题真实第三方基准**](./THIRD_PARTY_BENCHMARKS.md) · [**预注册盲测 100**](./PREREGISTRATION_BLIND_100.md) · [**消融与 Fuzz 审计**](./FUZZ_VERIFICATION.md) · [**认证规范 (`v0.12.0`)**](./CERT_DEFINITION.md) · [**Wasm 4 列对照**](./BENCHMARKS.md) · [**已知边界**](./LIMITATIONS.md) · [**开发复盘与 AI 协作透明说明**](./RETROSPECTIVE.md) · [**版本日志**](./CHANGELOG.md)

---

## 全部 78 份真实第三方文件与核心验证总览（`v0.12.0`）

通过 **`moonc v1.0.0-rc3` 3 操作系统 × 4 后端（debug + `--release`）= 12/12 CI 全绿**，**`141 / 141` 原生测试（`140 / 140` 全 4 后端）**，**行覆盖率 `90.8%`（核心库 `91.8%`）**，全量对比强制单线程，四档认证口径统一见 [`CERT_DEFINITION.md`](./CERT_DEFINITION.md)（`CERT_1E8 = STRICT_1E6 ∧ DIMACS ≤ 1e-8`）：

| 验证套件 | 规模与协议 | `clarabel.mbt v0.12.0` (`KKT / BOTH / STRICT / CERT_1E8`) | Rust 默认 (`KKT / BOTH / STRICT / CERT_1E8`) | Rust 最优配置 (`KKT / BOTH / STRICT / CERT_1E8`) | 详细报告 |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **48 题核心真实标准库** | 16 LP + 16 QP + 16 SDP（冷 `1.16×` / 暖 `1.17×`） | **`46 / 42 / 41 / 26`** | `40 / 37 / 36 / 27` | `44 / 38 / 37 / 27` | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **12 题高难大文件** *(30 s)* | `pilot87`, `AUG2D`, `theta1`, `arch0`, `mcp250-1`, `maxG11`, `theta6`*, `maxG51` | **`10 / 9 / 8 / 5`**（`0` `SIZE_GUARD`） | `10 / 9 / 8 / 3` | `10 / 9 / 8 / 3` | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **18 题预注册未见集** *(30 s)* | 改代码前锁死 `f51554f`：5 LP + 5 QP + 8 SDP（含 `500×500`） | **`15 / 15 / 13 / 10`** | `14 / 13 / 11 / 7` | `16 / 14 / 12 / 7` | [`PREREGISTRATION_UNSEEN_18.md`](./PREREGISTRATION_UNSEEN_18.md) |
| **全部 78 份真实文件合计** | 48 核心 + 12 高难 + 18 未见（零删题、零换题） | **`71 / 66 / 62 / 41`** | `64 / 59 / 55 / 37` | `70 / 61 / 57 / 37` | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **4 项真实 `GenPow` + 盲测 100** | 4 项真实应用（`CERT_1E8`）+ 盲测 100（`0b8d623`，CI Rust 对照） | **`4/4`** · **`88/90` `BOTH`（`82/90` `1e-8`）** | `1/4` · `52/90`（`46/90` `1e-8`） | `2/4` · `59/90` BestFixed（$p=2.98\times 10^{-8}$） | [`PREREGISTRATION_BLIND_100.md`](./PREREGISTRATION_BLIND_100.md) |
| **加固校验器与 50 位审计** | `220` 伪证书 + `36` 变形/拆分不变 + `100` 点 50 位审计 + `10,002` 畸形 | **`0/220` 假 `PASS`** · `36/36` · **`100/100` $H_{\text{PD}} \succ 0$** | 精确 `Nonneg` 投影 Farkas + 逐行后向误差 | `10,002` 变异 `0` 崩溃 | [`CERT_DEFINITION.md`](./CERT_DEFINITION.md) |

### 坦诚边界（[`LIMITATIONS.md`](./LIMITATIONS.md)）

- **超大高填充稀疏 LP**：单线程纯 MoonBit 单纯形 QDLDL 仍慢于 Rust 超节点 `faer`（`pilot87`：`19.77 s` vs `1.79 s`；48 题核心集单线程几何平均 `1.16×` 冷 / `1.17×` 暖）。
- **单线程 $O(d^3)$ 30 s 限时上限**：在 `1000×1000` `maxG51` 与稠密 `500×500` `gpp500-1` 上，无矩阵建表 `< 100 ms` 且零 OOM，但双方在 30 s 单线程限时下均触发 `TIMEOUT`。
- **混合锥大块 PSD 保护与适用范围**：将不可分解 `PSD(dim > 256)` 与 `Zero`/`SOC`/`Exp`/`Power`/`GenPower` 混合建模时触发 `SIZE_GUARD`（`1.5 GiB` `Int64` 预算，结构化报错、永不 OOM）；仅支持连续凸规划（不含整数规划 MILP/MIQP）。

---

## 开源协议与致谢

- **License**: [Apache-2.0](./LICENSE)
- **上游归属**：纯 MoonBit 移植自牛津大学 [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs)（`v0.11.1`，Apache-2.0），详见 [`NOTICE`](./NOTICE)。
