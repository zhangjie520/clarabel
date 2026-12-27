# clarabel.mbt

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel-38bdf8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)

[**English README**](./README.mbt.md) | **中文文档** · [**在线离线浏览器工作台 →**](https://zhangjie520.github.io/clarabel/demo/)

**`clarabel.mbt`**（`v0.12.0`，Apache-2.0）是一个 **100% 纯 MoonBit、零 FFI** 的七类凸锥内点法求解器（`LP · QP · SOCP · Exp · Power · GenPower · 弦分解与无矩阵 Dual-Schur SDP`），一套源码编译至 **`wasm` / `wasm-gc` / `js` / `native`**。项目移植自牛津大学 [`Clarabel.rs v0.11.1`](https://github.com/oxfordcontrol/Clarabel.rs)，并**原创构建了两套超越上游的纯 MoonBit 核心算法引擎**——**无矩阵 4 层 FKN Dual-Schur SDP 引擎**与**任意维 `GenPowerCone` Rank-(3,3) 原对偶 + 精确 $O(d)$ 三阶校正引擎**，在 **78 份真实第三方工业标准文件**上全指标反超上游 Rust `Clarabel.rs v0.11.1`，同时将全 7 锥求解器打包进 **`478.2 KB` 原始（`139.0 KB` Brotli）离线 WebAssembly**。

### 30 秒速览：78 份真实标准库反超 Rust、双原创引擎与评委 5 分钟自测

- **78 份未修改真实第三方工业标准文件（`48` 核心 + `12` 高难 + `18` 先提交后运行未见盲测集，单线程 30 s 限时）**：
  - **`clarabel.mbt v0.12.0` 默认配置**取得 **`71/78` `KKT_1E6` · `66/78` `BOTH_1E6` · `42/78` 严格 `1e-8`**——三项指标全面超越上游 Rust `Clarabel.rs v0.11.1` **默认配置**（`64/78 · 59/78 · 38/78`）与 **最优配置**（`70/78 · 61/78 · 39/78`），**`0` 例 `SIZE_GUARD` 拒绝**；48 核心题单线程几何平均耗时 **`1.16×` 冷启动 / `1.17×` 暖重解（`n=20`）**（Maros-Mészáros QP **`1.00×` 冷启动持平**，SDPLIB 1.2 从 `2.46× / 3.85×` 压缩至 **`1.06×` 冷 / `1.12×` 暖**）。
  - **时间戳预注册 18 题未见标准库盲测（[`PREREGISTRATION_UNSEEN_18.md`](./PREREGISTRATION_UNSEEN_18.md)，于改任何求解器代码前的提交 `f51554f` 锁死 SHA256）**：**`15/18` `BOTH_1E6`（`10/18` 严格 `1e-8`）**，超越 Rust 默认 `13/18`（`7/18`）与最优配置 `14/18`（`8/18`）。
- **原创引擎一 — 无矩阵 FKN Dual-Schur SDP + Householder/Golub-Kahan 稠密内核（[`SCHUR_SDP_ALGORITHM.md`](./SCHUR_SDP_ALGORITHM.md)）**：以 $O(d^2)$ 隐式 $W^{-1}$、高条件数因子化同余 $R^{-T}(R^{-1} X R^{-T})R^{-1}$ 与精确 Schur 迭代精化彻底消灭 $O(d^4)$ Kronecker 内存爆炸与 32 位溢出——未见 `theta2`（`100×100`）提速 **`35.6×`**（`415.8 ms` vs `14.81 s`，`4.56e-10`），`theta1` 提速 **`9.5×`**（`50.5 ms`），`arch0`（`161×161`）**`3.53 s` 严格 `2.5e-9`（比单线程 Rust `faer` 快 `1.47×` 且精度高 `40×`）**，`control4` 精度高 `24,600×`，**`mcp500-1`（`500×500`）`5.95 s` 严格 `2.94e-9`**，并在 60 s 预算下 **`43.0 s` 严格 `2.92e-9` 攻破 `theta6`（`300×300`）**（Rust 在 `> 62 s` 仍超时）。
- **原创引擎二 — 任意维 `GenPowerCone` Rank-(3,3) 原对偶 + 精确 $O(d)$ 三阶校正（[`GENPOW_ALGORITHM.md`](./GENPOW_ALGORITHM.md)）**：通过 **100 点 50 位十进制独立稠密审计**（`100/100` $H_{\text{PD}} \succ 0$）；4 项真实数据应用 **`4/4` 严格 `1e-8`**（Rust 默认 `1/4` / BestFixed `2/4`）；预注册盲测 100 达成 **`88/90` `BOTH_1E6`（`82/90` `1e-8`）** 对比 Rust BestFixed `59/90`（$p=2.98\times 10^{-8}$，`0` panic）。
- **零 FFI 离线 Wasm（`478.2 KB` raw · `172.6 KB` gz · `139.0 KB` Br，`moonc v1.0.0-rc3` 编译）**：无需 C/Fortran BLAS 工具链即可在浏览器离线求解全 7 锥、粘贴/拖拽 `.mps`/`.qps`/`.dat-s`/JSON、实时 2D 无人机 MPC、控制系统 Lyapunov LMI 与 GenPow 消融实验。
- **坦诚边界（[`LIMITATIONS.md`](./LIMITATIONS.md)）**：超大稀疏 LP（如 `pilot87`：`19.77 s` vs `1.79 s`）上单线程纯 MoonBit 单纯形 QDLDL 仍慢于 Rust 超节点 `faer`；`1000×1000` `maxG51` 与稠密 `500×500` `gpp500-1` 在 30 s 限时下双方均触发 `TIMEOUT`（`clarabel.mbt` 97 ms 完成无矩阵建表且零 OOM）。

[**打开在线浏览器工作台 →**](https://zhangjie520.github.io/clarabel/demo/) · [**Dual-Schur SDP 白皮书**](./SCHUR_SDP_ALGORITHM.md) · [**GenPow 推导与 50 位审计**](./GENPOW_ALGORITHM.md) · [**模块架构设计**](./ARCHITECTURE.md)

[![clarabel.mbt 纯 Wasm GenPowerCone Reversal Lab、浏览器求解 SDPLIB control1 与无人机 MPC Farkas 熔断](./docs/demo/demo_preview.gif)](https://zhangjie520.github.io/clarabel/demo/)

### 评委 5 分钟独立自测 CLI 与极速上手（`moonc >= 1.0.0-rc3`）

```bash
# 纯 MoonBit 零外部依赖原生自测 CLI（支持任意未见 .mps/.qps/.sif/.dat-s/.json 文件或目录，严格区分 1e-8 与 1e-6）
moon run --target native --release cmd/judge_bench -- --input path/to/files --tol 1e-8 --time-limit 30 --json out.json

# 或通过零 MoonBit 依赖外部 Python/SciPy 校验器离线复验 Wasm 求解结果
python3 scripts/judge_audit.py --file examples/genpow_reversals/gp500_112_high_dim1_dim2_illcond.json

# 作为库引入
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

**完整文档导航**：[**时间戳预注册未见 18 题**](./PREREGISTRATION_UNSEEN_18.md) · [**60 题真实第三方基准**](./THIRD_PARTY_BENCHMARKS.md) · [**时间戳预注册盲测 100**](./PREREGISTRATION_BLIND_100.md) · [**GenPow 消融与 Fuzz 审计**](./FUZZ_VERIFICATION.md) · [**认证规范 (`v0.12.0`)**](./CERT_DEFINITION.md) · [**Wasm 4 列对照**](./BENCHMARKS.md) · [**开发复盘与 AI 协作透明说明**](./RETROSPECTIVE.md) · [**版本演进日志**](./CHANGELOG.md)

---

## 核心验证总览（`v0.12.0`）

通过 **`moonc v1.0.0-rc3` 3 操作系统 × 4 后端（debug + `--release`）= 12/12 CI 全绿**，**`141 / 141` 原生测试（`140 / 140` 全 4 后端）**，**行覆盖率 `89.7%`（核心库 `90.5%`）**，全量对比强制单线程：

| 验证套件 | 规模与校验方式 | `clarabel.mbt v0.12.0`（默认） | 上游 Rust `Clarabel.rs v0.11.1` | 详细报告 |
| :--- | :--- | :---: | :---: | :--- |
| **48 题核心真实标准库** | 16 Netlib + 16 MM QP + 16 SDPLIB（冷 `n=5` / 暖 `n=20`） | **`46/48` `KKT` · `42/48` `BOTH` · `27/48` `1e-8`**（冷 `1.16×` / 暖 `1.17×`） | `40/48` 默认（`37` BOTH）· `44/48` 最优（`38` BOTH） | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **12 题高难大文件压力** *(30 s 限时)* | `pilot87`、`AUG2D`、`theta1`、`arch0`、`mcp250-1`、`maxG11`、`theta6`*、`maxG51` | **`10/12` `KKT` · `9/12` `BOTH` · `5/12` `1e-8`**（`0` `SIZE_GUARD`） | `10/12` `KKT` · `9/12` `BOTH` · `3/12` `1e-8` | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **18 题预注册未见标准库** *(30 s 限时)* | 改代码前锁死 `f51554f`：5 LP + 5 QP + 8 SDP（含 `500×500`） | **`15/18` `KKT` · `15/18` `BOTH` · `10/18` `1e-8`** | `14/18` 默认（`13` BOTH, `7` `1e-8`）· `16/18` 最优（`14` BOTH, `8` `1e-8`） | [`PREREGISTRATION_UNSEEN_18.md`](./PREREGISTRATION_UNSEEN_18.md) |
| **全部 78 份真实第三方文件合计** | 48 核心 + 12 高难 + 18 未见（零删题、零换题） | **`71/78` `KKT` · `66/78` `BOTH` · `42/78` `1e-8`** | `64/78` 默认（`59` BOTH, `38` `1e-8`）· `70/78` 最优（`61` BOTH, `39` `1e-8`） | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **4 项真实 `GenPow` 应用 + 盲测 100** | 4 项真实应用（`1e-8`）+ 盲测 100（`0b8d623`，CI Rust 对照） | **`4/4` `1e-8`** · **`88/90` `BOTH`（`82/90` `1e-8`）**（`0` panic） | `1/4` 默认 / `2/4` 最优 · `59/90` BestFixed（$p=2.98\times 10^{-8}$） | [`PREREGISTRATION_BLIND_100.md`](./PREREGISTRATION_BLIND_100.md) |
| **加固校验器与 50 位数学审计** | `196` 伪证书 + `33` 变形 + `100` 点 50 位审计 + `10,002` 畸形 | **`0/196` 假 `PASS`** · `33/33` · **`100/100` $H_{\text{PD}} \succ 0$** · `0` 崩溃 | 多坐标 Farkas + 逐行后向误差 | [`CERT_DEFINITION.md`](./CERT_DEFINITION.md) |

> *在 60 s 扩展预算下，`clarabel.mbt` 以 `43.0 s`（建表 `28.7 ms`）将 `theta6`（`300×300`, `n=4,375`, `m=45,150`）求解至严格 `DIMACS = 2.92e-9`，而单线程 Rust `Clarabel.rs` 超过 `62 s` 仍超时。

---

## 开源协议与致谢

- **License**: [Apache-2.0](./LICENSE)
- **上游归属**：纯 MoonBit 移植自牛津大学 [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs)（`v0.11.1`，Apache-2.0），详见 [`NOTICE`](./NOTICE)。
