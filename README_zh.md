# clarabel.mbt

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel-38bdf8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)

[**English README**](./README.mbt.md) | **中文文档** · [**在线离线浏览器工作台 →**](https://zhangjie520.github.io/clarabel/demo/)

**`clarabel.mbt`**（`v0.11.1`，Apache-2.0）是一个 **100% 纯 MoonBit、零 FFI**、公开完整数值能力边界的七类凸锥内点法求解器（`LP · QP · SOCP · Exp · Power · GenPower · 弦分解 SDP`），一套源码编译至 **`wasm` / `wasm-gc` / `js` / `native`**。项目移植自牛津大学 [`Clarabel.rs v0.11.1`](https://github.com/oxfordcontrol/Clarabel.rs)，并**原创扩展了上游缺失的任意维 `GenPowerCone` Rank-(3,3) 原对偶缩放 + 精确 $O(d)$ 三阶校正算法**。

### 30 秒速览：核心能力、原创突破与坦诚边界

- **开箱即用的 5 类场景与标准格式**：Markowitz SOCP 与有效前沿扫描、无人机实时 MPC（QP）、**控制系统连续时间 Lyapunov 稳定性 LMI（SDP + 失稳 Farkas 证明）**、图 Max-Cut SDP、Cobb-Douglas 广义幂锥分配；内置零依赖 `.mps`/`.qps`/`.dat-s`/JSON 解析器与 1,000 步变参数稳定性验证。
- **任意维 `GenPowerCone` 算法突破与 50 位独立高精度审计（[`GENPOW_ALGORITHM.md`](./GENPOW_ALGORITHM.md)）**：完整公开闭式推导并通过 **100 点 50 位十进制独立稠密 Oracle 审计**（`100/100` $H_{\text{PD}} \succ 0$，内点/偏斜/极端尺度误差 `10^-16..10^-11`）：
  - **4 项真实数据应用对比**：**`4/4` `STRICT_PASS` 且 `4/4` `DIMACS ≤ 1e-8`**，而上游 Rust 默认仅 **`1/4`**、BestFixed 仅 **`2/4`**（50 部门 BEA 生产分配与 40 维结构几何规划均由 Rust `FAIL` 转为 `10^-9` 级严格认证）；
  - **时间戳预注册盲测 100（`0b8d623` → `seed=20270601`，`d2 ∩ 开发集 = ∅`，Linux CI 自动 Rust 对照）**：90 题有界达成 **`88/90 (97.8%)` `BOTH_1E6`**（**`82/90` 满足严格 `DIMACS ≤ 1e-8`**）+ 10 题不可行 `8/10` 严格 `PRIMAL_RAY`（另 2 题获认证 `DUAL_RAY`，严格总计 `96/100`），显著超越同源码仅归一化 `51/90`（$p=1.46\times 10^{-11}$）与单线程 1× Rust `BestFixed 59/90`（`53/90` @ `1e-8`，`+32.2 pp`，双方 `0` panic，$p=2.98\times 10^{-8}$；`79.3%` 净增益集中于偏斜权重与多锥耦合）；
  - **500 题因果消融**：相对原始 `A` 通过率 **`85.0% → 98.2% (+13.2 pp)`**（耗时 `-41.6%`），相对 `B`/`C` **`86.2% → 98.2% (+12.0 pp)`**（耗时 `-32.3%` / `-29.7%`）。
- **零 FFI 离线 Wasm（`441.3 KB` raw · `179.2 KB` gz · `144.4 KB` Br，`moonc v1.0.0-rc3` 编译）与单命令评委审计**：零 C/Fortran BLAS 工具链即可在浏览器离线求解全 7 锥 + SDP + Lyapunov LMI，并支持通过 **`python3 scripts/judge_audit.py --file <任意文件>`** 离线检验任意陌生文件或篡改证书。
- **60 份真实标准库与坦诚边界（[`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md)、[`LIMITATIONS.md`](./LIMITATIONS.md)）**：48 核心题 **`42/48` `KKT_PASS`**（LP/QP `32/32` 全 `BOTH_PASS`，SDPLIB `10/16` `KKT` / **`5/16` `BOTH_PASS`**；冷 `1.36×` / 暖 `1.30×`）对比 Rust Best-of-Cfg `44/48` + 12 高难题 `9/12` `PASS`；加固校验器通过 **`0/196` 假 PASS + `33/33` 变形等价测试**（封堵多坐标冗余行 Farkas 污染与跨坐标尺度遮蔽）。单线程纯 MoonBit 在稠密/高树宽 SDP 上慢于链接原生 BLAS/LAPACK + 超节点 `faer` 的 Rust（`2.28×–3.85×`；`arch0` 上 Rust `qdldl` 亦超 30 s，Rust 凭 `faer` 在 `9.75 s` 通过；弦分解后单块 `dim > 256` 触发 `SIZE_GUARD`）。

[**打开在线浏览器工作台 →**](https://zhangjie520.github.io/clarabel/demo/) · [**模块架构设计**](./ARCHITECTURE.md) · [**GenPow 完整推导与 50 位审计**](./GENPOW_ALGORITHM.md) · [**开发复盘与 AI 协作透明说明**](./RETROSPECTIVE.md)

[![clarabel.mbt 纯 Wasm GenPowerCone Reversal Lab、浏览器求解 SDPLIB control1 与无人机 MPC Farkas 熔断](./docs/demo/demo_preview.gif)](https://zhangjie520.github.io/clarabel/demo/)

### 极速上手与单命令离线审计（`moonc >= 1.0.0-rc3`）

```bash
moon add zhangjie520/clarabel
# 单命令离线 Wasm 求解并输出 KKT_1E6 / DIMACS_1E8 / COMPONENTWISE / STRICT_PASS 逐行定位
python3 scripts/judge_audit.py --file examples/genpow_reversals/gp500_112_high_dim1_dim2_illcond.json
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

**完整文档导航**：[**时间戳预注册盲测 100**](./PREREGISTRATION_BLIND_100.md) · [**60 题真实第三方基准**](./THIRD_PARTY_BENCHMARKS.md) · [**GenPow 消融与 Fuzz 审计**](./FUZZ_VERIFICATION.md) · [**认证规范 (`v0.11.1`)**](./CERT_DEFINITION.md) · [**Wasm 4 列对照与多后端基准**](./BENCHMARKS.md) · [**66 题合成压力套件**](./INDUSTRIAL_BENCHMARKS.md) · [**版本演进日志**](./CHANGELOG.md) · [**发包清单**](./RELEASE_CHECKLIST.md)

---

## 核心验证总览（`v0.11.1`）

通过 **`moonc v1.0.0-rc3` 3 操作系统 × 4 后端（debug + `--release`）= 12/12 CI 全绿** + Linux CI 自动 Rust 对照 Artifact，**`137 / 137` 测试全过**（含编译运行的 `README.mbt.md` doctest 与 1,000 步变参数 `ParametricSolver` 稳定性测试），**行覆盖率 `91.7%`（核心库 `93.1%`）**，求解核心严格冻结于 `6b54c32`，全量对比强制单线程：

| 验证套件 | 规模与校验方式 | `clarabel.mbt v0.11.1` | 上游 Rust `Clarabel.rs v0.11.1` | 详细报告 |
| :--- | :--- | :---: | :---: | :--- |
| **4 项真实数据 `GenPow` 应用** | 50 部门 BEA / 40 维 GP / 60 资产 CRRA / 组 $L_{1.15}$ | **`4/4` `STRICT_PASS`（`4/4` `1e-8`）** | `1/4` 默认 · `2/4` BestFixed | [`GENPOW_ALGORITHM.md`](./GENPOW_ALGORITHM.md) |
| **时间戳预注册盲测 `GenPow` (100)** | 先推 `0b8d623` 后执行 `seed=20270601`，`d2 ∩ dev = ∅` | **`88/90` `BOTH_1E6`（`82/90` `1e-8`）** + `8/10` 严格 `PRIMAL_RAY` (`96/100`) | `52/90` 默认 · **`59/90`** BestFixed (`53/90` `1e-8`, $p=2.98\times 10^{-8}$) | [`PREREGISTRATION_BLIND_100.md`](./PREREGISTRATION_BLIND_100.md) |
| **500 题 5 组同源码因果消融** | `A→B→C→D→E` + 100 点 50 位独立稠密审计 | **`491/500`（`+13.2 pp` vs `A`, `+12.0 pp` vs `B`/`C`, `-41.6%` ms）** | `425/500` 默认 (`19` panic) · **`447/500`** 单一最优 | [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) |
| **48 题核心真实标准库** | 16 Netlib + 16 MM QP + 16 SDPLIB（冷 `n=5` / 暖 `n=20`） | **`42/48` `KKT`**（LP/QP `32/32` `BOTH`、SDP `5/16` `BOTH`，冷 `1.36×` / 暖 `1.30×`） | `40/48` 默认 · **`44/48`** Best-of-Cfg | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **12 题高难大文件压力** *(30 s 限时)* | `pilot87`、`AUG2D`、`theta1`、`maxG11`、`arch0`、`theta6`、`maxG51` | **`9/12` `PASS`** · `1` `TIMEOUT`（`arch0`*） · `2` `SIZE_GUARD` | `10/12` `PASS`（`faer`） · `2` `TIMEOUT` | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **加固校验器与全 7 锥 Fuzz** | `196` 伪证书攻击 + `33` 变形测试 + `3,000` 差分 + `10,002` 畸形 | **`0/196` 假 `PASS`** · `33/33` 变形 · `2,998/3,000` · `0` 崩溃 | 多坐标 Farkas + 逐行后向误差 + 50 位算子审计 | [`CERT_DEFINITION.md`](./CERT_DEFINITION.md) |

---

## 开源协议与致谢

- **License**: [Apache-2.0](./LICENSE)
- **上游归属**：纯 MoonBit 移植自牛津大学 [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs)（`v0.11.1`，Apache-2.0），详见 [`NOTICE`](./NOTICE)。
