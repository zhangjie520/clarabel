# clarabel.mbt

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel%200.13.0-1d4ed8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)
[![Discrete Safety Contracts](https://img.shields.io/badge/moon%20prove-15%2F15%20Discrete%20Safety%20Contracts%20(Z3)-047857.svg)](./verified/invariants.mbt)

[**English README**](./README.mbt.md) | **中文文档** · [**▶ 打开浏览器离线求解 →**](https://zhangjie520.github.io/clarabel/demo/) · [**3 分钟评审导览**](./docs/JUDGING.md)

**`162.9 KB` Brotli `wasm-gc` WebAssembly 装下完整七锥凸优化求解器——100% 纯 MoonBit、零 FFI。**

| **`162.9 KB`** `wasm-gc` Brotli | **`88 / 90` vs `59 / 90`** 盲测 100 | **`~50×` 加速** `theta2` |
| :--- | :--- | :--- |
| 全七锥 + SDP + 标准解析器离线运行（`wasm-gc` 原始 `590.6 KB`；浏览器工作台加载线内存 `186.7 KB` Br / `610.7 KB` 原始） | 预注册广义幂锥 Linux CI 盲测（对比 Rust 最佳固定配置配对独占 `30 : 1`，$p = 2.98\times 10^{-8}$，零 panic） | 无矩阵 Dual-Schur SDP：Mac `290.3 ms` / Linux `376.7 ms` 对比 Rust `14.74 s` / `18.75 s`（DIMACS 紧 `198×`） |

- **零 FFI 四端交付**：单份纯 MoonBit 源码（`v0.13.0`，Apache-2.0）编译至 `wasm`、`wasm-gc`、`js` 与 `native`，无需任何 C/Fortran 工具链即可在浏览器离线求解 LP / QP / SOCP / Exp / Power / GenPower / SDP。
- **广义幂锥算法突破**：将 Rank-(3,3) 原对偶缩放与 $O(d)$ 三阶校正配对，把单加三阶校正的 `-258` 退化反转为 **`+318` 二阶交互**（500 题消融 `393 → 135 → 491 / 500`；Linux 预注册盲测 `88 / 90` vs `59 / 90`）。
- **绕开理论 $O(d^4)$ `116.88 GiB` 显式 Kronecker 矩阵**：纯 MoonBit 无矩阵 Dual-Schur 引擎 `3.10 s`（Mac）/ `4.10 s`（Linux）收敛 `500×500` `mcp500-1`，并在 6 道混合锥 `PSD(300..512) + Zero/SOC` 上实现 **Linux x86_64 同平台 `5 / 6` `CERT_1E8`**（5 GiB 上限、`0` 超时违约，上游 Rust 全部 **`6 / 6` `OOM_OR_ABORT (SIGABRT)`**）及 **Apple Silicon `6 / 6` `CERT_1E8`**。

[**▶ 浏览器离线工作台**](https://zhangjie520.github.io/clarabel/demo/) · [**3 分钟评审导览**](./docs/JUDGING.md) · [**开发实战与技术长文**](./docs/community_showcase_draft.md) · [**原始 JSON 收据**](./benchmarks/v100_linux_wasm/)

[![clarabel.mbt 离线 WebAssembly 工作台：Lyapunov LMI 相图向量场、GenPowerCone 消融反转、无人机 MPC Farkas 熔断与真实 SDPLIB 求解](./docs/demo/demo_preview.gif)](https://zhangjie520.github.io/clarabel/demo/)

---

### 15 秒一键复验（无需 `pip` / `npm`）

仅需 Python 3 标准库 + MoonBit 工具链（`moonc >= 1.0.0-rc3`；可选 `z3` / `node`），一条命令复验原生 `--release` CLI、`gp500_122` 反转、混合锥 `PSD(260)+Zero+SOC` `CERT_1E8`、全七锥 $M=2^{24}$ Farkas 反例拦截、`15 / 15` Z3 离散安全契约证明及浏览器 Wasm E2E（输出 [`docs/release-verification.json`](./docs/release-verification.json)）：

```bash
python3 scripts/quickstart_verify.py
```

---

### 核心突破一｜单独加三阶校正从 `393` 跌到 `135`，配原对偶缩放跃升至 `491 / 500`

```text
500 道困难广义幂锥问题 · 同一求解器消融（BOTH_1E6）
  归一化基线              ████████████████░░░░  393 / 500  (78.6%)
  + 仅三阶校正（无原对偶） █████░░░░░░░░░░░░░░░  135 / 500  (27.0%)  <- 单加反退化
  + Rank-(3,3) 原对偶缩放 █████████████████░░░  431 / 500  (86.2%)
  + 原对偶缩放 + 三阶校正  ████████████████████  491 / 500  (98.2%)  <- +318 二阶交互
```

在代码冻结后执行的 **预注册盲测 100**（`seed = 20270601`，$d_2 \cap \text{dev} = \emptyset$，[`linux_x86_64_blind100.json`](./benchmarks/v100_linux_wasm/linux_x86_64_blind100.json)）上：
- **90 道有界题**：Linux CI **`88 / 90`**（`83 / 90` 达 `DIMACS ≤ 1e-8`，`0` panic）vs Rust 默认 `55 / 90`、Rust 最佳固定 `59 / 90`（`1` panic，配对独占 **`30 : 1`**，$p = 2.98\times 10^{-8}$）、Rust 四配置逐题择优 `68 / 90`；Mac 上 **`87 / 90`** vs Rust 最佳固定 `61 / 90`（`27 : 1`）。
- **10 道解析不可行题（补齐 100 题全分母）**：`8 / 10` 通过严格 `PRIMAL_RAY_PASS`，另 `2 / 10`（`b5_analyt_infeas_01/02`，同时原/对偶不可行）在 MoonBit 与 Rust BestFixed 中均通过独立认证的 `DUAL_RAY_PASS`。详见 [`GENPOW_ALGORITHM.md`](./docs/reports/GENPOW_ALGORITHM.md) 与 [`PREREGISTRATION_BLIND_100.md`](./docs/reports/PREREGISTRATION_BLIND_100.md)。

---

### 核心突破二｜绕开理论 `116.88 GiB` 显式 Kronecker 矩阵（[`SCHUR_SDP_ALGORITHM.md`](./docs/reports/SCHUR_SDP_ALGORITHM.md)）

| 真实大尺度 / 混合锥 SDP（单线程原生） | `clarabel.mbt v0.13.0`（Mac / Linux x86_64） | Rust `Clarabel.rs v0.11.1`（Mac / Linux x86_64） | 关键结果 |
| :--- | :--- | :--- | :--- |
| **`theta2`**（`100×100` 未见集） | **`290.3 ms` / `376.7 ms`** · `CERT_1E8`（`4.56e-10`） | `14.74 s` / `18.75 s`（`chordal=false`: `14.80 s`/`18.84 s`，`9.04e-8`） | **快 `50.8×` / `49.8×`**，DIMACS 紧 `198×`（`4.56e-10` vs `9.04e-8`） |
| **`arch0`**（`161×161` 压力集） | **`1.87 s` / `2.57 s`** · `CERT_1E8`（`2.55e-9`） | `5.03 s` / `7.35 s`（`faer`，`1.02e-7`） | **快 `2.69×` / `2.86×`**，残差紧 `40×`（`2.55e-9` vs `1.02e-7`） |
| **`gpp124-1`**（`124×124` 未见集） | **`775.7 ms` / `1.05 s`** · `STRICT_1E6`（`3.28e-7`） | 默认与 `chordal=false` 均 `TIMEOUT`（`30 s`） | 稳定求解上游超时题 |
| **`mcp500-1`**（`500×500`，理论显式需 `116.88 GiB`） | **`3.10 s` / `4.10 s`** · `CERT_1E8`（`2.94e-9`） | `1.01 s` / `1.55 s`（`1.18e-8`；`chordal=false`: `ERROR`） | 零 FFI，DIMACS 紧 `4×`（`2.94e-9` vs `1.18e-8`），无 $O(d^4)$ 显式矩阵 |
| **混合锥 `PSD(300..512) + Zero/SOC`**（6 题，Linux 5 GiB 上限） | **Linux `5 / 6` `CERT_1E8`**（`0` 超时违约）· **Mac `6 / 6` `CERT_1E8`**（`/usr/bin/time -l` 实测峰值 RSS：`d=300` **`40.3–40.5 MiB`**，`d=512` **`112.2–112.3 MiB`**） | **Linux `6 / 6` `OOM_OR_ABORT (SIGABRT)`** *（参见 Linux Hard 12 分配失败日志：`theta6` `16.3 GB`、`maxG51` `32.3 GB`）* | 同平台 Linux：`5 / 6` 认证通过 vs Rust `6 / 6` 内存溢出终止；`d = 512` 实测仅占 `112 MiB` 峰值内存 |

---

### 78 份第三方标准文件 · 跨平台速度与安全验证

覆盖全部七类凸锥（**零锥 · 非负锥 · 二阶锥 · 指数锥 · 幂锥 · 广义幂锥 · 半定锥 PSD**），78 份未改动文件由零 MoonBit 依赖的独立 Python 校验器在 Mac 与 Linux x86_64 CI（Run `52980772781`）复核，**`0 / 174` 硬限时超跑**：

| 78 份第三方标准文件（48 核心 + 12 压力 + 18 未见） | `clarabel.mbt v0.13.0` | Rust 默认 (`v0.11.1`) | Rust 逐题择优 |
| :--- | ---: | ---: | ---: |
| `KKT_1E6`（Clarabel 归一化 KKT ≤ 1e-6） | **72 / 78** | 67 / 78 | Mac `70 / 78` · Linux `69 / 78` |
| `BOTH_1E6`（KKT + DIMACS 双重验证 ≤ 1e-6） | **66 / 78** | 60 / 78 | Mac `61 / 78` · Linux `62 / 78` |
| `STRICT_1E6`（叠加逐分量后向误差 η ≤ 1e-6） | **62 / 78** | 56 / 78 | Mac `57 / 78` · Linux `58 / 78` |
| `CERT_1E8`（`STRICT_1E6 ∧ DIMACS ≤ 1e-8`） | **42 / 78**（`DIMACS≤1e-8`: `43`） | 37 / 78（`DIMACS≤1e-8`: `38`） | Mac `37 / 78` · Linux `37 / 78` |

- **单线程原生速度（48 题核心集几何平均）**：整体比 Rust 慢 `7%` 冷 / `13%` 暖（Mac `1.07×` / `1.13×`）与慢 `18%` 冷 / `22%` 暖（Linux `1.18×` / `1.22×`），但在 **SDPLIB 1.2 上整体快于 Rust（Mac `0.82×` 冷 / `0.87×` 暖；Linux `0.93×` 冷）**；`pilot87` 经超节点尾展开加速 `4.5×` 至 `4.41 s`（Mac）/ `6.09 s`（Linux）。
- **实测 WebAssembly 运行指标**：`wasm-gc` 为 **`590.6 KB` 原始 / `208.8 KB` gzip / `162.9 KB` Brotli**（冷启 `1.16 / 3.48 ms`，V8 堆 `9.2 / 12.9 MB`，`gp500_122` `1.55 ms`、无人机 MPC `0.72 ms`、12 点投资组合 `1.13 ms`、100×100 弦分解 SDP `7.06 ms`）；浏览器工作台加载的线内存 `docs/demo/clarabel_demo.wasm` 为 `610.7 KB` 原始（`238.4 KB` gz / `186.7 KB` Brotli）。
- **五轮验证器攻防与 Z3 离散安全契约**：针对冗余行（A）、跨坐标遮蔽（B）、拆锥投影裕度归零（C）、$A$ 加权抵消（D）与 $M=2^{24}$ SOC/PSD 投影平稳性漏洞（E）完成全七锥加固，达成 **`235 / 235` 伪造证书全拦截（`0` 误判、`0` `UNVERIFIED`）+ `37 / 37` 有效变形/拆锥不变性全通过**，且 78 份真实文件仅 `0` 例通用 `UNVERIFIED`（[`CERT_DEFINITION.md`](./docs/reports/CERT_DEFINITION.md)）；并在 [`verified/invariants.mbt`](./verified/invariants.mbt) 用 **`moon prove verified`（Z3 SMT）机械证明 15 / 15 项离散安全契约（索引与内存预算参考模型）**。

---

### 安装、边界与文档导航（`moonc >= 1.0.0-rc3`）

```bash
moon add zhangjie520/clarabel   # mooncakes.io 发布版本 0.13.0（匹配 1.0 GA 前注册表规范）
moon run --target native --release cmd/judge_bench -- --input path/to/files --tol 1e-8 --time-limit 30 --json out.json
```

- **测试与边界（[`LIMITATIONS.md`](./docs/reports/LIMITATIONS.md)）**：`142 / 142` 跨 4 后端测试 + `143 / 143` 原生测试零警告全绿。高填充稀疏 LP（`pilot87` 对比 Rust `faer` `1.88 s` / `4.13 s`）及低树宽 `faer` SDP 仍慢于 Rust；仅支持连续凸规划（不含 MILP/MIQP）。
- **文档与报告分组**：
  - **评审与长文**：[**3 分钟评审导览**](./docs/JUDGING.md) · [**开发实战长文**](./docs/community_showcase_draft.md) · [**版本日志**](./CHANGELOG.md)
  - **算法与架构**：[**模块架构**](./docs/reports/ARCHITECTURE.md) · [**Dual-Schur SDP**](./docs/reports/SCHUR_SDP_ALGORITHM.md) · [**GenPow 推导与 50 位审计**](./docs/reports/GENPOW_ALGORITHM.md)
  - **基准与预注册**：[**78 题真实基准**](./docs/reports/THIRD_PARTY_BENCHMARKS.md) · [**预注册未见 18**](./docs/reports/PREREGISTRATION_UNSEEN_18.md) · [**预注册盲测 100**](./docs/reports/PREREGISTRATION_BLIND_100.md) · [**Wasm 实测**](./docs/reports/BENCHMARKS.md)
  - **验证、边界与致谢**：[**认证规范**](./docs/reports/CERT_DEFINITION.md) · [**消融与 Fuzz**](./docs/reports/FUZZ_VERIFICATION.md) · [**已知边界**](./docs/reports/LIMITATIONS.md) · [**复盘与 AI 协作**](./docs/reports/RETROSPECTIVE.md) · [**Apache-2.0**](./LICENSE) / [**NOTICE**](./NOTICE)（基于牛津大学 [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs) `v0.11.1` 纯 MoonBit 移植与算法扩展）。
