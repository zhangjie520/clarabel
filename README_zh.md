# clarabel.mbt

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel%200.13.0-1d4ed8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)
[![Formal Proofs](https://img.shields.io/badge/moon%20prove-15%2F15%20Z3%20proved-047857.svg)](./verified/invariants.mbt)

[**English README**](./README.mbt.md) | **中文文档** · [**▶ 打开浏览器离线求解 →**](https://zhangjie520.github.io/clarabel/demo/) · [**3 分钟评审导览**](./docs/JUDGING.md)

**只需 `162.9 KB` Brotli（`590.6 KB` 原始）`wasm-gc` WebAssembly，就能在浏览器离线运行完整的七锥凸优化求解器。** `clarabel.mbt`（`v0.13.0`，Apache-2.0）基于牛津大学 [`Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs) 以 100% 纯 MoonBit、零 FFI 实现，一套源码覆盖 `wasm`、`wasm-gc`、`js` 与 `native`，完整内置七类凸锥（**零锥 · 非负锥 · 二阶锥 · 指数锥 · 幂锥 · 广义幂锥 · 半定锥 PSD**，覆盖 LP / QP / SOCP / Exp / Power / GenPower / SDP）。

**预注册广义幂锥盲测：`88 / 90` vs `59 / 90`（配对独占通过 `30 : 1`）。** 在 Linux x86_64 CI 自动对照中，我们的原对偶缩放与 $O(d)$ 三阶校正将 90 道有界盲测题的通过率从上游 Rust 最佳固定配置的 `65.6%` 提升至 **`97.8%`**（$p = 2.98\times 10^{-8}$，零崩溃）——背后是 500 题同源消融中的反直觉发现：单独加入三阶校正通过数从 `393` 跌至 `135`，与 Rank-(3,3) 原对偶缩放配对后跃升至 **`491 / 500`**（`+318` 二阶交互）。

**直接绕开 `116.88 GiB` 显式矩阵——`theta2` 快 `50×`，`6 / 6` 大型混合锥 `PSD(300..512)` 处上游 Rust 全部 OOM。** 纯 MoonBit 无矩阵 FKN Dual-Schur 引擎将存储复杂度从 $O(d^4)$ 降至 $O(n^2+d^2)$：在 `500×500` `mcp500-1` 上单线程原生 `3.10 s`（Mac）/ `4.10 s`（Linux）收敛至 `2.94e-9`；在 `theta2` 上比上游 Rust 默认与 `chordal=false` 均快 **`50.8×`（Mac，`290.3 ms` vs `14.74 s`/`14.80 s`）** 与 **`49.8×`（Linux，`376.7 ms` vs `18.75 s`/`18.84 s`）**；在 6 道混合锥 `PSD(300..512)+Zero/SOC` 上 Mac `6/6`、Linux `5/6` 达到 `CERT_1E8`（Rust 在 5 GiB 限制下 `6/6` `OOM_OR_ABORT`）。代价透明说明：48 题核心集单线程几何平均耗时为 Rust 的 **`1.07×` 冷 / `1.13×` 暖（Mac）** 与 **`1.18×` 冷 / `1.22×` 暖（Linux）**，其中 **SDPLIB 1.2 整体快于 Rust（`0.82×` Mac / `0.93×` Linux）**。

[**▶ 浏览器离线工作台**](https://zhangjie520.github.io/clarabel/demo/) · [**3 分钟评审导览**](./docs/JUDGING.md) · [**开发实战与技术长文**](./docs/community_showcase_draft.md) · [**Linux & Wasm-GC 原始数据**](./benchmarks/v100_linux_wasm/)

[![clarabel.mbt 离线 WebAssembly 工作台：Lyapunov LMI 相图向量场、GenPowerCone 消融反转、无人机 MPC Farkas 熔断与真实 SDPLIB 求解](./docs/demo/demo_preview.gif)](https://zhangjie520.github.io/clarabel/demo/)

---

### 15 秒零依赖一键复验（无需 `pip` / `npm`）

一条命令复验原生 `--release` CLI、`GenPowerCone` 反转（上游 Rust panic）、混合锥 `PSD(260)+Zero+SOC` `CERT_1E8`、全七锥 $M=2^{24}$ Farkas 反例拦截、`15 / 15` `moon prove` Z3 形式化证明及浏览器 Wasm E2E（输出 [`docs/release-verification.json`](./docs/release-verification.json)）：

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

在代码冻结后执行的 **90 道预注册有界盲测**（`seed = 20270601`，$d_2 \cap \text{dev} = \emptyset$，[`linux_x86_64_blind100.json`](./benchmarks/v100_linux_wasm/linux_x86_64_blind100.json)）上：Linux CI **`88 / 90`** vs Rust 默认 `55 / 90`、Rust 最佳固定 `59 / 90`（配对独占 **`30 : 1`**，$p = 2.98\times 10^{-8}$）、Rust 四配置逐题择优 `68 / 90`；Mac 上 **`87 / 90`** vs Rust 最佳固定 `61 / 90`（`27 : 1`）。详见 [`GENPOW_ALGORITHM.md`](./docs/reports/GENPOW_ALGORITHM.md) 与 [`PREREGISTRATION_BLIND_100.md`](./docs/reports/PREREGISTRATION_BLIND_100.md)。

---

### 核心突破二｜`116.88 GiB` 的显式矩阵，直接不建（[`SCHUR_SDP_ALGORITHM.md`](./docs/reports/SCHUR_SDP_ALGORITHM.md)）

| 真实大尺度 / 混合锥 SDP（单线程原生） | `clarabel.mbt v0.13.0`（Mac / Linux x86_64） | Rust `Clarabel.rs v0.11.1`（Mac / Linux x86_64） | 关键结果 |
| :--- | :--- | :--- | :--- |
| **`theta2`**（`100×100` 未见集） | **`290.3 ms` / `376.7 ms`** · `CERT_1E8` | `14.74 s` / `18.75 s`（`chordal=false`: `14.80 s`/`18.84 s`） | **快 `50.8×` / `49.8×`**，DIMACS 紧 `198×` |
| **`arch0`**（`161×161` 压力集） | **`1.87 s` / `2.57 s`** · `CERT_1E8` | `5.03 s` / `7.35 s`（`faer`） | **快 `2.69×` / `2.86×`**，残差紧 `40×` |
| **`gpp124-1`**（`124×124` 未见集） | **`775.7 ms` / `1.05 s`** · `STRICT_1E6` | 默认与 `chordal=false` 均 `TIMEOUT`（`30 s`） | 稳定求解上游超时题 |
| **`mcp500-1`**（`500×500`，显式需 `116.88 GiB`） | **`3.10 s` / `4.10 s`** · `CERT_1E8`（`2.94e-9`） | `1.01 s` / `1.55 s`（`chordal=false`: `ERROR`） | 零 FFI 绕开 `116.88 GiB` 显式矩阵 |
| **混合锥 `PSD(300..512) + Zero/SOC`**（6 题） | **Mac `6/6` · Linux `5/6` `CERT_1E8`**（`0` 超时违约） | Linux 5 GiB 限制下 **`6/6` `OOM_OR_ABORT`** | 支持混合锥大型无矩阵 Dual-Schur |

---

### 78 份第三方工业标准文件 · 跨平台实测与五轮验证器攻防

全部 78 份未改动文件由零 MoonBit 依赖的独立 Python 校验器复核（**`0 / 174` 硬限时超跑**，Mac 与 Linux x86_64 精度完全一致）：

| 78 份第三方标准文件（48 核心 + 12 压力 + 18 未见） | `clarabel.mbt v0.13.0` | Rust 默认 (`v0.11.1`) | Rust 逐题择优（Mac / Linux） |
| :--- | ---: | ---: | ---: |
| `KKT_1E6`（Clarabel 归一化 KKT ≤ 1e-6） | **72 / 78** | 67 / 78 | 70 / 69 |
| `BOTH_1E6`（KKT + DIMACS 双重验证 ≤ 1e-6） | **66 / 78** | 60 / 78 | 61 / 62 |
| `STRICT_1E6`（叠加逐分量后向误差 η ≤ 1e-6） | **62 / 78** | 56 / 78 | 57 / 58 |
| `CERT_1E8`（`STRICT_1E6 ∧ DIMACS ≤ 1e-8`） | **42 / 78**（`DIMACS≤1e-8`: `43`） | 37 / 78（`DIMACS≤1e-8`: `38`） | 37 / 37 |

- **实测浏览器 WebAssembly 运行指标**：`wasm-gc` **`590.6 KB` 原始 / `208.8 KB` gzip / `162.9 KB` Brotli**（冷启动 `1.16 ms` Mac / `3.48 ms` Linux，V8 堆 `9.2–12.9 MB`），在浏览器内实测 `gp500_122` **`1.55 ms`**（Rust 原生 panic）、89 变量无人机 MPC **`0.72 ms`**、12 点投资组合有效前沿 **`1.13 ms`**、100×100 弦分解 SDP **`7.06 ms`**；线内存 `docs/demo/clarabel_demo.wasm` 为 `610.7 KB` 原始（`186.7 KB` Brotli）。
- **把自家验证器打穿五次 + Z3 形式化证明**：针对冗余行污染（反例 A）、跨坐标遮蔽（反例 B）、同块投影裕度归零（反例 C）、$A$ 加权抵消（反例 D）与大尺度 $M=2^{24}$ SOC/PSD 投影平稳性漏洞（反例 E）完成全七锥加固，达到 **`0 / 235` 对抗误判** + **`37 / 37` 变形/拆锥不变性通过**；并在 [`verified/invariants.mbt`](./verified/invariants.mbt) 通过 **`moon prove verified` 证明 15 / 15 项核心安全契约（Z3 SMT）**。

---

### 安装、边界与文档导航（`moonc >= 1.0.0-rc3`）

```bash
moon add zhangjie520/clarabel   # mooncakes.io 发布版本 0.13.0（匹配 1.0 GA 前注册表规范）
moon run --target native --release cmd/judge_bench -- --input path/to/files --tol 1e-8 --time-limit 30 --json out.json
```

- **单线程测试与边界（[`LIMITATIONS.md`](./docs/reports/LIMITATIONS.md)）**：`142 / 142` 跨 4 后端测试 + `143 / 143` 原生测试零警告全绿。高填充稀疏 LP（`pilot87` 从 `19.77 s` 优化至 `4.41 s` Mac / `6.09 s` Linux，对比 Rust `faer` `1.88 s` / `4.13 s`）及低树宽 `faer` SDP 仍慢于 Rust；仅支持连续凸规划（不含 MILP/MIQP）。
- **完整报告索引（`docs/reports/`）**：[**3 分钟评审导览**](./docs/JUDGING.md) · [**开发实战长文**](./docs/community_showcase_draft.md) · [**模块架构**](./docs/reports/ARCHITECTURE.md) · [**Dual-Schur SDP**](./docs/reports/SCHUR_SDP_ALGORITHM.md) · [**GenPow 推导与 50 位审计**](./docs/reports/GENPOW_ALGORITHM.md) · [**78 题真实基准**](./docs/reports/THIRD_PARTY_BENCHMARKS.md) · [**预注册未见 18**](./docs/reports/PREREGISTRATION_UNSEEN_18.md) · [**预注册盲测 100**](./docs/reports/PREREGISTRATION_BLIND_100.md) · [**消融与 Fuzz**](./docs/reports/FUZZ_VERIFICATION.md) · [**认证规范**](./docs/reports/CERT_DEFINITION.md) · [**Wasm 实测**](./docs/reports/BENCHMARKS.md) · [**已知边界**](./docs/reports/LIMITATIONS.md) · [**复盘与 AI 协作说明**](./docs/reports/RETROSPECTIVE.md) · [**版本日志**](./CHANGELOG.md) · [**Apache-2.0**](./LICENSE) / [**NOTICE**](./NOTICE)。
