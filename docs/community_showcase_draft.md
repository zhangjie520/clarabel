# 162.9 KB 纯 MoonBit `wasm-gc` 装下完整七锥凸优化求解器：`clarabel.mbt v0.13.0` 的算法与工程实践

> **项目仓库**：[github.com/zhangjie520/clarabel](https://github.com/zhangjie520/clarabel) · **Mooncakes 包**：`zhangjie520/clarabel@0.13.0` · **在线离线工作台**：[zhangjie520.github.io/clarabel/demo/](https://zhangjie520.github.io/clarabel/demo/) · **3 分钟评审导览**：[`docs/JUDGING.md`](./JUDGING.md)

如果你试过把一个支持半定规划（SDP）的现代凸优化求解器搬进浏览器，大概率会撞上一堵厚墙：主流科学计算栈（C/Fortran 的 LAPACK/BLAS、SuiteSparse）和上游 Rust `Clarabel.rs` 的 `--features sdp` 都绕不开外部 C/Fortran 工具链，在 `wasm32-unknown-unknown` 上直接止步于 `lapack-sys` 编译失败。

而用 **100% 纯 MoonBit、零 FFI** 写完整个内核之后，事情发生了变化——**同一份代码同时编译到 `wasm`、`wasm-gc`、`js` 与 `native` 四个后端**，完整覆盖七类凸锥（**零锥 · 非负锥 · 二阶锥 · 指数锥 · 幂锥 · 广义幂锥 · 半定锥 PSD**），`wasm-gc` 产物体积仅 **`590.6 KB` 原始 / `208.8 KB` gzip / `162.9 KB` Brotli**（冷启动 `1.16 ms` Mac / `3.48 ms` Linux，V8 峰值堆 `9.2–12.9 MB`；浏览器工作台加载的线内存 `docs/demo/clarabel_demo.wasm` 为 `610.7 KB` 原始 / `186.7 KB` Brotli），完全离线运行，不需要服务端、不需要 Python、不需要 C/Fortran 交叉编译。

这篇文章分享我们在构建 `clarabel.mbt v0.13.0` 过程中最有价值的四个实战故事：**为什么 MoonBit 特别适合写纯 Wasm 数值计算**、**两项超越上游的实证数值算法扩展**、**我们把自家验证器打穿五次的红队复盘**，以及**浏览器里的离线科学工作台**。

---

## 一、为什么选择 MoonBit 做零 FFI 七锥优化器？

内点法（Interior-Point Method）求解器的核心压力集中在三块：稀疏矩阵符号分析与数值分解（AMD + 超节点尾展开 QDLDL）、稠密谱分解与奇异值分解（Householder/QL、Golub-Kahan SVD、分块 Cholesky），以及非对称锥的障函数与低秩线性求解。

MoonBit 在这里给出了非常独特的组合优势：

1. **一套源码四端交付，`wasm-gc` 极速冷启**：求解器连带 `.mps` / `.qps` / `.dat-s` / JSON 零依赖解析器与独立 KKT 证书验证器（`diagnostics.mbt`）编译为 `wasm-gc` 仅 `162.9 KB` Brotli，实测 12 类基准中 `gp500_122` 仅 `1.55 ms`（上游 Rust 原生 panic）、89 变量无人机 MPC `0.72 ms`、12 点投资组合有效前沿 `1.13 ms`、100×100 弦分解 SDP `7.06 ms`。
2. **值语义 + 扁平 `FixedArray[Double]` 缓存友好**：在 `qdldl.mbt`、`dense.mbt` 和 `schur_kkt.mbt` 中采用平铺一维数组与展开循环后，48 题核心真实工业标准集上，单线程原生 SDPLIB 1.2 几何平均耗时已经**快于上游 Rust**（Mac **`0.82×`**、Linux x86_64 **`0.93×`**）；48 题整体几何平均仅 `1.07×` 冷（Mac）/ `1.18×` 冷（Linux）。
3. **MoonBit 1.0 原生形式化验证（`moon prove`）**：我们在 [`verified/invariants.mbt`](../verified/invariants.mbt) 中用 Z3 SMT 机械证明了 **15 / 15 项核心离散安全契约**（对称三角 `svec` 索引边界与单射性、`Int64` Dual-Schur 内存预算无溢出、CSC 列切片边界、L1 分块循环严格前向推进），直接纳入 CI 与 15 秒快速复验脚本。

---

## 二、三个硬核工程实战故事

### 实战 1：为什么单独加三阶校正反而让通过数从 `393` 跌到 `135`？

广义幂锥 $\mathcal{K}_{\alpha} = \{(u, w) \in \mathbb{R}_+^{d_1} \times \mathbb{R}^{d_2} : \prod_i u_i^{\alpha_i} \ge \|w\|_2\}$ 广泛用于 Cobb-Douglas 生产函数、分组 $L_p$ 回归和 CRRA 效用投资组合。当指数权重高度偏斜（$\alpha_{\min} \sim 10^{-4}$）或多锥耦合时，经典对偶缩放容易停滞甚至溢出 panic。

我们在 500 道困难广义幂锥问题上做了**同一求解器、同一源码的五路因果消融**：

```text
500 道困难广义幂锥问题 · 同一求解器消融（BOTH_1E6）
  归一化基线              ████████████████░░░░  393 / 500  (78.6%)
  + 仅三阶校正（无原对偶） █████░░░░░░░░░░░░░░░  135 / 500  (27.0%)  <- 单加反而退化
  + Rank-(3,3) 原对偶缩放 █████████████████░░░  431 / 500  (86.2%)
  + 原对偶缩放 + 三阶校正  ████████████████████  491 / 500  (98.2%)  <- +318 二阶交互
```

这个反直觉结果揭示了真实机理：没有 Dahl-Andersen 原对偶缩放对齐曲率时，三阶障函数收缩与对偶缩放方向失配导致步长崩溃；而将 **$M_z$ 尺度归一化 + 任意维 Rank-(3,3) 原对偶缩放 + $O(d)$ 解析三阶校正**配对后，通过率跃升至 **98.2%**。

在随后代码冻结后执行的 **90 道预注册有界盲测**（`seed = 20270601`，`d2` 与开发集完全不交）上：
- Linux x86_64 CI：`clarabel.mbt` 通过 **`88 / 90`（`97.8%`）**（`0` panic），对比 Rust 默认 `55 / 90`（$p = 2.33\times 10^{-10}$）、Rust 最佳固定配置 **`59 / 90`（`65.6%`，配对独占通过 `30 : 1`，$p = 2.98\times 10^{-8}$）** 与 Rust 四配置逐题择优 `68 / 90`；
- Apple Silicon Mac：`87 / 90`（`0` 非崩溃 FAIL，`0` panic）vs Rust 默认 `57 / 90` / 最佳固定 `61 / 90`（`27 : 1`）。

### 实战 2：绕开理论 `116.88 GiB` 显式矩阵，同平台 Linux 混合锥 `PSD(512)` 上 Rust 全部 `OOM_OR_ABORT`

标准对称锥内点法显式构造对称 Kronecker 缩放矩阵 $H = W \otimes_s W$ 时，理论存储复杂度高达 $O(d^4)$：`300×300` `theta6` 理论需 **15.19 GiB**，`500×500` `mcp500-1` 理论需 **116.88 GiB**。

我们在 `schur_kkt.mbt` 实现了纯 MoonBit **4 层自适应 FKN 无矩阵 Dual-Schur 引擎**，解析消去 $\Delta z$ 将核心存储降至 $O(n^2 + d^2)$，并在 `v0.13.0` 进一步打通了**混合锥 `PSD(>256) + Zero + Nonneg + SOC`**：
- **`theta2`**（`100×100`）：Mac **`290.3 ms`**（对比 Rust 默认 `14.74 s` 快 **`50.8×`**，对比 `chordal=false` `14.80 s` 快 **`51.0×`**），Linux x86_64 **`376.7 ms`**（对比 `18.75 s`/`18.84 s` 快 **`49.8×`/`50.0×`**），同时 DIMACS 残差收紧 **198 倍**（`4.56e-10` vs Rust `9.04e-8`）；
- **`mcp500-1`**（`500×500`）：绕开理论 `116.88 GiB` 显式矩阵，单线程原生 `3.10 s`（Mac）/ `4.10 s`（Linux）收敛至 `CERT_1E8`（`2.94e-9` vs Rust `1.18e-8`）；
- **6 道混合锥 `PSD(300..512) + Zero/SOC`**：在同平台 Linux x86_64（5 GiB 上限）下 **`5 / 6` `CERT_1E8`**（`0` 超时违约），而上游 Rust `Clarabel.rs v0.11.1` 在全部 **`6 / 6`** 题上触发 **`OOM_OR_ABORT (SIGABRT)`**（参照 `linux_x86_64_hard12.json` 中 `theta6` `16.3 GB`、`maxG51` `32.3 GB` 分配失败日志）；在 Apple Silicon 上达到 **`6 / 6` `CERT_1E8`**（`/usr/bin/time -l` 实测自身峰值 RSS：`psd300` 仅 **`40.3–40.5 MiB`**，`psd512_zero2` **`112.3 MiB`**，`psd512_soc5` **`112.2 MiB`**）。

### 实战 3：我们如何把自家验证器打穿了五次？

写数值求解器最怕“自证清白”。我们用零 MoonBit 依赖的独立 Python/NumPy/SciPy 验证器（`scripts/external_kkt_verifier.py`，镜像至 `diagnostics.mbt`）做了五轮红队对抗，先后用五类反例打穿早期判定逻辑并逐一封死：

- **反例 A（冗余零行污染）**：可行 LP 塞入零行并设 $z_2 = 1$ 稀释全局射线范数 → 加入有效支撑与逐列抵消检查；
- **反例 B（跨坐标尺度遮蔽）**：$b = (10^8, 1)^T$ 时把第二维违约 100% 仍能骗过全局 $10^{-8}$ 残差 → 加入逐行/逐列后向误差 $\eta_p, \eta_d$；
- **反例 C（同块投影裕度归零）**：合并 `NonnegativeConeT(3)` 与拆成 $3\times\text{NonnegativeConeT}(1)$ 给出不同判决 → 加入投影裕度保留与 100% 拆锥不变性；
- **反例 D（$A$ 加权负坐标抵消平稳性）**：微小负坐标乘 $10^9$ 抵消 $A^T z = 0$ → 加入投影后平稳性复验；
- **反例 E（$M = 2^{24}$ 大尺度 SOC / PSD 投影平稳性漏洞）**：在 `v0.13.0` 将精确欧氏锥投影复验推广至全七锥（`Nonneg` / `SOC` / `PSD` 闭式投影，非对称锥无法安全修复时保守降级为 `UNVERIFIED`）。

最终固化为 CI 中的 **`235 / 235` 伪造证书全拦截（`0` 误判、`0` `UNVERIFIED`）** + **`37 / 37` 有效变形与拆锥不变性全通过**（全部 78 份真实文件仅 `0` 例通用 `UNVERIFIED`）。

---

## 三、端到端实操：把真实 SDPLIB `.dat-s` 文件拖进浏览器并做外部复核

相比于只在合成玩具题上跑通示例，`clarabel.mbt` 的工作流面向真实标准文件端到端可审计：

1. **浏览器离线求解（无需上传）**：打开 [zhangjie520.github.io/clarabel/demo/](https://zhangjie520.github.io/clarabel/demo/)，切换到 **File Solver** 标签页，直接点击内置的未改动 SDPLIB 标准题 `control1.dat-s`（或拖入任意本地 `.mps` / `.qps` / `.dat-s` / `.json` 文件），浏览器内的纯 Wasm 内核（`610.7 KB` 原始 / `186.7 KB` Brotli）实时完成解析、求解与未缩放 KKT 验证；
2. **导出完整原对偶证书**：点击导出 JSON，获得完整的未缩放解向量 $(x, s, z)$、目标值与残差明细；
3. **独立外部校验器复验**：用零 MoonBit 依赖的独立实现的外部 Python/NumPy/SciPy 校验器验算原始文件与导出解，确认原生 KKT、DIMACS 2-范数与逐分量后向误差全部达标：

```bash
# 直接在本地用纯 MoonBit 原生 CLI 求解并校验目录内所有标准文件
moon run --target native --release cmd/judge_bench -- --input path/to/files --tol 1e-8 --time-limit 30 --json out.json

# 或用零 MoonBit 依赖的外部校验器独立核验导出的 (x, s, z) 证书
python3 scripts/judge_audit.py --verify-only control1.dat-s exported_solution.json
```

---

## 四、打开浏览器就能玩的离线科学工作台 & 15 秒上手

在 [`docs/demo/`](./demo/) 中，我们构建了一套瑞士极简风格的完全离线浏览器工作台（零服务端、零上传）：
1. **Lyapunov LMI 稳定性相图（SDP）**：实时渲染相平面向量场 $\dot{x}=Ax$ 与 SDP 认证能量椭圆 $x^T P x$；拖动阻尼 **`c < 0`** 可切换至发散相图并触发认证的 **Farkas 不可行证明**（`c = 0` 时特征值为纯虚数、系统临界稳定，严格 Lyapunov LMI 同样被认证为不可行而非发散）；
2. **GenPowerCone Reversal Lab**：现场重放上游 Rust 停滞/panic 案例，实时勾选三个算法开关亲眼验证因果消融；
3. **Drone MPC 安全走廊 + 认证 Farkas 熔断（QP）**：拖动红色障碍物实时重规划，一键注入冲突走廊使优化模型被认证为 **`PrimalInfeasible`（Farkas 射线复验通过）→ 触发重规划熔断**；
4. **Portfolio 有效前沿（SOCP）** 与 **`.dat-s`/`.mps`/JSON 拖放求解器**：`< 4 ms` Wasm 拖动重算有效前沿，拖入本地标准文件离线求解并导出 KKT 证书。

```bash
# 15 秒一键复验（无需 pip / npm，仅需 Python 3 标准库 + MoonBit 工具链；自动生成 docs/release-verification.json）
python3 scripts/quickstart_verify.py

# 作为库引入
moon add zhangjie520/clarabel
```

所有逐题 Mac 与 Linux x86_64 原始 JSON、Wasm-GC 实测数据、失败案例与已知边界（如 `pilot87` 稀疏高填充 LP 仍慢于 Rust `faer`、仅覆盖连续凸优化）全部公开在 [`benchmarks/v100_linux_wasm/`](../benchmarks/v100_linux_wasm/) 与 [`docs/reports/`](./reports/) 目录，欢迎社区同学拉代码复现、提 Issue 或直接丢真实算例来压测！
