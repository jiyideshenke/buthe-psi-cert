# cert/ —— 数值证书生产器与校验器

| 文件 | 作用 | 状态 |
|---|---|---|
| `buthe_correction_term.py` | 认证 Büthe (6.11) 校正项的数值界：`1.03883·(x^{1/3} + x^{1/5} + 2 log(x)·x^{1/13}) ≤ 0.0116·√x`（10^12 ≤ x ≤ 10^19） | ✅ **本仓库自产**；输出 `buthe_correction_term.json`：实测界 0.01113013516644239860…，余量 4.6986e-4 |
| `verify_table1.py` | 把论文 PDF（arXiv:1511.02032v1 抽取文本，第 13/15 页）的表 1、表 2 与 `ButheCert/ButheTable1.lean` 的 31 行**逐行比对** | ✅ **VERDICT: MATCH**（31/31 行一致）；另用 **v2（已发表版）** PDF 抽取文本独立比对，31/31 一致（该比对在研究工作区完成，脚本未收录）。输出 `buthe_table1_verification.json` |
| `buthe-2018-tables-raw.txt` | 论文表 1/表 2 页面的原始文本抽取（核对脚本的输入） | ✅ |
| `buthe_table1.csv` / `buthe_table2.csv` | 表 1（ψ 界）/ 表 2（π\* 界）的机读转录（列为 `x,Mminus_x100,Mplus_x100`） | ✅ |
| `gpu_buthe_sum.py` | **Büthe 显式公式的 GPU 求和核**（torch complex128）：Σ = √x Σ_γ ℓ_{c,ε}(γ)·e^{iγ log x}/(1/2+iγ)；对**已验证的 200 个零点**做 GPU↔mpmath 实现比对，并测量吞吐量 | ✅ **AX 8 卡实测**：相对偏差 **6.52×10⁻¹⁴**；吞吐 **4.35×10⁸ 零点/秒** ⇒ T=10¹¹（3.58×10¹⁰ 个零点）的**求和阶段只要 ≈823 s（0.23 h）**（论文 CPU 口径：整套约 1,200 h）。输出 `gpu_buthe_sum.json` |
| `part-1-200.npz` | 已验证的前 200 个 ζ 零点分片（残差 ≤ 6.66e-22），供上表的实现比对复现 | ✅ |
| `gpu_zeta_z.py` | **Z(t) = e^{iθ(t)}·ζ(1/2+it)**：ζ 用 Euler–Maclaurin（向量化），θ 用 Stirling 级数复 lgamma；与 mpmath 交叉验证 | ✅ 200 个已验证零点处 \|Z\| ≤ 9.11e-13（基线 6.66e-22） |
| `gpu_zero_certify.py` | **带严格误差界的零点认证 + 从零开始的 Gram 区间扫描**：每个 Z 值带截断误差闭式上界 ⇒ 只有 \|Z\| 超过自身误差界才认定端点符号 ⇒ 严格变号 ⇒ 零点严格括号 | ✅ 再认证 199/200（唯一失败者是 Z 只相切的 Gram 型零点）；AX 8 卡 149.1 s **认证 1515 个新零点**（t ≤ 2000），198 个与已验证分片吻合 |
| `zeros_certified_card.json` | AX 8 卡产出的认证结果（199/200 再认证 + 1515 个扫描零点及其严格括号） | ✅ |
| `zeros_shard.py` | ζ 临界线零点分片求解：沿 Gram 点游走 + 区间内 Z 变号枚举 + 二分；输出 `part-<lo>-<hi>.npz`（列 `gamma` / `step` / `resid`） | ✅ 已在成都 Slurm 实测（前 200 个零点与 `mp.zetazero` 预言机**逐位一致**，残差 max 6.66e-22 / median 1.65e-22） |
| `validate_shard.py` | 以 `mp.zetazero` 为独立预言机逐条比对 + 残差审计 | ✅ |
| `reduce_shards.py` | 分片合并 + 索引连续性 + 计数一致性 + 单调性检查 → `merged.npz` | ✅ |
| `run_shard.slurm` | Slurm 作业模板（分区 `cdhcnormal`） | ✅ |

## 成本模型（2026-12-06 实测后的更新，含 Euler–Maclaurin 的规模判定）

**Euler–Maclaurin 路线在 Büthe 规模上不可行**（实测）：其截断误差
`err(t) ~ |B_{2K+2}/(2K+2)!|·(t+2K+1)^(2K+1)·N^(−2K−3/2)`，N=400 时 t=200 ⇒ 1.1e-13、
t=1000 ⇒ 1.2e-7、t=5000 ⇒ 4.1e+1 ⇒ **N 必须随 t 线性增长（N ≈ 1.2·t）** ⇒
T = 10^11 处每次评估需 ~10^11 项 ⇒ 必须改用 **Riemann–Siegel 主和（O(√t) 项）+ Hardy–Littlewood 余项**。

Büthe 的整套计算 = ①**产生并认证零点**（用到 T = 10¹¹，约 3.58×10¹⁰ 个；论文用 Odlyzko–Schönage
多点求值）+ ②**逐零点求和**（本仓库的 GPU 核）。实测表明：

| 阶段 | 成本 | 状态 |
|---|---|---|
| ② 逐零点求和（T = 10¹¹，3.58×10¹⁰ 个零点） | **823 s**（GPU，4.35×10⁸ 零点/秒） | ✅ 本仓库已实现并验证（相对偏差 6.5×10⁻¹⁴） |
| ① 产生并认证零点 | 论文自述整套约 **1,200 CPU·小时**；本工作区现有 mpmath 定位器 165 s/零点（t≈10⁹ 外推）⇒ 约 2×10⁸ 核时 | ⚠ **本轮已实现 O(√t) 内核 + HL 余项 + Gram 扫描流水线**（t≤10⁶ 漏检 0.011%）；T=10¹¹ 全量实测外推 **612–740 GPU·h**（该实例仅 1 张卡），仍需集群分片 |

⇒ **GPU 化不是必要条件**：瓶颈在零点的产生与认证，而不在求和。

## 为什么零点管道不等于 Büthe 的表

Büthe 的「逐块 (mLo, mHi)」是论文 §3–§5 的**整个显式公式方法**
（平滑函数 ψ_{c,ε}、Logan 核 ℓ_{c,ε}、Odlyzko–Schönage 多点求值、插值定理、
舍入误差控制：论文自述舍入误差 ≤ 0.016、极值反算偏差 < 6×10⁻¹²），
零点用到 T = 10^11（约 4.3×10^10 个），**总机时约 1,200 小时 @ 2.27 GHz Xeon**
（仅最大区间 [5.12×10^18, 1.024×10^19] 就用了 290 小时、13 段求和）。
因此本目录提供的是该方法的**可验证前端**（零点生产与审计）+ **已发表结果的逐行核对**，
而不是整条链路的重新实现。

## Riemann–Siegel 内核与 Hardy–Littlewood 余项（2026-12-06 晚新增）

### 主和的正确形式（实测标定 + 文献双向验证）

```
Z(t) = 2 * sum_{n=1}^{N} n^{-1/2} * cos(theta(t) - t*log n) + R(t),   N = floor(sqrt(t/2pi)),
theta(t) = t/2*log(t/2pi) - t/2 - pi/8 + 1/(48t) + 7/(5760 t^3).
```

- 对拍 mpmath ζ(1/2+it)（50 dps，t∈[121, 8.25e5]）：`max|e|·t^{1/4} = 1.222`，拟合斜率 −0.25；按 n mod 4 残类拟合系数 ≈ (1,1,1,1) ⇒ **无 χ(n) 因子**；
- **否证 16 种变体**：常被引用的「相位 θ(t) − n·log t、权重 n^{−1/4}、带 χ(n)」以及加 `(t/2π)^{1/4}` 前因子的版本误差均随 t 发散（`max|e|·t^{1/4}` = 86 ~ 5 818）；
- 文献：O'Sullivan (arXiv:1811.01130) 式 (1.12)（引 Siegel 1932）给出的正是 `n^{-1/2}` 配 `t·log n` 相位。

### 余项与系数表

```
R(t) = (-1)^{N-1} * u^{-1/4} * [ C_0(p) + C_1(p) u^{-1/2} + ... ],  u = t/2pi = (N+p)^2,  p = sqrt(u)-N.
```

固定 p、N 取 10/30/100 时 `(-1)^{N-1}·R·u^{1/4}` 离散度 ≤1e-3 ⇒ 余项只依赖 p；
`C_0` 关于 1/2 对称、`C_0(1/2)=sin(π/8)`、`C_0(1/4)=C_0(3/4)=1/2`（3 系数拟合下的精确值；已发布 2 系数表偏差 ≤2e-6）、`C_1(1/2)=0`。

| 文件 | 内容 | 状态 |
|---|---|---|
| `rs_hardylittlewood.py` | 16 组变体扫描 + 符号/指数约定机器标定 | ✅ 最佳变体 = `tlogn / α=1/2 / 无 χ / 无修正` |
| `rs_hardylittlewood.json` | 标定原始结果 | ✅ |
| `hardy_littlewood.py` | C_m(p) 提取器（mpmath 预言机）+ 表插值 + 校验 | ✅ 提取残差 ≤1.83e-5 |
| `hardy_littlewood_table.json` | 1025 点 × (C_0, C_1) 可认证系数表（内含 `build_command`） | ✅ |
| `hardy_littlewood.json` | 修正内核对拍 mpmath | ✅ `max|Z_corr−Z_mp| = 2.91e-7`（t∈[1.15e4, 8.66e5]），`max|e|·t^{1.25} = 2.20` |
| `gpu_rs_kernel.py` / `.json` | GPU 内核精度、float64 舍入地板、吞吐与代价模型 | ✅ t=10¹¹：5.73–6.93e9 项评估/秒；T=10¹¹ 全量 Gram 扫描 = 1.53e16 项 = 612–740 GPU·h（单卡） |
| `gpu_gram_scan.py` / `gpu_gram_scan_hybrid.json` | Gram 扫描 + 混合内核（EM/RS）+ Newton 精化 | ✅ t≤10⁶：未修正漏检 7 683（0.44%），加 HL 修正（t≥10⁴ 守卫）漏检 196.5（0.0112%），**改善 39×** |
| `calibration/` | 全部标定/否证实验脚本与原始输出（塌缩检验、残类拟合、前因子否证、参考值交叉核对等） | ✅ |

**混合内核实测**（T=10⁶、h=0.02）：找到 1 747 088 个零点（N(T)=1 747 145.5，漏检 0.0033%），**前 200 个零点位置误差 max 4.55e-13**，全程 73 s。

**双精度内核（`rs_double_double.py`，2026-12-06 追加）**：相位改写为 `(t/2)·log(t/(2πn²)) − t/2 − π/8 + …`（对数自变量保持 O(1)），
全部量以 (hi, lo) 对携带，`cos(hi+lo)` 精确吸收低位字，求和用 Neumaier 补偿。
实测：dd_log 精度 1.3e-32；**t=10¹¹ 处 Z 的误差从 5.61e-04 降到 4.37e-11（1283 万倍）**；
t=10⁸ 处 2.62e-07 → 3.17e-10（826×）。
配套：长双精度系数表 `hl_table_ld2.json`（拟合残差 2.45e-07，比原表好 74×）、
`calibration/dd_log_test.py`、`dd_parts_test.py`、`dd_ops_test.py`、`dd_phase_error.py`、`dd_vs_f64.py`。

**GPU 双精度版（`gpu_rs_dd.py`）**：torch/CUDA 移植，逐位复现 numpy 精度（t=10¹¹ 处 4.3742e-11）；
实测吞吐 4.15×10⁸ 项/秒（比 float64 慢 13.8×）。
**代价模型（外推）**：走 Gram 块方法时，T=10¹¹ 的扫描项评估数 1.53×10¹⁶ ⇒
float64 内核 **612 GPU·h（25.5 天/卡）**、双精度内核 **10 233 GPU·h（426 天/卡，慢 16.7×）**。
双精度的价值在**精度**（Z 误差 4.4e-11，从而无需对「|Z| 接近误差界」的 Gram 点另开复核通道），不在速度；
实际生产路线应为 float64 扫描 + 对可疑 Gram 点做双精度复核。
⚠ 更正：本文件早前写的「双精度只要 10.2 GPU·h」是**把秒当小时、错了 1000 倍**，正确值是 10 233 GPU·h。

**生产级 Gram 块扫描（`gpu_gram_block.py`）**：只在 Gram 点上评估 Z（每个零点一次评估），
T=10⁶、t≥10⁴ 段实测：找到 1 735 959 个零点，**位置误差 max 1.03e-06**，全程约 118 s；
双遍错位子扫描可多找回 78 个（缺口 1043 → 965，0.056%）。
脚本同时输出 Riemann–von Mangoldt 计数区间（|S(T)| ≤ (log T+2)/(8π)）用于完整性核对 ——
**当前零点表尚未达到完整（差 ~0.06%），补齐需加密子扫描**。

**闭式余项（`hl_closed_form.py`）**：C_0(p) = Ψ(2p)，Ψ(u)=cos(π(u²/2−u−1/8))/cos(πu)（O'Sullivan arXiv:1811.01130 式 (1.7)/(1.11)）；
含 C_2、C_3 的四系数版本带极点掩码（|cos 2πp| < 0.05 的窗口退回二系数级数，1025 点中掩掉 34 个）。
**双精度内核 + 四系数闭式表 ⇒ Z 误差：10⁶ 2.71e-12、10⁸ 8.88e-16、10¹⁰ 1.17e-14、10¹¹ 3.33e-15**。
实测：Ψ(2p) 与反演出的 C_0 吻合到 8.2e-07 ⇒ 反演系数就是经典的 Siegel Ψ；C_1 的归一化也被数据确认（比值 0.973~0.995）。
**闭式表 + 双精度内核 ⇒ Z(t=10¹¹) 误差 2.44e-15**（反演表是 4.37e-11，float64 内核是 5.6e-04 ⇒ 总体改善 2.3e11 倍）；
剩余限制是 float64 的 cos/sin 取值（~1e-15），要到 Büthe 的 2^-64 还需双精度的 cos/sin；
⚠ **更正（2026-12-06 夜）**：「p≈1/4、3/4 处发散」是**数值假象**，不是数学事实：Ψ 是**整函数**
（u = k+1/2 处分子与分母同为零，表观极点全部可去），实测 Ψ^{(9)}(1/2) = **−1784.56**，**不是 1e21**。
祸首是 mpmath.diff 在可去奇点处数值失效（diff(Ψ,1/2,2) 返回 −1.99e87，真值 1.2333）。
⇒ 掩码可整体去掉，见下节「无掩码轮廓表」。

**双精度 EM 分支（`em_dd.py`）**：t≲10⁴ 段的 Euler–Maclaurin 分支，部分和走双精度（抵消所在处），Bernoulli 修正项保持 float64；
实测 Z 误差 **1.2e-16 ~ 5.6e-16**（float64 EM 只到 ~1e-13）；前 200 个已验证零点处 max |Z(γ)| = 1.32e-13（残差来自参考零点只有 float64 精度）。

**完整性缺口定位（实测）**：与 mpmath `zetazero` 逐点比对，两个窗口内参考零点 357/400 个**全部找到**；
真正漏掉的 2 个相距仅 0.0264（Gram 块内子采样间距 0.073）⇒ 是**子采样分辨率不足**，不是 Z 相切 ⇒ 加密 `--sub` 即可找回。

**全双精度内核（`rs_dd_full.py`）**：dd 相位 + dd cos/sin（2π 精确归约 + 双精度 Taylor）+ dd 权重 n^{−1/2} + dd 求和；
实测 t=10⁶ 5.23e-10、t=10⁷ 2.00e-09（卡上 float64-cos 版本在 10⁷ 处是 2.83e-08 ⇒ dd 的 cos/sin 带来 ~14× 改善）；
剩余误差定位为 HL 截断（缺 C_2、C_3）。

**未解决**：t>10⁴ 段的定位精度仍受 HL 级数截断限制（闭式四系数表 + 全双精度内核后，
t=10¹¹ 处 Z 误差 2.44×10⁻¹⁵，见上）；Büthe 口径的零点精度是 2⁻⁶⁴，仍需 MPFR / 64 位定点。

---

## 无掩码轮廓表（2026-12-06 夜，本轮新增与更正）

### 事实更正：Ψ 是整函数

`Psi(u) = cos(pi(u^2/2-u-1/8))/cos(pi u)` 在 `u = k+1/2` 处分子分母**同时**为零
（代入得分子相位 `(k^2-k)/2-1/2`，对每个整数 k 都是半整数），故所有表观极点可去。
实测（**轮廓法**，40 dps，见 cert/calibration/psi_derivs_at_singularity.py 的三路对照）：
`Psi(1/2)=Psi(3/2)=0.5`、`Psi'(1/2)=-0.5`、`Psi''(1/2)=1.2337005501361698`、
`Psi^{(3)}(1/2)=-1.2337005501361698`、`Psi^{(5)}(1/2)=17.5712647814940522`、
`Psi^{(7)}(1/2)=348.5526248340876485`、`Psi^{(9)}(1/2)=-1784.5561668662492`、
`Psi^{(10)}(1/2)=29190.1484015644551`、`Psi^{(11)}(1/2)=-202565.1066728637221`。

数值失效的根源：**偶数阶**上 `mpmath.diff(Psi, 1/2, 2)` 返回 **−1.47e107**（真值 1.2337），
`diff(Psi,1/2,10)` 给 −8.59e537；奇数阶则与轮廓法吻合到 1e-13。
这正是旧表必须加掩码、且掩码边界造成 1e-5 级误差的原因。

### 轮廓（Cauchy）导数法

用 `Psi^{(k)}(u0) = k! * a_k / r^k`，`a_k = (1/2pi) * int_0^{2pi} Psi(u0 + r e^{i theta}) e^{-i k theta} dtheta`
（圆周从不穿过 `cos(pi u)` 的零点 ⇒ 无相消）。与 mpmath.diff 在 5 个 u0、k=0..9 上比较：
**最大相对偏差 9.34e-30**。

| 文件 | 内容 | 状态 |
|---|---|---|
| `hl_contour.py` | 轮廓导数 + 无掩码 C_0..C_3 表构建 + 与 mp.diff 的交叉校验 | ✅ 1025×4 表，masked = 0/1025，构建 80.9 s |
| `hl_contour_table.json` | 无掩码系数表（含 `method`/`dps`/`radius` 等元数据） | ✅ |
| `hl_contour_validate.json` | 轮廓导数 vs mp.diff 的逐点相对偏差 | ✅ max 9.34e-30 |
| `mp_em.py` | **独立的 Euler–Maclaurin 参照**（mpmath，任意精度）——mpmath 的 rs_zeta 在 40 dps、t=628 直接抛异常，且 t≥1e4 时精度上限约 1e-10，不能当 1e-10 级判据的参照 | ✅ |
| `kernel_vs_em_ref.py` / `.json` | 内核误差对独立 EM 参照的实测（分高度、分 p） | ✅ 旧表 1.38e-5 → 新表 2.11e-7（t≈6.6e2, p=0.25） |
| `kernel_worst_case.py` / `.json` | 生产高度段（t≈1e4…1e7）上按 p 的**最坏**误差 | ✅ 旧表 max **4.79e-7** → 新表 max **1.20e-8**（40×）；median 2.77e-10 → 1.35e-10 |
| `hl_truncation_probe.py` / `.json` | 误差来源分解：双精度主和 vs HL 级数截断 | ✅ 剩余误差 = 小 t 的级数截断 + 大 t 的主和相消 |
| `calibrate_200.py` / `.json` | 前 200 个零点处的残差与定位误差标定（40 dps 参照） | ✅ 见 JSON |

**结论**：掩码窗口造成的 1e-5 级误差已被消除（最坏误差改善 40×）；剩余误差与表无关，
来自四系数 HL 级数在 u≲1e4 处的截断（C_4·u^{-2}）与双精度主和的相消。
要再压需补 C_4、C_5 的一般公式（O'Sullivan 只给到 C_3）。

**仍缺**：cron 要求的 Edwards 连分数形式未实现——Edwards (2005) Math. Comp. 74 原文在可达源中
不可得（AMS 付费墙；已检索 web、Hiary 论文 arXiv:0711.5005、本地 O'Sullivan 与 Arias de Reyna 全文），
本仓库不把自建公式冒称为 Edwards。

---

## 前 200 个零点的标定（2026-12-06 夜，本轮新增）

参照 = 本仓库自写的 Euler–Maclaurin（cert/mp_em.py，40 dps），与 mpmath 自家 ζ 交叉校验。

| 量 | 实测 | 判据 | 结论 |
|---|---|---|---|
| 精确零点处的残差 absZ(gamma_n) | max **1.47e-38**，median 1.83e-39 | ≤ 1e-18 | ✅ 超出 20 个数量级 |
| 定位误差（我们的二分位置 vs 40 位参考） | max **5.68e-14**，median 7.11e-15 | < 1e-9 | ✅ 满足 |
| 与 mpmath 自家 ζ 的一致性 | **4.60e-31** | 交叉校验 | ✅ |
| 生产双精度内核（float64 输入）在同一点的残差 | max 1.32e-13，median 2.11e-14 | — | 这是**输入表示**的地板（float64 的 gamma 舍入 × absZ'），不是内核误差 |

| 文件 | 内容 |
|---|---|
| calibrate_200.py / calibrate_200.json | 扫描 + 二分 + Newton 精化，逐零点的残差与定位误差 |
| calibration/zero_residual_attribution.py / .json | 把残差归因到「零点精度 vs 内核误差」 |
| calibration/em_ref_test.py | Euler–Maclaurin 参照与 mpmath 的逐点比对（3.7e-35） |
| calibration/psi_derivs_at_singularity.py / psi_singularity.json | Ψ 在可去奇点处的三路对照（轮廓 / 拟合 / mp.diff） |
| calibration/eta_norm_test.py、calibration/phi_micro_test.py | Logan 核归一化：积分 eta = 1、(exp·eta) = lambda·exp(t/2)、phi(t) = exp(t/2)（1e-16） |

---

## 自产 Büthe 方法：psi_{c,eps} 显式公式（2026-12-06 夜，本轮新增）

出处：**arXiv:1410.7015** —— J. Büthe, "Estimating pi(x) and related functions under partial RH
assumptions", Math. Comp. 85 (2016)；本仓库只引用公式，不收录原文。需要的定义（逐字）：

    ell_{c,eps}(xi) = c/sinh(c) * sin(sqrt((xi eps)^2-c^2))/sqrt((xi eps)^2-c^2)
    eta_{c,eps}(t) = chi*_{[-eps,eps]}(t) * c/(2 eps sinh c) * I_0(c sqrt(1-(t/eps)^2))
    lambda_{c,eps} = ell_{c,eps}(i/2)
    psi_{c,eps}(x) = sum_{p^m} (log p / p^{m/2}) phi_{x,c,eps}(m log p)
    psi_{c,eps}(x) = x - sum_rho a_{c,eps}(rho)(x^rho-1)/rho + C_1 - (1/2)log(1-x^{-2}) + Θ(8 eps |log eps|)
    a_{c,eps}(rho) = ell_{c,eps}(rho/i - 1/(2i))/lambda_{c,eps},   C_1 = -gamma/2 - 1 - log(pi)/2

Büthe 的参数 c = log(x)/2 + 5、eps = log(x)^{3/2}/(8 sqrt(x)) ⇒ 需要的零点高度
T = c/eps ≈ 4 sqrt(x)/log(x)；x=10^19 ⇒ T ≈ 6.8e11（与论文自述的 10^11 同量级）。

| 文件 | 内容 | 状态 |
|---|---|---|
| buthe_psi_ce.py | ell / eta / lambda / phi / M_{x,c,eps} / 由零点算 psi_{c,eps} / Büthe 参数 | ✅ 公式逐字取自 arXiv:1410.7015 |
| gram_em_scan.py | t<1e4 的零点生产（双精度 Euler–Maclaurin 分支） | ✅ |
| build_zero_list.py | 合并两个分支的零点表，并与已验证分片 part-1-200.npz 对拍 | ✅ |
| validate_psi_ce.py / validate_psi_ce_x1e4.json | 三路对拍：精确 psi(x) / 由素数定义的 psi_{c,eps} / 由零点的显式公式 | ⚠ **未闭合**：x=1e4 处零点侧 10021.0、素数侧 9935.4，差 85，而尾项界只有 6.1 ⇒ 原因待查 |
| gb_6e4_rs.json / gb_6e4_rs_zeros.npy | 零点表 [1e4, 6e4]（Riemann–Siegel 分支，67 795 个） | ✅ |

### 本轮抓到的 5 个自身 bug（全部已修，逐一列明以便复现）

1. 轮廓导数漏了 1/r^k（k=0 通过、k≥3 偏差恰好等于 r^k）；
2. Euler–Maclaurin 参照里 Bernoulli 下标传错（B_2k 传成 B_4k）⇒ 参照误差 2.8e-3，修后 3.7e-35；
3. eta 在 abs(t)=eps 处有跳变 ⇒ 求积必须拆在核支撑端点（否则 mpmath.quad 返回 0 或错值）；
4. psi_{c,eps} 的素数项权应是 log **p**（底素数）而不是 log(p^m)；
5. Newton 步漏了 dzeta/dt = i·zeta'(s) 的 i ⇒ 迭代其实没在收敛，残差停在 3.07e-13，修后 1.47e-38。

### 一条踩过的坑：Riemann–Siegel 分支在 t ≲ 1e4 无效

用生产扫描器（gpu_gram_block.py）从 t=14 扫零点，得到的零点与 mpmath 相差最多 **10.9**
⇒ 生产扫描器必须带 --t-min 1e4；低于 1e4 的零点走 gram_em_scan.py（Euler–Maclaurin 分支）。
该次扫描的产物已移到 legacy-unverified/（gb_6e4.json、gb_6e4_zeros.npy，**不可用**）。

### 仍未闭合（如实标注）

- psi_{c,eps} 三路对拍差 85（见上表），原因未定位；
- Edwards (2005) 的 Θ(p)/F(p) 连分数未实现；
- 四系数 HL 级数在 u≲1e4 的截断（需 C_4、C_5 的一般公式）；
- T=1e8 的生产级 Gram 扫描没有产出可用结果，本仓库不报数；
- Lean 形式化仍是**条件式**（(1.5)/(1.6)/(1.7) 与表 1 作为假设参数）。
