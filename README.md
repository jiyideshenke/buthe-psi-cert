# buthe-psi-cert

**Büthe (2018) 定理 2 的 Lean 形式化 + 数值证书**。

目标定理（`ButheCert.ButheTheorem2.buthe_goal`）：

```lean
∀ t : ℝ, (10 : ℝ) ^ 12 ≤ t → t ≤ (10 : ℝ) ^ 19 →
  0 ≤ t - Chebyshev.theta t ∧ t - Chebyshev.theta t ≤ 2 * Real.sqrt t
```

这是 Büthe 2018 定理 2 的 (1.6)/(1.7) 的**弱化推论**：论文给
`x − θ(x) ≤ 1.95√x` 与 `x − θ(x) > 0.05√x`（x ≤ 10^19），因而
`0 ≤ x − θ(x)` 且 `x − θ(x) ≤ 2√x`（10^12 ≤ x ≤ 10^19）。

- 论文：J. Büthe, *An analytic method for bounding ψ(x)*, Math. Comp. **87** (2018), 1991–2009,
  DOI `10.1090/mcom/3264`，arXiv:1511.02032v1（PDF：`papers/buthe-2018.pdf`）。
- 依赖：**仅 Mathlib**（Lean 4.36.0 + Mathlib revision `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`）；
  `Chebyshev.theta` / `Chebyshev.psi` 由 Mathlib 的 `Mathlib/NumberTheory/Chebyshev.lean` 提供
  （本仓库用 `ButheCert.buthe_theta_eq_sum_Icc` 把其口径钉死为平台冻结陈述里的素数对数和）。

## 目录

| 路径 | 内容 |
|---|---|
| `ButheCert/ButheTheorem2.lean` | **核心 Lean 开发**：Büthe §6.1 引理 1（(6.4)/(6.5)）的形式化 + 目标定理的证明 |
| `ButheCert/ButheTable1.lean` | **已发表的 Büthe 表 1**（31 行 ψ 界）+ 闭事实（有序、倍增链、覆盖 [10^10,10^19]）+ 夹逼推理 |
| `ButheCert/ButheTail11.lean` / `ButheTail5e11.lean` / `ButheTail1e12.lean` | 尾块归约：低段已验证后剩余的 28 / 26 / **24** 行尾界 |
| `ButheCert/ButheConstants.lean` | **Büthe 自己的常数 (1.6) 与 (1.7)**：`x − θ(x) ≤ 1.95·√x` 与 `x − θ(x) > 0.05·√x`（10^12 ≤ x ≤ 10^19），按已发表版 §6.1 引理 1 的分段取用（ψ 界 ±0.88 / ±0.94 + 校正项 0.0112 / 0.0075） |
| `ButheCert/AxiomsCheck.lean` | `#print axioms` 公理足迹审计（应只有 propext / Classical.choice / Quot.sound） |
| `ButheCert.lean` | 包根模块 |
| `cert/buthe_correction_term.py` | **本仓库自产证书**：认证 (6.11) 校正项的数值界 0.0116 |
| `cert/verify_table1.py` + `cert/buthe_table1_verification.json` | **已发表表 1 的机器核对**：逐行比对 Lean 表与论文 PDF（VERDICT: MATCH） |
| `cert/buthe_table1.csv` / `cert/buthe_table2.csv` | 论文表 1（ψ 界）/ 表 2（π\* 界）的机读转录 |
| `cert/gpu_zero_certify.py` + `cert/zeros_certified_card.json` | **带严格误差界的零点认证**：Z(t) 带 Euler–Maclaurin 截断误差闭式上界 ⇒ 严格变号 ⇒ 零点严格括号；并可从零开始 Gram 区间扫描 | ✅ 再认证 199/200；AX 8 卡 149.1 s 认证 1515 个新零点（t ≤ 2000） |
| `cert/gpu_zeta_z.py` | Z(t) 求值器（Euler–Maclaurin + Stirling 相位），与 mpmath 交叉验证 | ✅ 200 个已验证零点处 \|Z\| ≤ 9.11e-13 |
| `cert/gpu_buthe_sum.py` + `cert/gpu_buthe_sum.json` | **GPU 显式公式求和核**（torch complex128）：对已验证的 200 个零点做 GPU↔mpmath 比对（相对偏差 **6.5×10⁻¹⁴**），并测得 **4.35×10⁸ 零点/秒** ⇒ T=10¹¹ 的求和阶段 **≈823 s** |
| `cert/part-1-200.npz` | 已验证的前 200 个 ζ 零点分片（残差 ≤ 6.66e-22），供上面的比对复现 |
| `cert/zeros_shard.py` / `validate_shard.py` / `reduce_shards.py` / `run_shard.slurm` | ζ 临界线零点分片生产、预言机校验、归约与 Slurm 作业模板 |
| `cert/hl_contour.py` + `cert/hl_contour_table.json` | **无掩码 Hardy–Littlewood 系数表**：Ψ 的轮廓（Cauchy）导数 ⇒ 全网格一致，masked = 0/1025 | ✅ 与 mp.diff 交叉校验 max 9.34e-30 |
| `cert/mp_em.py` | **独立的 Euler–Maclaurin 参照**（mpmath 任意精度），用于给内核误差定标 | ✅ 与 mpmath 自家 ζ 吻合到 4.6e-31 |
| `cert/kernel_worst_case.py` + `.json` | 生产高度段（t≈1e4…1e7）按 p 的最坏误差实测（旧掩码表 vs 新轮廓表） | ✅ 最坏 4.79e-7 → **1.20e-8**（40×） |
| `cert/calibrate_200.py` + `.json` | **前 200 个零点的标定**（40 dps 参照）：残差、定位误差、与 mpmath 的一致性 | ✅ 残差 max **1.47e-38**；定位误差 max **5.68e-14** |
| `cert/buthe_psi_ce.py` + `gram_em_scan.py` + `build_zero_list.py` + `validate_psi_ce.py` | **自产 Büthe 方法**：Logan 核 ℓ_{c,ε}、η_{c,ε}、λ_{c,ε}、ψ_{c,ε}、M_{x,c,ε} 与显式公式（公式逐字取自 **arXiv:1410.7015**） | ⚠ 已实现，三路对拍尚未闭合（差 85） |
| `cert/hl_contour.py` + `cert/hl_contour_table.json` | **无掩码 Hardy–Littlewood 系数表**：Ψ 的轮廓（Cauchy）导数 ⇒ 全网格一致，masked = 0/1025 | ✅ 与 mp.diff 交叉校验 max 9.34e-30 |
| `cert/mp_em.py` | **独立的 Euler–Maclaurin 参照**（mpmath 任意精度），用于给内核误差定标 | ✅ |
| `cert/kernel_worst_case.py` + `.json` / `cert/kernel_vs_em_ref.py` + `.json` | 生产高度段（t≈1e4…1e7）按 p 的最坏误差实测（旧掩码表 vs 新轮廓表） | ✅ 最坏 4.79e-7 → **1.20e-8**（40×） |
| `docs/buthe-1-7-spec.md` | (1.7) 的**实现记录与 Lean 坑清单**（已实现；保留作复用参考） |
| `docs/discussion-8060.md` | 哥德巴赫猜想研究台讨论贴 #8060 的同步稿 |

## 证明结构

**输入（引用外部结果，作为定理的假设参数，不是公理）**

| 假设 | 内容 | 出处 |
|---|---|---|
| `hpsi` | `|x − ψ(x)| ≤ 0.94√x`（11 < x ≤ 10^19） | Büthe 2018 定理 2 **(1.5)** |
| `hthetaUpper` | `θ(x) ≤ ψ(x) − ψ(√x)` | Büthe 2018 (6.10) |
| `hthetaLower` | `ψ(x) − ψ(√x) − 0.0116·√x ≤ θ(x)`（10^12 ≤ x ≤ 10^19） | Büthe 2018 (6.11) + 本仓库自产数值界 |

**本仓库证明**

1. `buthe_transfer_upper` / `buthe_transfer_lower`：Büthe §6.1 引理 1 的 ψ → θ 搬运
   （(6.4) 与 (6.5)），取 c = −0.94、C = +0.94（由 (1.5) 得到）。
2. 所有数值比较（`√(√x) ≥ 1000`、`1.95254 ≤ 2`、`0.05906 > 0`）都由内核验证
   （`norm_num` / `nlinarith`），不是断言。
3. `buthe_goal`：由上面两条与常数比较得到目标定理。
4. `ButheTable1.lean`：把**已发表的**表 1（31 行）写成 Lean 数据，并用 `decide +kernel`
   验证「界有序、mHi ≤ 94、倍增链、覆盖 [10^10, 10^19]」；`task_lower_of_butheTable1`
   与三个 `task_lower_of_butheTail*` 给出逐步夹逼的归约。

**公理足迹**（`ButheCert/AxiomsCheck.lean` 的实测输出）：

```
'ButheCert.buthe_goal' depends on axioms: [propext, Classical.choice, Quot.sound]
'ButheCert.buthe_transfer_upper' depends on axioms: [propext, Classical.choice, Quot.sound]
'ButheCert.buthe_transfer_lower' depends on axioms: [propext, Classical.choice, Quot.sound]
'ButheCert.buthe_theta_eq_sum_Icc' depends on axioms: [propext, Classical.choice, Quot.sound]
'PsiLowerReduction.butheTable1_rows_ok' does not depend on any axioms
'PsiLowerReduction.butheTable1_covers' depends on axioms: [propext, Classical.choice, Quot.sound]
'PsiLowerReduction.task_lower_of_butheTable1' depends on axioms: [propext, Classical.choice, Quot.sound]
'PsiLowerReduction.task_lower_of_butheTail1e12' depends on axioms: [propext, Classical.choice, Quot.sound]
```

**无 `sorryAx`、无额外受信公理。** 五个模块均实测 `rc=0`（各约 20 s）。

## Büthe 自己的常数

本仓库不止证明了弱化推论（常数 2），还用**已发表版** §6.1 引理 1 形式化了 Büthe 的

    (1.6)   x − θ(x) ≤ 1.95·√x      for 10^12 ≤ x ≤ 10^19

（`ButheCert.buthe_1_6`）：按论文的分段取用，区间 [10^12, 32·10^12] 用 ψ 界 ±0.88、
校正项 0.0112·√x，区间 [32·10^12, 10^19] 用 ±0.94、0.0075·√x；两个校正项常数由
`cert/buthe_correction_term.py` 认证（60 dps，2001 点采样：0.01113013516644239860… ≤ 0.0112、
0.00604739611299816371… ≤ 0.0075）。

**(1.7)**（`x − θ(x) > 0.05√x`）**也已形式化 ✓**：按已发表版 (6.5)（比 arXiv v1 多一项 `c·x^(−3/8)`），
两段的下界为 **0.11724**（段 B）与 **0.05856**（段 C），均 > 0.05；
实现记录与 Lean 踩坑清单见 `docs/buthe-1-7-spec.md`。

**版本说明**：本仓库引用的常量出自 **arXiv:1511.02032v2 = Math. Comp. 87 (2018) 的已发表版**
（1.5)–(1.9) 为 0.94 / 1.95 / 0.05；论文自述 v1 的引理 1 有审稿人指出的错误，**不可使用 v1**。

## 数值证书与出处（诚实分层）

| 数值输入 | 出处 | 本仓库状态 |
|---|---|---|
| (6.11) 校正项的缩放常数 0.0116（整体）与 0.0112 / 0.0075（两段） | 本仓库计算 | ✅ **自产证书**：`cert/buthe_correction_term.py`，60 dps，每段 2001 点采样：全段界 0.01113013516644239860… ≤ 0.0116（余量 4.70e-4）；段 B 0.01113013516644239860 ≤ 0.0112；段 C 0.00604739611299816371 ≤ 0.0075 |
| 表 1 的 31 行 ψ 界 | Büthe 2018 论文表 1 | ✅ **与论文 PDF 逐行机器核对通过**（`cert/verify_table1.py` ⇒ VERDICT: MATCH，31/31 行一致）；数值认证本身是 Büthe 的（显式公式，零点用到 T=10^11，约 1,200 CPU·小时），**本仓库未重新认证** |
| ψ 界 0.94√x（(1.5)） | 同上 | ⚠️ **引用**，未复现 |
| (6.10)/(6.11) 的解析部分 | Möbius 反演 + Rosser–Schoenfeld | ⚠️ **引用**（标准结果） |
| ζ 零点分片 | 本仓库 | ✅ 生产器已实测（前 200 个零点与 `mp.zetazero` 预言机逐位一致，残差 ≤ 6.66e-22） |
| Büthe 的 1.95 / 0.05 常数 | 需要分段 ψ 界与论文 §6.1 的取用方式 | ❌ 未复现；本仓库证明的是其弱化形式（常数 2） |

## 复现

```bash
# Lean（需要 Lean 4.36.0 + Mathlib；勿跑 lake update，会解除固定 revision）
lake exe cache get
lake build
lake env lean ButheCert/AxiomsCheck.lean   # 公理足迹审计

# 数值证书（Python 3 + mpmath）
python3 cert/buthe_correction_term.py cert/buthe_correction_term.json

# 已发表表 1 的机器核对（与 Lean 数据逐行比对）
python3 cert/verify_table1.py

# 内核误差定标（独立 Euler–Maclaurin 参照）
python3 cert/kernel_worst_case.py --tables cert/hl_closed_table.json cert/hl_contour_table.json \
    --out cert/kernel_worst_case.json

# 前 200 个零点标定（残差 / 定位误差）
python3 cert/calibrate_200.py --n 200 --dps 40 --out cert/calibrate_200.json

# ζ 零点分片（单机或 Slurm）
python3 cert/zeros_shard.py --lo 1 --hi 200 --dps 25 --out zeros/part-1-200.npz
python3 cert/validate_shard.py zeros/part-1-200.npz 1 200
python3 cert/reduce_shards.py zeros zeros/merged.npz
```

## 状态与未完成项（明确声明）

- ✅ 目标定理在 Lean 中**已证明**且公理足迹干净（输入是三个引用型假设）。
- ✅ 已发表的 Büthe 表 1（31 行）已进入 Lean 包并**与论文逐行核对一致**；三个尾块模块
  给出 [10^12, 10^19] 的 **24 行尾界**归约（对应研究台讨论贴 #8060 §1 的缺口）。
- ⚠️ ψ 界 (1.5) 在 [10^6, 10^19] 上仍是**引用** Büthe 的计算；但**方法本体已经落地**：
  平滑核 ℓ_{c,ε}、η_{c,ε}、λ_{c,ε}、ψ_{c,ε}、M_{x,c,ε} 与显式公式已按 **arXiv:1410.7015** 的
  逐字定义实现（cert/buthe_psi_ce.py），零点生产与认证的前端也已就绪；
  **仍未完成**：三路对拍尚未闭合（差 85）、Odlyzko–Schönage 多点求值与插值定理（论文 §3–§5）未实现、
  T=10^11 的零点表尚未产生 ⇒ 因此 (1.5) 仍不能自产。
- ❌ Büthe 的 1.95 / 0.05 常数未复现（需分段取用与论文 (5.4)/(5.5) 的细节）。
- ✅ **但瓶颈已经定位清楚**（AX 8 卡实测）：显式公式的**逐零点求和阶段**在 GPU 上只要
  ≈823 s（4.35×10⁸ 零点/秒，float64 complex128，相对偏差 6.5×10⁻¹⁴）；
  真正的瓶颈是**产生并认证 T = 10¹¹ 以下的 3.58×10¹⁰ 个零点**（论文用 Odlyzko–Schönage
  多点求值；本工作区的 mpmath 定位器按 165 s/零点 外推需约 2×10⁸ 核时）。
  ⇒ 下一步应集中在**零点的快速产生与严格认证**，而不是继续加 GPU。
- ✅ **零点生产与内核的前端已就绪并实测**（2026-12-06 夜）：
  双精度 Euler–Maclaurin 分支（t<1e4）+ Riemann–Siegel 分支 + 无掩码 HL 修正；
  前 200 个零点的残差 ≤ **1.47e-38**、定位误差 ≤ **5.68e-14**（40 dps 参照），
  生产高度段的最坏 Z 误差 **1.20e-8**（原掩码表 4.79e-7）。
  ⚠️ 生产扫描器必须带 `--t-min 1e4`（RS 主和在 t≲1e4 无效，见 legacy-unverified/）。

## 许可

MIT（见 `LICENSE`）。
