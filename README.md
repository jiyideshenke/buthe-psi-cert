# buthe-psi-cert

**Büthe (2018) 定理 2 的条件式 Lean 形式化 + 数值证书前端**

仓库：<https://github.com/jiyideshenke/buthe-psi-cert>

## 结论

| 定理 | 陈述（10^12 ≤ x ≤ 10^19） | 状态 |
|---|---|---|
| `ButheCert.buthe_goal` | `0 ≤ x − θ(x) ∧ x − θ(x) ≤ 2·√x` | ✅ 已证（条件式） |
| `ButheCert.buthe_1_6` | `x − θ(x) ≤ 1.95·√x` | ✅ 已证（条件式） |
| `ButheCert.buthe_1_7` | `x − θ(x) > 0.05·√x` | ✅ 已证（条件式） |

**「条件式」的含义**：三条定理的解析输入 —— Büthe 的 ψ 界 (1.5) 与 (6.10)/(6.11) —— 都是**定理的假设参数**，
不是公理；本仓库**没有**自产 (1.5) 的数值认证 ⇒ 这不是无条件证明。

- 论文：J. Büthe, *An analytic method for bounding ψ(x)*, Math. Comp. **87** (2018), 1991–2009，
  DOI `10.1090/mcom/3264`，**arXiv:1511.02032v2（= 已发表版）**。
  论文自述 v1 的引理 1 有审稿人指出的错误，**v1 不可引用**。
- 依赖：**仅 Mathlib**（Lean 4.36.0 + Mathlib revision `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`）。
  `Chebyshev.theta` / `Chebyshev.psi` 取自 Mathlib；`ButheCert.buthe_theta_eq_sum_Icc` 把 θ 的口径钉死为
  研究台冻结陈述里的素数对数和（`∑ p ∈ Finset.Icc 0 ⌊x⌋₊ with Nat.Prime p, Real.log ↑p`）。

## 目录

| 路径 | 内容 |
|---|---|
| `ButheCert/ButheTheorem2.lean` | Büthe §6.1 引理 1（(6.4)/(6.5)）的 ψ→θ 搬运 + `buthe_goal` |
| `ButheCert/ButheConstants.lean` | 分段 ψ 界（±0.88 / ±0.94）+ 校正项 ⇒ `buthe_1_6`、`buthe_1_7` |
| `ButheCert/ButheTable1.lean` | 已发表的表 1（31 行 ψ 界）与闭事实（有序、mHi ≤ 94、倍增链、覆盖 [10^10, 10^19]） |
| `ButheCert/ButheTail{11,5e11,1e12}.lean` | 低段验证后剩余的 28 / 26 / 24 行尾界归约 |
| `ButheCert/AxiomsCheck.lean` | `#print axioms` 公理足迹审计 |
| `ButheCert.lean` | 包根模块 |
| `docs/buthe-1-7-spec.md` | (1.7) 的实现记录与 Lean 坑清单 |
| `docs/discussion-8060.md` | 研究台讨论贴 #8060 的最终同步稿 |
| `cert/` | 数值证书生产器与校验器（逐文件实测见 `cert/README.md`） |
| `legacy-unverified/` | 已作废、**不可引用**的中间产物 |
| `scripts/` | 构建、公理审计与发布脚本 |

## 证明结构

**输入（引用外部结果，作为假设参数）**

| 假设 | 内容 | 出处 |
|---|---|---|
| `hpsi` | `|x − ψ(x)| ≤ 0.94·√x`（Lean 中取 10^6 ≤ x ≤ 10^19） | Büthe (1.5) |
| `hthetaUpper` | `θ(x) ≤ ψ(x) − ψ(√x)` | Büthe (6.10) |
| `hthetaLower` | `ψ(x) − ψ(√x) − 0.0116·√x ≤ θ(x)`（10^12 ≤ x ≤ 10^19） | Büthe (6.11) + 本仓库自产数值界 |

**本仓库证明**

1. `buthe_transfer_upper` / `buthe_transfer_lower`：ψ → θ 搬运（(6.4)/(6.5)），取 c = −0.94、C = +0.94。
2. `buthe_goal`：0.94 + 1 + 0.00094 + 0.0116 = 1.95254 ≤ 2；下界 −0.94 + 1 − 0.00094 = 0.05906 > 0。
3. `buthe_1_6`：两段取用 —— [10^12, 32·10^12] 用 ψ 界 ±0.88 + 校正项 0.0112·√x
   （0.88 + 1 + 0.00088 + 0.0112 = 1.89208 ≤ 1.95）；[32·10^12, 10^19] 用 ±0.94 + 0.0075·√x
   （0.94 + 1 + 0.00047 + 0.0075 = 1.94797 ≤ 1.95）。
4. `buthe_1_7`：已发表版 (6.5) 是 `(x − θ(x))/√x ≥ c + 1 − C·x^(−1/4)`（**没有** `c·x^(−3/8)` 项，
   也没有 `(C+1)`），给出 1 − 0.88 − 0.00088 = 0.11912 与 1 − 0.94 − 0.00047 = 0.05953；
   本实现用**略弱**假设 `θ(x) ≤ ψ(x) − ψ(√x) + ψ(x^(1/4))`（由 (6.10) 与 ψ ≥ 0 推出），
   得 0.11724 / 0.05856，仍 > 0.05。
5. 所有数值比较由内核验证（`norm_num` / `nlinarith`），不是断言。

**公理足迹**（`ButheCert/AxiomsCheck.lean` 实测）：14 条 `#print axioms` 全部为
`[propext, Classical.choice, Quot.sound]`；`PsiLowerReduction.butheTable1_rows_ok` **不依赖任何公理**
（纯内核判定）⇒ 无 `sorryAx`、无额外受信公理。六个模块 `lean` 全部 rc=0。

## 数值证书与出处（分层标注）

| 数值输入 | 出处 | 本仓库状态 |
|---|---|---|
| (6.11) 校正项常数 0.0116 / 0.0112 / 0.0075 | 本仓库计算 | ✅ **自产**（`cert/buthe_correction_term.py`，60 dps，每段 2001 点采样：全段 0.01113013516644239860… ≤ 0.0116；段 C 0.00604739611299816371… ≤ 0.0075） |
| 表 1 的 31 行 ψ 界 | Büthe 2018 表 1 | ✅ **与论文表 1 逐行机器比对 31/31 一致**（`cert/verify_table1.py` ⇒ VERDICT: MATCH，用 v1 抽取文本；另用 **v2（已发表版）** 文本独立比对，31/31 一致）；表值本身的数值认证是 Büthe 的（显式公式，零点用到 T=10^11，约 1,200 CPU·小时），**本仓库未重新认证** |
| ψ 界 0.94·√x（(1.5)） | 同上 | ⚠️ **引用**，未复现 |
| (6.10)/(6.11) 的解析部分 | Möbius 反演 + Rosser–Schoenfeld | ⚠️ **引用**（标准结果） |
| ζ 零点分片与求值内核 | 本仓库 | ✅ 前 200 个零点与 `mp.zetazero` 逐位一致（分片残差 ≤ 6.66e-22；40 dps 标定残差 ≤ 1.47e-38、定位误差 ≤ 5.68e-14）；生产高度段最坏 Z 误差 1.20e-8 |

## 复现

```bash
# Lean（需要 Lean 4.36.0 + Mathlib；勿跑 lake update，会解除固定 revision）
lake exe cache get
lake build
lake env lean ButheCert/AxiomsCheck.lean   # 公理足迹审计

# 数值证书（Python 3 + mpmath）
python3 cert/buthe_correction_term.py cert/buthe_correction_term.json
python3 cert/verify_table1.py                      # 表 1 与论文逐行核对
python3 cert/calibrate_200.py --n 200 --dps 40 --out cert/calibrate_200.json

# ζ 零点分片（单机或 Slurm）
python3 cert/zeros_shard.py --lo 1 --hi 200 --dps 25 --out zeros/part-1-200.npz
python3 cert/validate_shard.py zeros/part-1-200.npz 1 200
python3 cert/reduce_shards.py zeros zeros/merged.npz
```

其余脚本（内核误差定标、Gram 扫描、双精度内核、标定实验）见 `cert/README.md`；构建与审计也可用
`scripts/build_lean.sh`、`scripts/audit_axioms.sh`。

## 状态与未完成项

- ✅ 三条定理（`buthe_goal` / `buthe_1_6` / `buthe_1_7`）在 Lean 中已证，公理足迹干净；**均为条件式**。
- ✅ 已发表表 1（31 行）已进入 Lean 包并与 v2 文本 31/31 一致；三个尾块模块给出 [10^12, 10^19] 的尾界归约。
- ⚠️ ψ 界 (1.5) 仍是**引用**。方法本体已按 arXiv:1410.7015 的逐字定义实现（`cert/buthe_psi_ce.py`：
  ℓ_{c,ε}、η_{c,ε}、λ_{c,ε}、ψ_{c,ε}、M_{x,c,ε} 与显式公式），零点生产与认证的前端也已就绪；
  **未完成**：ψ_{c,ε} 三路对拍在 x=10^4 处差 85（尾项界 6.1）、Odlyzko–Schönage 多点求值与插值定理未实现、
  T=10^11 的零点表未产生 ⇒ (1.5) 仍不能自产。
- ✅ 瓶颈已定位：显式公式的**逐零点求和**在 GPU 上只需 ≈823 s（4.35×10^8 零点/秒，相对偏差 6.5×10⁻¹⁴）；
  真正的瓶颈是**产生并认证 T=10^11 以下的零点**（float64 内核外推 612–740 GPU·h，双精度内核 10,233 GPU·h，均为单卡）。
- ⚠️ 生产扫描器必须带 `--t-min 1e4`（Riemann–Siegel 主和在 t ≲ 10^4 无效；更低高度走 Euler–Maclaurin 分支）。
- 逐文件实测数据、否证实验与踩坑清单见 `cert/README.md`。

## 许可

MIT（见 `LICENSE`）。
