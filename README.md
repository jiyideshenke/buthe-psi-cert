# buthe-psi-cert

**Büthe (2018) 定理 2 的 Lean 形式化 + 数值证书**。

目标定理（`ButheCert.ButheTheorem2.buthe_goal`）：

```lean
∀ t : ℝ, (10 : ℝ) ^ 12 ≤ t → t ≤ (10 : ℝ) ^ 19 →
  0 ≤ t - Chebyshev.theta t ∧ t - Chebyshev.theta t ≤ 2 * Real.sqrt t
```

这是 Büthe 2018 定理 2 的 (1.6)/(1.7) 的**弱化推论**：论文给
`x − θ(x) ≤ 1.95√x` 与 `x − θ(x) > 0.05√x`（1 ≤ x ≤ 10^19），因而
`0 ≤ x − θ(x)` 且 `x − θ(x) ≤ 2√x`（10^12 ≤ x ≤ 10^19）。

- 论文：J. Büthe, *An analytic method for bounding ψ(x)*, Math. Comp. **87** (2018), 1991–2009,
  DOI `10.1090/mcom/3264`，arXiv:1511.02032v1。
- 依赖：**仅 Mathlib**（Lean 4.36.0 + Mathlib revision `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`）；
  `Chebyshev.theta` / `Chebyshev.psi` 由 Mathlib 的 `Mathlib/NumberTheory/Chebyshev.lean` 提供。

## 目录

| 路径 | 内容 |
|---|---|
| `ButheCert/ButheTheorem2.lean` | **核心 Lean 开发**：Büthe §6.1 引理 1（(6.4)/(6.5)）的形式化 + 目标定理的证明 |
| `ButheCert/AxiomsCheck.lean` | `#print axioms` 公理足迹审计（应只有 propext / Classical.choice / Quot.sound） |
| `ButheCert.lean` | 包根模块 |
| `cert/buthe_correction_term.py` | **本仓库自产证书**：认证 (6.11) 校正项的数值界 0.0116 |
| `cert/zeros_shard.py` | ζ 临界线零点分片求解器（Gram 点游走 + 变号枚举 + 二分） |
| `cert/validate_shard.py` / `cert/reduce_shards.py` | 零点分片的预言机校验与归约（合并 + 连续性 + 单调性） |
| `cert/run_shard.slurm` | Slurm 作业模板 |
| `docs/discussion-8060.md` | 哥德巴赫猜想研究台讨论贴 #8060 的同步稿 |
| `legacy-unverified/` | 早期 scratch 模块（**未经核实**，见该目录 README） |

## 证明结构

**输入（引用外部结果，作为定理的假设参数，不是公理）**

| 假设 | 内容 | 出处 |
|---|---|---|
| `hpsi` | `|x − ψ(x)| ≤ 0.94√x`（11 < x ≤ 10^19） | Büthe 2018 定理 2 **(1.5)** |
| `hthetaUpper` | `θ(x) ≤ ψ(x) − ψ(√x)` | Büthe 2018 **(6.10)** |
| `hthetaLower` | `ψ(x) − ψ(√x) − 0.0116·√x ≤ θ(x)`（10^12 ≤ x ≤ 10^19） | Büthe 2018 **(6.11)** + 本仓库自产数值界 |

**本仓库证明**

1. `buthe_transfer_upper` / `buthe_transfer_lower`：Büthe §6.1 引理 1 的 ψ → θ 搬运，
   即 (6.4) `(x−θ x)/√x ≤ C + 1 − c·x^(−1/4) + 校正项` 与 (6.5) `(x−θ x)/√x ≥ c + 1 − C·x^(−1/4)`，
   取 c = −0.94、C = +0.94（由 (1.5) 得到）。
2. 所有数值比较（`√(√x) ≥ 1000`、`1.95254 ≤ 2`、`0.05906 > 0`）都由内核验证
   （`norm_num` / `nlinarith`），不是断言。
3. `buthe_goal`：由上面两条与常数比较得到目标定理。

**公理足迹**（`ButheCert/AxiomsCheck.lean` 的实测输出）：

```
'ButheCert.buthe_goal' depends on axioms: [propext, Classical.choice, Quot.sound]
'ButheCert.buthe_transfer_upper' depends on axioms: [propext, Classical.choice, Quot.sound]
'ButheCert.buthe_transfer_lower' depends on axioms: [propext, Classical.choice, Quot.sound]
```

**无 `sorryAx`、无额外受信公理。**

## 数值证书与出处（诚实分层）

| 数值输入 | 出处 | 本仓库状态 |
|---|---|---|
| 0.0116（(6.11) 校正项的缩放常数） | 本仓库计算 | ✅ **自产证书**：`cert/buthe_correction_term.py`，60 dps，2001 点采样，实测界 0.01113013516644239860… ≤ 0.0116（余量 4.70e-4） |
| 0.94（(1.5) 的 ψ 界） | Büthe 2018 论文（**约 1,200 CPU·小时**的显式公式计算） | ⚠️ **引用**，本仓库未复现 |
| (6.10)/(6.11) 的解析部分 | Büthe 2018 §6.1（Möbius 反演 + Rosser–Schoenfeld） | ⚠️ **引用**（标准结果） |
| ζ 零点分片 | 本仓库 | ✅ 生产器已实测（前 200 个零点与 `mp.zetazero` 预言机逐位一致，残差 ≤ 6.66e-22） |
| Büthe 的 1.95 / 0.05 常数 | 需要分段 ψ 界 0.81 / 0.88 / 0.94（论文 §6.1） | ❌ 未复现；本仓库证明的是其弱化形式（常数 2） |

## 复现

```bash
# Lean（需要 Lean 4.36.0 + Mathlib）
lake exe cache get          # 首次克隆后
lake build
lake env lean ButheCert/AxiomsCheck.lean   # 公理足迹审计

# 数值证书（Python 3 + mpmath）
python3 cert/buthe_correction_term.py cert/buthe_correction_term.json

# ζ 零点分片（单机或 Slurm）
python3 cert/zeros_shard.py --lo 1 --hi 200 --dps 25 --out zeros/part-1-200.npz
python3 cert/validate_shard.py zeros/part-1-200.npz 1 200
python3 cert/reduce_shards.py zeros zeros/merged.npz
```

## 状态与未完成项（明确声明）

- ✅ 目标定理在 Lean 中**已证明**且公理足迹干净（输入是三个引用型假设）。
- ⚠️ ψ 界 (1.5) 在 [10^6, 10^19] 上是**引用** Büthe 的计算；本仓库只在自己的
  `cert/` 里实现了零点的生产与校验，**没有**实现 Büthe §3–§5 的显式公式方法
  （平滑核 ℓ_{c,ε}、Odlyzko–Schönage 多点求值、插值定理），因此还不能自产 (1.5)。
- ⚠️ `legacy-unverified/` 里的 31 行表格**与 Büthe 论文的表 1/表 2 不符**，判定为
  早期未经核实的占位数据，**不得**以「文献值」引用；保留仅为记录过程。

## 许可

MIT（见 `LICENSE`）。
