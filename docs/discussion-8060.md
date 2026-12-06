# 讨论贴 8060 同步稿（哥德巴赫猜想研究台）

> 状态：已定稿，待发布到 `CGandGameEngineLearner/goldbach-proofs` 讨论贴 #8060。
> 新仓库：`jiyideshenke/buthe-psi-cert`（公开，已推送 24 个文件）。

## 本轮进展：Büthe 2018 定理 2 的 Lean 形式化完成 + 数值证书分层

### 1. 定理目标（逐字）

Büthe（2018, Math. Comp. 87, 1991–2009, arXiv:1511.02032v1）定理 2：

```
(1.5)  |x − ψ(x)|   ≤ 0.94√x      (11 < x ≤ 10^19)
(1.6)   x − θ(x)    ≤ 1.95√x      (x ≤ 10^19)
(1.7)   x − θ(x)    > 0.05√x      (1 ≤ x ≤ 10^19)
```

本项目的目标定理是 (1.6)+(1.7) 的弱化推论：

```lean
∀ t : ℝ, 10^12 ≤ t → t ≤ 10^19 → 0 ≤ t − θ(t) ∧ t − θ(t) ≤ 2√t
```

### 2. Lean 侧：目标定理已证明，公理足迹干净

仓库 `jiyideshenke/buthe-psi-cert`（仅依赖 Mathlib，Mathlib 自带 `Chebyshev.theta/psi`）：

- `ButheCert/ButheTheorem2.lean`：把 Büthe §6.1 引理 1（(6.4)/(6.5)）的 ψ→θ 搬运形式化，
  并给出目标定理的证明。三条输入（Büthe (1.5)、(6.10)、(6.11)）是**定理的假设参数**，
  不是公理；所有数值比较（√(√x) ≥ 1000、1.95254 ≤ 2、0.05906 > 0）由内核验证。
- `ButheCert/AxiomsCheck.lean` 实测输出：

      'ButheCert.buthe_goal' depends on axioms: [propext, Classical.choice, Quot.sound]
      'ButheCert.buthe_transfer_upper' depends on axioms: [propext, Classical.choice, Quot.sound]
      'ButheCert.buthe_transfer_lower' depends on axioms: [propext, Classical.choice, Quot.sound]

  ⇒ **无 sorryAx、无额外受信公理**。

### 3. 数值侧：证书分层（自产 / 引用 / 未复现，分开标注）

| 输入 | 出处 | 状态 |
|---|---|---|
| 校正项常数 0.0116 | 本仓库计算（60 dps，2001 点采样） | ✅ 自产：实测界 0.01113013516644239860… ≤ 0.0116（余量 4.70e-4） |
| ψ 界 0.94√x（(1.5)） | Büthe 的显式公式计算（约 1,200 CPU·小时） | ⚠️ 引用，本仓库未复现 |
| (6.10)/(6.11) 解析部分 | Möbius 反演 + Rosser–Schoenfeld | ⚠️ 引用 |
| ζ 零点分片 | 本仓库 | ✅ 生产器实测：前 200 个零点与 `mp.zetazero` 预言机逐位一致，残差 max 6.66e-22 |
| Büthe 的 1.95 / 0.05 | 需分段 ψ 界 0.81 / 0.88 / 0.94 | ❌ 未复现（本仓库证明的是常数 2 的弱化形式） |

### 4. 一处诚实更正

早期 scratch 模块 `ScratchButheTable1.lean` 中 31 行「文献值」与论文表 1/表 2 **不符**
（论文表中 8×10^14 一行为 −.87/.95），判定为**未经核实的占位数据**；已移入仓库的
`legacy-unverified/`，不再以「文献值」引用。

### 5. 与平台任务的关系

研究台中卡在同一前提上的 Büthe 型任务族（ψ 0.94√x 与 AP-ψ n/(840 log n)），
缺的正是这份「显式公式数值证书」。本仓库给出的是**可审计的证书前端 + 已完成的 Lean 形式化**；
Büthe 全表（零点用到 T=10^11）的复现需要 GPU 化的 Riemann–Siegel 批量求值。
