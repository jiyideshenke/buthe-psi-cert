# Büthe (2018) (1.7) — 实现记录（已完成）

**状态：已实现** ✅ — ButheCert.buthe_1_7（x − θ(x) > 0.05·√x，10^12 ≤ x ≤ 10^19）
于 2026-12-06 16:55 编译通过，公理足迹 [propext, Classical.choice, Quot.sound]。
实现在 ButheCert/ButheConstants.lean 的 ButheCert.transfer_lower_at 与 ButheCert.buthe_1_7。

本文件保留为**实现记录与踩坑清单**（对下一轮写同类 Lean 代码有用）。

## 实际用到的链

已发表版 (6.5) 的解析输入是 (6.10) 的**另一侧**：

    θ(x) ≤ ψ(x) − ψ(√x) + ψ(x^(1/4))

（注意方向：下界 x−θ(x) 需要 θ 的**上**侧；上界 (6.4) 需要 θ 的**下**侧。
第一次实现把方向写反了，是本轮真正的 bug。）

以 v = √x、u = √(√x) = x^(1/4)、w = √u = x^(1/8)：

    x − θ(x) ≥ (x − ψ(x)) + ψ(√x) − ψ(u)
             = A + v − B − u + C'
    A  = R_psi(x)·v          B = R_psi(√x)·u          C' = R_psi(u)·w

再用 u ≤ v/xmin（来自 xmin·u ≤ v）与 w ≤ u（需 w ≥ 1，即 u ≥ 1）：

    x − θ(x) ≥ v·(1 − C − L − 2·C·L)        with L = 1/xmin

| range | C | L | lower bound |
|---|---|---|---|
| [10^12, 32·10^12] | 0.88 | 1/1000 | 1 − 0.88 − 0.001 − 2·0.88·0.001 = **0.11724** |
| [32·10^12, 10^19] | 0.94 | 1/2000 | 1 − 0.94 − 0.0005 − 2·0.94·0.0005 = **0.05856** |

both > 0.05 ⇒ Büthe's (1.7).

## Lean 坑清单（实测踩到）

1. **Real.sqrt_le_sqrt** 只收**一个**显式参数（不等式本身），两端点隐式。
2. **Real.le_sqrt** 先收非负假设、再给 iff ⇒ (Real.le_sqrt h).mpr … 会报 "Invalid field mpr"。
3. **rw [Real.le_sqrt h] 会连锁重写**（外层改完又改内层：1 ≤ √(√x) 被改成 1 ≤ x）。
4. **除法引理方向**：le_div_iff₀ (hc : 0 < c) : a ≤ b / c ↔ a * c ≤ b；
   div_le_iff₀ (hc : 0 < c) : a / c ≤ b ↔ a ≤ b * c。
5. **原子同形（最关键）**：linarith / nlinarith 把两个不透明项的乘积当作**单个原子**，
   于是 -(C) * L * √x 与 -(C * L * √x) 是**不同原子** ⇒ 假设与目标必须逐字符同形。
6. **mul_nonneg 要的是 0 ≤ a**，不是 −C ≤ a ⇒ 必须写成 (Rpsi x + C) * √x ≥ 0 这种形式。
7. **nlinarith 不能由 w² ≥ 1000 推出 w ≥ 1** ⇒ 用 Real.sqrt_le_sqrt 的单调性拿 1 的链。
8. **含幂的项（10 ^ 2）要用 nlinarith**（linarith 不处理幂）。
9. **真正的数学 bug**：下界搬运需要 θ(x) ≤ ψ(x) − ψ(√x) + ψ(x^(1/4))，
   第一次写成了反方向 ⇒ 结论方向相反，nlinarith 直接失败。
