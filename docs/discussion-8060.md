> 本文件是研究台讨论贴 #8060 的**最终同步稿**（已作为该贴第 18 条评论发布）。
> 讨论贴：<https://github.com/CGandGameEngineLearner/goldbach-proofs/discussions/8060>

### 【最终同步】Büthe (2018) 定理 2 的条件式 Lean 形式化 + 数值证书前端

仓库：<https://github.com/jiyideshenke/buthe-psi-cert>

**已核实**
- Lean 4.36.0 + Mathlib：`buthe_goal` / `buthe_1_6` / `buthe_1_7` 编译通过；14 条 `#print axioms` 全为 `[propext, Classical.choice, Quot.sound]`。
- 论文表 1 的 31 行与已发表版（arXiv:1511.02032**v2**）逐行比对 **31/31 一致**。
- (6.11) 校正项常数 0.0116 / 0.0112 / 0.0075 由仓库自产。

**边界**：三条定理都是**条件式**（ψ 界 (1.5) 与 (6.10)/(6.11) 是假设参数，未自产）；
ψ_{c,ε} 三路对拍在 x=10⁴ 处差 85（尾项界 6.1），T=10¹¹ 零点表未产生。

**更正（本条取代此前各条长同步稿）**
- 论文引用应为 **v2**（= Math. Comp. 87 (2018)）；v1 不可引用。
- 已发表版 (6.5) **没有** `c·x^(−3/8)` 项，此前说「比 v1 多一项」是错的。
- `buthe_1_6` 原先带一个方向写反且未使用的假假设，已删除并重编，公理足迹不变。
- 「31 行表 1 是占位数据」的早期判断是错的（比对错了表 2）。

细节见仓库 `README.md` 与 `cert/README.md`。
