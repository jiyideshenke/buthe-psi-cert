# legacy-unverified（早期未核实数据，仅作过程记录）

本目录的文件是本项目早期的 scratch 模块：

- `ButheTable1.lean`：一张 31 行表格（`x` / `mLo` / `mHi`），声称是 Büthe 论文表 1 的
  「文献值」，并据此推出 `-(0.94·√x) ≤ ψ x − x`。
- `ButheTail11.lean` / `ButheTail5e11.lean` / `ButheTail1e12.lean`：区间尾块与覆盖推理。

**核对结论（2026-12-06，论文原文 arXiv:1511.02032v1）**：这 31 行数值与论文的表 1 / 表 2
**不一致**（例如论文表中 8×10^14 一行为 −.87 / .95），因此它们是**未经核实的占位数据**，
不是已发表的表值。

这些文件因此被移出 `ButheCert/`，不参与 `lake build`，**也不得**作为「文献值」对外引用。
当前仓库的正式内容是 `ButheCert/ButheTheorem2.lean`（已编译、公理足迹干净）。
