# legacy-unverified（目录已清空，仅保留本说明）

本目录最初存放早期 scratch 模块。2026-12-06 的核对结论：

- `ButheTable1.lean` 的 31 行 `(x, mLo, mHi)` **就是 Büthe 2018 论文表 1 的已发表数值**，
  已用 `cert/verify_table1.py` 与论文 PDF 逐行机器核对（VERDICT: MATCH，31/31 一致）。
  ⇒ 该模块已**提升**为 `ButheCert/ButheTable1.lean`（正式模块，编译通过、审计干净）；
  三个尾块模块同理提升为 `ButheCert/ButheTail*.lean`。
- 本目录内已不再保留 `.lean` 源文件；副本归档在工作区
  `work/proof-work/buthe-psi-cert/legacy-copies/`。

**注意**：表值本身的数值认证是 Büthe 的（显式公式，零点用到 T = 10^11，约 1,200 CPU·小时），
本仓库做的是**与已发表论文的逐行核对**，不是重新认证。
