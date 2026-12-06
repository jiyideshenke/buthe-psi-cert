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

## 2026-12-06 夜新增：两份**不可用**的零点表

`gb_6e4.json` / `gb_6e4_zeros.npy` 是用生产扫描器 `cert/gpu_gram_block.py` 从 t=14 起扫的，
但该扫描器用 **Riemann–Siegel 主和**求 Z，而 RS 主和在 t ≲ 10^4 **无效**：
与 mpmath 的零点相比偏差最大 **10.9**。这两份文件因此**作废**，只作留档，不得当作数据使用。
正确做法：生产扫描器一律带 `--t-min 1e4`，低于 10^4 的零点走
`cert/gram_em_scan.py`（双精度 Euler–Maclaurin 分支）。
