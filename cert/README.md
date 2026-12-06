# cert/ —— 数值证书生产器与校验器

| 文件 | 作用 | 状态 |
|---|---|---|
| `buthe_correction_term.py` | 认证 Büthe (6.11) 校正项的数值界：`1.03883·(x^{1/3} + x^{1/5} + 2 log(x)·x^{1/13}) ≤ 0.0116·√x`（10^12 ≤ x ≤ 10^19） | ✅ **本仓库自产**；输出 `buthe_correction_term.json`：实测界 0.01113013516644239860…，余量 4.6986e-4 |
| `verify_table1.py` | 把论文 PDF（arXiv:1511.02032v1，第 13/15 页）的表 1、表 2 文本抽取出来，与 `ButheCert/ButheTable1.lean` 的 31 行**逐行比对** | ✅ **VERDICT: MATCH**（31/31 行一致）；输出 `buthe_table1_verification.json` |
| `buthe-2018-tables-raw.txt` | 论文表 1/表 2 页面的原始文本抽取（核对脚本的输入） | ✅ |
| `buthe_table1.csv` / `buthe_table2.csv` | 表 1（ψ 界）/ 表 2（π\* 界）的机读转录（列为 `x,Mminus_x100,Mplus_x100`） | ✅ |
| `zeros_shard.py` | ζ 临界线零点分片求解：沿 Gram 点游走 + 区间内 Z 变号枚举 + 二分；输出 `part-<lo>-<hi>.npz`（列 `gamma` / `step` / `resid`） | ✅ 已在成都 Slurm 实测（前 200 个零点与 `mp.zetazero` 预言机**逐位一致**，残差 max 6.66e-22 / median 1.65e-22） |
| `validate_shard.py` | 以 `mp.zetazero` 为独立预言机逐条比对 + 残差审计 | ✅ |
| `reduce_shards.py` | 分片合并 + 索引连续性 + 计数一致性 + 单调性检查 → `merged.npz` | ✅ |
| `run_shard.slurm` | Slurm 作业模板（分区 `cdhcnormal`） | ✅ |

## 为什么零点管道不等于 Büthe 的表

Büthe 的「逐块 (mLo, mHi)」是论文 §3–§5 的**整个显式公式方法**
（平滑函数 ψ_{c,ε}、Logan 核 ℓ_{c,ε}、Odlyzko–Schönage 多点求值、插值定理、
舍入误差控制：论文自述舍入误差 ≤ 0.016、极值反算偏差 < 6×10⁻¹²），
零点用到 T = 10^11（约 4.3×10^10 个），**总机时约 1,200 小时 @ 2.27 GHz Xeon**
（仅最大区间 [5.12×10^18, 1.024×10^19] 就用了 290 小时、13 段求和）。
因此本目录提供的是该方法的**可验证前端**（零点生产与审计）+ **已发表结果的逐行核对**，
而不是整条链路的重新实现。
