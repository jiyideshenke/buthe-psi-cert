# cert/ —— 数值证书生产器与校验器

| 文件 | 作用 | 状态 |
|---|---|---|
| `buthe_correction_term.py` | 认证 Büthe (6.11) 校正项的数值界：`1.03883·(x^{1/3}+x^{1/5}+2 log(x)·x^{1/13}) ≤ 0.0116·√x`（10^12 ≤ x ≤ 10^19） | ✅ **本仓库自产**；输出 `buthe_correction_term.json`：实测界 0.01113013516644239860…，余量 4.6986e-4 |
| `zeros_shard.py` | ζ 临界线零点分片求解：沿 Gram 点游走 + 区间内 Z 变号枚举 + 二分；输出 `part-<lo>-<hi>.npz`（列 `gamma` / `step` / `resid`） | ✅ 已在成都 Slurm 实测（前 200 个零点与 `mp.zetazero` 预言机**逐位一致**，残差 max 6.66e-22 / median 1.65e-22） |
| `validate_shard.py` | 以 `mp.zetazero` 为独立预言机逐条比对 + 残差审计 | ✅ |
| `reduce_shards.py` | 分片合并 + 索引连续性 + 计数一致性 + 单调性检查 → `merged.npz` | ✅ |
| `run_shard.slurm` | Slurm 作业模板（分区 `cdhcnormal`） | ✅ |

## 为什么零点管道不等于 Büthe 的表

Büthe 的「逐块 (mLo, mHi)」是论文 §3–§5 的**整个显式公式方法**
（平滑函数 ψ_{c,ε}、Logan 核 ℓ_{c,ε}、Odlyzko–Schönage 多点求值、插值定理、
舍入误差控制），零点用到 T = 10^11（约 4.3×10^10 个），**总机时约 1,200 小时 @ 2.27 GHz Xeon**。
因此本目录提供的是该方法的**可验证前端**（零点生产与审计），而不是整条链路。
