# 生产包络 — F27 真实宏基因组端到端归因 gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机（F-ladder 的 F3 定义性验收）

F14 的真实样本端到端卡在「深度不足（30k = 1.2%）+ 面板不足（84% unattributed）」。
F24 已解决面板（3331 基因组，覆盖 99.12%），F26/naming 已解决阈值（三档 + 无阈值 profile）。
F27 把这两者接上，在真实未知组成样本 `ERR16080110` 上跑通 **组装 → 命名 → 丰度**。

## 材料（frozen）

- reads：`data/ncbi/production_f3_metagenome/meta_R1.fastq.gz`（2.55M reads），reservoir
  抽 **500k reads**（seed 7，16× F14 的 30k）。
- 参考面板：`data/ncbi/production_f24_gut/manifest.json`（3331 个 UHGG v2 物种代表）。

## 方法（frozen）

1. `int_unitigs(reads, k=25, min_support=2, min_len=500)` → `dedup_unitigs`；缓存到本地；
2. 分片 3331 面板（12 片 × ~300，stride 13），逐片建库→累加每条 unitig 的 support（并集
   语义）→ 释放；
3. 每条 unitig 用 `classify_tiers(matched, profile, exact=0.95, near=0.50)` 分三档；
4. 报告：每档计数、exact/near 的丰度（unitig 数/种）、unknown 的 top-K 候选。

## Gates

| gate | 内容 |
| --- | --- |
| G1 组装 | ≥ 500 条 unitig ≥500bp（F14 在 30k reads 下 max 仅 366bp） |
| G2 归因 | nameable（matched≥10）unitig 中 exact+near 占比 ≥ 50% |
| G3 诚实 | unknown 档报 top-K 候选（不强制单 top），`qualification_claimed=false` |

## 诚实边界

- 真实宏基因组物种多样、单样本覆盖浅：只承诺「把可恢复的部分归因 + 诚实报未知」，不承诺
  全归因；
- 参考面板仍是 UHGG v2 的 3331 合格子集（非全部肠道物种）；
- `qualification_claimed` 仍只覆盖 P4 双基因组包络。
