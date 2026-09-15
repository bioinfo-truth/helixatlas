# 生产包络 — F29 提高 reads 恢复低丰度种 gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

F27/F28 用 500k reads 在真实样本 `ERR16080110` 上恢复了 **68 个 exact 种**。低丰度种因
覆盖不足无法组装。F29 把 reads 从 500k 提到 **1M**（2×），期望恢复更多低丰度种。

## 材料（frozen）

- reads：`data/ncbi/production_f3_metagenome/meta_R1.fastq.gz`（2.55M reads），reservoir
  抽 **1M reads**（seed 7）。
- 参考面板：`data/ncbi/production_f24_gut/manifest.json`（3331 个 UHGG v2 物种代表）。

## 方法（frozen）

1. `int_unitigs(reads, k=25, min_support=2, min_len=500)` → `dedup_unitigs`；缓存
   `data/meta_unitigs_1m_cache.json`；
2. 分片 3331 命名（复用 F28 `_name`）→ 三档归因；
3. genome-size 归一丰度（复用 F28 逻辑）+ 与 F27 基线（4097 unitig / 68 exact 种）对比。

## Gates

| gate | 内容 |
| --- | --- |
| G1 组装 | unitig ≥ 5000（F27 为 4097） |
| G2 恢复 | exact 种数 ≥ 80（F27 为 68） |
| G3 诚实 | peak RSS ≤ 12GB，`qualification_claimed=false` |

## 诚实边界

- 真实样本覆盖浅是硬约束：2× reads 只能逐步逼近，不承诺「恢复全部低丰度种」；
- `int_unitigs` 超线性，1M 真实 reads 组装预期 ~2–3h（背景跑）。
