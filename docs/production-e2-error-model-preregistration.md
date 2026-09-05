# 生产包络扩展 — E2 错误模型 preregistration

Status: **frozen before outcomes**。
基础：P4 的双基因组包络 + P4 heldout 基因组（Jeotgalibaca + Leptotrichia）。

## 1. 目标

把模拟 read 错误模型从「均匀 Q40 仅替换」升级为更真实：
- **位置依赖 Phred**（Illumina 式 tail：前 80bp Q40、后 20bp Q30）；
- **插入 + 删除**（各 1e-5/base，shift 下游 k-mer frame）。

验证 read 计数 factor graph 在此模型下仍正确 commit/abstain（鲁棒性）。

## 2. Frozen 错误模型

| 项 | 值 |
| --- | --- |
| 替换 | 位置依赖率 `10^(-Q(pos)/10)`；Q(pos)=40（pos<80）、30（pos≥80） |
| 插入 | 每碱基 1e-5（Poisson） |
| 删除 | 每碱基 1e-5（Poisson） |
| read 长 / insert | 100 / 210（不变） |

模块：`helixatlas_path/read_errors.py`（`apply_read_errors` + `illumina_q_profile`）。

## 3. Frozen 臂与 gates（P4 heldout 基因组）

| gate | 内容 |
| --- | --- |
| G1 r=2 | commit K=2（k2 mass ≥ 0.95）且 top r=2 |
| G2 r=1/2 | commit K=2 且 top r=1/2 |
| G3 r=1 | abstain（k2 mass < 0.95） |
| G4 r=3 | commit K=2（回归，同方向） |

每臂 8 seeds；material seed `2026091100`；探针分散沿用 P3/P4。

## 4. Stopping rule

冻结错误模型 / 臂 / 阈值后才跑；跑一次；失败 gate 原样公布；缺陷透明修正记 amendment。

## 5. 诚实边界

- `qualification_claimed` 仍只覆盖 P4 包络（Q40 替换-only）；E2 是揭示开发，验证鲁棒性，
  不 claim 新资格；
- 错误模型仍是模拟（非真实 FASTQ），indel 率取 1e-5 是 Illumina 上沿；
- 全基因组、真实 reads 是 E3。
