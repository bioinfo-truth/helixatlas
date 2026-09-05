# 生产资格鉴定 — P4 冻结盲样 preregistration

Status: **frozen before outcomes**。
管线：P3 端到端（真实 mixture → 带权 sphere → read 计数 factor graph → commit K + 丰度比）。

## 1. 生产包络（本资格的定义边界）

- 任务：**真实双基因组 mixture 的最小基因组归属**——读 → 恢复 genome count K + 丰度比 r，
  只在 top 假设 posterior probability mass ≥ 0.95 时 commit。
- 输入：两个真实细菌基因组（ANI 与历史/已用面板 cluster-disjoint，且彼此 disjoint）；
  模拟 reads（read 100 / insert 210 / depth 20 / Phred Q40 替换 1e-4、无 indel）；
  每 genome 100kbp 窗口。
- 输出：K ∈ {1,2} 与 r 的排序后验 + commit 判定。

## 2. Heldout 材料协议（冻结）

- 从 assembly_summary 选 **2 个全新 genome**：排除历史 360 ∪ blind3 6；彼此 ANI
  disjoint（阈值沿用 `v21z.ANI_CLUSTER_THRESHOLD`）；新 seed。
- heldout 丰度臂：**r ∈ {2, 1/2}**（A-major 与 B-major 各一，均非 dev 臂 {1,1.2,3}；
  都是 r 分箱内的 bin，可精确恢复）。
- 材料 seed / 错误模型 / 探针分散沿用 P3。

## 3. Frozen gates

| gate | 内容 |
| --- | --- |
| G1 r=2 | commit K=2（k2 mass ≥ 0.95）且 top r = 2 |
| G2 r=1/2 | commit K=2 且 top r = 1/2 |
| G3 端到端 | 从 heldout reads 建带权 sphere（节点/短边 > 0） |
| G4 校准一致 | heldout 的 commit 与 P3 dev 的 r=3 commit 同方向、r=1 仍 abstain（回归） |

全部过 → 本包络内 `qualification_claimed = true`。

## 4. Frozen quantities

- r 分箱 {1/3, 1/2, 1, 2, 3}；均匀先验；commit 阈值 = posterior probability mass ≥ 0.95；
- 每臂 8 seeds；Q40 替换 1e-4；read 100 / insert 210 / depth 20。

## 5. Stopping rule

冻结 genome（accession + FASTA hash）、heldout 臂、gate、阈值、原语后才跑；跑一次；
失败 gate 原样公布，不改 heldout/阈值/原语；fixture 缺陷透明修正记 amendment。

## 6. 诚实边界

- 包络 = 模拟 reads（非真实 FASTQ）+ 双基因组 + 100kbp 窗口 + Q40 替换-only；
- K>2、indel 错误、全基因组、真实测序数据**不在本包络**，是后续扩展；
- 本资格只 claim 上述包络内的生产使用。
