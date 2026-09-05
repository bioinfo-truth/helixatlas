# 生产资格鉴定 — P4 冻结盲样 findings

Status: **qualification claimed within the defined envelope**。

## 1. Heldout（frozen before outcomes）

- 2 个全新 genome（ANI 与历史 376 ∪ blind1/2/3 全 disjoint，彼此跨属）：
  - `GCF_002005405.1` Jeotgalibaca dankookensis
  - `GCF_041200005.1` Leptotrichia rugosa
- heldout 丰度臂 r ∈ {2, 1/2}（均非 dev 臂 {1,1.2,3}）；回归臂 r ∈ {1,3}。
- 材料 seed `2026090800`。

## 2. 结果（8 seeds，G1–G4 全过）

| 臂 | 期望 r | 信号 read（A/B） | avg K=2 mass | top r | 判定 |
| --- | --- | --- | --- | --- | --- |
| r=2 | 2 | 1081 / 575 | 1.0 | 2 | **commit K=2** ✓ |
| r=1/2 | 1/2 | 535 / 1126 | 1.0 | 1/2 | **commit K=2** ✓ |
| r=1（回归） | 1 | 810 / 846 | 0.0 | 1 | abstain ✓ |
| r=3（回归） | 3 | 1226 / 420 | 1.0 | 3 | commit ✓ |

G3 端到端建图（节点 ~206k，短边 ~207k）✓。

## 3. 结论

带权 sphere + 惰性 lift + 丰度 factor graph 的完整管线，在**看不见答案的 heldout 真实
双基因组 mixture** 上，正确恢复 genome count K=2 与丰度比（r=2 与 r=1/2 两方向），
commit 在 posterior probability mass ≥ 0.95，1:1 正确 abstain。

**本包络内 `qualification_claimed = true`**。

## 4. 包络边界（诚实声明）

本资格只覆盖 prereg 定义的包络：

- 输入 = **模拟 reads**（read 100 / insert 210 / depth 20 / Phred Q40 替换 1e-4、无 indel），
  非真实 FASTQ；
- **双基因组**、每 genome 100kbp 窗口；
- 任务 = 最小基因组归属（K + 丰度比）。

**不在本包络**（后续扩展）：K>2、indel 错误、全基因组、真实测序数据、真实宏基因组
复杂度。这些需要各自的材料 + prereg + 资格，不能由本结果外推。

## 5. 交付顺序

P1 材料 → P2 覆盖层 → P3 端到端 → **P4 冻结盲样（qualification claimed）**，生产资格
track 完整闭环走完。
