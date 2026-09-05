# V23 带权 sphere — 第三次盲样 preregistration（§8.5）

Status: **frozen before outcomes**。
Representation prereg: `docs/v23-weighted-sphere-preregistration.md`（G1–G6 已冻结）。
Issue: https://github.com/bioinfo-truth/helixatlas/issues/126

## 1. Question

带权 sphere 图（统一表示：短边 + 长边 + 权）在**看不见答案的、genome-disjoint 的新
panel** 上，能否对每个基因组的自然精确重复，从模拟 reads 恢复：

1. **拷贝数 = 2**（flow ratio → round，top 拷贝数后验概率质量 ≥ 0.95 才 commit）；
2. **placement**（惰性 occurrence-lift 把落在圈里的 read 定到正确 occurrence）。

## 2. Panel 选择协议（冻结）

- 复用 `kmer_sphere_v23_blind2_source_selection.py` 的机制，**新 seed**；
- 排除集 = 历史 346 accession ∪ v21z ∪ v21z2 ∪ blind1 ∪ blind2 全部 accession；
- 逐候选：ANI 与历史/已接受候选 cluster-disjoint（阈值沿用 `v21z.ANI_CLUSTER_THRESHOLD`）；
- 每个接受基因组须有合法自然精确重复 locus（`find_natural_repeat`，2 拷贝、带 spacer、
  唯一 entrance/exit）；
- 面板大小 = 6 个 source genome；`inference_class = genome_disjoint_blind_qualification`。

## 3. 每个基因组的 frozen gates

| gate | 内容 |
| --- | --- |
| G1 图构建 | 从模拟 reads 建带权 sphere，节点 + 短边 > 0 |
| G2 拷贝数 | flow ratio 收敛到 2（round = 2） |
| G3 commit | top 拷贝数后验概率质量 ≥ 0.95 才 commit（否则 abstain） |
| G4 placement | 惰性 lift：向后 anchor 定 copy 2、向前 anchor 定 copy 1 |
| G5 歧义弃权 | 孤立圈上 read abstain（不误 placement） |
| G6 资源 | 图大小 = O(基因组长)，线性不穷举 |

全部 genome 过 G1–G6 才判整体 pass；任一失败 gate 原样公布。

## 4. Frozen quantities

- k = 20；read = 100；insert = 210（R2 起点 +110）；长边跨度 = 110；
- 全深度 depth = 32，每 depth 5 seeds，flow ratio 取 seed 平均；
- commit 阈值 = top 拷贝数后验概率质量 ≥ 0.95；
- 权 = 出现计数（multiset）；reference = 局部 1× 唯一 interior k-mer，
  repeat = 局部恰好 2× 的重复 k-mer。

## 5. Stopping rule

冻结 panel（accession + FASTA hash + locus + seed）、gate、阈值、原语后才跑 outcome；
跑一次；失败 gate 原样公布，不改 panel/阈值/原语；fixture/audit 缺陷透明修正并记
amendment，再跑一次接受重放。

## 6. 诚实边界

- `qualification_claimed: false`：这是 mechanism-level 盲样（同 blind1/blind2 约定）；
- reads 是模拟的（无测序错误）；每个 genome 只测一个自然重复 locus；
- **生产资格鉴定**（真实 metagenome mixture + 完整 factor graph）仍是独立开放 track，
  不在本 prereg 范围内。
