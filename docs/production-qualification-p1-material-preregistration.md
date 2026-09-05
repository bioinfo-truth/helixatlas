# 生产资格鉴定 — P1 材料 preregistration

Status: **frozen before outcomes**。
Track: 生产资格鉴定（把 `qualification_claimed` 从 false 翻 true 的最后一条 track）。
阶段：P1 真实 mixture 材料（P2 factor-graph 覆盖层、P3 端到端、P4 冻结盲样随后）。

## 1. 任务（材料要支撑什么）

真实两基因组 mixture 的**最小基因组归属**：读 → 建带权 sphere → 排序后验 → commit
genome count `K` + 丰度比（posterior probability mass ≥ 0.95）。

P1 只冻结并物化**输入材料**（两个真实基因组 + 带错误 reads + 已知丰度比 + seed），
不做推断（推断是 P2/P3）。

## 2. Frozen 材料

| 项 | 值 |
| --- | --- |
| genome A | `GCF_000022565.1`（Acidobacterium capsulatum ATCC 51196），单 contig 4,127,356 bp |
| genome B | `GCF_001687625.2`（Planococcus maritimus），单 contig 3,280,721 bp |
| A fasta path / sha256 | `data/ncbi/v21z2_natural_repeat/.../GCF_000022565.1_ASM2256v1_genomic.fna.gz` / `c17f8d7a…` |
| B fasta path / sha256 | `data/ncbi/v21z2_natural_repeat/.../GCF_001687625.2_ASM168762v2_genomic.fna.gz` / `225defca…` |

两基因组跨门（Acidobacteria vs Firmicutes），物种特异 k-mer 无共享（材料化时逐条验证）。

## 3. Frozen read 模拟

| 项 | 值 |
| --- | --- |
| read 长 / insert | 100 / 210（R2 起点 +110） |
| 模拟窗口 | 每个 genome 取 contig 前 100,000 bp（各一个窗口） |
| depth | 20（`n_reads = depth × 总窗口长 / 100`，每个 read 以概率 `r/(r+1)` 取自 A，否则 B） |
| 错误模型 | 每碱基替换，Phred Q=40，错误率 `10^(-Q/10)=1e-4`（`materialize_noisy`，仅替换、无 indel） |
| 丰度臂 | r ∈ {1, 3}；每臂 8 seeds |

## 4. Frozen seed

- 材料 seed：`2026090600`；
- 每臂 seed 基座：`material_seed + 1000×i`（i=0..7）。

## 5. 材料化产物（P1 交付）

1. 本 prereg；
2. 材料化 runner：确定性生成 mixture reads，逐条验证「A 特异 k-mer 不在 B、B 特异
   k-mer 不在 A」，输出 A-unique / B-unique k-mer 的 flow 计数（**仅 sanity**：验证
   flow ratio ≈ r，不做推断）；
3. machine-readable 材料契约（genome 哈希 + 窗口 + 错误模型 + seed + 各臂 flow 计数）。

## 6. Stopping rule

冻结 genome / 窗口 / 错误模型 / 丰度 / seed 后才跑；跑一次；P1 的 flow 计数是**材料
sanity**，不是资格 gate——资格 gate 在 P4 才冻结。

## 7. 诚实边界

- 窗口 = 每 genome 前 100kbp（不是全基因组），全基因组是后续 scale-up；
- 错误模型仅替换（无 indel），indel 是第一期之后的扩展；
- `qualification_claimed: false`（P1 是材料，不 claim 资格）。
