# 生产包络扩展 — E3 真实 reads preregistration

Status: **frozen before outcomes**。

## 1. 目标

把管线从「模拟 reads」换成**真实测序 reads**：真实 FASTQ + 真实 Phred 质量 + 真实错误 +
真实 insert size。验证 alignment-free 的 read 计数机制在真实数据上仍「看见」目标基因组。

## 2. 材料（frozen）

- 参考基因组：`GCF_025151535.1`（Segatella copri DSM 18205，已在 `data/`）；
- 真实 reads：ENA run `SRR14935755`（R1 + R2，~36MB），Segatella copri DSM 18205 的真实
  paired-end 测序；
- 阴性对照：`GCF_041200005.1`（Leptotrichia rugosa，P4 heldout）的 unique k-mer。

## 3. 方法（frozen）

1. 从 Segatella 参考取 N 个跨基因组分散的唯一 k-mer（interior、跨窗口 stride）；
2. 从 Leptotrichia 参考取 N 个唯一 k-mer（阴性对照）；
3. 解析真实 FASTQ（R1/R2），对每条 read 计数「是否含某个唯一 k-mer」（exact 匹配，
   不做 alignment、不用质量先计数）；
4. 比较两组的命中 read 数。

## 4. Frozen gates

| gate | 内容 |
| --- | --- |
| G1 阳性 | Segatella 唯一 k-mer 在真实 reads 中被命中（≥1 read） |
| G2 阴性 | Leptotrichia 唯一 k-mer 在 Segatella reads 中命中 = 0（跨门无交叉） |
| G3 覆盖合理 | Segatella 命中 read 数与测序深度一致（非退化/非爆炸） |
| G4 质量分布 | 真实 FASTQ 的 Phred 质量非恒定（确有可变质量，E2 模拟的真实版） |

## 5. Stopping rule

冻结基因组 / run / 唯一 k-mer 选取 / gate 后才跑；跑一次；失败 gate 原样公布；缺陷透明修正记 amendment。

## 6. 诚实边界

- `qualification_claimed` 仍只覆盖 P4 包络；E3 是揭示开发，验证「真实 reads 上机制成立」；
- 单一基因组（Segatella）的真实 reads，非 mixture；真实双基因组 mixture 需另下载第二个
  genome 的 reads 并混（后续）；
- exact k-mer 匹配忽略质量（质量感知计数是后续）。
