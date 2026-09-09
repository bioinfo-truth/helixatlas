# 生产包络 — F3 real metagenome gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 材料（frozen）

- 样本：`DRR1001188`（feces metagenome，WGS 配对端，R1 1.28GB）；
- 参考 panel：`data/ncbi` 里已下载的基因组去 accession 重后取前 200 个，每基因组 40k 个 20-mer；
- 方法：strand-aware k-mer 匹配（`reverse_complement`），combined k-mer→genome 索引，
  read 归到命中最多的 genome；
- reservoir 采样 200k reads（seed 固定）。

## Gates

| gate | 内容 |
| --- | --- |
| G1 管线运行 | panel 建起（>0 genome）+ 有 read 被归属（attributed > 0） |
| G2 社区画像 | top 物种非退化（top-1 占比 < 90%，即不是单一物种垄断） |
| G3 未归属报告 | 未归属占比被如实记录（预期高，因 panel 非精选宏基因组库） |

## 诚实边界

- 未知组成，无 ground truth，故不设「正确性」gate，只设「管线运行 + 画像合理 + 未归属如实」；
- 405 个散装基因组不是宏基因组精选库，未归属高是预期，不算失败；
- `qualification_claimed` 仍只覆盖 P4 包络。
