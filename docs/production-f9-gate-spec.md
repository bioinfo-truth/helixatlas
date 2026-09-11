# 生产包络 — F9 consensus contig（穿 bubble 合并）gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

F8 证明 pathlet（unitig）级 TNF 能把 Segatella/E. coli 分离到 97.6%，但诚实地带出一个粒度
事实：**unitig 在每个 SNP bubble 处断开**（保守区 ~340bp），不是「组装 contig」。真正的
contig 要把 unitig **穿 bubble 合并**。

按概念映射规则，「穿 bubble 合并」在我们 sphere 体系里就是 **major path 穿过 bubble**——
V23 的 collapse（add-edge + add-weight）+ flow（权重）+ major path（主导路径）的组合，不是
新写 assembler。F9 就实现这一个 greedy major-flow walk。

## 材料（frozen）

- 受控 reads：3 株 E. coli（**K-12 主导，丰度比 r=3**）+ Segatella，各 100kbp 窗口，
  100bp 前向 reads，`apply_read_errors` 模拟，~20x 总覆盖。
- 参考只用于评估（不参与算法）。

## 方法（frozen）

1. 建 `WeightedSphere`（短边+权，F8 同）；
2. **新原语 `major_paths(graph, min_support, min_len)`**：从高权节点出发，走短边；遇到分叉
  选 **flow 最大**的后继（major 分支），遇已访问节点停（防重复/环）；把 k-mer 路径解码成
  consensus contig；
3. 对 contig 算 TNF，验证物种分离；
4. 评估 G3：consensus 的 k-mer 是否主要命中主导株（K-12）。

## Gates

| gate | 内容 |
| --- | --- |
| G1 长度 | consensus contig 中位长度 ≥ 1kb（vs F8 的 ~340bp unitig） |
| G2 分离 | contig 级 TNF 分离 Segatella / E. coli ≥ 95% |
| G3 主导跟随 | consensus contig 的 k-mer 命中主导株（K-12）的比例 ≥ 95%（major-flow 走的是丰度高那株） |
| G4 复用 | 只新增 `major_paths` 原语，复用 `WeightedSphere.short/weight`，未新造 assembler |

## 诚实边界

- greedy major-flow walk 在 r≈1（两侧 flow 相当）时**不 abstain**、而是确定性取一侧，共识会
  混株——本步用 r=3 让 major 清晰，平衡情形的 abstain 留作后续；
- 重复区（同一 k-mer 两处出现）会被 greedy walk 误并——受控 4 基因组重复少，影响有限，如实记录；
- 受控载体，非真实宏基因组；
- `qualification_claimed` 仍只覆盖 P4 包络。
