# 生产包络 — F8 pathlet-level composition binning gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机（应用概念映射规则）

F7 的负面结果：read 级 TNF 噪声（组内 0.114）大过物种信号（0.079），连 Segatella 与
E. coli 都分不开（k-means K=2 得 64%/81% 混合 bin）。解法需要 ≥1kb 的窗口。

按 owner 的概念映射规则——「引入外来概念前，先看内部实现能否融纳」——**「contig」这个概念
应映射到内部已有的 pathlet**：`WeightedSphere` 的短边就是 de Bruijn 图，pathlet（= 最大
非分支路径 = unitig）就是 contig。所以 F8 不写 assembler，而是：

> 从 `WeightedSphere.short` 提取 pathlet（unitig 档）→ 解码成 ≥500bp 序列 → TNF 分 bin。

## 材料（frozen）

- 受控 reads：3 株 E. coli（K-12 / RM9387 / O157:H7）+ Segatella，100bp 前向 reads，
  `read_errors.apply_read_errors` 模拟，~15x/株（4 基因组 ≈ 60k reads）。
- 参考只用于评估（不参与算法）。

## 方法（frozen）

1. **建 sphere**：每条 read → 有序 k-mer walk（正向），`WeightedSphere.add_walk` 加短边+权。
2. **提取 pathlet（unitig）**：在 `short` 图上找最大非分支路径——内部节点 in-degree=1 且
   out-degree=1；从分叉/端点出发走单后继直到下一个非内部节点；把 k-mer 路径解码成序列。
3. **过滤**：丢弃序列 < 500bp 或短边支持 < 2 的 pathlet（过滤测序误差 singleton）。
4. **TNF 分 bin**：对每条 pathlet 算 `composition.tetranucleotide_frequency`，最近质心/
   k-means 验证 Segatella vs E. coli 分离。

## Gates

| gate | 内容 |
| --- | --- |
| G1 提取 | 得到 ≥ 100 条 length ≥ 500bp 的 pathlet（图不是碎片/singleton） |
| G2 粒度 | pathlet 中位长度 ≥ 500bp（达到 TNF 需要的最小窗口，对比 F7 的 100bp） |
| G3 物种分离 | pathlet 级 TNF 把 Segatella 与 E. coli 分离准确率 ≥ 95%（翻转 F7 的 64%/81% 混合） |
| G4 菌株极限 | 3 株 E. coli 的 pathlets 在 TNF 空间彼此不分离（composition 分不开近缘菌株，复现 F6） |

## 诚实边界

- 受控 4 基因组 + 前向 reads，是「pathlet→TNF」这一步的最小载体，不是真实宏基因组；
- unitig 会因物种分叉/菌株 SNP/重复而断开，长度由变异密度决定（真实 E. coli ~1kb）；
- 本步只证明「pathlet 级 composition 修复 F7 的 read 级失败」，不宣称真实数据上的物种/丰度；
- `qualification_claimed` 仍只覆盖 P4 包络。
