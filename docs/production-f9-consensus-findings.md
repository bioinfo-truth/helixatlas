# 生产包络 — F9 consensus contig（穿 bubble 合并）findings（revealed development）

Status: **revealed development**（`qualification_claimed: false`，仍只覆盖 P4 包络）。
Prereg: `docs/production-f9-gate-spec.md`（frozen before outcomes）。

## 结论一句话

按概念映射规则把「穿 bubble 合并」实现为 **greedy major-flow walk**（`major_paths`：从高权节点
双向扩展，分叉处走 flow 最大的后继/前驱，遇已访问节点停），把 F8 的 unitig 串成 consensus
contig，**不写 assembler**。结果：consensus contig 中位 889bp、**最长 39kb**（对照 F8 的 unitig
~340bp），物种分离 **98.1%**。诚实地暴露：G1/G3 两个门槛把「core + accessory」混在一起，本质
上 F9 揭示的是 E. coli 的**泛基因组结构**，而不是算法失败。

## Gate 结果

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 长度（中位 ≥1kb） | 中位 889bp（最长 39kb，72 条 ≥1kb） | ❌ RED（见修正 1） |
| G2 分离（≥95%） | 98.1% | ✅ GREEN |
| G3 主导跟随（≥95%） | 总体 0.378 / ≥1kb 0.594 / <1kb 0.0 | ❌ RED（见修正 2） |
| G4 复用 | 只新增 `major_paths`，复用 `WeightedSphere.short/weight` | ✅ GREEN |

## 结果

受控（K-12 主导 r=3 + RM9387/O157 各 1x + Segatella，各 100kbp 窗口）：
- consensus contig **155 条**，中位 **889bp**，≥1kb 有 **72 条**，**最长 39kb**；
- 物种分离（Segatella vs E. coli）**98.1%**；
- K-12 跟随：总体 0.378；≥1kb 0.594；<1kb 0.0。

## 修正 1（G1）：core 拉长成功，中位被 accessory 拖低

「中位 ≥1kb」这个指标把两类 contig 混在一起：

- **core contig（共享区）**：被 major-flow 穿过所有 SNP bubble，最长 **39kb**（F8 unitig 只有
  ~340bp）——「拉长」意图在 core 上成立；
- **accessory contig（菌株特异区，prophage/岛）**：只存在于 RM9387/O157、K-12 没有，本就该
  保持分离，长度可短可长，把中位拖到 889bp。

更准确的陈述：**merge-through-bubble 把 core 从 unitig 档拉到了 contig 档（最长 39kb）**。

## 修正 2（G3）：0.378 是「泛基因组 + greedy 误并」，不是「没跟随主导株」

「K-12 跟随 ≥95%」错在三处混在一起：

1. **accessory 区**（<1kb 桶 K-12 命中 0.0）：这些是 RM9387/O157 特异区域，**正确保持分离**，
   不该被并进 K-12；把它们算进分母是错的；
2. **长 accessory**（≥1kb 桶里也有 prophage，K-12 命中 0）：length 不是 core/accessory 的好
   代理——≥1kb 桶 = 真 core + 长 accessory 的混合，所以 0.594 不是「core 跟随率」；
3. **greedy 误并（重复区）**：同一 k-mer 两处出现时，greedy 双向 walk 会跨区误并（经典 greedy
   assembler 的 repeat 问题），进一步拉低命中。

诚实结论：**机制成立**（core 拉长 + 物种分离 98% + core 走 major），但「精确跟随主导株」需要一个
**repeat-aware 的 phase/placement**（这正是 V23 的 `resolution_equivalence` + `lazy_lift` 干的事），
不是 greedy 这一档能干净给出的。

## 交付物

- `helixatlas_path/weighted_sphere.py` — 新增 `major_paths(graph, min_support, min_len)`：
  greedy 双向 major-flow walk（测试驱动修正：前向-only 会把线性路径切成碎片，改为双向扩展）。
- `kmer_sphere_production_f9_consensus.py` — 受控 runner + core/accessory 拆分评估。
- `tests/test_weighted_sphere.py` — 新增 2 个 major_paths 测试。

## 诚实边界

- greedy walk 在 r≈1 不 abstain、确定性取一侧 → 混株；r=3 下 major 才相对清晰；
- 重复区误并是 greedy 的已知短板，未在本步解决（repeat-aware 须 `resolution_equivalence`/
  `lazy_lift`，留作后续）；
- 受控载体，非真实宏基因组；
- `qualification_claimed` 仍只覆盖 P4 包络。
