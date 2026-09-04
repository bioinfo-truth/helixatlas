# V23 带权 sphere 图 — 完整闭环（reads 累积 → 坍缩 → 长边消歧 → 提交）

状态：**revealed development**；`qualification_claimed = false`。这是合成串联重复上的机制级演示，
不是生产资格鉴定（真实宏基因组混合 + 完整 factor graph 仍未做）。

## 1. 一句话

上一版（`kmer_sphere_v23_weighted.py`）从**参考基因组 walk** 建图；本版从**模拟 reads**
（single + paired）建图，证明完整闭环成立：

```
reads 动态累积
  ├─ single read ──> 短边 (1bp 邻接) + 权 (出现计数)
  └─ paired fragment ──> 长边 (110bp 跳)
        ↓ 累积
  坍缩：flow ratio → 真实拷贝数 (2)
        ↓
  长边消歧：paired 长边跨过重复区左右边界（single 读跨不过）
        ↓
  提交 / 弃权：top 拷贝数后验概率质量 >= 0.95 才提交
```

## 2. 材料与图

```
flank1(150) + X(150) + X(150) + flank2(150)     长度 600，X 拷贝数 = 2
```

- single read = 100bp，加 `add_walk`（短边 + 权）；
- paired fragment = insert 210bp（R2 起点 = R1 起点 + 110），加 `add_paired_link`（长边）。

## 3. 关键修正：从 reads 建图时，拷贝数 ≠ 原始权

`loop_weight(kmer)` 是**出现计数**。从参考 walk 建图时，每个 k-mer 每个出现只加一次，
所以 `loop_weight(X k-mer) = 2`。但从 reads 建图时，每个 k-mer 被 **coverage × 基因组出现数**
次 read 覆盖，原始权是 `coverage × 拷贝数`，不再是拷贝数本身。

因此拷贝数 = **flow ratio**（与 `sphere_flow` 的 ratio-of-means 同一件事）：

```
copy number = mean(weight[repeat k-mer]) / mean(weight[interior unique flank k-mer])
```

参考取 flanks 的**内部唯一** k-mer（k-mer 起点 p ∈ [read_length−k, flank_len−k]），
避开左边缘覆盖不足的偏置。`WeightedSphere.flow_ratio(query, reference)` 是这一原语。

## 4. 累积 → 坍缩（实测，5 个 seed 平均）

| depth | flow ratio | top 拷贝数后验质量 | 提交 |
| --- | --- | --- | --- |
| 1 | — (无覆盖) | — | 弃权 |
| 2 | 3.80 ± 3.34 | 0.38 | 弃权 |
| 4 | 2.11 ± 0.99 | 0.45 | 弃权 |
| 8 | 1.97 ± 0.53 | 0.74 | 弃权 |
| 16 | 1.94 ± 0.38 | 0.93 | 弃权（差一点） |
| 32 | 2.05 ± 0.19 | 0.9999 | **提交 2** |

后验质量在 depth 16→32 之间跨过 0.95 阈值；这正是「动态累积 → 坍缩 → 提交」的闭环。

## 5. 长边消歧（paired 长边跨过重复区边界）

X = 150bp，比 single read（100bp）长，短边（1bp 步进）无法一步跨过 X 的边界；
paired fragment（insert 210bp）的长边（110bp 跳）可以。实测（depth 32）：

- 仅 single：`long_edge_count = 0`，左右边界跨界长边均为 0；
- single + paired：左边界（flank1→X）21 条，右边界（X→flank2）8 条，重复区内 29 条。

即：**拷贝数来自 flow（权），重复区两端边界来自 paired 长边**——两者合起来给出
「X 跨 [150, 450]，拷贝数 2」的完整放置 + 拷贝数。single 读单独给不出边界（G4）。

## 6. 提交 / 弃权（统一阈值）

按 Plan A，提交阈值统一为 **top 后验概率质量 >= 0.95**（对拷贝数，soft posterior
取 {1,2,3}，高斯似然 + 均匀先验）。depth 16 时 `round_unambiguous` 的 2σ 守卫已经
会提交（0.93 差一点），本版以质量 0.95 为准，故 depth 16 仍弃权、depth 32 才提交。

## 7. 门与范围

| 门 | 内容 | 结果 |
| --- | --- | --- |
| G1 | 图从 reads 建起（节点 + 短边 > 0） | pass |
| G2 | 坍缩收敛到真实拷贝数（top=2 且质量 >= 0.95） | pass |
| G3 | paired 长边跨过左右两边界 | pass |
| G4 | 仅 single 读跨不过边界 | pass |
| G5 | 全 depth 提交（质量 >= 0.95） | pass |

未做（仍是开放项）：惰性 occurrence-lift 的真实实现；长边端到端解析重复**放置**的
完整坐标传播；完整 factor-graph 数值排序覆盖层。
