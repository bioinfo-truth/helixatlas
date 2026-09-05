# V23 带权 sphere — 自然重复验证（§8.4）

状态：**revealed development**；`qualification_claimed = false`。材料是已打开的 V21z2 自然重复源
（`GCF_000022565.1`），不是新的盲样。

## 1. 材料

真实基因组 `GCF_000022565.1`（contig `NC_012483.1`，4.13 Mbp）里，`find_natural_repeat`
找到的同 contig 精确重复（locus 冻结于 V21z2 source contract）：

```
flank1(100) + X(123) + spacer(371) + X(123) + flank2(160)      context 877 bp
```

X 出现恰好 2 次（`X == X2` 逐碱基相等），拷贝数 = 2。

## 2. 真实褶皱：spacer 与 X 部分重叠

spacer 里有一段与 X 前缀相同的序列，所以 X 的 104 个 k-mer 里，**47 个是 2×、57 个是 3×**
（第 3 次出现在 spacer 内）。这说明「spacer 全唯一」的假设不成立，flow ratio 必须**按局部
multiplicity 过滤**：

- reference = 局部 1× 的唯一 interior spacer k-mer；
- repeat = 局部**恰好 2×** 的 X k-mer（47 个）。

这是 sphere-flow「occurrence-count / segment decomposition」本来就在做的事，本验证在自然材料上
复现了这一点，而不是躲开它。

## 3. 累积 → 坍缩（5 个 seed 平均）

| depth | flow ratio | top 拷贝数后验质量 | 提交 |
| --- | --- | --- | --- |
| 1 | 1.52 ± 1.25 | 0.40 | 弃权 |
| 2 | 1.75 ± 0.94 | 0.46 | 弃权 |
| 4 | 1.69 ± 0.44 | 0.72 | 弃权 |
| 8 | 1.74 ± 0.51 | 0.68 | 弃权 |
| 16 | 1.93 ± 0.47 | 0.82 | 弃权 |
| 32 | 2.08 ± 0.23 | **0.9996** | **提交 2** |

即便有 spacer 重叠造成的 3× 噪声，坍缩仍收敛到 2、后验质量跨过 0.95 阈值。

## 4. 惰性 occurrence-lift 跨 spacer 放置

`LazyOccurrenceLift` 由「相邻串联」泛化为显式 `copy_starts`（支持带 spacer 的拷贝）：

- **向后**：X2 的 k-mer + 右 flank anchor (+110) → occurrence 1（copy 2）；
- **向前**：X1 的 k-mer + 左 flank anchor (−110) → occurrence 0（copy 1）；
- **孤立** repeat read → 弃权（ambiguous）。

## 5. 门

| 门 | 内容 | 结果 |
| --- | --- | --- |
| G1 | 自然重复是精确重复（X == X2） | pass |
| G2 | 坍缩收敛到真实拷贝数（top=2 且质量 ≥ 0.95） | pass |
| G3 | 向后 anchor 定到 copy 2 | pass |
| G4 | 向前 anchor 定到 copy 1 | pass |
| G5 | 孤立 repeat read 弃权 | pass |
| G6 | 全 depth 提交 | pass |

## 6. 交付顺序推进

§8.1–8.3 已毕（确认 + prereg + 实现含 lazy lift）；本步 = §8.4 的自然 repeat 半环。剩余：

- §8.4 的 K≥2 mixture 半环（weighted-sphere 版，现有 `kmer_sphere_v23_k2_mixture.py` 是旧引擎）；
- §8.5 新 panel 盲样（生产资格鉴定的真正门槛，仍含「真实宏基因组 mix + 完整 factor graph」）。
