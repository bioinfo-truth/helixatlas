# V23 带权 sphere — K≥2 两基因组 mixture（§8.4 第二半环）

状态：**revealed development**；`qualification_claimed = false`。复用冻结 spec
`docs/v23-k2-mixture-spec.md`（门已在出结果前冻结），只把「丰度比例判别器」从裸
`Counter` 改到 `WeightedSphere` 权重上读取。

## 1. 判别器

两个合成基因组共享 2kb 骨架、仅一处 SNV。按 `r:1` 物化 reads：

- **K=2（两基因组）**：两个 SNV 跨度 k-mer 的 flow ratio = 丰度比 `r`；
- **K=1+copy=2（一基因组两份拷贝）**：flow ratio 恒 1:1，与 `r` 无关。

所以「flow ratio 是否跟随 `r`」就是 K=2 vs K=1+copy 的判别器。带权 sphere 版直接从
`WeightedSphere.flow_ratio(a_kmer, b_kmer)` 读出——与拷贝数、placement 共用同一张图的
同一批权。

## 2. 结果（冻结参数：k=20 / read=100 / depth=20 / 8 seeds）

| 臂 | 期望 r | 实测 flow ratio | 判定 |
| --- | --- | --- | --- |
| r=1 | 1 | 1.423 | ambiguous_or_K1_copy（正确弃权，1:1 不可分） |
| r=3 | 3 | 3.321 | **K=2**（跟随 r，不是 1:1） |

冻结阈值 `|log2(measured) − log2(r)| ≤ 0.5` 判 K=2。

## 3. 门

| 门 | 内容 | 结果 |
| --- | --- | --- |
| G1 | r=3 恢复比例 → K=2 | pass |
| G2 | r=1 判别器正确弃权（不误报 K=2） | pass |

## 4. 交付顺序

§8.4 至此两半环齐：自然重复（`v23-weighted-sphere-natural-repeat`）+ K≥2 mixture
（本文件）。下一步 = §8.5 新 panel 盲样（真实宏基因组 mix + 完整 factor graph）。
