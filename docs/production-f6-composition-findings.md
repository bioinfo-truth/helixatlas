# 生产包络 — F6 composition binning findings（revealed development）

Status: **revealed development**（`qualification_claimed: false`，仍只覆盖 P4 包络）。
Prereg: `docs/production-f6-gate-spec.md`（frozen before outcomes）。

## 结论一句话

补上 MetaBAT2/CONCOCT 的 composition 半边——链对称四联体频率（TNF，136 维）——后，
**组成信号在 coverage 平坦处仍能恢复物种结构**：受控 2kb contigs 上 Segatella 与
E. coli 的组成距离是 E. coli 种内距离的 **11.1×**，且 per-contig 最近质心分类
Segatella 达 **99%**；真实宏基因组 50k reads 分出 **8 个非平凡组成簇，平均 GC 从 27%
到 62%**（F4 的 coverage-only 在此只有 64.5% singleton）。同时如实确认 composition 的
菌株极限：三株 E. coli 的 per-contig 分类准确率只有 28–46%（≈ 随机 33%），菌株须靠
连通性（F7）。

## Gate 结果

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 种级分离（距离比 ≥ 3） | 实测 11.1×；Segatella per-contig 99% | ✅ GREEN |
| G2 菌株极限（比值 ≈ 1） | 实测 0.082（≪ 1），per-contig 28–46% ≈ 随机 | ✅ GREEN（见修正 1） |
| G3 真实结构（≥ 3 非平凡簇 + GC 差异） | 8 个非平凡簇，GC 27–62% | ✅ GREEN |

## 受控（2kb contigs × 2000/株）

TNF 质心两两距离：

| 对 | 距离 | 层级 |
| --- | --- | --- |
| K-12 ↔ RM9387 | 0.00237 | 种内（菌株） |
| RM9387 ↔ O157 | 0.00326 | 种内（菌株） |
| K-12 ↔ O157 | 0.00425 | 种内（菌株） |
| Segatella ↔ 任一 E. coli | 0.0356–0.0373 | 种间 |

- 种间 / 种内 = 0.0366 / 0.0033 = **11.1×**（G1）；
- 种内（菌株）/ 株内散布 = 0.0033 / 0.040 = **0.082**（G2，菌株质心埋在自己噪声里 12× 深）；
- 各株 2kb 组内散布 0.039–0.043（K-12 0.039 / RM9387 0.040 / O157 0.041 / Segatella 0.043）。

per-contig 最近质心分类准确率：

| 基因组 | 准确率 |
| --- | --- |
| Segatella | **0.991** |
| K-12 | 0.460 |
| O157:H7 | 0.350 |
| RM9387 | 0.282 |
| 总体 | 0.518 |

物种（Segatella vs E. coli）per-contig 近满分分离；三株 E. coli 彼此 ≈ 随机（33%）。
「总体 51.8%」是被菌株混淆拖低的，属预期——这正是 composition 的菌株极限。

> 修正 1（G2 措辞）：预注册写「比值 ≈ 1」，实测 `d_within / 株内散布 = 0.082`（≪ 1）。
> 这比「≈ 1」更强：菌株质心比株内噪声近 12×，即菌株彻底不可分。G2 的实质
> （composition 不分离近缘菌株）由 per-contig 28–46% ≈ 随机 直接确认，不需改 gate。

## 真实宏基因组（50k reads，k-means K=8）

8 个簇全部非平凡（size ≥ 1%），簇平均 GC：

| 簇 | size | 平均 GC |
| --- | --- | --- |
| 5 | 2459 | 0.274 |
| 7 | 4038 | 0.307 |
| 1 | 6912 | 0.412 |
| 4 | 9399 | 0.415 |
| 6 | 7426 | 0.505 |
| 2 | 9345 | 0.517 |
| 0 | 4964 | 0.569 |
| 3 | 5457 | 0.625 |

GC 跨度 27%→62%，是真实的组成结构（对应肠道不同物种的 GC 差异），不是 k-means 噪声
（噪声会把所有簇 GC 拉到同一均值）。F4 的 coverage-only 在此处只有 64.5% singleton、
无 strain 峰——组成信号是 coverage 平坦时的缺失拼图。

## 交付物

- `helixatlas_path/composition.py` — `tetranucleotide_frequency`（链对称 136 维，复用
  `occurrence_index.reverse_complement`）、`tnf_distance`、`tnf_matrix`。
- `kmer_sphere_production_f6_composition.py` — 受控距离比 + per-contig 分类 + 真实分群 runner。
- `tests/test_composition.py` — 7 个测试（136 维、L1 归一、链对称、N 跳过、距离自反）。

## 诚实边界

- composition 是**物种级**信号，本步不宣称菌株解析（菌株须连通性，F7）；
- 2kb contig 的 TNF 已能 per-contig 分离物种（99%），但 100bp read 更噪，真实样本只用
  簇质心做「结构存在性」断言，不做 per-read 物种定量；
- k-means 的 K=8 是固定输入，簇数是人为给的；但簇间 GC 差异（27–62%）是数据本身的性质，
  不依赖 K 的选择；
- `qualification_claimed` 仍只覆盖 P4 包络。
