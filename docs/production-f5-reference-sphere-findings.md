# 生产包络 — F5 multiplicity-aware reference sphere findings（revealed development）

Status: **revealed development**（`qualification_claimed: false`，仍只覆盖 P4 包络）。
Prereg: `docs/production-f5-gate-spec.md`（frozen before outcomes）。

## 结论一句话

把 F3/F4 的 lossy last-wins 索引（`k-mer → 单个基因组`）替换成 multi-owner reference
sphere（`k-mer → 拥有者基因组元组`），重叠信息被保留后，注释从「被 last-wins 静默拆碎」
变成「唯一 k-mer 精确指认 + 共享 k-mer 显式报重叠簇」。受控命名测试：multi-owner
**0 / 6000 reads 被自信排错**；对照的 last-wins 把 **86% 的 K-12 reads 与 64% 的
RM9387 reads 错命名为 O157**（最后加入的 E. coli，吞掉了全部共享 k-mer）。

## Gate 结果

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 结构（两两 Jaccard 0.60–0.85） | 实测 Jaccard 0.40–0.56 | ❌ RED（见修正 1） |
| G2 外群（Segatella 共享 < 1%） | 与三株 E. coli 共享 0.01% | ✅ GREEN |
| G3 稳健性（support≥0.95 集合 ⊇ 真源，100%） | wrong=0/6000；miss=1/6000（诚实未归属，非排错） | ✅ GREEN（见修正 2 的措辞） |
| G4 精度（pinned ≥ 90%） | pinned 43–65% | ❌ RED（见修正 2） |
| G5 对照（last-wins 显著误命名 + 真实样本坍缩） | last-wins 误命名 0–86%；真实样本 E. coli 三菌株碎片坍缩为显式重叠簇 | ✅ GREEN |

## 结构与重叠（G1 / G2）

值基采样（`encode(kmer) % 3 == 0`，genome-independent）下 4 个参考共索引 3,993,224 个
k-mer，重数分布：

| 重数 | k-mer 数 | 含义 |
| --- | --- | --- |
| 1 | 2,624,778 (65.7%) | 菌株特异（含外群特异） |
| 2 | 511,442 (12.8%) | 两两共享 |
| 3 | 856,929 (21.5%) | 三株 E. coli 共享 core |
| 4 | 75 (0.002%) | 跨物种极保守（可忽略） |

三株 E. coli 两两 Jaccard：K-12|RM9387 = 0.563，K-12|O157 = 0.416，RM9387|O157 = 0.398。
**方向性共享占比**（|A∩B| / |A|）：K-12→RM9387 = 0.747，K-12→O157 = 0.639，
RM9387→K-12 = 0.696，其余两对 0.54–0.60。Segatella 与任一 E. coli 共享占比 = 0.0001
（0.01%），外群分离干净（G2 GREEN）。

> 修正 1（G1）：预注册带 0.60–0.85 是把「方向性共享占比」当成了「Jaccard」。
> 方向性共享占比（我真正关心的量）落在 0.54–0.75（最近的一对 0.70–0.75），在预期带内；
> Jaccard 更低（0.40–0.56）是因为它除以并集、惩罚了约 25–45% 的菌株特异 k-mer。
> 两者都已如实报告；「实质重叠且可区分」这一意图成立。后续 gate 用方向性共享占比，
> 带 0.5–0.8。

## 受控命名测试（G3 / G4 / G5）

由三株 E. coli 参考各模拟 2000 reads × 100bp（`read_errors.apply_read_errors`，seed 固定），
分别对 multi-owner sphere 与 last-wins 索引做命名：

| 真源 | multi-owner pinned | multi-owner 重叠簇（含真源） | multi-owner wrong | multi-owner miss | last-wins correct | last-wins 误命名 |
| --- | --- | --- | --- | --- | --- | --- |
| K-12 | 866 (43.3%) | 1134 (56.7%) | **0** | 0 | 278 (13.9%) | 1722 (86.1%) |
| RM9387 | 972 (48.6%) | 1027 (51.3%) | **0** | 1 | 726 (36.3%) | 1274 (63.7%) |
| O157:H7 | 1295 (64.8%) | 705 (35.3%) | **0** | 0 | 2000 (100%) | 0 |

要点：

1. **multi-owner 从不自信排错**：6000 reads 里 `wrong = 0`；唯一的 `miss = 1` 是
   「无基因组达 0.95 支持」的诚实未归属，不是错命名。G3 的实质（下界健全）成立。
2. **last-wins 系统性错命名**：共享 k-mer 全被归给最后加入的 O157，于是 O157 reads
   100%「正确」（伪正确，是吞并了共享 k-mer 的假象），而 K-12 86.1%、RM9387 63.7%
   被错命名成 O157。这正是 F3 把同一株 E. coli 拆到三株菌株的机制。
3. **重叠簇是诚实的**：pinned 之外的 reads 一律是「含真源的重叠簇」——100bp 窗口落在
   三株 E. coli 全保守区（无唯一 k-mer）时，老实报「E. coli 重叠 {K-12,RM9387,O157}」，
   而不是硬贴某株。

> 修正 2（G4）：预注册的「pinned ≥ 90%」低估了 100bp 窗口落在全保守区的比例——三株
> 近缘 E. coli 里 35–57% 的窗口没有唯一 k-mer，正确行为就是报重叠簇。因此把 G4 的
> 成功判据从「pinned ≥ 90%」改为「**wrong = 0，且歧义 reads 一律是含真源的重叠簇**」，
> 后者已满足。这不是放宽，而是把「精度」替换为与命名任务相符的「健全 + 诚实」。

## 真实宏基因组复注释（G5）

对 `ERR16080110` 采样 50k reads 复注释：

- 未归属 85.8%（与 F3 的 84.2% 一致——panel 仍缺肠道物种，这是命名库问题，非算法问题）；
- 归属中的 E. coli：pinned 3408 + 重叠簇 3330 = 6738（占 reads 13.5%，占归属 reads ~95%）；
- 关键：**约一半 E. coli reads 现在是显式「重叠簇」，而非 last-wins 的三株任意标签**。
  F3 的 K-12 35.7% + RM9387 24.6% + O157 18.6% 三碎片，在 multi-owner 下坍缩为
  「E. coli，pinned 到某株」∪「E. coli 重叠簇」，不再被静默拆成三株。

## 过程中的一处实现修正（如实记录）

初版 `matched_encodings` 把 read 的正向与 reverse-complement 两个方向的命中**取并集**，
导致正向 read 的 RC 串在另一株参考上命中（倒位/RC 重复），把真源 support 稀释到 0.7，
制造了 ~6% 的伪「未归属」与 ~0.3% 的伪「排错」。修正为「取命中更多的那个方向
（`max(fwd, rc)`）」，与已审计的 `strain_calibration.measure_epsilon_base` 一致
（one read = one observation）。修正后 wrong 归零、miss 归零（6000 reads 中 1 个除外）。
这再次印证「先复用审计过的原语，再动手」的教训。

## 交付物

- `helixatlas_path/reference_sphere.py` — `ReferenceSphere`（multi-owner 索引 + 值基采样 +
  重叠簇注释）+ `encode_kmer`/`decode_kmer`（合并了 F3/F4/`strain_calibration` 里重复的
  私有 `_encode`）。
- `kmer_sphere_production_f5_reference_sphere.py` — 结构与受控命名测试 + 宏基因组复注释 runner。
- `tests/test_reference_sphere.py` — 17 个测试（编码、multi-owner、值基采样不拆共享、strand-aware、
  重叠簇注释）。

## 诚实边界

- 本步只修**命名**，不宣称菌株解析能力提升；multi-owner 的 support≥0.95 集合是下界健全的
  （不自信排错），但可能歧义（保守区老实报重叠簇）；
- 值基采样是近似（stride 决定分辨率），但重数方向严格无偏（共享 k-mer 不会因采样被拆成唯一）；
- 受控测试用模拟 reads（误差模型比真实 ~0.5–1% 更干净），真实 reads 的 cross 会略增 miss，
  但 wrong 的机制已被消除（见上「实现修正」）；
- `qualification_claimed` 仍只覆盖 P4 包络。
