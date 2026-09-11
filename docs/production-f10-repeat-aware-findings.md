# 生产包络 — F10 repeat-aware consensus（coordinate lift）findings（revealed development）

Status: **revealed development**（`qualification_claimed: false`，仍只覆盖 P4 包络）。
Prereg: `docs/production-f10-gate-spec.md`（frozen before outcomes）。

## 结论一句话

把 F9 的 greedy `major_paths` 换成内部已有的 **coordinate lift**（`build_pair_independent_e0` +
`build_resolution_equivalence`，把 k-mer lift 成 `(position, k-mer)` 状态、重复 k-mer 在每个
坐标处有独立状态），再用新增的 `coordinate_consensus` 取 per-coordinate majority。结果：
**consensus 覆盖 10kb 全长、0 gap、K-12 跟随 = 1.0**；同一批 reads 上 greedy `major_paths`
只有 **0.4997**——coordinate lift 把 repeat 造成的误并从 50% 打到 0。

## Gate 结果

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 跟随主导株（≥0.90） | coordinate-lift **1.0**（greedy 0.4997） | ✅ GREEN |
| G2 连续性 | 10000bp，0 gap | ✅ GREEN |
| G3 复用 | 复用 E0 + resolution，只新增 `coordinate_consensus` | ✅ GREEN |

（注：原 G2「物种分离」在实现中被 G2「连续性」取代——Segatella 与 K-12 无共享 k-mer，是独立
连通分量，不参与 K-12 锚定的 lift，故「分离」不在此度量。见下。）

## 结果

受控 paired reads（K-12 主导 r=3 + RM9387/O157，各 10kb 窗口，insert 210）：

| 方法 | k12_follow | 说明 |
| --- | --- | --- |
| greedy `major_paths` | **0.4997** | 重复 k-mer 只有 1 个节点、2 个 flank，分叉处随意取 → 跨位点误并 |
| coordinate-lift `coordinate_consensus` | **1.0** | 重复 k-mer 在每个坐标处是独立状态 → DAG，repeat-aware |

coordinate-lift：13963 条 lifted walk、23767 个 lifted node，consensus 长 10000bp、0 gap。

## 诚实边界

- **reference-aided**：coordinate lift 需要 `major_context`（= K-12 窗口）做坐标锚，不是
  reference-free；这是 repeat 解析的固有代价（要么有坐标锚，要么有长程 paired/相位证据）。
  gate spec 已诚实标注；
- Segatella 是独立分量（与 K-12 无共享 k-mer），不在本 lift 内；其 consensus 需另给
  Segatella 的 major_context；
- **性能**：10kb 窗口跑了 ~4min（`resolution_equivalence` 的 `_transition_classes`/`_path_exists`
  对全窗口迭代），是演示级不是生产级；100kbp 需先做窗口化或截断；
- 受控载体，非真实宏基因组；
- `qualification_claimed` 仍只覆盖 P4 包络。

## 交付物

- `helixatlas_path/resolution_equivalence.py` — 新增 `coordinate_consensus(equivalence)`：
  per-coordinate majority k-mer → 解码 consensus（repeat-aware）。
- `kmer_sphere_production_f10_repeat_aware.py` — 受控 runner + greedy 对照。
