# 生产包络 — F10 repeat-aware consensus（coordinate lift）gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

F9 的 greedy `major_paths` 把每个 k-mer 当**一个**节点（坍缩），重复 k-mer 只有一个节点、两个
flank，greedy 在分叉处随意取一侧 → **跨位点误并**（core 跟随率仅 0.59）。F10 换成内部已有的
**coordinate lift**：`build_resolution_equivalence` 把 sphere 节点 lift 成 `(position, k-mer)`
状态——重复 k-mer 在每个坐标处有**独立**状态，局部遍历变成 DAG，从而 **repeat-aware**。

这直接复用 V23 的 `build_pair_independent_e0` + `build_resolution_equivalence`，不新造
assembler。

## 材料（frozen）

- 受控 **paired reads**（R1/R2 各 100bp，insert 210bp，`apply_read_errors`）：3 株 E. coli
  （K-12 主导 r=3）+ Segatella，各 100kbp 窗口；
- **major_context = K-12 窗口**（坐标锚，reference-aided——与 F8/F9 的 reference-free 不同，
  诚实记录）。

## 方法（frozen）

1. `build_pair_independent_e0(pairs, major_context, config)` 建 E0 证据；
2. `build_resolution_equivalence(evidence, major_context, config)` 做坐标 lift；
3. **新原语 `coordinate_consensus(equivalence)`**：对每个 position 取 support 最大的 k-mer
   （per-coordinate majority），解码成 consensus 序列；
4. 验证：consensus 跟随 K-12（k12_follow）、物种分离、长度。

## Gates

| gate | 内容 |
| --- | --- |
| G1 跟随主导株 | coordinate-lift consensus 的 K-12 命中 ≥ 0.90（vs greedy 的 0.59） |
| G2 物种分离 | consensus（Segatella 侧）与 E. coli 侧 TNF 分离 ≥ 95% |
| G3 连续性 | consensus 覆盖 major_context 全长（无 repeat 造成的断裂） |
| G4 复用 | 复用 `build_pair_independent_e0` + `build_resolution_equivalence`，只新增 `coordinate_consensus` |

## 诚实边界

- **reference-aided**：coordinate lift 需要 major_context（坐标锚），不是 reference-free；这是
  repeat 解析的固有代价（要么有坐标锚，要么有长程 paired/相位证据）；
- 受控 4 基因组，非真实宏基因组；
- major_context 用真值（K-12），是为了隔离「repeat 解析」这一个变量；reference-free 的
  major-context 推导（从 reads 走 major path）留作后续；
- `qualification_claimed` 仍只覆盖 P4 包络。
