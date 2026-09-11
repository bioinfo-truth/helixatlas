# 生产包络 — F11 reference-free major-context bootstrap gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

F10 的 coordinate lift 需要 `major_context`（坐标锚），用的是真值 K-12——reference-aided。F11
做一个**自举实验**：把 greedy `major_paths`（F9，reference-free 但 repeat 误并）的输出当坐标锚，
看 coordinate lift 能否**自我修正** repeat 误并，从而把「reference-free 组成分 bin」闭环。

## 材料（frozen）

- 受控 paired reads（与 F10 同）：3 株 E. coli（K-12 主导 r=3）+ Segatella，10kb 窗口，
  insert 210，`apply_read_errors`；
- 对照真值：K-12 窗口（仅评估）。

## 方法（frozen）

1. greedy `major_paths` → 粗略 major context（reference-free，repeat 误并）；
2. 以该粗略 context 为 `major_context` 跑 `build_pair_independent_e0` +
   `build_resolution_equivalence` + `coordinate_consensus`；
3. 量 bootstrapped consensus 的 K-12 跟随率。

## Gates

| gate | 内容 |
| --- | --- |
| G1 自举收敛 | bootstrapped consensus 的 K-12 跟随 ≥ 0.90（对照：greedy 0.50、reference 锚 1.0） |
| G2 诚实边界 | 若 G1 不收敛，如实记录「短读在无参考、无长程证据时无法 reference-free 解析 repeat」—— 负面结果即结论 |

## 诚实边界

- 这是**实验**，不预设收敛；不收敛也是有效结论（重定向到长读/连读）；
- bootstrap context 用「贪心 contigs 拼接/最长 contig」，其 mis-assembly 会传播到 lift——
  正是要测的点；
- 受控载体，非真实宏基因组；
- `qualification_claimed` 仍只覆盖 P4 包络。
