# sphere flow — occurrence-count amendment

Amends:
- `docs/v22-redundancy-tolerant-path-language-design.md` §2.4（frozen，不改原文件）；
- `docs/v22-redundancy-tolerant-path-language-preregistration.md` §3/G5（frozen）；
- `docs/wiki/glossary.md` `sphere flow` / `occurrence distance` 条目。

本文件是权威映射。

## What is amended

冻结措辞把 copy number 的 flow 定义为 **collapsed sequence graph（per-distinct
k-mer read-traversal count）**，即「一条 read 里同一个 k-mer 只数一次」（`set()`
去重）。V23 首次盲样暴露它**对紧邻拷贝是错误的**。

修正为 **occurrence-count flow（per-occurrence multiset）**：一条 read 里每个
occurrence 都数一次（`set()` 去掉）。

## Why

- 冻结设计默认「两个拷贝距离 > read 长」，此时一条 read 至多覆盖一份，去重无害；
- 当 **occurrence distance < read length** 时，一条 read 同时覆盖两份拷贝，`set()`
  去重把两份数成一份 → flow 少算 → 拷贝数被低估（Bartonella：2 → 1）；
- multiset 对「远」和「近」的拷贝都给出**精确**的 `m × coverage`，比率 = m。
- 「per-coordinate（lifted）」仍被拒绝（每份只带 per-copy depth，比率 ~1）；本次
  修正不是回到 per-coordinate，而是「同一 k-mer 的 occurrence 计数」。

glossary `occurrence distance` 条目早已指出「低于 read 长时一条 read 可能同时覆盖
两个 occurrence，扭曲 sphere flow」——这正是本修正针对的扭曲源；之前 flow 实现
没有真正处理它。

## 三处实现修正（`helixatlas_path/sphere_flow.py`）

1. `set()` 去重 → **multiset 出现计数**（`simulate_flow`）；
2. flow 窗口 → **只数 context 内**（与 ground-truth 的 local multiplicity 窗口
   对齐，排除 context 边界外的多余拷贝）；
3. mean-of-ratios → **ratio-of-means**（低深度无偏估计器，`infer_segments`）。

## 经验确认

三处修正后，V23 首次盲样 panel 重跑 G1–G7 全过（之前 G1/G3 失败）。这是
**development 调试**（在已失败 panel 上确认修复），非资格认定。

## 过程边界

- 修正是在已知失败的 panel 上调试的；**第二次 genome-disjoint 盲样必须换全新
  panel**，否则属偷看答案；
- 本 amendment 记录的是语义修正（`set()→multiset` 反转冻结的 collapsed-graph
  决策），不是 fixture 缺陷——按规矩应先记 amendment，再在全新 panel 上重放。
