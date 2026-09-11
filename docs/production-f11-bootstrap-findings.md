# 生产包络 — F11 reference-free major-context bootstrap findings（revealed development）

Status: **revealed development**（`qualification_claimed: false`，仍只覆盖 P4 包络）。
Prereg: `docs/production-f11-gate-spec.md`（frozen before outcomes）。

## 结论一句话

**自举不收敛**：greedy `major_paths` 在 repeat 处会产出**一条正确的 K-12 contig（10000bp，
跟随 1.0）+ 一条 spurious 的 9994bp contig（跟随 0.0）**，把 genome 翻倍。把这份翻倍的
greedy 输出当坐标锚喂给 coordinate lift 时，**0 条 walk 被 lift**（每个 k-mer 在翻倍 context
里出现两次、不再唯一，坐标投票没有决定性锚），consensus 是全 gap。这精确刻画了「reference-free
repeat 解析」在短读下的失败机制。

## Gate 结果

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 自举收敛（≥0.90） | full-bootstrap consensus 全 gap、k12_follow NaN | ❌ RED |
| G2 诚实边界 | 短读无参考/无长程证据时无法 reference-free 解析 repeat | ✅（负面结果即结论） |

## 结果与机制

greedy `major_paths`（10kb 窗口，K-12 主导 r=3）产出 2 条 contig：

| contig | 长度 | k12_follow |
| --- | --- | --- |
| 0 | 10000 | **1.0**（正确 K-12） |
| 1 | 9994 | **0.0**（spurious，repeat 误并的重复拷贝） |

bootstrap = 两者拼接（19994bp）。coordinate lift 以**完整** bootstrap 为坐标锚：

- `lifted_walk_count = 0`——**没有一条 read 能被 lift**；
- consensus 长 19975、**19975 个 gap**、k12_follow = NaN。

**为什么**：greedy 的 repeat 误并把 genome 翻倍后，每个 k-mer 在 context 里出现**两次**，
`_lift_observed_walks` 的坐标投票靠「在 major context 里唯一出现的 k-mer」给决定性 offset——
翻倍后没有唯一 k-mer，投票永远不达 `minimum_coordinate_fraction`，所以 0 条 walk 被 lift。

> 一个陷阱（如实记录）：若把 `path_end` 截断到 WINDOW（= 只取第一条 contig），consensus 是 1.0
> ——但那是**碰巧用到了正确的那条 contig**，不是自举收敛。初版 runner 就犯了这个错，已改成
> full-bootstrap 重跑。

## 诚实结论（G2）

**reference-free 的 repeat 解析在短读 + 无参考下失败，且失败机制清晰**：greedy 的 repeat
误并产生「翻倍/spurious」的粗锚，而这个粗锚里不再有唯一 k-mer 供 coordinate lift 定坐标。
要闭环 reference-free，只有两条路：

1. **长程证据**：paired/linked 证据（sphere 的 long edge 只能到 ~insert 长，不够跨 repeat）——
   须真正的长读/连读/Hi-C；
2. **参考锚**：像 F10 那样用参考当 major_context（放弃 reference-free）。

这一步把「短读 reference-free 菌株解析」的能力边界钉死了：**丰度（per-site）+ 组成分 bin
（unitig 级）+ 局部相位（read/insert 内）+ 命名（参考）可行；跨 repeat 的 reference-free
contig 解析不可行（信息论限制）。**

## 交付物

- `kmer_sphere_production_f11_bootstrap.py` — 自举实验 runner（full-bootstrap 版）。

## 诚实边界

- 这是**负面结果**，但结论清晰、可复现；
- 受控载体（10kb，单 repeat 场景），真实宏基因组的 repeat 更密、更复杂；
- `qualification_claimed` 仍只覆盖 P4 包络。
