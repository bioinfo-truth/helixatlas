# V23 copy-number 修复 findings

Result: `results/kmer_sphere_v23_blind.json`（重跑后）
Status: revealed-development（修复在已失败的 panel 上调试，**非资格认定**）

## 盲样失败 → 根因 → 三处简单修复

V23 首次盲样 G1/G3 失败，根因定位为 copy-number flow 的**三处 bug**，都不是
「推断机制」问题，而是实现 bug：

| # | 修复 | 修的是哪个失败 | 说明 |
| --- | --- | --- | --- |
| 1 | `set()` 去重 → **multiset 出现计数** | Bartonella（少算 2→1） | 一条 read 盖住紧邻两份拷贝时，旧代码只数一次；multiset 按每个出现计数 |
| 2 | flow 窗口 → **只数 context 内** | Methylomonas（多算 3→4） | flow 数进了 context 边界外的多余拷贝（ground-truth 的 local multiplicity 只数 context 内） |
| 3 | mean-of-ratios → **ratio-of-means** | depth-5 边界（少算 2→1） | 低深度下 ratio 估计器有偏；ratio-of-means 更稳 |

三处都在 `helixatlas_path/sphere_flow.py`（`simulate_flow` 与 `infer_segments`）。

## 重跑结果（同一 panel，开发调试）

| Gate | 结果 |
| --- | --- |
| G1 最少 genome（全 K=1） | ✅ pass |
| G2 placement 后验 + commit | ✅ pass |
| G3 copy number（回归） | ✅ pass |
| G4 事件分型 | ✅ pass |
| G5 / G6 / G7 | ✅ pass |

## 关键教训

之前（包括本会话）围绕「有序 walk / 消息传递 / 路径重构」做了大量设计探索
（`docs/v23-copy-number-walk-design.md` 已标 SUPERSEDED）。**实际根因是三处实现
bug，不是需要路径重构的机制缺陷。** 教训：在把失败归因为「需要更复杂的模型」之前，
先排查「简单实现是否正确」。

## 诚实的过程边界

- 这次修复是在**已失败的 panel** 上调试的（我们已知它会失败，用它确认修复生效），
  属于 **development**，不是 qualification；
- 真正的资格认定仍需要**换一个全新 panel** 做第二次 genome-disjoint 盲样（不能
  用同一个 panel，否则就是「偷看答案」）；
- 修复中 `set()→multiset` 是对 V22 冻结「collapsed-graph flow」设计的**语义修正**
  （collapsed 去重对拷贝数是错的，出现计数才对），需在 prereg amendment 里记录。

## 校验

root 251 / tests 493 全过；`check_wiki.py` 0 问题。
