# V23 带权 sphere — 惰性 occurrence-lift（决策 #3 落地）

状态：**revealed development**；`qualification_claimed = false`。

## 1. 要解决什么

带权 sphere 图把每个不同 k-mer 坍缩成一个节点，所以串联重复坍缩成**圈**。一条落在圈上的
read，其 placement（属于哪个拷贝）是歧义的——`copy_number` 个候选。惰性 occurrence-lift
只在需要消歧时、局部临时把圈展开成 `(k-mer, occurrence)`，用完即弃，绝不物化全局
occurrence 图（这正是设计 §5 的「关键，避免穷举」）。

## 2. 原语

`helixatlas_path/lazy_lift.py`：

| 原语 | 作用 |
| --- | --- |
| `detect_cycle(weight, reference_kmer, threshold)` | 按 occurrence-flow ratio 找圈上 k-mer（ratio > 1 即重复） |
| `LazyOccurrenceLift.occurrences(kmer)` | 把一个圈上 k-mer 展开成每拷贝一个局部坐标（瞬时） |
| `LazyOccurrenceLift.place(kmer, partner, partner_offset)` | 用唯一端 anchor + insert 传播坐标，把 k-mer 定到某个拷贝；无 anchor 则弃权 |
| `Placement` | `(kind, occurrence, resolved)`：flank（唯一）/ repeat（拷贝索引或歧义） |

`place` 的坐标传播（§6「唯一端锚定 + insert 传播坐标」）：

- **向后**：R1 在圈上、R2 在右唯一 flank → `R1 = R2 − 110`，选到**最后一个拷贝**；
- **向前**：R1 在左唯一 flank、R2 在圈上 → `R2 = R1 + 110`，选到**第一个拷贝**；
- **无 anchor**：`copy_number` 个候选 → **弃权**（ambiguous）。

## 3. 实测（合成 `flank1 + X(150)×2 + flank2`，depth 32）

| 场景 | 输入 | 结果 |
| --- | --- | --- |
| 圈检测 | flow ratio 阈值 1.5 | 133 个 k-mer（其中 131 个在真 repeat 上） |
| 拷贝数 | flow ratio | 2 |
| 向后传播 | X2 的 k-mer + flank2 anchor (+110) | occurrence 1（末拷贝），resolved |
| 向前传播 | X1 的 k-mer + flank1 anchor (−110) | occurrence 0（首拷贝），resolved |
| 孤立圈上 read | 无 paired anchor | 弃权（ambiguous） |
| 唯一 flank read | flank k-mer | flank，resolved |

## 4. 「用完即弃」

`occurrences` 每次现算、不缓存；`place` 只返回 `Placement`，不往 `WeightedSphere` 写任何
occurrence 状态。测试 `test_place_is_transient_no_state_stored` 断言 lift 对象的字段在多次
place 前后不变。全局 occurrence 图从始至终未物化。

## 5. 范围与边界

- 圈的内部顺序（k-mer → repeat unit 内 offset）是**输入**，来自短边链 walk（现有
  sphere-automaton / repeat-state 的职责），不在本原语内重建；
- `detect_cycle` 是 flow-ratio 阈值，会把「碰巧也重复一次」的散在多拷贝 k-mer 一并标出
  （实测 133 vs 真圈 131）；真正的「圈」还需短边闭路判定，仍是后续项；
- 拷贝数在这里来自 flow ratio；它与「跨左右边界 fragment 括出的跨度」互证，是下一个待补
  的闭环半环（边界跨度拷贝数）。
