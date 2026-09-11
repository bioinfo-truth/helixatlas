# 生产包络 — F13 ordered-walk copy number gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

repeat > insert 的 reference-free 解析 = pathlet 延展（重建序列）+ flow/ordered-walk（定拷贝数）。
V23 的 flow 方法有个已知坑：把 read 压成 k-mer **set**、丢读序，对 tandem 结构失明（blind
qualification 在 Methylomonas/Bartonella 上翻车）。owner 已定修法：**copy number = walk
re-visit count**（ordered read walk 重访同一段的次数）。F13 把这个修正落地，用最小载体验证。

## 材料（frozen）

- 合成 **tandem repeat**：`A(500) + R(80) + R(80) + B(500)`（2 拷贝）；
- 对照：`A(500) + R(80) + B(500)`（单拷贝）；
- 100bp 单端 reads（前向），固定 seed，均匀覆盖。

## 方法（frozen）

1. 建 `WeightedSphere`（`add_walk`）；
2. **flow 拷贝数**：`flow_ratio(R 中段 k-mer, A 中段 k-mer)`——tandem 应 ≈ 2、单拷贝应 ≈ 1；
3. **ordered-walk re-visit**：对每条 read 用 `sequence_to_kmer_walk` 取有序 walk，算
   `revisits = len(walk) - len(set(walk))`；跨 R1|R2 junction 的 read 会重访 R 的 k-mer
   （revisit > 0），非 junction read revisit = 0。

## Gates

| gate | 内容 |
| --- | --- |
| G1 flow 拷贝数 | tandem `flow_ratio ≈ 2`、单拷贝 `≈ 1` |
| G2 ordered-walk 定位 | tandem 中存在 revisit > 0 的 read（跨 junction），且这些 read 集中在 R1|R2 交界 |
| G3 对照 | 单拷贝中 revisit = 0（无 tandem junction）——flow 给得出拷贝数、但给不出「tandem 结构」，re-visit 补上 |

## 诚实边界

- 最小载体（短 R=80bp 让 read 能跨 junction）；长 R（> read）的 re-visit 需跨 junction 的
  read 链，不在本步；
- 本步验证「ordered-walk re-visit 能补 flow 的读序盲区」，不实现完整 copy-number caller；
- `qualification_claimed` 仍只覆盖 P4 包络。
