# 生产包络 — F13 ordered-walk copy number findings（revealed development）

Status: **revealed development**（`qualification_claimed: false`，仍只覆盖 P4 包络）。
Prereg: `docs/production-f13-gate-spec.md`（frozen before outcomes）。

## 结论一句话

把 V23 的 owner 修正「**copy number = walk re-visit count**」落到最小载体上：flow 给出拷贝数、
ordered read walk 的 re-visit 补上 flow-bag 丢失的 **tandem 结构**。合成 tandem repeat
A+R+R+B 上，`flow_ratio ≈ 1.964`（拷贝数 2），且 **218 条 read（5.45%）revisit > 0**（跨
R1|R2 junction）；单拷贝对照 `flow_ratio ≈ 0.931`（拷贝数 1）、**revisit = 0**。

## Gate 结果

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 flow 拷贝数 | tandem 1.964 ≈ 2；单拷贝 0.931 ≈ 1 | ✅ GREEN |
| G2 ordered-walk 定位 | tandem 有 218 条 revisit>0 的 read（跨 junction） | ✅ GREEN |
| G3 对照 | 单拷贝 revisit = 0 | ✅ GREEN |

## 结果

| 载体 | flow_ratio（拷贝数） | revisit>0 的 read | 含义 |
| --- | --- | --- | --- |
| tandem（2 拷贝） | **1.964** | **218 / 4000（5.45%）** | flow 给拷贝数、re-visit 给 tandem 结构 |
| 单拷贝对照 | 0.931 | 0 | 无 junction，无 re-visit |

## 意义（补上 V23 的读序盲区）

- **flow-bag（`loop_weight`/`flow_ratio`）**：把 read 压成 k-mer set，能给出「R 的覆盖是 A 的
  2×」→ 拷贝数 2，但**给不出「这 2 份是紧邻的 tandem」还是「两个远距离拷贝」**；
- **ordered walk（`sequence_to_kmer_walk`）**：跨 R1|R2 junction 的 read 其 walk **重访** R 的
  k-mer（同一节点出现两次），直接定位 tandem 结构——这正是 V23 blind qualification 在
  Methylomonas/Bartonella 上缺的那块。

两者合起来，就是 repeat > insert 时 reference-free 解析的后半段（F12 是前半段「有没有桥」；
F13 是「桥不够时靠 flow + ordered walk 定拷贝数 + 定结构」）。

## 诚实边界

- 最小载体（R=80bp 让 read 能跨 junction）；真实长 repeat（> read）的 re-visit 需跨 junction
  的 read **链**（pathlet 延展），不在本步；
- 本步验证机制，未实现完整 copy-number caller；
- `qualification_claimed` 仍只覆盖 P4 包络。

## 交付物

- `kmer_sphere_production_f13_ordered_walk.py` — flow_ratio + ordered-walk re-visit 对照 runner。
