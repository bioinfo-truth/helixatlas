# V23 带权 sphere 图表示 preregistration

Status: **frozen before outcomes**。
Design: `docs/v23-weighted-sphere-design.md`（已确认）。
Issue: https://github.com/bioinfo-truth/helixatlas/issues/126

## 1. Question

Does a single **weighted sphere graph** — whose nodes are distinct k-mers, whose
short edges are 1 bp shifts, whose long edges are 110 bp paired links, and whose
node weights are occurrence-count flow — collapse under accumulated reads and
paired fragments into (a) a unique mixed path, (b) a loop count equal to the
copy number, and (c) a path-level commit only when the top path's posterior
probability mass ≥ 0.95?

## 2. Frozen representation

```
G = (V, E_s, E_l, w)
  V  = { distinct k-mer literals }（塌缩）
  E_s = { (u, v) : v 是 u 的 1bp 后继 }（短边，来自 read walk）
  E_l = { (u, v) : v 在 u 下游 110bp }（长边，来自 paired link）
  w(u) = u 的 occurrence 计数（出现次数）
```

## 3. Frozen primitives

- **加短边**：一条 read 的 walk 相邻 k-mer 之间加 1bp 边；
- **加长边**：一条 paired fragment 的 R1 末 k-mer 与 R2 首 k-mer 之间加 110bp 跳边；
- **加权**：每个 k-mer 出现一次 +1。

## 4. Frozen query（坍缩结果）

- **unique mixed path**：锚点 A 到 B 之间，用 E_s ∪ E_l 走出的混合路径；
- **loop count（拷贝数）**：圈上节点的权；
- **path commit**：top path 的 posterior probability mass ≥ 0.95 才 commit，否则
  保留等价类 / abstain；
- **lazy occurrence-lift**：只在圈上、且有条 read 需定 placement 时，局部临时展开
  `(k-mer, occurrence)`，用完即弃（不物化全局 occurrence 图）。

## 5. Frozen gates

- **G1 图构建**：短边、长边、权各自正确建立；
- **G2 坍缩**：足够 read + paired fragment 后，A→B 的混合路径唯一；
- **G3 loop weight = 拷贝数**：紧邻重复与远重复都恢复正确拷贝数；
- **G4 path mass ≥ 0.95**：唯一路径 commit、多路径 abstain、0 错误 commit；
- **G5 惰性 lift**：落在圈里的 read 被定到正确 occurrence；
- **G6 资源**：|V| + |E_s| + |E_l| = O(基因组长)，不穷举路径。

## 6. Frozen quantities

- k = 20；read = 100；insert = 210；长边跨度 = 110；
- commit 阈值 = posterior probability mass ≥ 0.95；
- 权 = 出现计数（multiset，见 sphere-flow occurrence-count amendment）。

## 7. Deliverables

- 本 prereg + 设计草案；
- `weighted_sphere` 模块（图构建 + 三类原语 + 查询原语 + 惰性 lift）；
- runner + machine-readable result + tests；
- findings。

## 8. Stopping rule

冻结图结构、原语、阈值、gate 后才跑 outcome；跑一次；失败 gate 原样公布，不改
panel/阈值/原语；fixture 缺陷透明修正并记 amendment。
