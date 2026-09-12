# 生产包络 — F16 canonical k-mers + k scan gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

F15 的 int 键把常数降了，但算法层还有两处纯收益没动：① 现在 `int_unitigs` 把每条 read 加
正链 + reverse complement，等于每个 locus 存**两遍**（~一半 unitig 是 RC 重复）；② k=20 的图
有测序错误/跨物种 20-mer 共享造成的假分支，更大 k 能减掉。

## 材料（frozen）

- `ERR16080110` R1，300k reads（与 F15 同 seed）。

## 方法（frozen）

1. **canonical 坍缩**：`int_unitigs` 改为「read 正向化」——每条 read 加 `min(read, RC(read))`
   的单链（复用 `reverse_complement`），不再加正+反两条链；
2. **k 扫描**：k ∈ {20, 25, 31}，各跑一次 300k，记 unitig 数 / 最长 / 中位 / wall-clock 秒。

## Gates

| gate | 内容 |
| --- | --- |
| G1 正确性 | canonical `int_unitigs` 与非 canonical 版输出一致（仅差 RC 重复，测试锁定） |
| G2 减半 | canonical 使节点/时间相比 F15（加双链）显著下降（预期 ~2×） |
| G3 k 效果 | 更大 k（25/31）给出 ≥500bp unitig 数不下降、且最长 unitig 上升或持平（假分支减少） |

## 诚实边界

- canonical 只做「read 正向化」，不做 per-k-mer canonical 图（后者 BCALM 式更复杂，留作后续）；
- 更大 k 需足够深度支撑 min_support，300k 下 k=31 可能偏稀，如实记录；
- `qualification_claimed` 仍只覆盖 P4 包络。
