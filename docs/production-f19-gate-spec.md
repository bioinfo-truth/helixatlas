# 生产包络 — F19 查询时间缩放验证 gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

上一轮结论：sphere 直接 k-mer 命名是 **O(contig 长)**、与库大小 N 无关（对比 MinHash 的 O(N)）。
F19 用实验钉死这个说法——固定 795 条 unitig，在 N ∈ {13, 50, 100, 200} 的库上量命名耗时，证明
查询时间**不随 N 增长**，而 build 时间/节点数随 N 线性增长（代价在 build，不在 query）。

## 材料（frozen）

- 查询对象：F18 缓存的 **795 条 unitig**（`data/ncbi/production_f18_gut/unitigs_cache.json`）；
- 库：N=13（肠道 panel）；N=50/100/200（已有散装 RefSeq 基因组，值基采样 stride=7）。

## 方法（frozen）

1. 对每个 N，建 `ReferenceSphere`（`add_genome`，stride=7），记 build 秒数 + `len(sphere)`（节点数）；
2. 对 795 条 unitig 跑 `matched_encodings` + owners 聚合（命名），记 wall-clock 秒数；
3. 报告 query 时间 vs N、build 时间 vs N、节点数 vs N。

## Gates

| gate | 内容 |
| --- | --- |
| G1 查询平坦 | 795 条 unitig 的命名耗时在 N=13→200 之间**基本不变**（比值 < 2，即非线性增长） |
| G2 代价在 build | build 时间与节点数随 N **单调增长**（线性或近线性） |

## 诚实边界

- 只用现有基因组（散装 panel + 肠道 panel），不新下载；
- 命名耗时是「dict 查 + 拥有者聚合」的墙钟时间，含 Python 常数；
- `qualification_claimed` 仍只覆盖 P4 包络。
