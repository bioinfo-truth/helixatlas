# 生产包络扩展 — E1 K=3 preregistration

Status: **frozen before outcomes**。
基础：P4 已 claim 的双基因组包络；本阶段**扩展**（不替代）到三基因组。

## 1. 目标

把生产 factor graph 从二项（两基因组）推广到**多项（三基因组）最小基因组归属**：
三基因组 mixture → K=3 + 三个丰度分率；两基因组子集 → K=2；commit 阈值 =
posterior probability mass ≥ 0.95。

## 2. 因子图结构（冻结）

```
观测:  (n_A, n_B, n_C) = 各基因组 species-unique k-mer 的 read 计数
变量:  丰度向量 f ∈ 单纯形（分箱值 {0, 1/3, 1/2, 2/3, 1}，sum=1）
因子:  Multinomial(n_A,n_B,n_C ; N, f)
K    = f 的非零分量个数（最小基因组数）
commit: top hyp 的 mass ≥ 0.95
```

## 3. Frozen gates

| gate | 内容 |
| --- | --- |
| G1 三基因组 | mixture (1/3,1/3,1/3) → top K=3，三个分率 ≈ 1/3，mass ≥ 0.95 commit |
| G2 两基因组子集 | mixture (1/2,1/2,0) → top K=2，第三分量 = 0，mass ≥ 0.95 commit |
| G3 后验归一 | masses 求和 = 1 |
| G4 端到端 | 从 mixture reads 建带权 sphere（节点/短边 > 0） |

## 4. Frozen quantities

- 3 个全新 genome（ANI 与历史 376 ∪ blind1/2/3 ∪ P4 全 disjoint，彼此跨属）；
- read 100 / insert 210 / depth 20 / Q40 替换 1e-4；每 genome 100kbp 窗口；
- 探针分散（stride，P3 amendment）；每臂 8 seeds；
- 分箱 {0, 1/3, 1/2, 2/3, 1}（单纯形网格 13 点）。

## 5. Stopping rule

冻结 genome / 臂 / 分箱 / 阈值后才跑；跑一次；失败 gate 原样公布；缺陷透明修正记 amendment。

## 6. 诚实边界

- `qualification_claimed` 仍只覆盖 P4 的双基因组包络；E1 是**揭示开发**，不 claim 三基因组资格；
- 跨门基因组下 K 由「哪些 genome 有非零 read」直接决定（trivial）；本阶段验证的是
  **丰度向量的多项后验 + K 判定 + commit**，不是菌株级歧义（E4）。
