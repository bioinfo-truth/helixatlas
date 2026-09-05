# 生产资格鉴定 — P2 factor-graph 覆盖层 preregistration

Status: **frozen before outcomes**。
材料：P1 冻结的真实二基因组 mixture（`production-qualification-p1-material-preregistration.md`）。

## 1. 目标

把带权 sphere 的 crisp 读数（flow ratio）升级成**一个关于 `{genome count K, 丰度比 r}`
的排序后验**，只在 top 假设的 posterior probability mass ≥ 0.95 时 commit。这是把 K≥2
判别器从「硬阈值 `|log2| ≤ 0.5`」升级成「Poisson-Binomial 后验」。

## 2. 因子图结构（冻结）

```
观测:  c_A = A-unique k-mer 总 flow（带权 sphere 权之和）
       c_B = B-unique k-mer 总 flow
       n_A = A-unique k-mer 数,  n_B = B-unique k-mer 数
变量:  K ∈ {1, 2}
       r ∈ 离散分箱 {1/3, 1/2, 1, 2, 3}
因子:  条件在总 flow T = c_A + c_B 上，c_A ~ Binomial(T, p)
       p(K=2, r) = r·n_A / (r·n_A + n_B)
       p(K=1)    = n_A / (n_A + n_B)      （K=1 零假设，r=1）
后验:  P(hyp | c_A,c_B) ∝ Binomial(c_A; T, p(hyp)) · 均匀先验
commit: top hyp 的 posterior probability mass ≥ 0.95，否则 abstain
```

- K=1 零假设**保留**：r=1 时 K=2@1:1 与 K=1 后验相等（不可分），正确地 abstain；
  r≠1 时 K=2@r 的后验超过 K=1（丰度比连续性把两假设分开）。
- 错误模型（Q40 替换）对 A/B 对称缩放 flow，不影响 ratio；其 overdispersion 是后续
  细化，不在本阶段。

## 3. Frozen gates（P2 揭示开发，非资格）

| gate | 内容 |
| --- | --- |
| G1 后验归一 | 所有 hyp 的 mass 求和 = 1 |
| G2 r=1 臂 | top hyp 是 K=2@1 或 K=1（两者 mass 相近），**不 commit**（mass < 0.95） |
| G3 r=3 臂 | top hyp = K=2@3，mass ≥ 0.95，commit |
| G4 单调 | r=3 臂 top mass > r=1 臂 top mass（丰度比信号随 r 增强） |

## 4. Frozen quantities

- r 分箱 {1/3, 1/2, 1, 2, 3}；均匀先验；
- c_A / c_B 来自 P1 材料的各臂 8 seeds（每 seed 独立建图计数）；
- commit 阈值 = posterior probability mass ≥ 0.95。

## 5. Stopping rule

冻结结构 / 分箱 / 阈值后才跑；跑一次；失败 gate 原样公布；缺陷透明修正记 amendment。

## 6. 诚实边界

- `qualification_claimed: false`（P2 是揭示开发的覆盖层，资格在 P4）；
- 只覆盖 `{K, r}` 两变量；每段拷贝数的因子图在 P3 接入；
- overdispersion（错误模型的超额方差）与 indel 错误模型后续。
