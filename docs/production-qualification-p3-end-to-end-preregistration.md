# 生产资格鉴定 — P3 端到端 preregistration

Status: **frozen before outcomes**。
材料：P1 真实二基因组（延伸出弱信号臂）；覆盖层：P2 因子图。

## 1. 目标

把「真实 mixture → 建带权 sphere → 因子图 → commit K + 丰度比」接成一条端到端管线，
并修正 P2 findings 记录的 overdispersion：观测从 **flow 计数**改为 **read 计数**。

## 2. 校准修正（read 计数）

一条 read 是独立抽样单位。P2 用 flow 计数（`sum over k-mers of coverage`）当 Binomial
观测，但同一 read 覆盖多个 k-mer，flow 计数在 read 内强相关 → 后验过窄。

P3 观测改为：
- `n_A_reads` = 含 ≥1 个 A-unique k-mer 的 read 数；
- `n_B_reads` = 含 ≥1 个 B-unique k-mer 的 read 数；
- 模型 `n_A_reads ~ Binomial(n_A_reads + n_B_reads, r/(r+1))`（一条 read 一个 Bernoulli）。

## 3. Frozen 臂

| 臂 | 丰度 r | 预期 |
| --- | --- | --- |
| r=1 | 1 | abstain（1:1 不可分） |
| r=1.2 | 1.2 | **abstain**（弱信号，commit 阈值生效） |
| r=3 | 3 | commit K=2 |

（r=1.2 是新增的弱信号校准臂，验证 commit 阈值不是无条件触发。）

## 4. Frozen gates

| gate | 内容 |
| --- | --- |
| G1 后验归一 | masses 求和 = 1 |
| G2 r=1 | K=2 mass < 0.95 → abstain |
| G3 r=1.2 | K=2 mass < 0.95 → abstain（弱信号校准） |
| G4 r=3 | K=2 mass ≥ 0.95 → commit，top r ≠ 1 |
| G5 端到端 | 从 mixture reads 建带权 sphere（节点/短边 > 0）+ 因子图 commit 一致 |

## 5. Frozen quantities

- read 长 100 / insert 210 / depth 20 / Q40 替换 1e-4（沿用 P1）；
- r 分箱 {1/3, 1/2, 1, 2, 3}；均匀先验；commit 阈值 = posterior probability mass ≥ 0.95；
- 每臂 8 seeds，seed 基座沿用 P1。

## 6. Stopping rule

冻结后才跑；跑一次；失败 gate 原样公布；缺陷透明修正记 amendment。

## 7. 诚实边界

- `qualification_claimed: false`（P3 是端到端揭示开发，资格在 P4）；
- r 分箱较粗（r 估计精度有限，K=2 判别正确即可）；全基因组 + indel 错误模型后续。
