# 生产资格鉴定 — P2 factor-graph 覆盖层 findings

Status: **revealed development**；`qualification_claimed = false`。

## 1. 交付

`helixatlas_path/factor_graph.py` — 丰度 factor graph：把带权 sphere 的 crisp flow ratio
升级成 `{genome count K, 丰度比 r}` 的 Binomial-Poisson 后验；`decide_K2` 是 K≥2 判别器。

## 2. Amendment 1（commit 度量澄清）

P2 prereg 的 G2/G3 把「commit」写成「top bin 的 mass」。实现后发现 Binomial 后验在
大 flow 下是**近似退化的**（mass 集中在最近一个 r bin），「top mass」会把 r=1 也判成
commit（mass=1.0），语义错。

正确语义：**commit K=2 ⟺ 后验在 `{r≠1}` 上的 mass ≥ 0.95**（即「确信 mixture 非 1:1」）。
r=1 是 1:1 不可分（K=1 vs K=2@1:1），天然 abstain。本 findings 记此澄清，pre reg 的 G2/G3
据此解读。

## 3. 结果（P1 材料上，8 seeds）

| 臂 | 期望 r | avg K=2 mass | 判定 |
| --- | --- | --- | --- |
| r=1 | 1 | 0.113 | abstain（1:1 不可分，正确） |
| r=3 | 3 | 1.0 | **commit K=2**（正确） |

G1 归一化 / G2 r=1 abstain / G3 r=3 commit / G4 信号随 r 增强，全过。

## 4. 已知校准缺陷（P3 处理）

Binomial 把 **flow 计数**当独立观测，但一条 read 覆盖多个 k-mer，flow 计数在 read 内
强相关 → **overdispersion**，后验过窄（近乎退化）。对 r∈{1,3} 信号强、结论不变；但对
弱信号（r≈1.2）会过度自信，commit 阈值失效。

P3 修正方向：观测改为 **read 计数**（n_A_reads / n_B_reads，一条 read 一个独立 Bernoulli
抽签），或加 dispersion 参数。这是 P3 端到端接入时的必要校准，不影响 P2 的结构结论。
