# 生产包络扩展 — E1 K=3 findings

Status: **revealed development**；`qualification_claimed = false`（扩展，不替代 P4 的双基因组资格）。

## 1. 交付

把生产 factor graph 从二项（两基因组）推广到**多项（三基因组）**：
`factor_graph.multinomial_factor_graph` + `simplex_grid` + `decide_K`。

## 2. 结果（8 seeds，G1–G4 全过）

| 臂 | 期望分率 | 观测 read 计数（A/B/C） | top K | top 分率 | mass |
| --- | --- | --- | --- | --- | --- |
| 三基因组 | (1/3,1/3,1/3) | ~805 / 810 / 794 | **3** | (1/3,1/3,1/3) | 1.0 |
| 两基因组子集 | (1/2,1/2,0) | ~1222 / 1206 / **0** | **2** | (1/2,1/2,0) | 1.0 |

- 三基因组 mixture → K=3 + 三个等分率，commit mass 1.0；
- 两基因组子集 → K=2，第三个 genome 的 read 计数恰好为 0（跨门 k-mer 无交叉命中）；
- 端到端建带权 sphere（3-genome 节点 ~302k，2-genome ~207k）。

## 3. 结论

最小基因组归属从「K=1 vs K=2」推广到「K 由 observed 非零分率数决定」的多项后验，
在真实跨门三基因组上正确恢复 K 与丰度向量。

## 4. 诚实边界

- 跨门基因组下 K 由「哪些 genome 有非零 unique-k-mer read」直接决定（trivial）；
  本阶段验证的是**多项后验 + K 判定 + commit** 的机制，不是菌株级歧义；
- `qualification_claimed` 仍只覆盖 P4 双基因组包络；三基因组资格需它自己的盲样（E 后续）；
- 分箱粗（13 点），丰度估计精度有限。

## 5. 包络扩展进度

E1 K=3 ✅ → E2 indel/可变质量 → E3 真实 reads → E4 菌株级。
