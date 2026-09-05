# 生产资格鉴定 — P3 端到端 findings

Status: **revealed development**；`qualification_claimed = false`。

## 1. 交付

端到端管线：真实 mixture reads → 建带权 sphere → read 计数 factor graph → commit
K + 丰度比。修正了 P2 的 overdispersion（观测 = read 计数），并加了弱信号臂 r=1.2。

## 2. Amendment 1（探针分散）

第一版 run 里 read 计数只有 ~27–39，方差过大，r=1 臂有 1 个 seed 假 commit。根因：
`_unique_kmer_set` 取「前 50 个唯一 interior k-mer」，它们**位置连续**（80–129 一段），
等于 1 个岛而不是 50 个独立探针，命中 read 极少。

修正：唯一 k-mer 按 stride 分散到整个窗口（50 个独立岛）。修正后每臂信号 read ~800–1200，
方差正常，r=1 无假阳性。

## 3. 结果（8 seeds）

| 臂 | 期望 r | 信号 read（A/B） | avg K=2 mass | 判定 |
| --- | --- | --- | --- | --- |
| r=1 | 1 | 820 / 800 | 0.0 | abstain（1:1 不可分） |
| r=1.2 | 1.2 | 889 / 732 | 0.0 | abstain（弱信号，commit 阈值生效） |
| r=3 | 3 | 1208 / 419 | 1.0 | **commit K=2** |

G1 归一化 / G2 r=1 abstain / G3 r=1.2 abstain / G4 r=3 commit / G5 端到端建图，全过。

## 4. 观察与边界

- r=1.2 的 K=2 mass = 0.0（非 0.9），是因为 r 分箱 {1/3,1/2,1,2,3} 较粗，1.2 落在 r=1
  bin 内。K=2 判别结论正确（abstain），但 **r 的估计精度粗**；要精确估 r 需更细分箱或
  连续参数，属后续。
- read 计数模型消掉了 P2 的 overdispersion：r=3 干净 commit、r=1 干净 abstain。
- 仍是单窗口（100kbp）、替换-only 错误模型、双基因组；全基因组 + indel + K>2 后续。

## 5. 交付顺序

P1 材料 ✅ → P2 覆盖层 ✅ → P3 端到端 ✅ → **P4 冻结盲样**（下一阶段）。
