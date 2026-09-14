# 生产包络 — F22 naming 阈值扫描 gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

F21 证明 0.95 是 inference 的 commit 阈值、对 naming 太严（闭环 Zymo mock 只 pin 17.5%）。F22
在同一个 mock 上扫 support 阈值，找「pin 率高 + 检出成员多」的甜点。

## 材料（frozen）

- Zymo mock（同 F21）：300k reads → 63 条 unitig ≥500bp（缓存），10 个成员参考。

## 方法（frozen）

1. 对每条 unitig 算 support（命中 k-mer 中拥有者含 g 的比例）；
2. 扫阈值 thr ∈ {0.5, 0.6, 0.7, 0.8, 0.9, 0.95}，报 pinned / ambiguous / unattributed / 检出成员数。

## Gates

| gate | 内容 |
| --- | --- |
| G1 甜点 | 存在一个 thr，使 pinned 率显著高于 0.95 时的 17.5%（如 ≥ 0.5）且检出成员数 ≥ 6 |
| G2 趋势 | pinned 率随 thr 单调下降、unattributed 单调上升（行为符合预期） |

## 诚实边界

- 闭环 mock 衡量「机制」，不衡量「panel 完整性」；错归属（非真源成员）无 per-unitig 真值，用
  「检出成员数 vs 已知 10 成员」间接衡量；
- `qualification_claimed` 仍只覆盖 P4 包络。
