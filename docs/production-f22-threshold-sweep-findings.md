# 生产包络 — F22 naming 阈值扫描 findings（revealed development）

关联 gate spec：`production-f22-gate-spec.md`（frozen before outcomes）。

## 结论速览

阈值扫描 **没有找到甜点**（G1、G2 均未通过）：pinned 率在 0.5→0.95 全程压在
11–12/63（≈17–19%），检出成员始终只有 4 个。但这不是 naming 算法的问题 —— 自查
（`scripts/diag_f22_mock_overlap.py`）证明根因是 **mock 组装物被低覆盖度污染**：63
条 unitig 里有 **51 条（81%）与 10 个成员参考零 k-mer 重叠**，属于组装伪影，不是可
命名的真实序列。

在「可命名」的 12 条 unitig 上，naming 是**可信**的：8 条实心 unitig 全部 100% 命中
单一真源（E. coli / Salmonella / Enterococcus），无误归属；3 条 1–2 个 k-mer 的边缘
unitig 产生伪 pin，说明需要加「最小命中 k-mer 下限」。

## 数字（sweep，63 unitigs）

| thr | pinned | ambiguous | unattributed | 检出成员 |
| --- | --- | --- | --- | --- |
| 0.5 | 11 | 1 | 51 | 4 |
| 0.6 | 11 | 1 | 51 | 4 |
| 0.7 | 11 | 1 | 51 | 4 |
| 0.8 | 12 | 0 | 51 | 4 |
| 0.9 | 11 | 0 | 52 | 4 |
| 0.95 | 11 | 0 | 52 | 4 |

- G1（存在 thr：pinned ≥ 0.5 且检出成员 ≥ 6）→ **FAIL**（最高 0.1905，成员 4）。
- G2（pinned 单调降、unattributed 单调升）→ **FAIL**（基本持平，0.8 处还反弹到 12）。

阈值对结果几乎无影响 → 问题不在「阈值」，在「输入」：63 条 unitig 里只有 12 条命中
任何参考，其余 51 条无论阈值多少都 unattributed。

## 自查：为什么 51/63 是伪影

`scripts/diag_f22_mock_overlap.py` 逐 unitig 报告命中 k-mer 数与 top 支持：

- **51 条 matched = 0**（对 10 个成员参考都零 20-mer 重叠）。闭环 mock 里 10 个成员
  参考都在且有效（长度 1.95–19.05 Mbp、index 26–228 万 k-mer），所以这 51 条不是
  「参考缺失」，而是**组装伪影**。
- 命中分布与 F2 的 read-level 丰度一致：E. coli(30%)、Salmonella(28%)、Enterococcus(11%)
  覆盖度足够、组装出实心 unitig；Bacillus/Listeria/Lactobacillus(≈1–2%)、S. aureus(5.7%)
  覆盖度不足 → 只产出 error 主导的碎 unitig → 零命中。

根因链：**300k reads 对 Zymo mock 是 ~1.3× 覆盖（且丰度高度偏斜）→ min_support=2 的
de Bruijn 图在低覆盖区被测序错误主导 → 产出 51 条无法命名的嵌合伪影。**

（注：F2 用 single-top-match 报的丰度是「机制 sanity」，不能当成分真值；但 F22 的
unitig 组装结果与之一致，方向可信。）

## 重构后的真实 TPR（自查结论）

把「可命名」（matched ≥ 1）当作分母，重算：

- 命中 >0 的 unitig：12 条。
  - 实心（matched ≥ 40）：8 条，全部 100% 命中单一真源、正确 pin
    （E.coli×4、Salmonella×2、Enterococcus×2）。
  - 边缘（matched 7）：1 条（u24）E.coli/Salmonella 混叠（Enterobacteriaceae 共享
    20-mer）→ 诚实报 unattributed，而非错 pin。
  - 伪 pin（matched 1–2）：3 条，其中 2 条以 1 个共享 k-mer 伪 pin 到 Bacillus。
- 误归属（把 X 命成 Y）：0。

**naming 在可命名 unitig 上无误归属；真正要修的是两件与阈值无关的事：
(1) 加 `min_matched` 下限（如 10）剔除 matched≤2 的伪 pin（F23 Part B 验证后
clean-pin 率 = 1.0）；(2) mock 组装提高覆盖度（更多 reads），把伪影占比压下去。**
这两项进 F23。

## 诚实边界

- `qualification_claimed` 仍只覆盖 P4 双基因组包络。
- 本阶段只证明「阈值不是旋钮」+「伪影来自低覆盖组装」；F23 将用更高覆盖 + min_matched
  下限给出干净的 mock TPR 校准。
