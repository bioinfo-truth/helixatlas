# 生产包络 — F29 提高 reads 恢复低丰度种 findings（revealed development）

关联 gate spec：`production-f29-gate-spec.md`（frozen before outcomes）。

## 结论速览

**三个 gate 全部通过。** 把真实样本 reads 从 500k 提到 1M（2×）后：unitig 从 4097 →
**9456**（2.3×），exact 种从 68 → **106**（+38 个低丰度种）。更重要的是**丰度被纠正**：
大基因组 `Bacteroides fragilis`（5.1Mbp）在 500k 下被严重低估（0.0251），1M 下跳到
**0.3574（第 2，14× 上升）**——它此前因为长基因组在低覆盖下达不到 `min_support=2` 而漏组装。

## 数字对比

| 指标 | F27/F28（500k） | **F29（1M）** |
| --- | --- | --- |
| reads | 500k | 1M |
| unitig ≥500bp | 4097 | **9456** |
| exact 种数 | 68 | **106** |
| tier（exact/near/unknown） | 1527/1218/1352 | **4378/1835/3243** |
| 峰值 RSS | 9.5GB | **9.9GB** |
| 组装耗时 | 60min | **5.9h（21132s）** |

### 归一丰度 top（500k → 1M）

| 物种 | F28 归一（500k） | F29 归一（1M） |
| --- | --- | --- |
| Faecalibacterium prausnitzii_E | 0.2256 | **0.5324** |
| Bacteroides fragilis | 0.0251 | **0.3574** |
| Veillonella rogosae | 0.0885 | 0.0842 |
| Fusobacterium animalis | 0.0009 | **0.0399** |
| Lachnospira eligens_A | 0.0023 | 0.0124 |
| Prevotella brunnea | — | 0.0116 |
| Bacteroides fragilis_A | — | 0.0111 |

## 关键发现

1. **更高覆盖恢复了低丰度种 + 纠正了大基因组的低估**：+38 个 exact 种；`Bacteroides fragilis`
   （5.1Mbp）归一值 14× 上升，说明它在 500k 下是「覆盖不足」而非「真的不丰」。这验证了
   genome-size 归一 + 足够 reads 两者缺一不可。
2. **`int_unitigs` 超线性比预想更严重**：500k→1M（2× reads）组装从 60min 涨到 **5.9h（~6×）**，
   远超 gate spec 预估的 2–3h。这是明确的效率瓶颈：真实样本多样性高，图节点多，`sorted(succ[u])`
   遍历主导。后续必须优化（并行 / 更紧凑图 / BCALM 式），否则更大 reads 不可行。
3. **Veillonella 属仍是 near 档主体**：near 属级 bases 第一名仍是 Veillonella（169 万 bases），
   说明它作为属 co-dominant、但种级近缘难拆——与 F28 一致。

## Gates

| gate | 结果 |
| --- | --- |
| G1 组装 ≥5000 | **PASS**：9456 |
| G2 exact 种 ≥80 | **PASS**：106 |
| G3 峰值 ≤12GB | **PASS**：9.9GB |

## 诚实边界

- 组装 5.9h 是真实代价，gate spec 里的「2–3h」预估偏乐观（超线性更严重）；
- 归一值仍是「可组装部分覆盖度代理」，低丰度种的绝对丰度仍受限于浅覆盖；
- `qualification_claimed` 仍只覆盖 P4 双基因组包络。
