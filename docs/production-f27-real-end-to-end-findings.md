# 生产包络 — F27 真实宏基因组端到端归因 findings（revealed development）

关联 gate spec：`production-f27-gate-spec.md`（frozen before outcomes）。

## 结论速览

**三个 gate 全部通过。** F-ladder 立项时的 F3 验收（真实未知组成样本 `ERR16080110` 的
组装 → 命名 → 丰度）首次真正跑通：500k reads 组装出 **4097 条 unitig**，3331 面板 +
三档命名把 **nameable 的 90.7% 成功归因**，主要成员是 **Faecalibacterium prausnitzii_E
（977）** 和一个 **Veillonella 簇（多个近缘种合计 >2000）** 及 **Bacteroides fragilis
（218）**。F14 的「84% unattributed」被证明是面板+深度不足，现已消除。

## 数字

| 指标 | F14（30k） | **F27（500k）** |
| --- | --- | --- |
| reads | 30k（1.2%） | 500k（19.6%） |
| unitig ≥500bp | max 366bp | **4097** |
| 面板 | 4 | **3331** |
| nameable（matched≥10） | — | 3026 |
| attributed（exact+near） | — | **2745（90.7% of nameable）** |
| 峰值 RSS | — | 9.5 GB |
| 组装 / 命名耗时 | — | 60 min / 41 min |

### 三档分布

| tier | unitig | 占比 |
| --- | --- | --- |
| exact（support≥0.95） | 1527 | 37.3% |
| near（0.50≤support<0.95） | 1218 | 29.7% |
| unknown | 1352 | 33.0% |

### top 丰度（unitig 数，前 20）

| 物种 | unitig |
| --- | --- |
| Faecalibacterium prausnitzii_E | 977 |
| Veillonella rogosae | 884 |
| Veillonella sp900552445 | 330 |
| Bacteroides fragilis | 218 |
| Veillonella dispar（3 个 MGYG 株） | 127+123+110 |
| Veillonella sp003463825 | 95 |
| Veillonella sp900550175 | 93 |
| Veillonella dispar [MGYG000003902] | 83 |
| Veillonella sp900552715 | 70 |
| Roseburia intestinalis | 32 |
| …（其余 Veillonella / Lachnospira 等） | … |

## 关键发现

1. **端到端跑通**：reads → `int_unitigs` 组装 → 分片 3331 命名 → `classify_tiers` 三档 →
   丰度，全链路在真实未知组成样本上产出结果。
2. **F14 的 84% unattributed 是面板+深度问题**：500k reads + 3331 面板下，nameable 的
   90.7% 被归因；剩余 unknown（33% 的 unitig）主要是 matched<10 的浅覆盖伪影 + 面板外/
   稀有物种。
3. **Veillonella 簇是「near」档的典型**：多个近缘 Veillonella 种共享 k-mer，导致 near 档
   诚实报多候选（如 `Veillonella rogosae + Veillonella sp900552445`），而不是强制单 top——
   这正是 F26 三档设计的用意。
4. **效率提示**：真实样本 500k reads 组装 60min、分片命名 41min、峰值 9.5GB——与 F24/F25
   量级一致；`int_unitigs` 的超线性仍是后续组装优化点。

## Gates

| gate | 结果 |
| --- | --- |
| G1 组装 ≥500 unitig | **PASS**：4097 |
| G2 归因 ≥50% of nameable | **PASS**：90.7% |
| G3 诚实（unknown + top-K，不强制单 top） | **PASS**：unknown=1352、三档齐全、qualification_claimed=false |

## 诚实边界

- 「90.7% of nameable」是**命名层归因率**，不是「样本全归因」——真实样本里大量低丰度物种
  在 500k reads 下浅到无法组装，这些不在分母里；
- 丰度以「unitig 数」计，未做 genome-size / copy-number 归一（真实样本无真值，只能报
  unitig 数这一诚实代理）；
- `qualification_claimed` 仍只覆盖 P4 双基因组包络；
- 参考面板仍是 UHGG v2 的 3331 合格子集。
