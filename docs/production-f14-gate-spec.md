# 生产包络 — F14 真实宏基因组端到端 pipeline gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

把已验的 reference-free 原语拼成一条真实宏基因组上的端到端流程，验证 F7 的负面结果已被
F8-F10 修掉：F7 用 read 级 TNF 分 bin 失败（组内噪声 0.114 > 组间 0.079）；F8 证明 unitig
（contig）级 TNF 能分离物种（受控 97.6%）。F14 把「reads → sphere → unitig → TNF → 丰度」
在 `ERR16080110` 上跑通，并用轻量 multi-owner 命名（F5）标物种。

## 材料（frozen）

- 样本：`ERR16080110`（R1，单端），reservoir 采样 **30k reads**；
- 命名 panel：4 基因组（3 株 E. coli + Segatella，F5 同源，multi-owner `ReferenceSphere`）。

## 方法（frozen）

1. 建 `WeightedSphere`（短边，strand-aware：正链 + reverse complement）；
2. `unitigs(min_support=2)` 提 pathlet（contig），过滤 `≥500bp`；
3. 对每条 unitig 算 `tetranucleotide_frequency`，k-means K=8 分 bin；
4. 报：非平凡簇数、各簇 GC 均值、各簇 unitig 数（丰度）；
5. 轻量命名：各簇 unitig 匹配 4-genome panel（`ReferenceSphere.annotate`），报 top 匹配。

## Gates

| gate | 内容 |
| --- | --- |
| G1 端到端 | pipeline 全链跑通，得到 ≥ 1 个非平凡 unitig 簇 |
| G2 结构 | 簇间 GC 有实质差异（≥ 2 个不同 GC 的簇），即 contig 级组成恢复了 read 级（F7）拿不到的结构 |
| G3 命名 | 命名如实报出 E. coli 簇（panel 里唯一肠道相关）；非 E. coli 簇如实报 unattributed/unknown |
| G4 复用 | 全程复用 `WeightedSphere.unitigs` + `tetranucleotide_frequency` + `ReferenceSphere`，未新造原语 |

## 诚实边界

- 单端（仅 R1），无 paired 长边 → 无 bridging（F12 的长边能力此处用不上）；
- 4-genome panel 缺肠道物种 → 大部分簇会 unattributed（F3/F7 的 panel 缺口，非算法问题）；
- 30k reads 的 unitig 数/长度受浅层+多样本限制（F4：64.5% singleton），簇是「物种级结构存在性」
  的诚实断言，非定量物种画像；
- `qualification_claimed` 仍只覆盖 P4 包络。
