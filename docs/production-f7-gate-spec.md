# 生产包络 — F7 真实宏基因组端到端 pipeline gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

把已验的 reference-free 原语拼成一条真实宏基因组上的端到端流程，并验证它能修掉 F3 的
**碎片化**：F3 用 read 级 last-wins 把同一株 E. coli 的 reads 拆成 K-12 35.7% / RM9387
24.6% / O157 18.6% 三个标签（合计 ~79%）。F7 改用「**先 composition 分 bin、再 multi-owner
命名**」：composition 分不开近缘菌株（F6 已证 28–46% ≈ 随机），所以三株 E. coli 会**坍缩进
同一个 bin**，命名报「E. coli 重叠簇」而不是三个任意标签——这是 F5 multi-owner 语义 + F6
composition 的合流。

## 材料（frozen）

- 样本：`ERR16080110`（F3/F4/F6 同源），reservoir 采样 200k reads。
- 命名 panel：与 F3 同源的 200 基因组散装 panel（multi-owner `ReferenceSphere`，值基采样）；
  真值未知，故只做结构/一致性断言，不做正确率断言。

## 方法（frozen）

1. **composition binning**：per-read 链对称 TNF（`composition.tetranucleotide_frequency`，
   复用 F6）→ k-means K=10（seed 固定）分 bin。
2. **bin 画像**：每 bin 报 size（占比）、平均 GC、TNF 质心与组内散布。
3. **multi-owner 命名**：对每 bin 采样 k-mer，匹配 `ReferenceSphere`，报
   support(g) = 命中 k-mer 中拥有者含 g 的比例；top 基因组 + support、以及「重叠簇」（
   多个同种 support 相近）作为该 bin 的命名。
4. **丰度画像**：各 bin 的 reads 占比。

## Gates

| gate | 内容 |
| --- | --- |
| G1 结构 | TNF binning 得到 ≥ 5 个非平凡 bin（每个 ≥ 2% reads） |
| G2 一致性 | bin 组内 TNF 距离均值 < bin 质心间距离均值（分群是凝聚的） |
| G3 去碎片化 | E. coli 三株坍缩进**同一个** bin：top 命中为 E. coli 的 bin 数 = 1（不是 F3 的 3 个标签） |
| G4 诚实命名 | 每 bin 的命名 support 被如实记录；无 panel 命中的 bin 报 unknown + 占比（panel 不足） |

## 诚实边界

- 真值未知：F7 只做**结构 + 一致性 + 去碎片化**断言，不宣称物种/丰度正确率；
- 200 基因组散装 panel 非肠道库，unknown 占比高是预期（F3 已证 84% 未归属）；
- k-means 的 K=10 是固定输入；簇数与物种数不必相等（同一物种可裂成多 bin 或相反）；
- 菌株级仍受短读边界约束（E8）：本步只到物种级画像；
- `qualification_claimed` 仍只覆盖 P4 包络。
