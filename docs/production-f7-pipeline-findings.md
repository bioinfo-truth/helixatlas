# 生产包络 — F7 真实宏基因组端到端 pipeline findings（revealed development）

Status: **revealed development**（`qualification_claimed: false`，仍只覆盖 P4 包络）。
Prereg: `docs/production-f7-gate-spec.md`（frozen before outcomes）。

## 结论一句话

F7 把「composition 分 bin → multi-owner 命名 → 丰度」串起来跑通了，但得到一个**诚实的关键
负面结果**：**composition 这步不能用 100bp 原始 read，必须用 contig 级窗口（≥1–2kb）**。
受控臂里，read 级 TNF 连 Segatella（不同门！）和 E. coli 都分不开（k-means K=2 得到 64%/
81% 混合的 bin）；而 F6 用 2kb contig 时 Segatella 分离 99%。真实臂里，bin 组内散布 0.114
> 组间质心距离 0.079——read 级 TNF 噪声淹没了信号。

## Gate 结果

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 结构（≥ 5 非平凡 bin） | 10 个非平凡 bin，GC 27–63% | ✅ GREEN |
| G2 一致性（组内 < 组间） | 组内 0.114 > 组间 0.079 | ❌ RED（见修正 1） |
| G3 去碎片化（E. coli 坍缩 1 bin） | read 级连物种都分不开，机制无法在此演示 | ❌ RED（见修正 1） |
| G4 诚实命名 | 命名如实记录，但 panel 缺肠道物种 → 全被归给 E. coli | ✅ GREEN（暴露 panel 不足） |

## 受控臂（3 E. coli + Segatella，read 级 TNF，K=2）

| bin | size | 物种混合 | 命名 top |
| --- | --- | --- | --- |
| 0 | 4478 | ecoli 2878 + segatella 1600（64% ecoli） | 4 基因组支持 ~0.38–0.44（混合） |
| 1 | 7522 | ecoli 6122 + segatella 1400（81% ecoli） | E. coli ~0.59 + Segatella ~0.23（混合） |

**read 级 TNF 连「不同门」的 Segatella 都分不干净**——对照 F6 的 2kb contig 上 Segatella
99% 分离，差别就是 **contig vs read 长度**。所以 G3 的去碎片化机制（E. coli 三株坍缩一 bin）
在 read 级无法成立，它只在 contig 级成立（F6 已证）。

## 真实臂（ERR16080110，200k reads，K=10）

- 10 个非平凡 bin，GC 27–63%（组成结构**在群体层面**存在）；
- 但组内散布 0.114 > 组间 0.079（read 级 TNF 噪声主导，bin 是「重叠的胖团」）；
- 命名全被归给 E. coli（panel 里唯一肠道相关是 3 株 E. coli，其余 197 株是散装非肠道）——
  复现 F3 的「panel 不足」，且证明**换 bin-then-name 也救不了命名库缺口**。

> 修正 1（G2/G3）：预注册假设 100bp read 的 TNF 够做 binning。F7 证伪了这一点——
> read 级 TNF 噪声（组内 0.114）大过物种间质心差（组间 0.079）。composition 需要
> **contig 级窗口**（F6 的 2kb 已证 99% 分离）。这修正了 G2 的方向（该比的是 contig 级
> 组内 vs 组间），并把 G3 的成立前提从「read 级」上移到「contig 级」。

## 过程中的一处实现修正（如实记录）

初版命名用 `reads[:N]`（取 bin 里**前 N 条** read），而受控臂里 read 按基因组顺序加入，
导致命名采样全部来自 E. coli，support 虚高到 0.98；改为随机采样后降到 0.44（诚实）。这是
「先顺序、后随机」的采样偏差，已修正。

## 结论与下一步

F7 的净收获是**精确定位了 pipeline 缺的那块**：composition binning 之前要有一个
**contig 聚合**步骤（把 read 连成 ≥1kb 的窗口，再算 TNF）。这正好呼应之前的「要不要链
contig」讨论——答案是：

- **composition（分物种）**：需要 contig 级窗口（不是完整组装，≥1–2kb 即可）；
- **相位（分菌株）**：需要同分子跨变体（read/insert 内），contig 帮不上（E8 的硬边界）；
- **命名**：需要肠道参考库（F3/F7 的 panel 缺口）。

下一步候选：F8 = 加一个轻量 contig 聚合（sphere 短边 walk 把 read 串成 contig / 或
k-mer 扩展成伪 contig），再做 composition binning，重跑受控臂验证 Segatella/E. coli 分离
回到 99%。

## 诚实边界

- 真值未知，真实臂只做结构与一致性断言；受控臂有真值（用于评估，不参与算法）；
- read 级 TNF 失败是**粒度问题**（F6 已提示），不是 composition 信号本身无效；
- `qualification_claimed` 仍只覆盖 P4 包络。
