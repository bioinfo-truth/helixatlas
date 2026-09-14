# 生产包络 — F23 全量肠道参考命名 gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

F21 修好了 naming 报告（overlap-cluster + support 分布，替代强制单 top）；F22 自查证明
mock 的「17.5% pin」根因是 300k-read 低覆盖组装的伪影（81% unitig 零命中），naming 在
可命名 unitig 上 TPR=100%。F23 做两件事：

- **Part A（direction a 全量 panel）**：把参考面板从 46 扩到 **300 个 UHGG v2 物种代表**
  （质量过滤 + 门纲分层抽样），预标注进 ReferenceSphere，对缓存的 795 条肠道 unitig 重新
  命名，检验「覆盖度提升 + 命名保持诚实」。
- **Part B（direction c 修复）**：对 F22 的 63 条 mock unitig 加 `min_matched` 下限重分析，
  给出干净的「可命名 unitig 上的 TPR」，不再用「伪影充分母」。

## 材料（frozen）

- **Part A**：`data/ncbi/production_f23_gut/`（300 个 UHGG v2 物种代表，`manifest.json`）；
  查询集 `data/ncbi/production_f18_gut/unitigs_cache.json`（795 条，≥500bp）。
- **Part B**：`data/mock_unitigs_cache.json`（63 条）+ 10 个 Zymo 成员参考（同 F22）。

## 方法（frozen）

1. ReferenceSphere(k=20) 预标注：Part A（300 基因组）用 stride=13（内存 ~72M 节点/9GB，
   实测 139.8k 节点/Mbp）；Part B（10 基因组）用 stride=7（与 F21/F22 一致）；
2. 每条 unitig 算 `matched`（命中的索引 k-mer 数）+ 每基因 support = 命中含 g 的 k-mer 比例；
3. 分类（support 阈值 0.95，`min_matched` 下限）：
   - `unattributed`：matched < min_matched，或 matched ≥ min_matched 但无基因 support ≥ 0.95；
   - `pinned`：恰一个基因 support ≥ 0.95；
   - `overlap_cluster`：≥2 基因 support ≥ 0.95（诚实报集合，不强制单 top）。
4. 报告 top-5 support 分布（每条 unitig 的 top 命中的 support 直方）。

## Gates

| gate | 内容 |
| --- | --- |
| G-A1 覆盖 | Part A 的 attributed 率（matched ≥ min_matched）> F21 46-panel 的 attributed 率（≈51.2%） |
| G-A2 诚实 | Part A 的 overlap_cluster + unattributed 报告存在，且不出现「0 命中强制单 top」 |
| G-B1 TPR | Part B 在 min_matched=10 时，可命名 unitig 上 clean-pin 率 ≥ 0.85 且误归属 = 0 |
| G-B2 伪影 | Part B 伪影率（matched < min_matched）与 F22 的 81% 一致（约 ≥ 0.7），证明分母问题 |

## 诚实边界

- Part A 的 300 面板是「质量过滤 + 门纲分层」的代表性子集，不是全部 3331 个合格物种；
- `qualification_claimed` 仍只覆盖 P4 双基因组包络；
- Part B 不重新组装（仍 63 条 unitig），只重算分母与下限，验证 F22 自查结论。
