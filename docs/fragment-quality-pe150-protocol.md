# PE150 替换错误与局部分支证据验收

预试种子 12791 通过后冻结。留出种子为 12801–12804。沿用采样计数验收的校准区间与 PE150 局部结构，单独改变碱基观测及质量标记。

| 源码 | SHA-256 |
| --- | --- |
| `scripts/fragment_quality_flow.py` | `0ecc957c08478a4b1a872b3a4f204669abeb8dc214aeb7078d617f8f755dbec0` |
| `scripts/fragment_quality_validation.py` | `5ba09882e3985dbe3c0cbdf89e3c8da07d2a96fb59cf37543afab6f2f145faac` |
| `scripts/fragment_sampled_flow.py` | `5f4fc8a45d96903a1974e75d09dc5c0323f80f0373f1092715c0d549297d337d` |
| `scripts/fragment_sampled_pipeline.py` | `3a75b8d4cd4060921a083718e01f89da26c8477e8d5adace40e8eafe01b00490` |
| `scripts/fragment_sampled_validation.py` | `9e19755feceeb8c0e90b3a34b350d5d412ee6d7e01d049fb35f8151e3a573bd6` |
| `scripts/fragment_multi_seed.py` | `9c0460d7837e54f4e220ea4b9ab4c8abd5531d1e0833d8e20f0d3135f3120da5` |
| `scripts/fragment_pe150_validation.py` | `a84ec528307ee0ebd0e6902d4dbcf23ee7465a5bb4bbdd359cd11022bc105d4e` |

## 局部约束

启用质量模式时，每个 seed 同时保留原始双端序列和质量，两个端都须满足显式质量门槛。完整高质量记录先独立形成有根局部放置。JSON 的 `q1` 和 `q2` 使用 Phred+33。默认 Q20 以下的碱基作为未知。原始字面、质量和物理 ID 保留。低质量观测的每个端至少须有一条 24 bp 未遮蔽定位词。只有已由独立未遮蔽双端完整见证、且两端未遮蔽碱基全部一致的模板才产生放置选项。缺少见证的测量分子保持未解。多个完整模板可在相同坐标产生不同等位状态，也可在不同坐标产生不同计量角色。所有选项使用同一个物理容量。抽样计量继续用原有按来源和汇总的上下界。[SAM 规范的 Phred+33 定义](https://samtools.github.io/hts-specs/SAMv1.pdf)

当字面模型只有两个或更多 genome，或发生采样模型冲突时，对单分子高质量差异进行敏感性核验。候选须在已核验的固定全长双端布局上仅与另一独立模板差一个碱基，且周围已核验片段对该碱基的支持只有一个独立物理 ID。统计位点时，每个物理片段只计一次；有多个备选布局时，只有所有布局都支持的位点碱基可计入确定支持。记录每种碱基的独立物理数和固定双端起点数。逐一检验该碱基作为未知时对下界和采样相容性的影响。两种解释同时保存；下界或冲突因一次替换假设而改变，或者该核验本身未解时，发布的 genome 下界保持未解。核验只覆盖当前完整模板和一次单分子替换，每次至多检查 8 个此类候选。

## 冻结对照

- 留出矩阵为 4 个随机模板 × 曝光 40、160 × 单 genome 和两个 genome × 两种低质量扰动，共 32 个 PE150 池。每个池使用已知剂量所对应的固定整数计量，隔离测序错误。marker 和局部上下文的物理片段保持可核验，每个计量通道保留一份独立的完整读段。对其余计量片段分别以 15% 或 35% 概率引入质量标记。每端随机标记 2 或 4 个 Q6 碱基，A/G 计量左端另外标记变异位点；各标记位点按 Q6 对应概率发生替换，其余标记保持原碱基。未标记位置保持无替换。由独立逐模板字面枚举核对所有可用放置。
- 32 池均须保留真值组态。单 genome 池均须保留 `minimum_genomes = 1` 及观察等价的双 genome。曝光 160 的 8 个双 genome 池至少 6 个须稳定排除单 genome。记录遮蔽位置和真实替换数、同布局不同计量状态的组数、核验操作量。测量模板不足、未知完整放置、缺 seed 质量和预算限制分别保留未解。
- 低曝光高 Q 压力对照仅加一个实际错误的 Q35 碱基。字面解给出下界 2，敏感性核验须找到可行的单 genome 解释并保留下界未解。另做高覆盖对照，在同一个已校准位点加入一个孤立高 Q 错读，记录周围确实覆盖到该位点的 A、G 和错误碱基支持及其起点。要求一次未知碱基的反事实重新恢复单 genome，并保留原始读。匹配的稀疏真实分支对照，在高覆盖主路径旁由两个不同 PE150 起点的物理分子支持 G，须保留两份原始支持。
- 重复位点的三个分子各自的两个备选放置仍对应 marker 和区域流量。精确数量查询须保留全部同时相容的分配。同一布局的不同等位态也须作为联合求解的备选保留。

```shell
.venv/bin/python -m scripts.fragment_quality_validation > results/fragment_quality_pe150.json
.venv/bin/python -m scripts.fragment_sampled_pipeline input.json
```
