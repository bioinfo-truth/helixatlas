# 第 3 阶段真实 PE150 验收记录

按[冻结方案](fragment-stage3-final-protocol.md)，先冻结代码、选种子规则、FASTQ 切片、insert 校准及参考材料。完成所有发现后再启用独立参考比对。每个窗口记录物理 fragment 的配对候选、轨迹证据支持、可行备选、路径求解状态和各步骤耗时。跨参考 contig 的观测单列，用于说明 seed 参考框架的覆盖边界。

新窗口来自 inStrain 技术复测 `SRR12324253` 和 Treichel 梯度 mock `ERR14788580`。两者均取归档原始顺序第 1,200,001 至 1,560,000 对，并冻结各 12 个新 seed。Treichel 在所筛查的 96 个候选中缺少直接多位移信号，仍按冻结的排序和样本数执行。筛查标签只描述原始锚点，真正的参考错位和歧义由评分判定。

Treichel 原始批跑在第二个窗口停留，启动约 8 分 37 秒后终止，保留所有基线结果。使用相同发现代码和冻结参数分窗重放，给每个孤立进程 90 秒的操作性上限。未返回者保留 `operational_unfinished`，与算法在冻结几何预算下返回的 `resource_unresolved` 分开。该恢复办法在参考揭示前记录，未调整任何科学门槛。`ERR14788580.1440008` 的独立诊断显示，第二轮的 3 个锚点返回 211,637 个不同配对序列组和约 134 万索引命中，形成 211,852 个单端选项、0 个整对候选。

## 判定

**本轮验收已执行，第 3 阶段独立局部资格未通过。** Treichel 有四个固定窗口运行未完成，覆盖两个原入口可独立核对的正确放置。新文库虽已实际测到误接候选，带独立起点的真实分支仍未获得完整的局部解释。

| 对照 | 完成局部求解 | 局部证据不足 | 算法预算未解 | 运行未完成 | 原入口已核对的正确邻域放置保留数 | 新入口可核对错位 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| inStrain 原 12 个 seed `SRR12324252` | 6 | 5 | 1 | 0 | 108 / 108 | 0 |
| inStrain 新 12 个 seed `SRR12324253` | 5 | 4 | 3 | 0 | 9 / 9 | 0 |
| Treichel 新 12 个 seed `ERR14788580` | 2 | 6 | 0 | 4 | 2 / 4 | 0 |

旧 inStrain 的结果逐窗口复现旧入口状态与物理放置清单。本轮评分只计邻域中的其他 fragments，旧报告的 114 包含 6 个可核对的 seed 自身。新 inStrain 有两个可核对的不符候选，一个为相对坐标错误，另一个为方向错误，均未获轨迹支持。三个窗组共 119 个参考正确的邻域放置获得支持。另有 75 个获局部支持但无法精确参考核对的放置，以及 1 个映射到不同参考 contig 的放置，均单列。四个未完成窗口未贡献新入口的可评分放置。Treichel 未能复现的两个正确物理放置分别位于 `ERR14788580.1440016` 和 `ERR14788580.1440039`。

两个新 inStrain 窗口 `SRR12324253.1440680` 与 `SRR12324253.1440760` 有每种等位各至少两个不同的高质量双端起点，但局部联合求解耗尽预算。因此记录了分支证据，完整的可行解释未得到验收。BL020 两种深度均保留 11 个目标正确位置，两个旧错位均未重现。合成重复位置、双位点相位穷举及稀疏分支均通过。664 项单元测试通过，默认 PE150 验收的非计时输出与冻结结果一致。

已返回窗口的单次计时分开记录。两组 inStrain 各 12 个窗口的累计寻址约 0.89 和 0.75 秒，逐 seed 初建索引合计约 25 和 24 秒。Treichel 已返回窗口的累计寻址约 19.55 秒，四次超时另列。索引减少了每轮全输入扫描。高频锚点在单端传播中扇出到大部分输入时，仍可能使后续搜索超出实际运行范围。跨窗口 `genome/copy` 资格继续遵循[原第 3 阶段证据边界](fragment-real-pe150-checkpoint.md#正式验收尚需回答的问题)。

## 重放

外置盘 `stage3_benchmarks/validation/stage3_final_acceptance/` 保存冻结清单、输入切片、原流程对照、新入口发现结果、逐分子参考评分及验收判定。`algorithm.sha256`、`rubric_with_operational_status.sha256`、`reference_inputs.sha256`、`frozen_selection.sha256` 和 `frozen_discovery.sha256` 记录运行各环节的身份。原判定脚本及散列也保留。

按文库依次运行 `python -m scripts.fragment_stage3_acceptance freeze|discover|score RUN STAGE OUTPUT` 的对应子命令。三个 `freeze` 和三个发现记录应在首次 `score` 启动前落盘。出现相同的批跑阻塞时，`python -m scripts.fragment_stage3_recovery STAGE OUTPUT ERR14788580 --seconds 90` 会生成单独的恢复文件，并记录未完成窗口。BL020 和合成对照使用 `python -m scripts.fragment_indexed_context_validation --bl020-stage STAGE`。`python -m scripts.fragment_stage3_acceptance_summary OUTPUT` 从落盘结果重算验收判定。`STAGE` 为归档数据根目录，新重放使用独立的 `OUTPUT` 目录。
