# 双 seed 校准流量与 genome/copy 结果

双 seed 联合窗口的原始放置和物理 ID 已接入有界 genome/copy 求解。校准流量来自计量队列中的已注册分子，等位计数由每种可行双端放置的原始碱基决定。算法联合检验分子放置、来源、丰度与整数 copy 数，并保留所有符合给定模型的组态以及最少 genome 数。[冻结方案](fragment-calibrated-flow-protocol.md) · [结果](../results/fragment_calibrated_flow.json)

## 留出验收

六个留出种子各跑五个面板，共 30 个结果。各次验收的全部可行组态与逐物理分子、逐来源穷举一致。两次正式输出逐字节一致。

| 对照 | 可行 genome 数 | 可行 genome/copy 组态 | 最少 genome 数 |
| --- | --- | ---: | ---: |
| 单 genome 多 copy | 1 | 2 | 1 |
| 两个 genome | 2 | 2 | 2 |
| 两个 genome 加 A–A 连锁 | 2 | 1 | 2 |
| 两种 genome 数都可行 | 1、2 | 28 | 1 |
| 两种 genome 数加 A–A 连锁 | 1、2 | 22 | 1 |

单 genome 面板的 marker 折合一个整数丰度单位。每个 A/G 区域同时观察到 A 和 G，因此单 genome 至少要各持一份 copy。该面板的两种组态来自重复区两个位置的 `1/2` 和 `2/1` 分配。

在要求至少两个 genome 的面板中，marker 折合两个丰度单位。若只采用一个 genome，每种区域等位流量都必须是 2 的整数倍。四个可唯一计量的等位状态各出现一次。输出包含四组直接反例，连同其物理分子组、实际计数和所需倍数。跨区域 A–A 双端分子留下此前两种双 genome 接法中的一种。

## 放置歧义怎样改变 genome 结论

在同时允许 1 和 2 个 genome 的面板中，六个同序列的独立双端分子都可以放在两个重复位置之一。一个 genome 允许 `2/4` 或 `4/2`，两个 genome 还允许 `3/3`。若提前固定成平均分配，单 genome 解释会被误排除。新入口保留每个物理组的全部可查询分配约束。新增 A–A 连锁后可行组态从 28 减至 22，两个 genome 数仍同时可行。

同一物理 ID 跨窗出现和重复登记均只计一次。独立来源即使观测到同一等位，也有各自的丰度和 copy 容量。容量对照证实，配对证据只允许一个来源时，分子也只能消耗该来源的容量。产额及实测分子数同步翻倍后，可行组态保持一致。

## 适用边界

当前结果以给定候选窗口、已声明的理想采样设计、单 copy marker、整数样本产额和 copy 数上下界为条件。物理 ID 的计量归属及捕获布局是校准输入。实际计数及可行分配由 reads 推导。验收使用无噪声固定读长、一处分支位点一个计量区域的开发型合成数据。真实样本中的抽样波动、覆盖偏差以及如何独立确定单 copy marker 仍需验证。

缺少关键 marker、缺少可证明的计量放置、计量漏掉已观测变异或 marker 产额不相容时，保留局部结果并报告 genome/copy 未解。局部和 genome 求解分别有预算。未放置的物理分子仍可回查，seed bridge 保持未知。输出的 genome 组态是给定区域下的等价来源，不包含全序列或具体分类身份。

## 运行入口

输入 JSON 的 `windows` 与双窗口入口相同。可选的 `calibration` 由 `marker_starts`、`marker_ids`、`marker_yield`、`flow_ids` 和 `regions` 组成。区域对象提供 `name`、`starts`、`sites`、`maximum_copies` 以及可选的 `minimum_copies` 和 `yield_per_copy`。采样位点以按 seed ID 排序后的第一窗 R1 为原点。输出给出区域状态顺序、每类 genome 的 copy 向量、丰度、按来源计量容量和物理组可行性约束。

可通过 `allocation_queries` 查询组在指定双端布局上的精确数量。每项提交 `translation`、以零为起点的 `alternative` 序号和 `counts` 数组。每条 `counts` 包含物理组首个 ID `group`、双端坐标 `starts` 及 `amount`。当前明确缺少的组态返回 `explanation_unresolved`。

```shell
.venv/bin/python -m scripts.fragment_calibrated_flow_pipeline input.json
.venv/bin/python -m scripts.fragment_calibrated_flow_validation
```

63 项既有 fragment 单元测试、独立逐分子对照、CLI 分配与未解状态测试均通过。
