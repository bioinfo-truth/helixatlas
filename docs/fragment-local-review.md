# Fragment-first 最小机制验收记录

日期：2026-09-30。DSH subagent 负责实现与机制测试，主代理负责设计审查、独立反例和最终验收。验收依据为 [fragment-local-acceptance.md](fragment-local-acceptance.md)。

## 通过的范围

新增 `helixatlas_path/fragment_local.py`：输入一个 seed `PairObservation` 及原始 paired observations，建立定向双端 skeleton 和符号 bridge；由原始 read 中完整 seed-end 的实际 occurrences 提供有限端点上下文；保留解释及 provenance，按逐分子的兼容性响应和 exposed frontiers 分组；新增独立 fragment 可以细分响应等价类，但不会按分数删除解释。

重复机制例子初始有一个类、两个成员。加入实际 unique-flank read 后分为两个响应类，两个候选仍保留。`seed_origin_status` 与 `genome_copy_status` 始终为 `unresolved`，bridge 没有填入推测序列。这个结果通过的是 **conditional endpoint-context** 机制，不是旧 seed 的物理 copy 定位，也不是完整 genome hypothesis 推断。

## 审查中修正的关键问题

1. 新分子观察到 copy A 上下文，不代表旧 seed 来自 copy A。实现与说明显式保留来源未解及条件共定位范围。
2. 两 mates 分别取最佳分数再相加会拼接不相容 placements。现在记录联合 placements，仅在共享原始 read 坐标框架时按该新 fragment 自身长度/位置评估几何；其它关系保持 `symbolic_unresolved`。
3. 初始 repeat fixture 的 exposed frontiers 不同，不能作为一个类细分成两个的对照。修正 raw-read flanks 后独立验证了真正的 1 类/2 成员 → 2 类/2 成员。
4. 增加独立的联合 layout 预算。超限返回 `resource_unresolved` 与预算需求下界，清空不完整响应/类别，保留已完整建立的候选和 seed skeleton，不输出截断后的唯一答案。
5. 对极端有限 insert 参数使用饱和的有限 artifact-mixture 权重，避免平方溢出或硬删除候选。

## 验证结果

- DSH 的新机制测试：16 项通过。
- 主代理独立验收：11 项通过，包括重复成员保持、copy-origin 反例、重复 donor 不增加候选/分数、输入重复/顺序、冲突、无关证据、seed-only、两类资源超限、非法身份/非有限参数，以及直接从原始 read 坐标手算新 fragment insert 权重的 oracle 对照。
- 研究模块全量：605 项通过（含上述 27 项）。
- 历史根目录全量：251 项通过。
- V19 发布校验：`valid=true`。
- Wiki/README 链接检查：13 个 Markdown 文件，0 issues。

## 尚未实现与下一步边界

- 仅支持 uppercase A/C/G/T，完整 seed-end exact anchor 是保守招募条件；只有部分重叠或 noisy anchor 的 reads 不会细化解释。
- 新 evidence 只对冻结上下文发布兼容性 opinion，不自动扩展候选。局部范围增长、多 read 的 provenance-preserving cover 和局部问题之间的 joint language 尚待实现。
- max/OR 兼容性 profile 不是校准的 marginal likelihood/posterior；尚无联合 error、flow、copy、genome 模型。
- 实现是有上限的端点上下文与联合 layout 枚举，不是通用压缩 genome/copy solver。预算不约束原始输入保存、上下文 occurrences 的提取或 provenance 成本。
- 尚未完成真实数据泛化或独立资格验证，不改变 V19 发布边界与任何历史冻结实验。

下一步应围绕 **部分重叠 reads 如何保持来源地扩展 fragment 局部语言** 设计新的机制对照；随后处理跨局部问题的 copy/genome 竞争解释。不能把这个闭环的通过解释成应返回 unitig 组装路线。
