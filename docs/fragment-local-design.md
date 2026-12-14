# Fragment-first 端点上下文机制参考实现

2026-09-30。此实现是有界工程机制，不是最少 genome/copy solver、存在调用或独立资格验证。它不要求 unitig、contig、major path 或参考 genome。结果仅说明给定局部语言中的兼容性响应如何细分，不能推断一个分子的真实 copy origin。

## 实际数据流与现有 V21 缺口

`raw_read_soft_factors.build_raw_read_soft_factors` 已保留 `RawReadWalk`、placement、质量和来源，但以 `major_context` 建立局部坐标。`late_paired_link` 在已有局部候选上登记符号 scaffold，`scaffold_phase_merger` 发布跨 event 的分子级软证据，`local_equivalence_merger` 提供局部精确软因素 oracle。这些组件有用，但没有提供以指定 seed fragment 为边界、无需 major carrier 的默认入口。

新增实现复用 `PairObservation`、`RawReadWalk` 与 `sequence_to_kmer_walk`。具体调用链：

```mermaid
flowchart TD
    P["PairObservation: seed 与原始 basis pairs"] --> V["_canonical: 分子ID去重、序列/质量验证"]
    V --> R["_reads: R1正向、R2反向互补及质量反转"]
    R --> S["FragmentSkeleton: seed两个walk + SymbolicBridge"]
    R --> C["_contexts: seed完整read在原始read中的全部exact occurrences"]
    S --> I["LocalInterpretation: 两端context组合、来源及可共享的raw frame"]
    C --> I
    I --> B{"枚举预算"}
    B -->|超限| U["resource_unresolved: 不返回评分前缀"]
    B -->|完整| E["seed evidence响应 + 观测等价类"]
    N["新增独立原始paired fragment"] --> M["_read_placements: 实际序列锚定、保留offset/来源"]
    M --> J["_response: 联合互斥placements profile"]
    E --> J
    J --> Q["逐分子response vector + future frontiers分区"]
    Q --> X["类细分或冲突未解; seed origin始终未解"]
```

代码入口与数据结构位置：

- [配置与预算](../helixatlas_path/fragment_local.py#L23)、[seed skeleton](../helixatlas_path/fragment_local.py#L86)、[条件解释](../helixatlas_path/fragment_local.py#L94)。
- [上下文生成](../helixatlas_path/fragment_local.py#L195)和[分子响应](../helixatlas_path/fragment_local.py#L124)。
- [联合placement评估](../helixatlas_path/fragment_local.py#L246)、[响应分区](../helixatlas_path/fragment_local.py#L279)。
- [创建局部问题](../helixatlas_path/fragment_local.py#L324)、[新增证据细化](../helixatlas_path/fragment_local.py#L356)。

这些锚点是本次实现版本的起始行，完整定义以当前代码为准。

## 一个解释包含什么

Seed 的每条 oriented read 是骨架端点。原始观测 read 内若包含完整 seed read，则每个 exact occurrence 许可一个相对坐标上下文；向两侧最多保留 `extension_bases` 个已观测碱基。没有其它观测也返回 seed-only 两端和符号 bridge，不作阴性解释。

上下文按 `(sequence, seed_start, seed_sequence)` 合并表示，汇集所有原始 observation IDs、molecule IDs 和 offsets。两个不同分子观察到相同上下文不会制造两个生物候选。不同重复上下文保留为不同解释；这是 seed placement 的条件性上下文备选，不是 genome 身份。

两端的组合全部保留，未测序 bridge 的 sequence 始终为 `None`。仅当两端可提升到同一个原始 read 的坐标 frame，才记录从观测 frame 导出的候选 span。这个 span 仍不能把 seed 分子的中间序列变为已测序事实。不同原始 reads 的坐标不能直接相减。

## 分子评分和等价关系

构造 basis 为解释提供已观测局部语言，并保留全部序列、质量和分子来源。构造本身不计支持票；初始评分只包含 seed。basis 分子的兼容性意见须通过 refine 显式登记，重复登记不会重复计数。这个阶段拆分是实验 API 的明确边界，不代表 basis 在通用联合模型里无需解释。

对于新 fragment，每个 mate 在各端点 context 中通过**完整 seed read**的实际序列锚点建立相对 frame，枚举所有 occurrences。单个共享 k-mer 不会被当作唯一位置。当前版本对缺少完整 seed anchor 的 read 保留为 neutral；不能据此断言它与候选不相容。

每个位置只比较已观测 context 范围内的碱基。匹配贡献零，mismatch 贡献有限的质量相对兼容性 `log((error/3)/(1-error))`；没有质量使用 fallback，Phred 0 为无信息。落到 context 外的部分未知、不扣分。它是机制用 compatibility opinion，不是校准似然或 posterior。

两 mate 的所有 placements 形成联合备选。保留端点索引、相对位置、原始 frame 起点，以及每个 joint placement 的关系状态。如果两 mate 共享一个实际 raw-read frame，则评估**这个新 fragment 自身**的 span（包含其 R2 长度）与软 insert 模型：

`log(artifact_floor + (1-artifact_floor) * exp(-z*z/2))`。

所有有限几何都保留非零 artifact 分量；远距、反向或异常 insert 不造成生物硬剪。若不存在共同 frame，关系明确标为 `symbolic_unresolved`，端点 mismatch 意见仍可发表，但不能被称为已证明配对 linkage。此版本未完整展开不同 frame 的符号 linkage。

每个 unique molecule 对每个解释只发表一次 joint profile 的最大兼容性；不是将两 mate 的独立最优位置拼成已测联合支持，也不是按 placement 数量累加支持。这是保留布局 audit 的 max profile，尚未 marginalize latent layouts。

观测等价类基于每个已登记分子的 `(applicability, log_weight)` 响应向量及两端未来 frontier k-mers，**不是累计总分相等**。类别保存全部成员，成员继续保存内部路径、来源与几何；合并不丢弃未来可区分的内部状态。生物软证据不能删除候选。多个分子的最优集合没有共同交集时返回 `conflicting_evidence_unresolved`，保留所有相互冲突响应。

## 重复例子的准确含义

机制 fixture（`k=3`, `extension_bases=5`）：

- Seed: R1=`ACGTA`，oriented R2=`GGTCC`，输入 R2=`GGACC`。
- 一个原始 basis read: `GGGATACGTAGGGGGCCCCGGGCTACGTAGGGGG`。
- R1 occurrences 的 raw offsets 为 5 和 24。两局部 context 为 `GGGATACGTAGGGGG` / `GGGCTACGTAGGGGG`，frontiers 均为 `GGG` / `GGG`。
- R2 保持 seed context，连接保持符号。
- 初始两个条件解释对 seed 响应相同，处于同一个类；新增独立 fragment 的 R1=`GGGATACGTA` 在两个上下文产生不同质量兼容性，类细分为两个，候选一个也不删除。

**新增分子支持 A context 不证明原 seed 来自 A。** basis read 同时观测两个 copies，新分子放 A、seed 放 C 仍可成立。这里细化的是 conditional co-location 的端点上下文响应；API 始终返回 `seed_origin_status='unresolved'` 与 `genome_copy_status='unresolved'`。不能叫 placement resolved、strain presence 或 genome identity。输入没有人为加入“正确位置”标签。

## 验证与资源限制

机制测试在 `tests/test_fragment_local.py`，主代理独立验收在 `tests/test_fragment_local_acceptance.py`。覆盖 seed-only、重复歧义、响应细分且 origin 未解、分子去重与ID重命名、顺序/分批不变性、不同响应但累计同分、无关与部分锚定证据 neutral、明确冲突、真实 paired geometry、极端有限 insert、质量/ID/ACGT验证和超限。

`max_interpretations` 限制完整双端解释乘积；超限没有解释前缀。`max_joint_placements` 限制一轮 evidence×interpretation 联合布局评分；超限清空 responses/classes，保留完整原有解释和骨架，返回资源未解。`required_interpretations` 是精确乘积；正常完成时 `required_joint_placements` 是实际枚举数，超限时是已检测的需求下界（不为了报告总数继续耗费资源）。预算作用于枚举阶段，原始输入和context来源登记尚无流式内存保证，不是生产性能承诺。

当前明确缺口：完整seed-anchor的限制；后续证据只重评既有上下文、不自动增长语言；context半径是工程范围而不是生物阈值；质量模型没有library/copy/abundance校准；不同raw frame间的linkage与copy归属尚为符号；候选Cartesian枚举尚未quotient压缩；未解跨局部问题的联合解释、最少genome假设或生物资格验证。下一步应建立允许新分子在不同copy上解释的joint latent layouts，而不能将此次条件profile直接推广为seed placement解析。
