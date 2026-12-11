# XT2 系统架构与数据契约（讨论初稿 v0.1）

2026-12-11 · 待评审。本文描述逻辑模块和最小数据契约，不要求新建同名模块、重写现有实现或立即更改公开 API。以现有 [算法设想](../wiki/algorithm-concept.md)、[ROADMAP](../../ROADMAP.md) 和 [算法设计初稿](algorithm-design.md) 为依据。[实施入口](README.md) · [实验计划](benchmark-plan.md)。

## 1. 总体架构

```mermaid
flowchart TD
    I["匿名输入：paired FASTQ + 文库配置"] --> O["Observation Store：原始身份与来源"]
    O --> S["Sphere Engine：有向 walk"]
    S --> F["Observed Flow：稀疏激活状态和边"]
    O --> P["Pathlet / Placement：精确区间及回查"]
    F --> P
    P --> C["Constraint Engine：Fragment skeleton、距离与相容性"]
    C --> H["局部候选、Loop 展开"]
    F --> H
    H --> J["C 局部推断 / D 跨区联合结构"]
    O --> J
    K["独立校准产物"] --> J
    J --> R["预测、合法集合、软支持及未决"]
    R --> E["独立 Evaluator：冻结参考与评分"]
    T["仅评分端可读的真值"] --> E
```

预测与评价是不同权限域；真值、生成标签、隐藏坐标和正式评分结果不进入调参或预测。状态及轨迹的几何坐标属于可选表达层，非主线前置。当前不实现 Reference Path Atlas、不加载参考分类标签。

## 2. 现有资产优先复用

以下路径已由公开仓库文档和关联 PR 定位，不声称本稿已经逐行核验或复跑。

| 逻辑能力 | 现有入口 | 建议工作 |
| --- | --- | --- |
| Sphere / Observation | [有向回放说明](../directed-path-replay.md)；[replay.py](../../helixatlas_sphere/replay.py)；#154 | 直接保留 raw/comparison 两视图、原始坐标、实测边和三项计数；增加数据契约检查仅限真实缺口 |
| Pathlet / Flow | V20R codec、flow、既有访问索引，及 #154 回查 | 验证是否能以既有访问记录构建共享段；保持整段支持与逐边支持分离 |
| Fragment / Loop | [局部回路](../repeat-loop-fragments.md)；[repeat_loop.py](../../helixatlas_sphere/repeat_loop.py)；#156 | 复用精确放置、FR/span、种子窗口及等价类；开放图候选不冒充已实现 |
| Local / Joint | [局部形态](../local-path-shape.md)；[local_path_shape.py](../../helixatlas_sphere/local_path_shape.py)；[sampling_capacity.py](../../helixatlas_sphere/sampling_capacity.py)；#158、#162 | 保留容量开关及 C/D 共同核验；设计受限跨区统计机制；不重复已有硬容量实验 |
| Evaluator / Harness | [小批协议](../m1-4-small-batch.md)；[结果](../m1-4-small-batch-results.md)；[评估脚本](../../scripts/m1_4_small_batch/)；#164 | 复用独立参考、冻结、计量及封存，增加统计决策/偏差反例的协议后再执行 |

优先将模块看成既有实现之上的逻辑边界。只在实际接口缺失或实现不可复用时新增适配。现有版本化输出不得无意改变；实验新字段以兼容扩展或显式 schema version 表示。

## 3. 关键存储分层

### 3.1 Universal Sphere：隐式、不物化

状态身份为固定 k 和有向碱基字面量的组合；现有实现 k=1–31、ACGT 二位码 0/1/2/3、5′ 端高位。推荐复用，不改成可能碰撞的哈希 ID。整数解码依赖 k，前导零必须保留；k=31 需精确 62 bits，跨语言 JSON 不得以浮点数丢位。将大整数序列化为定宽十六进制或十进制字符串是待评审的兼容方案，不擅改现有输出。方向由有向字面量与 shift 规则定义；反向互补可形成另一视图。若压缩为 canonical ID，必须附带方向、处理回文及可逆回放，否则不准替换。

理论后继和前驱按需计算，绝不构建 4^k 状态全表。球面、平面或其他坐标可作为派生视图，其位置不能代替状态身份，也不能定义合法路径。对合法但未观测的边，只在查询需要时生成并标注零观测。

### 3.2 Observed Activation：稀疏且可回查

```mermaid
flowchart LR
    A["有向状态 ID"] --> B["观测边与局部计数"]
    A --> V["访问位置索引"]
    B --> W["支持该边的原始区间"]
    V --> R["Read：原始序列、质量、端序"]
    W --> R
    R --> F["Fragment：配对 ID"]
    V --> P["Pathlet：共享段和全部备选区间"]
    P --> H["候选展开：出现位置、遍历次序"]
    F --> H
```

| 逻辑实体 | 最小字段（建议） | 不变量 |
| --- | --- | --- |
| State | representation_id / k, oriented_state_id | 同字面量同状态；不等于同基因组位置 |
| Read | sample_id, read_index, read_id, fragment_id, mate, raw_seq, raw_qual | 原始读段唯一、端序可恢复；不能按序列去重物理来源 |
| Visit | read_index, view_id, offset, state_id | 同一 read 同一状态的不同 offsets 都存在 |
| ObservedEdge | from_state, to_state, read_index, view_id, offset | 单条 Read 连续跨过才是实测；理论边不占实测计数 |
| Fragment | sample_id, fragment_id, r1/r2_ref, library_config_ref, input_ordinals | 相同 ID 完全重放幂等，内容冲突拒绝；不同 ID 同序列保留，真实分子独立性另证 |
| Pathlet | oriented sequence/state interval, placement_refs, observed_edge_refs | 每个支持区间可从原始 read 回查；逐边支持不冒充整段支持 |
| Placement | candidate_id, copy/occurrence_id, read_ref, original_interval, candidate_interval, strand | 一个物理分子的所有相容备选均可表达；候选内 copy ID 不是隐藏来源 |
| JointPlacement | fragment_id, pair_of_placements, orientation, start_delta_steps, outer_span_bp | 两端相容放置作为一个证据单位；不能独立重复计票 |
| Hypothesis | hypothesis_id, ordered path occurrences, multiplicities, compatible assignments, completeness | 编号置换不产生新结构；缺桥或未搜索须明示 |

建议区分三种计数：visit_count（出现次数）、read_count（唯一 read）、fragment_count（唯一配对 ID）。默认各自针对一个方向视图和一个语义明确的对象计算；跨视图不得相加。不同 fragment ID 未必代表生物学独立分子，PCR、UMI 和起点信息另行建模。原始半开区间与比较视图相互映射，例如反向视图的 [s,s+w) 映回原始 [L−s−w,L−s)。模糊碱基断段不生成跨越的边。遵循现有 [回放契约](../directed-path-replay.md)。

### 3.3 Derived Path Space：压缩与展开

允许共享不可分叉段或采用惰性路径摘要，但必须保留分子来源和重复访问位置；压缩后仍能精确回答区间查询、路径顺序和独立支持。环状结构与重复折叠分开；同一 k-mer 在候选中可多次出现。实现可在需要时生成 path occurrence，而非无限物化所有 walks。现有原型长段枚举在最坏情况下可能随单 read 长度二次增长；先测访问/查询开销，再比较紧凑索引，不把该优化作为实验准入障碍。

## 4. 模块职责与接口契约

以下为语义接口，不是已冻结函数签名、API 或新代码要求。

| 模块 | 输入 | 输出与错误边界 |
| --- | --- | --- |
| Input / Observation | 匿名 FASTQ、manifest、文库规格 | 身份表、原始序列/质量、方向视图、输入校验及 hash；冲突 ID 与格式错误显式失败 |
| Sphere / Replay | Read、k、方向视图 | 有序 visits、实测 transitions、原始区间回链；短 read/模糊断段不捏造路径 |
| Path / Placement | 稀疏观测、pathlet 查询、候选 walk | 全部相容访问位置、逐边/整段支持；显式空集与未完成查询有不同语义 |
| Constraint | Fragment、placements、文库、覆盖和配置 | 合法 pair、窗口/延展、硬排除证书、软约束及候选是否完全检查 |
| Inference | 相同匿名观测、候选、约束、校准模型、预算、C/D 开关 | 完整硬合法集合（或已核验子集）、软支持、判决及可追溯理由；只排序不算判别增益 |
| Evaluation | 已封存预测、独立参考、评分协议 | 正确/误判/未决、合法解释保留、跨例转移及资源；不得将评分过程泄露给预测 |

推荐按目标窗口暴露稳定输入契约（观测清单 hash、共同候选目录 hash、条件、预算），使同一输入可以执行 C 和 D。已有完整约束输出若已给出待测跨区答案，应明确该面板没有增益空间，而非删除共享合法性。D 只增加跨区结构耦合，双方共享已有配对证据、已有局部统计和校准能力。不设点云嵌入实验臂。所有输出标记 actual method/config 与共同回执 hash。

### 4.1 硬可行与统计支持

硬层由可验证的物理方向、合法路径、观测相容放置及已登记硬约束构成。软层依据独立校准的采样、跨度、误差与偏差模型比较结构。一个低似然候选仍可能硬合法；保留其硬层身份。若允许统计决策，须使用冻结的阈值和不确定性规则、给出备选解释及支持区间，不能把它从硬合法集合静默删除。

校准产物建议包含 calibration_id、输入/分层/版本、有效起点数、适用范围、参数及不确定区间、已知失效条件。与测试目标及生成真值隔离。任何未校准、缺范围或重叠的关键条件必须有显式未决出口。

### 4.2 预测输出与状态机

| 状态 | 语义 |
| --- | --- |
| hard_unique | 已完整检查登记范围且一个硬合法候选 |
| supported_prediction（建议） | 硬合法候选不止一个，满足正式冻结的统计决策门槛；保留竞争候选 |
| evidence_unresolved | 可辨信息不足或统计模型/偏差区间无法排除竞争解释 |
| resource_unresolved | 预算/时限耗尽，候选未全部评估；不得宣称唯一或全局冲突 |
| conflict | 在明确且完成的登记范围内无硬合法候选，附排除证据 |
| input_error | 输入或契约校验失败；没有科学预测 |

名称仅为新接口建议；与既有 schema 映射后再评审。若同时存在证据未决与资源未决，应保留两个维度及未评估项。任何已检查硬合法解释都不能因排序靠后被标为不合法。正式盲评不得读取评分侧的 candidate truth。

## 5. 数据流、可复现及端到端边界

```mermaid
sequenceDiagram
    participant P as Predictor
    participant A as Artifact Store
    participant E as Evaluator
    P->>P: 校验并读取匿名输入与冻结配置
    P->>P: 回放、汇聚、约束、结构推断
    P->>A: 保存预测、证书、资源回执
    A->>A: 冻结 hash 与执行清单
    A->>E: 只读封存预测
    E->>E: 独立参考核验及评分
    E->>A: 评分、差异与阶段评审材料
```

正式运行须保存原始输入 hash、commit、参数、schema、种子、校准版本、预算、候选完整性、逐对象预测及每次资源读数。计量从输入至输出落盘，记录真实输入读取、表示、约束、形态、推断和输出；进程导入、缓存、线程及预计算分别标注。评分单独计时。复用时记录实际缓存边界，不以局部成本替代端到端指标。

## 6. 实施与并行边界

- 单一 Codex 主会话维护契约、版本及集成；必要时让 subagents 分别核查已有表示/索引、推断机制、独立评分。只有输入输出已稳定的模块适宜并行。
- 先运行现有合格测试（取得相应授权后），避免重复开发；现有输出和证据均保留。评审应看一条从 Read ID 到 Pathlet、Fragment、候选、预测及评分的完整回链。
- 当前优先是 M1.4 跨区域结构机制及其最小可证伪对照；若下游需要变更 M1.1/M1.2 契约，先证明具体缺口。
- M2 的开放候选生成、等价类压缩、数据规模化与全样本推断需要额外阶段验收。Reference Genome Library、通用菌株命名、真实样本迁移仍不在本轮。

## 7. 待 Work / PI 评审

主要取舍：候选的出现位置/拷贝表示是否足以支撑后续联合推断；独立校准的观测单位、软支持输出及拒判规则；哪些阶段要保留全部放置，何时可以无损压缩。物理数据布局、模块命名、语言和具体求解器属于实施选择，不在初稿强制锁死。本文未做任何实验或代码修改。