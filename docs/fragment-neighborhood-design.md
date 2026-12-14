# Fragment 内部邻域与联合关系机制

2026-10-14。该实现把局部问题从端点上下文推进到每个内部 occurrence 的潜在邻域，并提供有界的联合关系 oracle。它没有实现通用 genome/copy solver，也不以 assembly、参考 genome 或 major carrier 为输入前提。

## 实际数据流

```mermaid
flowchart TD
    S["指定 seed paired fragment"] --> K["两条 oriented RawReadWalk + FragmentSkeleton"]
    K --> B["两个独立 seed-relative frames + symbolic bridge"]
    R["其它原始 paired observations"] --> A["任何 exact k-mer anchor<br/>全部 occurrences / relative placements"]
    B --> A
    A --> P["原始 read 的有序 pathlets 投射到有限范围"]
    P --> O["ObservedRelation: 原始一步及分子来源"]
    P --> G["RegionId: frame + offset + node"]
    G --> I["implicit_neighbors: 每个 source 的4个 predecessors / successors"]
    I --> Q["按需查询一个或多个邻域关系"]
    A --> J["每分子的互斥 joint layouts<br/>同frame软几何 / 跨frame符号关系"]
    J --> Q
    O --> Q
    Q --> L["局部source/target逐碱基一致性"]
    L --> C["同一个 joint layout 覆盖全部query时评估<br/>整分子取max一次"]
    C --> E["逐分子响应等价类<br/>保留全部target与latent layouts"]
    G --> U["范围外 / 重复来源 / 预算超限显式未解"]
```

代码入口及起始行（当前版本）：

| 机制 | 位置 |
| --- | --- |
| 四个合法 incoming/outgoing 邻居 | [implicit_neighbors](../helixatlas_path/fragment_neighborhood.py#L21) |
| 工程范围和预算 | [NeighborhoodConfig](../helixatlas_path/fragment_neighborhood.py#L36) |
| occurrence 的身份 | [RegionId](../helixatlas_path/fragment_neighborhood.py#L65) |
| 查询方向 | [NeighborQuery](../helixatlas_path/fragment_neighborhood.py#L84) |
| 实测关系和来源 | [ObservedRelation](../helixatlas_path/fragment_neighborhood.py#L114) |
| seed-first 创建/招募 | [build_fragment_neighborhood](../helixatlas_path/fragment_neighborhood.py#L264) |
| 新观测增长语言 | [refine_fragment_neighborhood](../helixatlas_path/fragment_neighborhood.py#L340) |
| 单 joint layout 联合意见 | [_layout_opinion](../helixatlas_path/fragment_neighborhood.py#L354) |
| 任意距离重叠的逻辑 oracle | [_logical_reason](../helixatlas_path/fragment_neighborhood.py#L401) |
| 有界多 region 组合 | [evaluate_neighbor_combinations](../helixatlas_path/fragment_neighborhood.py#L415) |

复用原有 `PairObservation`、`RawReadWalk`、`FragmentSkeleton`、`SymbolicBridge`，以及已验证的 read/quality/ID/geometry 输入规范。`RegionKey` 是 `RegionId` 的别名，`frame` 属性是 `seed_mate` 的别名。

## Region 与潜在邻域

一个 region 是 `(seed_mate, offset, node)`。offset 是在该 seed oriented read 的条件性 frame 中的 k-mer 起点。R1、R2 的坐标不直接相减；同一 `ACG` 在 offset 1 和 5 是两个不同 occurrences，同 offset 的不同 node 是不同状态。seed 所有内部节点都登记 region，不只登记读段端点。

对 `ACG`，outgoing 合法节点始终是 `CGA/CGC/CGG/CGT`，incoming 始终是 `AAC/CAC/GAC/TAC`。`implicit_neighbors` 只使用 sphere shift rule，与支持 reads 数无关。返回的合法关系不是实测 edge，也不会自动产生 genome 存在结论。未观察的合法邻居不被删除。

`ObservedRelation` 只来自某个原始 read 的连续一步；同时保存方向、目标节点、分子/observation ID、read index 和条件 placement。`ObservedPathlet` 保存完整有序原始局部投射。其他分子重复观察同一状态只增加来源，不能增加潜在候选先验。

## 部分锚点与增长

招募 read 不再要求包含完整 seed read。每个 read k-mer 与 seed 两端的所有相同 k-mer occurrences 配对，得到 `start = seed_index - read_index`。相同 frame/start 的多个 anchors 合并为同一个 placement，同时保留 anchor 对；不同 offsets 不合并。因此 sequence identity 不等于物理位置。

每个 placement 投射 read 的原始 walk；半径内的节点及连续关系进入局部范围。分支内部新状态、边界新状态和 pathlets 都可增长。refine 使用全部 canonical 原始 observations 重新构建，保证顺序、重复输入和分批添加一致。

例如 `k=3`、seed R1=`AACGTACG`，新 read=`CGTT` 不包含完整 seed，但通过 `CGT` 招募到 R1 offset 2，贡献实际 `CGT→GTT` 并增加 offset 3 的 `GTT` region。原 seed 的 `CGT→GTA` 仍保留；两个分子的意见冲突并不能硬剪任何 sphere 合法邻居。

当前招募只锚定原 seed reads，**没有递归用新region招募仅与新增pathlet相交的其它read**。这保证第一版范围明确，不是完整增长策略。原始重复节点记录为 `repeat_or_cycle_origin_unresolved`；保留各坐标 occurrence，不沿隐式循环无限展开。范围外部分记录 `outside_seed_relative_radius`，没有种子锚点则记录 `no_seed_kmer_anchor`。这些是残余/未解状态，不是阴性。

## 分子证据所有权与联合布局

每个 physical molecule ID 有一对 oriented reads 和一个响应 channel。R2 从 library sequence 反向互补，质量反转；原始 `PairObservation` 也保留。完全重复 observations 去重，同 ID 不同内容报 `ValueError`。

新 fragment 两 mate 的 placements 先形成联合 layouts，保留其关联。当两端落在同一 seed-relative frame，按**这个分子自己的**起点和 R2 长度计算 span，提供带 artifact floor 的软 insert opinion。异常方向/insert 保持非零兼容性，不作生物硬剪。不同 seed frames 或一端未招募时关系为 `symbolic_unresolved`。配对本身保留来源关系，但符号 bridge 的 sequence 始终是 `None`。

查询一个或多个 incoming/outgoing 关系时，对每个 joint layout 同时检查：每个 source 是否由该 layout 的某个 read occurrence 实际跨过，source k-mer 是否一致。只有**同一个 layout 覆盖全部 query**才发表完整联合兼容性意见；覆盖部分 query 标为 `partial`，完全不覆盖标为 `neutral`，其 layout score 为 `None`。

当某些 latent layouts 覆盖而另一些不覆盖时，响应为 `ambiguous_scope`：score 仅对覆盖条件成立的布局取 max，不把 off-region 的未知零分混入 max，也不声称这个分子已经定位。没有任何完整覆盖布局时，输出 neutral/partial 与零意见，不能据此反对候选。所有未评价 layouts 都留在 `layout_opinions` audit 中。source 与 predecessor/successor 的两个 offsets 必须同时位于配置范围，才读取该关系的碱基评分；范围外关系在 `out_of_range_queries` 明确记录，即使原始 read 包含那个外部碱基也不偷偷计分。

在同一个覆盖 layout 内，只对原始测序碱基给有限质量兼容性：匹配为0，mismatch 为 `log((error/3)/(1-error))`。缺少quality用 fallback，Phred 0 为无信息。同一分子两 mate 或多个 query 引用同一个条件坐标碱基时取 max 一次，不重复增加证据 channel。不同被测碱基在布局内相加，然后增加该布局的软几何；最后整分子只对联合布局取一次 max。`LayoutOpinion.evidence_atoms` 保留去重的 frame/base-coordinate、预期碱基及所有 `BaseEmission`（原始 observation ID、read base index、phred 与质量意见），可追踪同一碱基经多个 k-mer/query 描述时仍只有一个分子证据 atom。没有 placement 数量奖励，也没有逐 region 各取最佳后求和。

这仍是 conditional compatibility profile，不是校准 likelihood、marginal posterior 或分子 origin/copy 解析。分子在不同 copies 上解释的全局联合模型尚未实现。

## 为什么联合关系不能由单边意见代替

强反例：seed R1=`ACG`，一个新分子的 raw read=`AACGATTTTCACGC`。这个 read 在两处含 `ACG`，对该 seed-relative region 形成两个互斥 placements：第一处 incoming/outgoing 是 A/A，第二处是 C/C。

| query | 单分子的条件意见 |
| --- | --- |
| incoming A 或 C | 都能在某个 placement 完全匹配 |
| outgoing A 或 C | 都能在某个 placement 完全匹配 |
| incoming A + outgoing A | 同一 placement 完全匹配 |
| incoming C + outgoing C | 同一 placement 完全匹配 |
| incoming A + outgoing C | 任何单一 placement 至少一处 mismatch |
| incoming C + outgoing A | 任何单一 placement 至少一处 mismatch |

单方向 marginal 都相同，联合 AC/CA 仍应比 AA/CC 低。若分别选每个方向的最佳 placement 再相加，会错误地给全部四种配置零 penalty。该实现保留 16 个隐式合法 incoming/outgoing 组合，用单一 joint layout 的原始连续观测区分它们。read 内实际观察两个 copies 依然不证明 seed 分子来自哪一个。

## 逻辑条件与当前响应等价

多 region query 同时指定各 source 和选中的邻居，属于条件局部模板。对每个 source、predecessor/successor，将碱基投到 `(frame, coordinate)`，任意重叠矛盾均标 `conditional_logical_incompatible`。这包含邻接 shift 和相隔多个坐标但 k-mer 仍重叠的冲突，不能只查 offset 差1。跨两个 seed frames 不做这种坐标合并。

结果仍返回所有 `4**N` combinations；不相容组合保存 reason 且不发表分子意见。它表达“这些固定条件不能一起共定位”，不是“这些路径/物种在样本里不存在”。

兼容组合按每个 molecule 的 `(applicability, log_weight)` 响应向量分区。没有支持的一个单-node seed 的 incoming/outgoing 都有一个响应类包含四合法成员；不同 target 仍作为独立成员保存其未来状态，绝不合成同一 sphere node。新证据可以拆分当前响应类或重加权，但不删除低兼容性成员。不同分子优选集合无交集时明确 `conflicting_conditional_evidence_unresolved`。

## 预算、测试与边界

公开工程限制：

- `radius`：每个 seed mate frame 的有限拓展范围。未测范围成为 residual。
- `max_regions`、`max_placements`、`max_joint_layouts`：登记状态和 joint layouts 上限。触及上限返回 `resource_unresolved`、stage 与已知需求下界，清空派生图/布局，而不是返回前缀答案。原始 observations、reads 和 skeleton 仍保留。
- `max_combinations`：按需 `4**N` 组合上限。
- `max_evaluations`：组合数乘 joint layouts 的总 query 成本上限。超限不返回组合/评分前缀；`required_evaluations` 是预计算需求。

以上预算不保证输入存储、单 read 锚点提取和 source provenance 整理的流式内存上限，不是生产可扩展性承诺。一个 region 可以具有四个隐式邻居，而目标source本身尚未进入 observed region 集合；进一步探索使用 `implicit_neighbors`，当前评分query必须指向已登记region。

机制 tests 为 `tests/test_fragment_neighborhood.py`，主代理独立验收另行维护。覆盖合法incoming/outgoing、内部重复occurrences、partial recruitment与新分支、无支持保持可能性、单分子联合phase反例、off-region布局未知、真实paired geometry、任意重叠逻辑、去重/顺序/分批、无关残余、循环/范围、预算、质量/ACGT/ID/有限参数。

剩余核心工作包括：仅通过新增regions相交的递归招募策略、带latent copy位置的联合布局、跨局部问题的相容路径组合与最少genome假设、证据模型校准、quotient压缩和独立生物资格验证。`seed_origin_status`、`genome_copy_status` 始终为 `unresolved`。本闭环不能被汇报为 genome solver 已完成或真实宏基因组泛化。

## 下一轮设计：先表示可能连接，再由观测收缩

在给定局部范围、方向和允许的 shift 数时，一个与 seed R1 无直接重叠的 read B 可以先进入局部问题。此时保留两种解释：B 在范围内的位置由一族潜在 sphere 路径描述，或 B 在当前分支中尚未定位。缺少实测重叠只影响支持状态。直接或递归重叠可以帮助发现有观测支持的位置。

一个连接假设包含两个端点 occurrence、方向、距离和相容的中间 walk。局部范围内的合法 walks 可按端点和距离隐式表示，每个 walk 无须单独物化。加入 read A 后，把 A 的完整有序观测及同一分子的 placement 约束与这些连接假设相交。当前证据给出相同响应的候选可以归为一类，同时保留各自的距离、位置和后续约束。多条可行的 A placements 是同一个分子的备选解释。若没有理由确定 A 与 B 共定位，仍保留未共定位解释。路径因假设唯一而推得的部分，继续标记为推断。只有原始 reads 实际跨过的关系可登记为观测。

验收例子使用抽象短序列，取 `k=3`，seed R1 为 `AACGT`，B 为 `TCAAT`。在同向且允许 1–4 次 shift 的条件下，从 `CGT` 到 `TCA` 有 6 条合法 walks。加入 `A=CGTCA` 后，在 A 跨越这两个端点且精确匹配的分支中，剩下 `CGT → GTC → TCA`，距离为 2。移除 A 应恢复 6 条潜在连接，而原始 B 仍然保留。交换 A、B 的加入顺序，使用相同证据与范围完成求解后，应得到相同的解释和来源。超过计算预算时，保留未展开的连接族并标为未解。现有 `bounded_sphere_bridge_walks` 可作为小规模枚举对照，它的空结果也可能表示超预算，不能直接作为相容性判定。
