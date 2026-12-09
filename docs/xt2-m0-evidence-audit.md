# XT2 M0 公开证据审计

范围为 #136 的历史证据和可复用资产。审计直接读取议题所列固定提交及公开源码同步版本。几何原始回执的复核程度以公开材料为限，未启动实验，盲评材料保持封存。协议与首批交付见 [M1–M2 预注册草案](xt2-m1-m2-preregistration-draft.md)。[议题 #136](https://github.com/bioinfo-truth/helixatlas/issues/136) · [固定路线图](https://github.com/bioinfo-truth/helixatlas/blob/5e7bdd73b84705ea25d675672d413d3454b9b7a5/ROADMAP.md) · [算法设想](https://github.com/bioinfo-truth/helixatlas/blob/5e7bdd73b84705ea25d675672d413d3454b9b7a5/docs/wiki/algorithm-concept.md) · [固定进度](https://github.com/bioinfo-truth/helixatlas/blob/77d2b8fa113d09d254ab1f9b42e156c2f35ffa4d/docs/status/2026-12-08-helixatlas-progress.md)

## 1. 证据台账

「已运行但未达标」针对已经执行的明确任务。「证据不足」针对现有材料无法支持的结论或无法独立复核的统计。「未运行」表示没有该任务的预测结果。历史批次的数字只用于它们原有的评分分母。

| 任务条件 | 评价对象与分母 | 结果与证据状态 | 局限 | 可复用资产及来源 |
| --- | --- | --- | --- | --- |
| 纯几何留出盲评，两个入口标记且给定追踪方向 | 12 个案例、27 个出口，其中 23 个可判，3 个弱分支属于可判出口 | 22/23 正确、1 未决，弱分支 2/3 正确。全批误连为 0。摘要对给定入口的局部机制提供条件性证据。 | 评分单位是出口，独立案例至多 12 个。缺原始预测与案例映射，逐例误差和区间无法复算。 | 复用分层、弱分支和已知入口对照设计。[固定进度第 13 行](https://github.com/bioinfo-truth/helixatlas/blob/77d2b8fa113d09d254ab1f9b42e156c2f35ffa4d/docs/status/2026-12-08-helixatlas-progress.md#L13) |
| 同批观测相同、隐藏接法相反的对照 | 上述 27 个出口中的另外 4 个，均不可辨 | 4/4 保留未决。公开摘要支持该反例中的拒判。 | 这 4 个不进入 22/23 分母。公开摘要仅给未决计数，无法复核是否显式列出了全部等价解释。 | 复用不可辨与错误唯一归属负对照。[固定进度第 13 行](https://github.com/bioinfo-truth/helixatlas/blob/77d2b8fa113d09d254ab1f9b42e156c2f35ffa4d/docs/status/2026-12-08-helixatlas-progress.md#L13) |
| 放宽方向和入口条件、宽松预算下的纯几何搜索 | 88 个案例、624 对预给端点 | 整图与逐段枚举在 624 对上判定相同。整图展开量少 84.6%，仍有 70/624 误连。对消除折返误连的目标，已运行但未达标。 | 端点仍预给，摘要未给展开量原始计数或各条件分层。搜索收益仅限同判定，H2、H3 仍缺所需对照。 | 复用折返诊断、完整判定与候选展开并列记账。[固定进度第 14 行](https://github.com/bioinfo-truth/helixatlas/blob/77d2b8fa113d09d254ab1f9b42e156c2f35ffa4d/docs/status/2026-12-08-helixatlas-progress.md#L14) |
| 纯几何等量删点，在远处或接点附近删除 | 两种删法各以 64 张主图为分母，整条路线计分 | 删远处 58 正确、6 未决。删接点附近 13 正确、51 未决。其余均未决来自摘要口径。 | 可支持局部接点信息重要。缺逐例配对转移和删点清单，完整形态能否补偿缺失仍证据不足。 | 复用成对缺证控制和形态破坏思路。[固定进度第 15 行](https://github.com/bioinfo-truth/helixatlas/blob/77d2b8fa113d09d254ab1f9b42e156c2f35ffa4d/docs/status/2026-12-08-helixatlas-progress.md#L15) |
| 早期单 read 嵌入，模拟 12 kb 局部 PE150 及自然同源锚点 | 模拟单变异分叉/带噪稀疏分支，另有每个自然比较 400 个精确锚点、每株每锚点 11 个窗口 | 轻量有序通道把模拟分叉比从 3.000 提到 3.698。自然定锚比较也检测到局部分叉。H1 获条件性证据。 | 锚定且高密度的局部机制，指标为距离比及分离度。嵌入未使用 mate 连锁。 | 复用单 read 投影基线与正控制。[Pilot findings](https://github.com/bioinfo-truth/helixatlas/blob/5e7bdd73b84705ea25d675672d413d3454b9b7a5/docs/pilot-findings.md#L23) · [自然锚点结果](https://github.com/bioinfo-truth/helixatlas/blob/5e7bdd73b84705ea25d675672d413d3454b9b7a5/docs/whole-genome-findings.md#L57) |
| 早期全基因组随机 PE150 低维聚类 | 3 株各 750 对、共 4,500 reads 的平衡实验，另有每个丰度条件 2,500 fragments、3 次读段模拟 | 平衡 10-NN 准确率 0.336/0.341，接近三分类机会水平。该直接分离方案已运行但未达标。 | 重复是读段模拟。结论适用于该表示、采样及直接分群任务。 | 复用失败对照和随机邻居基线。[报告](https://github.com/bioinfo-truth/helixatlas/blob/5e7bdd73b84705ea25d675672d413d3454b9b7a5/docs/whole-genome-findings.md#L80) · [机器可读结果](https://github.com/bioinfo-truth/helixatlas/blob/5e7bdd73b84705ea25d675672d413d3454b9b7a5/results/whole_genome_benchmark.json) |
| #134 PE150 主线，定长无噪声及已知校准 | 六个留出种子的 36 个理想面板，另有固定结构的三档深度 | 36/36 通过原口径，逐分子放置与 genome/copy 备选同穷举。固定结构加深时字面核验均 3,383 次，登记/索引上升。 | 固定读段构造和校准条件。自然错开的新起点及独立增加真实结构需分别度量。 | 复用输入契约、穷举和等价类核对。[方案](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/docs/fragment-ideal-pe150-protocol.md) · [结果](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/results/fragment_ideal_pe150.json) |
| #134 局部接触识别，揭示窗口及六个合成序列 | 真实窗口 37 个布局、两个候选接触，合成对照 6 个独立随机序列 | 两个真实接触的归属均待证。其中一项找回另一侧真实上下文，另一项与本地延展相容。合成对照加入两个独立起点跨接后，6/6 从两解缩为一解。 | 真实窗口上短重叠可在多个视图重复出现，仍可能造成误接。原型从已有布局提取形态，最终增量证据不足。 | 复用局部接触、原始读段核验、起点与分子去重、冲突和两条资源测量轴。[方案](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/docs/fragment-context-morphology-protocol.md) · [结果](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/docs/fragment-context-morphology-findings.md) |
| #134 匿名双视图的开发样本，单物理 seed 提名局部结构 | 主例及 8 个附加窗口，以下数量限主例 | 主例从匿名 seed 找回交汇和三个出口，达到 71 个序列组、73 个物理分子，再次相遇保留走向歧义。 | 样本和示例此前已经揭示，底层为双视图有向记录。示例能力对完整 M2 普遍成功仍证据不足。 | 复用 seed 匿名输入、端口追踪、来源分离及重汇案例。[结果](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/docs/fragment-blind-projected-walks-findings.md) · [机器可读汇总](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/results/fragment_blind_projected_walks_594.json) |
| 整样本工程资源对照，同一已揭示 PE150 文库 | 每条件仅一次端到端运行。#134 的该文库工程输出为 392 窗、200 联结 | 46 分 05 秒 → 33 分 27 秒，耗时少 27.4%。进程树峰值 RSS 3.93 → 6.30 GiB，增约 60%。同版本关闭共享为 34 分 21 秒，开关差 54 秒。 | 同机、相同进程数和计时边界。缓存、后台负载未统一，新版还有附加输出。公开记录可复算汇总差值，运行间方差、共享缓存因果贡献和综合资源优势证据不足。固定快照与 #134 同数值记录按一次对照引用。 | 复用冷启动分段计时、共享开关对照和 RSS 取值口径。[固定进度第 16 行](https://github.com/bioinfo-truth/helixatlas/blob/77d2b8fa113d09d254ab1f9b42e156c2f35ffa4d/docs/status/2026-12-08-helixatlas-progress.md#L16) · [结果表](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/docs/fragment-shared-atlas-findings.md#L21) · [机器可读汇总](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/results/fragment_shared_atlas_594.json) |
| #134 形态进入局部核验，另有独立真实库 | 已揭示开发库 392 窗/200 联结。独立库 195 窗/3 联结，62 个可调查稀疏位点 | 开发库同期局部墙钟 1,345.00 → 721.41 秒且科学记录一致。独立库两版均报 0/62 稀疏位点，独立分支验收已运行但未达标。 | 局部计时共用整库索引、投影、提名。独立库中 174/195 窗口在更早的检索超过序列组上限。 | 复用剪枝前后逐项一致性、候选计数和稀疏支路资源未决守门。[方案](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/docs/fragment-shape-search-protocol.md) · [结果](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/docs/fragment-shape-search-findings.md) · [机器可读汇总](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/results/fragment_shape_search_594.json) |
| XT2 匿名数字对照输入验收及评分夹具 | 单株 100 对、混合 200 对观测。公开摘要未给评分夹具逐项分母 | 输入准备完成，夹具覆盖正确归属、错误唯一归属、漏检、未决。**XT2 分类未运行**，性能栏留空。 | 100/200 是输入数量。旧版本核查未见可对应的冻结分类入口与同批封存预测。 | 复用评分口径与输入验收定义。[固定进度第 17 行](https://github.com/bioinfo-truth/helixatlas/blob/77d2b8fa113d09d254ab1f9b42e156c2f35ffa4d/docs/status/2026-12-08-helixatlas-progress.md#L17) |

## 2. 公开回执缺口

复核了两个固定提交的公开文件树、当前源码同步工作树及固定摘要中的引用。公开快照把 05、06、18 轮作为几何数据的合并来源，未提供逐轮与结果行的一一对应。找到的是条件、分母和汇总，三轮原始回执均未在核对的公开材料中定位。因此保留原指标，逐轮归属和逐例复核标为证据不足。[回执来源声明](https://github.com/bioinfo-truth/helixatlas/blob/77d2b8fa113d09d254ab1f9b42e156c2f35ffa4d/docs/status/2026-12-08-helixatlas-progress.md#L19) · [路线图第 2 节](https://github.com/bioinfo-truth/helixatlas/blob/5e7bdd73b84705ea25d675672d413d3454b9b7a5/ROADMAP.md#L28)

| 缺口 | 影响 |
| --- | --- |
| 第 05、06、18 轮各自的公开回执、标识与案例 manifest | 缺版本、逐轮对应、输入和独立划分，无法核对重叠案例或确认各统计出自哪一轮。 |
| 三轮预测、评分定义、可辨识性标记、逐例展开账与资源条件 | 无法独立复算几何成功率、逐层折返率、展开量减少的原始分子分母或配对区间。保留原批次摘要。 |
| 整样本的采样时序及负载、缓存与重复运行记录 | #134 汇总提供资源数值互证，缺原始时序与同条件重复，无法量化不确定性或完成端到端归因。 |
| XT2 输入复核与夹具逐项回执、同批冻结预测 | 公开口径可起草评分。输入验收和夹具记账无法逐例复核，分类保留未运行。 |

现阶段仅将已公开或经公开仓库确认的摘要、方案和代码用作来源。后续若出现获准公开的回执摘要，可用匿名案例标识、冻结条件及聚合账补足出处。已有封存内容继续由其授权边界管理。

## 3. 资产复用与结论边界

| 资产 | 协议中的用途及现有接口边界 |
| --- | --- |
| PE150 主线验证 | `fragment_ideal_validation` 复用分子级评分语义和表示不变性。当前入口已存在，MVP 的 C/D 视图隔离和 M2 结构匹配属于协议新增约定。[验证入口](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/scripts/fragment_ideal_validation.py#L255) · [PE150 findings](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/docs/fragment-ideal-pe150-findings.md) |
| 局部核验与结构提议 | `find_context_contacts`、`bridge_is_valid` 可参考其有向局部重叠、原始配对相容及来源。已揭示案例只进入开发与诊断。[局部接触](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/scripts/fragment_context_morphology.py#L115) · [双端几何](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/scripts/fragment_seed_geometry.py#L50) |
| 自主结构的对照原型 | 匿名端口的 `predict` 在给定观测 seed、双视图的条件下发现邻域。M2 可参考其匿名编号和追踪输出，正式比较以单视图协议和等价类评分为准。[预测接口](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/scripts/fragment_blind_projected_walks.py#L117) |
| V19 与历史失败 | V19 发布范围为冻结邻域。V21z.2 的 4/26 失败继续保留。F 系列属组装工具线。三者为范围边界和历史对照。[发布手册](https://github.com/bioinfo-truth/helixatlas/blob/77d2b8fa113d09d254ab1f9b42e156c2f35ffa4d/docs/operations/strain-caller-v1-runbook.md) · [固定路线图第 2 节](https://github.com/bioinfo-truth/helixatlas/blob/5e7bdd73b84705ea25d675672d413d3454b9b7a5/ROADMAP.md#L28) |

H1 在给定入口或控制良好的 fragment 窗内有条件证据。H2 缺同等辅助约束下的 D vs C 配对比较。H3 缺无真端点、方向和成员数的独立结构发现验收。H4 的本路线真实基因组迁移尚未运行。H5 已有受控深度结果，固定 reads 量增加真实结构以及自然错开起点的工作量仍须相应对照。H6 的可重复端到端速度和内存优势证据不足。资源、执行和停止决策见[预注册草案第 6 节](xt2-m1-m2-preregistration-draft.md#6-独立划分统计资源和停止)。[固定路线图第 3 节](https://github.com/bioinfo-truth/helixatlas/blob/5e7bdd73b84705ea25d675672d413d3454b9b7a5/ROADMAP.md#L43)
