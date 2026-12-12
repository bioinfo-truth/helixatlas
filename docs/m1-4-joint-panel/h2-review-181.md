# H2 方案复审：强局部基线下，跨区配对还能增加多少正确判决？

**建议调整 #175，维持 M1.4，暂缓正式冻结。** 正确判决覆盖率仍能回答 H2，但前提是两臂先运行同一套局部及单侧边际判决，只有 D 能用给定边际后的配对关联。#175 已提出这个前提，所描述的实际 C 却在多个硬合法候选之间直接留作未决。#179 给出了强 C 的开发实例，尚无独立家族面板上的增益估计。评审基线为 `main@1c13c32181c28755ebeee0b5c17e88bcd72b36c3`，对应 [#181](https://github.com/bioinfo-truth/helixatlas/issues/181)。[草案对照条款][arms] · [路线图阶段决定][stage]

## 两批观测各自回答了什么

**旧 C 对照。** #172 的两臂共享匿名 PE150、以 seed fragment 定义的局部范围、分子的全部合法放置、配对几何、覆盖和 flow。物理分子按身份计数，仅在相容放置对格与起点均一致时进入配对计数。旧 C 接受硬唯一解，在多解时虽收到单侧计数，却没有用边际频率比较候选。D 另按起点给定行列边际检验配对分布，只能给出统计偏好，完整硬合法集合仍保留。在 6 个独立合成家族的 **30 例**中，12 个 S 例净增 **11 个正确判决**，无新增误判；12 个 B/E 例均保留未决，6 个 G 例均共同判对。这支持既定面板相对旧 C 的增益。[历史调用与门禁][old] · [逐例评分账本][ledger] · [路线图原分母][stage]

#177 给出了归因的反例。在草案批 A 的 `cross-b`，两种指定设计的左侧 A 概率分别为 32/95 和 1/4。同一侧的计数已经携带信息。实际预测只知道公共允许率域，各例的生成率和标签属于隐藏信息。这个反例说明旧对照无法单独衡量关联的贡献，也没有逐例证明 11 个增益中有几个能由强 C 重现。[边际计算与适用域][margin]

**强 C 对照。** #179 在相同硬集合上分别检验左右边际，要求同一公共设计能同时解释两侧；同一分子的左右观测有关联，不能把两侧概率相乘。D 继承共同硬解或已作出的共同判决，只在多个候选已证相容且质量、校准和冲突检查通过时检验条件关联。它仍检查完整硬集，保留来源与放置。总 α 为 0.05，按阶段分配；当硬集中有两个候选时，C 每候选每侧阈值为 1/160，D 每候选为 1/80。这里的误拒上界依赖真候选在硬集中、真率落在校准域、分子与起点层的独立性及筛后抽样模型有效。界针对预定规则的无条件事件，进入 D 后的错误率没有另行估计。[两阶段冻结规则][rule] · [独立审查][technical]

| #179 公开例 | D 的贡献与最后判决 |
| --- | --- |
| positive-a、positive-b（2 例） | 翻转配对后左右边际相同，关联支持的方向翻转。较弱候选在两个镜像例中都有可行率见证，精确双尾值约 0.013067，高于 1/80 = 0.0125。两解都满足预定相容标准，故两例均未决。 |
| sparse（1 例） | 两层各 6 枚，进入 D。较弱候选也有超过阈值的见证，有限分子数下证据不足。 |
| interaction（1 例） | 进入 D。宽率域内两种来源能产生完全相同的归一化配对表，在允许模型内不可辨识。 |
| equivalent（1 例） | 两种来源逐字节重放同一观测，三枚分子只提供局部证据。保留等价类，D 未触发。 |
| geometry（1 例） | 共同配对几何给出唯一硬解，两臂均判对，D 未触发。 |

六例全部经独立精确参考复核。两臂各 **1 对、0 错、5 未决**，D 触发 **4 次**，新增唯一判决 **0/6**。错误确定需要独立参考证实唯一断言有误，或证实规则要求保留多解却作了唯一断言。表中的未决没有产生这种错误。镜像例显示关联有信息，宽域例给出同分布见证，两者对可辨识性的含义不同。六例为公开固定配额开发例，无法据此推断新家族的总体增益为零，也不能与 11/12 合并或相减。[六例原表][six] · [逐候选精确记录][ref] · [错误计分条款][stop]

## #175 的门槛与样本量

下表沿用草案的统计单位。每个独立母结构族贡献 S+、S− 两个正确指示差的均值 `dᵢ ∈ [−1,1]`。两批各 30 族，每批三个结构层各 10 族，每族六个条件，共 **60 族、360 例，其中 120 个 S 例**。主估计 Δ 是家族等权平均，等于 S 正确净增数除以 120。同族条件、重放及三轮预测均不增加独立样本量。公式针对六层等权的合成设计，要求家族间独立，允许族内相关。[分层与席位][design] · [主指标与通过规则][stats]

| 原条款 | 复审判断 | 依据与影响 |
| --- | --- | --- |
| 两臂匹配零误判 | **保留共同运行点，重新核定强 C 与 D 的规则。** | 两臂须分别在 360 例中 0 错、S 中 0/120，使用相同首轮、全分母和独立评分。允许覆盖率不同。禁止看结果后调阈值。零观测错误仍有抽样不确定性：60 个独立族均无风险事件时，平均家族风险的单侧 95% 上界为 `1−0.05^(1/60) = 4.87%`，每批 30 族为 9.50%。六例的零错误只描述这六例。 [匹配、风险与完整性][stats] |
| 最低实质增益 0.20 | **保留作为待核定的实际价值门槛。** | 含义是每五个 S 目标平均多一个正确判决。原式要求单侧下界严格大于 0.20；N=60 的扣减为 `√(2 ln(20)/60) = 0.316003`（近似），故净增至少 62/120。每批点估计另须 ≥0.20，即至少 12/60。价值取舍由 PI 核定，11/12 和 0/6 都不能验证该门槛。 [原式与分批门槛][stats] |
| 规划效应 0.75 | **证据不足，需修订规划依据。** | 0.75 是设定的真实平均增益。11/12 对应旧 C，六例也没有按目标家族分布抽取。若 D 继承强 C 的已判结果，新增正确数最多等于强 C 留下的改善空间；正式域中这部分占比和 D 在其中正确解出的比例均未知。 [归因预检][margin] · [开发域][six] · [规划假设][stats] |
| 两批、60 族、360 例 | **保留按族计算及双批分层，样本量须随效应重审。** | 目标主指标功效为 80%，原式 `N ≥ 2(√ln(20)+√ln(5))²/(效应−0.20)²`。取 0.75 后向上取整为 60。零事件风险上界 ≤5% 另需至少 59 族，60 同时可按六层等分。效应取 0.65、0.70、0.80 时，同一功效公式分别需至少 89、72、50 族（分层取整和风险约束前）。缺少可信的强 C 效应就无法确认 60 族足够。 [原分层][design] · [样本量条款][stats] |

**主指标功效与整体通过概率。** 在真实增益恰为 0.75 的独立家族模型下，将下界门槛代回 Hoeffding 尾界，得到主指标越线概率下界 `1−exp(−60×(0.75−0.20−√(2 ln(20)/60))²/2) ≈ 80.65%`。整体还要求每批过线、零硬误排、B/E/L 全未决、G 全部共同判对、D 在 S 的未决数全体 ≤48/120 且每批 ≤30/60，以及全部独立验证完成。各门槛相关，现有资料未给出它们同时通过的概率。首错停机和资源截断会选择完整样本；部分完成只报告原分母上的已核实计数、缺失及反例，不能发布正式主效应或零事件上界。[功效、联合门槛及停止规则][stats] · [部分执行的归账][stop]

## 冻结前缺口及其影响

| 范围 | 公开材料能确认什么 | 缺口限制哪项结论 |
| --- | --- | --- |
| 六例的科学判读与执行取证 | 同版独立审查核对封存计数、精确界、可行见证和独立参考，支持六例判读。固定对照实际 1.50 秒，守卫设为 600 秒，获批分段上限为 240 秒；启动至探针约 62 秒、至对照约 73 秒，超过 60 秒。首次专项因夹具漏列边际而失败，修正后继续回归缺同期例外授权。参考与最终回归在提交前执行，日志缺运行时完整源码指纹与工作树状态。 | 保留 0/6 与原始失败记录。现存例外限制分段合规和版本追溯；独立审查未发现会翻转六例判决的统计错误。后续提交不能补证运行瞬间，也不能替正式执行签收。 [协调处置][exceptions] · [独立审查例外][log] |
| 双批独立留出 | #175 列明历史来源，#177 核对了公开摘要和旧生成器。 | #163 正式/回归、#169 开发、#172 回归及原冻/重冻/正式材料的谱系、区块和规范几何排重仍缺逐来源清单、总摘要及独立签收。A/B 的不同生成机制、目标与控制的分域和预承诺、120 套独立校准控制也缺 H2 证据。无法据此确认 60 个独立家族或将开发结果外推。 [历史覆盖与缺项][hold] · [生成及校准预检][prep] |
| 共同判决与正式审查 | #179 固定了公开小例的有限率域、同一设计的相容见证及总 α 分配。 | 正式域中跨起点率如何绑定、合法放置筛选后模型是否有效、双方用哪些相同局部规则，均需独立核对并由 PI 核定。若共同路径已含等价的联合判决，开关将失去可识别的增量。六例签收限于其公开开发域。 [冻结规则与模型前提][rule] · [开关审查][arms] · [正式待决][pi] |
| 执行与独立评分 | 旧单批入口和受限宿主预检有公开回执。 | H2 尚需版本化双批装配、预测/评分角色隔离、同一确认 ID 的一次领取、两份冻结签收后预测、双批完成复测与两份封存签收后评分。360 席位的持久账本须在首错或触限时保留全分母，正式参考须覆盖 L 及新深度。缺任一项均影响正式结果的可核验性。 [双批签收次序][blind] · [现有能力与适配][prep] · [执行入口][adapt] |
| 全流程预算 | 旧预测及评分耗时按作业数平移约 2,482 秒。#175 提议每批 5,400 秒，合计 10,800 秒。 | 强 C 成本、材料化、历史排重、独立校准、双批签收、报告和收尾缺同宿主完整计量。尚无正式预算批准或各段硬停保证。本次新增实验预算为零，#178 历史额度及 #175 提案均不计入。 [实测与外推][cost] · [预算条款][exec] |

## 最小文档修订建议

1. **在协议 §1 写清双方共同运行的强 C。** 列出公开率域、绑定见证、总 α、判决及触发顺序，注明哪些未决阻断 D、哪些允许 D 使用条件关联。把 11/12 和 0/6 的对照、分母和证据域各列一行。这样可以核查两臂唯一新增的信息。[强 C/D 规则][rule] · [旧对照的归因限制][margin]
2. **在 §4 及对应配置中分开登记价值门槛、效应假设和算术结果。** 保留家族分母、零误判匹配与全账本；把 0.20、0.75、60 族及每批覆盖/拒判要求列为强基线下待核定项，附原式与敏感性结果。已知的是给定假设下的主指标功效，联合通过概率仍待估。[主指标与门槛][stats]
3. **在 §2–3、§6 与执行说明间建立一份冻结前证据索引。** 按留出谱系、独立签收、双批准入与版本、首次停止、预算列出所需回执和缺项；并列保留 #179 三项执行例外。现阶段交付到方案评审为止。正式运行与 M2 晋级各依原阶段决定另行审定。[留出预检][hold] · [执行预检][prep] · [预算条款][exec] · [阶段决定][stage]

[stage]: https://github.com/bioinfo-truth/helixatlas/blob/1c13c32181c28755ebeee0b5c17e88bcd72b36c3/ROADMAP.md#L122-L130
[ledger]: https://github.com/bioinfo-truth/helixatlas/blob/1c13c32181c28755ebeee0b5c17e88bcd72b36c3/docs/m1-4-joint-panel/formal-evidence/score-ledger.json
[old]: https://github.com/bioinfo-truth/helixatlas/blob/1c13c32181c28755ebeee0b5c17e88bcd72b36c3/docs/m1-4-joint-panel/h2-preflight-176.md#L9-L23
[margin]: https://github.com/bioinfo-truth/helixatlas/blob/1c13c32181c28755ebeee0b5c17e88bcd72b36c3/docs/m1-4-joint-panel/h2-preflight-176.md#L25-L38
[rule]: https://github.com/bioinfo-truth/helixatlas/blob/1c13c32181c28755ebeee0b5c17e88bcd72b36c3/docs/m1-4-strong-c/freeze.md#L19-L39
[six]: https://github.com/bioinfo-truth/helixatlas/blob/1c13c32181c28755ebeee0b5c17e88bcd72b36c3/docs/m1-4-strong-c/verified-comparison.md#L3-L24
[ref]: https://github.com/bioinfo-truth/helixatlas/blob/1c13c32181c28755ebeee0b5c17e88bcd72b36c3/docs/m1-4-strong-c/development-run-evidence/exact-reference.log
[technical]: https://github.com/bioinfo-truth/helixatlas/blob/1c13c32181c28755ebeee0b5c17e88bcd72b36c3/docs/m1-4-strong-c/technical-review.md#L23-L62
[exceptions]: https://github.com/bioinfo-truth/helixatlas/blob/1c13c32181c28755ebeee0b5c17e88bcd72b36c3/docs/m1-4-strong-c/verified-comparison.md#L28-L47
[log]: https://github.com/bioinfo-truth/helixatlas/blob/1c13c32181c28755ebeee0b5c17e88bcd72b36c3/docs/m1-4-strong-c/technical-review.md#L64-L106
[arms]: https://github.com/bioinfo-truth/helixatlas/blob/1c13c32181c28755ebeee0b5c17e88bcd72b36c3/docs/m1-4-joint-panel/h2-confirmation.md#L7-L17
[design]: https://github.com/bioinfo-truth/helixatlas/blob/1c13c32181c28755ebeee0b5c17e88bcd72b36c3/docs/m1-4-joint-panel/h2-confirmation.md#L17-L34
[stats]: https://github.com/bioinfo-truth/helixatlas/blob/1c13c32181c28755ebeee0b5c17e88bcd72b36c3/docs/m1-4-joint-panel/h2-confirmation.md#L68-L84
[stop]: https://github.com/bioinfo-truth/helixatlas/blob/1c13c32181c28755ebeee0b5c17e88bcd72b36c3/docs/m1-4-joint-panel/h2-confirmation.md#L86-L98
[hold]: https://github.com/bioinfo-truth/helixatlas/blob/1c13c32181c28755ebeee0b5c17e88bcd72b36c3/docs/m1-4-joint-panel/h2-preflight-176.md#L42-L52
[prep]: https://github.com/bioinfo-truth/helixatlas/blob/1c13c32181c28755ebeee0b5c17e88bcd72b36c3/docs/m1-4-joint-panel/h2-preflight-176.md#L54-L64
[blind]: https://github.com/bioinfo-truth/helixatlas/blob/1c13c32181c28755ebeee0b5c17e88bcd72b36c3/docs/m1-4-joint-panel/h2-confirmation.md#L58-L66
[cost]: https://github.com/bioinfo-truth/helixatlas/blob/1c13c32181c28755ebeee0b5c17e88bcd72b36c3/docs/m1-4-joint-panel/h2-preflight-176.md#L66-L77
[exec]: https://github.com/bioinfo-truth/helixatlas/blob/1c13c32181c28755ebeee0b5c17e88bcd72b36c3/docs/m1-4-joint-panel/h2-execution.md#L24-L56
[pi]: https://github.com/bioinfo-truth/helixatlas/blob/1c13c32181c28755ebeee0b5c17e88bcd72b36c3/docs/m1-4-joint-panel/h2-confirmation.md#L111
[adapt]: https://github.com/bioinfo-truth/helixatlas/blob/1c13c32181c28755ebeee0b5c17e88bcd72b36c3/docs/m1-4-joint-panel/h2-execution.md#L73-L89
