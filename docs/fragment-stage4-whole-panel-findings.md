# 第 4 阶段 PE150 跨窗口整体验收

每轮都在同一份独立文库检验四件事。两个自然错开的 fragment 窗口需要登记到正确的共同坐标，相似的远端轨迹需要保持分开，可核验的确定联结及补入放置须正确，还要证明一条真实分子的加入能够改变相位接法。校准分子、种子提名、推断与参考评分分别留有校验和。每对题目的推断只接收两个 seed ID 和本切片的双端观测。各份文库保留自己的四项评分和完整分母。

“远端未接”表示两个局部窗口都已完整求解，算法保留了未确定或有条件的关系，独立参考随后将两枚 seed 定位到远处。单窗超时、资源未解与循环对照均不能满足这项门槛。参考位于同一成员的不同 contig 时，单列为实际间距未知。相位检查要求真实分子把两处等位如何配对从两种接法缩到一种，同时保持两侧原有的单点起点支持和两窗几何。

**第 4 阶段的四项冻结门槛在同一份独立 PE150 文库 ERR14788594 上全部通过。** 419 对提名窗口中有 246 对可参考定位。两窗正确联结 115 对，18 对达到自然远端挑战门槛，已核对的确定联结、所调用的 insert 及联合后新增放置均无已知错误。原始分子删除与恢复也独立复现了两窗共同定相。[同轮四项正式判决](/Volumes/Data/helixatlas_data/stage4_occurrence_594/blind/grade.json)

## 独立面板成绩

文库简称取 ERR14788 后的三位编号。相同编号的规则比较和补充方案共用一份实验文库。自然挑战仅计达到两窗均完整等门槛的题目。消融分母包含无合格目标的预定试验。

| 文库与冻结方案 | 通过门槛 | 可定位 / 窗口对 | 正确联结 | 已知错误 | 自然挑战 | 严格消融通过 / 记录 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 617 · 原判 | 2/4 | 331/373 | 19 | 1 | 9 | 0/20 |
| 592 · 原判 | 3/4 | 127/260 | 112 | 0 | 0 | 6/32 |
| 591 · 基础规则 | 2/4 | 218/405 | 126 | 2 | 11 | 0/45 |
| 591 · 等位集合核对 | 3/4 | 218/405 | 122 | 0 | 13 | 0/37 |
| 591 · 分支连锁核对 | 3/4 | 218/405 | 117 | 0 | 13 | 0/37 |
| 590 · 限定消融数 | 3/4 | 140/267 | 121 | 1 | 8 | 7/31 |
| 590 · 全部消融 | 3/4 | 140/267 | 121 | 1 | 8 | 128/351 |
| **594 · 双向 seed 放置** | **4/4** | **246/419** | **115** | **0** | **18** | **99/2,070** |

完整分母、各项判决和封存文件的 SHA-256 已汇入[机器可读结果](../results/fragment_stage4_whole_panels.json)。

## 材料与预登记

| 文库 | 预定原始分子数 | 求解版本与取样 |
| --- | ---: | --- |
| ERR14788617，第二实验室 | 3,300,000 | 默认算法，六个连续 550,000 对切片。72 个常规 seed，另有 256 对按序列形态提名的窗口。 |
| ERR14788592，第一实验室 | 2,880,000 | 在默认版本的独立评分前冻结新算法。四片依次为 360,000、720,000、720,000、1,080,000 对。48 个常规 seed，另有 169 对富集题。 |
| ERR14788591，第一实验室另一份文库 | 5,040,000 | 六个切片共 72 个常规 seed，另有 271 对富集题。两种跨窗判定共用全部局部求解、提名和参考评分规则。 |
| ERR14788590，第一实验室另一份文库 | 3,420,000 | 四个切片共 48 个常规 seed，另有 176 对富集提名。增加从种子分支到对侧窗口的实际分子连锁核验。 |
| ERR14788594，第一实验室另一份文库 | 5,760,000 | 六个切片，72 枚常规 seed、289 对富集窗口，其中 21 对按远端模板提名。两窗互认对方 seed 后判断确定联结，全部合格相位逐一消融。 |

ERR14788590 的候选还在 ERR14788591 上做同题迁移。该项在两份文库开始参考评分前另行登记。此前的 ERR14788591 已完成无参考提名和部分局部求解。同题迁移复用经校验的相同局部窗口，重算每一对联合和自己的全部原始消融。三种判定在 ERR14788591 上是一份文库的配对比较。[迁移预登记](/Volumes/Data/helixatlas_data/stage4_seed_link_591_transfer/input/transfer-protocol.md) · [登记时参考评分状态](/Volumes/Data/helixatlas_data/stage4_seed_link_591_transfer/input/prior-score-status-at-registration.json)

前 180,000 对用于划出独立校准组。各切片保留原接头处理、PE150、单窗 90 秒和每次局部求解 300,000 次操作。挑战例的循环对照永不计入自然远端门槛。消融先从原始 read 池去掉见证，重做两个窗口，再恢复重做。独立参考审计须能核对物理 ID 和碱基，并且每一处的两种等位在移除后仍各有至少两个不同双端起点支持。[默认版本方案](fragment-stage4-single-panel-protocol.md) · [新算法材料方案](/Volumes/Data/helixatlas_data/stage4_reserve_592/input/material-protocol.md) · [新算法运行方案](/Volumes/Data/helixatlas_data/stage4_reserve_592/input/candidate-protocol.md)

## 此前卡住的密集窗口

开发窗 ERR14788593.1500910 有大量理论上可放置的双端位置。此前逐条生成整条祖先来源链，再检查它们是否包含已经登记的端点及合法的交汇方向。新的局部求解先检查这些必要条件，用有向图保存从 seed 到各放置的全部允许来源规则。在能证明每个分子只剩一个递归放置的范围内，多个祖先来源可共享核验。直接双端证据留下其他位置时，继续检查各位置组合。遇到组内分子的质量、交汇或备选位置妨碍共享，按剩余预算回退。

同一旧窗口在原预算内完整求解，初始和延展范围分别使用 173,617 和 176,642 次操作。保留 66 个候选分子中的 44 个支持分子。42 个位置经参考确认，另外两个缺少独立参考定位。其中一个分子的两个相邻起点分别进入相容的完整解释；对两种分配分别穷举，与求解输出相同。相对位置 +115 的 C 和 T 经逐分子核对，分别有 5 和 8 种双端起点。较浅的另一个窗口从 2 个支持分子增到 11 个，11 个位置均经参考确认。新算法改变了科学输出，单独进行资格验证。[开发记录与算法适用范围](/Volumes/Data/helixatlas_data/fragment_proof_factor_audit_v1/integration-notes.md) · [最终输出与参考核对绑定](/Volumes/Data/helixatlas_data/fragment_proof_factor_audit_v1/final-predictions-reference-binding.json)

## 怎样挑出能实测相位的题目

在已揭盲的旧保留集内，长侧翼把其他分子的两个端点约束在同一局部坐标。以原始 reads 选择一左一右两枚 seed，只将它们的 ID 交给科学求解器，再从原始数据重新推断。这个策略在先前缺少相位病例的 ERR14788593 切片找到了一个可由参考复核的实例。对于两个反向窗口 ERR14788593.2567979 和 ERR14788593.2996145，共同坐标中的两个位点是 −120 和 +71。移除 ERR14788593.2824392 后，各等位的独立起点数分别为 8/3 和 23/3，仍有两种接法。恢复这个物理分子的 A/T 后只剩一种；两窗几何在移除前后相同。此项使用已揭盲数据，保留旧保留集原判。新算法的独立面板在参考评分前采用这一选题方式，同时保留全部常规窗口。[旧切片的原始消融](</Volumes/Data/helixatlas_data/stage4_single_panel_617/development/formerly-unphased/case-0.json>) · [独立分子核对](</Volumes/Data/helixatlas_data/stage4_single_panel_617/development/formerly-unphased/case-audit-0.json>)

## ERR14788592 的独立原判

本轮通过四项中的三项。260 对窗口有 127 对可参考评分，112 对联结正确，11 对为近端未解，4 对远端未接，133 对参考未解。四个远端来自循环配对。16 对依据共有片段两侧差异挑选的窗口和 16 对短标记题都缺少可核验的双侧参考定位。旧 37 bp 共有词模板在四个切片中都只找到了一个来源。此结果保留自然远端门槛未过的原判。

六次通过原始分子核对的消融对应四对绝对参考位点、两组删除集合和三个不同物理分子。[按参考坐标和物理 ID 去重](/Volumes/Data/helixatlas_data/stage4_reserve_592/postgrade-counts-tool/592-panel-check/counts.json)以 ERR14788592.1526405 与 ERR14788592.1609908 为例，两窗同向，相对位移 −81 bp。移去 ERR14788592.1283807 后，两位点 +118 与 +377 的 T/C 分别仍有 2/29 和 12/4 个独立起点，两个接法都成立。恢复该分子的 C/T 观测后只余 CT 与 TC。该例右窗单独即可定相，左窗从联合结果中获得信息。[单轮四项评分](/Volumes/Data/helixatlas_data/stage4_reserve_592/blind/grade.json) · [分层结果及物理见证](/Volumes/Data/helixatlas_data/stage4_reserve_592/blind/evidence.json)

### 两窗的互补信息是否真的改变了解释

原判的 6 个通过记录中，每个都有一个窗口能独立定相。揭盲后，检查所有符合消融条件、两枚 seed 共同位移正确、至少有一个桥接碱基组合能经参考核对的窗口对与位点对。去重后有 185 项，其中 48 项两侧各自能定相，93 项仅一侧能定相，44 项两侧各自都无法确定联合的两条路径。对有此类候选的两个切片各取排序第一项，从完整原始 read 池移除并恢复见证。独立核对为一项通过、一项失败。[全分母](/Volumes/Data/helixatlas_data/stage4_reserve_592/blind/standalone-postgrade.json) · [两项重算及失败原因](/Volumes/Data/helixatlas_data/stage4_reserve_592/postgrade-joint-only/summary.json)

通过的例子里，左窗 ERR14788592.1296158 在 −59 看到 C/T，在 +163 看到 A/G，单独仍有两种接法。右窗 ERR14788592.1554408 带来一条连读 C/A 的真实分子，但它在 −59 只能独立确认 C。两窗反向登记到同一坐标后，恢复分子 ERR14788592.1283807 将接法收缩为 CA 和 TG。移除它后，左位点的 T/C 仍有 2/29 种双端起点，右位点 A/G 仍有 19/4 种，两个接法重新可行，反向位移 +56 bp 保持不变。另一项在恢复后也得到单一接法，但独立参考核对发现第二个位点的 A 剩余起点为零，额外见证也未全部移除，故保留失败。这个补查证明了一例真正需要两窗互补的机制，保留原资格面板的 3/4。[通过例原始分子核对](/Volumes/Data/helixatlas_data/stage4_reserve_592/postgrade-joint-only/2/independent-audit.json) · [失败例原始分子核对](/Volumes/Data/helixatlas_data/stage4_reserve_592/postgrade-joint-only/3/independent-audit.json)

## 一个开发误接为什么能通过原来的登记

跨窗联合记录要区分两种来源：一个分子可能在两个窗口各自求解时就已有放置，也可能要等两个窗口联合才得到放置。冻结评分逐项核验可定位的 seed 相对坐标、已调用的 insert，以及联合后新补入的分子。在 ERR14788592，额外核对已有共享分子相对第一枚 seed 的坐标，共有 4,469 条记录与参考一致、543 条参考未解、6 条落在其他参考 contig。重复记录来自不同窗口组合，共涉及 421 个不同分子。6 条差异来自同一对窗口 ERR14788592.1110997 / .815323，涉及 5 个不同起点，全部属于同一参考成员的其他侧翼。第二枚 seed 的已测 185 bp 在两条 contig 上完全相同，其中一处恰与推定的 −67 bp 一致。此次观察能解释侧翼的不同序列路径，两枚 seed 的物理 copy 关系仍未解。[全部共享分子补查](/Volumes/Data/helixatlas_data/stage4_reserve_592/blind/registration-postgrade.json) · [原始双端序列及两处完整匹配](/Volumes/Data/helixatlas_data/stage4_reserve_592/postgrade-shared-owner-dev/report.md)

在 ERR14788592 已揭盲材料里，另取 0–2 片中能由两个不同来源实测到的复杂 38-mer，要求两侧各有不同起点并读到各自的私有侧翼。在该库未用于学习模板的第 3 片，第一版目录提名 8 对，两窗全部完成。6 对可确认远端且未接，1 对参考未解，1 对错误确定联结。它们属于解盲后开发诊断，原来的独立面板维持 3/4。

错误出在 ERR14788592.2230636 与 ERR14788592.2066713。它们对应不同成员的 contig，原判却是反向 +243 bp。10 个共享分子都来自后一个窗口的真实位置，它们同时被前一个窗口收到相似轨迹上。程序已经记录了 6 处冲突：每个窗口各有不同双端起点支持自己的等位，但左右的已确认碱基集合没有交集。旧逻辑把几何登记直接用来联合分子和计算相位。

修订把这项核验提前到跨窗口补入分子之前。发现上述冲突时，共同坐标仍作为一个条件去向保存；同区域的不同等位与不同重复位置都可以解释当前观测。单端缺覆盖或同一起点的重复测序都不能制造这种冲突。旧开发误接退回条件状态，6 处冲突、10 个共享分子和原提议坐标都可追溯。16 组理想相位与穷举对照的科学输出一致。旧资格面板上，112 个已核对的正确联结中也有 1 个会变为条件状态。[开发反例及重放](/Volumes/Data/helixatlas_data/stage4_distant_phase_591/development/revealed-context-controls.json) · [独立对照修订方案](/Volumes/Data/helixatlas_data/stage4_distant_phase_591/input/context-amendment.md)

## ERR14788591 怎样检验这个解释

两种判定面对同样的两个 fragment 窗口。一个比较沿用已冻结的相对坐标登记，另一个比较同时要求左右窗口各自的已确认等位相容。两臂在评分前各自封存整套预测和原始分子移除、恢复的结果。同一对窗口移除同一组分子时，两臂直接共用重算得到的局部窗口。这样可以逐题定位跨窗判定究竟改变了什么。[材料与取样方案](fragment-stage4-distant-phase-protocol.md) · [双臂运行器](/Volumes/Data/helixatlas_data/stage4_distant_phase_591/input/dual-panel.py)

远端富集题在这批新 reads 中只按序列提名。其模板来自另一份已揭盲文库的实测分子，利用参考来确认模板两侧确实属于不同位置。新文库中共有 14 对此类试题，涉及 5 个不同的重复家族。其中 2 对专门复测旧错误所在家族的其他双端起点，均计入误接检查。同一物理分子、同一家族和同一试题的两个算法结果分别保留计数。[开发目录与样本边界](/Volumes/Data/helixatlas_data/stage4_distant_templates_dev/README.md) · [同家族复测方案](/Volumes/Data/helixatlas_data/stage4_distant_phase_591/input/sentinel-addendum.md)

同一批 405 对窗口中有 218 对可参考评分，187 对参考未解。旧规则正确登记 126 对，有两处确定登记与冻结参考不符，整轮 2/4。两窗先检查等位集合，保住 122 对正确登记，将两处原判错误都退回条件状态，整轮 3/4。其中一对跨两个参考成员；另一对位于同一成员的不同 contig，其物理距离未知。增加分支到对侧 seed 的实际连锁核验后，有 117 对正确登记，另外 5 对由正确登记转为近端未解，整轮也是 3/4。采用后两种规则的 13 个合格远端病例全部来自富集提名，12 对跨成员，1 对同成员跨 contig。旧有共享登记分子另外逐项核对，出现 2 条与首 seed 参考坐标不符的记录，指向同一个物理 ID。[旧规则与等位检查逐题比较](/Volumes/Data/helixatlas_data/stage4_distant_phase_591/blind/paired-comparison.json) · [新增分支检查逐题比较](/Volumes/Data/helixatlas_data/stage4_seed_link_591_transfer/blind/paired-seed-check.json) · [完整分母](/Volumes/Data/helixatlas_data/stage4_seed_link_591_transfer/blind/registration-postgrade.json)

37 份预定消融中，10 份没有复现收缩，21 份缺少两枚 seed 的可靠参考定位，另外 6 份未通过严格原始分子审计。有的实例删除后单个位点仅剩一个独立起点，有的漏去了参考确认的桥接分子。6 个切片共有 625 个具备消融条件的发现条目，按切片和实际移除的分子 ID 合并后，对应 62 份删减原始池。每片原先最多补查 8 项，所以 0/37 只适用于原定消融，不足以判定整份文库没有相位机会。[原始消融判决](/Volumes/Data/helixatlas_data/stage4_seed_link_591_transfer/blind/grade.json)

揭盲后核对全部 625 个提名，其中 164 个能取得两枚 seed 的参考坐标。第 4 片的 56 个可核对候选均无法满足原始分子条件。第 5 片有 107 个可核对候选，其中 40 个同时满足原始相位一致、两侧单点支持充足、seed 不在删除集合，26 个还满足已登记删除集合覆盖全部参考桥接分子。对这 26 个逐例从原始池删除和恢复见证，**26 个均通过严格核对**。它们共涉及 5 对参考位点、4 组删除集合和 6 个不同物理分子。16 个实例只有一侧窗口可独立定相，10 个两侧各自都可定相。这个结果把原 0/37 的成因落到了具体实验上，也说明同一条物理证据可以出现在许多窗口里。这 26 例经过参考筛选，仅作揭盲后诊断，原轮保留 3/4。[全候选及其独立起点](/Volumes/Data/helixatlas_data/stage4_seed_link_591_transfer/postgrade-witness-dev/witness-findings.md) · [26 次实际删除、恢复及参考审计](/Volumes/Data/helixatlas_data/stage4_seed_link_591_transfer/postgrade-witness-replay/summary.json)

第 4 片的一个失败例漏掉了三个真实跨位点分子。两个 mate 的实际重叠分别为 33、18 和 81 bp，重叠段分别有 1、2 和 3 处不一致，均未得到满足 38 bp 要求的精确自重叠坐标。局部求解保留了这三个物理分子两端的锚点，却未将它们纳入已登记的相位见证。按独立参考核对，其中一个分子实际读到了与原输出不相容的 A/C。仅靠 mate 重叠长度不能解释这个失败。ERR14788590 的阳性见证 .1440721 两端只重叠 6 bp，仍能经其他读段获得完整配对放置。三个漏桥共同缺少的是能将两个已观察端点连成完整放置的证明。另一方面，只凭某个未解端点“可能覆盖”两处就否决相位也会伤及真例。旧 ERR14788592 的阳性对照中，一个额外分子在两个区段之间出现 1 bp 坐标移动，直接按等长坐标读取和按位移读取会给出不同碱基。独立评分只核验双端完整 150M、MAPQ 均至少 30 的配对，涉及插缺的分子单列为范围外的条件证据。[三个漏桥的 PE150 原始核对](/Volumes/Data/helixatlas_data/stage4_seed_link_591_transfer/postgrade-witness-dev/missed-bridge-raw-check.json) · [无参考侧翼坐标对照](/Volumes/Data/helixatlas_data/stage4_seed_link_591_transfer/postgrade-witness-dev/endpoint-correspondence.json)

## ERR14788617 的独立原判和分支连锁复核

第二实验室的默认算法通过正确联结与远端挑战，整轮 **2/4**。373 对窗口有 331 对可评分，19 对正确、1 对错误、215 对近端未解、96 对远端未接，另外 42 对参考未解。9 个符合门槛的真实远端病例中有 1 个来自常规邻居，8 个来自富集。9 次消融在推断内部复现了两种接法收缩为一种，但均未通过原始分子的独立参考核验。72 枚常规 seed 中有 24 窗完整求解。所有提名合计 299 窗，其中 94 窗完整求解，134 窗超时、13 窗资源未解、58 窗缺少局部证据。[冻结评分](/Volumes/Data/helixatlas_data/stage4_single_panel_617/blind/grade.json) · [原始输入与旧代码校验和](/Volumes/Data/helixatlas_data/stage4_single_panel_617/frozen-source/rebound-inputs.sha256)

误接的两枚 seed 分别来自 B. fragilis 和 B. ovatus，均由双端 MAPQ 60 的比对定位。它们所测的区间在推定位移下没有直接重叠。12 个共享起点给出反向 −9 bp 的共同登记。两窗的等位集合在共有位点仍有交集。使用 ERR14788591 的上下文规则，从原始切片重新求解两枚 seed，仍输出这个错误联结。把这例判为确定的物理同位，是已知的跨成员错误。[完整回放与物理分子归属](/Volumes/Data/helixatlas_data/stage4_single_panel_617/postgrade-false-join-dev/report.md)

沿丝线继续看，左侧 seed 的 +119 位是 T。向右侧 seed 延伸且跨过该位点的分子中，有两个独立起点携带 C，每条都实际读到一段与对侧连续相符的高质量 38 bp；没有带 T 的同类分子。T 和 C 在局部各获至少两个起点支持。新增的判定把这种情况下的共同登记保留为条件关系，记录每条支持 C 的物理分子和它进入对侧的区间。如果新增带 T 的分子连接到对侧，该项限制解除。既无分支也无对侧连锁的缺覆盖情形不会触发。此例从原始切片重算后保留反向 −9 bp 的条件坐标，撤回确定联结与定相。19 个旧正确联结全部保留。在 ERR14788592 原有的 112 个正确联结中，基础的等位集合检查使 1 个变为条件状态，此项分支连锁检查又使 3 个变为条件状态。[原始重算后的分支证据](/Volumes/Data/helixatlas_data/stage4_crossing_link_dev/617-integrated-guards.json) · [独立新文库及四门槛方案](/Volumes/Data/helixatlas_data/stage4_seed_link_590/input/material-protocol.md)

改进也有代价。前述揭盲实例 .1296158 / .1554408 在相同文库中确实正确，基础的双窗等位检查却使它退回条件状态。在仍符合新判定的病例中，每片取排序第一例做同样的原始消融。第 2 片的 .1526405 / .1877370 在 +118、+340 都需要两窗互补，物理分子 .1283807 的 C/A 令两种接法收缩到一种，严格参考审计通过。这是同一真实分子在另一对窗口中的观测。第 3 片的首例继续未通过独立参考核验。[新规则下两例的完整重算](/Volumes/Data/helixatlas_data/stage4_crossing_link_dev/frozen-candidate-controls/summary.json)

另对新增的分支检查做了定长 PE150 受控计数。固定一个真实分叉和五种“序列、质量、方向、双端起点”组合，将物理分子数从 20 加至 2,000，再加至 200,000，每次只需 5 次对侧连续区间检查，均在同一位点保留条件关系。需要记回结果的支持分子分别为 8、800、80,000 个。固定 2,000 个分子，将观测变异位点从 1 增至 4、12 个，对侧连续区间检查分别为 5、11、27 次。后两种形态有分子把 seed 自身等位连到对侧，允许保留相容的共同坐标。这里计量的是分支检查的一步，读入、投影和保留物理来源另计。[工作量与分子来源计数](/Volumes/Data/helixatlas_data/stage4_crossing_link_dev/branch-work.json)

## ERR14788590 的完整消融

在这份文库开始参考评分前，补充登记了对所有符合原条件的相位解释进行消融。原始的每片八项方案照常评分。完整方案给每个“切片、种子对、位点对、移除分子集合”保留结果。当多个实验需要移去同一组分子时，只在该读池内重算每枚参与的 seed 一次；恢复后的完整池也只须重算每枚 seed 一次。各自的几何、备选相位、物理见证和评分仍按实验单列。旧 ERR14788592 的四份阳性重放记录及旧 ERR14788591 的一份几何或连锁改变记录，按组合重算和逐例重算的输出逐字段相等。[完整消融预登记](/Volumes/Data/helixatlas_data/stage4_exhaustive_590/input/exhaustive-protocol.md) · [阳性等价性对照](/Volumes/Data/helixatlas_data/stage4_exhaustive_590/revealed-replay-check/summary.json) · [失败等价性对照](/Volumes/Data/helixatlas_data/stage4_exhaustive_590/revealed-negative-check/summary.json)

完整方案在独立评分前登记了 343 个不同的相位实验。四个切片分别为 0、7、297、39 个。按每片完全相同的删除分子集合共享计算，得到 26 份删减读池，需进行 170 次删减池 seed 求解和 41 次恢复池 seed 求解。原始 8 项默认及定点消融另计。343 的单位是实验，同一分子、同一真实位点可从多个窗口观察。[候选封存清单](/Volumes/Data/helixatlas_data/stage4_exhaustive_590/blind/registered-cases.sha256)

两份冻结方案均为 **3/4**。267 对窗口中有 140 对可核对，121 对正确、1 对错误、7 对近端未解、11 对远端未接，127 对缺少可靠参考位置。8 对达到自然远端门槛，全部跨参考成员，其中 1 对来自常规提名、7 对来自富集提名。种子 insert 可核对的 140 对全部相符。3 个联合后新补入的分子放置均正确。对原本已在两窗登记的分子另行核对，4,738 条登记相符、459 条参考未解、5 条不符。全部 246 个尝试的局部窗口中，123 个完整求解、64 个资源未解、55 个缺少局部证据、4 个超时。[原方案](/Volumes/Data/helixatlas_data/stage4_seed_link_590/blind/grade.json) · [完整消融方案](/Volumes/Data/helixatlas_data/stage4_exhaustive_590/blind/grade.json) · [分子登记核对](/Volumes/Data/helixatlas_data/stage4_exhaustive_590/blind/registration-postgrade.json)

原方案有 7/31 份消融记录通过，两窗中至少一窗本身能定相。补充方案有 128/351 份通过，对应 **5 对真实位点、5 组不同删除集合、8 个不同物理分子**。有 5 条记录确实需要两窗互补，涉及 3 对位点。以 .1347714 和 .2141625 为例，移除 .1440721 后，−264 的 A/G 仍有 8/4 个起点，+12 的 G/T 仍有 28/2 个起点，两种接法都成立。两个单独窗口各自不能定相。恢复该分子实际读到的 A/G 后，仅剩 AG 和 GT，两个窗口仍保持反向 +274 bp。[原始消融](/Volumes/Data/helixatlas_data/stage4_exhaustive_590/blind/2/replay-14.json) · [参考逐分子核验](/Volumes/Data/helixatlas_data/stage4_exhaustive_590/blind/2/audit-14.json) · [按绝对位点和物理 ID 去重](/Volumes/Data/helixatlas_data/stage4_exhaustive_590/postgrade-counts/counts.json)

### 共享丝线的一段，为什么还不能确定两个 seed 的来源

错接的 .1450683 来自 *Bacillus licheniformis*，.1373473 来自 *Thomasclavelia ramosa*。两个 seed 各自独立定位到参考后，两端均为 MAPQ 60、完整 150M、零错配。两个共享物理分子给出唯一相容位移 −5 bp，但在这套坐标中，两枚 seed 之间有 20 个高质量碱基不同，最早在 +61。两条共享分子的可用序列分别只到 +55 和 +45。两者均未跨到分歧处，也均实际来自后一个参考成员。两个局部窗口都只支持一条主轨迹，旧规则未触发分支冲突检查。[原始观察及逐分子来源](/Volumes/Data/helixatlas_data/stage4_seed_link_590/postgrade-occurrence/seed-footprints.json) · [两枚 seed 的独立 SAM](/Volumes/Data/helixatlas_data/stage4_exhaustive_590/postgrade-counts/known-errors.json)

下一份独立面板在求解前增加了一个可由观测核对的条件。要把共同坐标报告成确定来源，两个局部窗口须各自认证对方 seed 的完整双端放置，相对位置和方向相容。已有等位集合及分支连锁检查继续生效。如果只认证了共享的局部轨迹，保留两个 seed 同位和分别来自重复位置的解释，以及共享分子、各侧备选和相对坐标。这项要求会让部分真实关系保留在条件状态。在 ERR14788590 的 121 对旧正确联结里，106 对有双向认证，7 对只有单向认证，8 对两侧都缺少。该计数衡量既有完整观测，修改后的独立成绩另行报告。[ERR14788594 候选预登记](/Volumes/Data/helixatlas_data/stage4_occurrence_594/input/candidate-protocol.md)

用新规则从 ERR14788590 的第 2 片原始 PE150 重新求解两对 seed，四个局部窗口的分子、解释和候选均与原来相同。错误联结退回条件位移 −5 bp，保留两侧 3 和 10 个分子及两个共享分子。按种子和位点排序预先取上述五个互补病例的首例 .1347714 / .2141625。再次从原始池删除和恢复 .1440721，两种接法与一种接法之间的变化和边际起点全部通过独立审计。原五个互补病例中有三个具备双向 seed 认证，另外两个原有的真例均缺少双向认证，新规则将其留作条件解释。[原始池重算](/Volumes/Data/helixatlas_data/stage4_seed_link_590/postgrade-occurrence/guard-controls/run-summary.json) · [物理见证与边际独立起点](/Volumes/Data/helixatlas_data/stage4_seed_link_590/postgrade-occurrence/guard-controls/strict-proof.json)

## ERR14788594 的独立整体验收

六片共读取 5,760,000 对原始 reads。接头处理后有 1,901,625 对保留完整双端 150 bp，排除校准组和含不可判读碱基的片段后，1,657,507 对进入科学求解。校准得到 insert 长度第 5、50、95 百分位分别为 152、184、291 bp。各片提名和哈希在候选求解前一次性冻结。[材料报告与逐片分母](/Volumes/Data/helixatlas_data/stage4_occurrence_594/input/material-findings.md) · [候选预登记及源码校验和](/Volumes/Data/helixatlas_data/stage4_occurrence_594/input/candidate-preregistration.json)

无参考发现产生 2,058 个不同的消融实验。各片分别为 0、4、171、1,604、103、176 个。按实际待删除物理分子的集合共享，六片合计 117 份删减池，只需在删减池中重算 460 次 seed，在原始池恢复求解 58 次。若每个实验单独重算两枚 seed 的删除与恢复，则需 8,232 次。这个对照只计算合格相位的 seed 求解次数，原始读入、提名、按病例联合、参考核对及另行预定的 12 次默认或定点检查均另计。

本轮 419 对提名均为不同的无序窗口对，246 对可核对，其中 115 对正确联结、99 对近端未解、32 对远端未接。其余 173 对参考未解。18 个合格自然远端病例全部跨参考成员，其中 17 对由先前开发并冻结的 38-mer 模板富集，1 对由常规邻居提名。[自然远端的提名来源](/Volumes/Data/helixatlas_data/stage4_occurrence_594/postgrade-counts/natural-nomination-provenance.json)246 对所调用的双端 insert 全部与参考一致，联合后新补入的 23 条分子放置均正确。全部 379 个尝试的局部窗口中，174 个完整求解，110 个资源未解，86 个缺少局部证据，8 个超时，1 个方向未解。72 个常规 seed 中有 10 个窗口完整求解。[窗口分母及自然远端来源](/Volumes/Data/helixatlas_data/stage4_occurrence_594/blind/registration-postgrade.json)

相位方面，通过严格审计的 99 条记录中，87 条至少一侧窗口能单独定相，12 条确实需要两侧互补。以 .4842686 和 .5387027 为例，两个 seed 同向相差 108 bp。移走物理分子 .5751857 后，+71 的 G/A 各有 41/4 个双端起点，+363 的 G/A 各有 31/4 个；AA 与 GG、AG 与 GA 两种接法都成立。恢复这条实际读到 G/G 的分子后，只余 AA 与 GG，窗口位移不变。两个窗口各自都无法选出这组接法。[原始读池删除和恢复](/Volumes/Data/helixatlas_data/stage4_occurrence_594/blind/5/replay-12.json) · [独立物理见证与单窗核验](/Volumes/Data/helixatlas_data/stage4_occurrence_594/blind/5/audit-12.json)

按独立参考绝对坐标和物理 ID 去重，这 99 条通过记录对应 **6 对真实位点、4 组删除集合、5 个不同桥接分子**。6 对位点全部落在同一参考 contig 的 3202–3494 区间（含端点共 293 bp）。有些删除集合共享同一分子，按共享关系可分成两组。真正需要两窗互补的 12 条记录对应 3 对位点，均在 *Enterocloster clostridioformis* 的参考 contig 143 上。按该 contig 的一基坐标，三对分别为 3202/3433、3202/3471、3202/3494，均共用位点 3202。该分母说明同时成立的证据范围。[绝对位点与删除集合](/Volumes/Data/helixatlas_data/stage4_occurrence_594/postgrade-counts/counts.json)

另核对两窗在联合前已登记的共享分子。6,130 条放置记录中，5,403 条与参考一致、704 条缺少可靠定位、23 条落在首枚 seed 所在参考成员的其他 contig。这 23 条涉及 18 个物理分子、3 对窗口。5 条来自一个 seed 联结正确的窗口对，18 条来自另外两个 seed 关系参考未解的窗口对。这些已有放置的具体 copy 归属仍未解决。四项正式门槛对新增放置核验了 23 条，全部正确；两处的 23 属于不同分母。[原有共享分子的逐条复查及 SAM](/Volumes/Data/helixatlas_data/stage4_occurrence_594/postgrade-shared-origins/summary.json)

## 结论的适用范围

双向放置核对的是两枚 seed 及其两端读段能否沿相同方向进入彼此的局部解释。若两个重复拷贝连同所有已观测侧翼都相同，PE150 仍可给出相同的局部序列坐标，具体物理 copy 应保留为等价类。该阶段的独立核验限于冻结参考可定位的窗口、被调用的 insert、新补入的分子以及逐一核验的相位见证。富集提名提高了检验困难形态的机会。全样本的灵敏度、菌株存在与丰度需要另有观测和分母。

## 从冻结材料复核

以封存的 `freeze.json`、同切片的 `phase-screen.json` 和一个新的输出目录运行以下命令。ERR14788590 的材料清单在 `geometry.factor_registered_proofs` 中启用按登记起点共享局部证明。`discover` 接收完整双端观测。`ablate` 从发现记录继承相同的跨窗判定，在原始读池上删除并恢复见证分子。

```sh
.venv/bin/python -m scripts.fragment_stage4_validation discover "$manifest" "$out/discovery.json" \
  --phase-screen "$screen" --require-linked-seed-context
.venv/bin/python -m scripts.fragment_stage4_validation ablate "$manifest" "$out/ablation.json" \
  --discovery "$out/discovery.json"
```

上述命令复核 ERR14788590 的单片和默认消融。复核通过第 4 阶段的 ERR14788594 时，使用其封存材料并将发现命令的选项改为 `--require-reciprocal-seed-placements`。独立面板的所有合格消融与评分均由[整轮入口](/Volumes/Data/helixatlas_data/stage4_occurrence_594/input/qualify-all.py)执行。整轮冻结程序另外完成目标消融、去重的补充消融、全片预测封存、参考核对和四项联合评分。历史规则与新规则各有可复核的源码和输入清单。[ERR14788617 默认版本](/Volumes/Data/helixatlas_data/stage4_single_panel_617/frozen-source/rebound-inputs.sha256) · [ERR14788591 同题比较](/Volumes/Data/helixatlas_data/stage4_distant_phase_591/input/dual-panel.py) · [ERR14788590 整轮入口](/Volumes/Data/helixatlas_data/stage4_seed_link_590/input/qualify.py)
