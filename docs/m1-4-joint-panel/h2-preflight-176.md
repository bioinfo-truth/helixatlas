# #176 H2 共同基线与执行预检回执

版本 1，2026-12-11。工作树起点与执行时远端 `main` 均为 [2346dbf9f01cb0a2f2e99cdd4a9c0126620aecd3（#175）][base]。其协议内引用的历史基线是 [71dba61980e43241e5d705b98ff9b9e01e3f5d0f（#173）][panel172]。交付版本以关联 PR 的完整 head SHA 和独立审查引用为准。范围为现有登记两区精确 PE150 合成模型、公开历史摘要及本机无目标检查。H2 正式确认未启动，冻结和模型文件未改动。

**结论。** 当前开关实现了在同一硬候选集合上增加条件联合判决的消融。边际数据双方均可见，现有 C 在多个硬合法候选时没有适用于该登记域的主动统计判决。批 A 的一个单侧边际已经携带相位信息，因此目前的消融只能归因于条件联合判决相对**现有硬判决**的增量。正式强 C 的定义和门槛仍待核定。公开环境探针及常规回归通过，完整历史留出、双批准入、校准独立性和正式外层计量的证据不足。

## A. 强共同基线与实际判决

| 检查对象 | 状态 | C 的可见量和实际规则 | D 的可见量和实际规则 | 证据、适用范围与阻塞 |
| --- | --- | --- | --- | --- |
| 输入与有向路径 | 通过 | 匿名面板与案例、R1/R2、物理配对 ID、种子、FR 与跨度声明、完整登记分叉/共用走廊和起点网格、校准证书。精确 ACGT PE150，按登记的 k 建有向读段视图、保留来源和方向。 | 同 C。 | [历史白名单][bindings]、[输入与有向流][local-input]。合成登记用 k=31、FR 外跨 180–500 bp。线路由字面量构造，适用完整登记局部路径。 |
| 候选与触限 | 通过 | 结构边际重数均为 m。按字面量排序的 AX/AY/BX/BY 完整目录为 `(x,m−x,m−x,x)`，x=0…m，ID 由正重数路径/拷贝数清单计算。 | 同 C。 | [目录][catalog]、[预算门禁][predict]。#172 登记 4 候选、128 个分子保护、每臂 4096 窗口分配。候选或分子触限返回整个 x 范围未评估，窗口触限保留未评估目录，不据此断言。H2 的第 62 枚拦截仍待实现。 |
| 全部相容放置、真实配对、FR 方向、跨度 | 通过 | 每候选、每路径保留双向全长命中和双 mate 放置的组合及拒绝原因。相容配对须在同一路径，R1 正向、R2 反向、起点有序、整对外跨度及可选观测跨度合规，且命中登记坐标对。重复的多个 occurrence 保留。 | 同 C。 | [配对几何][geometry]、[路径、槽位与配对][base-local]。真实跨区配对可共同硬排某相位。完整性针对已登记局部候选、已声明网格和预算内枚举。 |
| Seed、局部 coverage/flow 及局部判决 | 通过 | 枚举种子与其余分子的配对放置选择，要求存在所有分子都能连到种子窗口的区间重叠见证。两端各按坐标检查单侧槽位；保留读段有向 k+1 边流、候选区间覆盖及来源。共同排除依据是配对/连通或槽位不可行。 | 同 C，包括 `morphology=True` 的跨区来源与槽位见证。 | [种子窗口][seed]、[局部流][base-local]、[覆盖与裁决][local-result]。覆盖量、流量、支持数进入回执，代码没有按量对多候选排序或另设软门槛。 |
| 无槽位容量上限 | 通过 | `SamplingCapacity.UNLIMITED`，多个分子可共用 (路径, 拷贝, 两起点)；每分子至少一个合法槽位。最小槽位只作见证，全套备选仍保留。 | 同 C。 | [共同调用][predict]、[槽位分配与形态][slots]。历史 `ONE_PER_SLOT` 与 Hall 排除属于另一采样契约。恢复有限容量会改变本题硬候选。 |
| 分子去重与同起点边际 | 通过 | 成对输入按 ID 合并相同记录、保留重放序号；冲突记录报错。对所有硬合法候选和所有相容放置投影到同一格、同一起点才计一枚；不同格/起点、可改为单侧等记含混，纯单侧保留为局部来源。输出每起点四格和行列边际。 | 同 C。多个放置或重放不会多计；`_support` 使用共同四格。 | [配对 ID][pairs]、[形态投影][slots]、[共同计数][tables]。物理身份及独立性依赖输入合约；不同 ID 的同序列不能据此判为重复。 |
| 共同独立校准可见量 | 通过（旧接口） | 读取同一证书及上下文、适用域摘要、有效起点和交互界，一样检查适用性。私有相位、条件、实际选中率、私有率清单及控制字面量在参考侧。 | 同 C，额外把证书界用于条件支持度。 | [证书解析][certificate]、[共享门禁][predict]、[挂载][bindings]。#175 还允许两臂使用公开允许率网格，旧预测沙箱与入口没有该网格作为显式输入，也无边际判决用它。 |
| 统计边际判决 | 未通过（强 C 主动使用） | 结构边际约束及局部可行性实际执行。每起点行列实测边际可见，多候选时没有基于边际分布、共同校准与拒判阈值的软裁决。 | 共同路径也没有这条规则；条件化时固定实测边际。 | [分支顺序][predict]、下节手算及规则盘点。若负责人将边际统计纳入强 C，须先冻结共同规则和适用域，再重新审阅归因和门槛。 |
| 等效联合机制及开关 | 通过（已检查调用链、白名单及历史相关规则） | 已含真实双端、种子联合可行性及跨区有序来源。多解时保留全部硬合法候选，无跨起点条件联合裁决。 | 仅在共享门禁之后多做 `_support`，输出软支持或偏好，硬集保持一致。 | [开关][predict]、[联合尾概率][support]、[原型][dev]、[独立有理数参考][reference]。以此确认实现差异；对未纳入共同调用链的其他输入域不作普遍排除。 |

**实际顺序。** 历史 worker `BOOT` 只对 D 增加 `--joint`，其余代码、输入及限制相同。入口先校验参数/面板/证书形式，检查目录与分子预算；再调用共同局部判决，先处理资源未决和零硬合法候选，再生成共同关联表。唯一硬合法候选直接确定，包括统计证书适用性检查之前的硬解。多候选依次检查归格含混、少于两个有信息起点、上下文/证书摘要/独立声明或界缺失、硬集中有结构零。通过后 C 仍为 `shared_constraints_and_margins_tied`，这个原因码没有执行边际似然比较。D 按起点固定 n、r、c，用 `choose(r,t) × choose(n−r,c−t) × θ^t` 给 AX 计数 t 加权，卷积各起点 AX 之和；候选名义交叉比为 `AX·BY/(AY·BX)`。下尾在校准下界、上尾在上界取保守上界，取两尾较小者乘 2 并截为 1。采用 α=1/20 除以硬合法候选数，候选兼容区间有交、阈值数值近边界、兼容候选数为零或大于一时留作未决。名义似然只报告；避开上述条件且恰一候选兼容时才有 `statistical_preference`。历史排序 C/D、D/C、C/D，后两轮用于同臂一致性复核。 [worker][boot] · [预测器][predict] · [合同][contract]

**已有适用能力。** 检索 `helixatlas_sphere`、沙箱白名单、#163 独立参考及 #169/#172；核对其他已有似然方法的输入和输出。#163 的两个边际解是逐 mate 槽位/覆盖可行性，已共同执行。#169 的精确尾部比较与 #172 的独立参考用于验证 D，评分器不是 C 的可见决策路径。仓库中 [abundance_factor_graph / multinomial_factor_graph][factor] 处理丰度先验和唯一锚计数，[residual_path][residual] 比较残余路径错误背景，[joint_equivalence][equiv] 对齐语法和 pathlet 似然，[sphere_joint_denoise][denoise] 处理变异/误差解释，[joint_path_cover][cover] 求路径覆盖与连通。已检查的规则均没有读取此 assay 的逐起点边际、相位候选和允许率再做相应拒判。它们未接入共同路径；可复用数学组件也需要新建该域的规则及阈值。没有找到可原样接入的 H2 边际统计判决，或与 D 等效的共同条件联合判决。此结论针对上述入口、候选和校准域。 [独立局部参考][literal] · [固定路线图][roadmap] · [XT2 对照](../xt2-design/benchmark-plan.md#23-独立校准与判决)

### 最小例与归因

完整复算只用公开的设计参数。批 A `cross-b` 的行权重是 (2/3, 3/2)，列权重是 (1, 2/3)。依 AX、AY、BX、BY，以 1/18 为质量单位：

| 登记例 | 结构格重数 | 交互倍率 | 未归一化格质量 | 左侧 A 的概率 |
| --- | --- | --- | --- | --- |
| S+ | (2,1,1,2) | `unit=(1,1,1,1)` | (24,8,27,36) | (24+8)/95 = **32/95** |
| S− | (1,2,2,1) | `down=(2/3,1,1,1)` | (8,16,54,18) | (8+16)/96 = **1/4** |

同一结构边际 (3,3) 在这两个登记条件下给出不同的单侧抽样边际，差为 33/380。仅给一次左侧 A，两个指定分布的似然比已为 128/95。n 次独立抽取的左计数可用二项分布描述，有限样本仍有重叠。这个对照使用确切登记率作设计反例，不能把该例的私有选中率或 S 标签作为 C/D 的输入。若在全部允许率下判决，须核对各候选边际可实现域及拒判规则；如在窄网格取两行两列等权且 `unit`，两个 x 仍给同一左边际 1/2。若负责人采用固定起点权重，也须明确哪些设计信息可公开，防止按相位关联的生成条件判断隐藏标签。同一物理对的左右边际不可直接相乘视为独立证据。 [H2 权重与条件][draft] · [冻结交互表][rate-contract] · [精确乘法][rates]

另有两个边界。计数表 (2,1,1,2) 与 (1,2,2,1) 有相同行列边际，AX 不同，说明给定边际后仍可能有联合信息；单起点小表未达到 D 判决门槛。B 条件中，x=1 乘 (4,1,1,4) 得 (4,2,2,4)，为 x=2 的两倍，再乘同样行列权重并归一化，整表乃至边际同值，两臂都应未决。这里窄界 3/2 对名义交叉比 4 与 1/4 的区间可分，宽界 16 时区间重叠。硬解 G 归共同配对，E/B 的来源等价、L 的低支持应保留为单列对照。 [协议][draft] · [历史独立评分][ledger172]

**对正式方案的影响。** 现有 #172 的 S 正确净增 11/12 属于历史消融；H2 尚无对强 C 的增益证据。建议负责人明确允许的边际证据及可适用规则，在两个臂中先运行同一局部/边际规则，再让 D 仅判共同未决。可评估按允许率剖分的单侧精确检验或以多起点边际为输入的校准拒判，这些是待审新方法。若共同收录等效联合规则，现有开关无法识别增量，应调整研究对照。若保留当前 C，效应名称应限于相对硬判决的增量。强 C 一旦改变，需重审匹配零误判、下界 >0.20（60 族时至少 62/120 S 净增）、每批点估计 ≥0.20、D 拒判界及 0.75 规划效应带来的样本与功效；不能从 11/12 平移这些指标。点云嵌入未纳入本次审查。 [样本及门槛][draft] · [历史评分][ledger172]

## B. 执行条件预检

### 历史覆盖与留出

| 检查对象 | 状态 | 版本化证据 / 已核对内容 | 适用范围与阻塞 |
| --- | --- | --- | --- |
| #163 正式及回归 | 证据不足 | `961085398bef988b1d16338febf881133368a8d7`；`registered-public-small-batch` 正式公开记录 3 族，freeze SHA 起始 `e0d7f924`；`development-probe-v1` 的公开测试域。 [#163 报告](../m1-4-small-batch-results.md) · [回归](../../tests/test_m1_4_small_batch.py) | 应对三语法、尝试 01–20，逐项对实际接纳、已登记备选及已用控制。公开记录没有按结构原档与签收清单。 |
| #169 公开开发 | 证据不足 | `8ec28b8517206a2a7e6d2f20bd789ab43e22f82a`，`issue-169-public-development-v1`，公开脚本实际使用单岛母结构和公开确定率夹具。 [开发入口][dev] | 旧三语法各尝试 01–20 的留出覆盖仍需形成子清单，实际用过的目标和控制按来源去重后签收。 |
| #172 公共回归 | 证据不足 | `71dba61980e43241e5d705b98ff9b9e01e3f5d0f`，公开 `issue-172/development/regression-v1` 的三语法×重复 1/2，`target/<replicate>`、`control/<replicate>/<index>`。 [生成][gen] · [回归][reg] | 单测验证组件；目标、控制、尝试出处及备选的 H2 子清单及签收缺失。 |
| #172 原冻结、重冻结、正式记录 | 证据不足 | 原冻结 `48e2e69a677f3084ca6c88cd7014af67b9016624` 的 `f9603e3d…`；重冻/正式 `d4851c2dccfd5d1f4e591c71ab3c22d8f711f985` 的 `490ec7a1…`，同域 `issue-172/169-g0-v1`，原冻与重冻各 6 族、12 控制、30 证书。公开比较锚定 121 匿名、30 校准、291 私有文件逐字节同值；同结构回填谱系，不重复计为独立。正式封存摘要见 `91ea6bba…`。 [原冻审计][first172] · [重冻审计][refreeze172] · [预测索引][pred172] · [评分索引][score172] | 公共索引给提交、数量和摘要。原档逐标识核对及独立历史签收所需受控材料，本轮没有授权路径或交付。没有尝试访问。 |
| 其他 #172 / H2 已用开发来源 | 证据不足 | 历史 schema 的 `further-issue-172-development-and-h2-fixtures` 锚点仍空。#176 只使用既有公开测试域和无目标 sentinel。 [历史来源清单规格][json] | 保管员须覆盖截至执行提交的其他实际目标、控制和备选域，或取得独立签收的零项声明。 |
| 区块 / 几何 / 谱系三键 | 未通过（现成实现） | 旧 `historical_blocks` 扫三域，七完整区块分别取正向和反向互补较小值的 SHA-256。旧当批几何使用带网格名等字段的 `object_digest(geometry)`，未做定向规范化；无签收谱系总账。 [生成器][gen] · [H2 排重契约][draft] | H2 要保留重复 occurrence 坐标，以全长、分叉及内部段、重复、起点定义形状。反向坐标对映射为 `(ℓ−150−b, ℓ−150−a)`，区间为 `[ℓ−e,ℓ−s)`，倒转内部段后排序；以正反紧凑 JSON 较小值做哈希。镜像、改名、重抽样、深度变体需同一来源族 ID。先历史排重、两批目标相互排重，再选控制并与全域核对区块/谱系，保留与自有目标等几何，控制首次碰撞停。旧生成重试碰撞且按族交织控制与抽样。 |
| 排重清单可核验及签收 | 证据不足 | 配置所有来源子清单摘要、总摘要、独立回执均为 `null`。旧 [freeze][freeze-admission]、[seal][seal-admission] 签收锚定 #172 自己的主题。 [H2 JSON][json] | 前置需要按域/用途、语法、重复、尝试、角色、来源族登记；记短缺或拒绝、文件出处及摘要，按固定字段排序做 UTF-8 紧凑 JSON SHA-256。授权至少涵盖 #163 冻结/生成/目标与已用控制；#172 各原冻/重冻/正式的冻结、生成、匿名元数据、案例结构及控制几何和结构，正式批另含封存及原生准入。绑定逐来源覆盖、子清单和总清单的原生签收缺失，正式历史准入阻塞。 |

### 生成、校准、隔离及资源前置

| 检查对象 | 状态 | 版本化证据 / 可复用能力 | 适用范围与必要适配 |
| --- | --- | --- | --- |
| 双批生成机制 | 未通过（现成实现） | #175 规定 A 延用 #163 均匀独立字母，B 使用每段循环等组成后独立洗牌，仍保留几何/重复构造；A/B 按不同留出权重，S− 的交互次序相反，n=24/27/30。可复用 CounterSHA256、FR 网格、字面量及 E/G。 [设计][draft] · [母结构入口][generator] · [旧生成][gen] | 旧入口单批合同、固定 S 深度、无 B 目标字母机制和 L。需新装配按确认 ID 预承诺双方种子，目标、控制、抽样流与匿名密钥分域，且同族 S+/B 有意共享 reads。独立机制的实现、承诺、排重及签收无本轮运行证据。 |
| 控制分离及独立性 | 证据不足（H2） | 历史独立率核验按 3^4×3=243、3^4×5=405 行枚举，按确定率求交互界。公开 #172 审计两套等几何、七键互异控制、逐起点双覆盖。单测使用独立开发域复核同类组件。 [率审计][audit-rates] · [控制审计][audit-controls] · [历史审计][refreeze172] | H2 需要两批 120 套控制，目标及控制同族可相关，批与族须满足预定分离；校准只使用几何和控制，不以目标拟合。在生成任何目标抽样前，先全批目标排重与双批控制排重，取得隔离及来源签收。 |
| 证书契约与适用域 | 通过（旧契约静态）；H2 证据不足 | 旧证书 v1 验 schema、来源/校准及 scope SHA-256、独立声明和起点界。scope 绑定 k、mate 长、段/分支长度、网格、上下文及配对约束集合；独立审计核验控制字面量、率表摘要和 `issue-172-rates/{context}`，确定率窄 3/2、宽 16。 [预测入口][certificate] · [独立证书审计][audit-controls] | 证书声明和来源摘要不能由预测端单独证明独立；等几何不等于真实文库可迁移。需 H2 版本化上下文、两批控制凭证、共同允许率发布与验证。几何键、谱系和证书 scope 是三个不同对象。 |
| 预测/评分隔离、只读挂载 | 通过（旧预测沙箱探针和静态白名单）；H2 证据不足 | 预测与评分分别打包代码。预测只绑定 5 个匿名/证书文件；评分额外只读绑定本例来源、控制及确定率、已封存首轮预测。Bubblewrap 清环境、隔离命名空间、禁 fork/线程、只读输入和运行时，scratch 临时。实测原 probe 在只挂 sentinel 的预测沙箱读成功、创建文件以 EROFS 失败、隐藏宿主和私有路径、禁止 fork。 [监督][supervision] · [本轮数据][measure] · [旧评分路径][score-worker] | 未运行 H2 打包或评分沙箱。调度器有受控数据访问权限，隔离边界是预测工作器；后续还须在正式宿主角色及执行版本核对分别装配的白名单、评分准入和读写路径。 |
| 独立签收、一次领取和封存 | 未通过（双批） | #172 以 `(freeze_sha,stage)` 在 Git common-dir 原子 mkdir 并同步，按阶段/时间/摘要/审查引用核验单批收据。公开冻结与封存收据可查；身份与原生审核在 Antumi 核验。 [读取/领取][claim] · [签收格式][receipt] · [历史 freeze][freeze-admission] · [历史 seal][seal-admission] | 现有收据格式、摘要和复测可复用。H2 需原子持久登记 `(confirmation_id,stage)`、锁双批 360 席位和同一版本、两份冻结签收后预测、两批均完整复测并有两份封存签收才准评分。替换材料摘要不得再次领取。需可独立验签的只读入口，止态无开封权。 |
| cgroup v2 整树、单核、禁 swap | 通过（本机受限预检服务）；H2 证据不足 | 普通会话 scope 参数为不限，历史直接子组创建遭权限拒绝。实际通过用户委派服务设 CPU 0 与一 CPU 配额、内存 1 GiB、swap=0、OOM 组，服务通过 `memory.peak` 计整个树、历史子叶计 worker，所有触限计数为 0。 [历史宿主探针][cg172] · [监督][supervision] · [实测][measure] | 可复用委派、附着后 exec、原始回执及整树 kill。未施加故意 OOM/触限测试。#172 监督主要按 worker 和预测/评分阶段表计，worker 旧触内存限只检查 OOM 系列；正式 H2 需统一阶段/批次/总账、持久预占、max 事件或峰值触限、所有后续作业停和可验证收尾。 |
| 正式参考、止态与账本 | 未通过（现成实现） | 复用独立字面量放置、重放和有理数支持度，以及公开摘要。旧评分固定 #172 30 例、S/B 49 分子，可能出 `misjudgment` 且 `failures=[]`；旧调度依据失败列表且对预测 wall-budget 停止有专门分支。 [独立参考][reference] · [裁决][scoring] · [评分调度][score-worker] · [执行规格][execution] | H2 须支持 61 枚上限、L、按两批深度/率独证、首个已证实误判或硬误排持久化即止。区分未核验、已证实错断言与参考验证失败。创建全 360 行及两批门禁，部分完成维护原分母，不发布主效应、区间或零风险的正式结论。 |

### 资源账本与复现

| 类型 | 阶段与口径 | 墙钟 | 峰值及限制 |
| --- | --- | --- | --- |
| 本轮实测 | systemd 控制器从启动到等待完成。两项串行，包含无目标运行时/代码打包、环境同步、临时目录清理、回执和单测 | **40.61 s**，其中服务 40.576 s，累计 CPU 37.694 s；此前一次参数语法拒绝未启动服务（舍入 0.00 s） | 服务 `memory.peak=559304704 B`（533.4 MiB），含子叶和页缓存；`memory.max=1073741824`、`memory.swap.max=0`、`cpu.max=100000 100000`、CPU 0；无 max/OOM |
| 本轮实测（包含于上一行） | 无目标探针全段和旧 worker 子叶；其后指定单测 | 探针阶段 4.232 s，子叶回执 0.081003 s；单测阶段 36.295 s，unittest 自报 26.323 s | 子叶 9,256,960 B，阶段后的整树峰值已为 559,304,704 B；整树峰值是累计高水位，不拆分到单测；642 项、640 通过、2 跳过（缺 V21z FASTA、显式 #163 Linux 隔离） |
| 同轮静态与交付 | 基线/源码、公开索引、报告装配、Git/Antumi 控制面 | 静态操作采用外部会话墙钟包络作为保守上界，运行段不另叠加。宿主 cgroup 发现前及交付控制面的全树峰值未计量 | 无额外机器实验。受限服务实测不代表整个交付宿主的内存 |
| 历史 | #172 180 个预测（60×3）及 30 个独立评分 | 197.412698944 + 9.442732660 = **206.855431604 s**，三个历史探针共 0.206229147 s 在账外 | 预测最多 1.212585778 s / 88,723,456 B 每 worker；评分最多 0.396935 s / 25,309,184 B 每 worker；非阶段峰值 |
| 推算 | H2 原草案 2160 预测、360 评分，相同账目因子 12 | 预测 2368.952387328 s，评分 113.312791920 s，合计 **2482.265179248 s** | 只作同口径工作量参照；S/B 每例 49 增至 61 枚，上线机器、阶段开销、冷启动和分层尾部均未证 |
| 未测 | 授权原档获取及历史排重/签收、H2 正式材料化与运行时装配、控制生成与独立校准及输入复核、双批准入/领取/封存含哈希/落盘、正式预测/评分及中途恢复、全账本导出、独立签收机器开销、报告渲染及收尾 | 无共同完整计量 | 保留预算不确定性，不能用探针或单测代替 |

历史索引和正式阶段起止口径见 [预测索引][pred172]、[评分索引][score172] 和 [#175 执行说明][execution]。原提案每批 5400 s，总计 10800 s，相当于 9360 s 作业上限及 1440 s 阶段余量。4 s 预测和 2 s 评分约为历史最慢 3.30 倍和 5.04 倍。总提案比历史平移多 8317.734821 s，仍须审计材料化、历史、独立控制、双批和报告等未测阶段是否落入各自额度。建议先由负责人核定强 C，再核定各阶段可计量的全流程开销与余量；这次预检未启用该提案。

首次运行前采用同一累计预算，限 900 s 串行机器墙钟，运行段内按单调钟、控制器端到端计一次；静态发现与交付按会话从移交时间 10:35:55 UTC 起的外层墙钟包络保守计入，最终结束时间见交付回执。受限服务检查窗为 240 s，总服务窗 300 s，保留 60 s 用于终止与回执，另给终端控制器启动/关闭最多 15 s；窗及余量均在累计预算内。核验 1 CPU、1 GiB、零 swap、`cgroup.kill` 与可读 `memory.peak` 后才启动公开检查。监测累计 `memory.events`，峰值到上限或 max/OOM 事件或墙钟触限即停止启动，杀进程组并由 systemd 收掉控制组，保留已落盘回执；计量门禁失败仅做静态检查。独立静态审查也不运行目标或额外探针。包络仅给静态和交付的累计时间保守上界，不能为普通 scope 提供内存限额回执。

从交付提交、仓库根目录复现 [本轮公开检查][runner]，需 Linux 用户 systemd 支持 `Delegate=memory`、cgroup v2 CPU/memory 控制、Bubblewrap 和锁文件环境。CPU 0 换成宿主允许的单一 CPU。先确认当前批准的剩余预算仍容纳整段与收尾，保留 stdout、stderr 及 service 状态。

```sh
export XDG_RUNTIME_DIR="/run/user/$(id -u)"
export DBUS_SESSION_BUS_ADDRESS="unix:path=$XDG_RUNTIME_DIR/bus"
timeout --kill-after=5s 310s systemd-run --user --wait --pipe --collect \
  -p Delegate=memory -p CPUQuota=100% -p CPUAffinity=0 \
  -p MemoryMax=1G -p MemorySwapMax=0 -p OOMPolicy=kill \
  -p RuntimeMaxSec=300s -p TimeoutStopSec=5s -p KillMode=control-group \
  --working-directory="$PWD" --setenv=PYTHONDONTWRITEBYTECODE=1 \
  --setenv=HELIXATLAS_163_ISOLATION_TEST=0 \
  /usr/bin/python3 docs/m1-4-joint-panel/check-h2-preflight.py
```

命令内串行运行 `"$HOME/.local/bin/uv" run --frozen python -m unittest discover -s tests -v`。实测后仅加固复现脚本的失败路径，让探针失败时跳过单测并处理进程退出竞态，成功路径已实测，新失败分支静态核对。复现 A 的手算可直接使用上表和率规格，B 静态核验从固定提交查看协议、执行说明、历史 JSON 索引以及对应源码行，命令不需要受控原档。 [本轮公开计量回执][measure]

### 正式冻结前待决

1. PI 核定 C 的共享边际证据及规则、D 增量的归因范围、零误判匹配点和样本/效应/拒判门槛。用同一共同规则核定两个臂，留档审查。若当前开关不足以支持目标归因，先修订待冻结版本。
2. 材料保管及独立审查落实历史来源完整性、谱系和受控摘要，取得逐来源及总清单签收；核定 A/B 不同生成机制、分域和校准控制。缺项时保留证据不足。
3. PI 与执行负责人核定新装配、隔离身份、双批一次领取和首触限账本、同一正式宿主及全流程预算。预算和采样由另案批准，提交 #176 仅作为预检证据。

[base]: https://github.com/bioinfo-truth/helixatlas/commit/2346dbf9f01cb0a2f2e99cdd4a9c0126620aecd3
[panel172]: https://github.com/bioinfo-truth/helixatlas/commit/71dba61980e43241e5d705b98ff9b9e01e3f5d0f
[roadmap]: https://github.com/bioinfo-truth/helixatlas/blob/bba39396eb675c26e1e582c6b6cbd7a3d16c48e2/ROADMAP.md
[draft]: h2-confirmation.md
[json]: h2-confirmation.json
[execution]: h2-execution.md
[contract]: contract.md
[dev]: ../../scripts/m1_4_joint_development.py
[reg]: ../../tests/test_m1_4_joint_panel.py
[boot]: ../../scripts/m1_4_joint_panel/supervision.py#L30
[bindings]: ../../scripts/m1_4_joint_panel/__main__.py#L111
[catalog]: ../../helixatlas_sphere/local_path_shape.py#L29
[slots]: ../../helixatlas_sphere/local_path_shape.py#L93
[base-local]: ../../helixatlas_sphere/local_path_shape.py#L161
[local-input]: ../../helixatlas_sphere/local_path_shape.py#L279
[local-result]: ../../helixatlas_sphere/local_path_shape.py#L342
[geometry]: ../../helixatlas_sphere/repeat_loop.py#L91
[seed]: ../../helixatlas_sphere/repeat_loop.py#L145
[pairs]: ../../helixatlas_sphere/replay.py#L23
[certificate]: ../../helixatlas_sphere/cross_region_joint.py#L28
[tables]: ../../helixatlas_sphere/cross_region_joint.py#L95
[support]: ../../helixatlas_sphere/cross_region_joint.py#L68
[predict]: ../../helixatlas_sphere/cross_region_joint.py#L168
[reference]: ../../scripts/m1_4_small_batch/joint_reference.py
[literal]: ../../scripts/m1_4_small_batch/reference.py#L160
[factor]: ../../helixatlas_path/factor_graph.py
[residual]: ../../helixatlas_path/residual_path.py#L147
[equiv]: ../../helixatlas_path/joint_equivalence.py#L642
[denoise]: ../../helixatlas_path/sphere_joint_denoise.py#L160
[cover]: ../../helixatlas_path/joint_path_cover.py#L296
[gen]: ../../scripts/m1_4_joint_panel/generation.py
[generator]: ../../scripts/m1_4_small_batch/generation.py#L139
[rates]: ../../scripts/m1_4_joint_panel/rates.py#L11
[rate-contract]: ../../scripts/m1_4_joint_panel/contract.json
[scoring]: ../../scripts/m1_4_joint_panel/scoring.py#L188
[audit-rates]: ../../scripts/m1_4_joint_panel/audit.py#L15
[audit-controls]: ../../scripts/m1_4_joint_panel/audit.py#L127
[supervision]: ../../scripts/m1_4_joint_panel/supervision.py#L86
[claim]: ../../scripts/m1_4_joint_panel/__main__.py#L52
[score-worker]: ../../scripts/m1_4_joint_panel/__main__.py#L312
[receipt]: ../../scripts/m1_4_small_batch/protocol.py#L98
[cg172]: cgroup-preflight.txt
[freeze-admission]: formal-evidence/freeze_receipt.json
[seal-admission]: formal-evidence/seal_receipt.json
[first172]: development-evidence/input-audit.json
[refreeze172]: development-evidence/refreeze-input-audit.json
[pred172]: formal-evidence/prediction-seal-index.json
[score172]: formal-evidence/score-index.json
[ledger172]: formal-evidence/score-ledger.json
[measure]: h2-preflight-176-resources.json
[runner]: check-h2-preflight.py
