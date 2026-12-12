# HelixAtlas 会话引导

_用于新会话快速恢复最低限度的共同语境_

---

## 📋 首先记住

HelixAtlas 不是单一算法。历史文档包含至少四条相互关联但不能混同的线：

1. 从 alignment-free read embedding 出发的早期探索
2. 已通过受控发布门槛的 HDE04/HDE06 neighborhood caller
3. 从 V20R 开始的无损 sphere-flow 和 V21 局部路径研究
4. 生产包络 F-ladder（真实宏基因组组装→命名→丰度，E/P/F 系列；截至 F30 为 revealed development）

当前发布基线仍是 `strain-caller-v1.0.0`。V21y 没有替代它；F-ladder 也未完成独立资格验证。

## 📚 工作性项目模型

项目所有者确认的核心目标是：

> 将 reads 以有方向 paths 投射到隐式 k-mer sphere，在稀疏 observed flow 上用 fragment skeleton 定义局部、可延展的计算问题，并结合 paired linkage、insert size、flow density、copy number 等约束，以奥卡姆原则求解能够解释 observations 的最少 genome hypothesis combinations。

无法被 short reads 区分的组合保留为等价类；系统不要求先完成全基因组 assembly，也不要求总有跨两个 blocks 的直接 linkage。

## 📚 关键区分

| 不应混同 | 区别 |
| --- | --- |
| `read` 与 `fragment` | paired-end fragment 通常产生 R1 和 R2 两条 reads |
| point embedding 与 path-valued embedding | 原始设想将 read 映射为点；k-mer sphere 将 read 表示为有方向 walk |
| fragment skeleton 与全局聚合图 | skeleton 是单个 paired fragment 定义的局部问题边界，不是全部 reads 的扁平 union |
| k-mer identity 与基因组坐标 | 相同 k-mer 可出现在多个位置 |
| template path 与 genome identity | 局部分支先证明不同 sequence paths；genome 与多 copy 解释需结合 sphere flow |
| identity 与 presence | 路径“是什么”和样本中“是否存在”是不同问题 |
| observable 与 recoverable | 未被 reads 观察到的真值边不能由推断凭空恢复 |
| development pass 与 qualification | 已揭示开发数据上的机制通过不能视作独立资格 |
| abstain 与 negative | `abstain` 表示不允许作科学解释，不是阴性 |

## 📋 当前状态

- 2026-12-01，[真实文库映射数目验证](../fragment-map-count-findings.md)在已揭盲 ERR14788630 比较全部 255 种相位组合。预设三至五幅均证实 6/62 个目标，八幅为 5/62，seed 外 44 个目标各组合均为 0。补充试验中原严格规则与五幅在同一对物理放置上取交集，原 3 个确证全保留，有反证的报出由 7 减到 1。该配置尚待独立库验证。[验收数据](../../results/fragment_map_count_630.json)

- 2026-12-01，[检索阶段有向轨迹验证](../fragment-retrieval-cloud-findings.md)在已揭盲 ERR14788630 的 195 窗中完成 176 个条件检索，原 13 个稀疏窗口全部可计算。62 个目标中 37 个入候选，8 个有足够正确双端起点；加双侧见证后证实 3 个，仍有 7 个有来源反证、6 个来源未解。严格规则在 seed 外的 44 个校准位点中证实 0 个，未取得生产来源或延展资格。[验收记录](../../results/fragment_retrieval_cloud_630.json)

- 2026-12-01，[有向局部点云进入路径搜索](../fragment-shape-search-findings.md)在 ERR14788594 原 392 窗、200 对联结上将局部墙钟从历史 21:05、同期 22:25 降至 12:01，全部科学记录一致。独立库 ERR14788630 的 195 窗、3 对联结从 166.10 秒降至 146.72 秒，两版均漏报参考可调查的 62 个稀疏位点。174 窗在局部核验前已达到整库检索的序列组上限。[验收数据](../../results/fragment_shape_search_594.json)

- 2026-12-01，单个匿名 seed 在 763 万个双端投影组中自动找回示例的交汇及三个出口。两条路线的第二步共用投影边，见证分子仍有区别；第三步到达同两个远端分子。固定覆盖与分叉对照同时记录了漏接、误接和稀疏轨迹。该示例为开发样本上的计算盲测。[验证结果](../fragment-blind-projected-walks-findings.md)

- 2026-11-30，ERR14788594 已完成整库有向投影与跨 fragment 窗口复用的开发验证。两进程 M4、新版关闭共享、新版开启共享冷跑分别用时 46 分 5 秒、34 分 21 秒、33 分 27 秒。392 个窗口、200 对原联结和 104 个可核对正确 seed 联结均保持。要求接力证据能追溯至独立 seed 后，57 个已知错桥均未继续用作当地支持，95 个正确桥保留 51 个。两图投影可漏掉真实变异，来源判定仍依赖原始双端证据。整库菌株归并和独立新样本资格尚待验证。[详细结果](../fragment-shared-atlas-findings.md) · [机器可读汇总](../../results/fragment_shared_atlas_594.json)

- 2026-11-30，[生产里程碑 4 的整样本工程验收](../fragment-whole-sample-findings.md)通过。已揭盲库 ERR14788594 的两次冷启动均读取 26,675,679 对原始 reads，完整提名账、392 个局部窗口、200 对联结及报告逐项相同。111 个确定的 seed 联结中，104 个可参考核对且相对位置全部正确，7 个参考未解。4 对正确联结的窗口中，57 个作为相位桥的物理分子与参考来源位置不一致。整库工程验收与菌株相位或来源资格分别记录。[机器可读汇总](../../results/fragment_whole_sample_m4.json)

- 2026-11-29，[第 4 阶段 PE150 跨窗口整体验收](../fragment-stage4-whole-panel-findings.md)在独立文库 ERR14788594 的同一轮达到 4/4。419 对窗口中 246 对可核对，115 对正确联结，18 对自然跨成员挑战通过，可核对的确定联结无错误。原始分子消融 99 条记录通过，去重为 6 对参考位点、5 个桥接分子，其中 3 对位点有两窗互补的实例。重复区域的具体 copy 仍有歧义。此前各轮原判、全部未解及代码校验和见[机器可读结果](../../results/fragment_stage4_whole_panels.json)。

- 2026-11-29，[PE150 共享轨迹按观测分叉验证](../fragment-track-branch-findings.md)在真实开发窗自动找到 +78 的 A/G 分歧。A 方向在 +115 再分，G 方向在该处缺证，保留相容去向。整窗仍在来源证明合并时资源未解。

- 2026-11-29，[PE150 来源证明共享实验](../fragment-proof-family-findings.md)将同一放置的 86 个来源组合精确表示为 10 个判断节点。可替换的来源在更远的碱基上仍可不同。提前共享核验减少局部工作，原预算下密集整窗仍未解。

- 2026-11-29，[PE150 双端来源证明验证](../fragment-proof-join-findings.md)在高密度开发窗完整复现旧版第 4 层分子证明。原预算下两次局部求解分别推进到第 8、5 层，整窗仍为资源未解。

- 2026-11-29，[PE150 相容双端放置实验](../fragment-paired-domains-findings.md)逐项复现密集窗口的 201,812 和 191,867 个相容放置。原预算下已越过放置组合步骤，两次局部求解均在第 4 层合并双端来源证明时未解。

- 2026-11-29，[PE150 共享延展实验](../fragment-shared-extension-findings.md)在已揭盲的高密度窗口保留完整候选集合，稀疏分支与连锁对照通过。原预算下整窗仍在双端放置组合处未解，实验选项默认关闭。

- 2026-11-28，[第 4 阶段跨窗口研究](../fragment-stage4-findings.md)完成三个机制里程碑。冻结算法在同一独立文库 ERR14788593 的两个不重叠面板分别得到真实相位消融与自然远端未接。250 对窗口中 119 对可评分，88 对正确联结、11 对远端未接、20 对近端未解。两轮各 3/4，原开发位点对的特定接法未复现。高密度真实窗口仍存在重复传播导致的资源未解。

- 2026-11-28，[第 3 阶段真实 PE150 局部推断独立验收](../fragment-stage3-crossing-findings.md)通过。三个预定新切片批次分别通过九项门槛。范围是 fragment 定义的局部放置、备选和分支，跨窗口 genome/copy 仍待验证。

- 核心开发方向（2026-10-14）：回到 fragment 定义的局部问题与等价类。新的 [内部邻域机制](../fragment-neighborhood-design.md) 区分 sphere 潜在邻居和实测关系，支持部分 k-mer 锚点招募、内部 occurrence 与整分子联合关系意见；仍为有界的条件机制，seed origin、copy/genome 和 bridge 保持未解，递归邻域招募与最少 genome solver 尚未完成。
- V19：受控发布包已通过发布门槛；本页不主张已经完成实际部署
- V20R：无损、定向、可重建的观测表示通过
- V21q：新基因组资格验证失败
- V21r：确认 narrow geometry 与 E0 admission 存在系统性交互
- V21s–V21t：建立 threshold-free 局部等价和 raw-read path cover
- V21u–V21v：加入 persistent fragment scaffold 与 phase merger
- V21w–V21x：验证 phase margin 及 misranking rescue
- V21y：修复多坐标 fragment phase 的重复计票缺陷
- V21z.2：6 个新基因组 + 正确几何 + 重新推的门仍失败 4/26——天然 carrier 内部歧义（major-only alternate events、truth 缺失、unique 非唯一）；非资格验证
- F-ladder（生产包络）：F27 把真实样本 ERR16080110 端到端跑通（500k reads → 4097 unitig，90.7% of nameable 归因）；F28 做 genome-size 归一丰度；F29 1M reads 恢复低丰度种（68→106 exact）；F30 优化 int_unitigs 2.16×。全部 revealed development，资格只覆盖 P4 包络，超线性未消除

## 🔗 新会话阅读顺序

1. [项目意图](project-intent.md)
2. [K-mer sphere](kmer-sphere.md)
3. [术语表](glossary.md)
4. 与当前任务直接相关的主题页
5. 对应 preregistration 和 findings 原文
6. 只有在实现或审计任务中才进一步核对代码

## ⚠️ 禁止的快捷推断

- 不因某个版本编号更晚就认为它取代生产 caller
- 不因 mechanism fixture 全部通过就声称生物学泛化
- 不把同一 fragment 的多个 placements 当作独立证据
- 不把 fragment skeleton 误解为所有 reads 合并后的全局图
- 不因两个 blocks 缺少直接 linkage 就假定它们来自不同 genomes
- 不要求 short reads 总能给出跨 blocks 的物理相位
- 不把局部 Top-K 第一名直接解释成存在调用
- 不从模拟 technical seeds 推导独立生物重复数
- 不以 README 的简述覆盖 findings 的失败边界
