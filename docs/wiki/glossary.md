# HelixAtlas 术语表

_统一词汇；核心 sphere 与 inference 语义已于 2026-08-21 校准_

---

## 📋 基础观测术语

| 术语 | 工作定义 | 边界 |
| --- | --- | --- |
| `sample` / library | 一次待分析的测序输入及其运行元数据 | 不等同于独立生物学单位 |
| `fragment` | 一个 paired-end DNA fragment，是 R1/R2 的共同物理来源 | 多个坐标解释仍是同一个 fragment |
| `read` | fragment 一端产生的有方向序列观测 | R1 和 R2 是两条 reads |
| `molecule_id` / `pair_id` | 在实现和模拟中标识一个 fragment 的 ID | “molecule”应在自然语言中优先写作 fragment |
| read point embedding | 将整条 read 映射为空间单点，并让 overlap 严格对应距离的原始设想 | 尚未由现有实验实现或验证 |
| k-mer | 长度为 `k` 的序列状态 | k-mer identity 本身不包含基因组坐标 |
| k-mer sphere | 用隐式 k-mer 状态和合法 shifts 预定义 sequence path space，并用 observed walks 表达 read manifold 的 path-valued embedding | 不等于完整无权重图的 shortest-path geometry |
| universal sphere | 固定 `k` 下所有理论 states 与合法 shifts | 隐式存在，不物化 `4^k` 图 |
| sphere node | 一个 k-mer 字符串节点（read 两端均正向化后取字面，节点不携带链方向标签）；一个 k-mer 与它的 reverse complement 是不同字符串、因而是不同节点（不做 reverse-complement 规范化合并）；direct repeat（相同字符串多处出现）坍缩为同一节点，inverted repeat（k-mer 与它的 reverse complement 不同字符串）不坍缩 | 早期 Unitig–Bubble 可用 `(k-1)`-mer node 约定 |
| sphere edge / shift | 相邻 k-mer 之间的一碱基有向滑动 | 不是 Hamming-distance 替换 |
| sphere walk | read 或序列对应的有序 k-mer 状态序列 | 顺序是表示的一部分 |
| observed sphere | 只包含样本实际观察到的 nodes、edges 和支持 | 不物化完整 `4^k` 图 |
| sphere manifold | 全部 observed walks 共享 pathlets 后形成的有向、分支、带密度结构 | 是 graph-like 工作对象，不要求数学上的光滑流形 |
| sphere flow | pathlet/edge 被独立 fragments 重复观察的数目及其沿 manifold 的变化 | raw k-mer occurrence 不等于独立 flow evidence |

## 📚 局部路径术语

| 术语 | 工作定义 | 边界 |
| --- | --- | --- |
| major path / band | PathLanguage 中的主导/基底路径（read 对照它测分歧） | 不必等同于完整参考菌株 |
| branch / bubble | 从共享路径分叉并在局部重汇的 alternate path structure | 单个 bubble 不证明 strain identity |
| anchor | 用于定位或聚合局部证据的序列结构 | 不同版本的 anchor 定义不同 |
| identity anchor | 经外部或 catalog challenge 后仍支持 neighborhood identity 的局部结构 | V19 使用冻结 anchor/marker 数据库 |
| marker island | anchor 内成组出现的特异 marker 区段 | 用于支持局部 identity，而非全局 assembly |
| pathlet | sphere 上连续、有方向、可解码且可被多个 reads 共享引用的路径片段 | canonical 切分粒度 = unitig 档（最大非分支路径，`unitigs()` 提取；长度由 SNP 间距决定，菌株混合物 ~340bp）；更长 contig 需「穿 bubble 合并」（对 bubble 取 consensus），不是 unitig 一档 |
| unitig | 短边图上最大非分支路径（内部节点 in-degree=out-degree=1）；即 de Bruijn 图里的最小 contig 单位 | 在菌株混合物里被每个 SNP bubble 切开（~20bp 分支 + 保守区 ~340bp）；**不等于组装 contig**（contig 还要穿过 bubble 合并） |
| pathlet connection | 两个 pathlets 之间的 sequence-compatible、directly observed 或 paired-fragment 关系 | 必须保留连接类型，不能全部压成普通 edge |
| path cover | 多个兼容 pathlets 对一个局部路径的有序覆盖 | 不应补造未观察的中间序列 |
| alternative path | PathLanguage 中的非 major 可行 walk（同一局部边界内，相对 major path） | 不等同于完整 strain haplotype；代码类名 `LocalPathAlternative` |
| candidate | 被某一阶段显式比较的路径或身份对象 | V21 后期多次尝试减少 reference candidate 依赖 |

## 📚 等价与推断术语

| 术语 | 工作定义 | 边界 |
| --- | --- | --- |
| placement | 一条 read 对局部 PathLanguage 的一个坐标解释（具体到哪个 occurrence） | 同一 read 的 placements 不是独立证据 |
| placement equivalence | 一条 read 的多个兼容坐标 alternatives | 推断可延迟选择或保留多解释 |
| path equivalence class | 当前 observations、flow 和插件约束无法区分的一组路径解释 | 表示解释空间，不是共享 topology 的同义词 |
| hypothesis equivalence class | 对当前数据给出同样解释、且具有同样最简 genome 数量的一组 genome/path combinations | 成员不必全部物化 |
| resolution block | 由 fragment skeleton 的内部、边界和冲突 observations 定义的局部求解范围 | 无直接 linkage 不等于 blocks 来自不同 genomes |
| `PathLanguage E0`（简称 E0） | paired refinement 之前的初始 PathLanguage | 各历史版本实现细节有变化，需继续校准 |
| `PathLanguage E1`（简称 E1） | 插件收缩后的 PathLanguage，预期满足 `E1 ⊆ E0` | paired evidence 不应创建 E0 外成员 |
| `H1` | 文档中用于表示具备 biological-path / presence 条件的输出状态 | 不能简单等同于 Top-K 第一名 |
| `PathLanguage` | 不可变的"可行 sphere paths 集合 + 证据约束插件"的符号化局部路径结构；推断的主状态 | 当前定义来自 V21f5f 之后的研究线；其初始/收缩阶段为 E0/E1，其成员含 major path 与 alternative path |
| opinion / plugin | 针对冻结 PathLanguage 发布 hard、soft 或 neutral 约束的证据模块 | 同一 fragment 派生的插件意见必须联合处理，避免重复计权 |
| relation | 两个局部变量之间的 sparse compatibility score | 可为 neutral，不必硬删除候选 |
| factor | 对多个变量或 alternatives 的联合兼容性意见 | V21y fragment factor 采用 max/OR 语义 |
| genome hypothesis | 能共同解释一组局部 paths、flow 和 fragment skeletons 的 genome-level 解释 | 可以包含 unresolved bridges，不要求完整 assembly |
| minimum hypothesis combination | 在 evidence/error/copy constraints 下能够解释 observations 的最少 genome hypotheses | genome 数量优先，等价组合保留为 quotient |
| residual equivalence | Top-K 或当前观测之外尚未完全展开的剩余解释集合 | 存在 residual 不等于负结果 |

## 📚 Fragment 与相位术语

| 术语 | 工作定义 | 边界 |
| --- | --- | --- |
| fragment skeleton | 单个 paired fragment 的两个 observed endpoint walks 加 symbolic unresolved bridge | 是局部计算问题边界，不是全体 reads 的聚合图 |
| endpoint lift | fragment endpoint placement 对已有 path alternative 的兼容关系 | 只能连接已有 alternatives |
| insert geometry | R1/R2 orientation 和 insert-size likelihood 对 bridge/placements 的约束 | 与 paired linkage 同源时不能当作完全独立证据 |
| phase | 同一 fragment 或多个 fragments 对跨事件组合的连接信息 | 不能重复计算 read sequence 支持 |
| disjunctive fragment factor | 一个 fragment 对多个互斥 placement-conditioned terms 的 OR 意见 | 满足多个 terms 也只计一次 fragment weight |
| quotient | 把多个等价描述视作一个证据单位的运算语义 | 当前最明确实例是 V21y 的 fragment phase quotient |
| copy number | 某个 genome path 对一个 sphere pathlet/edge 的整数重复次数 | 与 genome abundance 共同决定 expected flow |
| flow conservation | 分支前后 observed density 在误差范围内满足汇入、分出和重汇关系 | 是 likelihood 约束，不是绝对相等 |

## ⚠️ 科学与验证术语

| 术语 | 工作定义 |
| --- | --- |
| observable | 所需原始边、anchors 或 fragment 关系确实出现在观测中 |
| recoverable | 在已观察证据和冻结算法下，truth 仍属于输出集合或达到目标状态 |
| development | 可用于设计、诊断或选择的已揭示材料 |
| heldout / qualification | 在代码、参数和 gates 冻结后一次性打开的独立材料 |
| mechanism validation | 证明某个局部因果或软件语义能按预期工作 |
| production qualification | 在明确任务和运行包络内授权生产使用 |
| `abstain` | 当前输入、状态或证据不允许给出科学结论 |
| `negative` | 在受支持条件下没有达到报告证据；不排除报告下限以下的存在 |
| `non_identifiable` | 观测本身不足以区分多个解释 |

## 🔧 V22 冗余容忍语义

| 术语 | 工作定义 | 边界 |
| --- | --- | --- |
| occurrence（出现） | pathlet/k-mer 在 PathLanguage 中的一个坐标出现 | 一个 pathlet/k-mer 可有多个 occurrence；≠ copy number（flow 层） |
| read 正向化（read forward-canonicalization） | paired read 两端都投影到模板正向链：R2 物化时为 RC、walk/索引前再 RC 回正向，故 R1/R2 的字面 k-mer 均在正向 | 单一正向 PathLanguage 的前提；读链方向在该层被丢弃，可留作 read 层 strand 交叉校正 |
| occurrence index（出现索引） | 字面 k-mer → [PathLanguage 位置] 的映射；键为正向化后的字面 k-mer（read 两端都先正向化）；reverse complement 只是另一字面键，单链组装下正链若无该字面则无记录 | O(L) 建、O(L·m) 存；multiplicity / disambiguation / 分段的共同基础 |
| segment decomposition（分段分解） | 按 k-mer multiplicity 把 PathLanguage 切成最大连续区间 | 反映多重性结构，不是事件结构 |
| divergence disambiguation | 把 read walk 与 PathLanguage 的分歧窗口定性为三类：case-1 唯一坐标变体（窗口 k-mer multiplicity = 1）、case-2 placement 歧义（并非真序列分歧，multiplicity ≥ 2）、case-3 多坐标变体（multiplicity ≥ 2 且不同于所有 occurrence） | 取代旧语义里把 placement 歧义当成序列事件的混同；case-2 不进入事件集合 |
| multiplicity（多重性） | k-mer 在 PathLanguage 中的出现次数（序列层，来自 occurrence index） | 与 copy number（flow 层）区分 |
| max multiplicity（最大多重性） | PathLanguage 中单个 20-mer 在正向字面（read 经正向化）下的最大出现次数（测得） | 不是 copy number（copy number 由 sphere flow 推断）；不是全局量 |
| max event count（最大事件数） | 每 locus 的序列事件（case-1+case-3）数上界 = 受控事件数（无余量） | 不含 case-2 placement 歧义；disambiguation 后超过即失败 |
| occurrence distance（occurrence 距离） | 同一 pathlet/k-mer 的两个 occurrence 的坐标距离；阈值 = read 长（100bp），低于它时一条 read 可能同时覆盖两个 occurrence，扭曲 sphere flow | 坐标空间量；在 sphere 拓扑上不可见 |
| junction（交界） | repeat 拷贝与唯一 flank 的边界；一个拷贝有左右两条 | 是 placement 歧义得以被 insert geometry 解析的位置 |
| junction-spanning fragment（跨交界 fragment） | 一头落在拷贝内、另一头落在唯一 flank 的 paired fragment | 低深度下解析 placement + 证明拷贝存在的决定性证据 |
| copy2_rel（copy2 相对位置） | copy2 起点相对 path 起点的坐标 | 内部坐标量；与 spacer、occurrence distance 相关 |
| path revisits（路径重访） | 一条 read 的 path 在 sphere 上重访同一段的次数 = read 内部重复的局部拷贝数 | 只在 occurrence distance < read length 时出现 |
| depth × segment-length tolerance（深度×段长容差） | copy number 只在 flow ratio 与**其它每个整数**都相距 `> 2× standard deviation` 时才 commit `round(flow ratio)`（unambiguous rounding），否则 abstain（报区间） | standard deviation 随深度 × 段长衰减；短段/低深度须弃权；紧邻重复（occurrence distance < read length）系统性偏时也弃权 |
| structural formula vs safety ceiling（结构公式 vs 安全阀） | 结构公式 = 由载体结构量（max multiplicity / max event count / reads）推的界，随载体变；安全阀 = 固定上限（1s / 2GiB），不随载体变 | 分开以免把 time 误当结构界 |
| commit threshold（commit 阈值） | posterior probability mass ≥ 0.95：top mode 占后验 ≥ 95% 才 commit，否则 abstain（报等价类/区间）；全项目统一（placement / junction / copy number） | Bayes factor 与 log-likelihood ratio 退为信息项；与 unambiguous rounding（2× standard deviation）近似等价；copy 层 commit ⟺ flank exposure × Phred quality ≥ ~13 |

## 🔧 V23 带权 sphere 语义

| 术语 | 工作定义 | 边界 |
| --- | --- | --- |
| 带权 sphere 图（weighted sphere） | 一张图 `G = (V, E_s, E_l, w)`：节点 = 不同 k-mer 字面（坍缩）；短边 = 1bp 邻接；长边 = paired 110bp 跳；权 = 节点出现计数（= 圈数 = 拷贝数）。坍缩 = 加边 + 加权（不是投票） | 从 reads 建图时原始权 = coverage × 拷贝数，拷贝数须取 flow ratio（对唯一 reference） |
| 短边（short edge） | `k-mer_i → k-mer_{i+1}`：相邻 k-mer 之间的一碱基有向滑动，来自 read 的 walk | 与 sphere edge/shift 同一概念；在带权图中是 `E_s` |
| 长边（long edge） | `k-mer_i → k-mer_{i+110}`：paired fragment 两端 R1↔R2 的单条 110bp 跳；insert 210 是推论 | 单条长边不能独立给出坐标，须与唯一端 anchor 的短边链联合传播坐标 |
| 惰性 occurrence-lift（lazy occurrence-lift） | 全局保持坍缩（每个不同 k-mer 一个节点，故有圈）；只在消歧时、局部临时把圈里的 k-mer 展开成 `(k-mer, occurrence)`，用短边+长边+权把一条 read 定到某个 occurrence；用完即弃，不物化全局 occurrence 图 | 展开是瞬时的局部对象；圈的内部顺序（k-mer → unit 内 offset）来自短边链 walk，不在本原语内重建 |

## 🏷️ F5 multiplicity-aware reference sphere（带重数参考 sphere）

| 术语 | 工作定义 | 边界 |
| --- | --- | --- |
| last-wins 索引（last-wins index） | `k-mer → 单个基因组` 的注释索引；共享 k-mer 被后加入的基因组静默覆盖，只保留一个拥有者 | F3/F4 的命名损失来源；它把「共享」压成「属于最后那株」，不携带重叠信息 |
| multi-owner 索引 / reference sphere | `k-mer → 拥有者基因组元组`：一个 k-mer 记录**全部**含它的基因组，重叠被保留 | 命名（matching reference）专用结构；与菌株解析（resolution）算法正交，是 owner 架构拆分「解析 vs 命名」的落点 |
| 值基采样（value-based sampling） | 收录判据只看 k-mer 值：`encode(kmer) % stride == 0`；genome-independent，故共享 k-mer 在每个拥有者里要么都收、要么都不收 | 重数方向严格无偏；对比「按位置 stride」采样会因各基因组取不同位置而把共享 k-mer 拆成「唯一」 |
| 重叠簇（overlap cluster） | 一条 read 的 support≥0.95 拥有者集合 >1 时的输出：读落在全保守区（无唯一 k-mer），老实报「与 X,Y 重叠」而不硬贴某株 | 诚实歧义，不是错误；真源始终在集合内（下界健全） |
| overlap-aware 注释 | 用 multi-owner 索引 + 单一阈值（support = 命中 k-mer 中拥有者含 g 的比例 ≥ 0.95）给 read 命名；singleton → 精确指认，>1 → 重叠簇，空 → 未归属 | support≥0.95 与全项目 commit threshold 同源；不用严格交集（严格交集会被单个 cross-k-mer 击穿） |
| 四联体频率（tetranucleotide frequency / TNF） | 链对称的 4-mer 频率向量（`min(word, RC(word))` 坍缩，136 维），L1 归一后取欧氏距离；是 reference-free 的「基因组签名」，与测序深度无关 | composition 半边（MetaBAT2/CONCOCT）；分离**物种**，不分离近缘**菌株**（菌株须连通性）；**100bp read 上噪声大到连物种都分不干净（F7），须 contig 级（≥1–2kb）窗口**（F6 2kb 时 Segatella 分离 99%） |
| 连通性（connectivity） | 变体等位基因在**同一条分子**（read / fragment）上如何共现——「SNP A 的哪个等位与 SNP B 的哪个等位同现」把散点 SNP 连成单倍型 | coverage/composition 都到不了菌株级；相位必须有一条同分子跨两个变体，故可相位距离 ≤ read 长（短边）或 ≤ insert 长（长边） |
| 长边相位（long-edge phasing） | 用 paired-end 长边（~110bp 跳）把同一 fragment 两端连起来，使**相距超过单 read 长、但在 insert 长内**的变体可相位（`phase_haplotypes_fragments`） | 把可相位距离从 ~read 长延到 ~insert 长；**不突破 insert 长度**——更远的变体短读无法全局相位（组装给 consensus 而非单分子链） |
| 共现相位（co-occurrence phasing） | 对相邻变位点统计 2×2 等位共现，对角（同现=同单倍型）定相对相位，BFS 传播成 K=2 单倍型；reference-free | 是 connectivity 的最小实现；标签全局任意（整体翻转不影响） |
