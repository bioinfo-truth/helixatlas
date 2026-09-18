# HelixAtlas 版本与实验主线

_按概念转折整理，而不是逐文件复述_

---

## 📋 总览

_时间线展示 HelixAtlas 从 read embedding、局部分支、生产 neighborhood caller，到无损 sphere-flow 和局部等价推断的主要转折。_

```mermaid
timeline
    title HelixAtlas Conceptual Evolution
    section Early exploration
        Pilot : Ordered local sequence improves branching
        Whole genome : Global strain clouds fail
        Flow Band : Local branch evidence is coverage dependent
        Unitig Bubble : Fresh local heldout mechanism passes
    section K-mer sphere foundation
        Quick test : Fixed shift-state model validated
        V3 to V5 : Candidate assignment and phase help, identity fails
        V6 to V7 : Terminal identity rejected, neighborhood scope retained
    section Caller maturation
        V8 to V11 : Read evidence and sparse aggregation validated
        V12 to V16 : Empirical and genome holdout studies
        V17 to V19 : Envelope, blind validation, production release
    section Research layer
        V20R : Lossless oriented observations
        V21 to V21g : Path reconstruction and paired inference
        V21h to V21q : Immutable equivalence and repeated qualifications
        V21r to V21y : Threshold-free covers and phase quotients
```

## 📚 阶段一：从 embedding 到局部分支

| 文档阶段 | 主要结论 | 结果性质 |
| --- | --- | --- |
| [Pilot](../pilot-findings.md) | ordered k-mer pairs 改善局部分支表示 | 机制支持 |
| [Whole genome](../whole-genome-findings.md) | 自然局部分支存在，但全基因组随机 read cloud 不按 isolate 自动分离 | 关键负结果 |
| [Flow–Band](../flow-band-findings.md) | 局部分支高度依赖主干前后覆盖连续性 | 未通过通用 caller 门槛 |
| [Linkage diffusion](../linkage-diffusion-findings.md) | read overlap 和 mate linkage 可改善局部几何 | 机制研究 |
| [Unitig–Bubble v2](../unitig-bubble-v2-findings.md) | 已分配到局部窗口的 branch/rejoin 检测通过 fresh heldout | 局部机制通过 |

这一阶段建立了后来持续保留的约束：conserved reads 不必归属于某个菌株，strain evidence 应来自重复出现的局部分支结构。

## 📚 阶段二：k-mer sphere 与身份边界

| 版本 | 主要转折 |
| --- | --- |
| Quick test | universal shift graph 是有效状态模型，但完整无权重图不是生物距离 |
| V3 | whole-genome candidate frontend 能保留 branch，但 major-only 假 bubble 过多 |
| V4 | 两侧 fragment linkage 仍不足以证明 strain identity |
| V5 | multi-event fragment phase 是真实信息，但 local haplotype presence 与 strain identity 必须分开 |
| V6/V6b | terminal-strain identity scope 在 catalog 扩展后不稳定 |
| V7 | 更宽的 neighborhood edge 成为可支持身份范围 |

## 📚 阶段三：neighborhood caller 到 V19

| 版本范围 | 主要进展 |
| --- | --- |
| V8/V8b | 将 neighborhood-labelled read evidence 跨多个 anchors 稀疏聚合 |
| V9–V11 | materialized FASTQ、独立字符串 oracle、全深度 breadth 验证 |
| V12–V13 | empirical FASTQ、metadata availability 和公共数据边界 |
| V14–V15 | genome-holdout 与 materialized paired FASTQ transport |
| V16 | flank continuity 有机制价值，但无独立自然基因组增益 |
| V17 | 冻结支持运行包络 |
| V18 | concealed-truth blind validation 通过 |
| V19 | `strain-caller-v1.0.0` 通过发布门槛 |

V19 的身份单位是冻结的 HDE04/HDE06 neighborhoods，不是任意 terminal strain，也不是通用分类器。

## 📚 阶段四：V20R 无损观测层

[V20R](../kmer-sphere-v20r-sphere-flow-findings.md) 将研究线的基础重新定义为 read-preserving observation layer：

- 每个 FASTQ occurrence 可逆保存
- sequence 可表示为 oriented k-mer walk
- sparse flow 是派生索引
- quality、order、duplicate 和 mate identity 不被聚合销毁
- validated claim 是 representation fidelity，不是 assembly 或 caller accuracy

## 📚 阶段五：V21 路径与等价推断

V21 的子版本很多，第一版 Wiki 按问题分组：

| 问题组 | 代表版本 | 文档结论 |
| --- | --- | --- |
| 基础 reconstruction | V21–V21f | 初始 heldout 失败；repeat、quality、pair geometry 和 joint scoring 逐步改进 |
| 长路径与 candidate fairness | V21f2–V21f4i | 确认真值生成与 ranking/null calibration 是不同问题 |
| candidate-free path pursuit | V21f4j–V21f6i | 发展 residual path、path classes、plugins 和 bounded witness 机制 |
| 第一次独立资格 | V21g | 失败 2/21 gates；V19 保持生产基线 |
| immutable equivalence | V21h–V21j5 | paired evidence 后置，插件对同一冻结 path language 发布意见；计算共享得到改进 |
| 第二次独立资格 | V21k | 19/26 gates 通过但仍属失败资格 |
| error/path joint inference | V21l–V21p | targeted mechanism 通过，full integration 曾失败，observed covers 修复 development behavior |
| 第三次独立资格 | V21q | 失败 3/44 gates，主要边界是 narrow E0 observability 和 repeat coordinates |
| observability 诊断 | V21r | narrow E0 58.6%，wide 78.2%；factor admission 是主要差异来源 |
| threshold-free local carrier | V21s–V21t | local oracle 与 raw-read multi-read cover 通过 development engineering gates |
| persistent fragment phase | V21u–V21x | scaffold、phase margin 和 misranking rescue 机制通过 |
| multi-coordinate quotient | V21y | 修复同一 fragment 多坐标 terms 的 additive double counting |

## 📚 阶段六：生产包络 F-ladder（真实宏基因组组装 → 命名 → 丰度）

与 V21 研究线并行、以真实宏基因组为对象的第二条生产工作线。E/P 系列先做校准与双基因组盲测包络，F 系列随后推进真实样本端到端：

| 版本 | 主要结论 |
| --- | --- |
| E1–E8 | 无偏 full-run reads 实测校准；`ε_base ≈ 0.6–1.0%`，`p_geo` 几何假设不成立、以实测 p 为准 |
| P1–P4 | 材质 / factor graph / 端到端 / 盲测双基因组包络（当前资格唯一覆盖范围） |
| F1–F16 | 无偏 reads、mock、reference sphere、int-keyed sphere、k scan、unitig dedup（canonical-read collapse 修正） |
| F17–F21 | 组成、gut 命名库（修正 F17 E. coli 偏倚）、O(L) 查询缩放、46 基因组种级命名、trustworthy naming |
| F22–F26 | 阈值扫描（阈值不是杠杆；81% mock unitig 是低覆盖伪影）、300/3331 UHGG v2 面板、sharded 精确索引、高覆盖 mock 重组装 + TPR 校准、阈值 knowability |
| F27 | 真实样本 ERR16080110 端到端跑通（F3 验收）：500k reads → 4097 unitig，90.7% of nameable 归因 |
| F28–F30 | genome-size 归一化丰度；1M reads 恢复低丰度种（68→106 exact）并纠正 B. fragilis 低估；int_unitigs degrees 阶段优化 2.16× |

截至 F30，整条线仍是 revealed development；`int_unitigs` 超线性（错误 k-mer 在 `min_support=2` 下二次增长）未消除。

## ⚠️ 历史阅读原则

- “通过”只对应当时冻结的 gates 和 claim
- development failure 后的新版本不能回写旧结果
- heldout panel 一旦揭示即成为 consumed material
- amendment 应与原 freeze 一起阅读
- 合并 findings 可能承接多个 preregistration，文件不是严格一一对应
