# HelixAtlas 项目意图

_结合历史文档与 2026-08-21 项目所有者校准的工作性定义_

2026-12-08 补充阅读：[算法基本设想](algorithm-concept.md)汇总当前形态引导的多约束联合推断；[研究路线图](../../ROADMAP.md)给出验证顺序与验收条件。以下历史意图和证据边界继续保留。

---

## 🎯 起点问题

项目起始于一个 read embedding 设想：如果 sequence overlap 越高的 reads 在 embedding 中严格越近，就可以把全部 reads 投射到同一空间，通过识别其形成的流形发现 genomes 或 strains，并在不做两两比对的情况下恢复 reads 的相对顺序。

`k-mer sphere` 是这个 embedding 愿景的一种实现取舍：固定 k-mer 成为状态坐标，一条 read 从单点变为有方向的 k-mer walk。所有合法 sequence paths 由隐式 shift rules 预定义，样本只激活其中稀疏的一部分。重叠 reads 共享连续 pathlets，其重复观察数形成 flow。

[Pilot findings](../pilot-findings.md) 支持 ordered local sequence information 的机制价值，[whole-genome findings](../whole-genome-findings.md) 则否定了“随机全基因组 reads 会自动形成按 strain 分离的低维云团”这一特定强解释。它没有否定 path-valued embedding、稀疏 manifold 或 flow decomposition 的原始目标。

此后，问题逐渐从“怎样获得更好的二维或低维 read geometry”转向：

- 怎样以 paired fragment skeleton 定义局部、可延展的计算边界
- 怎样让内部 reads 细化路径、边界 reads 延展路径、冲突 reads 提出新路径
- 怎样用 pathlet coverage、flow conservation 和 copy number 解释分叉
- 怎样以插件形式加入 paired linkage、insert size、quality 和其他约束
- 怎样按奥卡姆原则求解最少 genome hypothesis combinations
- 怎样以等价类压缩 short-read 条件下仍不可区分的组合

完整概念见 [K-mer sphere](kmer-sphere.md) 与[最少假设推断](minimum-hypothesis-inference.md)。

## 📚 已确认的项目意图

以下命题已由项目所有者确认；它们描述项目目标，不代表当前实现已经完成通用验证：

1. k-mer sphere 是 read embedding 愿景的 path-valued realization，不只是 universal de Bruijn graph
2. fragment skeleton 是单个 paired fragment 提交的路径存在性声明，并定义局部计算边界
3. short reads 可以细化 skeleton 内部、延展边界或提出冲突路径
4. pathlets、coverage 和 typed connections 是最朴素的稀疏表示
5. flow 被重复观察的数目及其沿 manifold 的变化可用于解释 abundance 与 copy number
6. 无直接 linkage 的局部 paths 默认进入同一 genome hypothesis，除非矛盾 observations 迫使分裂
7. hypothesis exploration 首先最小化 genome 数量，再比较同一数量内的解释
8. 一个 genome 可以仅因一个可信点突变而与另一个 genome 不同，不要求先观察多个远端差异
9. short reads 无法区分的 genome/path/copy combinations 应以等价类保存，而非全部物化

## 📚 历史证据约束

以下边界来自历史实验记录，继续约束上述愿景：

1. 共享 reads 不必被强行分配给某个菌株
2. 完整无权重 universal graph 的 shortest-path distance 不是有效的全局生物距离
3. 未观察到的 sequence bridge 不应被算法伪装成已观察事实
4. 多 placements 仍属于同一个 fragment evidence unit
5. 当前 V19 production identity scope 是冻结 neighborhoods，不是通用 genome inference
6. development mechanism 通过不等于 genome-disjoint qualification 或生产资格
7. 失败的 heldout 结果不能通过事后改阈值修复

## 📚 两条当前主线

```mermaid
flowchart TB
    accTitle: HelixAtlas Dual Track
    accDescr: The production caller and sphere-flow research layer share historical motivation but have separate claims and promotion boundaries

    origin(["💡 Read embedding hypothesis"])

    subgraph production ["📦 Production track"]
        caller_dev["Neighborhood evidence aggregation"] --> blind["Blind validation"]
        blind --> v19["✅ V19 controlled release"]
        v19 --> shadow["Prospective shadow deployment"]
    end

    subgraph research ["🧪 Research track"]
        v20r["V20R lossless observations"] --> v21["V21 local path inference"]
        v21 --> equivalence["Quotient path language"]
        equivalence --> qualification{"New qualification passes?"}
        qualification -->|No| research_loop["Refine representation"]
        research_loop --> equivalence
        qualification -->|Yes| future["Minimum genome inference"]
    end

    origin --> caller_dev
    origin --> v20r

    classDef production_style fill:#dcfce7,stroke:#16a34a,stroke-width:2px,color:#14532d
    classDef research_style fill:#dbeafe,stroke:#2563eb,stroke-width:2px,color:#1e3a5f
    classDef warning_style fill:#fef9c3,stroke:#ca8a04,stroke-width:2px,color:#713f12

    class caller_dev,blind,v19,shadow production_style
    class v20r,v21,equivalence,research_loop,future research_style
    class qualification warning_style
```

> 补充（2026-09-16）：除上述两条线外，还存在「生产包络」这条以真实宏基因组为对象的组装→命名→丰度工作线（E/P/F 系列）。它使用与 V19/V21 不同的承载组件（`int_unitigs` 组装 + UHGG v2 面板命名），截至 F30 已把 F3 验收端到端跑通，但仍为 revealed development、资格只覆盖 P4 双基因组包络。

## ⚠️ 文档明确不支持的强解释

- 完整、无权重的 universal k-mer graph 是有用的全局生物距离
- 全基因组随机 reads 会自然形成按 strain 分离的全局 cluster
- 任意支持充分的 local bubble 都能识别目标菌株
- paired evidence 可以创造此前不存在的路径
- 更宽或更窄的 insert geometry 在所有条件下普遍更优
- V21y 已经解决一般重复 copy number 或生产调用

## 🔍 仍待设计的边界

核心愿景已经校准，以下问题留给后续表示和算法设计：

1. pathlet 的 canonical 切分粒度
2. independent fragment flow 的去重、bias 和 quality model
3. skeleton 内部、边界、冲突和无关 reads 的精确判定
4. 插件 evidence ownership 与联合 likelihood 接口
5. quotient path language 的持久化形式
6. 最少 genome/copy hypothesis solver 的资源边界和停止规则
7. reference、taxonomy、identity 与 production reporting 的长期接口

这些设计问题不应反过来改写已经确认的概念目标。
