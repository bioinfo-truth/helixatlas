# HelixAtlas 数据与证据模型

_结合历史文档与项目所有者校准的概念层级，尚未逐字段核对当前代码_

---

## 📋 总体数据流

```mermaid
flowchart TB
    accTitle: HelixAtlas Evidence Flow
    accDescr: Paired reads claim local fragment skeletons on a sparse k-mer manifold, plugins constrain the path language, and an Occam search returns the minimum genome hypothesis class

    fastq(["📥 Paired FASTQ"])

    subgraph sphere ["💾 Sparse sphere"]
        walks["Oriented read walks"] --> pathlets["Shared pathlets and flow"]
        pathlets --> manifold["Branched sphere manifold"]
    end

    subgraph skeleton ["📚 Fragment skeleton"]
        endpoints["Observed paired endpoints"] --> bridge["Symbolic unresolved bridge"]
        bridge --> boundary["Local dynamic boundary"]
    end

    subgraph constraints ["🔌 Constraint plugins"]
        linkage["Paired linkage"]
        geometry["Insert geometry"]
        density["Flow and copy density"]
        quality["Quality and error"]
    end

    language["Quotient path language"] --> search["Minimum genome search"]
    search --> output(["Hypothesis class and residual"])

    fastq --> walks
    fastq --> endpoints
    manifold --> boundary
    boundary --> language
    linkage --> language
    geometry --> language
    density --> language
    quality --> language

    classDef observed_style fill:#dbeafe,stroke:#2563eb,stroke-width:2px,color:#1e3a5f
    classDef skeleton_style fill:#f3f4f6,stroke:#6b7280,stroke-width:2px,color:#1f2937
    classDef evidence_style fill:#ede9fe,stroke:#7c3aed,stroke-width:2px,color:#3b0764
    classDef output_style fill:#dcfce7,stroke:#16a34a,stroke-width:2px,color:#14532d

    class walks,pathlets,manifold observed_style
    class endpoints,bridge,boundary skeleton_style
    class linkage,geometry,density,quality evidence_style
    class language,search,output output_style
```

## 📚 观测层

[V20R representation guide](../kmer-sphere-v20r-sphere-flow.md) 将 paired FASTQ occurrence 保存为可逆记录，并用 oriented k-mer walk 描述其序列。文档强调：

- 原始 header、sequence、quality、顺序和重复 occurrence 不应丢失
- R1/R2 identity 和 pair association 是观测的一部分
- ambiguity 会终止 walk，不能跨过未知碱基建立虚假 edge
- node/edge counts 是可重建派生索引，不是唯一真相来源
- pair-link matrix 是导航提示，不能替代完整 ordered observations

V20R 是 fidelity-first baseline。项目愿景中的稀疏 sphere 进一步希望让多个 reads 共享 pathlets、只增加独立 fragment flow 和必要 connections，从而获得存储与推断优势；该优势尚未由 V20R 结果证明。

## 📚 局部表示层

每个 paired fragment 形成一个 fragment skeleton：两个 observed endpoint walks 加一个 symbolic unresolved bridge。这个 skeleton 定义局部、动态、可递归延展的计算边界，而不是全体 reads 合并后的全局图。

与当前 skeleton 相关的 reads 被解释为：

- 内部 observation：提高 flow 或细化 bridge
- 边界 observation：延展 skeleton 的求解范围
- 冲突 observation：提出 error、copy 或 alternate genome path
- 无关 observation：不参与当前局部计算

多个 reads 的连续 walks 可以共享为 pathlets。最朴素的 carrier 保存 pathlet sequence/walk、独立 fragment coverage 和 typed connections。共享 topology 负责压缩 observation；等价类负责压缩仍不可区分的解释空间。

## 📚 证据所有权

| 证据通道 | 它可以回答什么 | 它不应做什么 |
| --- | --- | --- |
| read sequence | 哪些局部 walks、内部细化或边界延展被观察 | 重复计算为 paired-phase 支持 |
| base quality | error explanation 的相对可信度 | 直接创造 biological path |
| path cover | 多 reads 是否共同覆盖一个有序局部路径 | 补造未观察到的边 |
| paired linkage | 哪些 endpoints 属于同一 physical fragment | 对多个兼容 bridges 重复投票 |
| insert geometry | 哪些 bridge lengths、orientation 和 placements 更相容 | 与 paired linkage 重复视为独立 fragment evidence |
| flow density | 哪些 paths 具有连续 abundance 与守恒的分流/汇流 | 把 bias-free equality 当成硬事实 |
| copy multiplicity | 局部整数 coverage change 是否支持同一 genome 多 copy | 任意增加 copies 吸收所有矛盾 |
| fragment phase | 哪些已有 event alternatives 被同一 fragment 连接 | 再次计算两个 reads 的 sequence evidence |
| multi-locus aggregation | 局部 identity evidence 是否在多个 anchors 上分散出现 | 把单 locus 强信号当成完整身份 |
| presence barrier | 当前证据是否允许发出 H1/call | 改写 path identity 或掩盖 abstention |

## ⚠️ 关键不变量

- 同一 read occurrence 始终只有一个 observation identity
- 同一 fragment 的多个 placements 不是多个独立 fragments
- 新 read observations 可以添加或延展 observed paths；插件不能凭空创造未观察路径
- 一个 fragment 对多条兼容 paths 是 OR 语义，fragment weight 最多使用一次
- 无直接 linkage 的局部 paths 默认进入同一 genome hypothesis，而不是展开 genome Cartesian product
- 未观察到的 bridge 保持 symbolic 或 unresolved
- evidence ownership 必须可审计，避免重复计分
- flow inference 应同时考虑 genome abundance 与整数 copy multiplicity
- 输出应保留 `abstain`、`unresolved`、copy/genome ambiguity 或其他多解释状态

## 🔍 待代码核对

本页暂未确认：

- 每个历史版本中 `E0`、`E1`、`H1` 的精确字段和状态机
- 当前组件 ID、coordinate convention 和 canonical hash 的实现细节
- 各插件在所有分支上的实际 evidence atom 去重规则
- Top-K residual 的完整序列化语义
- pathlet 的 canonical 切分和共享存储结构
- skeleton boundary 的 read recruitment 与延展规则
- flow normalization、copy multiplicity 和 minimum-genome solver
