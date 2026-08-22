# HelixAtlas K-mer sphere

_项目所有者于 2026-08-21 校准的核心概念；实现细节和复杂度收益仍待验证_

---

## 🎯 原始设想

`k-mer sphere` 起源于对 reads 进行 embedding 的设想，而不是起源于 de Bruijn graph 本身。原始目标是找到映射

\[
\phi:\operatorname{read}\rightarrow X
\]

使 read overlap 越高，embedding distance 就严格越近：

\[
O(r_i,r_j)>O(r_i,r_k)
\Longrightarrow
d(\phi(r_i),\phi(r_j))<d(\phi(r_i),\phi(r_k))
\]

如果全部 reads 被投射到同一空间，来自 genome 的 reads 应形成有方向的流形；相近 genomes 大部分流形重合，而 SNV、indel、copy difference 或 strain difference 表现为分叉与重汇。理想目标是从该流形恢复 reads 的相对顺序和最少 genome hypotheses，而不做全体 reads 的两两比对。

## 🔄 从单点到路径的取舍

原始设想把一条 read 表示为空间中的一个点。`k-mer sphere` 将基本坐标下移到 oriented k-mer：k-mer 是固定状态，而 read 变成这些状态上的有向 walk。

```mermaid
flowchart LR
    accTitle: Point To Path Embedding
    accDescr: The original read point embedding becomes a path-valued embedding on fixed k-mer states while preserving overlap, direction, and sequence order

    point_read["Read as one point"] --> overlap_metric["Strict overlap distance"]
    point_read --> tradeoff{"Choose k-mer form"}
    tradeoff --> fixed_states["Fixed k-mer states"]
    fixed_states --> read_walk["Oriented read walk"]
    read_walk --> shared_paths["Shared path overlap"]
    shared_paths --> sparse_manifold["Observed sparse manifold"]
```

对序列

```text
ACGTTA
```

当 `k=3` 时，其 walk 为：

```text
ACG → CGT → GTT → TTA
```

如果两条无错误、同方向 reads 连续重叠 `t` 个碱基，它们会共享 `max(0, t-k+1)` 个连续 k-mer states；当 `t<k` 时没有完整共享 k-mer。原本希望由单个距离表达的信息，现在由共享子路径的长度、方向、offset、入口和出口共同表达。

> **工作定义：** `k-mer sphere` 是面向 reads 的 path-valued embedding。它用隐式的固定 k-mer 状态和合法 shift 预定义序列空间，以稀疏 observed walks 和 flow 表达样本中的 genome manifold。

## 💾 隐式空间与稀疏观测

对固定 `k`，所有 oriented k-mers 构成可能状态。合法 transition 为：

\[
x_1x_2\ldots x_k
\rightarrow
x_2x_3\ldots x_kb
\]

完整 `4^k` 空间不需要物化；当前状态和追加碱基即可直接计算下一状态。真正保存的是 reads 观察到的稀疏部分。

| 对象 | 含义 | 存储角色 |
| --- | --- | --- |
| universal sphere | 所有合法 k-mer states 与 shifts | 隐式规则 |
| observed sphere | 被 reads 实际经过的 states 与 transitions | 稀疏 topology |
| pathlet | 可解码的连续 observed walk | 共享路径片段 |
| flow | pathlet/edge 被独立 fragments 重复观察的数目 | 密度与 multiplicity |
| connection | pathlets 之间的连续、paired 或兼容关系 | 高阶约束 |

大量重叠 reads 可以引用同一 pathlet 并增加 flow，而不重复保存相同 topology。预期构建成本与总观测碱基量近似线性，推断则主要依赖压缩后 manifold 的大小和局部分支宽度，而不是 read pairs 的全局笛卡尔积。

这是项目的设计预期，不是已经由 V20R 证明的存储结论。V20R 优先保证观测无损，并同时保留 canonical records 与较大的派生 indexes。

## 📚 Fragment skeleton

骨架的基本单位是一个 paired fragment，而不是所有 reads 合并后的全局图。若两个 mates 对应 walks `w1` 和 `w2`，fragment skeleton 表示为：

\[
S_f=(w_1,\rightsquigarrow_f,w_2)
\]

其中 `⇝` 表示同一个 physical fragment 声明两个 endpoints 之间存在一条兼容路径，但 bridge 可能仍有多个理论解释：

\[
\exists p:\quad
w_1\preceq p\land w_2\preceq p
\]

一个 fragment 对多条兼容 bridge 的语义是 OR，不是对每个候选分别投票。fragment identity、orientation、insert-size distribution 和 endpoints 共同定义这个局部计算问题的初始边界。

后续 read 相对于 skeleton 有四种基本关系：

| 关系 | 判定 | 作用 |
| --- | --- | --- |
| 内部 | 落在当前边界内并与路径兼容 | 提高支持或细化 bridge |
| 延展 | 与 skeleton 边缘连续重叠 | 扩大求解边界 |
| 冲突 | 在可比较区域提出不兼容 walk | 提议 error、copy 或新 genome path |
| 无关 | 不落在内部，也不延展边界 | 不参与当前局部问题 |

这里的分治不是把无直接约束的路径变量宣布为独立，而是让每个 fragment skeleton 定义一个局部问题，只检索内部、边界和冲突 observations，再递归延展。

## 📊 Pathlet、连接与 flow

最朴素的 skeleton 记录由 pathlets、coverage 和 pathlet connections 构成。连接需要保留语义类型：

| 连接类型 | 含义 | 证据强度 |
| --- | --- | --- |
| sequence-compatible | suffix/prefix 在 sphere 上允许连接 | 可能性 |
| directly observed | 同一 read 连续经过两个 pathlets | 直接局部观察 |
| paired-fragment | 同一 fragment 连接两个 endpoints | 存在性与 geometry 约束 |

主要 flow 单位应是独立 fragment support，而不是重复 k-mer 数。沿 manifold 观察 flow 的稳定、分流、汇流和整数倍变化，可以推断 latent genome abundance 与局部 copy multiplicity：

\[
y_e\approx\sum_{j=1}^{K}\alpha_j c_{j,e}+\epsilon_e
\]

其中 `α_j` 是 genome `j` 的基础 observation density，`c_{j,e}` 是该 genome 在 pathlet `e` 上的整数 copy multiplicity。

同一 genome 的两个相似 copies 可产生局部 `2α → α+α → 2α` 的 flow 结构；两个 genomes 则在共享区域叠加 flow，在差异区域按各自 abundance 分流。若局部 short-read observations 对两种解释完全相同，应保留 copy/genome hypothesis equivalence，而不是强行唯一化。

## ⚙️ 从流形到最少假设

默认从一个 genome hypothesis 开始。兼容 observations 被吸收，内部 reads 提高分辨率，边界 reads 延展 skeleton；只有无法由既有 paths、copy multiplicity 和 error model 合理解释的连贯 residual flow，才推动增加 genome 数量。

目标首先是：

\[
K^*=\min\left\{
K:\exists H_K\text{ 能解释当前 observations}
\right\}
\]

在固定最少 genome 数量后，再利用 paired linkage、insert size、flow consistency、quality 和其他插件比较假设组合。short reads 不应被要求总有一个 fragment 跨越两个 blocks；insert geometry、连续重叠和 flow ratio 都可以收缩等价类。

一个受充分独立 fragments 支持的局部点突变可以建立新的 exact-sequence path hypothesis，不要求先观察多个远端差异。若同一 genome 的多 copy 仍是可行解释，则使用更大范围的 flow multiplicity、copy-specific flanks 和插件约束比较；仍不可区分时输出等价类。

详见[最少假设推断](minimum-hypothesis-inference.md)和[等价类与收缩](equivalence-classes.md)。

## ⚠️ 概念边界

- `sphere` 不是字面上的低维球面
- 完整无权重 universal graph 的 shortest-path distance 不是 read overlap metric
- k-mer graph 是实现形式和坐标骨架，不是原始 embedding 愿景的全部
- global topology 的扁平 edge counts 不能替代 fragment skeleton 的 OR 与 provenance
- 同一 genome membership 不等于已经知道局部 blocks 的精确 order、bridge 或 phase
- 最少假设推断不等于完整 genome assembly
- 一般 repeats 和高耦合分支仍可能产生组合困难；等价类负责避免不必要展开

## 🔗 证据与校准状态

- 原始 point-embedding 动机、fragment skeleton、奥卡姆 genome 组合和 flow multiplicity 语义由项目所有者于 2026-08-21 确认
- [Quick-test preregistration](../kmer-sphere-quick-test-preregistration.md) 与 [findings](../kmer-sphere-quick-test-findings.md) 验证固定 shift-state construction，并否定无权重全图距离的强解释
- [V20R guide](../kmer-sphere-v20r-sphere-flow.md) 与 [findings](../kmer-sphere-v20r-sphere-flow-findings.md) 建立无损 observation baseline，但不验证最终压缩或 genome inference
- V21 历史实验探索局部 path、fragment constraints 和 equivalence semantics，其验证范围见[科学结论与当前状态](claims-and-status.md)
