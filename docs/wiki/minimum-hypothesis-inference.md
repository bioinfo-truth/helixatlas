# HelixAtlas 最少假设推断

_从 observed sphere manifold 推导最少 genome hypotheses 的概念模型_

---

## 🎯 推断目标

推断对象不是预先枚举的完整参考序列，而是一组能够解释当前 observations 的 genome hypotheses。每个 hypothesis 可以由相容的局部 paths、仍未解析的 bridges 和 path equivalence classes 组成，不要求先物化完整 genome assembly。

项目采用奥卡姆剃刀原则：首先选择能够解释证据的最少 genome 数量，再在该数量内比较 likelihood 和 residual error。

\[
K^*=\min\left\{
K:\exists H_K,\operatorname{Fit}(D\mid H_K)\ge\tau
\right\}
\]

如果多组同样简约的 hypotheses 对当前 observations 等价，则保留整个 equivalence class。

## 📊 Flow decomposition

设 observed sphere/pathlet carrier 为 `G=(V,E)`，edge/pathlet `e` 的独立 fragment flow 为 `y_e`：

\[
y_e\approx\sum_{j=1}^{K}\alpha_j c_{j,e}+\epsilon_e
\]

| 符号 | 含义 |
| --- | --- |
| `K` | genome hypotheses 数量 |
| `α_j` | genome `j` 的 latent abundance |
| `c_{j,e}` | genome `j` 在 `e` 上的整数 copy multiplicity |
| `ε_e` | sampling、quality、bias 与 error residual |

推断需要同时解释 topology、flow conservation、fragment skeletons 和局部 multiplicity changes。一个分叉先证明存在不同 template paths；它代表新 genome、同一 genome 的多 copy 还是尚未排除的 error，由整个流形上的密度变化与其他约束共同决定。

## 🔗 插件约束

基础 carrier 保存 observations 和当前 path language。插件只能对既有成员或关系发布 hard constraint、soft likelihood 或 neutral opinion。

| 插件 | 主要作用 |
| --- | --- |
| paired linkage | 约束同一 fragment 的 endpoint/pathlet 组合 |
| insert size | 评估 bridge 长度、orientation 和 placement geometry |
| flow density | 比较 abundance、分流、汇流和 path continuity |
| copy multiplicity | 检验局部整数倍 coverage 结构 |
| quality/error | 比较 biological path 与 error explanation |
| repeat context | 保留或细分 repeat-coordinate equivalence |

多个插件可能读取同一个 fragment，但不能把相关信息当成多份独立证据。输出必须保留 evidence provenance，并在 fragment-level joint factor 中合并。

## ⚙️ 按需探索而非全量枚举

```mermaid
flowchart TB
    accTitle: Minimum Hypothesis Search
    accDescr: The solver begins with one genome hypothesis, explains compatible flow, and adds a genome only when coherent residual observations cannot be explained by errors or copy multiplicity

    one_genome(["Start with one genome"]) --> explain_flow["Explain compatible flow"]
    explain_flow --> residual{"Coherent residual remains?"}
    residual -->|No| quotient["Preserve equivalent combinations"]
    residual -->|Yes| test_simple["Test error and copy models"]
    test_simple --> feasible{"One genome still feasible?"}
    feasible -->|Yes| refine["Refine local skeleton"]
    refine --> explain_flow
    feasible -->|No| add_genome["Add one genome path"]
    add_genome --> explain_flow
    quotient --> result(["Return minimum class"])
```

一个可行的计算策略是只在 residual sphere 上按需寻找下一条最有解释力的 path。新 hypothesis 只有在显著减少连贯 residual、且简单 error/copy model 不再可行时才加入。这样搜索宽度由真实分叉和重复结构决定，而不是由所有理论路径的数量决定。

## 📚 Short-read 等价组合

先假设 error model 已不足以解释这些 alternatives、每个 block 的两个 paths 都是真实且需要解释的 template paths，并暂时排除同一 genome 内 copy multiplicity。此时两个局部 blocks 各观察到两个 paths：

```text
Block 1: A / a
Block 2: B / b
```

若没有直接跨 block linkage，不能要求 short reads 总能提供物理相位。奥卡姆原则选择最少 genome 数，而不是展开四个 genomes。对于 `K=2`，可能保留：

```text
{AB + ab, Ab + aB}
```

insert-size likelihood、局部 overlap 和一致的 flow ratios 可以减少成员。例如 `A:a≈90:10` 且 `B:b≈88:12` 时，`AB+ab` 更符合 abundance continuity。若两个 blocks 都是 `50:50` 且无其他约束，两种组合仍应保持等价。

默认将无矛盾的局部 paths 放入同一 genome hypothesis，是 genome-count parsimony；它不等于虚构这些 blocks 之间的精确 bridge、order 或 phase。

## 📚 Genome 与 copy 的竞争解释

一个 genome 的两个 gene copies 可以因 SNV 形成局部分叉。此时最少 genome 原则不能忽略 copy multiplicity：

```text
one genome, two copies
two genomes, one copy each
```

可利用的区分信息包括：

- shared path 相对 genome baseline 的整数倍 coverage
- 分叉前后的 flow conservation
- copy-specific flanks
- alternate abundance ratio 是否沿更大 manifold 保持一致
- paired orientation 与 insert-size compatibility

若两种解释在当前 short reads 下产生相同 observations，应将它们保留在同一 hypothesis equivalence class。genome 数量是首要复杂度；在相同数量内，还需避免通过无证据的任意 duplication 吸收所有矛盾。

## ⚠️ 复杂度边界

- sphere projection 预期与总输入碱基量近似线性，而不是 all-vs-all read comparison
- 固定 `k` 下每一步 shift 可以直接计算，但完整数据处理不是总体 `O(1)`
- quotient、path language 和局部 skeleton 可避免显式构造跨 blocks 的笛卡尔积
- 带 cycles、repeats 和密集长程约束的一般精确问题仍可能具有组合复杂度
- 遇到不可识别或资源不可控结构时，应保留 residual equivalence 或 `abstain`

这些是项目所有者确认的目标推断语义，不代表当前 V21 实现已经达到通用 genome-mixture qualification。
