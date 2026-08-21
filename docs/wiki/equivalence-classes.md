# HelixAtlas 等价类与收缩

_结合 V21 文档与 2026-08-21 项目所有者校准的概念说明_

---

## 🎯 为什么需要等价类

短 reads、重复序列、共享 genome 主干和缺失相位会使多个生物解释产生相同或近似的观测。等价类既保存这种不可识别性，也避免把大量完整路径组合全部物化。

> **工作定义：** 等价类是一组在当前观测和当前证据边界下不能被可靠区分的解释。它描述的是信息状态，不保证其成员在生物学上完全相同。

共享 graph topology 与等价类承担不同职责：前者让多个 reads/pathlets 共享相同 sequence structure，后者压缩当前 observations 无法区分的完整 path、copy 或 genome combinations。

## 📚 等价类的层次

| 层次 | 等价成员 | 可用于收缩的证据 | 不能假定 |
| --- | --- | --- | --- |
| read placement | 同一 read 的多个坐标 placements | unique flank、insert geometry、其他 reads | 每个 placement 是一票 |
| local path | 同一局部边界内的多个 walks | pathlets、quality、fragment linkage | Top-1 就是 strain |
| repeat coordinate | 同一 sphere path 的多个 repeat copies | copy-specific flanks、独立 fragments | 相同 k-mer identity 给出唯一坐标 |
| fragment phase quotient | 一个 fragment 的多个 placement-conditioned terms | fragment 内 R1/R2 关系 | 满足多个 terms 可累加多票 |
| cross-block phase | 最少 genome 数量下的多个 allele combinations | flow ratio、insert geometry、direct linkage | 无 linkage 就必须枚举更多 genomes |
| genome/copy explanation | 多 genomes 与同一 genome 多 copies 的解释 | density steps、integer flow、copy-specific flanks | 每个 local branch 都是新 genome |
| multi-explanation presence | 多个 identity/presence explanations | denoise、null、安全门槛 | 必须强制输出唯一 call |
| residual Top-K | 尚未物化的剩余局部 hypotheses | 更多计算或更多证据 | residual 等于 negative |

## 🔄 收缩而不是创造

```mermaid
flowchart LR
    accTitle: Equivalence Class Contraction
    accDescr: Independent evidence narrows a pre-existing local explanation set while missing or neutral evidence preserves uncertainty instead of creating new paths

    e0["Initial local language E0"] --> sequence["Sequence and cover compatibility"]
    sequence --> quality["Quality and error opinion"]
    quality --> geometry["Insert geometry opinion"]
    geometry --> phase["Fragment phase opinion"]
    phase --> e1["Contracted language E1"]

    missing["⚠️ Missing evidence"] -.-> preserve["Preserve unresolved class"]
    neutral["Neutral opinion"] -.-> preserve
    preserve -.-> e1

    classDef language fill:#dbeafe,stroke:#2563eb,stroke-width:2px,color:#1e3a5f
    classDef opinion fill:#ede9fe,stroke:#7c3aed,stroke-width:2px,color:#3b0764
    classDef uncertainty fill:#fef9c3,stroke:#ca8a04,stroke-width:2px,color:#713f12

    class e0,e1 language
    class sequence,quality,geometry,phase opinion
    class missing,neutral,preserve uncertainty
```

后期 V21 文档反复强调的意图是 `E1 ⊆ E0`：对一个冻结 carrier，paired 或其他插件可以收缩、加权或保持集合，但不能凭自身创造最初不存在的路径成员。新的 read observation 可以在下一轮扩展 observed sphere 或提出新的 path；这属于更新 `E0`，不是插件越权创造成员。

## 📚 最少 genome 组合

先假设 error model 已不足以解释这些 alternatives、每个 block 的两个 paths 都代表需要解释的真实 template paths，并暂时排除同一 genome 内 copy multiplicity。此时两个局部 blocks 各有两个受到支持的 paths：

```text
Block 1: A / a
Block 2: B / b
```

缺少直接跨 block linkage 时，项目不把它们视为来自不同 genomes，也不展开为四个 genomes。奥卡姆原则先选择最少 genome 数量 `K=2`，再保留同样简约的组合：

```text
{AB + ab, Ab + aB}
```

insert-size constraints、连续 read overlap 和一致的 flow ratios 都可以减少成员，不要求 short reads 总能提供跨两个 blocks 的直接 linkage。如果两组 paths 都是 `50:50` 且无其他信息，两种组合保持等价。

默认 same-genome membership 不代表已经知道两个 blocks 的精确 bridge、order 或 phase。未知连接继续保持 symbolic。

## 📊 Copy 与 genome 等价

局部分叉可能表示两个 genomes，也可能表示同一 genome 内两个有 SNV 的 gene copies。flow 模型同时考虑 genome abundance `α` 与整数 copy multiplicity `c`：

\[
y_e\approx\sum_j\alpha_j c_{j,e}+\epsilon_e
\]

shared path 的局部整数倍 coverage、分流/汇流、copy-specific flanks 和更大范围 abundance continuity 可以收缩该等价类。若一个 genome 两 copies 与两个等丰度 genomes 在当前 short reads 下产生相同 observations，则两者必须保留为同一 hypothesis equivalence class。

## 📚 V21y 的 quotient 例子

假设一个 fragment 的 repeat-end read 有三个坐标解释：

```text
fragment F
├─ term 1: placement at copy 1 + compatible local events
├─ term 2: placement at copy 2 + compatible local events
└─ term 3: placement at copy 3 + compatible local events
```

这些 terms 描述同一个 fragment 的互斥解释。V21y 的工作语义是：

```text
F supports term 1 OR term 2 OR term 3
```

完整 hypothesis 满足一个或多个 terms 时，fragment phase contribution 最多出现一次。只有不同 fragment IDs 才能提供多份 fragment-level phase evidence。[V21y findings](../kmer-sphere-v21y-multicoordinate-phase-findings.md) 将这一点描述为 placement-conditioned molecule-level disjunctive factor；本 Wiki 统一用 physical fragment 表述。

## ⚠️ 常见误解

- 等价类不是把 reads 合并并丢掉 provenance
- 多解释不是算法必须消除的异常状态
- quotient 不是对坐标证据取平均
- paired evidence 不是 assembly bridge 的同义词
- path alternative 不是完整基因组候选
- “truth 在等价类中”不同于“truth 被唯一识别”
- 缺少 direct linkage 不意味着局部 blocks 相互独立或来自不同 genomes
- 等价类不是所有可能 genomes 的无约束笛卡尔积

## 🔍 已确认与待设计

项目所有者已确认：等价类表示当前 observations 无法区分的完整解释，并用于直接推导最少 genome hypothesis combinations，而不是只作为共享 graph structure 的别名。

仍待设计的问题包括：

1. 哪些 equivalence 应在 API 中永久可见，哪些只属于内部推断
2. path language、quotient 和 residual 的持久化数据结构
3. `non_identifiable`、`unresolved` 和 `abstain` 的最终产品语义
4. local equivalence 与 genome/copy hypothesis solver 的资源边界
