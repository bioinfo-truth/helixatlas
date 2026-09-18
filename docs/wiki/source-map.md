# HelixAtlas Wiki 来源地图

_第一版主题索引，不替代 `docs/` 中的完整历史记录_

---

## 📋 文档库存

当前 `docs/` 顶层约包含：

- 110 份 findings
- 101 份 preregistration
- 8 份其他规范、指南或 amendment 类 Markdown 文档

部分版本采用合并 findings、amendment 或仅记录机制结论，因此 preregistration 与 findings 并非严格一一对应。

## 🔗 基础概念来源

| 主题 | 主要文档 |
| --- | --- |
| alignment-free ordered read representation | [Pilot](../pilot-findings.md) |
| local versus global read geometry | [Whole-genome findings](../whole-genome-findings.md) |
| local branch coverage boundary | [Flow–Band](../flow-band-findings.md) |
| fragment linkage and diffusion | [Linkage diffusion](../linkage-diffusion-findings.md) |
| local branch/rejoin mechanism | [Unitig–Bubble v2](../unitig-bubble-v2-findings.md) |
| universal shift-state model | [K-mer sphere quick test](../kmer-sphere-quick-test-findings.md) |

## 🔗 生产 caller 来源

| 主题 | 主要文档 |
| --- | --- |
| neighborhood identity scope | [V7 findings](../kmer-sphere-v7-neighborhood-findings.md) |
| sparse cross-anchor aggregation | [V8b findings](../kmer-sphere-v8b-aggregation-findings.md) |
| materialized FASTQ equivalence | [V9 findings](../kmer-sphere-v9-fastq-findings.md) |
| genome-holdout transfer | [V14 findings](../kmer-sphere-v14-genome-holdout-findings.md) |
| materialized holdout | [V15a findings](../kmer-sphere-v15a-materialized-holdout-findings.md) |
| operating envelope | [V17 findings](../kmer-sphere-v17-robustness-envelope-findings.md) |
| blind validation | [V18 findings](../kmer-sphere-v18-blind-validation-findings.md) |
| production release | [V19 findings](../kmer-sphere-v19-production-release-findings.md) |
| release contract | [V19 specification](../kmer-sphere-v19-production-release-spec.md) |
| operations | [V1 runbook](../operations/strain-caller-v1-runbook.md) |

## 🔗 生产包络（F-ladder）来源

| 主题 | 主要文档 |
| --- | --- |
| 无偏真实 reads 实测校准 | [E1](../production-e1-k3-findings.md)、[E2](../production-e2-error-model-findings.md)、[E5](../production-e5-calibration-findings.md) |
| 双基因组盲测包络（当前资格唯一覆盖范围） | [P4](../production-qualification-p4-blind-findings.md) |
| int-keyed sphere 组装（int_unitigs） | [F15](../production-f15-int-sphere-findings.md)、[F16](../production-f16-kscan-findings.md) |
| gut 命名库与 trustworthy naming | [F18](../production-f18-gut-naming-findings.md)、[F21](../production-f21-trustworthy-naming-findings.md) |
| 全 gut 面板命名（3331 UHGG v2） | [F23](../production-f23-full-gut-panel-findings.md)、[F24](../production-f24-full-panel-findings.md) |
| 真实样本端到端归因（F3 验收） | [F27](../production-f27-real-end-to-end-findings.md) |
| genome-size 归一丰度 | [F28](../production-f28-normalized-abundance-findings.md) |
| 低丰度恢复 + 超线性暴露 | [F29](../production-f29-more-reads-findings.md) |
| 组装优化（degrees 阶段） | [F30](../production-f30-assembly-optimization-findings.md) |

## 🔗 Sphere-flow 与路径推断来源

| 主题 | 主要文档 |
| --- | --- |
| lossless observations | [V20R guide](../kmer-sphere-v20r-sphere-flow.md)、[V20R findings](../kmer-sphere-v20r-sphere-flow-findings.md) |
| initial path reconstruction failure | [V21 findings](../kmer-sphere-v21-path-reconstruction-findings.md) |
| joint likelihood boundary | [V21f findings](../kmer-sphere-v21f-joint-likelihood-findings.md) |
| PathLanguage plugin carrier | [V21f5f findings](../kmer-sphere-v21f5f-path-language-plugins-findings.md) |
| first heldout qualification boundary | [V21g findings](../kmer-sphere-v21g-heldout-qualification-findings.md) |
| immutable plugin merge | [V21h findings](../kmer-sphere-v21h-plugin-merge-findings.md) |
| pair-independent path equivalence | [V21i findings](../kmer-sphere-v21i-pair-independent-development-findings.md) |
| resolution-first late binding | [V21j/J2 findings](../kmer-sphere-v21j-v21j2-resolution-late-binding-findings.md) |
| ANI-disjoint qualification boundary | [V21k findings](../kmer-sphere-v21k-genome-disjoint-qualification-findings.md) |
| joint bubble likelihood | [V21l findings](../kmer-sphere-v21l-joint-bubble-inference-findings.md) |
| observed path cover | [V21o findings](../kmer-sphere-v21o-observed-path-cover-findings.md) |
| cover merge development | [V21p findings](../kmer-sphere-v21p-cover-merge-development-findings.md) |
| cover-merge qualification boundary | [V21q findings](../kmer-sphere-v21q-genome-disjoint-qualification-findings.md) |

## 🔗 当前 equivalence 与 phase 来源

| 主题 | 主要文档 |
| --- | --- |
| matched-seed E0 observability | [V21r findings](../kmer-sphere-v21r-matched-seed-e0-observability-findings.md) |
| local threshold-free merger oracle | [V21s findings](../kmer-sphere-v21s-local-equivalence-merger-findings.md) |
| raw-read ordered path cover | [V21t findings](../kmer-sphere-v21t-raw-read-local-path-cover-findings.md) |
| persistent fragment scaffold | [V21u findings](../kmer-sphere-v21u-paired-fragment-scaffold-findings.md) |
| local scaffold-phase merger | [V21v findings](../kmer-sphere-v21v-scaffold-phase-merger-findings.md) |
| phase-observable control | [V21w findings](../kmer-sphere-v21w-phase-observable-findings.md) |
| misranking rescue | [V21x findings](../kmer-sphere-v21x-misranking-rescue-findings.md) |
| multi-coordinate phase quotient | [V21y findings](../kmer-sphere-v21y-multicoordinate-phase-findings.md) |
| natural-repeat phase audit (frozen design) | [V21z preregistration](../kmer-sphere-v21z-natural-repeat-preregistration.md) |
| natural-repeat phase audit (outcome) | [V21z findings](../kmer-sphere-v21z-natural-repeat-findings.md) |
| natural-repeat insert-faithful diagnostic | [V21z geometry diagnostic findings](../kmer-sphere-v21z-geometry-diagnostic-findings.md) |
| natural-repeat re-freeze (fresh genomes) | [V21z.2 preregistration](../kmer-sphere-v21z2-natural-repeat-preregistration.md)、[V21z.2 findings](../kmer-sphere-v21z2-natural-repeat-findings.md) |

## ⚠️ 尚未完成的索引工作

- 为全部历史版本增加 issue、commit、result JSON 和 test artifact 列
- 标记 amendment 与原 preregistration 的继承关系
- 记录每个 heldout panel 是否 sealed、opened、consumed
- 标记每个结论的 independent biological unit
- 自动检查 Wiki 与源文档链接
