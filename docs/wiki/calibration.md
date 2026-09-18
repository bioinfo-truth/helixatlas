# HelixAtlas 待校准认识

_记录项目所有者已确认的语义和仍待讨论的设计边界_

---

## 🎯 校准目标

第一轮校准先确认项目的概念中心，再逐步进入表示和算法设计。2026-08-21 已完成 `k-mer sphere`、fragment skeleton、sphere flow、等价类和最少 genome 假设的第一轮对齐。

## ✅ 已确认的认识

1. 原始起点是让 read overlap 严格对应 embedding distance 的单点 read embedding 设想
2. `k-mer sphere` 把 read 从单点变为固定 k-mer 状态空间中的有方向 path
3. universal sphere 隐式预定义合法 sequence paths，样本以 observed pathlets 和 flow 稀疏表达
4. fragment skeleton 是单个 paired fragment 的路径存在性声明，并定义局部计算边界
5. 后续 reads 可细化 skeleton 内部、延展边界或提出冲突 path
6. 最朴素记录由 pathlets、coverage 和 typed pathlet connections 构成
7. paired linkage、insert size、flow density、copy number 和其他 constraints 可采用插件形式
8. short reads 不应被要求总有一个 fragment 跨越两个 blocks
9. hypothesis exploration 采用奥卡姆原则，首先最小化 genome 数量
10. 一个 genome 可以只因一个可信点突变而成为不同 exact-sequence hypothesis
11. 同一 genome 多 copies 也能产生分叉，需利用 flow 重复观察数的变化比较 copy 与 genome explanations
12. 当前 observations 无法区分的完整组合以等价类压缩，并直接参与后续推断

## 💬 核心问题

### 项目北极星

- HelixAtlas 最终希望成为 caller、研究平台，还是一种通用 read evidence representation
- “alignment-free”是严格禁止 alignment，还是强调不让参考候选支配观测层
- production V19 与 sphere-flow research 的长期关系是什么

### 等价类

- 哪些等价关系必须在 API 中可见，哪些只保留在内部 carrier
- residual equivalence 如何序列化而不物化全部成员
- 如何区分 `unresolved`、`non_identifiable` 与资源型 `abstain`

### 表示与推断

- pathlet 应采用 read walk、最大共享段还是按 branch/coverage 动态切分
- independent fragment flow 如何去重并校正 coverage bias
- skeleton 的内部、延展、冲突和无关 reads 如何精确定义
- 插件如何共享 fragment provenance 而不重复计权
- minimum-genome 和 integer-copy solver 如何按需产生 paths

### 科学任务

- local path reconstruction、identity、presence、abundance、open-world discovery 的优先级
- neighborhood 是当前数据限制下的折中，还是有意选择的生物学输出单位
- 未来是否必须生成 global haplotype，还是允许保持局部、分块解释

## 📋 已发现的表达漂移

| 表达 | 漂移风险 | Wiki 当前处理 |
| --- | --- | --- |
| k-mer sphere | 容易把后来保留的 shift graph 当成原始定义 | 以 read embedding 起点和 path-valued realization 为主，graph convention 为实现细节 |
| skeleton | 容易被理解成全体 reads 的聚合图 | 固定为单个 paired fragment 定义的局部问题边界 |
| divide and conquer | 容易被理解成无 linkage blocks 条件独立 | 固定为 skeleton 内部、边界和冲突 reads 的局部递归求解 |
| branch | 容易直接解释为新 genome | 先表示不同 template paths，再由 flow、copy 与 error 模型比较解释 |
| molecule | 容易与 read、UMI 或真正单分子测序混淆 | 自然语言统一为 physical fragment |
| candidate-free | 不同版本可能仍使用 major carrier 或评估 truth | 暂不解释为“完全无参考” |
| E0 | 多个版本中 carrier 和 admission 规则变化 | 只给抽象定义并标记待核对 |
| identity | terminal strain、pair clade、neighborhood、path identity 曾分别出现 | 要求每次明确身份粒度 |
| presence | local path existence、H1 和 production call 不能互换 | 在术语表中分开 |
| passed | mechanism、development、qualification、release 均可能写 pass | 使用成熟度标签消歧 |

## ✍️ 建议的确认方式

1. 先由项目所有者直接修改或批注 [项目意图](project-intent.md)
2. 再确认 [术语表](glossary.md) 中的核心名词
3. 以 [K-mer sphere](kmer-sphere.md) 作为已确认概念基线
4. 然后细化 [等价类与收缩](equivalence-classes.md) 和[最少假设推断](minimum-hypothesis-inference.md)
5. 最后才进入数据结构、代码对应和开放 [Issue #126](https://github.com/bioinfo-truth/helixatlas/issues/126) 所提议但尚未冻结的实验设计

## 📋 修订记录

| 日期 | 页面 | 修订内容 | 状态 |
| --- | --- | --- | --- |
| 2026-08-20 | 全部 | 从历史文档生成 Wiki `0.1` | 等待所有者校准 |
| 2026-08-21 | sphere/inference 主题 | 写入 embedding 起点、fragment skeleton、sphere flow、等价类和奥卡姆最少 genome 模型 | 所有者已确认核心语义 |
| 2026-08 | 术语 | `copy multiplicity` → `copy number`；`flow multiplicity` → `sphere flow`；并新增 V22 冗余容忍语义分节（occurrence index、divergence disambiguation、max multiplicity、max event count、occurrence distance 等） | 所有者逐条确认 |
| 2026-09-16 | claims/history/session-bootstrap/source-map | 回写生产包络 F27–F30 进展（端到端归因、归一丰度、低丰度恢复、组装优化），并标注仍为 revealed development | 待所有者复核 |
