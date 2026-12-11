# HelixAtlas Wiki

_历史证据与项目所有者校准共同维护的工作版知识库，版本 `0.3`，更新于 2026-09-16_

---

> ⚠️ **状态说明：** 本 Wiki 用于恢复和统一项目语境。`k-mer sphere`、fragment skeleton、sphere flow、等价类与最少 genome 假设的核心语义已由项目所有者校准；历史实验结论仍以 preregistration、findings 和发布文档为准，当前尚未逐项对照代码。

## 📋 阅读入口

| 目的 | 推荐页面 |
| --- | --- |
| 快速恢复会话语境 | [会话引导](session-bootstrap.md) |
| 理解项目试图解决什么 | [项目意图](project-intent.md) |
| 理解核心表示 | [K-mer sphere](kmer-sphere.md) |
| 统一术语 | [术语表](glossary.md) |
| 理解数据如何逐层表示 | [数据与证据模型](data-and-evidence-model.md) |
| 理解“等价类” | [等价类与收缩](equivalence-classes.md) |
| 理解最少 genome 组合 | [最少假设推断](minimum-hypothesis-inference.md) |
| 查看历史演进 | [版本与实验主线](history.md) |
| 查看哪些结论已经成立 | [科学结论与当前状态](claims-and-status.md) |
| 参与纠偏 | [待校准认识](calibration.md) |
| 回到原始证据 | [来源地图](source-map.md) |
| 查看已公开的小批复核记录 | [M1.4 小批复核记录](../m1-4-small-batch-results.md) |

## 🎯 Wiki 的职责

这个知识库解决三个问题：

1. 历史实验文档很多，但缺少面向当前认识的入口
2. 同一术语在不同阶段可能承载不同表示约定
3. 新会话容易把历史实验中保留下来的工程载体误认为项目原始构想

Wiki 不替代原始实验记录。它提供导航、当前综合和冲突标记。

```mermaid
flowchart LR
    accTitle: HelixAtlas Knowledge Layers
    accDescr: The wiki synthesizes immutable experimental records into a provisional current model while preserving owner review as the final calibration step

    prereg["📝 Preregistration"] --> evidence["🧪 Findings and artifacts"]
    evidence --> synthesis["📚 Wiki synthesis"]
    synthesis --> review{"🔍 Owner review"}
    review -->|Confirmed| current["✅ Current shared model"]
    review -->|Needs correction| calibration["✏️ Calibration notes"]
    calibration --> synthesis

    classDef source fill:#f3f4f6,stroke:#6b7280,stroke-width:2px,color:#1f2937
    classDef working fill:#fef9c3,stroke:#ca8a04,stroke-width:2px,color:#713f12
    classDef accepted fill:#dcfce7,stroke:#16a34a,stroke-width:2px,color:#14532d

    class prereg,evidence source
    class synthesis,review,calibration working
    class current accepted
```

## 📚 信息优先级

发生冲突时，第一版采用以下优先级：

1. 冻结的 preregistration 定义“当时计划检验什么”
2. findings 和机器可读结果定义“当时实际观察到什么”
3. release specification 和 runbook 定义生产边界
4. README 提供跨版本叙事，但不覆盖原始结论
5. Wiki 只提供工作性综合，任何内容都可被项目所有者纠正

## ⚠️ 当前最重要的边界

- `strain-caller-v1.0.0` 是当前生产基线
- V20R 是独立的、无损的 sphere-flow 观测层
- V21 系列是局部路径、等价类和 fragment 联合证据的研究线
- V21 的多次开发机制通过不等于生产资格通过
- 最新完成的 V21y 是受控重复表示审计，不是一般 copy-number 或生产资格验证
- V21z.2 用 6 个新基因组重新冻结：正确几何 + 重新推的门仍失败 4/26，暴露天然 carrier 内部歧义这一真实表示边界；非资格验证
- 生产包络 F-ladder（真实宏基因组组装→命名→丰度）截至 F30 已把 F3 验收端到端跑通，但仍为 revealed development，资格只覆盖 P4 双基因组包络；`int_unitigs` 超线性未消除
- Wiki 中的目标推断模型是校准后的项目意图，不代表当前代码已经实现或验证

## 🔄 维护规则

- 历史 preregistration 和 findings 原则上不回写
- Wiki 的每项重要结论必须链接到项目内部来源
- 历史事实、实验结论、所有者确认的意图和待验证设计必须明确区分
- 新机制改变概念边界时，应同时更新术语表和相应主题页
- 新会话首先读取 [会话引导](session-bootstrap.md)
