# V23 最少假设推断引擎 — 设计草案

状态：**DRAFT，未冻结**（§7 决策 1/2/3/4/5 已由 owner 确认；commit 规则 =
posterior probability mass ≥ 0.95，Plan A 统一）。

## 1. 目标

把「给定 PathLanguage 之后的推理」形式化为一个**贝叶斯模型选择问题**，明确其
**因子图结构**与**推断算法**；同时把 V22 的 placement 判定从「二值 tight/loose
窗口」升级为「基于 occurrence index 的 μ 梯度」。

本文只形式化语义与算法形状，不写代码；决策状态与新增术语见 §7（均已确认）。

## 2. 推断对象

不是预先枚举的参考序列，而是一组能解释观测的 **genome hypotheses**：

```text
H_K = { (path_j, α_j, {c_{j,e}}) : j = 1..K }
```

其中 `α_j` 是 genome `j` 的 latent abundance，`c_{j,e}` 是其在 edge/pathlet `e`
上的整数 copy number。每条 path 可由相容的局部 pathlets、未解析 bridges 与
equivalence classes 组成，不要求先物化完整 assembly。

## 3. 目标函数（贝叶斯模型选择）

```text
K* = min { K : ∃ H_K,  Fit(D | H_K) ≥ fit threshold }
```

等价的后验形式：

```text
P(K, paths, α, c, placements | D)
  ∝ P(D | paths, placements, α, c)   ·  likelihood
    · P(placements | paths)          ·  placement factor
    · P(α, c)                        ·  copy-number / abundance factor
    · P(K) · P(paths | K)            ·  稀疏先验（最少 genome）
```

三层严格递进，V23 要求的是**全贝叶斯**那一层，不是只取 mode：

| 层 | 内容 | 缺什么 |
| --- | --- | --- |
| MLE | 只 fit likelihood | 会无限加 genome（过拟合） |
| MAP | + 稀疏先验，`argmax` | 退化后验里任意挑一个 mode，丢掉等价性 |
| 全贝叶斯 | 保留整个后验 / 等价类 / abstain | —（V23 目标） |

## 4. 因子图结构

latent：`K, {path_j}, {α_j}, {c_{j,e}}, {placement_f}`；
observed：`read 序列, quality, paired link, insert size, flow y_e`。

factor 按证据通道分成三组（沿用 V22 的三层独立）：

1. **placement factor** — 单 fragment 几何 + occurrence index 的 μ；
2. **flow-copy factor** — 聚合 flow → 整数 copy number（`y_e ≈ Σ α_j c_{j,e}`）；
3. **event-μ factor** — 分歧窗口按 μ 分型（case-1 / case-2 / case-3）。

插件只对既有成员/关系发布 hard constraint、soft likelihood 或 neutral opinion；
多个插件读同一个 fragment 时，在 fragment-level joint factor 中合并，**不重复计分**。

## 5. 推断算法

**residual 驱动的稀疏贪心**（matching-pursuit 风格）：

```text
从 K=1 开始
  → 吸收所有相容 flow
  → 还有「连贯 residual」吗？
      没有 → 保留等价类，返回最少类
      有   → 先试 error model / copy model
             K 仍可行？→ 细化局部 skeleton，回到吸收
             不可行   → K ← K+1，回到吸收
```

搜索宽度由真实分叉与重复结构决定，不由理论路径数决定。可选的等价实现是
**信念传播 / 变分消息传递**（与现有 `raw_read_soft_factors.py` / `factor_sets.py`
/ `joint_equivalence.py` 同构）；V23 默认主算法 = 稀疏贪心（见 §7 决策 2）。

### 证据所有权不变量（G7 语义，V23 必须保留）

- 同一 read occurrence 只有一个 observation identity；
- 一个 fragment 的多个 placement 是 OR 语义，fragment weight 最多用一次；
- 观测等价时保留整个 equivalence class，不强行选；
- 不可识别 / 资源不可控时 `abstain`，不补造未观察边。

## 6. placement 的可解析性 = 后验，不是手写打分（本次 refinement）

**现状（V22 冻结）**：placement 可解析性 = 二值 11bp 窗口 `s ∈ [J−110, J−100]`
（R1 全在 copy 且 R2 全在 flank），其余都算「loose」。

**提议（V23）**：**不引入手写打分函数**。placement 置信度已经是后验的一部分，
由 likelihood（read 的 k-mer 匹配 + quality）直接给出：

- read 的 20-mer 全部 μ=1 → placement 后验是 δ 函数（决定性，对应 tight）；
- 全部 μ≥2 → 后验在 m 个 occurrence 上均匀（未解析，对应 case-2）；
- 混合（部分 μ=1、部分 μ≥2）→ 后验在正确处尖峰、在其余 occurrence 处留残量
  （弱解析）。

「μ=1 数量 / 暴露长度」只是这个后验宽度的 **emergent 摘要**；它至多作为搜索中
的**计算捷径（sufficient statistic）**用于剪枝，**不是推导原语、不是独立证据源**
（否则违反 G7「不重复计分」）。

「abstain」也不是独立规则，而是**报告策略**：后验被单一 mode 支配到阈值以上才
commit，否则报等价类/区间——这是 G5 unambiguous-rounding guard 在 placement 上的
推广。

保留：冻结 G4 log-likelihood ratio `(copy2_rel−100)²/200` 作为「满锚点」参考
几何的评分，不因梯度化而废除；其阈值在 Plan A 下统一为 posterior probability
mass ≥ 0.95（见 §7）。

## 7. 决策状态

| # | 决策 | 状态 |
| --- | --- | --- |
| 1 | 稀疏先验形式 | ✅ **确认**：保留硬阈值 `K*` 为冻结目标；Dirichlet/BIC 仅作理论背书，不改机制 |
| 2 | 推断算法 | ✅ **确认**：residual 驱动稀疏贪心为默认主算法；BP/变分记为等价实现 |
| 3 | placement 置信度 | ✅ **确认（简化）**：后验即置信度，**不引入手写打分函数**；唯一剩余阈值 = 报告时 commit/abstain 的 posterior probability mass ≥ 0.95（Plan A） |
| 4 | 三层关系 | ✅ **确认**：保持三层独立；因子图作统一框架，不合并 |
| 5 | 新增术语 | ✅ **确认**：候选术语「稀疏先验」「残差驱动搜索」「后验支配度」逐条报 owner 后才进 glossary |

### commit 阈值已定（Plan A）+ 比较分析

- **commit 阈值**：✅ **确认（owner，方案甲）**：posterior probability mass
  ≥ `0.95`，统一全项目（placement / junction / copy number 三处都写成 95% 置信）。
  Bayes factor 与 log-likelihood ratio 退为信息项，不再作为 commit 判据。
- **比较分析**：实现阶段同时评估 Bayes factor ≥ 20（信息项），报告其与
  posterior probability mass ≥ 0.95 在 copy 层等价；坐标层无真实分歧（见
  targeted-tests findings 的更正——先前「坐标层 Q∈[14,16] 分歧」是错误 1bp 位移
  模型的假象，read 平移 1bp 会使全部 100 个碱基错位，不是 1 个）。

## 8. 交付顺序（DRAFT 之后）

1. ✅ commit 阈值已定（posterior probability mass ≥ 0.95，Plan A）→ 草案已修订；
2. 写 V23 prereg（冻结目标函数、因子图、算法、后验/abstain 语义、gate + 比较 arm）；
3. 实现（在 fresh panel 上跑 gate + 比较 arm）；
4. 盲样资格认定。
