# HelixAtlas 会话引导

_用于新会话快速恢复最低限度的共同语境_

---

## 📋 首先记住

HelixAtlas 不是单一算法。历史文档包含至少四条相互关联但不能混同的线：

1. 从 alignment-free read embedding 出发的早期探索
2. 已通过受控发布门槛的 HDE04/HDE06 neighborhood caller
3. 从 V20R 开始的无损 sphere-flow 和 V21 局部路径研究
4. 生产包络 F-ladder（真实宏基因组组装→命名→丰度，E/P/F 系列；截至 F30 为 revealed development）

当前发布基线仍是 `strain-caller-v1.0.0`。V21y 没有替代它；F-ladder 也未完成独立资格验证。

## 📚 工作性项目模型

项目所有者确认的核心目标是：

> 将 reads 以有方向 paths 投射到隐式 k-mer sphere，在稀疏 observed flow 上用 fragment skeleton 定义局部、可延展的计算问题，并结合 paired linkage、insert size、flow density、copy number 等约束，以奥卡姆原则求解能够解释 observations 的最少 genome hypothesis combinations。

无法被 short reads 区分的组合保留为等价类；系统不要求先完成全基因组 assembly，也不要求总有跨两个 blocks 的直接 linkage。

## 📚 关键区分

| 不应混同 | 区别 |
| --- | --- |
| `read` 与 `fragment` | paired-end fragment 通常产生 R1 和 R2 两条 reads |
| point embedding 与 path-valued embedding | 原始设想将 read 映射为点；k-mer sphere 将 read 表示为有方向 walk |
| fragment skeleton 与全局聚合图 | skeleton 是单个 paired fragment 定义的局部问题边界，不是全部 reads 的扁平 union |
| k-mer identity 与基因组坐标 | 相同 k-mer 可出现在多个位置 |
| template path 与 genome identity | 局部分支先证明不同 sequence paths；genome 与多 copy 解释需结合 sphere flow |
| identity 与 presence | 路径“是什么”和样本中“是否存在”是不同问题 |
| observable 与 recoverable | 未被 reads 观察到的真值边不能由推断凭空恢复 |
| development pass 与 qualification | 已揭示开发数据上的机制通过不能视作独立资格 |
| abstain 与 negative | `abstain` 表示不允许作科学解释，不是阴性 |

## 📋 当前状态

- V19：受控发布包已通过发布门槛；本页不主张已经完成实际部署
- V20R：无损、定向、可重建的观测表示通过
- V21q：新基因组资格验证失败
- V21r：确认 narrow geometry 与 E0 admission 存在系统性交互
- V21s–V21t：建立 threshold-free 局部等价和 raw-read path cover
- V21u–V21v：加入 persistent fragment scaffold 与 phase merger
- V21w–V21x：验证 phase margin 及 misranking rescue
- V21y：修复多坐标 fragment phase 的重复计票缺陷
- V21z.2：6 个新基因组 + 正确几何 + 重新推的门仍失败 4/26——天然 carrier 内部歧义（major-only alternate events、truth 缺失、unique 非唯一）；非资格验证
- F-ladder（生产包络）：F27 把真实样本 ERR16080110 端到端跑通（500k reads → 4097 unitig，90.7% of nameable 归因）；F28 做 genome-size 归一丰度；F29 1M reads 恢复低丰度种（68→106 exact）；F30 优化 int_unitigs 2.16×。全部 revealed development，资格只覆盖 P4 包络，超线性未消除

## 🔗 新会话阅读顺序

1. [项目意图](project-intent.md)
2. [K-mer sphere](kmer-sphere.md)
3. [术语表](glossary.md)
4. 与当前任务直接相关的主题页
5. 对应 preregistration 和 findings 原文
6. 只有在实现或审计任务中才进一步核对代码

## ⚠️ 禁止的快捷推断

- 不因某个版本编号更晚就认为它取代生产 caller
- 不因 mechanism fixture 全部通过就声称生物学泛化
- 不把同一 fragment 的多个 placements 当作独立证据
- 不把 fragment skeleton 误解为所有 reads 合并后的全局图
- 不因两个 blocks 缺少直接 linkage 就假定它们来自不同 genomes
- 不要求 short reads 总能给出跨 blocks 的物理相位
- 不把局部 Top-K 第一名直接解释成存在调用
- 不从模拟 technical seeds 推导独立生物重复数
- 不以 README 的简述覆盖 findings 的失败边界
