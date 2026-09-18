# HelixAtlas 科学结论与当前状态

_按证据成熟度整理的工作版状态表_

---

## 📋 成熟度标签

| 标签 | 含义 |
| --- | --- |
| `observed` | 在描述性实验中观察到 |
| `mechanism validated` | 冻结机制或软件语义按预期工作 |
| `development passed` | 已揭示开发材料上的冻结 gates 通过 |
| `qualification passed` | 新的独立生物单位一次性资格验证通过 |
| `production released` | 完整发布、运行和回滚门槛通过 |
| `failed boundary` | 冻结 gate 失败，结论保留且停止自动晋级 |
| `not evaluated` | 数据或设计不足以回答该问题 |

## ✅ 当前支持的结论

| 结论 | 成熟度 | 主要来源 |
| --- | --- | --- |
| sequence 可表示为固定 k-mer shift states 上的 walk | mechanism validated | [Quick test](../kmer-sphere-quick-test-findings.md) |
| 完整无权重 universal graph 不适合作为全局生物距离 | failed strong interpretation | [Quick test](../kmer-sphere-quick-test-findings.md) |
| 自然近缘基因组存在可利用的局部分支，而非自动形成全局 strain cloud | observed | [Whole genome](../whole-genome-findings.md) |
| local branch/rejoin 加 fragment support 可在已定位窗口中工作 | mechanism validated | [Unitig–Bubble v2](../unitig-bubble-v2-findings.md) |
| local alternate haplotype evidence 不等于 strain identity | repeated failed boundary | [V3](../kmer-sphere-v3-findings.md)、[V5](../kmer-sphere-v5-findings.md) |
| HDE04/HDE06 neighborhood evidence 可在冻结包络内调用 | production released | [V19](../kmer-sphere-v19-production-release-findings.md) |
| paired FASTQ 可无损编码为 oriented sphere observations | mechanism validated | [V20R](../kmer-sphere-v20r-sphere-flow-findings.md) |
| paired evidence 可以改善局部 path-combination ranking | mechanism validated | [V21x](../kmer-sphere-v21x-misranking-rescue-findings.md) |
| 在 V21y placement-conditioned carrier 的受控双拷贝 fixtures 中，同一 fragment 的多坐标 phase terms 必须合并为一个 max/OR opinion | development passed | [V21y](../kmer-sphere-v21y-multicoordinate-phase-findings.md) |
| 真实宏基因组 reads 的组装→命名→丰度端到端归因（revealed development，资格仍只覆盖 P4 双基因组包络） | development passed | [F27](../production-f27-real-end-to-end-findings.md)–[F30](../production-f30-assembly-optimization-findings.md) |

## 🎯 已确认但待验证的设计目标

以下内容由项目所有者确认，是 HelixAtlas 的目标模型，不应误写成已经通过实验资格验证的结论：

- `k-mer sphere` 是 read embedding 愿景的 path-valued realization
- fragment skeleton 由单个 paired fragment 定义局部、可延展的计算边界
- pathlets、coverage 和 typed connections 构成最朴素的稀疏表示
- paired linkage、insert size、flow、copy number 和其他 constraints 可作为插件
- hypothesis search 首先最小化 genome 数量
- short-read 无 linkage 组合以等价类保存，而不是形成 genome 笛卡尔积
- sphere flow changes 可用于比较多 genomes 与单 genome 多 copies

完整定义见 [K-mer sphere](kmer-sphere.md) 和[最少假设推断](minimum-hypothesis-inference.md)。

## ❌ 当前不支持的结论

| 未获支持的结论 | 原因 |
| --- | --- |
| HelixAtlas 是通用 terminal-strain classifier | V6/V6b identity scope 不稳定；V19 只支持两个 neighborhoods |
| V21 stack 已经可以替代 V19 | V21g、V21k、V21q 均未完成资格晋级 |
| 任意局部 bubble 都是目标菌株证据 | major-only、repeat、error controls 多次产生局部 alternatives |
| paired linkage 能恢复完全未观察的路径 | 文档明确区分 missing observation 与 solver failure |
| V21y 解决一般 copy number | V21y 只测试受控双拷贝 repeat fixtures |
| V21y 的全部 fixture-derived gates 与 phase 机制可直接迁移到天然 repeats | V21z.2 用新基因组 + 正确几何 + 重新推的门仍失败 4/26：天然 carrier 内部歧义导致 major-only alternate events、truth 缺失与非唯一 |
| sphere-flow 优于成熟 aligner 或 assembler | 尚无完成的外部统一 benchmark |
| 稀疏 sphere 已实现低于 FASTQ 的存储成本 | V20R 是 fidelity-first baseline，派生 indexes 当前更大 |
| 当前 solver 已能求通用最少 genome 组合 | 仍是待实现和资格验证的目标模型 |

## 📦 生产边界

V19 当前生产契约为：

- release `1.0.0`
- HDE04/HDE06 neighborhood targets
- paired PE150
- reporting target-depth floor `>=0.5x`
- substitution error `<=2%`
- insert size `250`、`350` 或 `500 bp`
- context 为 `outside_background` 或 `opposite_neighborhood_10x`
- unsupported metadata 返回 `abstain_unsupported`
- malformed FASTQ 不产生科学结果

完整定义见 [release specification](../kmer-sphere-v19-production-release-spec.md) 和 [operator runbook](../operations/strain-caller-v1-runbook.md)。

## 📦 生产包络（F-ladder：组装 → 命名 → 丰度）

与 V19 neighborhood caller 平行的第二条生产工作线：真实宏基因组 reads 经 `int_unitigs`
组装、UHGG v2 面板命名、三档丰度估计。截至 2026-09-16，F27 首次把立项时的 F3 验收
（真实未知组成样本端到端）跑通。以下全部为 **revealed development**，`qualification_claimed`
仍只覆盖 P4 双基因组包络：

| 结论 | 成熟度 | 主要来源 |
| --- | --- | --- |
| 真实未知组成样本 ERR16080110 端到端归因：500k reads → 4097 unitig，3331 面板，nameable 的 90.7% 归因 | development passed | [F27](../production-f27-real-end-to-end-findings.md) |
| genome-size 归一化修正 F27 的 unitig-count 丰度偏倚 | development passed | [F28](../production-f28-normalized-abundance-findings.md) |
| 1M reads 恢复低丰度种：exact 种 68→106，纠正 Bacteroides fragilis 低估；同时暴露 int_unitigs 超线性（2× reads → 6× 时间） | development passed | [F29](../production-f29-more-reads-findings.md) |
| int_unitigs degrees 阶段优化 2.16×（pred 集合 + outdeg 列表推导 → 单遍 Counter 计数），产物逐位一致 | development passed | [F30](../production-f30-assembly-optimization-findings.md) |

### 包络边界

- 「90.7% of nameable」是命名层归因率，不是样本全归因（低丰度种浅覆盖下不可组装，不在分母）
- 丰度先以 unitig 数计（F27），后做 genome-size 归一（F28），仍是「可组装覆盖度代理」
- `int_unitigs` 超线性未消除：F30 是常数因子优化，根因是错误 k-mer 在 `min_support=2` 下二次增长
- Veillonella 属是 near 档主体（近缘种共享 k-mer，种级难拆，诚实报多候选）
- 参考面板 = UHGG v2 的 3331 合格子集

### 下一步

覆盖自适应 `min_support` 或 flow-based tip 剪枝（会触及低丰度种灵敏度，须单独 gate 验证）。

## 🧪 当前研究边界

以下仅追踪 V21 研究线边界；F-ladder 生产包络的当前状态见上一节。

最新文档状态是：

- V21q genome-disjoint qualification 失败，不能晋级
- V21r 将主要 narrow failure 定位到 raw evidence 与 admission rule 的交互
- V21t 能在 fully truth-edge-observable stratum 保留 10/10 truths
- V21w 验证每个 phase-informative fragment 的线性 margin contribution
- V21x 在预注册条件下救回 72/96 个被 marginal evidence 误排的 truth combinations
- V21y 在文档记录的 carrier-boundary fixture amendment 后完成 accepted replay，修复 multi-coordinate fragment phase quotient defect，25 个开发与回归 gates 通过
- V21z 原冻结审计 4/26 gates 失败；透明 post-outcome 诊断发现 runner 的 realized insert 随 repeat length 变为 L+90/L+80。仅修正 read starts、保持 panel/gates/pipeline 不变后，observability 与 informative convergence 两门恢复，12/12 informative rows 全部 truth rank 1 且唯一。placement 分配 9 > 冻结 4 与 unique total-margin 必须恰为 +1 两个二级契约仍失败；核心 max/OR phase mass 保持 ≤1、单次求值；非资格验证，V19 基线不变

## ⚠️ 当前主要风险

1. 低深度下 truth edges 或 replicated factors 根本未被观察
2. repeat copies 共享 sphere identity，但坐标和 copy identity 不可直接获得
3. local path score 可能被错误解释为 strain presence
4. development mechanism fixtures 与自然基因组泛化之间仍有差距
5. Wiki 核心语义虽已校准，但尚未逐项完成代码核验与全部历史 claim 复核
6. F-ladder：`int_unitigs` 超线性使更大 reads 不可行（F30 仅常数因子优化，根因未除）
7. F-ladder：丰度仍是「可组装覆盖度代理」，浅覆盖低丰度种被系统性低估
