# 生产包络 — F31 int_unitigs 超线性根除（局部一致性过滤）gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

F29 暴露 `int_unitigs` 超线性：500k→1M（2× reads）组装从 60min 涨到 5.9h（~6×）。F30 已做
常数因子优化（degrees 阶段 2.16×，产物逐位一致、578 tests 全绿），但根因未除：错误 k-mer
在 `min_support=2` 下二次增长（覆盖率翻倍 → 错误 k-mer 出现 ≥2 次的概率近似平方），
`nodes_surviving` 超线性膨胀，degrees+traversal 时间随之上扬。

F30 提议两条方向：覆盖自适应 `min_support` 或 flow-based tip 剪枝。本 gate spec 冻结两者的
共同前置诊断，并把实现收敛到「局部 count 一致性过滤」这一更精确的杠杆：错误 k-mer 是局部
count 离群点（count 远低于其真邻居），低丰度种真 k-mer 与邻居 count 一致，二者在**相对 count**
上可分，而全局阈值不可分（浅多样宏基因组 64.5% k-mer 是 singleton，count 本身不携带归属结构）。

## 材料（frozen）

- reads：`data/ncbi/production_f3_metagenome/meta_R1.fastq.gz`，reservoir seed 7。
- 诊断规模：**300k reads**（post-F30 约 11 min），不跑 1M。
- 基线：F27（500k，4097 unitig / 68 exact）、F29（1M，9456 unitig / 106 exact）缓存与 JSON。

## 方法（frozen）

1. **可分离性诊断（Step 0）**：在 300k reads 上，对每个 `weight≥1` 节点量测
   `(weight, max/min 邻居 weight, 是否最终落入 ≥500bp unitig)`，回答错误 k-mer 与低丰度种
   k-mer 在「weight / 邻居 weight」比值上可分到什么程度，并标定 β 的可行区间。
2. **局部一致性过滤（Step 1）**：在 `int_unitigs` 增加局部相对判据（默认关闭、可回退）：
   `keep(x) = weight[x] ≥ min_support AND weight[x] ≥ β · max_neighbor_weight(x)`
   （β 由 Step 0 标定，预计 0.1–0.25）。O(edges) 单遍、零新增内存（复用现有 `weight`+`succ`）。
3. **命名回归**：复用 F28/F29 的 `_name` 分片 3331 命名，产出三档 + genome-size 归一丰度。

## Gates

| gate | 内容 |
| --- | --- |
| G1 无回归（mock） | 无错误 mock reads 上，过滤后输出与 `min_support=2` 基线一致（真 k-mer 全保留） |
| G2 保低丰度 | 1M reads 下 exact 种 ≥ 106（F29 基线），或明确声明并冻结可接受的折损下限 |
| G3 时间 | 2× reads（500k→1M）组装时间 ≤ 3×（基线 ~6×） |
| G4 诚实 | `qualification_claimed=false`；报告 β 选择、被剪节点数、低丰度折损与剩余超线性 |

## 诚实边界

- 局部一致性假设「错误 k-mer 的邻居是高频真 k-mer」在极低覆盖区（连真 k-mer 都是 singleton）
  不成立；那里的真 k-mer 本就不可组装，与当前 `min_support=2` 的边界一致，不新增承诺。
- 重复区真 k-mer count 高于邻居，天然通过；但重复 copy 数与低丰度种的区分仍是后续问题（不属本 gate）。
- β 是单一标量近似；若 Step 0 显示可分性不足，Step 1 判据需改（如中位数邻居、K 邻居背书），
  需另立 amendment，不事后改 gates。
