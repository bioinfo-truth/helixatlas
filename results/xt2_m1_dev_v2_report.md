# XT2 M1 开发原型：匿名双端读段的 C/D 逐例比较

本报告由一条命令生成。推断只读取 `synthetic/input`；评分参考由同一批匿名读段在
另一个 k 下独立重建并逐例穷举，未读取 evaluator、模板、生成脚本或来源标签。

```
uv run --frozen python -m scripts.xt2_m1_dev_prototype run \
    --package ~/workspace/helixatlas-benchmarks/mvp-dev-v1 \
    --out results/xt2_m1_dev_v2
```

## 1. 冻结输入与版本

- 案例 `xt2-mvp-dev-v1`，片段 1200 对，读长 [150]，质量编码 Sanger/Phred+33
- R1 `3597f73b7c6efffc82c68d7443db2b5848f43f8915550e6cab42ad97c02a4477`
- R2 `ac2e9526845ab50cb2e7f8fb7595d5f326952c01129de413985e8ba973fd895c`
- 版本：Python 3.13.15、numpy 2.4.6、提交 `fb7025a730ce`；全部参数见 `xt2_m1_dev_v2_input_receipt.json`
- 观测结构：10 个非分支段、8 条候选局部路径；插入长度实测 350（983 个片段），冻结区间 [325, 375]
- 配对与覆盖检查：1200 个唯一片段 ID，每片段 2 条读段；1200 个对象带精确放置见证

## 2. 什么可以被评分

| 对象 | 可否匿名评分 | 依据 |
| --- | --- | --- |
| 局部路径对象（该片段的相容放置等价类） | 可以 | 读段、配对几何与精确 k-mer 见证完全决定；参考侧独立穷举 |
| 源归属对象（模板 A/B） | 不可以 | 插入 350 远小于共享走廊 1802，没有任何片段观测到左右臂耦合 |

参考侧标定：唯一可辨 0、集合可辨 679、观测不可辨 521，分母 1200。本包没有唯一可辨对象：每个可判片段只确定一条臂，另一侧仍自由。

物理臂计数 151/181/165/182；两种左右臂配对的模板计数为 347/332、333/346。包 README 公布的 347/332/521 与其中一种配对完全吻合，也与参考侧的 679/521 相比较。这说明聚合数本身携带了生成侧的臂耦合，而读段没有。

D 在共享基础回放之上增加固定二维点云、局部切向与 `R1→R2` 向量趋势；参考重建在 k=25 下得到 8 条路径，到算法图的映射覆盖 1.00。

## 3. 逐对象预测与 C/D 转移

| 组 | 正确 | 误判 | 未决 | 评分证据不足 | 分母 | 可判准确率 | 全分母准确率 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| C | 679 | 0 | 521 | 0 | 1200 | 1.000 | 0.566 |
| D | 679 | 0 | 521 | 0 | 1200 | 1.000 | 0.566 |

新增正确 0，引入错误 0，正确转未决 0。C 与 D 消费同一份冻结回放（`replay_sha256` `28d76f8d78a3fe99…`），正确数差（D−C）为 0。各臂的完整预测哈希另见 `xt2_m1_dev_v2_replay_receipt.json`。

| C 状态 | D 状态 | 对象数 |
| --- | --- | ---: |
| set_asserted:2 | set_asserted:2 | 679 |
| set_asserted:4 | set_asserted:4 | 521 |

`set_asserted:2` 表示给出精确的 2 条路径等价类（集合可辨，本包 679 例）；`set_asserted:4` 表示共享走廊内保留全部 4 条竞争路径（观测不可辨，521 例）。
逐对象预测见 `xt2_m1_dev_v2_predictions_c.json`、`xt2_m1_dev_v2_predictions_d.json`，含每条路径的 r1/r2 偏移、insert 与见证计数；全部 1200 例都保留在文件中，没有省略阴性或未决。

## 4. 代表性等价歧义

- `pair00000`：2 条相容路径 `['P1.9.5', 'P2.9.5']`，原因 `multiple_observed_compatible_paths`。P1.9.5: r1=2930, r2=3130, insert=350; P2.9.5: r1=2974, r2=3174, insert=350。
- `pair00001`：4 条相容路径 `['P1.9.5', 'P1.9.6', 'P2.9.5', 'P2.9.6']`，原因 `multiple_observed_compatible_paths`。P1.9.5: r1=2204, r2=2404, insert=350; P1.9.6: r1=2204, r2=2404, insert=350; P2.9.5: r1=2248, r2=2448, insert=350; P2.9.6: r1=2248, r2=2448, insert=350。
- `pair00002`：4 条相容路径 `['P1.9.5', 'P1.9.6', 'P2.9.5', 'P2.9.6']`，原因 `multiple_observed_compatible_paths`。P1.9.5: r1=2130, r2=2330, insert=350; P1.9.6: r1=2130, r2=2330, insert=350; P2.9.5: r1=2174, r2=2374, insert=350; P2.9.6: r1=2174, r2=2374, insert=350。

2 路径示例的竞争来自完全没有被该片段观测到的另一侧臂；4 路径示例的两条读段都落在共享走廊，任何一条路径都给出同样的 read 见证与配对几何。两类都不存在能进一步收缩等价类的观测证据。

## 5. 共享回放、隔离与对照

- 共享候选服务：后端 `fragment-local-segment-index`（临时、可整体替换）在每次冷启动复跑中先于两臂生成一份按 seed/目标 ID 固定、与形态无关的有限回放。回放 `28d76f8d78a3fe99a854086be6b1075634fbf3d6a1250a72b6411fbdc185def0`，请求 `d7491a4b9fb85e493f34d3b9951ad8d28ed620fb287cf41aafecb22abdcb5ee6`，响应 `e99ac03ca2534ada203677efac4dfc6ceee21dadacf85a1294d422f273a96544`；目标 1200，目标序 `d0aa2cbe510a6ab808ca087c84f088c534254bfc54466bacc06c412cb41fe69d`。
- 两臂实际消费同一份回放：C 字段哈希 `caae90faac25d3c372f21c5515af5d7bd5fae94709fa39ea25d7ffec455042a4`，D 字段哈希 `5516c9093b726a19133449c8a913bfe5336acf753f9a0a839c7a76a92b17d468`。D 只额外读取共享基础视图与坐标所需的读段；坐标只在 D 进程内计算。
- 缓存：`disabled`；No cache: every cold-start replay generation computes each candidate request and verification response once from the frozen inputs. Nothing is reused across repeats or processes. The replay artifact is the only shared object; these fields make cache use explicit instead of implicit.
- 包内打开的文件：`SHA256SUMS, synthetic/input/R1.fastq, synthetic/input/R2.fastq`；两臂包内打开 无；意外文件 无。
- 复跑：回放 2 次哈希一致；C 2 次、D 2 次，回放哈希一致、不含运行指标的预测哈希一致。
- 共享预处理：输入校验、建图、候选请求与放置核验共 1200 个目标、4800 个候选请求、3442 个见证放置；不完整响应 0，缺项 0，截断请求 0，截断放置 0。
- 分臂计量边界：reads the frozen replay and runs the common decision only; no package read, graph build or placement verification；reads the same frozen replay, constructs its own point cloud, tangent and port centroids, then runs the common decision plus morphology ranking; coordinates stay inside the D process。
- 等价类保留：C 和 D 分别在 521 和 521 个观测不可辨对象上保留完整竞争路径，分母 521。
- 坐标交换对照：片段 `pair00000` 交换端口 [1, 2] 后，D 的最近候选 P2.9.5 → P1.9.5，C 的类别与预测哈希不变。D 的最终类别是否保持为 True。
- D 将形态首选作为收缩提议，按冻结核验中的完整相容集审查。逐目标 `morphology.decision` 记录拟议类别、完整核验类别、拒绝或采纳原因及最终状态。决定计数 {'shape_proposal_would_remove_compatible_paths': 854, 'no_admissible_shape_proposal': 346}。
- 无守卫的形态偏好：854/1200 个对象出现超过阈值的偏好，其中走廊内 273 个、集合可辨处 581 个；若直接断言即有 854 个无依据归属。共同核验保留所有未被排除的竞争放置。

## 6. 成本与计量

| 阶段 | 端到端秒 | 峰值 RSS (MiB) | 说明 |
| --- | ---: | ---: | --- |
| 共享回放（每冷启动） | 4.596 | 366.0 | 输入校验 0.031 s、候选生成+核验+基础视图 0.93 s |
| C（消费回放） | 3.667 | 348.7 | 读回放 0.118 s、判定 0.009 s |
| D（消费回放） | 4.299 | 352.7 | 读回放 0.128 s、嵌入 0.296 s、判定 0.388 s |

父进程总墙钟 37.1 秒（含冷启动复跑、独立搜索、参考重建与评分）。共享预处理的建图、候选生成与放置核验只在回放进程中计一次；两臂不再重复这些工作。D 的嵌入与形态排序只计入 D。

## 7. 独立搜索

每臂每目标最多 128 个计费单位。候选首次展开和每次实际核验各计 1，均从冷启动开始，使用同一局部后端、核验器和停止条件。C 按固定种子排序，D 依据端口形态及邻域配对向量排序。形态排序只在预算内安排核验。两臂核验顺序不同的目标有 1142 个。

| 组 | 正确 | 误判 | 未决 | 证据不足 | 分母 | 提议 | 展开 | 核验 | 计费 | 缓存命中 | 进程秒 | 峰值 RSS (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| C | 679 | 0 | 521 | 0 | 1200 | 4800 | 4800 | 4800 | 9600 | 0 | 4.02 | 366.9 |
| D | 679 | 0 | 521 | 0 | 1200 | 4800 | 4800 | 4800 | 9600 | 0 | 4.845 | 366.3 |

逐目标请求顺序、未访问候选、配对放置及成本账见 `xt2_m1_dev_v2_independent_search.json`。

## 8. 边界与缺口

- 单一开发案例：1200 个片段只来自一个位点结构，不能估计独立统计效应或置信区间。
- 按冻结目标层级，可判对象 679/1200。521 个走廊对象保留相容等价类。
- 源归属 A/B 在本包中不可匿名评分；包 README 的 347/332 是臂耦合已知时的投影。
- 这批数据上的完整核验已经确定相容类边界，形态无法凭投影消去仍相容的候选。该开发样例只报告一个结构案例。
- 共享回放只含请求、响应与基础视图，不含 D 坐标；D 坐标只在 D 进程内计算。
- 推断按 seed fragment 的两端锚点在共享段索引上扩展。窗口遇到未查邻接或超限时保留未决。独立搜索只比较同一局部候选空间的提议顺序，预算适用于送核的候选，局部目录另受路径上限约束。
- 正式判别门槛、独立结构家族及更一般的 copy/来源约束留待后续研究。
- measured/input 仅做通用 FASTQ 配对与格式检查，未参与任何推断。
