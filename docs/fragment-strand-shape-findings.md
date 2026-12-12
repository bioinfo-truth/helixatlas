# 从有向轨迹到 fragment 候选的 PE150 开发复验

**已知误接处的原始 reads 足以区分两种局部穿行方式。** 两个入口均在提出 seed 相对坐标前分析有向观测。第一个用有向 k-mer 状态的汇入与分出识别共享段，第二个在投影点云上比较其两侧的切向。当前结果属于已揭示的 wave2 开发集，第 3 阶段仍未通过独立资格验收。[冻结口径及追加实验时间顺序](fragment-strand-shape-protocol.md)

## 那两条“丝线”在什么地方分开

在 seed `SRR12324253.2160634` 的 219 个有向 38-mer 状态上，整批筛选后输入有 31 个物理配对命中查询区域，分属 30 个双端序列组。程序从实际邻接中找到一段 42 bp 的共享序列，两侧分别出现 4 种进入碱基和 2 种离开碱基。共有 10 个双端序列组、11 个物理配对触及该交汇。5 种两侧组合有单条 read 跨过共享段的直接支持。

| 局部读法 | 进入碱基 | 中间共享段 | 离开碱基 | 观测到此读法的物理配对 |
|---|---|---|---|---:|
| seed 的读法 | A | 同一段 42 bp | G | 1 |
| 先前误接的 fragment 的读法 | G | 同一段 42 bp | A | 3 |

另外两个支持 G→A 的分子各只能给其中一端确定局部起点。三个分子的身份已保留，完整双端起点计数仍只可使用实际确定的部分。原来的“38 bp”是旧放置证书中的单个匹配长度；42 bp 来自新算法按实际相邻状态识别的连续共享段。独立参考已将这两对 reads 放在相距约 605 kb 的位置。此次形态算法直接读出它们穿过共享段时两侧的区别，未估计远端坐标。这些局部读法也不提供菌株数或拷贝数。[逐分子的形态发现](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_strand_shape_v1/fresh_53_replicate.shape.json) · [原始错位证书](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_stage3_branch_acceptance/wave2/determinate_mismatch_trace.json)

## 接法怎样随观测收缩

在随机生成的 PE150 对照中，两种来源共享连续的 164 bp，起点自然错开。只看到各臂时，2 入 2 出结构有两种最少接法；增加两条跨过共享段的配对证据后，只剩与生成真值一致的一种。164 bp 超过单条 read 长度，约束来自同一 fragment 的两端。82 bp 对照有单 read 直接跨越。稀疏臂只有一个物理分子时仍保留其接法；单侧缺失时未报双侧交汇。64 个小型随机约束集合的全部最少解与独立子集穷举一致，另外核对了表示顺序、反向、重复 ID、准确起点及预算未解。[合成结果](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_strand_shape_v1/synthetic.json) · [补充对照](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_strand_shape_v1/extra_controls.json)

点云入口分别在 16、32、48 维投影中拟合读内连续位移的局部切向。在 164 bp 的对照上，三视图在共享段内部看到了同一方向，在左边沿看到了两种进入方向，在右边沿看到了两种离开方向。在真实错位处，两分子共有 5 个可比较的有向 38-mer 状态，其中 1 个状态在两侧、三视图均可区分，另 1 个的两侧可区分但还有一端方向未解的备选。5 个状态来自同一共享段，不计作 5 个分子。原 93 个正确放置里，84 个在 seed 和目标之间有可比较的共享状态，其中 79 个至少在一处两侧均对齐，3 个至少在一侧出现方向差异。真实邻域也能有分叉，不能把任一局部方向差异直接当作空间远离的判据。[方向对照](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_strand_shape_v1/ideal_directions.json) · [真实窗口方向记录](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_strand_shape_v1/fresh_53_replicate.directions.json)

## 全部 24 个窗口的坐标核对

发现输入为之前冻结的两个去接头 PE150 切片，按原筛选分别纳入 301,706 和 302,952 个物理配对。发现输入只有 reads、seed 与文库几何，发现文件写完后使用原参考面板重新比对两种入口各自的全部候选。计数单位为窗口中的物理配对放置。

| 入口 | 找回原 93 个参考正确放置 | 本次总放置 | 与参考相符 | 与参考相悖 | 参考无法核对 |
|---|---:|---:|---:|---:|---:|
| 双侧交汇处的同一接法，且可定位双端 | 1 | 9 | 4 | 0 | 5 |
| 两端各有三视图双侧对齐的状态，且配对几何相容 | 17 | 58 | 36 | 0 | 22 |

两者均未提出已知的那个错误放置。交汇入口在 10 个窗口中发现 24 个双侧交汇。原 93 个正确放置里，有 73 个所在的窗口没有这种交汇，11 个与 seed 未共同触及已识别的交汇，7 个共享接法但坐标尚未恢复，1 个在 seed 查询词可及的观测之外，余下 1 个重现。[覆盖拆解](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_strand_shape_v1/coverage.json) · [形态及评分文件](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_strand_shape_v1) · [方向候选及评分](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_strand_shape_v1/directional_placements)

几何候选仍然需要交汇的接法约束。在 164 bp 理想共享段上，两个不同来源在中段沿相同方向，方向入口也为它们提出相容的近端摆法；两侧实际连锁能保留不同的穿行方式。短距离切向负责提出候选，跨段观测决定可区分的接法，数据不足时保留备选。当前两个探针分别给出这些证据，本轮没有验收统一的 caller。

## 计算边界

- 固定 32 个双端序列组，将物理配对数从 32 加密到 200,000。交汇识别仍访问 14,464 个读内状态位置，核对 32 组读段与交汇的关系，做 6 次接法组合检查。读入及按物理 ID 展开输出的成本随深度增加。
- 同一结构上增加不同起点，序列组从 32 增到 192。接法检查仍为 6 次，组与交汇的核对从 32 增至 192。当前按双端序列等价复用，尚未达到所有自然加深场景中核验成本都只由形态决定的目标。
- 保持 32 个分子，把等数入臂与出臂从 2 增至 3、4。在没有相位证据时，最少接法数分别为 2、6、24，组合检查分别为 6、84、1,820。分叉确实会增加求解成本。
- 当前方向测量需要在原始有向序列上共享至少一个完全相同的中心 38-mer，使用其两侧最多 8 步。对于无精确中心匹配、未观察到侧翼、中心之外还有远距离歧义或不同菌株只在很远处分开的情况，本轮不能给出完整归属。重复加深的计数实验针对有向图探针，未对三投影端到端运行做 20 万条的复杂度声明。

## 复现

设 `STAGE` 为外置盘上的 `stage3_benchmarks`，`OUT` 为新目录，使用项目的 Python 环境。输出使用独占创建以保留历史实验。

```sh
.venv/bin/python -m scripts.fragment_strand_shape_validation synthetic "$OUT"
.venv/bin/python -m scripts.fragment_strand_shape_validation extra "$OUT"
.venv/bin/python -m scripts.fragment_strand_shape_validation discover "$OUT" --stage "$STAGE"
.venv/bin/python -m scripts.fragment_strand_shape_validation score "$OUT" --stage "$STAGE"
.venv/bin/python -m scripts.fragment_strand_shape_validation coverage "$OUT" --stage "$STAGE"
.venv/bin/python -m scripts.fragment_strand_directions "$STAGE" "$OUT"
.venv/bin/python -m scripts.fragment_strand_directions "$STAGE" "$OUT/directional_placements" --direct-only
.venv/bin/python -m scripts.fragment_strand_shape_validation score "$OUT/directional_placements" --stage "$STAGE"
```

666 项单元测试通过，其中两项新增回归覆盖单侧分叉与投影下的重合歧义。默认 PE150 主线输出去除计时字段后与上一轮冻结结果一致。两个新入口均可单独运行，本轮未切换生产入口。
