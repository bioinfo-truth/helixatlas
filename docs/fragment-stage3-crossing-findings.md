# 第 3 阶段交汇延展与局部分支复验

## 两种不同的定位歧义

上一版的 72 个盲测窗口揭示了 6 个坐标错误。在一种情形中，远端的一个配对分子与 seed 两端都共享短序列，但沿着其中一条 read 往两侧走，会遇到一段连在一起的高质量差异。在另一种情形中，一个 mate 确实位于邻域，另一个 mate 却被短匹配拉到错误的重复位置。第二种情形中，正确定位的那一端也无法证明另一端在交汇处沿哪条轨迹延展。[前轮验收](fragment-stage3-integrated-findings.md)

本轮把这些局部放置作为有条件的解释保存。在识别到的共享轨迹上，或在单靠另一端才完成定位的 read 上，程序沿携带差异的那条 read 检查完整重叠区。如果同一条 read 有两个以上 Q20 差异，且缺少在差异两侧重新接入同一轨迹的两个 38 bp 连续匹配区，就保留开放的来源假设。两条 reads 各自携带一个差异仍可作为配对分支证据。输出保留分子 ID、原放置、发生冲突的位置、相同的延展区间和原始证书。依赖一个开放放置的证书随之降为有条件的解释。

## 计算量用在哪里

从 seed 出发时，内部共享的 38 bp 锚点仍会提出所有可行的起点。向外延展时，已有的非 seed 证书要求两条 reads 在整个重叠区一致。这个重叠的左边界一定是其中一条 read 的起点。用两种方向的端点索引寻找这个重叠，可以跳过在同一条连续轨迹上反复扫描相邻 k-mer 的工作。原始配对、方向、全部合法 shift 和预算条件仍进入核验。[实现](../scripts/fragment_occurrence.py)

在 100 个固定随机小例上，两种搜索的完整物理放置和所有可共存的联合分配一致，旧入口的所有已核验单端位置均得到保留。工作计数合计从 131,396 降到 67,168。两个例子使用了不同的上游证书表达，对应的联合分配逐项相同。这个比较针对局部搜索，未计入读取 FASTQ 的时间。[对照明细](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_stage3_context_v2/randomized_index_equivalence.json)

## 独立材料

使用原两个文库中六个未用的连续切片，每个切片 36 万对 reads。按原重复、单端和稀疏分层预选共 72 个 seed，独立判定使用预先冻结的门槛。[冻结方案](fragment-stage3-crossing-protocol.md)

## 已揭示窗口回归

A、B、C 三批的 265 个参考正确位置全部保留，6 个确定错位退出了受支持结果，另有 46 个此前未核对的放置与参考一致。两个已知难分支窗口仍保有 98 个、1 个独立起点分支位点。inStrain 的 108 个正确位置、分支原始和清理条件下各 9 个、Treichel 的 4 个、此前主干回放的 116 和 37 个正确位置均保留。BL020 的 18 万、36 万对深度各恢复 11 个冻结目标位置，并排除了两个已知错位。扩查所有受支持位置，分别有 29、48 个与参考相符，其余 5、8 个无法核对。[回归核对](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_stage3_context_v2/final/replay_audit.json)

七个原先未解的窗口中，三个在原预算内完成。SRR12324251.2880220 的局部最少路径数为 7，未达到独立起点分支门槛。SRR12324251.2880534 的最少数为 5，在 3 个位点观察到两种碱基各由不同双端起点支持。SRR12324253.3240871 的最少数为 3，10 个位点具有这种支持。其余四个窗口保留为资源未解。以上都属于开发回归。[开发门槛](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_stage3_context_v2/final/development_gates.json)

## 独立验收结果

**第 3 阶段真实 PE150 局部推断独立验收通过。** D、E、F 三批各自满足原九项门槛。六份发现文件在首次参考评分前一并固定散列，逐窗和逐分子回放得到相同判定。独立性来自同两个既有文库中不同的原始 FASTQ 切片。默认 PE150 非计时字段与上一轮相同，679 项单元测试通过，72 个小型穷举和四套相位、稀疏分支对照通过。[三批九项判定](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_stage3_context_v2/final/independent_verdict.json)

| 批次（各 24 窗） | 局部求解完成 | 无获证邻居 | 资源未解 | 唯一位置参考一致 | 真位置在备选中 | 参考无法核对 | 确定错位 | 独立起点分支窗口 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| D | 11 | 13 | 0 | 162 | 0 | 84 | 0 | 4 |
| E | 12 | 11 | 1 | 88 | 1 | 34 | 0 | 2 |
| F | 11 | 10 | 3 | 204 | 0 | 75 | 0 | 3 |

每个受支持的放置按 seed 和非 seed 分子 ID 计数。三批合计，454 个唯一放置与参考相符，1 个分子保留了正确备选，193 个无法用独立参考核对。新批次受支持结果中无不同 contig 记录。另有 1,106 个窗口–分子组合只进入候选清单。其中部分分子在交汇延展核验中保持开放，D、E、F 分别为 59、32、35 个。三批分别有 4、8、3 个窗口实际发生可评分的重复或误接挑战。[候选及开放交汇计数](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_stage3_context_v2/final/conditional_counts.json)

- **远端误接。** F 批围绕 SRR12324253.4320959 提出过一个近端反向候选，坐标为 (18, 111)。独立参考将该分子 SRR12324253.4227303 放在约 5.58 Mb 外，方向也相反。它只在发现候选中出现。
- **保留等价位置。** E 批的 SRR12324251.4190756 在 seed SRR12324251.4320161 周围有 (89, 334) 和 (221, 334) 两个有证据的放置。算法保留二者，这个分子仍只计一次。独立参考支持后者。
- **稀疏分支。** D 批窗口 SRR12324251.3960010 有 13 个位点得到独立双端起点支持。在 seed 相对坐标 −91，A 和 T 分别由 11 组和 2 组高质量双端起点支持。这个窗口完成了局部求解，字面与质量条件下的最少路径数均为 5。[逐分支证据及核验](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_stage3_context_v2/final/independent_audit.json)

本阶段取得的是以 fragment 为中心的局部定位、歧义保留和分支推断资格。跨窗口菌株归属、基因组数量和拷贝数仍沿用[已有证据边界](fragment-real-pe150-checkpoint.md)。

### 重算

使用归档的三个批次目录，分别运行 `.venv/bin/python -m scripts.fragment_stage3_branch_summary <批次目录>` 可重算九项判定。发现入口为 `scripts.fragment_stage3_branch_validation discover --stage STAGE --material MATERIAL --output OUTPUT --case CASE`。独立重放应使用新的输出目录，全部发现封存后再对每个 case 运行同模块的 `score`。外盘保存独立原始切片、PE150 清理输入、清单、源码散列、分子证书、参考评分与核验脚本。[本轮归档](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_stage3_context_v2)
