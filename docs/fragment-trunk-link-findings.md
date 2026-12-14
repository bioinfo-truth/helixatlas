# PE150 连续主干与单端连锁修复

原 24 个真实窗口中，旧方向入口只能找回 93 个已知正确放置中的 17 个。修复后找回 **93/93**。旧方向入口能由参考核对的全部 36 个放置也全部保留，其中 17 个与上述 93 个重合。增量 76 个中，35 个在正确坐标只有一端登记了方向，41 个经过主干延展后两端都能登记。外置盘保存全部发现、逐分子证书、未决假设与独立比对。[实验方案](fragment-trunk-link-protocol.md) · [计数汇总](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_trunk_links_v3/summary.json)

## 证据怎样流动

1. 从 seed 的有向 38-mer 定义局部查询范围。整批输入中直接命中的双端序列组，再提供一层查询词。形态识别先确定共享段的汇入和分出，随后登记两个方向、各自起点及观测来源。完全相同的双端序列共享结构计算，输出保留物理分子 ID。
2. 当只有一端能确定方向和起点时，保留这条 read 以及另一端允许的起点范围。一个读端在第一层只有一种方向和起点，与 seed 的实际重叠全部相容、且有共享段外的证据，就能为另一条 read 提出相邻位置。保留两端都已观测定位和由本对 reads 的重叠提出的位置，并单列交汇处的其他接法。区间中可能包含的离散 insert 限制由同一份文库几何继续约束。
3. 在已有一个读端方向相合的分子上核验两个实际的配对锚点。核验可以直接定位缺失的另一端，也可以沿有双端证书的其他 fragments 完成定位。一个未确定归属的中继可提出假设；它单独支持的下游位置保留为待解。若某个位点存在不同分支，有可区分共享段的位置证据时仍允许核验其局部坐标。只有共享内部的证据不足以确定走哪条臂。
4. 先保存可直接追溯到 seed 的短证书。多轮查证耗尽预算时，输出这些已有证据、未决候选及资源未解状态。单一局部证书仍然条件于 seed 框架，不能证明全局唯一。

理想对照中，单端中继给另一个 fragment 提出了 `(240, 306)`。中继的另一端尚无定位时，这个坐标只出现在条件候选中。加入两个起点错开的配对后，新观测形成从 seed 到目标的三层证书，同一坐标进入核验结果。测试还覆盖不同起点备选、反向表示、重复物理 ID、源自不同臂的读法、资源耗尽时的部分结果。[机制回归](../tests/test_fragment_trunk_links.py)

## 真实窗口及失败版本

| 冻结窗口 | 已核验的窗口–分子放置 | 独立参考一致 | 参考相悖 | 参考无法核对 | 多轮核验耗尽预算的窗口 |
|---|---:|---:|---:|---:|---:|
| 原 24 个窗口 | 206 | 116 | 0 | 90 | 4 |
| 另选 24 个 seed | 37 | 37 | 0 | 0 | 0 |

附加 seed 在两份原冻结清单的筛选池中按预定哈希取样，与原 24 个 ID 无重叠。两个批次共享文库和 FASTQ 切片。两批的发现入口均仅读取 PE150 输入、文库几何和 seed 清单。发现落盘后，按原面板对所有已报告坐标重新比对。原 4 个未查完的窗口都在给局部片段枚举可能的起点时耗尽预算。这 4 个窗口仍有 41 个直接支持的放置，不能将未搜索完的候选视为不存在。阶段 3 的独立资格状态沿用上一轮未通过的判定。[原窗口评分](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_trunk_links_v3/old) · [附加窗口评分](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_trunk_links_v3/new)

已知 seed `SRR12324253.2160634` 的读法是 A→共享 42 bp→G；先前误接的 `SRR12324253.1978508` 是 G→共享 42 bp→A。修复入口保存了两种实际读法，未报告该分子在 seed 附近的坐标。另一个窗口有 fragment 在正确局部坐标上确实走不同的分支，也得以保留。

首版将“可继续延展”直接作为坐标候选评分，恢复 58/93，但产生 6 个可核对错位。其中 5 个沿同一条未获双端定位的中继传播。加上配对证书后恢复 93/93，6 个错误均未获支持，但 4 个复杂窗口耗尽预算时丢掉了原可直接证明的结果。最终版把短证书保存提前，全部 36 个原方向入口已核对的坐标都保留下来。原始失败及中间回放均单独保留。[首版结果](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_trunk_links_v1) · [中间验证](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_trunk_links_v2/old)

固定 32 个序列组将物理配对从 32 增至 2,048，主干识别均访问 14,464 个局部状态位置，首次方向核对均为 159 次，延展方向核对均为 1,084 次。配对证明工作从 12,734 次变为 13,194 次，深度增加时还需保留物理来源。不同起点、不同分叉和真实深度增加的整体成本仍需分别测量。[深度对照](/Volumes/Data/helixatlas_data/stage3_benchmarks/validation/fragment_trunk_links_v3/depth.json)

## 可复现入口

设 `STAGE` 为外盘的 `stage3_benchmarks`，`OUT` 为新目录。现有方向入口的 `--register` 运行本轮修复，`--direct-only` 重放旧方向基线。输出中的 `evidence` 保留各端的来源和范围，`contacts` 保留其他穿行方式，`conditional_placements` 保存主干提出的完整假设，`placements` 和 `paired_proofs` 保存通过双端核验的位置与依据。

```sh
.venv/bin/python -m scripts.fragment_strand_directions "$STAGE" "$OUT/old" --register
.venv/bin/python -m scripts.fragment_trunk_validation score "$STAGE" "$OUT/old"
.venv/bin/python -m scripts.fragment_trunk_validation discover "$STAGE" "$OUT/new" --additional
.venv/bin/python -m scripts.fragment_trunk_validation score "$STAGE" "$OUT/new" --additional
```

最终源码重放两个批次，48 个窗口的放置及其原始证书逐项一致。673 项单元测试通过；默认 PE150 主线剔除计时字段后与上一轮冻结结果一致。
