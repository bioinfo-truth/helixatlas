# XT2 M1b #151 单映射 PE150 点对准备稿

公开开发面板含 **3 案、3 个有向点对、13 个物理 fragment、26 条 PE150 reads**。两臂未来消费同一个候选文件及其顺序、输入摘要、分母和约束。历史 `70/624` 仍属于第 05、06、18 轮，#140 的 `8,400` 仍是 fragment 放置目标。本稿保留已揭示的小面板、独立参考和待核定的[额度提案](resources.md)。[议题 #151](https://github.com/bioinfo-truth/helixatlas/issues/151) · [#149 固定审计](https://github.com/bioinfo-truth/helixatlas/blob/e4c32543ffe48960ee24e445af4a74d07882b994/docs/xt2-sphere-149-findings.md) · [固定路线图](https://github.com/bioinfo-truth/helixatlas/blob/6cf22e4db2f95f8fd798da3f52fc3a19764be746/ROADMAP.md#L165) · [固定协议 §4–6](https://github.com/bioinfo-truth/helixatlas/blob/54dcdf9ad5fccb668a1403a0c781d8ee2da79e10/docs/xt2-m1-m2-preregistration-draft.md#L71-L114)

## 预测契约

- `prediction/` 是可单独发给预测方的目录。[R1](prediction/R1.fastq) 和 [R2](prediction/R2.fastq) 以相同顺序保存匿名分子 ID、mate 和原始测序方向，质量为合成的 Phred+33 `I`。[queries.json](prediction/queries.json) 按不透明 ID 固定窗口、分子成员、seed、端点和原始 read 偏移。预测入口只打开这三个输入文件，使用 `--check` 时再读取 [candidates.json](prediction/candidates.json)。
- 本版为每个 case、点对和物理分子一次性独立抽取 96 位令牌，双端共用分子令牌。冻结对应表只在参考侧的生成脚本中。查询和候选按点对令牌字典序排列，两个 FASTQ 全局按分子令牌字典序排列，案内成员和对应点也按分子令牌排列，每个分子内依次列 R1、R2。排序键由令牌决定，seed 与查询方向由显式字段给出。
- 每案的物理局部域是一条有界线性 walk。seed 的 R1 位于坐标 0，FR 的 R2 反向互补后起于 200，外端 insert 精确为 350 bp。每个分子使用一个 `[s,s+350)` 放置，`s` 可取 `0..window_length−350`，两 mates 必须完全一致。给定窗口上界是玩具题的共同约束。窗口内各分子的备选放置可相互制约，所有相容放置共同组成观测等价类。窗口外的序列、替代 copy / genome 来源均超出本题可辨域。
- 每对查询以 R1 的 31-mer occurrence 为端点，偏移量以 0 为起点，区间右开。方向为 seed 正向；询问源锚点起点至目标锚点起点的相容有向路径，前向步数为 `1..33`，每步为合法单碱基 shift。域内完整邻接的肯定判断需求跨接观测；缺口内任意相容的补全仍是待核验的解释。当前入口生成预先提名的清单和点云，计算用于核对近邻的欧氏距离和严格名次。同距离并列采用相同名次。清单由设计端事先指定三对，覆盖失败类别的开发对照，适用范围是逐对诊断。
- `candidates.json` 包含每案所有 mates 的二维坐标、两个端点的方向与原始引用、映射版本和参数、逐文件 SHA-256、共同输入 SHA-256 与分母。共同摘要为 `a97fffa137bde3c63f778523412e50f415d5c4e9c0348c805677f7419dc49c21`，取 `R1.fastq`、`R2.fastq`、`queries.json` 的 SHA-256 字典，按键排序、两空格缩进并带单个尾换行，以 ASCII 编码后哈希。外层 [SHA256SUMS](SHA256SUMS) 锁定候选、参考和图的原始字节。
- 未来两臂的预测输出逐对携带 `pair_id`、`input_sha256`、候选文件 SHA-256、状态、允许解释和原始证据引用。状态预留 `supported_in_bound`、`excluded_in_bound`、`missing_bridge` 和 `resource_unresolved`。只有有界备选查全且全被排除时可输出 `excluded_in_bound`。完整核验后仍缺直接观测、且存在域内相容解释时记 `missing_bridge`。尚有未查状态可能改变判断时记 `resource_unresolved`，附计数、停止原因和已保留的备选。两类均留在分母。

## 固定映射

从 #137 固定回放中提取 `_sketch` 和 `PointCloud.__init__` 的逐 read 点计算，复用基线同源的 `vectorizers.oriented_kmer_codes` 和 `pilot.splitmix64`。每条原始 mate 使用 canonical 15-mers、SplitMix64 的列号和符号，构造 8,192 维 L2 归一化 CountSketch。固定 `np.random.default_rng(20261209)` 生成 `8192 × 2` 标准正态矩阵并除以 `sqrt(8192)`，向量右乘矩阵。以 Python 3.13.15 / NumPy 2.4.6 双精度计算，坐标序列化保留 12 位小数。预期跨 BLAS 浮点差异可在坐标绝对误差 `1e-12` 内单独核对；正式使用冻结文件字节及其实录哈希。距离由序列化坐标计算，名次分母为同案除源点外的全部点。方向由 raw occurrence 与 FR 约束提供，因为 canonical sketch 对反向互补不变。原 D 的切向、10 近邻、形态门槛及 C/D 推断均不参与此点计算。[固定实现](https://github.com/bioinfo-truth/helixatlas/blob/60fa7d7f9b9603d8d7fb1ec827a18034554ff8f5/helixatlas_path/xt2_m1_prototype.py) · [参数回执](https://github.com/bioinfo-truth/helixatlas/blob/60fa7d7f9b9603d8d7fb1ec827a18034554ff8f5/results/xt2_m1_dev_v3_input_receipt.json)

## 评分侧与图

![三案逐对点图](reference/points.svg)

各图为实际二维坐标，共用轴和等比例尺。圆点为 R1，叉为 R2，蓝圆与橙方分别为源和目标，蓝箭头为查询方向。折返信号用灰色点线按生成侧 R1 起点顺序连出，是点之间的索引导引。它只出现在参考侧图。预测侧 D 的两个未来条件均使用原始点与同一证据包。

| 点对 ID | 几何读数 | 生成关系 | 观测可辨范围、允许解释及依据 |
| --- | --- | --- | --- |
| `1b588f9914f9212fb7cf31e1` | `0.0198552442274`，第 `2/3` 近 | 真生成放置相差 33 步，留出两段 mates 未见的碱基。 | `missing_bridge`。目标 R1 可在 152 或 350–354，故有 1 种域内位置及 5 种超出步数界的位置。域内解释含 `[150,152)` 的 16 种桥序列，均给出同样的 PE 读段。五个远端放置也与相同 FASTQ 相容。全部保留，任何一种都不给额外证据票。 |
| `27011c2a496f3518ae19cd5b` | `0.0058992218513`，第 `3/13` 近 | 同一玩具 walk 的去程和近反向互补返程，中间由错开观测相连。生成端点相差 183 步。 | `excluded_in_bound`。域内 33 个候选起点各有至少一处 target R1 与固定 seed mate 的原始碱基冲突。唯一完整放置在域内窗口的 183 步处。此结果约束该 pair 的有界邻接，无需欧氏距离或待测路径距离。 |
| `bdb2afe71e1ad0ed0d33c8d5` | `0.0201904480535`，第 `5/7` 近 | 两锚点处于同一玩具 walk，前向相差 33 步。 | `supported_in_bound`。唯一整体放置为 33 步。独立分子 `5103cda0244d961a3d0d8df2` 和 `05d0cd5f2394a83a37cc2bd9` 的 R1 分别在原始 `[66,130)`、`[48,112)` 连续覆盖锚区 `[119,183)`，其 R2 与 FR 几何相容。两分子 R1/R2 起点分别为 `(53,253)` 和 `(71,271)`。 |

[reference.json](reference/reference.json) 以同一 `pair_id` 索引。`generation_relation` 保存合成来源、模板哈希、真实放置及相对步数。
`observable_scope` 和 `observable_verdict` 界定可评分问题与状态。`allowed_explanations` 每项保存全部分子的 R1 起点，R2 的正向起点恒为 `s+200`、原始方向为反向。`free_acgt_ranges` 内每个碱基可独立取 A/C/G/T，其余碱基由这些放置上的原始 FASTQ 唯一确定。每项表示一个完整有界解释族，包括窗口内所有自由后缀。`independent_bounded_start_conflicts` 和 `whole_bridge_witnesses` 列出可从原始 ID、mate 和偏移直接复核的冲突与跨桥读段。每个物理分子只在自己的放置解释中出现一次。若两个分子的双端起点相同，覆盖保留两分子，独立起点支持按同一坐标对计一次。

参考的穷举把集中在一个线性局部窗的精确 FR mates 逐分子放到所有合法起点。只在已观测碱基冲突时剪枝。每个相容的坐标组合固定已见碱基并允许自由区间任意补全，所以保留了该模型的全部合法 walk，无需读取隐藏生成模板。`audit` 直接从公开 FASTQ 和 queries 重算观察结果，既不导入映射入口也不读 `candidates.json` 或生成关系。逐候选评分可按该参考核对解释、证据及状态。

公开读段的重叠、配对、窗口大小和覆盖结构本身可以支持推断，也可能辨认这个小面板中的案例。参考 JSON、生成脚本、逐对表和图公开披露生成侧信息，保留的前版记录也可通过相同读段关联。本版匿名边界仅适用于 `prediction/` 及其预测入口，整个面板的用途为已揭示的开发回归。验证限于构造、映射和输入一致性，盲测与消融未运行。

## 复建与完整性

从仓库根目录运行，使用已锁定依赖。原始模板由 SHAKE-256 域分隔的字节确定（取每字节低两位映射到 `ACGT`）；折返从同一随机臂取近反向互补并作固定一碱基变动。全部是纯计算玩具序列，来源可复建，无真实生物体模板或功能设计。`build` 和 `plot` 可在新路径生成材料，`audit` 可在只有 `prediction/` 的父目录复算观察参考。

```sh
panel=benchmarks/xt2-sphere-151
uv run --frozen python -m scripts.xt2_sphere_151 "$panel/prediction" --check
uv run --frozen python -m scripts.xt2_sphere_151_reference "$panel" audit
uv run --frozen python -m scripts.xt2_sphere_151_reference "$panel" check
(cd "$panel" && sha256sum -c SHA256SUMS)

rebuilt=$(mktemp -d)
uv run --frozen python -m scripts.xt2_sphere_151_reference "$rebuilt" build
uv run --frozen python -m scripts.xt2_sphere_151 "$rebuilt/prediction" > "$rebuilt/prediction/candidates.json"
uv run --frozen python -m scripts.xt2_sphere_151_reference "$rebuilt" plot
(cd "$rebuilt" && sha256sum -c "$OLDPWD/$panel/SHA256SUMS")
```
