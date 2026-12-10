# M1.3 局部重复回路的双端片段约束

夹具使用公开任意合成的 PE150 序列。每个查询用一对原始 mates 作为种子，要求种子及该窗口登记的其他片段各自拥有至少一个相容放置组合。夹具先登记回路入口、单圈及两个出口，再核对片段证据。主对照始终以 `short` 为种子，由新增的 `flank` 片段把约束从入口附近扩展到出口。多放置对照以回路内部的 `multi` 为种子。这个实验的结构范围是登记的局部回路，环状基因组判定、完整形态、整样本、参考库与封存盲评留待各自阶段。 [Refs #155](https://github.com/bioinfo-truth/helixatlas/issues/155) · [上游 #154](https://github.com/bioinfo-truth/helixatlas/pull/154)

## 入口与冻结输入

```sh
fixture=tests/fixtures/repeat_loop
evidence=results/issue-155-repeat-loop
mkdir -p "$evidence"
"$HOME/.local/bin/uv" run --frozen python -m helixatlas_sphere.repeat_loop \
  "$fixture/manifest.json" > "$evidence/prediction.1.json"
"$HOME/.local/bin/uv" run --frozen python -m scripts.repeat_loop_reference \
  "$fixture/manifest.json" "$fixture/registered.fasta" > "$evidence/reference.1.json"
gzip -dc results/issue-155-repeat-loop-evidence.json.gz | cmp "$evidence/prediction.1.json" -
"$HOME/.local/bin/uv" run --frozen python -m unittest discover -s tests -p test_repeat_loop.py -v
```

[manifest](../tests/fixtures/repeat_loop/manifest.json) 固定方向与跨度条件、片段组成、已登记搜索空间和每例遍历上限。确定性[逐例证据 JSON（gzip）](../results/issue-155-repeat-loop-evidence.json.gz)记录每个相容及排除解释。独立参考逐条读取[冻结候选 FASTA](../tests/fixtures/repeat_loop/registered.fasta)和原始 FASTQ，遍历每个 150 bp 窗口的两个方向，逐对计算放置限制，并用原始子串独立核验实测转移。参考保留完整合法集合及预算内合法集合。验收逐项比较候选序列、几何、放置组合、排除原因、原始区间、实测转移及合法零观测转移。

合成夹具的一圈是 229 步。入口是 263 bp 前缀末端的 31-mer，起点偏移 232。候选覆盖 1–3 圈及 A、B 两个出口，各自延伸 250 bp。两端均为固定 150 bp，源于公开 `2/A` 路径。三个片段的路径起点组合依次为 `short` 的 107／149、`flank` 的 39／758 以及 `multi` 的 272／306。A、B 的相同相对偏移分别容纳 `flank` R2 的反向和正向放置，使方向和跨度可以分别验证。重放夹具把 `short`、`flank` 的成对记录逐字附加到原 FASTQ。

## 坐标、证据与停止条件

- 候选和读段使用各自的零基、左闭右开碱基坐标。路径上起始于偏移 `i` 的 k-mer 对应第 `i` 个状态，`entry_offset` 及 `exit_offset` 分别是首次及离开回路前最后一次访问入口状态的偏移。展开路径步骤总数为路径序列长度减去 `k`。
- `orientation` 记录两条原始读段相对候选正向的方向。FR 要求 R1 正向、R2 反向，且 R2 路径起点不早于 R1。允许 mates 重叠。`any` 是去掉方向限制的对照。沿路径位移 `r2_minus_r1_start_steps` 是两端路径起始 k-mer 的偏移差，保留符号。
- `library_span_bp` 是实验登记的文库允许外跨度。`observed_span_bp` 是夹具预先登记的单片段外跨度观测条件。`null` 表示该条件停用。候选外跨度为最早端点到最晚端点的碱基长度，分别与两组闭区间核对。对应的 `outer_path_steps` 是候选外跨度减去 `k`。例如 `flank` 的相容两端为 `[39,189)` 和 `[758,908)`，起点相差 719 步，外跨度 869 bp，覆盖 838 步。
- `placement_indices` 引用该片段各自的 `mate_placements` 行。每行通过 `read_index` 回到 `raw_reads` 的原始序列、质量和逐位有向 k-mer 编码。方向视图的读段内区间 `interval` 对反向放置按 `[150-end,150-start)` 转回 `original_interval`。`path_interval` 使用候选坐标。边证据同样引用原始读段区间。边表覆盖已尝试路径的所有合法转移，包括后来被配对约束排除的候选。`legal_unobserved` 单列两个方向视图均无读段跨越的边。
- 每个解释记录所有片段的相容性、缺失端或失败的组合。每个相容片段按身份对该解释贡献一次支持。多个组合属于同一身份，重放只增加输入序号；真实分子独立性及不同起点的群体推断需要后续文库证据。相容候选相对于本实验的二值配对约束组成同一等价类，类中遍历次数、出口及放置分别保留。
- 完成登记目录后，多个相容候选标为结构未决，零相容候选标为冲突。遍历上限裁掉任何已登记候选即为资源未决，返回已尝试的相容集合。此时多个已知相容候选仍是结构未决，单个或零个存留的结构状态为待定。候选上界只覆盖登记目录，开放图遍历与目录外的推断留待后续。

## 实际复用

| 固定版本 | 在 M1.3 的用途 |
| --- | --- |
| #154 基线 `c0790c7e150769f0448afdd3e19118eec60ac38c` | 直接调用 `_read_pairs`、`_replay_view`，复用配对去重、原始有向路径、精确放置及原始区间。把其显式段查询的精确匹配提为 `exact_segment_starts`，读段与候选路径共用同一前缀核对。 |
| [V21f2 有序遍历](kmer-sphere-v21f2-ordered-traversal-findings.md)，`72d3b9d6d36b8c78fed5cd22fe325d92aa691431` | 沿用连续有向顺序和精确跨圈读段可约束圈数的契约。历史 beam、质量评分及复现实验作为对照。 |
| [V21f3 片段约束](kmer-sphere-v21f3-pair-constraint-findings.md)，同上 | 沿用双端备选位置、FR 顺序、固定读长下起点差加读长即外跨度的几何契约。历史最优锚、分布似然及排名作为对照。本阶段逐放置穷举并返回硬约束合法集合。 |

历史提交与基线中的两个实验模块及各自根测试逐文件 diff 为空。历史模块作为契约来源与根回归使用。

## 验收记录

| 场景 | 状态 | 结果 |
| --- | --- | --- |
| 方向和跨度 `direction_and_span` | 通过 | 只留 `2/A`。入口 232、退出 690。FR 排除同跨度的 `2/B`，869 bp 排除 FR 的 `1/A`（640 bp）及 `3/A`（1098 bp）。 |
| 单因素 `orientation_only`、`span_only` | 通过 | 分别保留 `1/A, 2/A, 3/A` 及 `2/A, 2/B`，两例均结构未决。 |
| 短跨度及去区分性证据 | 通过 | `short_span` 实际移除 `flank`，192 bp 的种子保留 6 解。`no_flank_geometry` 保留同一 `flank` 记录并停用其方向和跨度，亦保留 6 解。 |
| 多放置 `multiple_placements` | 通过 | 6 解及结构未决。3 圈候选的两端各 3 处，9 个双端组合中 5 个相容，片段支持数为 1。 |
| 重放及回链 `replayed` | 通过 | 主例两片段各重放一次，支持数仍为 2。逐解释、原始读路径、放置及转移与主例一致。主例验证 467 种实测边和 494 种合法零观测边。 |
| 资源边界 `resource_limit` | 通过 | 只试 1 圈两出口，4 个候选待查。虽仅 `1/A` 存留，仍为资源未决、结构待定。独立完整穷举还找到 `2/A, 3/A`。零预算附测同样结构待定。 |
| 冲突与缺失 | 通过 | `span_conflict` 的冻结观测幅度为 193 bp，发现零解。另验证独立文库条件失败及候选缺失一端时分别记录原因。 |
| 复跑与证据 | 通过 | 主入口和独立参考各三次逐字节一致，换用哈希种子 4 的进程追踪复跑亦一致。M1.3 比较未发现误排、假唯一或回链失败。 |
| 受信项目检查 | 通过，含 1 项未运行 | 共 588 项，587 通过，`test_materialized_panel_reproduces_frozen_loci` 缺 V21z 6/6 FASTA 而跳过。 |
| 根回归和 #154 入口 | 通过 | 有序遍历、配对约束、质量似然 16 项通过。#154 topology 入口查询 `ATGC`、`AACTGGA`、`CTGGATC`，比较视图访问次数分别为 0、0、1。 |
| 项目默认入口 `scripts.fragment_ideal_validation` | 未运行 | `git ls-tree` 确认固定基线缺 `scripts/fragment_ideal_validation.py`，历史 `72d3b9d6d36b8c78fed5cd22fe325d92aa691431` 含该文件。 |
| 跨夹具泛化及真实分子独立性 | 证据不足 | 当前数据包含一个登记回路和合成配对标识。 |

## 工作量、资源及复核

九例累计读取 29 条配对记录，其中 17 条属于查询窗口。窗口内逐例计数合计 15 个去重片段、3,600 个原始状态访问。逐例展开共 50 个候选，访问 46,592 个候选状态，核对 176 次前缀命中并保留 176 处精确 mate 放置，检查 104 个双端组合。九例的工作量在确定性输出的 `work` 中逐项记录。

在 `dr-who-server`（Linux 7.0.0-38-generic、Intel i9-13900HK、CPython 3.13.15）测量就绪环境中每次新启动进程的端到端墙钟和峰值 RSS。GNU time 计入启动、导入、输入读取、构建回放、枚举及 JSON 写出。环境准备、追踪、断言及磁盘同步在计时范围之外。单独的 `strace -f -e trace=%process` 未记录子进程创建，两入口各用一个进程，RSS 使用内核进程高水位。

| 入口（各处理九例） | 墙钟（s） | 峰值 RSS（KiB） |
| --- | --- | --- |
| 实现 | 0.40 / 0.39 / 0.40 | 115496 / 115168 / 114908 |
| 独立穷举 | 0.10 / 0.10 / 0.10 | 16724 / 16836 / 16616 |

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for trial in 1 2 3; do
  export PYTHONHASHSEED="$trial"
  /usr/bin/time -f 'wall_seconds=%e peak_rss_kib=%M exit_status=%x' \
    -o "$evidence/prediction.$trial.time" .venv/bin/python -m helixatlas_sphere.repeat_loop \
    "$fixture/manifest.json" > "$evidence/prediction.$trial.json"
  /usr/bin/time -f 'wall_seconds=%e peak_rss_kib=%M exit_status=%x' \
    -o "$evidence/reference.$trial.time" .venv/bin/python -m scripts.repeat_loop_reference \
    "$fixture/manifest.json" "$fixture/registered.fasta" > "$evidence/reference.$trial.json"
  cmp "$evidence/prediction.1.json" "$evidence/prediction.$trial.json"
  cmp "$evidence/reference.1.json" "$evidence/reference.$trial.json"
done

"$HOME/.local/bin/uv" run --frozen python -m unittest discover -s tests -v
"$HOME/.local/bin/uv" run --frozen python -m unittest -v \
  test_kmer_sphere_v21f2_ordered_traversal test_kmer_sphere_v21f3_pair_constraints \
  test_kmer_sphere_v21d_quality_likelihood
```

确定性 JSON 的 SHA-256 为实现 `e6d749da34c115bfe86906f23cfdaac87eaf83bc330d064d6bf3b59e6e101a8d`，独立参考 `6443e0d524c463699d7b2968233222bf465f68b154f43c94420fc79c2eddb9cb`。工作树的 `results/issue-155-repeat-loop/` 保存三次原始时间读数、进程追踪、逐例 JSON、`sha256.txt`、受信检查日志、历史回归日志及 #154 回放。来源会话 `8be927ed-cf93-4c7d-9b27-f81c77223577`，团队原生任务 `14e8c219-1c97-4a25-a18c-c2103680ded7`。
