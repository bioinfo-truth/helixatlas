# M1.3 局部重复回路的双端片段约束

夹具使用公开任意合成的 PE150 序列。每个查询由一个双端种子定义初始窗口，每个相容的种子放置各自开启一个候选窗口。登记的其他片段可经重叠加入窗口并延展边界。夹具先登记回路入口、单圈及两个出口，再核对片段证据。主例以 `short` 为种子，由 `flank` 把窗口从入口附近扩展到出口。多放置对照以回路内部的 `multi` 为种子。实验范围是登记的局部回路。环状基因组判定、完整形态、整样本、参考库与封存盲评留待各自阶段。 [Refs #155](https://github.com/bioinfo-truth/helixatlas/issues/155) · [上游 #154](https://github.com/bioinfo-truth/helixatlas/pull/154)

## 入口与冻结输入

```sh
fixture=tests/fixtures/repeat_loop
evidence=results/issue-155-repeat-loop/window-repair
mkdir -p "$evidence"
"$HOME/.local/bin/uv" run --frozen python -m helixatlas_sphere.repeat_loop \
  "$fixture/manifest.json" > "$evidence/prediction.1.json"
"$HOME/.local/bin/uv" run --frozen python -m scripts.repeat_loop_reference \
  "$fixture/manifest.json" "$fixture/registered.fasta" > "$evidence/reference.1.json"
gzip -dc results/issue-155-repeat-loop-evidence.json.gz | cmp "$evidence/prediction.1.json" -
"$HOME/.local/bin/uv" run --frozen python -m unittest discover -s tests -p test_repeat_loop.py -v
```

[manifest](../tests/fixtures/repeat_loop/manifest.json) 固定方向与跨度条件、片段组成、已登记搜索空间和每例遍历上限。确定性[逐例证据 JSON（gzip）](../results/issue-155-repeat-loop-evidence.json.gz)记录每个相容及排除解释。独立参考逐条读取[冻结候选 FASTA](../tests/fixtures/repeat_loop/registered.fasta)和原始 FASTQ，遍历每个 150 bp 区间的两个方向，逐对计算放置限制，用区间交集图遍历求种子连通分量，并用原始子串独立核验实测转移。参考保留完整合法集合及预算内合法集合。验收逐项比较候选序列、几何、放置组合、窗口初始及延展边界、排除原因、原始区间、实测转移及合法零观测转移。

合成夹具的一圈是 229 步。入口是 263 bp 前缀末端的 31-mer，起点偏移 232。候选覆盖 1–3 圈及 A、B 两个出口，各自延伸 250 bp。两端均为固定 150 bp，源于公开 `2/A` 路径。三个片段的路径起点组合依次为 `short` 的 107／149、`flank` 的 39／758 以及 `multi` 的 272／306。A、B 的相同相对偏移分别容纳 `flank` R2 的反向和正向放置，使方向和跨度可以分别验证。重放夹具把 `short`、`flank` 的成对记录逐字附加到原 FASTQ。

## 坐标、证据与停止条件

- 候选和读段使用各自的零基、左闭右开碱基坐标。路径上起始于偏移 `i` 的 k-mer 对应第 `i` 个状态，`entry_offset` 及 `exit_offset` 分别是首次及离开回路前最后一次访问入口状态的偏移。展开路径步骤总数为路径序列长度减去 `k`。
- `orientation` 记录两条原始读段相对候选正向的方向。FR 要求 R1 正向、R2 反向，且 R2 路径起点不早于 R1。允许 mates 重叠。`any` 是去掉方向限制的对照。沿路径位移 `r2_minus_r1_start_steps` 是两端路径起始 k-mer 的偏移差，保留符号。
- `library_span_bp` 是实验登记的文库允许外跨度。`observed_span_bp` 是夹具预先登记的单片段外跨度观测条件。`null` 表示该条件停用。候选外跨度为最早端点到最晚端点的碱基长度，分别与两组闭区间核对。对应的 `outer_path_steps` 是候选外跨度减去 `k`。例如 `flank` 的相容两端为 `[39,189)` 和 `[758,908)`，起点相差 719 步，外跨度 869 bp，覆盖 838 步。
- `placement_indices` 引用该片段各自的 `mate_placements` 行。每行通过 `read_index` 回到 `raw_reads` 的原始序列、质量和逐位有向 k-mer 编码。方向视图的读段内区间 `interval` 对反向放置按 `[150-end,150-start)` 转回 `original_interval`。`path_interval` 使用候选坐标。边证据同样引用原始读段区间。边表覆盖已尝试路径的所有合法转移，包括后来被配对约束排除的候选。`legal_unobserved` 单列两个方向视图均无读段跨越的边。
- 对每条已尝试路径，种子的每个几何相容放置把双端外区间定义为一个独立初始窗口。初始窗口的 `seed_placement_indices` 引用种子片段的双端放置，保留重复访问产生的所有备选位置。种子缺少几何相容放置时，初始窗口列表为空，排除原因是 `seed_no_compatible_placement_pair`。
- 每个初始窗口独立穷举其他登记片段的放置组合。一次组合为每个具备几何相容放置的片段选一对 mates。外区间共享至少 1 bp 时相连，端点相接仍是断开的。种子连通分量可经多个片段传递延展，其最左、最右边界是 `reachable_path_interval`。外区间表示配对跨度，其中的空隙可包含合法零观测边。每个组合保留其他片段的放置索引、相对初始窗口的位置（内部、左延展、右延展、双侧延展或断开），以及延展后仍未连入种子窗口的片段。组合之间分别记录边界和放置来源。
- 只有存在一个组合把所有登记片段连接到同一初始窗口，候选才相容。缺少几何相容放置的片段仍列在 `missing_pair_fragment_ids`，其缺端、方向及跨度排除可回查片段证据。初始窗口存在但没有相容组合时，记录 `no_connected_assignment`。候选的支持计数汇总至少在某个组合中连入种子分量的片段身份。多放置和重放都只按身份计一次，重放另保留输入序号。相容候选组成同一等价类，类中分别保留遍历次数、出口及各自的窗口和放置。真实分子独立性及不同起点的群体推断需要后续文库证据。
- 输出结构为 `helixatlas.repeat-loop/1.1`。每个已尝试候选仍在完整登记路径上搜索精确放置及回查合法转移。窗口的区间连通性用来限制候选相容性。转移证据表保留整个已尝试目录的合法边及回链。
- 完成登记目录后，多个相容候选标为结构未决，零相容候选标为冲突。遍历上限裁掉任何已登记候选即为资源未决，返回已尝试的相容集合。此时多个已知相容候选仍是结构未决，单个或零个存留的结构状态为待定。候选上界只覆盖登记目录，开放图遍历与目录外的推断留待后续。

## 初审反例

提交 `3e3e885711b6b5a7aa1ccc540c46875b40957e58` 的 `direction_and_span` 仅把种子从 `short` 换成 `flank` 后，去掉回显的种子 ID，两份输出完全相等。初审反例保存在冻结的 `direction_and_span`、`swapped_seed` 和 `test_seed_swap_changes_initial_window_and_flank_extension` 中。两例共享 FASTQ、候选目录和文库约束。修复后，独立参考确认候选 `2/A` 的初始区间分别是 `[107,299)` 和 `[39,908)`。以 `short` 为种子时，`flank` 向左右分别扩展 68 bp 和 609 bp。以 `flank` 为种子时，`short` 完全落在初始窗口内。两个查询的最终可达窗口均为 `[39,908)`。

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
| 交换种子及边界延展 | 通过 | 实现与独立参考都从种子双端放置得到不同初始区间，并确认 `flank` 对 `short` 的双侧延展。 |
| 窗口断开、传递延展及多种子放置 | 通过 | `disconnected_fragment` 中 `2/A` 的 `multi` 区间为 `[306,651)`，与 `short` 断开。加入 `flank` 后经重叠连接，`bridged_fragment` 仅保留 `2/A`。`multiple_seed_windows` 的 `2/A` 分别保留 3 个初始窗口，其中 2 个能与 `short` 相连。另测半开端点相接时保持断开。 |
| 重放及回链 `replayed` | 通过 | 主例两片段各重放一次，支持数仍为 2。逐解释、原始读路径、放置及转移与主例一致。主例验证 467 种实测边和 494 种合法零观测边。 |
| 资源边界 `resource_limit` | 通过 | 只试 1 圈两出口，4 个候选待查。虽仅 `1/A` 存留，仍为资源未决、结构待定。独立完整穷举还找到 `2/A, 3/A`。零预算附测同样结构待定。 |
| 冲突与缺失 | 通过 | `span_conflict` 的冻结观测幅度为 193 bp，发现零解。另验证独立文库条件失败及候选缺失一端时分别记录原因。 |
| 复跑与证据 | 通过 | 13 例与参考逐例对照，10 项定向测试通过。主入口和独立参考各三次逐字节一致，换用哈希种子 4 的进程追踪复跑亦一致。 |
| 受信项目检查 | 通过，含 1 项未运行 | 共 592 项，591 通过，`test_materialized_panel_reproduces_frozen_loci` 缺 V21z 6/6 FASTA 而跳过。 |
| 根回归和 #154 入口 | 通过 | 有序遍历、配对约束、质量似然 16 项通过，#154 专项 4 项通过。#154 topology 回放与初审记录逐字节一致，`ATGC`、`AACTGGA`、`CTGGATC` 的比较视图访问次数分别为 0、0、1。 |
| 项目默认入口 `scripts.fragment_ideal_validation` | 未运行 | `git ls-tree` 确认固定基线缺 `scripts/fragment_ideal_validation.py`，历史 `72d3b9d6d36b8c78fed5cd22fe325d92aa691431` 含该文件。 |
| 跨夹具泛化及真实分子独立性 | 证据不足 | 当前数据包含一个登记回路和合成配对标识。 |

## 工作量、资源及复核

13 例累计读取 41 条配对记录，其中 26 条登记为查询片段。逐例计数合计 24 个去重片段、5,760 个原始状态访问。逐例展开共 74 个候选，访问 69,176 个候选状态，核对 320 次前缀命中并保留 320 处精确 mate 放置，检查 224 个双端组合，建立 87 个种子初始窗口并检查 91 个窗口放置组合。独立参考在完整目录上检查 78 个候选及 95 个窗口放置组合。逐例工作量见确定性输出的 `work`。

每例路径尝试上界为 `max(0, min(遍历上限, 登记最大圈数) − 登记最小圈数 + 1) × 出口数`。对每条已尝试路径，窗口放置组合数为相容种子放置数乘以其他各登记片段的 `max(1, 相容双端放置数)` 之积。没有相容放置的其他片段计为缺失，仍可生成可达区间及冲突证据。已尝试候选的组合穷尽，不另设截断。组合规模随登记片段和多重放置增长，性能读数只覆盖本公开合成目录。

在 `dr-who-server`（Linux 7.0.0-38-generic、Intel i9-13900HK、CPython 3.13.15）测量就绪环境中每次新启动进程的端到端墙钟和峰值 RSS。GNU time 计入启动、导入、输入读取、构建回放、枚举及 JSON 写出。环境准备、追踪、断言及磁盘同步在计时范围之外。单独的 `strace -f -e trace=%process` 未记录子进程创建，两入口各用一个进程，RSS 使用内核进程高水位。

| 入口（各处理 13 例） | 墙钟（s） | 峰值 RSS（KiB） |
| --- | --- | --- |
| 实现 | 0.52 / 0.54 / 0.53 | 118748 / 118876 / 118724 |
| 独立穷举 | 0.16 / 0.16 / 0.15 | 17912 / 17920 / 18032 |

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

确定性 JSON 的 SHA-256 为实现 `12886b9664f272bc98375c531fc66a697045d0d97bb594df890212382959c009`，独立参考 `49e8b264466a7aa5937e37eba26723a577469e51c7b1704d18d8e1cee2dfbdb5`。工作树的 `results/issue-155-repeat-loop/window-repair/` 保存初审复现 `seed-swap-before.json`、三次原始读数、进程追踪、逐例 JSON、校验值、工作量、受信检查、历史回归及 #154 回放日志。来源会话 `8be927ed-cf93-4c7d-9b27-f81c77223577`，团队任务 `14e8c219-1c97-4a25-a18c-c2103680ded7`，开发工作 `a2762c24-1bd0-4e14-a001-91e22ba1a500`，独立审查 `408b6724-c05f-4149-b473-e0610a6607c2`。
