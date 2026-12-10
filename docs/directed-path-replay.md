# HelixAtlas #153 有向路径回放与共享路径段回查

M1.1–M1.2 原型从一对匿名 FASTQ 构建两个方向视图，每个视图各有逐读段的 `reads` 和逐段的 `segments`。输入是固定 `k`、保留端序的配对读段。两个视图引用同一份原始片段及读段身份。示例使用仓库中的公开、任意合成夹具。 [原 Issue](https://github.com/bioinfo-truth/helixatlas/issues/153) · [固定路线图 §4.1](../ROADMAP.md#41-当前实施顺序建议待对应实验授权)

## 复跑

```sh
fixture=tests/fixtures/directed_replay
"$HOME/.local/bin/uv" run --frozen python -m helixatlas_sphere.replay \
  --r1 "$fixture/topology_R1.fastq" --r2 "$fixture/topology_R2.fastq" \
  --k 3 --reverse-mates 2 --segment ATGC --segment AACTGGA --segment CTGGATC
"$HOME/.local/bin/uv" run --frozen python -m unittest discover -s tests -p test_directed_path_replay.py -v
"$HOME/.local/bin/uv" run --frozen python -m unittest discover -s tests -v
```

同一入口支持成对的纯文本或 gzip FASTQ。`--reverse-mates` 默认 `2`，可选 `1`、`2` 或 `12`。`raw` 总按原始方向回放，`comparison` 对选定端做反向互补，同时反转其质量字符串。`--segment` 可重复指定，输入是长度至少 `k` 的大写 ACGT 字面量，在两个视图分别查询。

## 表与计数

- 大写 ACGT 对应二位码 0、1、2、3。以 5′ 端为最高位，按固定 `k` 解码时须保留前导零。`k` 取 1–31。JSON 消费方需使用精确整数解析，保留 k=31 状态中的全部位。
- `reads` 的零基行号在两个视图一致。每行保留片段 ID、端序、原始读段标识与 FASTQ 标题，以及当前方向的序列、质量、位置和实测转移。所有坐标从零计，区间为左闭右开。长度 `L` 的反向读段中，宽 `w`、起点 `s` 的区间映射到原始方向 `[L-s-w, L-s)`。模糊碱基与小写字母按 V20R 规则断开有向 walk，原始序列和质量仍可从 `raw` 取得。
- `segments` 以有向字面量为键。自动列出所有实测状态、实测相邻转移和有至少两个精确访问位置的较长段。每个 `--segment` 请求也有一行，含零支持。所有匹配位置均保留，含同一读段的重叠或重复位置。`placements` 可按 `read_index` 和 `interval` 回查 `reads`。从 `reads` 的每个位置沿 `segment_starts` 反查以该位置为起点的区间，转移行则沿 `segment` 直接回查该实测边。
- 状态行 `legal_successors` 给出隐式 shift 的四个目标、对应的 `(k+1)` 碱基段和实测访问次数。观测转移须由单一读段连续跨过。不同读段的实测边可沿共同状态相接，较长段的整段支持仍由覆盖整段的读段区间给出。共同状态可能对应多个原始位置。分叉、重汇与循环由边和有序访问共同保存，供以后核验候选遍历。
- `visit_count` 是区间数，`read_count` 按读段行去重，`fragment_count` 按样本内的配对标识去重。重放两端内容完全一致的配对记录只会增加 `fragments.input_ordinals`，同一 ID 的冲突记录报错。两个方向视图均引用这份身份表，计数各自在视图内解释。真实文库中不同配对 ID 可能来自同一物理分子，估计真实独立分子数还需额外的文库证据。

## 实现复用与边界

直接调用 V20R `codec.oriented_code` 和 `codec.walk_segments`，沿合法 shift 回放每一个位置。`store` 与原型共享 `fastq.iter_pairs` 的配对、质量与标识校验。原型直接读取 FASTQ，所以无需临时建库、打包或通过落盘解码来提取相同来源。V20R `flow` 的点边聚合及端点数组用于既有回归，数组缺少定位每次访问所需的读段内序号。原型按访问来源统计同样的状态和实际转移，并为反查建立无计数上限的位置表。`occurrence_index` 的有向字面量约定保留在查询里，其计数默认封顶且缺少区间与片段来源。反向互补使用项目已有依赖 Biopython 的完整 IUPAC 支持。

较长的共享段由相同起始状态的访问位置逐碱基分组延展。显式查询用相同的起始位置表核对完整字面量。该方案面向小型开发夹具，重复读段上的区间输出最坏可随单读段长度二次增长。支持的备选放置是所选视图的逐读段精确区间。循环展开、配对几何推断、跨读段路径组合判定、真实文库校准和规模化性能属于后续验证范围。

## 独立预期

夹具及预期固定在仓库中。验收测试在每个视图通过原始 FASTQ 的子串遍历独立计算全部区间，再核对全部输出键、位置、边、来源、三项计数及往返引用。

| 夹具 | 人工可核对预期 |
| --- | --- |
| `pe150`，`k=31` | `pe150` 的两端各有状态偏移 0–119、边偏移 0–118。第 `i` 个状态和边分别是 `[i,i+31)`、`[i,i+32)` 的字面量。`ambiguity` 的 R1 状态起点 0、1、33，边起点 0。R2 原始状态起点 0、33、34，边起点 33。R2 比较视图状态起点 1、2、35，边起点 1。 |
| `repeat`，`k=3` | R1 `ATGATG` 的 `ATG` 偏移 0、3。R2 `GCATCA` 的比较视图 `TGATGC` 偏移 2，回到原始 `[1,4)` 即 `CAT`。比较视图有 3 次访问、2 条读段、1 个片段。两端分别重放其原始文件两次后两个视图逐字段相同，`repeat` 保留输入序号 0、1。 |
| `topology`，`k=3` | 比较方向六条序列依次为 `AACTG`、`CTGGA`、`CTGGATC`、`CTGCAATC`、`GATGATG`、`ATCCT`。`CTGGA` 由 `overlap/2` 和 `fork/1` 的 `[0,5)` 支持。`AACTG` 加 `CTGGA` 的共同段为 `CTG`，其延展 `AACTGGA` 有逐边支持和零整段访问。两条分支 `CTGGATC` 与 `CTGCAATC` 从 `CTG` 分叉，到 `ATC` 重汇，随后可按实测边接到 `TCC → CCT`。`GAT → ATG → TGA → GAT` 的循环每条边可追溯到 `cycle/1`。`GATG` 在该读段的 `[0,4)` 与 `[3,7)` 出现，计 2 次访问、1 条读段、1 个片段。`ATG`、`TGC` 均见，合法边 `ATGC` 的三项实测计数均为 0。 |

## 验证结果

| 验收项 | 状态 | 实际结果 |
| --- | --- | --- |
| PE150 和断段 | 通过 | 两端各 120 个状态和 119 次实测转移，两个方向逐窗一致。模糊碱基附例的状态和转移逐项对上预期。 |
| 重复访问和重放 | 通过 | `ATG` 三项计数为 3／2／1。反向区间回到原始坐标，重复配对只增加输入序号，冲突 ID 报错。 |
| 穷举拓扑及合法零观测边 | 通过 | 两个方向的完整位置表、逐边及所有回链与切片穷举一致。两处分支在 `ATC` 重汇，循环保留两处 `GATG` 放置，`ATGC` 实测为零。 |
| 受信全量 check | 通过，含 1 项未运行 | 582 项中 581 项通过。运行覆盖 `test_helixatlas_sphere`、`test_sphere_flow`、`test_occurrence_index`、`test_helixatlas_path_embedding` 和 `test_helixatlas_path_shared_path`。`test_materialized_panel_reproduces_frozen_loci` 自带跳过条件，本 worktree 缺 6/6 个 V21z FASTA 文件。 |
| 既有根目录回归 | 通过 | `test_kmer_sphere_v21f2_ordered_traversal`、`test_kmer_sphere_v21f3_pair_constraints`、`test_kmer_sphere_v21d_quality_likelihood` 合计 16 项，核对既有公开结果与记录的边界。 |
| 真实物理分子独立性 | 证据不足 | 夹具验证按配对标识去重的行为，真实文库需要额外的分子来源证据。 |

固定基线没有 `scripts/fragment_ideal_validation.py`，该历史入口未运行。当前验收未出现需要返工的反例。上述结果适用于公开合成表示层，独立审查由原任务接续。

## 资源与证据

`dr-who-server` 上使用 Linux、Intel i9-13900HK、CPython 3.13.15，在已经就绪的 `uv --frozen` 环境中，每个条件重新启动 Python 三次。墙钟含进程启动、模块导入、FASTQ 读取、构建两个方向视图及 JSON 写入，计时精度为 0.01 秒。环境安装、`uv` 启动器、生成重放输入、系统磁盘落盘等待、追踪和验收断言在计时区间外。独立的 `strace -f -e trace=%process` 运行确认四组各只有一个进程且无子进程创建，同命令输出与计时运行逐字节一致。此处用 GNU time 的进程最大 RSS 表示进程树峰值，使用内核高水位，无采样间隔。

| 输入 | 各次墙钟 (s) | 各次峰值 RSS (KiB) |
| --- | --- | --- |
| `pe150` 及断段例 | 0.22 / 0.21 / 0.21 | 106808 / 106776 / 106912 |
| `repeat` | 0.20 / 0.20 / 0.20 | 104924 / 105176 / 105040 |
| `repeat` 每端重放两次 | 0.20 / 0.19 / 0.19 | 105008 / 104932 / 105032 |
| `topology`，含 3 个显式查询 | 0.20 / 0.19 / 0.19 | 105068 / 104852 / 104940 |

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
fixture=tests/fixtures/directed_replay
evidence=results/issue-153-replay
mkdir -p "$evidence"
for mate in 1 2; do
  cat "$fixture/repeat_R${mate}.fastq" "$fixture/repeat_R${mate}.fastq" > "$evidence/replayed_R${mate}.fastq"
done

measure() {
  name=$1 prefix=$2 k=$3
  shift 3
  set -- -m helixatlas_sphere.replay --r1 "${prefix}_R1.fastq" --r2 "${prefix}_R2.fastq" --k "$k" --reverse-mates 2 "$@"
  for trial in 1 2 3; do
    /usr/bin/time -f 'wall_seconds=%e peak_rss_kib=%M exit_status=%x' \
      -o "$evidence/$name.$trial.time" .venv/bin/python "$@" > "$evidence/$name.$trial.json"
  done
  /usr/bin/strace -f -e trace=%process -o "$evidence/$name.process.trace" \
    .venv/bin/python "$@" > "$evidence/$name.traced.json"
}
measure pe150 "$fixture/pe150" 31
measure repeat "$fixture/repeat" 3
measure replayed "$evidence/replayed" 3
measure topology "$fixture/topology" 3 --segment ATGC --segment AACTGGA --segment CTGGATC
```

原任务 worktree 的 `results/issue-153-replay/` 保留 `antumi-check.log`、`historical-regressions.log`、`acceptance.log`、逐次 JSON、计时、进程追踪和 `sha256.txt`。此目录按项目约定作为本地复核产物保存。原会话 `2392fda1-e854-43dc-9d9b-311a1603f2b3`，原卡 `f148c12c-56d5-44b9-bc4c-48f6b9eabdc3`，团队任务 `4ef7c2bf-2eef-4056-8ff0-ceca06e7e7cb`。
