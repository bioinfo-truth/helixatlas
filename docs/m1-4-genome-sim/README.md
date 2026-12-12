# M1.4 公开基因组 PE150 混合模拟准备

对应 [GitHub #183](https://github.com/bioinfo-truth/helixatlas/issues/183) 和 Multica MTEST-14。基线为 main `34b6d5385f05d2ca3f7e15f9f58603dec1d8b8ba`。本次交付参数、单库模拟与混合入口和非科研接口核验。36 个拟议席位均未登记真实来源或生成数据，C/D 增益待评估。[ROADMAP §4.2](../../ROADMAP.md#42-m14-阶段评审草案) · [XT2 设计](../xt2-design/README.md) · [H2 复审](../m1-4-joint-panel/h2-review-181.md)

## 来源和局部目标登记

以下八条 RefSeq 染色体来自食品相关发酵菌或常见共生菌。每行是一组初筛候选，长度用于容量估算，登记以版本记录及 FASTA 实测为准。检查 ROADMAP、XT2 设计、冻结契约和原小面板公开文档，未发现这些 accession 或所查别名。全面历史资产排重、版本校验值、双向 ANI 与比对覆盖、重复结构和坐标待独立核验。

| 候选配对 | 染色体 accession.version（约 Mb） | 公开资料 |
| --- | --- | --- |
| *Lactiplantibacillus plantarum* WCFS1 / JDM1 | [NC_004567.2](https://www.ncbi.nlm.nih.gov/nuccore/NC_004567.2) (3.31) / [NC_012984.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_012984.1) (3.20) | 已报道重复结构。[比较](https://journals.asm.org/doi/10.1128/jb.00587-09) |
| *Lacticaseibacillus rhamnosus* GG / Lc 705 | [NC_013198.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_013198.1) (3.01) / [NC_013199.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_013199.1) (2.97) | 两株有完整染色体，Lc 705 另有质粒。[比较](https://pmc.ncbi.nlm.nih.gov/articles/PMC2746127/) |
| *Bifidobacterium longum* NCC2705 / DJO10A | [NC_004307.2](https://www.ncbi.nlm.nih.gov/nuccore/NC_004307.2) (2.26) / [NC_010816.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_010816.1) (2.38) | 已报道共线性及重复结构。[比较](https://pmc.ncbi.nlm.nih.gov/articles/PMC2430713/) |
| *B. animalis* subsp. *lactis* DSM 10140 / Bl-04 | [NC_012815.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_012815.1) (1.94) / [NC_012814.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_012814.1) (1.94) | 已报道的全序列 identity 99.975% 是高相似组预筛线索。实际 ANI 和覆盖待统一核验。[比较](https://pmc.ncbi.nlm.nih.gov/articles/PMC2698493/) |

1. 在至多 12 条候选背景中，登记菌株别名和谱系、完整染色体 accession.version、实际长度、FASTA SHA-256。用同一冻结 ANI 工具记录双向 ANI、参与比对长度及各自分母。预测前由 PI 核定最低覆盖和分层取值。排除复用母基因组、历史结构同源或独立性不明的组合，记录原因。同层优先跨物种，余下并列按预登记的 accession 排序决胜。保留缺额。
2. 每个入选配对预先登记一个天然同源重复、分叉重汇或竞争接法，固定两株正向连续窗口和 flank（各 ≤20 kb）、染色体半开区间、同源比对及其哈希、重复拷贝和方向、诊断端点及间距。先比较完整合法集合、边际及条件联合分布，再冻结目标。无法支持 D 潜力或等价性时，登记证据和缺额。
3. G/M/E 各有一个可选席位。各用最多 256 枚预先登记的物理模板，分别核验共同硬判、强 C 已足够、观测分布等价。对每个模板记录其物理来源、抽样设计和独立参考。未能证明的类别保留缺额。固定配额控制用于机制和软件核验。

## 单库入口

[panel.json](panel.json) 保存 A、B0/D1/D2/A1/A2/F1/F2/E1、G/M/E 和三个 ANI 层。A 为完整染色体输入，B 组为两条预登记的天然窗口及单因素变动；E1 优先使用 B0 的同一物理分子。以测序碱基覆盖定义每株深度，pair 数按 `round(d × L / 300)` 逐株取整。回执保存实测深度、pair 份额、片段长度分布和错误数。有效跨区物理分子待后续局部核验，入口回执记为 `null`。

```sh
uv run --frozen python -m scripts.m1_4_genome_sim plan
```

`mix-wgsim` 接受由评分端保管的单库 JSON。字段为 `library_id`（批次内唯一）、`condition` 和按深度顺序排列的两个 `sources`。每个来源含 `id`（染色体 accession.version）、`fasta`（相对 JSON 路径或绝对路径）、`sha256` 和 `start0`。输入为原染色体正链上的单记录、未压缩 FASTA。整染色体从 0 开始，FASTA ID 须等于 accession.version。窗口仅含本地序列，`start0` 为染色体偏移。两者均按线性区间模拟，圆形原点跨界留待另行核定。

```sh
uv run --frozen python -m scripts.m1_4_genome_sim mix-wgsim \
  --manifest "$genome_sim_manifest" --wgsim "$genome_sim_wgsim" \
  --key "$genome_sim_scoring_key" --output "$genome_sim_new_library"
```

每个来源的 wgsim 调用默认限时 60 秒，可用 `--timeout-seconds` 设置正整数上限。源序列若连一条无 N 的 PE150 mate 都无法形成，入口在调用 wgsim 前报错。若模拟拒绝循环或其他原因导致超时，入口以非零状态退出并给出库 ID、来源 ID 和时限。两个来源及回执均成功后才发布新目录。由批次账本记录失败原因和原席位，科研试跑仍受整批资源守卫约束。

评分端以系统随机源生成并独立保管 32 字节二进制主密钥。按 HMAC-SHA-256 派生库、用途和来源独立的流，wgsim seed 为摘要前八字节大端整数模 2147483647 后加一。整枚分子成对打乱后才分配匿名 ID。新输出中的 `prediction/{1,2}.fq` 的 ID、文件名和生成顺序均去除来源标签。`scoring/truth.jsonl` 按匿名 ID 保存原始 ID、来源、原染色体 `[start0,end0)` 和 `forward_mate`。`scoring/receipt.json` 保存输入、工具和输出摘要、seed、限时及生成统计。仅向预测端导出预测子目录及已审定的局部范围与公开校准。生成目录、模板、来源身份及比例、密钥和回执由评分侧独立保管。坐标重合的独立模拟抽样仍为不同分子；同一物理分子的重放或多重放置只计一票，B0/E1 共用分子也不增加独立证据。

当两个方向都与精确 mate 序列相符时，保留这对 FASTQ 和原坐标，真值中的 `forward_mate` 记为 `null`，回执计入 `ambiguous_orientation_pairs`。若已预登记的 B0/E1 同分子对照需要这枚分子的 R1 方向，E1 席位记方向未决并保留原分母。禁止指定任一方向或用补抽分子替换。其他规则下仍可使用这对观测，由共同局部核验独立判断放置和有效支持。

## 工具和最小验证

| 工具 | 固定版本和已核对的接口 |
| --- | --- |
| wgsim | [a12da3375ff3b51a5594d4b6fa35591173ecc229](https://github.com/lh3/wgsim/tree/a12da3375ff3b51a5594d4b6fa35591173ecc229)，help 显示 0.3.1-r13。`-e 0 -r 0 -R 0 -X 0 -A 0` 关闭新增变异和测序错误，拒绝含 N 的读段。源代码以 1-based 外端点、错误计数和十六进制抽样编号命名，可能交换 R1/R2 左右顺序。配对时逐个核对参考序列、方向、Q40、零错误和精确计数。 |
| ART Modern | [1.5.1 Linux x86-64 静态发布包](https://github.com/YU-Zhejian/art_modern/releases/tag/1.5.1)，内置 HiSeq2500_150bp。help 和实际运行核对 `--lc pe --read_len 150 --i-seed 123 --parallel 1`、interleaved FASTQ、SAM 及两种模式。WGS 的 `--i-fcov` 是逐碱基深度，实测分区取整后的 pair 数。template 模式每条完整物理模板 `--i-fcov 1` 输出一对，按 B0 中 R1 所在端确定模板方向。按 SAM query name/flags 与 FASTQ mate ID 归并。固定 seed 的两次预探针各生成 8 WGS 和 8 template pairs，按 ID 比较的序列、质量和 SAM 记录相同，原始写出顺序有变动。生产适配须固定输入顺序、版本、并行参数，并以稳定 ID 归并后再封存。 |
| CAMISIM | [2.0.3](https://github.com/CAMI-challenge/CAMISIM/releases/tag/2.0.3) 文档核查。输入含 genome ID → FASTA、群落元数据和样本 abundance distribution。相对基因组数量还需按长度转换为预期测序份额。后续可用 reads 到 genome 的映射和 gold standard 独立核对来源、读段级真值与配对匿名化。[配置](https://github.com/CAMI-challenge/CAMISIM/wiki/Configuration-File-Options) · [输出与金标准](https://github.com/CAMI-challenge/CAMISIM/wiki/User-manual) |

环境使用 Python 3.13 与仓库 `uv.lock`。在已核验的 wgsim 源目录运行 `cc -O2 -Wall wgsim.c -lz -lm -o wgsim`，本次为 GCC 15.2、glibc 2.43、zlib 1.3.1。ART 发布包 `build_rel_with_dbg_alpine-x86_64.tar.gz` 的 SHA-256 为 `e395bf1d51a552e50b6d99c2857edd479a62c0cc55215edfcecc8836d20ee6c8`。解包取得 `art_modern`。先运行 `uv sync --frozen`，指定本地工具和专用临时目录。

```sh
timeout --kill-after=2s 60s systemd-run --user --wait --pipe --collect \
  --working-directory="$PWD" -p MemoryMax=1G -p MemorySwapMax=0 -p CPUQuota=100% \
  -p RuntimeMaxSec=40 -p TimeoutStopSec=1 -p KillMode=control-group -p OOMPolicy=kill \
  "$PWD/.venv/bin/python" -B -m scripts.m1_4_genome_sim_smoke \
  --wgsim "$genome_sim_wgsim" --art "$genome_sim_art" --scratch "$genome_sim_scratch"
```

| 已完成的合成 smoke | pairs | 物理片段均值 ± 样本 SD (bp) | 核验 |
| --- | ---: | ---: | --- |
| wgsim 两来源 A 混合 | 24 | 496.125 ± 55.995 | 两方向、成对匿名化、24 条半开区间与精确 FASTQ，一共 0 错误碱基 |
| ART WGS | 8 | 503.875 ± 59.444 | SAM/FASTQ 全量配对、序列和质量一致，SAM NM 合计 58 |
| ART template | 8 | 512.750 ± 59.355 | 八个预定混合分子的模板长度和方向均保持，SAM NM 合计 64 |

工具 smoke 用时 0.429 s，systemd 整组约 0.832 s、峰值内存约 101.9 MiB，退出码 0。包括重复性预探针共生成 72 对合成 PE150。早期 systemd 参数展开检查曾生成 28 条单端 reads，改用显式脚本传参后验证了 PE。工具二进制 SHA-256 分别为 wgsim `c18f841316e2afa1693c4cdc5cf131d611a5e0fc54bfac2df1bb38e5ca07b172`、ART `59a4f06e9bf6189e5595ff4f403fd188068c6ab706a6a7df5519a8931ce9c893`。质量 profile 和 indel 过程属于模拟器，真实文库的 GC、indel 偏差和筛后率须另有证据。

复审回归使用相同的 wgsim 二进制、条件 A 和 32 个零字节的测试密钥。每库设两个 720 bp 的合成来源，来源 ID 为库 ID 加 `_a` 或 `_b`。全 N 的 `n_only` 在调用前退出。前 150 bp 为 A、其余为 N 的 `n_sparse` 在 `--timeout-seconds 1` 下报超时。两者均未发布输出。`at_repeat` 使用 `AT` 重复 360 次，保留全部 24 对，其中 12 对在真值中标记为方向含混。整组 2.316 秒，峰值约 80.9 MiB。

## 共同预测、校准和独立评分

- #171 的 `cross_region_joint.predict(joint=False)` 用 `local_path_shape.predict(morphology=True, sampling_capacity=UNLIMITED)` 给出共同硬判、全部合法配对及 coverage/flow。#179 的 `strong_c_development.predict_case` 在同一回执上先用左右边际，再给定两侧边际评估 D。分别记旧 C、强 C 和 D。现有入口要求登记局部种子、fork 布局、assay 起点和校准证书。本次验证了 FASTQ 能由项目 `iter_pairs` 读取。原始 WGS 到局部面板尚须适配，用预先冻结、双方共用的匿名 read 锚点或几何规则选取局部分子并登记流入及拒绝计数。生成坐标和来源身份仅供独立参考使用。[局部输入](../../helixatlas_sphere/local_path_shape.py) · [冻结强 C](../m1-4-strong-c/freeze.md)
- wgsim 按固定每株数量抽取片段，有最短长度截断、线性边界及 N 拒绝。窗口与整染色体的支持域有差异。固定来源配额混合后，即使单株内独立，给定起点层有效数的汇总表仍需验证是否满足冻结规则要求的独立同分布。参考端须使用匹配的采样模型，检查预登记的全部位置经候选全集、合法配对、误差和匿名筛选后的投影。独立校准另分来源或窗口和 seed 域（总计 ≤20,000 pairs），冻结各条件的率向量、分层和绑定、odds 界、作用域 SHA-256 与相容见证。等价须有同一完整观测分布的见证。
- 沿用 #179 每例总 α=.05，C/D 各 .025。令完整硬合法集合大小为 m，则边际每侧阈值 1/(80m)，D 条件检验阈值 1/(40m)，保留严格不等式、有效层、独立校准和相容性门槛。连续跨度、配额混合以及 E1 的非 Q40/不精确端点可能超出冻结模型。缺少筛后适用证书时，软判记证据未决并报 PI。完整硬合法集合保留，低支持和已证等价单列。[冻结规则及适用前提](../m1-4-strong-c/freeze.md)
- 复用 #173 的只读输入、隔离 worker、资源采集、预测前冻结和评分前封存。现有打分器绑定旧面板的生成契约，`scripts/m1_4_strong_c_reference.py` 也只覆盖原合成规则。新采样设计仍须独立参考核证，适配限于先导局部目标。冻结源码、依赖、录入规则和逐文件 SHA-256；独立评分侧核对合法全集、等价类、允许候选的分布及预测封存摘要。每席位报告正确唯一、误唯一、合法等价、证据未决、资源未评估、有效分子及合法候选数、旧 C→强 C 与强 C→D 转移、墙钟及整组峰值内存。按深度、丰度、跨度、错误作描述性汇总，保留案例及家族分母。[预测、评分和监督](../m1-4-joint-panel/README.md)

## 算量、停止条件与待核定试跑

| 边界 | 三家族上限 |
| --- | ---: |
| A，3 × 2 × 100,000 | 600,000 pairs |
| B，24 库逐源逐条件取整 | 62,424 pairs |
| 控制，9 × 256 | 2,304 pairs |
| 独立校准及工具检查 | 20,100 pairs |
| 合计 | **684,828 pairs** |

700,000 pairs 的两端各 150 nt 加质量和 FASTQ 头，按 650 B/pair 约 0.46 GB。预留三套 FASTQ，每对另留 512 B 真值，每个局部及校准 pair 另留 1 KiB SAM/模板，估计合计低于 2 GB。其余空间留给来源、比对索引、日志和封存。顺序处理最大单库 200,000 对，暂按每对 2 KiB Python 常驻对象估算约 391 MiB，工具和临时文件页另计。规模估算待受限试跑复核。108 × 20 s + 36 × 30 s 的 worker 硬上限合计 54 min，75 min 评估段尚余 21 min 启动及隔离开销。总墙钟分为准备 30 min、预测与参考 75 min、封存汇总 15 min，用单控制器累计记账。

检查时宿主约有 21 GiB 可用内存、597 GiB 可用磁盘。无目标预检验证了 user systemd 临时单元的 2 CPU quota、显式 `taskset` 两核亲和性、4 GiB `memory.max`、零 swap、OOM 全组终止设置、`memory.peak`、`memory.events` 和 `cgroup.kill` 接口。另核对了 Bubblewrap 5 GiB 有界 scratch 挂载。未来试跑须在专用工作区重新验证计量与隔离，记录实际配额和退出原因。在 tmpfs 上，内存控制器也计算写入页。每例真实硬合法候选超过 4 或有效独立分子超过 256 时保留全集和案例分母，记资源未评估。现有 #179 的登记分子上限为 128，适配前按实际能力登记。触限、泄漏、硬误排、错误唯一化或独立参考冲突即停止科学运行，保留首个反例和未完成席位。

下次请 PI 核定来源筛选最低双向覆盖、排重标准、局部登记与匿名观测筛选规则、各采样方式的独立校准及 E1 的未决处理，以及 36 席、70 万 pairs、120 min / 4 GiB / 5 GiB 的试跑预算。若新适配或宿主门禁无法支持全案，提议先核定一个来源家族（≤12 席、≤241,676 pairs，含同一校准与检查预留），再经独立评审决定其余席位。首轮证据限 M1.4 开发。
