# M1.4-E1 有向观测图

[#188](https://github.com/bioinfo-truth/helixatlas/issues/188) · MTEST-31 · [路线 §4.3](../../ROADMAP.md) · [来源账本](../m1-4-genome-sim/pilot-7666348104/ledger.json)

本次交付仅核验工程接口。四库额度待 PI 确认，未取 FASTA、未启动模拟或四库分析。下表均为计划值。没有次支可见性、效率、归属、C/D 或 H2 结论。

|席位|WCFS1 NC_004567.2|JDM1 NC_012984.1|合计 pairs|状态|
|---|---:|---:|---:|---|
|E1-S1|110276|0|110276|未运行|
|E1-S2|0|106592|106592|未运行|
|E1-M1|55138|53296|108434|未运行|
|E1-M2|99248|10659|109907|未运行|

## 复现工程核验

仓库根目录用 Python 3.13 和锁定依赖运行。下列命令只用人工构造的序列。最后一条只读 #185 账本并列出两份来源的长度、原始 FASTA 和大写序列 SHA-256、含混数及四库配额。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
uv sync --frozen
uv run --frozen python -m unittest discover -s tests -p test_e1_morphology.py
uv run --frozen python -m scripts.m1_4_e1_panel
```

在空的工作目录下准备 1.fq 和 2.fq 后，从仓库根目录传入实际文件路径。每端四行，标题为 @m 加 16 位小写十六进制和 /1 或 /2，第三行为单独的 +，质量全 I，序列为 150 个大写 ACGT。示例可用同一 ID 的 150 个 A 与 150 个 T。任一含混、额外元数据、错配、重复 ID 或超额均中止，保留不完整目录，禁止拿部分文件充当完整图。

```sh
uv run --frozen python -m helixatlas_sphere.morphology 1.fq 2.fq graph
uv run --frozen python -m scripts.m1_4_e1_check 1.fq 2.fq graph
```

### 查图

用 numpy.load 读取 NPZ，各表均从 0 编号。每个 31-mer 按测序方向编码，ACGT 对应 0 至 3，高位在前，反向互补单列。无坐标去重。每条 read 有 120 个状态和 119 次 shift=1。仅存观测边。候选后继将源左移两位附加碱基形成 32-mer，若在 edges 中查无该码即为未观察。不得补边。

* nodes.npz 与 edges.npz 各自按 code 升序。occurrence 是总次数，support 是同库至少出现一次的不同分子数，包含低支持尾部。
* index.npz 的 src、dst 与 edges 同行。每个节点有 weak、strong 分量编号，cyclic 按 strong 编号索引，包含自环。单出至单入边压缩，纯环从最小码起，闭环边仍在表中。paths.tsv 每条有向 pathlet 一行。节点的 path、offset 指向该行及其 31-mer 的起点。
* reads.npz 的 molecule 与 node 同行。node 三轴依次为分子、端、read 偏移。以 node 索引 path、offset 可回查两端全部状态，包括重复访问。FR 外跨度先验为 500±50 bp，保留两种正向端假设，不填中间缺口，不求唯一放置。
* report.json 包含输入和文件哈希、分母、频数直方图、进程资源及 windows。每类按最小节点码列出入出边及分子数，空类中心为 null。分母为全部观测节点。共享支持指至少两个分子。minor 指出边分子数不等，不能作菌株标签。simple_rejoin 只计两臂沿无分叉链抵达同一首个汇点的分叉。cycle 是循环候选，不能推出真实重复次数或环状染色体。

局部例见 test_simple_rejoin。单处人工差异产生一处分叉和重汇。以下代码从生成图取出两臂，直接连接汇点时对应汇点所在路径。

```python
import json
from pathlib import Path
root = Path("graph")
w = json.loads((root / "report.json").read_text())["windows"]["simple_rejoin"]
print(w)
for line in (root / "paths.tsv").read_text().splitlines()[1:]:
    if int(line.split()[0]) in w.get("arm_paths", []):
        print(line)
```

## 私有评分侧与资源边界

未来需先取得明确额度并记录授权、固定提交、工具摘要、硬件和隔离核验。单主控外部硬守卫须实测整组最多 2 CPU、4 GiB、暂存 5 GiB、整组超时终止。提案为准备 15 分钟，图和核对每库 15 分钟共 60 分钟，封存报告 15 分钟，总计 90 分钟。失败计费且停机，无补抽或重跑。CLI 仅用于夹具，限制 1000 对、600 秒、进程地址空间和单文件上限。它不能代替整组守卫，未提供已授权的生产启动器。

1. 评分侧 scripts.m1_4_e1_panel.prepare 接受按 accession.fa 命名的目录、wgsim 路径、单独保管的 32 字节匿名密钥和全新暂存目录。先核对两份版本、长度与双哈希。复用 #184 的 simulate_source，零变异零错误，-A 0 排除含 N 的端，FR 正态参数 500、50，沿用固定二进制自身边界处理，不另截尾。实际跨度直方图、方向不明数、份额和深度按库保存。正式运行前仍须核实具体二进制截尾行为。
2. 固定 SEED 和来源派生两个独立 10× 池并各自混洗。按 round(深度 × 长度 / 300) 取前缀，混合后同步洗牌。池共 216868 对，分析 435209 对，其中复用 218341 次。跨库同分子同匿名 ID，禁止当独立重复。9:1 仅指覆盖比。
3. 每次只向独立分析环境只读挂载一个随机别名目录内的两份 FASTQ。禁止挂载父目录、来源、生成脚本、密钥或真值。按配额调用 observe，外部核实返回 pairs。核对程序以独立四进制点积重建全量节点和边，分别校验顺序、分子和次数。记录完整提交、输入摘要和返回的报告哈希，在只读封存后才向评分侧交接。
4. scripts.m1_4_e1_score.score 接受两端路径、图目录、外部封存的报告摘要、对应 truth 文件和 references 返回的有序字典。回查原坐标、端向与序列，分别汇总双向参考和实际来源的掩码（1、2、3 分别为第一、第二、两者）。参考按线性序列计，含混处断开。missing 为参考中未见的不同码数。相同码可多重放置，未覆盖不计错误。保存异常、各阶段实际资源和所有未运行分母。

## 工程账本

基线 23d96ead8d03d778581f27813dc4d3088cc070ab。E1 合成测试先后通过 4、6、7 项，分别写入 8、9、10 对夹具，另有 1 对 CLI 冒烟。该例独立核对得到 2 节点、2 条自环，构图进程峰值 179908 KiB，内部计时 0.421 秒。另运行既有 sphere 测试 10 项。上述测试命令累计用时不足 10 秒。未进行全库性能测量，未验证真实 wgsim 生成、生产隔离或资源适配。未运行整套科研测试，留给独立 CI。
