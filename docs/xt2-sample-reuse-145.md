# XT2 #145 开放见证坐标复用开发验证

基线为 #143 公开交付提交 `ffa9a39d3e8c5281d9837929516f8f01731f7983`。范围为 #141 公开合成样本 7、8 的 C 和 D。两例具有相同可见观测，各自保留匿名物理分子 ID。两例在计时中是两条配对记录，共同代表一种开发结构。 [原议题 #145](https://github.com/bioinfo-truth/helixatlas/issues/145) · [#144 逐例审计](https://github.com/bioinfo-truth/helixatlas/issues/144#issuecomment-7578156323) · [#141 公开冻结证据](xt2-sample-m1b-public-delivery.md)

## 复用条件

精确成对 reads 的首枚分子仍定义局部 seed，其他有共同定向词的 skeleton 扩展至同一观测岛。原放置扫描在每个本岛核验全部位置，并保存匹配分子和放置上限。实验开关启用后，见证沿用原构造 A–B–A，各段起点从轨迹长度及原间隔求出，且对实际见证核验整段内容、完整长度、零原点和两处 N 间隔。

冻结方向以 R1 为正向、R2 反向互补。150 bp 两端相距 130 bp，共同覆盖 280 bp。方向、固定几何、重叠和纯 ACGT 检查保证任何合法放置在整个跨度上精确匹配，不能进入或跨越 N。对异岛查找该分子的定向 R1 前 31-mer。若异岛无此词，则异岛没有合法起点。本岛的完整扫描经每个副本起点平移，可返回见证内的全部合法位置。输出按坐标顺序保留多重放置及 64 项上限，第 65 项仍触发同样的资源未决。分段、几何、本岛证据缺失，或另一岛含该锚点时回原双端扫描。每个物理分子在每种假设中仍只选择一个相容位置。两类组成、假设间隔、副本、来源、起点支持及开放族保留。

一次见证义务继续占用原预算的一单位。`prototype_calls` 计全域原型双端扫描，`coordinate_derivations` 计用本岛完整数据平移的义务，`witness_scan_fallbacks` 是原型扫描中的回退子集。`other_island_anchor_probes` 另计用于排除异岛的定向短词查找。`verification_count` 统计实际配对扫描、精确切片和结构核验。样本上省下的扫描属于两个臂共有的机制。

## 首次正确性

四格各核对 8 枚源分子和全部三个路径的合法放置。独立参考直接按原始 reads 穷举每个起点，并重新构建假设、路径和停证。另从独立见证字符串分段重建每份推导的副本起点，逐项与穷扫结果比较。失败报告记录首个发生差异的样本、臂及可用的分子、路径或账本字段。

| 范围 | 本岛放置 | 单株见证放置 | 原扫描 → 复用扫描 | 推导 | 回退 | 异岛探针 | 预算 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7C、7D、8C、8D，每格 | 8 | 11 | 16 → 8 | 8 | 0 | 8 | 43 |

四格均保有两种组成并报证据未决。回退和不变性夹具覆盖异岛完整命中、异岛只有锚点、可跨越的非 N 边界、几何变动、缺本岛证书、反向、同岛多重位置、达到放置上限后的截断、核验预算、重放去重及配对和分子冲突。 [逐分子正确性及推导账](../results/xt2_sample_reuse_145_correctness.json) · [回归夹具](../tests/test_xt2_sample_reuse.py)

从项目根目录用锁定依赖运行。新增正确性 JSON 使用新文件路径，保留此前证据。冻结复评入口从基线导出绑定源码及原归档至环境内的临时目录，调用原校验和评分入口并核对公开 SHA-256。原 Git 对象通过只读查询用于核对封存版本。

```bash
.venv/bin/python -B -m scripts.xt2_sample_reuse_audit --output .venv/xt2-145-review.json
.venv/bin/python -B -m scripts.xt2_sample_reuse_frozen
.venv/bin/python -B -m scripts.xt2_sample_reuse_timing check-plan
```

任务工作区使用 `uv sync --frozen` 建立原先缺少的 `.venv`。专项 pytest 按 CI 的固定版本装在环境内的独立目录。仓库依赖锁沿用基线。

| 实际检查 | 退出与证据 |
| --- | --- |
| `$HOME/.local/bin/uv run --frozen python -m unittest discover -s tests -v` | 退出 0。903 项中 1 项因缺 V21z FASTA 面板跳过 |
| `.venv/bin/python -m scripts.fragment_ideal_validation` | 退出 0 |
| `PYTHONPATH=.venv/xt2-145-pytest .venv/bin/python -m pytest tests/xt2_sample_test.py` | 退出 0，64 项通过 |
| `.venv/bin/python -B -m scripts.xt2_sample_reuse_frozen` | 退出 0。严格复评覆盖 66 次封存回执，稳定 SHA-256 为 `d6803f370ca05691b8c2b9580ed1539a95d1a207beb5780b959cc2c32d4b7756` |
| `.venv/bin/python -B -m scripts.xt2_sample_reuse_timing check-plan` | 退出 0。CPU 0、单线程、24 次固定尝试。计划 SHA-256 为 `6f94b6cd53e3db8492cbda741c79c612cb7846de027b2e076a98f006775b0990` |

另用独立种子的合成夹具核验了 C、D 沙箱预测入口，以合成读数核对配对汇总与失败标记。

## 定向返工复验

预检在创建批次目录和启动计时前读取面板中的原始输入，核对匿名 ID 对应文件和 SHA-256，重新执行四格原扫描、复用及独立穷扫，再逐字段比对留存证据。预检在计时区间外完成。正式测量仍按预注册采用新进程和共享 OS 页缓存。

| 审查反例 | 实际结果 |
| --- | --- |
| 四格只保留样本号与臂，或删空、截短、等长重复分子账 | 在批次目录创建前分别报 `input_sha256` 或 `molecules`。错绑输入、变更实际输入内容、篡改推导偏移或计划/方法摘要均被拒绝。[门槛测试](../tests/test_xt2_sample_reuse.py#L153) |
| 7C 原扫描首个见证起点由 0 改成 1 | 报 `original_placements`，源分子 `abbe3f5391ecb8c6b86fcb3152800d38`，路径 `one_with_repeat`，方向 FR，原扫描为 `[[1,130,280],[772,902,280]]`，穷扫为 `[[0,130,280],[772,902,280]]`。见证行或来源 ID 缺失及重复时同样可定位，原完整证书仍可检出其他字段的变化。[原扫描回归](../tests/test_xt2_sample_reuse.py#L208) |
| 12 对模拟回执中仅 7C 第一次重复存在科学差异 | 该对及首反例均留存。其余 11 对通过科学核对，两臂效率汇总全部阻断。另验证未测、执行失败和通过状态。[配对回归](../tests/test_xt2_sample_reuse.py#L251) |

重生成的正确性报告只更新方法哈希，并新增计时入口的方法绑定。四格共 32 条源分子、每格 8 个本岛放置、11 个单株见证放置、两种可行组成及证据未决，全部与前版一致。报告 SHA-256 为 `e220204a0c1bf2dc259999d87df872a7b70c4044b837d974e3d5bc62b41272b5`。[正确性报告](../results/xt2_sample_reuse_145_correctness.json)

| 实际检查 | 结果 |
| --- | --- |
| `.venv/bin/python -B -m unittest discover -s tests -p test_xt2_sample_reuse.py -v` | 11 项通过 |
| `$HOME/.local/bin/uv run --frozen python -m unittest discover -s tests -v` | 907 项，1 项因缺 V21z FASTA 面板跳过 |
| `.venv/bin/python -m scripts.fragment_ideal_validation` | 退出 0 |
| `PYTHONPATH=.venv/xt2-145-pytest .venv/bin/python -m pytest tests/xt2_sample_test.py` | 64 项通过 |
| `.venv/bin/python -B -m scripts.xt2_sample_reuse_frozen` | 严格复评通过，66 份回执及稳定评分与封存一致 |
| `.venv/bin/python -B -m scripts.xt2_sample_reuse_timing check-plan` 和 `check-gate` | 两项通过，预注册计划摘要与上表一致，当前允许掩码含 CPU 0 |

## 科学证据类型复验

科学审计按规范 JSON 比较坐标、几何、结构和来源账、资源计数及状态，区分布尔、整数与浮点数。复用计数以原扫描证书推导出的计数为期望，核对复用输出中的原值。独立证书另核对图计数、区段 ID 和 D 形态值的类型。门槛使用同一比较核对留存证据和重放结果。

在 24 条模拟回执中仅将 7C 第一次复用的见证起点改为 `false`。首差为 `reused_placements`，定位源分子 `abbe3f5391ecb8c6b86fcb3152800d38` 及路径 `one_with_repeat`。方向为 FR，穷扫期望坐标为 `[[0,130,280],[772,902,280]]`，实得 `[[false,130,280],[772,902,280]]`。C 有 5 对、D 有 6 对通过科学核对，两臂均阻断效率汇总。将同一变异注入门槛重放也定位到该首差。原三项反例、合法 JSON 往返以及 `true/1`、`0.0/0` 等别名均已复验。[回归夹具](../tests/test_xt2_sample_reuse.py#L263)

重生成的四格正确性报告仅更新两份方法哈希，原 32 条分子记录及科学证据逐项一致。报告 SHA-256 为 `cddc9ccf0638f7a43d2dad1e115e17fd28f10263520d58b1e6bf8decff4a7105`。[正确性报告](../results/xt2_sample_reuse_145_correctness.json)

| 实际检查 | 结果 |
| --- | --- |
| XT2 复用定向回归 | 13 项通过 |
| 锁定依赖下全量 unittest | 909 项中 908 项通过，1 项因缺 V21z FASTA 面板跳过 |
| PE150 主线与 XT2 样本专项 | 主线退出 0，样本专项 64 项通过 |
| 严格冻结复评及计时预检 | 66 份回执及稳定评分与封存一致。预注册计划与正确性门槛通过 |

上述返工复验均在正式计时之前完成。

## 正式计时预注册

正式计时按 [固定顺序和资源上限](../benchmarks/xt2-sample-reuse-145/plan.json) 在同机 CPU 0 一次串行完成，共 24 次尝试。每个样本重复三次，每次按表连续测量同臂的原扫描与复用。样本、臂及同臂两个变体的顺序按预注册表交替。各次用新隔离进程、单线程、同一 Python 3.13.15 锁定环境和共享 OS 页缓存。CPU 0 需要在执行机的允许掩码内。沿用 #141 的匿名输入描述符、挂载白名单、固定输入与候选额度、每例墙钟和 CPU 30 秒、树 RSS 1 GiB、每描述符 12 MiB、总墙钟 2,100 秒及总存储 96 MiB。文件名、样本编号、评分键和归档预测均从预测进程隔离。

逐次墙钟从匿名输入读入、摘要校验和启动前开始，至预测及 stderr 持久落盘结束，包含约束、推导和 D 的嵌入与形态。沿用原约 10 ms 进程树 RSS 采样与 worker 资源峰值补偿，短峰存在采样误差。收齐后在测量区间外独立核对持久化的预测。逐次记录扫描、推导、回退、异岛探针、墙钟、树峰值 RSS、失败阶段和文件摘要。每臂基于六对读数报告复用减原扫描、墙钟和 RSS 比及其配对中位数、绝对中位差和极值。任何科学差异停止效率汇总，仍保留首次差异及逐次读数。失败或中止留存回执。零收益、变慢、内存代价及证据不足均保留，结论范围为这两条同观测的公开开发样本。

独立只读审查通过并由队长派发正式运行后，使用干净的已提交任务版本执行以下入口。计时程序比对四格完整正确性报告，校验当前方法和预注册文件的绑定。通过后独占创建批次目录，记录版本、固定顺序、原输出、计量与盖章。

```bash
.venv/bin/python -B -m scripts.xt2_sample_reuse_timing run
```

## 唯一一轮正式计时

正式批次在原实测提交上启动一轮，退出 0。脱敏运行元数据保留实测提交 SHA，公开分支采用相同的预测、审计、计时、测试及依赖文件。CPU 0 单线程串行完成预注册的 24 次冷启动，尝试阶段共 185.630 秒。实测基线为 `ffa9a39d3e8c5281d9837929516f8f01731f7983`，#144 公开审计为 `d32ed24856465d5fc4a76635f8bf0ad43d56989b`。计划 SHA-256 为 `6f94b6cd53e3db8492cbda741c79c612cb7846de027b2e076a98f006775b0990`，正确性报告 SHA-256 为 `cddc9ccf0638f7a43d2dad1e115e17fd28f10263520d58b1e6bf8decff4a7105`。[运行元数据](../results/xt2-sample-reuse-145-evidence/run.json) · [交付审计](../results/xt2_sample_reuse_145_delivery.json)

全部 12 对持久化预测通过独立穷扫和推导回放，首差为空。批次后再次逐对读取持久化预测，核对回执摘要、预注册顺序与配对汇总，并将逐分子审计结果同对应预检格逐值、逐类型比较。每格仍有 8 枚源分子、8 个本岛放置、11 个单株见证放置，两种组成均可行，证据保持未决。原扫描 16 次降至 8 次，另有 8 次坐标推导、8 次异岛探针、0 次回退，原预算仍使用 43 单位。省下的扫描计入 C/D 共享基线。[逐次数据与科学状态](../results/xt2-sample-reuse-145-evidence/summary.json) · [逐分子正确性报告](../results/xt2_sample_reuse_145_correctness.json)

下表用复用减原扫描计算差值，用复用除以原扫描计算比值。括号中为中位绝对偏差和最小至最大值。

| 指标 | C（6 对） | D（6 对） |
| --- | ---: | ---: |
| 墙钟差，ms | +10.482（6.233，−56.917 至 +19.573） | +30.980（8.209，−6.665 至 +49.267） |
| 墙钟比 | 1.001366（0.000791，0.992710 至 1.002516） | 1.004007（0.001095，0.999134 至 1.006438） |
| 树峰值 RSS 差，KiB | −84（66，−152 至 +236） | +38（56，−280 至 +160） |
| 树峰值 RSS 比 | 0.999778（0.000174，0.999599 至 1.000623） | 1.000100（0.000147，0.999264 至 1.000421） |
| 复用更快的配对数 | 2 | 1 |

C 的墙钟方向有反转，配对中位数慢约 0.14%。D 有 5 对变慢，配对中位数慢约 0.40%。两臂均未观察到可重复的端到端净提速。每次总墙钟约 7.7 秒，worker 导入时间中位数约 7.3 秒。RSS 差跨零，峰值采样约每 10 ms 一次，未观察到稳定内存代价。两份匿名样本共享同一观测结构，三次重复只描述该机器、该结构上的运行波动。

## 交付证据

独立审查核对了完整预检、首反例定位、跨臂效率阻断和 JSON 数值类型严格比较。审查复现了 `0 → false` 的首差定位和两臂效率汇总阻断，并核对四组合法样本后通过。反例诊断日志的 SHA-256 为 `288dce01bc86b2821dcbf7d78c0a7611a1f6e403410a7271046c9f4c769e3cb0`。

原件在本地保留，原始封印的 SHA-256 见下表。交付副本沿用 #141 的元数据脱敏做法，移除具体主机、内核构建、处理器标识和 Python 构建详情后重封；24 份预测、24 份回执、24 份 stderr 和汇总逐字节一致。证据目录独立于冻结 #141 档案。每次运行以 `<样本>-<重复>-<臂>-<模式>` 为文件名，扩展名为 `.json`、`.receipt` 和 `.stderr`。[全套预测与回执](../results/xt2-sample-reuse-145-evidence/) · [交付封印](../results/xt2-sample-reuse-145-evidence/seal.json)

| SHA-256 | 摘要 |
| --- | --- |
| 原始批次封印 | `8fd7c4b161c49fed2e6b2260dcc44591617626888a2495f770be95fa02e07811` |
| 交付副本封印 | `22199a059082d080f1c2ceba4b201503e94140a81e85c78ca9951313acdf6a1b` |
| 逐次结果汇总 | `72ac2aa516442fc15fa7a59b110f04fad75fee39bd1f730168e2e6401bb5c1a5` |
| 交付审计与检查日志摘要 | `6ddfe8f9ad829f17d0b6ff530361bc63b2625f0a2e209c1a9239c2e5d13061ad` |

五项交付检查在批次完成后执行，均退出 0。交付审计记录各检查的命令、退出码与日志 SHA-256。预测、审计、计时、测试和依赖文件均沿用实测提交。[交付审计与检查日志摘要](../results/xt2_sample_reuse_145_delivery.json)

| 检查 | 结果 |
| --- | --- |
| 锁定依赖下全量 unittest | 908 项通过；1 项因 V21z FASTA 面板 6 份文件均缺失而跳过 |
| 默认 PE150 主线 | 退出 0，输出 6 组验证结果 |
| XT2 样本专项与复用回归 | 分别 64 项与 13 项通过 |
| 严格冻结复评 | 66 份封存回执通过，稳定评分 SHA-256 为 `d6803f370ca05691b8c2b9580ed1539a95d1a207beb5780b959cc2c32d4b7756` |

从交付提交读取证据并重放科学核对的入口如下。它读取已有预测、封印和预注册样本，不启动计时。

```bash
.venv/bin/python -B - <<'PY'
import json
from pathlib import Path

from scripts import xt2_sample_reuse_timing as timing
from scripts.xt2_sample_reuse_audit import equal
from scripts.xt2_sample_run import sha_file

timing.OUTPUT = Path("results/xt2-sample-reuse-145-evidence")
seal_path = timing.OUTPUT / "seal.json"
report = json.loads(Path("results/xt2_sample_reuse_145_delivery.json").read_bytes())
equal("seal_sha256", report["delivery"]["sha256"]["seal.json"], sha_file(seal_path))
equal("batch_seal", json.loads(seal_path.read_bytes()), {
    path.name: sha_file(path) for path in timing.OUTPUT.iterdir() if path != seal_path
})
summary = json.loads((timing.OUTPUT / "summary.json").read_bytes())
science, first_difference = timing.audit_persisted(timing.load_plan(), summary["rows"])
equal("first_difference", summary["first_difference"], first_difference)
equal("arms", summary["arms"], timing.reduce_pairs(summary["rows"], science))
print({arm: result["valid"] for arm, result in summary["arms"].items()})
PY
```

## 逐次结果

下表按预注册执行顺序列出测量值。24 次均保存预测、无资源失败，科学状态以配对为单位记录在汇总。

| 序 | 样本 | 重复 | 臂 | 模式 | 扫描 | 推导 | 回退 | 异岛探针 | 墙钟，s | 树峰值 RSS，KiB |
| ---: | ---: | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 7 | 0 | C | scan | 16 | 0 | 0 | 0 | 7.711819 | 378640 |
| 2 | 7 | 0 | C | reuse | 8 | 8 | 0 | 8 | 7.725676 | 378588 |
| 3 | 7 | 0 | D | scan | 16 | 0 | 0 | 0 | 7.772782 | 380268 |
| 4 | 7 | 0 | D | reuse | 8 | 8 | 0 | 8 | 7.801171 | 379988 |
| 5 | 8 | 0 | D | reuse | 8 | 8 | 0 | 8 | 7.850945 | 380080 |
| 6 | 8 | 0 | D | scan | 16 | 0 | 0 | 0 | 7.822988 | 379996 |
| 7 | 8 | 0 | C | reuse | 8 | 8 | 0 | 8 | 7.799489 | 378744 |
| 8 | 8 | 0 | C | scan | 16 | 0 | 0 | 0 | 7.779916 | 378896 |
| 9 | 8 | 1 | C | scan | 16 | 0 | 0 | 0 | 7.807261 | 378856 |
| 10 | 8 | 1 | C | reuse | 8 | 8 | 0 | 8 | 7.750343 | 378836 |
| 11 | 8 | 1 | D | scan | 16 | 0 | 0 | 0 | 7.694631 | 379928 |
| 12 | 8 | 1 | D | reuse | 8 | 8 | 0 | 8 | 7.687966 | 380088 |
| 13 | 7 | 1 | D | reuse | 8 | 8 | 0 | 8 | 7.742897 | 380032 |
| 14 | 7 | 1 | D | scan | 16 | 0 | 0 | 0 | 7.698522 | 380060 |
| 15 | 7 | 1 | C | reuse | 8 | 8 | 0 | 8 | 7.685840 | 378804 |
| 16 | 7 | 1 | C | scan | 16 | 0 | 0 | 0 | 7.697521 | 378568 |
| 17 | 7 | 2 | C | scan | 16 | 0 | 0 | 0 | 7.699496 | 378788 |
| 18 | 7 | 2 | C | reuse | 8 | 8 | 0 | 8 | 7.707565 | 378636 |
| 19 | 7 | 2 | D | scan | 16 | 0 | 0 | 0 | 7.696671 | 380048 |
| 20 | 7 | 2 | D | reuse | 8 | 8 | 0 | 8 | 7.730242 | 380044 |
| 21 | 8 | 2 | D | reuse | 8 | 8 | 0 | 8 | 7.701501 | 379988 |
| 22 | 8 | 2 | D | scan | 16 | 0 | 0 | 0 | 7.652235 | 379908 |
| 23 | 8 | 2 | C | reuse | 8 | 8 | 0 | 8 | 7.674242 | 378776 |
| 24 | 8 | 2 | C | scan | 16 | 0 | 0 | 0 | 7.661347 | 378892 |
