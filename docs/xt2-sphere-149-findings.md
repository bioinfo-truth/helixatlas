# XT2 M1b #149 单映射有向 sphere 距离证据审计

**配对验证未运行，证据不足。** 在核查的公开范围内，未定位适用于 #149 的已批准可用预算，也未定位覆盖折返误连、合法近邻和接点缺证的可评分点对面板。历史批次只有摘要。#140 的公开合成输入及其独立参考可逐例追溯，参考目标是物理 fragment 的路径放置。两项首关分别缺少可以执行和评分的依据，达到原议题规定的审计终点。[议题 #149](https://github.com/bioinfo-truth/helixatlas/issues/149) · [固定路线图第 163 行](https://github.com/bioinfo-truth/helixatlas/blob/016b5049732f37a8ddb68807444fb2112d21faf6/ROADMAP.md#L163)

## 原件与公开开发材料

| 核查对象 | 实际找到的内容 | 对 #149 的适用范围 |
| --- | --- | --- |
| 第 05、06、18 轮纯几何资料 | 固定进度明确将三个轮次列为几何数字的合并来源。88 个案例、624 对预给端点在整图和逐段枚举上判断相同，整图少展开 84.6%，仍误连 70/624，原纠错目标已运行但未达标。另有接点删点摘要，两条件各 64 张主图，删远处得到 58 正确、6 未决，删接点附近得到 13 正确、51 未决。 | 已核对固定进度、路线图及 M0 台账。公开位置未定位可把逐对 ID、点云坐标与方向、候选、可见读段、预测和独立评分联结起来的原始记录，也未定位轮次与各结果行的对应。保留原统计，两个分母均留在原实验。 [固定进度第 13–21 行](https://github.com/bioinfo-truth/helixatlas/blob/77d2b8fa113d09d254ab1f9b42e156c2f35ffa4d/docs/status/2026-12-08-helixatlas-progress.md#L13-L21) · [M0 原件缺口](https://github.com/bioinfo-truth/helixatlas/blob/54dcdf9ad5fccb668a1403a0c781d8ee2da79e10/docs/xt2-m0-evidence-audit.md#L24-L37) |
| #140 公开开发面板 | 核对了 10 例的两端匿名 FASTQ 及对应评分参考哈希，参考中共 8,400 个 `fragment`/`pair` 目标。案例清单的 `shape` 是分叉、重汇、分支臂和候选路径的计数。参考以目标 ID 索引 `label` 和 `placements`。原评估涵盖参照、平行支路、短共享段串联和长共享段间隔。 | 可复用为输入和放置评分契约参考，也为正、负及歧义对照提供开发素材。所核对的归档没有 #149 的折返候选点对、同映射点对坐标及关联的独立邻接/可辨标签。#140 原 C/D 输出对应 8,400 个 fragment 目标，不能改用作本题点对分母。 [公开材料索引](https://github.com/bioinfo-truth/helixatlas/blob/92678975214b77ae4179405c71176ccb899b7137/benchmarks/xt2-m1b-140/README.md) · [冻结案例清单](https://github.com/bioinfo-truth/helixatlas/blob/92678975214b77ae4179405c71176ccb899b7137/benchmarks/xt2-m1b-140/oracle-recheck/cases.json) |
| #147 验收、草稿 #148 | 三个短串的覆盖证书预算复核保留跨臂见证和合法备选。主例 `short_series-1-600 / fragment00014` 的两种 seed 放置均保留。向量开关试验未运行。 | 接法证据和歧义处理可作协议参考。公开验收图是约束与片段见证示意；其端口和放置回执没有本题要求的折返点对和单映射距离开关结果。 [#147 验收](https://github.com/bioinfo-truth/helixatlas/issues/147#issuecomment-7585312704) · [#148 草稿](https://github.com/bioinfo-truth/helixatlas/pull/148) |
| 公开基线的 PE150 开发对照 | `fragment_ideal_validation` 提供分子级放置、穷举和等价类核对范例。局部接触 findings 中有六个随机合成接法反例，用新增双端起点的观测收缩竞争接法。 | 可复用证据去重、缺桥未决和合法备选保护思路。合成对照切换的是输入桥接观测，未提供同一映射的候选点对及独立点对评分。真实文库诊断只用于核对接口和来源范围。 [PE150 结果](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/docs/fragment-ideal-pe150-findings.md) · [局部形态合成对照](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/docs/fragment-context-morphology-findings.md) |

## 公开基线的实现边界

公开 `codex/source-sync-20261208` 指向 `72d3b9d6d36b8c78fed5cd22fe325d92aa691431`。`walk_segments` 提供定向 k-mer 编码及观测区段。`bridge_is_valid` 给定候选桥接 placement 后核对分子身份、方向、重叠和文库几何。`find_context_contacts` 从已核验布局提出接触并保留未解。`score_reconvergence_geometry` 在给定序列走廊中计数可行 walk，用于诊断重汇，接口没有读段、独立分子或点对。上述入口可供复用核对，公开基线未定位能在同一固定点对回放上单独打开附加距离、留存观测见证和停止原因的登记实现。[有向编码](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/helixatlas_sphere/codec.py#L77-L108) · [双端核验](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/scripts/fragment_seed_geometry.py#L35-L66) · [局部接触](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/scripts/fragment_context_morphology.py#L115-L160) · [走廊诊断](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/helixatlas_path/reconvergence_geometry.py#L16-L43)

`build_sphere_pathlet_graph` 用观察到的 pathlet 词表生成合法向前移位边，边本身不携带跨接分子见证。`bounded_sphere_bridge_walks` 在已指定的步数上枚举合法 shift；端点重叠不相容与超过输出上限都可能返回空元组。候选数等于输出上限时仍返回全部路径。`_discover_bounded_bridge_walks` 将至少包含一条未观测边的 walk 保留为候选。复用这些原语时需要从候选点对追溯有向 occurrence 及独立分子，分别记录合法性、实际见证和预算截断。把空元组直接计成排除会混淆本题的真邻接误排和资源未决。[前向 pathlet 图](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/helixatlas_path/embedding.py#L246-L281) · [有界 shift 枚举](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/helixatlas_path/sphere_automaton.py#L94-L122) · [条件桥接候选](https://github.com/bioinfo-truth/helixatlas/blob/72d3b9d6d36b8c78fed5cd22fe325d92aa691431/helixatlas_path/sphere_evidence.py#L302-L356)

#137 的 `scripts/xt2_m1_dev_prototype.py` 位于公开上下文 `60fa7d7f9b9603d8d7fb1ec827a18034554ff8f5`，基线文件树中无该入口。其固定报告说明了二维点云、切向和配对向量参与的 C/D 回放，以 fragment 的全部合法路径放置计分。即使引入该入口，仍缺同图同点对的附加距离开关、点对独立参考和本次限额。本次审计的最小可交付目标就是当前公开基线；后续若两关补齐，可先核对能否在基线上用已有原语接上已登记的距离规则。跨栈复用须有经确认的最小依赖，当前未发现可直接替代的新基线。[#137 固定回放报告](https://github.com/bioinfo-truth/helixatlas/blob/60fa7d7f9b9603d8d7fb1ec827a18034554ff8f5/results/xt2_m1_dev_v3_report.md)

## 方法登记、消耗与剩余额度

| 核查项 | 适用于 #149 的依据 |
| --- | --- |
| 方法登记 | 草案建议先登记几何/拓扑方法，M1–M2 合计最多三类方法，参数变体、索引和工程变更计入所属方法的额度。§4 定义单视图 sphere 消融；未找到本次距离定义、输入域、参数、停止规则和执行版本的冻结登记。 |
| 轮次消耗与剩余预算 | 草案建议每类一轮公开诊断及至多一次预登记修订，M1、M2 独立评估各一次。历史第 05、06、18 轮只有合并出处，无法核入本协议的方法轮次消费账。核查了 #136 的验收、#149 原文及其评论（读取时无评论），未定位可扣减的本次轮次、案例或总计算额度。剩余值无依据。 |
| 计量单位与每例上限 | §4 的独立搜索记首次展开候选状态与逐条核验请求，批量按条目计，同时登记实核和缓存命中。§6 要求冻结每例墙钟、RSS、候选上限及总 CPU、并发、存储限额。未定位 #149 的附加距离状态/访问计费、与共用服务的记账边界及每例数值上限。代码默认值只能限定各原入口。 |
| 邻项限额 | #140 的 128 计费单位/目标、每次 90 秒、2 GiB 虚拟地址空间和总测量 45 分钟属于该评估；#147 的 128 单位/seed 用于向量覆盖证书复核。进程虚拟地址空间和 RSS 也是不同量。这两项无 #149 可用余额依据。 |

预算口径以固定协议为准。#136 验收明确记录阈值和预算仍待定标。未发起 #149 诊断或计量轮次，也未为补齐额度自行估算或执行预跑。[协议 §4](https://github.com/bioinfo-truth/helixatlas/blob/54dcdf9ad5fccb668a1403a0c781d8ee2da79e10/docs/xt2-m1-m2-preregistration-draft.md#L71-L83) · [协议 §6](https://github.com/bioinfo-truth/helixatlas/blob/54dcdf9ad5fccb668a1403a0c781d8ee2da79e10/docs/xt2-m1-m2-preregistration-draft.md#L102-L114) · [#136 验收](https://github.com/bioinfo-truth/helixatlas/issues/136#issuecomment-7546528167) · [#140 限额](https://github.com/bioinfo-truth/helixatlas/blob/92678975214b77ae4179405c71176ccb899b7137/benchmarks/xt2-m1b-140/preregistration.md) · [#147 限额复核](https://github.com/bioinfo-truth/helixatlas/issues/147#issuecomment-7585312704)

## 读数与归因

| #149 要求 | 当前状态 |
| --- | --- |
| 假近邻纠正、真邻接误排、转为未决、原判保持 | 配对统计未生成，四类的分子及相应分母均未测。 |
| 两臂正确、误判、未决及首个误删反例 | 未运行，未测。无点对级预测、评分、图表或反例回执。 |
| 两臂端到端墙钟、峰值 RSS、展开、实际核验及缓存命中 | 未运行，未测。上方历史指标继续属于原实验。 |
| 附加有向路径距离贡献 | 未测。可归因的对照须固定嵌入、同一批有向候选、合法移位、配对几何及其它共同观测，只切换附加距离核验。 |
| 完整形态贡献 | 本项无法归因。固定 D 的两臂均可见相同单图形态；完整形态的主读数需要同候选、同回执且 sphere 核验能力相同的 D vs C。#140 冻结效率结果沿用自身口径。 |

恢复条件由研发协调对接项目负责人确认。需要有适用于本项的冻结方法记录及可用轮次与额度，并取得可追溯的匿名 PE150 面板或历史原件。面板须把不透明点对 ID、同图读段坐标、方向和候选冻结到同一输入哈希，并把可观测性与独立评分参考留在评分侧。若补得历史逐对原件，再核对其 624 对的原分母及逐对预测。新开发面板单独报告。基础证据保留 seed 边界、原始物理分子、可替换放置与有向重叠。在候选点对上，有方向与相对位置一致的跨接观测可以支持连接。只有受核验证据或硬约束排除域内全部合法备选时才判不相容。无桥见证且仍有相容解释时记缺观测，尚有可能改变判断的未查范围时记资源未决。首例误排须保留原始反例并按冻结规则停止扩展。[协议逐例评分与停止规则](https://github.com/bioinfo-truth/helixatlas/blob/54dcdf9ad5fccb668a1403a0c781d8ee2da79e10/docs/xt2-m1-m2-preregistration-draft.md#L43-L57) · [执行与停止](https://github.com/bioinfo-truth/helixatlas/blob/54dcdf9ad5fccb668a1403a0c781d8ee2da79e10/docs/xt2-m1-m2-preregistration-draft.md#L104-L114)

## 只读复核入口

- 通过 GitHub 读取 #149 正文和评论、#136 验收、#140 及 #147 验收与 #148 草稿。仓库内以 `折返`、`624` 与 `70`、`方法登记`、`sphere` 与 `接点缺证` 检索 Issue 标题及正文，命中限定于 #136 和 #149。用 `git ls-remote --heads origin` 核对公开的 `codex/source-sync-20261208` 与 `docs/xt2-m1b-140-evaluation`。仅查看固定对象及原生工作区，未检出邻项栈。核查范围限于公开引用提及的仓库资料，封存材料未访问。
- 用 `git show <固定提交>:<路径>` 读上文链接的协议、进度和代码。用 `git ls-tree -r --name-only <固定提交> -- benchmarks data docs figures results scripts` 在基线 `72d3b9d6d36b8c78fed5cd22fe325d92aa691431`、早期路线图 `5e7bdd73b84705ea25d675672d413d3454b9b7a5`、固定路线图 `016b5049732f37a8ddb68807444fb2112d21faf6` 查 `xt2|fold.?back|hairpin|topolog|端点|折返`，只核对公开条目。用 `git grep -n -E '折返|624 对|70/624|接点缺证|附加有向|额外有向|第 05、06、18 轮' <固定提交> -- ROADMAP.md docs/wiki/algorithm-concept.md docs/status docs/xt2-m0-evidence-audit.md docs/xt2-m1-m2-preregistration-draft.md` 在固定路线图、协议和进度上复核命中，回到上文摘要和纸面方案。该核验的结论限于已查来源。
- 下列命令复核公开 #140 档案中 10 例的两端输入和独立参考哈希及评分字段。外层清单和两个归档的 SHA-256 也已与同版本 `SHA256SUMS` 对照。复核只读 Git 对象和归档成员，无需运行推断、评分或解包到工作区。[#140 归档校验清单](https://github.com/bioinfo-truth/helixatlas/blob/92678975214b77ae4179405c71176ccb899b7137/benchmarks/xt2-m1b-140/SHA256SUMS)

```sh
python3 - <<'PY'
import hashlib
import io
import json
import subprocess
import tarfile

root = '92678975214b77ae4179405c71176ccb899b7137:benchmarks/xt2-m1b-140/'


def read(name):
    return subprocess.check_output(['git', 'show', root + name])


checksums = {name.removeprefix('./'): digest for digest, name in
             (line.split() for line in read('SHA256SUMS').decode().splitlines())}
members = ('cases.json', 'packages.tar.gz', 'scoring.tar.gz')
objects = {}
for name in members:
    key = 'oracle-recheck/' + name
    objects[name] = read(key)
    assert hashlib.sha256(objects[name]).hexdigest() == checksums[key], key

cases = json.loads(objects['cases.json'])
target_count = 0
schemas = set()
with (tarfile.open(fileobj=io.BytesIO(objects['packages.tar.gz'])) as packages,
      tarfile.open(fileobj=io.BytesIO(objects['scoring.tar.gz'])) as scoring):
    for case in cases:
        name = case['case']
        for filename, expected in case['input_sha256'].items():
            data = packages.extractfile(f'packages/{name}/{filename}').read()
            assert hashlib.sha256(data).hexdigest() == expected, (name, filename)
        reference = scoring.extractfile(f'scoring/{name}.json').read()
        assert hashlib.sha256(reference).hexdigest() == case['reference_sha256'], name
        targets = json.loads(reference)['targets']
        target_count += len(targets)
        schemas.update(tuple(sorted(target)) for target in targets.values())

print(len(cases), target_count, sorted(schemas))
PY
```

复核输出 `10 8400 [('label', 'placements')]`。工作区工程回归采用 `$HOME/.local/bin/uv run --frozen python -m unittest discover -s tests -v`，与上表科学读数分开。完整控制台记录位于原生工作区 `results/xt2-149-checks/unittest.log`。
