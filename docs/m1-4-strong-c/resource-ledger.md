# #178 单一交接资源账本

累计上限 900 秒串行机器墙钟（含预检、准备、开发对照、独立参考、验收及协调方收尾复验）；1 CPU、全受限进程树 1073741824 B，零 swap。包络起点 2026-12-11T13:11:13Z；先前无本轮机器对照。所有活动串行。静态控制面时间采用外部时间包络保守计入，不声称宿主 shell 内存受限；受限服务阶段全树峰值由 cgroup v2 内核 memory.peak 计入，未超限。后续从最后累计值继续，不重置。

| 时间（UTC） | 项目 | 结果 |
|---|---|---|
| 13:11:13 起 | 初检 | dr-who-server，任务工作树干净；HEAD 441e33e666dde1bb525db32abd449109e834e4d9；原 shell 属 session-8365.scope，cpu.max=max、memory.max=max，不能用作计量；根不可写。 |
| 13:11:46 | 无目标 systemd 探针 | run-p3218101-i87079229.service，cpu.max=100000 100000、affinity 0、memory.max=1073741824、swap.max=0、cgroup.kill 存在；子/孙继承相同 cgroup 与 affinity，memory.peak 3383296 B，max/oom/oom_kill/oom_group_kill=0，service runtime 21 ms，退出成功。RuntimeMaxSec=10s、TimeoutStopSec=2s、KillMode=control-group，外层 timeout 15s。 |
| 13:13:06–13:13:07 | 原 #171 固定夹具材料化（非对照） | materialize-receipt.txt；guard 阶段 wall=1.045746s、整树 peak=71720960 B、无 memory max/OOM 事件、退出 0，含 uv 创建锁定环境。CPU/oom group/继承门禁通过，40s guard + 50s service + 60s controller。 |
| 其余 | 静态源码核对、查阅 #178、汇总输入哈希、冻结及开发提交 | 包络保守计时；无预测/独立参考/常规验收、无正式开封。 |

执行服务方式（阶段秒数须依据剩余统一额度重新核定，不能填满剩余，留独立审查/回归/收尾时间）：
```sh
export XDG_RUNTIME_DIR="/run/user/$(id -u)"
export DBUS_SESSION_BUS_ADDRESS="unix:path=$XDG_RUNTIME_DIR/bus"
# 示例固定 40s 阶段窗口及清理余量；根据预算分配而非重置。
timeout --kill-after=5s 60s systemd-run --user --wait --pipe --collect \
  -p CPUQuota=100% -p CPUAffinity=0 -p MemoryMax=1G -p MemorySwapMax=0 \
  -p OOMPolicy=kill -p RuntimeMaxSec=50s -p TimeoutStopSec=5s -p KillMode=control-group \
  --working-directory="$PWD" --setenv=PYTHONDONTWRITEBYTECODE=1 \
  /usr/bin/python3 docs/m1-4-strong-c/guard.py 40 COMMAND ARGS...
```
保存完整 controller stdout/stderr、开始/结束时间、退出码和唯一账本增量；若末尾 gate/end 缺失或非零退出，停止后续机器执行，不补跑。服务/进程树实际运行期间的峰值和事件仅代表受限服务，不代表宿主控制面。历史 176 资源不是本轮计量。禁止重复执行来寻找正例。

## 开发交接检查点

冻结提交：`9c9b7a42acb29f7ab96ef3563d83ef609d786313`；该提交独立在任何 C/D 代码执行或对照之前，包含完整输入和规则。原型后续提交只做实现、交接文档、guard 退出边界复核加固。静态 AST 解析、git diff --cached --check 通过；**没有**运行新原型、独立参考、常规回归、正式预测/评分或任何新面板。没有触及核限制；没有模型对照资源或模型指标可报。

截至 2026-12-11T13:18:29Z 已使用首预检起点的保守墙钟包络 436 s；为本地提交/静态收尾和交接预扣至 **460 s**（相对起点 13:18:53Z），因此交给测试成员的可靠余额上限为 **440 s**（900−460），其中仍需保留协调方收尾、独立复核与验收余量。此不是每成员的新 900 s 配额。后续以 460 s 为最小已用值，若交接时真实累计包络超过该值则取更大，并继续逐段记账；剩余不足或无法可靠证实则静态降级，不运行。请勿在触限后重新启动服务。该包络包含材料化/探针实际受限耗时，不重复相加。

## 验证状态归档检查点

协调方交接记录：截至 2026-12-11T13:23:09Z，包络已消耗 716 s，余额 184 s。独立审查及独立测试均未交付固定对照结果；此前两名操作成员未启动固定对照。这不是触限或测试失败。独立测试成员未执行常规验收。

本成员到手核对时刻 2026-12-11T13:23:40Z，按统一起点保守累计 747 s，余额 153 s；保留 60 s 协调方收尾额度后至多 93 s（未扣本轮静态归档）。没有启动任何受限服务、六例或常规验收；本轮工作限静态状态归档，不开展涉及生物序列识别能力的验证。没有新的 gate/end、退出码、测试计数或全树峰值；历史材料化计量不作本轮测量。

截至 2026-12-11T13:24:34Z，统一包络累计 801 s，剩余 99 s（含预留 60 s）。此余额是适用时刻的保守外部墙钟包络，不是运行许可或新增额度，不表示宿主静态控制面的内存受限。后续静态检查及本地提交计入同一连续包络，不能用此快照重置。

## 协调方合入后收尾

协调方重读团队回传版本 1，在来源与团队工作树均干净时，将三个提交快进合入本地任务分支，合入版本为 `76d5715f071df2ae8d581a1d5ce14b062554dd71`。合入后的 `git diff --check 441e33e HEAD` 通过。

2026-12-11 13:25:54–13:26:06 UTC 使用原连续包络的收尾预留启动项目指定的全量 unittest。到包络截至点 13:26:13 UTC 当时尚有 19 秒，阶段上限设为 11 秒以保留系统清理时间。进程树通过单核、1 GiB、零 swap 和嵌套继承门禁。守卫在 11.003824 秒记录时间触限，返回 124，整树所报峰值 335835136 B，无 memory max/OOM 事件。服务运行 11.062 秒，累计外部包络到服务收尾约 893 秒。该阶段含 uv 建环境和部分测试，未得到全套测试汇总，不能报告验收通过。完整回执见 [收尾回归日志](coordinator-regression.txt)。触限后停止计算，无后续测试、对照或重试。

本条更新了团队交接时的常规回归状态。固定对照、独立算法参考、逐例判决及阶段增量仍无新证据。机器时间上限与收尾预留沿用团队预冻结的保守连续计时方式，包含交接等待，非 893 秒纯测试或算法用时。

## 2026-12-11 开发补时（唯一共享包络）

用户最新明确授权按已接受的 1,800 秒开发补时方案，先运行冻结六例，再独立复核和全量回归。保留上述历史账本和归档，不叠加旧余额。补时起点取本成员首次本机预检 `2026-12-11T16:04:58Z`，连续保守包络截止 `2026-12-11T16:34:58Z`（1800 s）；包括控制面、受限作业、收尾以及随后顺序派发的独立复核与回归，空档同样计入，不按成员重置。本成员仅负责一次实际固定对照；后续作业需队长顺序分配并按同一截止时刻核算，资源触限、运行失败或无法可靠计量即停止后续计算。继续采用整树 1 CPU / 1 GiB / 零 swap。同版守卫探针先行；固定对照阶段上限 600 s，服务上限 610 s，外层 620 s，为后续独立复核、回归与协调验收留额度。

领取核对：主机 dr-who-server，任务分支 `antumi/146a6f57-validate-strong-c-cross-region-pairing`，干净 HEAD `76d5715f071df2ae8d581a1d5ce14b062554dd71`；部署原型 `3a0be51dd06f55fdadfac5cf5dec2b25f113dc3c`，冻结 `9c9b7a42acb29f7ab96ef3563d83ef609d786313`。领取时 `one-run-receipts` 不存在、Git 无其历史条目，旧归档覆盖 0/6、未评估 6/6。manifest SHA256 `7bd8e1955c45df1b9b3a8aae52a9ecaff9c73460babcbdc7cabc7e1a6b93671f`，guard SHA256 `7456acf1334c9380df6aaceebb16b3d8917de623f67a5e63c812ff0cd5e17a94`；仅追加证据，不改分析代码、夹具或门槛。

| 补时阶段（UTC） | 结果、测量及证据 |
|---|---|
| 16:04:58–16:05:47 | 干净版本及输出不存在检查、冻结输入和源文件 SHA256 检查全部通过，不读 scoring；[freeze-check.txt](development-run-evidence/freeze-check.txt)。 |
| 16:06:00 | 同版 guard 无目标探针，gate/inherited/end 完整；CPU affinity 0、cpu.max=100000 100000、memory.max=1073741824、memory.swap.max=0、memory.oom.group=1；子孙同组。实际 guard wall 0.030039757 s、service 62 ms、整树 memory.peak=8826880 B，max/OOM 相关事件全零，退出 0。RuntimeMaxUSec=20s、TimeoutStopUSec=5s、KillMode=control-group、OOMPolicy=kill、Delegate=no，经 service 内查询确认；正常退出后 cgroup 已消失。未故意触发超时（触限须停止）。[controller](development-run-evidence/probe-controller.txt)、[stdout](development-run-evidence/probe.stdout)、[stderr](development-run-evidence/probe.stderr)。 |
| 16:06:11–16:06:12 | 唯一一次固定对照，使用冻结入口、同版 guard（600 s）、systemd（610 s）和 controller（620 s）；gate/inherited/end 完整，guard wall 1.500332191 s、service wall 1.530 s、CPU time 1.356 s、整树 memory.peak=157245440 B，无内存 max/OOM 事件，exit=0，service success，正常清理且组消失。完整证据 [controller](development-run-evidence/fixed-controller.txt)、[stdout](development-run-evidence/fixed.stdout)、[stderr](development-run-evidence/fixed.stderr)。 |
| 16:06:27 | 6/6 单例 JSON 与 inventory 完整落盘，逐文件 SHA256 与控制器/清单一致；inventory SHA256 `68104b5fe9b8bd686c9914baefa06cbd4eaf6be7f99e0ea0409ced1a10d93379`；[完整 SHA](development-run-evidence/receipt-sha256.txt)、[完整性检查及分阶段计时](development-run-evidence/receipt-check.txt)。不涉及独立算法参考、真值评分或全量回归。 |

固定对照原始回执：positive-a、positive-b、interaction、sparse 均 C 多相容未决、触发 D 后仍多相容未决；geometry 继承共同硬唯一，D 不触发；equivalent 结构零不在统计模型域，C/D 未决且 D 不触发。六例均有回执（历史未评估 6/6 仅为旧状态）；没有 C/D 新增软唯一判决。正确/错误数须独立复核后确认，不从原型自报状态推定。上述计量是本次执行的实际增量，阶段无记录不得作 0 耗时；没有重跑、材料化、读取评分或变更冻结条款。

截至 2026-12-11T16:06:52Z，补时连续包络累计 **114 s**，余额 **1686 s**（包含本地提交、后续独立复核、全量回归和协调方收尾；并非新配额）。此后按实际连续时差追加扣费，截止仍为 2026-12-11T16:34:58Z；固定对照成功无触限，未启动其他计算，交由队长顺序派发后续阶段。

## 补时独立验证成员静态交接

截至 2026-12-11T16:08:24Z，共同连续包络累计 206 s，余额 1594 s（原截止 2026-12-11T16:34:58Z 不变，后续控制面及收尾仍实时扣减）。领取时 HEAD 65dbbfa8cd2eb2161b02b481e7274155a9784ec4 干净；封存六例及 inventory 7/7 SHA256 校验通过，冻结 manifest、guard 哈希与账本相符。仅静态核对，未启动独立参考或常规回归服务，无本阶段 gate/end、峰值、测试数量或退出码；不构成独立算法正确性验收。详见 [补时独立验证状态](independent-verification-status.md)。历史记录原样保留。

## 补时开发成员剩余验证交接（未验收）

领取时封存 HEAD `65dbbfa8cd2eb2161b02b481e7274155a9784ec4`、任务分支及主机与指令一致。原待提交报告 SHA256 `d5ccf4e052d3d33bc7f580cf8468bece5f11c254b31df54be5676ae5d58144c5`，原待提交账本 SHA256 `6eb1771bbbb9b665c92452376a3e46879e42092fa5c3e90b9eff35a43f7c0079`，均与上一成员交接一致；报告原样提交，账本仅追加本段。封存六例与 inventory 共 7/7 SHA256 校验通过，guard 及 manifest 哈希与历史记录一致，原型提交至封存 HEAD 的代码、冻结材料和守卫差异为空，git diff --check 通过。

本阶段不执行涉及生物序列重建和识别能力的独立算法复算、边界算法测试或项目全量算法回归。未创建参考实现、未运行受限服务、未重跑六例、未读取真值、未改变算法/输入/门槛/既有回执。本阶段无新增作业计量或资源触限事件；整树峰值、测试数量、测试退出码、新增算法开销均未测，不以开发阶段数据替代。封存执行覆盖 6/6；独立算法核验覆盖 0/6；独立分类的正确/错误/未决数量尚未建立，独立未评估 6/6。仅静态完整性通过，算法正确性、统计有效性、全量回归及同版独立技术审查未获证实，不予验收。本成员不是独立评审人。

截至 2026-12-11T16:09:55Z，补时连续包络累计 297 s，余额 1503 s（含至少 120 s 审查和收尾预留；后续提交和交接仍继续扣费），截止仍为 2026-12-11T16:34:58Z。未重置预算。仅交回本地文档提交；未推送、合并、操作事项或写 source_report。

## 补时最终开发成员状态归档（部分交付）

领取 HEAD `23739d86f2d9104d4c3767490316245fb9bc3a3a`，工作树干净；原执行封存 `65dbbfa8cd2eb2161b02b481e7274155a9784ec4`。本轮仅追加 [现状报告](results.md) 与本账本，不改既有材料，不启动实验、参考或测试。独立审查员工作 `2e8e673d-7bd6-4692-8742-3d43de2a37a0` 确认版本一致，未逐项复核候选、概率、决策，不予验收；验证专员工作 `1eb45652-3ebc-414a-b235-2dd3b0ddd342` 未启动指定全量命令。两者缺口源于成员未执行相关验证，未报告机器启动失败或触限。本轮没有新的受限服务、退出码、测试数、整树峰值或算法开销计量；独立算法核验维持 0/6，原型执行覆盖 6/6。不重复执行唯一公开对照。

归档时刻 2026-12-11T16:13:41Z，按补时统一起点连续包络累计 **523 s**，至原截止 2026-12-11T16:34:58Z 剩余 **1277 s**（含原有至少 120 s 审查/收尾复验预留；扣该预留后理论余量 1157 s）。这是归档时刻的保守墙钟快照，后续静态检查、Git 提交与交接仍计入原包络；绝非新增配额或计算许可。

## 协调合入后的独立复核和全量回归（同一补时包络）

2026-12-11 16:14:56 UTC 重读团队调用 v2，来源树 4529778、返回树 1c5c47d 均干净。账本为唯一合并冲突；保留两边原始记录，合并 cb629ab。核对固定阶段实际 1.500332191 s，guard 配置 600 s 高于补时方案的阶段上限 240 s；启动与环境段至探针约 62 s，至开发对照约 73 s。因而无法签收分段硬停机全部按提案配置。实际资源用量及计量完整性单列。

| UTC | 受限阶段 | guard 墙钟、整树峰值、退出 |
|---|---|---|
| 16:17:51–16:17:52 | 新独立参考，核验既有封存六例 | 0.484916 s，44736512 B，0，完成 6/6 |
| 16:17:55–16:17:56 | 专项边界首轮 | 0.889318 s，127410176 B，1；六项中五项通过，一项测试输入缺行列边际，guard 正常结束 |
| 16:18:27–16:18:59 | 修正测试数据后，首次执行补时方案指定的全量回归 | 32.005812 s，454606848 B，0，649 项含 2 项跳过 |

各服务均绑定一个核、cpu.max=100000 100000、memory.max=1073741824、禁 swap；gate、继承与 end 回执完整，未记录 memory max 或 OOM 事件。全量回归包含全部七项新增边界测试。专项非零退出原因是测试输入漏字段；保留首次失败，修正后纳入原定常规回归。补时后的六例预测仅执行一次。到 16:18:59 UTC 连续包络合计 841 秒，余 959 秒含审查、交接和收尾。先前阶段已含在上述连续时间内。

## 同版审查归档

代码审查员只读审查提交 `998fc1c0247bc22bac675b9919edf35358cd3053`，支持六例统计判读，对分段资源合规与运行时版本绑定保留意见。协调方确认没有记录证明专项 exit=1 后继续全量回归已获同期例外授权。原账本第 49 行的停止条件和首次失败回执原样保留，继续执行列为程序偏差。[独立回执](technical-review.md) · [逐项处置](verified-comparison.md#同版审查后的处置)

下列命令来自本次运行期间已有的工具调用记录，均从当前任务工作树根目录启动。控制器文本在审查后从原临时文件归档为[历史启动器副本](development-run-evidence/postmerge-controller.zsh.txt)。其中截止日期、单次输出名及阶段上限仅适用于已结束的本轮作业。

```sh
/bin/zsh /tmp/helixatlas-178-postmerge-guard.zsh exact-reference 45 "$HOME/.local/bin/uv" run --frozen python -m scripts.m1_4_strong_c_reference
/bin/zsh /tmp/helixatlas-178-postmerge-guard.zsh boundary-checks 30 "$HOME/.local/bin/uv" run --frozen python -m unittest discover -s tests -p test_strong_c_development.py -v
/bin/zsh /tmp/helixatlas-178-postmerge-guard.zsh final-suite 82 "$HOME/.local/bin/uv" run --frozen python -m unittest discover -s tests -v
```

各日志含服务 ID、门禁、起止时间和退出码。运行前没有同步保存源码哈希与 Git 状态；提交后的哈希及本次归档不能补作运行时签名。独立审查没有重跑预测、参考或回归。

补时收尾采用保守连续上界：从 16:04:58 UTC 至 16:22:54 UTC 实际已计 1076 秒，另预扣至 16:23:58 UTC 供文档提交、静态核对与交付回执，合计至多 1140/1800 秒。未使用时间不转作新的作业额度。未运行正式面板或追加六例对照。
