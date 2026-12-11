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
