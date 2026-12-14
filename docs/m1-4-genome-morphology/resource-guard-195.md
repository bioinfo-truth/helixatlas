# #195 · 逐库资源守卫

依据 [E2a §4](e2a-192.md) 与 [#190 事件存档](e1-190/record/events.jsonl)。
历史 peak 是组累计值，max=22、OOM=0，首触时刻和峰值构成均未知。
归档 controller、guard、isolate 仅供对照。这里沿用单主控、逐库只读输入和
独立输出，以及 joint panel 的 exec 前入组方式。未接入历史运行、图表达或评分端。

## 调用契约

在仓库根目录用 Python 3.13。以下是接口示意，本单只运行下文合成测试。

```python
import json
from scripts.m1_4_guard_linux import delegated_leaf
from scripts.m1_4_resource_guard import Guard, Library

def supervise(parent, disk, plan, receipt):
    with delegated_leaf(parent, disk) as leaf:
        guard = Guard(leaf, switch_bytes=1 << 30)
        try:
            guard.run(plan)
        finally:
            for row in guard.log:
                print(json.dumps(row), file=receipt, flush=True)
```

- plan 是预先构造好的 Library 元组。每库传入匿名名、有序的
  `((阶段名, 命令), ...)`、必填的独立摘要核验命令。命令为
  `(只读输入绝对路径, 独占输出绝对路径, 沙箱内可执行文件绝对路径, *参数)`。
  例如仅含合成文件的核验可用
  `(src, out, "/usr/bin/sha256sum", "--strict", "--check", "/in/expected.sha256")`，
  摘要表由可信侧提供，文件名相对 /out。核验非零即停。调用方须保证摘要覆盖
  全部封存件、封存命令在退出前同步文件和目录，核验后禁止修改。
- 准备、构图、封存、回放、归档分别给独立命令，禁止把多个阶段塞进单个进程。
  回放依赖的封存核验也要作为回放前的独立阶段列出。每阶段退出并核实整组为空，
  由内核回收句柄和 mmap，库末再次核验。换库前及入组后复查 current，
  默认上限 1 GiB，仅开发参数。没有清缓存或 DONTNEED 操作。
- 仅限受信单线程主控和独占、已委派、启用 cpu 和 memory 的 cgroup v2 父目录。
  需允许创建叶、迁入子进程、读峰值与事件、使用 pidfd 发信号、写 cgroup.kill。
  主控和看门进程留在组外。新叶设 2 CPU 配额、4 GiB、swap 0、禁止子组。
  需要 Linux、/proc、/usr/bin/bwrap、用户及 PID/网络/挂载命名空间、合适的
  /usr 运行时。可信调用方预审路径和命令，/in 只读，/out 独占可写，
  不得映射宿主控制文件、敏感数据或可改写 cgroup 的接口。disk 指向输出文件系统。
  墙钟与暂存硬限须另由授权环境执行。未提供委派或隔离条件即停，不降级到裸跑。

## 停机与证据

每个叶和 Guard 只可领取一次。先订阅 memory.events，再取基线并立即复读。
单事件循环串行判停和放行，入组的可信引导程序先等管道字节，放行前再次确认引导进程存活且是叶内唯一成员。
身份丢失时关闭许可管道，独立等待引导进程退出，即使叶已空也不能跳过。放行后
随后立刻再读。最后一次读取与放行之间仍存在内核事件竞争窗口，可能已放行当次
工作，发现后立即停组，后继启动为零。POLLPRI 加 100 ms 超时，调度和读数均耗时。
看门进程发现主控管道 EOF 时直接用预开的 cgroup.kill 清组。主控检查看门进程退出，
不保证检测进程卡死。正常故障先对专属叶成员固定 pidfd，再统一复核成员资格并发 TERM。
从请求起独立计时，遍历中检查期限。1 s 到期尚未验空时，定时线程可直接对固定叶发 kill，
无需等待成员扫描返回。调度、系统调用和线程切换仍可能引入延迟。强停后再限时 1 s 验空。身份或读数异常
禁止继续，无法验空须人工核查。任何异常禁止复用该叶或补跑。

日志 ns 为单调时间，events 含基线差值和实际读间隔 gap_ns。sample 单位 B，
peak 属整组，sampled_max 仅本阶段采样，RSS 为成员常驻页之和，可能重复计共享页。
缺项见 missing。用 detected、latched、term_requested（含期限）、每次成功发送后的 term、
kill 请求、kill_sent 写入完成及 empty 核对发现至验空耗时。
真实事件时间未知，不能由间隔推出实际发现延迟。日志在主控内存中，主控崩溃
可能丢失，须由外部监督者核实清组和证据完整性。

## 工程回执

```sh
python3.13 -m unittest discover -s tests -p test_m1_4_resource_guard.py -v
```

22 项通过。合成时钟注入 1 或 22 次增量，17 ms 后发现并闭锁发信号，
即时清组模型退出差 0 ms，忽略 TERM 模型 1000 ms 升级并验空。
未清空模型明确失败。复现评审的五成员慢扫描（每次 300 ms），两次快照后
在 600 ms 发送五次模拟 TERM，1000 ms 强停并验空。另测阻塞扫描期间定时强停，
以及成员丢失、被替换、多出成员和引导进程退出时许可写入与后继启动均为零。另测管道拒绝/放行、看门 EOF 和成员变动。
本地无 cgroup 委派，未测内核事件、实际强停、权限、生产隔离、摘要链和真实延迟。
零新增 reads、构图、全量回放、评分、私有真值访问及 C/D。无科学结论。
工程验收后建议单独向 PI 申请 E2a 最多六对局部独立核验、300 s，
不解封、不重建池、不追加 #190 预算。本单不授权执行。
