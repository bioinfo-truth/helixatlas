# 双 seed 校准流量与 genome/copy 验收

开发种子 12291 通过后冻结。六个留出种子为 12301–12306。

| 文件 | SHA-256 |
| --- | --- |
| `scripts/fragment_calibrated_flow.py` | `ca5a101f21887c4cff42533d3272d05faf7baef226f562e603cbc53819b183f4` |
| `scripts/fragment_calibrated_flow_pipeline.py` | `07378efa858aa5ea6b1a74af5c5bb23fc7d2f524be8160dee036ee571e1a91e7` |
| `scripts/fragment_calibrated_flow_validation.py` | `c7e0f4ef682888198ae04ba809b3f775fd7dc6a8c11d68a0910c8c7228f5f896` |
| `scripts/fragment_window_join.py` | `36ca7c650e36aa8be835c56e1e1d1969f1527946a00c51165b2f485afab450d4` |
| `scripts/fragment_window_join_validation.py` | `d4b76cdbd578e34127679167cbca9da96bdfa70e11581ea25b9c83ec56f1a564` |
| `scripts/fragment_joint_flow.py` | `6a569bd74b51ce7df67b9567588564c1dc8b7f0559d0c1be2774bfa12b958732` |

## 输入、校准和可行性

沿用双 seed 联合面板。两个窗口各由两端 40 bp 的 seed 定义，通过同向重叠和物理分子放置求相对位移。支持分子也是同长错位 reads。各窗输入原始观测和根生长边界。局部起点范围、insert 和重复结构见[双窗口冻结方案](fragment-window-join-protocol.md)。

在每个候选位移下，给定理想校准的采样设计。设计声明单 copy marker 的布局与物理采样 ID，每个 marker copy 每单位丰度的整数产额，copy 区域的双端捕获布局和测到的位点、每区域的 copy 上下界及采样产额，以及被计量的物理分子 ID。marker 和区域流量使用不同物理采样 ID。等位计数、丰度单位总数、分子放置以及不同位置之间的分配从原始观测和有根放置求出。一个未参与计数的完整双端分子仍可提供同一 genome 上的连锁约束。整个分析以确定性、完整计量、正整数丰度单位和给定范围内的 copy 数为条件。

解释由候选位移、各 genome 的区域 copy 状态和丰度、支持这些状态的原始放置选项及组容量共同定义。组根据采样角色保留所有原有物理 ID 和原有窗口来源。每个物理分子最多分到一个放置及一个来源。每个 genome 的计数需单独符合其丰度乘 copy 数和校准产额。同一外观的等位状态来自多个 genome 时，各来源的精确流量也分别约束。未参与计量的双端连锁要求在同一 genome 上存在与已观测位点相容的 copy；未测序的间隔仍保持未知。计量未覆盖已观测的变异位点，或任一候选位移缺关键校准证据时，整体下界保持未解。计量模型与所有证据冲突时报告校准条件下的冲突。

枚举给定范围内的所有可行 copy 状态组合及其权重，分别保留最少 genome 数和其他尚相容的解释。合并的等价来源在被计量的区段具有相同 copy 状态。流量紧约束下的分子布局以联合分配约束保留，可查询指定分子组在指定双端布局上的精确数量。单 genome 被排除时，输出适用的整倍数证据及候选排除计数。若联合窗口或 genome 求解预算耗尽，保留已获得的局部结果。

## 五个正式对照

所有对照保留两个可独立变化的 A/G 区域和两个共享同序列双端分子的重复位置。观测仍为 seed 定义的局部问题。独立程序在模拟模板上逐偏移查找原始双端，再逐物理 ID 穷举来源和放置，核对全部 genome/copy 组态及重复区的精确分配查询。

| 对照 | marker 分子 | 每个 A/G 区域的 A、G 各自分子数 | 两个重复位置的合计分子 | 通过条件 |
| --- | ---: | ---: | ---: | --- |
| 单 genome 多 copy | 1 | 1 | 3 | 仅一个 genome 可行，两个 A/G 区域均需双 copy |
| 两个 genome | 2 | 1 | 4 | 一个 genome 的整数倍流量不成立，保留两种双 genome 接法 |
| 两个 genome 加双端连锁 | 2 | 1 | 4 | 加入 A–A 后双 genome 接法由 2 种收缩到 1 种 |
| 两种 genome 数都可行 | 2 | 2 | 6 | 数量可为 1 或 2，单 genome 保留重复分配 2/4、4/2，双 genome 另外允许 3/3 |
| 两种 genome 数加双端连锁 | 2 | 2 | 6 | A–A 使可行组合成为严格子集，1 和 2 两种 genome 数仍可行 |

附加对照验证同 ID 重放、交换窗口和观测顺序、校准行内重复 ID、物理计数与校准产额同步放大一倍、某来源独有的配对证据不能借用另一来源的等位容量、缺失 marker／流量放置／变异区域、给定 marker 产额不整除、copy 界冲突、求解与精确查询限额，以及未知 bridge 的保留。

```shell
.venv/bin/python -m scripts.fragment_calibrated_flow_validation > results/fragment_calibrated_flow.json
.venv/bin/python -m scripts.fragment_calibrated_flow_pipeline input.json
```
