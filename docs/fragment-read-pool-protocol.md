# 混合 paired-read 池的局部证据发现与流量验收

开发种子 12391 通过后冻结。六个留出种子为 12401–12406。

| 文件 | SHA-256 |
| --- | --- |
| `scripts/fragment_read_pool.py` | `ac9273d893a4beebb19726cd08a24e0be01b0e9a07f9e689a2ed764ba169be9c` |
| `scripts/fragment_read_pool_pipeline.py` | `e15fd279313199833e723b23a151bd146a6a291e025da1dfea14bd8c68f8536c` |
| `scripts/fragment_read_pool_validation.py` | `8b64f92681fcfe4e1dd60c1fffb4b8cb0cdf0ecb6184508c28bccdeb32021e48` |
| `scripts/fragment_window_join.py` | `36ca7c650e36aa8be835c56e1e1d1969f1527946a00c51165b2f485afab450d4` |
| `scripts/fragment_window_join_validation.py` | `d4b76cdbd578e34127679167cbca9da96bdfa70e11581ea25b9c83ec56f1a564` |
| `scripts/fragment_calibrated_flow.py` | `ca5a101f21887c4cff42533d3272d05faf7baef226f562e603cbc53819b183f4` |
| `scripts/fragment_calibrated_flow_validation.py` | `c7e0f4ef682888198ae04ba809b3f775fd7dc6a8c11d68a0910c8c7228f5f896` |

## 两阶段输入与判定

输入包括两个双端各 40 bp 的 seed、一个未分组的 40 bp paired-read 池和局部生长边界。以物理 ID 去重。为不同定向 read 内容建立共享的 14 bp pathlet 倒排索引。每个 seed 从自身 R1 的有方向位置传播候选，独立 R2 命中仍作为另一 frame 线索。共享词和候选可达性提议窗口成员。实际放置由现有有根字面重叠、双端几何、来源及闭包做验证。未招募记录保留 ID，单端或双端部分锚点保留但不计成完整放置。生长边界和支持分子的 insert 沿用[双窗口方案](fragment-window-join-protocol.md)。

来自同一未分组池的重复分子可能在两个根下都可放置。要进入进一步推断，每个候选位移还需双向根上下文支持。一个窗的固定放置须完整见证另一 seed R1 的碱基，且该 R1 在窗内已证实足迹中的位置唯一，并与该位移一致。完全相同的两条 seed R1 也保持未解。否则保存条件位移、局部放置及证明，返回 `frame_evidence_unresolved`。这一条件验证当前观测坐标范围里的相容性。更广的覆盖、反向关系及两个 seed R2 的实际坐标仍属该范围之外。

流量阶段接受已声明的理想采样规则。规则给出 marker 捕获布局、每区域捕获布局和位点、校准产额、copy 上下界及可选的 acquisition library 名称。该名称只区分计量采集与上下文采集，计量采集中所有记录使用同一标签。记录的 marker、区域流量或上下文角色由已证实的双端布局推导。两个重复位置同为区域流量时保留完整的分配选择。若同一记录的备选布局跨越不同角色，或该采集中有未放置的物理分子，保存角色域和布局，返回 `sampling_role_unresolved`。缺少 marker 或区域流量证据时保持未解。不同来源采样能够在原始序列和几何上完全相同，该情形需保留采集来源。单一同质采集可省略 `library`。

## 冻结对照

- 六个种子各跑上轮的五种 genome/copy 场景，共 30 个小面板。合并两窗输入，加入一条无根支撑记录，以及一条两端都能分别锚定但不满足任一已允许 insert 的重复区干扰。核对相对位移、全部原可行双端放置、两种局部路径接法、推导的 marker 和区域计量 ID，以及全部 genome/copy 组态。由给定名单入口与逐物理分子独立穷举作为对照。两个干扰分子均不进入完整放置。通过条件为所有可行解释一致。
- 构造两个不同背景共享一段重复的对照。两窗有同一候选重复分子，也能给出条件位移。缺少双向根上下文时保留该位移和各自证据，联合层保持未解。另核对稀疏分支、相同 ID 重放和冲突、采集来源冲突、无采集标签时的同质采样、计量角色歧义、未放置的计量观测和三类资源耗尽。
- 固定两个重复位置、校准分子及种子 12401。在同一 pool 把独立物理 ID 从 2 千增至 2 万及 20 万。新增约四分之三是已有重复轨迹的覆盖，约四分之一是与当前根不连通的背景。所有新增读段只加深已知内容。分开记录登记与索引、发现及原始核验、联合匹配、角色推导、genome/copy 求解。发现、字面核验和求解的结构操作计数须跨三档稳定，保存全部稀疏分支和 28 种可行组态。
- 固定 2 千个独立物理 ID 及种子 12406。第一组将重复位置从 2 增至 3、4 个，同时延长根之间的支持范围。第二组固定两个重复位置，将观测分叉位点从 2 增至 3、4 个。检测所有真实位置及分叉均保留，报告工作量，阶段只启用局部求解。

```shell
.venv/bin/python -m scripts.fragment_read_pool_validation > results/fragment_read_pool.json
.venv/bin/python -m scripts.fragment_read_pool_pipeline input.json
```
