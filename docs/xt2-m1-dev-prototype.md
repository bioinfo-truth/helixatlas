# XT2 M1 匿名双端开发原型

每个匿名 PE150 片段定义一个局部放置问题。C 和 D 比较同一批片段、候选和核验记录。D 在共同证据上使用固定点云、局部切向和邻域双端向量趋势。修订版对应 [#137](https://github.com/bioinfo-truth/helixatlas/issues/137) 和 [#136 的合并协议](https://github.com/bioinfo-truth/helixatlas/blob/54dcdf9ad5fccb668a1403a0c781d8ee2da79e10/docs/xt2-m1-m2-preregistration-draft.md)。

## 复跑

```bash
uv run --frozen python -m scripts.xt2_m1_dev_prototype run \
  --package ~/workspace/helixatlas-benchmarks/mvp-dev-v1 \
  --out results/xt2_m1_dev_v3
```

D 的形态输入对照可单独复跑。该入口先生成固定种子的无生物来源玩具包，执行两类检查：一类是原始坐标下的正常入口回归，另一类只切换 D 端口坐标做接口诊断：

```bash
uv run --frozen python -m scripts.xt2_m1_attribution_control \
  --out results/xt2_m1_attribution_control.json
```

回执的 `normal_entry` 段是正常入口回归：冻结回放落盘并由 C/D 两臂经 `scripts.xt2_m1_dev_prototype.run_arm` 消费，核对案例 ID、目标顺序、回放/请求/响应/分臂消费/逐目标核验哈希，再单列 160 个目标的状态转移和 `pair00002` 的 1 例评分。该例用原始坐标，不做质心交换，也不使用 mock 或阈值修改。`controls` 段是端口交换接口诊断，只用于检查 D 判决入口是否可达以及观测等价时是否保留全部备选。

预处理只读包内清单及 `synthetic/input` 的两个匿名 FASTQ，核验校验和、PE150 长度、配对和冲突重放。相同分子 ID 的完全重放幂等，不同物理 ID 各自保留。文库采用 [325, 375] bp 的冻结 insert 区间，R1 在上游，R2 反向互补在下游。实测子集只做通用 FASTQ 配对与格式检查，输出为聚合兼容性信息。

脚本默认对共同回放执行两次冷启动，并分别冷启动一次独立搜索的 C、D 臂。源码与输入校验和、配置、环境版本、几何及实测兼容性见 `*_input_receipt.json`。临时文件只在本次运行专用目录内存储，完整回放与读段保留在运行期间。

## 共同候选与判决

- 共享索引包含有向观测 k-mer 段。每个片段以双端锚点扩展有限的相邻段窗口，只有当前局部窗口进入候选枚举。每个路径假设保存相容的双端放置、偏移和 insert。候选是合法的局部解释，片段内未读到的桥接序列保持未观测。
- 每次冷启动在判决之前冻结同一份候选请求和核验响应，记录候选顺序、失败、缺项、截断、放置与缓存状态。窗口触到未检查的邻接或截断时，该目标记资源未决，已核验的部分放置保留在回执。
- C 使用共同核验给出的类别。D 以固定 15-mer CountSketch 二维点云计算局部切向。邻域按 R1 坐标选取其他物理片段，每个片段贡献一个 R1→R2 向量。D 对有可用判别端口质心的全部候选排序，并把形态首选送入最终判决的证据约束。逐目标 `morphology.decision` 记录拟议类别、完整核验类别、形态首选候选、投票阈值、最终类别/状态及拒绝原因。
- 判决边界：完整共同回放给出多个相容类时，D 记录形态偏好但保留全部已核验类别与放置；形态不能删除仍相容的备选。唯一验证类若被形态的强首选未验证候选反驳，D 保留该类与放置、把状态改为 `unresolved`（原因 `shape_preference_outside_verified_class`）；形态仍不能单独制造类别断言。只有形态首选恰好就是唯一验证类时才维持 `asserted`。坐标交换对照重算同一目标的判决与 C 输出哈希。
- 正常入口回归（原始坐标，无交换）：玩具回放的 160 个目标中，C 为 64 个 `asserted`、96 个 `set_asserted`；D 为 46 个 `asserted`、96 个 `set_asserted`、18 个 `unresolved`。转移计数为 `asserted→asserted` 46、`asserted→unresolved` 18、`set_asserted→set_asserted` 96；18 例只作状态转移计数，其中只有 `pair00002` 做了单例读段级核实。`pair00002` 的读段级独立枚举给出唯一合法类 `P0.2`、唯一放置 `(211,411,350)`；P1.2 只有 R2 反向互补命中、没有 R1。C 断言该放置，D 因形态首选未验证的 P1.2 而撤回断言但保留类别和放置。`score_predictions` + `summarize_transfer` 得到 C correct、D unresolved、`lost_correct=1`、`regressed_to_unresolved=1`、`newly_correct=0`、`introduced_errors=0`，评分分母 1。这是单向降级，不是正向判别能力。
- `*_morphology_input_controls`（在 D 预测文件中）给出本回放上的端口交换接口诊断；开发回放没有唯一验证类，因此单例诊断由上面的玩具入口提供。玩具单例 `pair00001` 交换后 D 状态由 `asserted` 变为 `unresolved`，类别和放置不变，C 预测逐字节不变；玩具等价反例 `pair00003` 交换后形态首选翻转且均过阈值，D 仍保留两个类别和两组合法放置（均为 `(554,754,350)`）。交换只属接口诊断，不构成新增正确覆盖。
- 为什么单例改变的是状态而不是类别：完整核验给出多个相容类时，同一对读段在两类上都能精确放置；若某个判别段被该片段唯一观测到，另一类就不会通过核验。因此用形态删除多类中的任一类都会破坏观测等价。可安全展示的 D 判决差异，是唯一验证类被形态的未验证首选反驳时撤回断言；这不把形态偏好升级为类别断言，也没有新增正确路径。
- `*_replay_receipt.json` 绑定两次回放哈希、请求/响应、分臂字段和全预测哈希。每条逐目标预测指向对应的核验响应哈希。`*_arm_audit.json` 记录数据包访问边界。

## 独立搜索与参考

独立搜索从同样的匿名输入和预算分别起步。C 按固定种子排候选，D 以形态指导核验先后。每个送核的候选首次展开和每次实际核验各记一个单位。共用 verifier、放置上限、停止条件及评分口径，逐目标保存未访问项。该对照测试同一局部候选目录的搜索顺序。

评分端在 k=25 重建观察域并穷举相容放置，再映射回 k=31 的候选编号。按案例和目标 ID 与冻结参考账本对齐，缺漏和重复单列，串案行与未知 ID 不占分母。主报告保留正确、误判、未决和评分证据不足四个格。修订版参考类、逐目标预测、转移和独立搜索分别见 `*_reference.json`、`*_predictions_c.json`、`*_predictions_d.json`、`*_scores.json` 和 `*_independent_search.json`。

[修订版报告](../results/xt2_m1_dev_v3_report.md)给出实际分母、成本、歧义示例、坐标交换及形态状态控制结果。[形态归因对照回执](../results/xt2_m1_attribution_control_report.md)单列正常入口回归（原始坐标）与端口交换接口诊断。开发数据上的判别增益为零，玩具回归只检查入口、分母和状态边界，证据不足以支持正向判别能力或正式门槛。[上一版 v2 报告](../results/xt2_m1_dev_v2_report.md)与[首版冷启动报告](../results/xt2_m1_dev_report.md)保留为历史记录。首批输入只有一个结构案例，左、右臂的隐藏接法仍有观测等价解释。结果适用于这批开发数据的局部放置判别，正式盲评、工作点定标和跨结构家族泛化另属后续研究。
