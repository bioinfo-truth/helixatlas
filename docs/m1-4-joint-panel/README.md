# #172 独立跨区配对面板

当前阶段为开发、冻结和回归。[开发交付记录](development-report.html)与 [Rmd 源文件](development-report.Rmd)附计量和回归摘要。协议见[冻结契约](contract.md)和 [169/g0-v1 六项协议](../m1-4-cross-region-joint.md#待-g0-核定的小面板协议)。运行与评分分别需要队长安排和独立原生签收。

## 冻结与签收

从任务 worktree 执行。证据目录须位于 worktree 外，`batch` 必须新建。用户可见记录只保存摘要，匿名密钥、控制和真实来源留在受控证据目录。冻结包含逐文件 SHA-256、初始协议提交、执行代码、锁文件、锁定运行时、已注册输入及案例级证书。匿名密钥每批由系统随机源生成，凭原始密钥可再生相同匿名输入。结构、计数与控制使用已冻结的独立确定域。

```sh
uv_exec="$HOME/.local/bin/uv"
commit=$(git rev-parse HEAD)
"$uv_exec" run --frozen python -B -m scripts.m1_4_joint_panel freeze "$batch" "$commit"
"$uv_exec" run --frozen python -B -m scripts.m1_4_joint_panel verify "$batch" freeze
"$uv_exec" run --frozen python -B docs/m1-4-joint-panel/audit-inputs.py "$batch"
```

独立审查核对规则、材料化尝试、源分离、率清单、适用性、证书和代码，再返回 `freeze` 主题 SHA-256 签收。回执使用 #163 的六字段 JSON，包含 `stage`、`subject_sha256`、`utc`、`reviewer`、`native_result_ref`、`admitted`。在 Antumi 核验审核人身份、原生引用和批准后，将原生结果保留至 `freeze_receipt`。评分阶段使用同格式的 `seal_receipt`。本地入口核验字段、摘要与时序。

## 后续授权运行

普通会话 scope 的子组创建实测权限不足。systemd 用户委派提供可用的 cgroup v2 memory 控制器。预测、评分启动前都会用冻结的运行时和沙箱做一次无目标探针。探针检查读写隔离、宿主路径不可见及实际 `memory.peak`。使用绝对证据和回执路径。

```sh
systemd-run --user --wait --pipe --collect -p Delegate=memory --working-directory="$PWD" \
  "$PWD/.venv/bin/python" -B -m scripts.m1_4_joint_panel probe "$batch" "$probe_out"

# 队长另派并收到 freeze 原生签收后执行。
systemd-run --user --wait --pipe --collect -p Delegate=memory --working-directory="$PWD" \
  "$PWD/.venv/bin/python" -B -m scripts.m1_4_joint_panel predict "$batch" "$freeze_receipt"

# 由独立审查员核验封存。
"$uv_exec" run --frozen python -B -m scripts.m1_4_joint_panel verify "$batch" seal

# 队长另派并收到 seal 原生签收后执行。
systemd-run --user --wait --pipe --collect -p Delegate=memory --working-directory="$PWD" \
  "$PWD/.venv/bin/python" -B -m scripts.m1_4_joint_panel score "$batch" "$seal_receipt"
```

预测只挂载四个本例匿名输入及独立证书，C、D 按事先顺序调用同一入口。独立评分用冻结的独立应用树单独运行，挂载本例源、校准控制、确定率清单及已封存的首轮预测。每个工人的 stdout/stderr、退出码、`memory.events`、端到端墙钟和 `memory.peak` 都单列留存。复测只用于一致性和同质量资源对照。两阶段开始回执按冻结 SHA 存入 Git 公共元数据目录。保留各轮结果、首个反例和固定 30 行评分账本。任何没有合法计量或签收的阶段维持未执行。

## 开发复现

```sh
"$HOME/.local/bin/uv" run --frozen python -m unittest discover -s tests -p test_m1_4_joint_panel.py -v
"$HOME/.local/bin/uv" run --frozen python -m unittest discover -s tests -v
```

开发测试使用单独域和固定开发密钥。覆盖六族材料化、12 套独立控制各起点支持、B/E 的双来源及 G 的共有硬几何、输入冻结、硬误排反例、触限未评估和缺额分母。完整校准枚举包括窄设计的 243 行和宽设计的 405 行。控制只在确定率设计内检验几何适用与方向。
