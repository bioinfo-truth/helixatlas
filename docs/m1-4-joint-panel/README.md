# #172 独立跨区配对面板

正式独立评分已完成 30 例。D 在 6/6 族的 S 条件有获益，12 个 S 例正确净增 11，五项预登记门槛全部通过。结论限本次合成面板，交独立审查最终复核。[评分报告](formal-score-report.html) · [Rmd 源文件](formal-score-report.Rmd) · [逐例账本](formal-evidence/score-ledger.json) · [受控记录索引](formal-evidence/score-index.json)

[正式预测记录](formal-prediction-report.html)和 [Rmd 源文件](formal-prediction-report.Rmd)保留评分前的状态。[开发交付记录](development-report.html)附回归和前次冻结摘要。协议见[冻结契约](contract.md)和 [169/g0-v1 六项协议](../m1-4-cross-region-joint.md#待-g0-核定的小面板协议)。[冻结原生签收](formal-evidence/freeze_receipt.json) · [封存原生签收](formal-evidence/seal_receipt.json)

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

重冻结时，在新的 `batch` 目录用受控原批的密钥复现匿名输入。以下核验会复算两批冻结清单内的逐文件摘要，并在匿名包、证书或私有来源有差异时失败。旧批次及签收记录原样留存。

```sh
"$uv_exec" run --frozen python -B -m scripts.m1_4_joint_panel freeze "$batch" "$commit" \
  --reuse-anonymity "$previous_batch/private/anonymity.json"
"$uv_exec" run --frozen python -B docs/m1-4-joint-panel/audit-inputs.py "$batch" \
  --compare-with "$previous_batch" --previous-freeze-sha256 "$previous_freeze_sha256"
```

## 监督运行入口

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

预测只挂载本例四个匿名输入及独立证书，C、D 按冻结顺序调用同一入口。作业结束即记录 stdout、stderr 和资源回执的 SHA-256，生成封存时及独立 verify/score 准入时逐项复核。资源回执保留退出码、`memory.events`、端到端墙钟和 `memory.peak`。独立评分挂载本例来源、校准控制、确定率清单及已封存的首轮预测。复测每个已完成作业立即对照首轮同臂回执。发现差异即停调并保存首个反例，评分账本保留 30 行及各案例的未核验目录。只有具有对应功能回执的复测才能进入同质量资源对照。两阶段开始回执按冻结 SHA 存入 Git 公共元数据目录。

## 从已完成评分复现报告

设 `evidence_root` 为团队受控目录，`batch` 为其 `batch` 子目录。以下步骤核对已封存文件、评分原始流摘要和两次签收，导出公开账本并渲染 HTML。此批正式预测及评分的阶段领取均已使用。

```sh
"$HOME/.local/bin/uv" run --frozen python -B -m scripts.m1_4_joint_panel verify "$evidence_root/batch" seal
"$HOME/.local/bin/uv" run --frozen python -B docs/m1-4-joint-panel/export-score-evidence.py \
  "$evidence_root" docs/m1-4-joint-panel/formal-evidence
Rscript -e 'rmarkdown::render("docs/m1-4-joint-panel/formal-score-report.Rmd")'
```

## 开发复现

```sh
"$HOME/.local/bin/uv" run --frozen python -m unittest discover -s tests -p test_m1_4_joint_panel.py -v
"$HOME/.local/bin/uv" run --frozen python -m unittest discover -s tests -v
```

开发测试使用单独域和固定开发密钥。覆盖六族材料化、12 套独立控制各起点支持、B/E 的双来源及 G 的共有硬几何、输入冻结、硬误排反例、触限未评估和缺额分母。调度与封存夹具复现第二轮双臂拟丢失同一合法候选的停调，以及封存前后原始文件更动或缺失的拒绝。完整校准枚举包括窄设计的 243 行和宽设计的 405 行。控制只在确定率设计内检验几何适用与方向。
