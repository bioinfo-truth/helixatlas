# #147 复验回执

项目和既有 XT2 检查于 2026-12-10 在原冻结提交 `457bb57a61a0af53b525ad6d78f1d2d8db03a4d6` 的续作开发工作树运行。测试覆盖的推断、保护和依赖锁文件在本次修订中未变动。预算复算和复验入口使用本次交付源码。环境为 Linux x86-64、Python 3.13.15、固定 `uv.lock`。本地无 `refs/heads/develop` 或 `refs/remotes/origin/develop`，`git ls-remote --exit-code --heads origin refs/heads/develop` 返回 2 且无匹配。以下回执绑定实际开发工作树版本，`develop` 的分支级检查未执行。

| 检查 | 退出 | 结果和回执 |
| --- | ---: | --- |
| Core `25190b51` | 0 | 909 项，908 通过、1 跳过。跳过项 `test_materialized_panel_reproduces_frozen_loci` 依赖未物化的 6 个 V21z FASTA 文件。[日志](core.log.gz) |
| 默认 PE150 主线 | 0 | 回执确认 read length 为 150 bp。[日志](pe150.json) |
| XT2 unittest | 0 | 42 通过，含原型预算及未查路径保留、坐标交换、共享见证坐标的保护回归。[日志](xt2-unittest.log) |
| XT2 pytest | 0 | 64 通过，采用 CI 固定依赖。pytest 的工作目录已清理。[日志](xt2-pytest.log) |
| #145 `check-plan` | 0 | 仅核已登记计划，24 个历史测量计划步骤。[回执](145-check-plan.json) |
| #145 `check-gate` | 0 | 依公开匿名输入现跑旧 C/D，逐一比对原核验和复用结果、独立穷扫及历史正确性回执。对应 #141 7/8 的逐分子域与组成均通过。[摘要](141-check-gate.json) · [逐分子账](../../../results/xt2_sample_reuse_145_correctness.json) |
| #137 `pair00000` | 0 | 现跑旧 `morphology_input_controls_from_replay`，强制端口偏好翻转，两种放置完整保留。[回执](pair00000.json) |
| 初次清点与本次预算复算 | 0 | 原清点及本次结构账逐字节相等，精确域 JSONL 与归档解压结果一致。见下列复验入口。 |
| `develop` 分支运行 | 未运行 | `develop` 引用不可用，实际执行版本见本页开头。 |
| #147 开关、正式保护、评分和端到端测量 | 未运行 | 证书预算不足。现有定向偏好翻转及见证复用的旧入口另有真实回执。 |

## 复验

从仓库根目录，以 Bash 执行。#140 固定提交 `92678975214b77ae4179405c71176ccb899b7137` 须在本地对象库。归档校验固定 SHA-256。清点及预算复算只读取其中的匿名双端 FASTQ 与校验表，另用 #141 的公开匿名输入和输入清单。

```bash
set -euo pipefail
xt2_tmp=$(mktemp -d)
evidence=benchmarks/xt2-vector-147

.venv/bin/python -B -m scripts.xt2_vector_147_inventory |
  cmp - "$evidence/inventory.json"
.venv/bin/python -B -m scripts.xt2_vector_147_budget \
  --placements "$xt2_tmp/domains.jsonl" > "$xt2_tmp/budget.json"
cmp "$xt2_tmp/budget.json" "$evidence/budget.json"
gzip -dc "$evidence/domains.jsonl.gz" | cmp - "$xt2_tmp/domains.jsonl"

"$HOME"/.local/bin/uv run --frozen python -m unittest discover -s tests -v
.venv/bin/python -m scripts.fragment_ideal_validation
.venv/bin/python -m unittest discover -s tests -p 'test_xt2*.py' -v
"$HOME"/.local/bin/uv pip install --python .venv/bin/python --target "$xt2_tmp/pytest" --no-deps \
  pytest==8.4.2 iniconfig==2.3.0 pluggy==1.7.0 pygments==2.20.0
PYTHONPATH="$xt2_tmp/pytest" .venv/bin/python -m pytest tests/xt2_sample_test.py

.venv/bin/python -B -m scripts.xt2_sample_reuse_timing check-plan |
  cmp - "$evidence/checks/145-check-plan.json"
.venv/bin/python -B -m scripts.xt2_sample_reuse_timing check-gate |
  cmp - "$evidence/checks/141-check-gate.json"
.venv/bin/python -B -m scripts.xt2_vector_147_protection |
  cmp - "$evidence/checks/pair00000.json"
```

检查日志中的耗时来自各项目检查自身。#147 的两臂预测、计量和评分保持空缺。[预算复核](../../../docs/xt2-vector-147-budget-review.md)
