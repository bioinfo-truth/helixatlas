# #178 开发原型交接（未运行固定对照）

结论：开发原型已实现；没有实际 C/D 判决数据，不能宣称增益、正确率、资源开销或正式冻结适用性。已冻结的六例现成输入和独立公共控制设计不改，不再生成或试探。唯一受限作业为原材料化；本轮固定对照、独立复核、验收留给测试成员。未创建 PR、未改变任何正式契约。

## 入口与复核接口

读取 [预冻结规则](freeze.md)、[输入摘要](input-manifest.json)、[资源账本](resource-ledger.md)；材料化的整树凭证 [materialize-receipt.txt](materialize-receipt.txt)。原型入口 `helixatlas_sphere/strong_c_development.py` 绑定冻结 manifest SHA256 并检查原源码和每个匿名/控制输入哈希，不读取 scoring 文件。固定顺序来自冻结清单。禁止在现有输出目录重跑。先核算并预留统一剩余预算，再按账本的 supervisor 命令执行一次：

```sh
# 作为 guard.py 秒数之后的 COMMAND ARGS（不是裸跑）：
"$HOME/.local/bin/uv" run --frozen python -m helixatlas_sphere.strong_c_development \
  docs/m1-4-strong-c/input-manifest.json docs/m1-4-strong-c/one-run-receipts
```

每例独立 JSON，`inventory.json` 记录六例全分母和各完成回执 SHA256；若进程被杀可能只有部分单例，未出现条目仍按冻结清单列未评估。项目验收按任务指定命令，从统一账本继续扣费。guard.py 在原材料化后仅加固退出边界的最终 cgroup 快照和残留子进程检查；这条加固未执行验证，后续实际受限执行须检查 gate/end 与 service 状态，不因失败而重跑。

独立参考不能 import 本原型或以其结果为输入计算参考。复用 `scripts/m1_4_small_batch/reference.py` 的 evaluate、原 #171 `scripts/m1_4_joint_development.py` 的逐字面量核验方法和 `scripts/m1_4_small_batch/joint_reference.py` 的独立有理数条件参考；原 score 的旧 C/D 门槛和决策断言不适用于本单，不能直接将旧评分视为新结果。测试成员另独立求边际精确卷积/允许域、条件卷积和 witness，并从字面量参考重算归格、硬全集、决策和真值。输入目录中的 scoring 只在记录预测 SHA 后独立核对；不可进入推断。各测试覆盖精确阈值等号、上界小于阈值、仅粗界不拒、缺共同设计见证、互斥左右、零相容、质量/支持缺失和 D 不缩硬集等规则。

## 逐例报告材料

| 记录项 | 回执字段或独立来源 |
|---|---|
| 共同全部目录/全部放置、局部 coverage/flow、窗口、无容量上限 | `common`、`hard_legal`、`hard_unassessed`、`sources.common_receipt_sha256` |
| 同一硬集与 C→D 不变性 | C/D 各自 `hard_legal`、`common_receipt_sha256`，若评估则 support 覆盖完整硬集 |
| 分子一票与有效层 | `association` 的分子 ID/起点/四格、含混与 local-only；`selection_certificate` 检查设计全域；独立参考另证 |
| 公共率和跨层联动 | `rate_domain`、冻结规则；outer product 概要与共同设计 witness 各自含义不同 |
| C 两侧数值 | C.support 每候选 left/right 的精确 p_lower、p_upper、阈值、状态、共同率与 q，joint_witness；Fractions 写为分数字符串 |
| D 条件数值 | D.support 每候选 exact p_lower、p_upper、阈值、odds intervals、双尾保证界、witness；未触发则显式统计未评估 |
| 触发、转移、未决分类 | C/D.decision、reasons、statistically_evaluated、d_triggered |
| 信息与阈值分开 | design_comparisons 是冻结有限公开域的分布支持相交诊断（非 C/D 判据）；与条件赔率连续界和静态 #177 设计反例分列；实际阈值仅由 support 与 decision 决定 |
| 正确/错误/未决/未评估分母 | 独立参考加 scoring 中已公开构造，逐例保留全部六例；不可用旧 11/12 或删未决 |
| 开销 | common_wall_s、C.wall_s、D.wall_s（同一次执行中 monotonic 阶段）；外层 guard 整树 memory.peak 和累计墙钟账本，不拆推断不实测的峰值；未执行明确未测 |

静态设计证据：等边际两结构相位关联赔率 4 和 1/4；乙乘 (4,1,1,4) 后与甲整表等价。#177 cross-b 的 32/95 对 1/4 仅固定设计条件，不是本轮允许的私有选中率。旧镜像 .013067 上界无法凭此达到新 D .0125；不得预判实际结果或改门槛。不把未拒绝作已证相容。独立性和全率域是本公开合成模型假设，历史 #171 只有限控制设计及交叉比证书，没有额外真实跨层联动证明；真实文库、实际控制合约、正式阈值与外推仍待负责人另审，不能据此次开发冻结 H2。

最终报告首述结果及关键图表/表，Rmd + HTML 按项目既有风格交付。实际对照结果未产生，故此交接不伪造报告数据。
