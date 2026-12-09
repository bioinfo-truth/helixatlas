# XT2 M1b 公开合成评估（#140）

本目录交付 [#140](https://github.com/bioinfo-truth/helixatlas/issues/140) 已完成的 1,200 对参照和三个独立合成结构家族。使用 [#137 的固定原型](https://github.com/bioinfo-truth/helixatlas/tree/60fa7d7f9b9603d8d7fb1ec827a18034554ff8f5)。10 个案例、8,400 个目标的 C/D 输出一致，其中 3,123 个目标共同资源未决。两组各核验 23,723 次。40 次配对的端到端 D/C 墙钟比中位数为 1.042，进程树峰值 RSS 差中位数为 +0.86 MiB。本次交付沿用冻结的公开开发评估记录。

| 材料 | 内容 |
| --- | --- |
| [报告](report.md) | 各案例质量、工作量、墙钟和峰值内存，以及独立评分耗时 |
| [核验与复跑](reproduce.md) | 从 GitHub 检出后校验，解包输入，离线复核和可选的实验复跑 |
| [预注册](preregistration.md) · [计量修订](metering-amendment.md) · [参考标签修订](reference-amendment.md) | 冻结设计与正式计量前的修订 |
| [版本](environment.json) · [历史冻结摘要](provenance/freeze-history.tsv) · [参考标签核对](provenance/reference-label-verification.json) | 执行版本、文件校验值及修订核对。旧版执行件的历史摘要供溯源，当前提交文件由 SHA256SUMS 校验 |
| [案例清单](oracle-recheck/cases.json) · [公开输入](oracle-recheck/packages.tar.gz) · [合成评分参考](oracle-recheck/scoring.tar.gz) | 覆盖参照及全部复杂度和深度分层，含每个 FASTQ 和评分参考的校验值 |
| [原始预测](oracle-recheck/predictions.tar.gz) · [逐目标 C/D 核对](oracle-recheck/target_comparison.json.gz) | 80 份按案例、重复和组别分档的原始预测，包含候选顺序、核验、放置和未决原因 |
| [逐次资源原账](oracle-recheck/runs.jsonl) · [逐案例配对](oracle-recheck/paired_results.json) | 原始测量、输出校验值、配对差值与比值 |

公开输入包仅含匿名、无生物来源的配对合成读段及对应 SHA-256 清单。评分参考属于同一公开开发包。盲评和 M3+ 保持原审批边界。
