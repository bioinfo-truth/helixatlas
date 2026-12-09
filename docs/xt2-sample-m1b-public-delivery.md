# XT2 #141 公开证据与只读复核

[结果](xt2-sample-m1b-findings.md) · [预注册公开副本](xt2-sample-m1b-preregistration.md) · [独立审查](../results/xt2_sample_independent_review.md) · [原件与公开副本 SHA-256 对照](../results/xt2_sample_public_sha256.json)

本次公开交付覆盖 11 个匿名 PE150 合成样本、10 种不同观测、4 个结构家族。可辨例依赖同一实测双端 skeleton 中的短载体可见端标记及固定 280 bp insert。两臂各有 6 单株、3 多株、2 证据未决和 0 资源未决，可辨覆盖 9/9，全样本判定覆盖 9/11。两条观测等价记录保留证据未决。D/C 候选与核验中位数均为 1，四家族等权墙钟比 1.00354、峰值 RSS 比 1.00249。同等质量下未见净提速。真实样本与盲评在此次交付范围之外，盲评保持封存。

## 公开证据链

[公开冻结](../benchmarks/xt2-sample-v1/freeze.json)继承 [#139 固定原型](https://github.com/bioinfo-truth/helixatlas/commit/60fa7d7f9b9603d8d7fb1ec827a18034554ff8f5)。输入、清单、开发评分键、评估和参考代码，以及 66 组预测、计量回执与 stderr 全部按原字节保留。原件（包括冻结、封存和独立评分）按原字节保存在授权访问范围内。表中原件 SHA-256 是内容承诺。公开副本经过脱敏和证据绑定重建，其校验值单独列出。

- 删除或遮盖主机和 CPU 型号、构建标识、绝对路径、账号、进程和会话标识、任务和工作标识及私有版本引用。公开运行元数据保留 Python 版本、锁定依赖、固定 CPU 与单线程条件、冷启动、负载及 RSS 采样等解释计量所需的信息。原 schema 要求的主机与 CPU 型号字段使用脱敏占位值。
- 预注册仅改交付叙述和复核入口。其公开 SHA-256 替换冻结中该文档的哈希。输入、评分键和其余冻结源绑定保持不变。首个公开提交绑定本批冻结与完整源码。
- [run.json](../results/xt2-sample-v1-run/run.json) 将源码引用绑定到该公开提交，将冻结哈希绑定到公开冻结。[公开 seal](../results/xt2-sample-v1-run/seal.json) 用脱敏 run.json 的 SHA-256 重绑目录，保留原始调度顺序、相对时间、结果和其余逐文件哈希。公开 seal 是公开副本的完整性证明。它的版本引用描述公开可复核的源码，历史执行来源由受限原件与内容承诺保存。
- [评分公开副本](../results/xt2_sample_independent_scores.json) 保留原独立评分的科学结果及计时，更新顶层 `prediction_commit`、`freeze_sha256` 和 `run_seal_sha256`，分别对应公开源码提交、公开冻结和公开 seal。其余值与原独立评分一致。[执行回执](../results/xt2_sample_formal_execution_receipt.json) 记录公开目录的 seal 和大小，[独立评分回执](../results/xt2_sample_independent_score_receipt.json) 记录公开评分与原件承诺。
- [SHA-256 对照](../results/xt2_sample_public_sha256.json) 涵盖每个有改动的原件副本，以公开路径索引。最后一次预检的公开文件名为 `xt2_sample_preflight_final_revision.json`。原件报告的独立评分 stdout 哈希仍可在评分回执中查到。

## 从干净检出重新评分

在仓库根目录使用项目锁定的 Python 环境。严格 scorer 先核对完整冻结、提交绑定、封存目录、调度与回执，再读取开发评分键和复算独立参考。以下命令只读取证据和重新评分。

```bash
.venv/bin/python -B -m scripts.xt2_sample_run verify benchmarks/xt2-sample-v1
xt2_rescore=$(mktemp)
.venv/bin/python -B -m scripts.xt2_sample_score benchmarks/xt2-sample-v1 results/xt2-sample-v1-run > "$xt2_rescore"
.venv/bin/python -B - "$xt2_rescore" <<'PY'
from hashlib import sha256
import json
from pathlib import Path
import sys

def stable(path):
    score = json.loads(Path(path).read_bytes())
    del score["scoring_seconds"]
    for case in score["cases"]:
        del case["reference_and_stop_review_s"]
    return sha256((json.dumps(score, sort_keys=True, indent=2) + "\n").encode()).hexdigest()

for path, hashes in json.loads(Path("results/xt2_sample_public_sha256.json").read_bytes()).items():
    assert sha256(Path(path).read_bytes()).hexdigest() == hashes["public_sha256"], path

archived = stable("results/xt2_sample_independent_scores.json")
assert stable(sys.argv[1]) == archived
assert archived == "d6803f370ca05691b8c2b9580ed1539a95d1a207beb5780b959cc2c32d4b7756"
print(archived)
PY
```

授权复核分别严格校验原件和公开冻结及 seal。只去除本次评分的运行时间时，公开评分摘要为 `d6803f370ca05691b8c2b9580ed1539a95d1a207beb5780b959cc2c32d4b7756`，原独立评分摘要为 `7e296f26c71bced80eee8a1229aeb811d59eeaed23200979d76069b73e7288fa`。跨副本比较先核实上述三个顶层来源字段的对应，再排除它们和 12 个评分运行时间字段。其余内容逐值一致。逐次预测和计量时间参与比较。
