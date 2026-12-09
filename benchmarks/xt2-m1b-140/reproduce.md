# 从检出的提交核验 #140

以下命令从本目录运行。报告核验使用已封存的测量与配对数据，Python 3 标准库即可执行。

~~~sh
sha256sum --check SHA256SUMS
python3 report.py oracle-recheck | diff -u report.md -
~~~

## 取得输入并查验校验值

[输入归档](oracle-recheck/packages.tar.gz) 随 Git 提交提供。解包到空白目录，各案例的 SHA256SUMS 覆盖未压缩的 R1 和 R2。案例清单另记录输入和评分参考 SHA-256。

~~~sh
EVIDENCE_DIR=$(mktemp -d)
tar -xzf oracle-recheck/packages.tar.gz -C "$EVIDENCE_DIR"
for case_dir in "$EVIDENCE_DIR"/packages/*; do
  (cd "$case_dir" && sha256sum --check SHA256SUMS) || exit 1
done
~~~

1,200 对 PE150 参照位于解包后的 packages/baseline/synthetic/input，和 #137 的冻结读段相同。

| 参照文件 | SHA-256 |
| --- | --- |
| R1.fastq | 3597f73b7c6efffc82c68d7443db2b5848f43f8915550e6cab42ad97c02a4477 |
| R2.fastq | ac2e9526845ab50cb2e7f8fb7595d5f326952c01129de413985e8ba973fd895c |

## 离线复核逐目标结果

可用已封存的预测、评分参考和同一固定原型复核评分。此过程读取预测并校验路径标识与放置，无需启动 C/D 推断或采集新的效率读数。固定原型依赖见 [版本记录](environment.json)。

~~~sh
PROTOTYPE_COMMIT=60fa7d7f9b9603d8d7fb1ec827a18034554ff8f5
PROTOTYPE_DIR=$(mktemp -d)/prototype
git worktree add --detach "$PROTOTYPE_DIR" "$PROTOTYPE_COMMIT"
(cd "$PROTOTYPE_DIR" && uv sync --frozen --python 3.13.15)

for archive in scoring predictions; do
  tar -xzf "oracle-recheck/$archive.tar.gz" -C "$EVIDENCE_DIR" || exit 1
done
cp oracle-recheck/cases.json oracle-recheck/runs.jsonl "$EVIDENCE_DIR/"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  "$PROTOTYPE_DIR/.venv/bin/python" evaluate.py score \
  --code "$PROTOTYPE_DIR" --data "$EVIDENCE_DIR"

gzip -dc oracle-recheck/target_comparison.json.gz |
  cmp "$EVIDENCE_DIR/target_comparison.json" -

python3 - "$EVIDENCE_DIR" <<'PY'
import json
from pathlib import Path
import sys

def comparable(path):
    rows = json.loads(path.read_text())
    for row in rows:
        row.pop("scoring_seconds", None)
    return rows

published = Path("oracle-recheck/paired_results.json")
checked = Path(sys.argv[1]) / published.name
assert comparable(checked) == comparable(published)
PY
~~~

只在比对时略去本机新测的评分耗时。已发布的端到端耗时、阶段成本、配对差值与原始内存计量均原样保留。

## 可选复跑原实验

新增计量需 Linux、Bubblewrap、taskset 及以 uv 建立的项目虚拟环境。此入口沿用原冻结规则。以下命令使用已解包的公开基线和固定版本，生成新目录下的复跑结果。

~~~sh
BENCH_CORE=$(python3 -c 'import os; print(min(os.sched_getaffinity(0)))')
NEW_RUN_DIR=$(mktemp -d)/m1b
python3 evaluate.py prepare --code "$PROTOTYPE_DIR" \
  --baseline "$EVIDENCE_DIR/packages/baseline" --data "$NEW_RUN_DIR"
python3 evaluate.py measure --code "$PROTOTYPE_DIR" --data "$NEW_RUN_DIR" --cpu "$BENCH_CORE"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  "$PROTOTYPE_DIR/.venv/bin/python" evaluate.py score \
  --code "$PROTOTYPE_DIR" --data "$NEW_RUN_DIR"
python3 report.py "$NEW_RUN_DIR" > "$NEW_RUN_DIR/report.md"
~~~

## 缓存与资源计量边界

每次 C/D 计量用独立新进程，从原始 FASTQ 开始并禁用候选缓存。运行前对两个 FASTQ 和输入清单调用文件级 POSIX_FADV_DONTNEED，作为系统页缓存回收建议。解释器、共享库及其他文件仍由操作系统管理页缓存。记录支持应用级冷启动对照，系统级缓存冷态未经验证。

墙钟包含启动、输入校验与读入、索引、搜索与核验、预测写入与文件同步。D 的嵌入和形态计算单列。推断进程导入前启用子进程审计，峰值 RSS 使用单进程推断树的内核高水位。独立评分的耗时单列。
