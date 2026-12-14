# E1 观测图存档与核验

前三库从 `report.json` 开始。它是原始封存文件，摘要应同时匹配 `../seals.json` 和 `../record/checks.txt`。原始五个文件的 SHA-256 在报告内，公开存档重新编码了四张 NPZ 表的观测内容。原始 NPZ、私有生成清单、密钥和参考 FASTA 不随库发布。请勿把存档校验和与原 NPZ 的摘要直接比较。

## 路径和流量

* 解压 `paths.tsv.gz` 即原始路径表。第 p 条路径的第 i 个状态为该行序列从 i 开始的 31 个碱基，均从 0 编号。方向按读段原向保留。每个不同状态恰在一条路径上。
* `graph.npz` 按路径编号、路径内偏移排列状态。路径 p 占半开区间 [前一个 ends 值或 0, ends[p])。扁平编号 x 的路径为 `np.searchsorted(ends, x, side="right")`。原图中的码序编号与此编号不同。
* `node_occurrence` 和 `node_support` 是每个状态的出现数与不同分子数。每条路径除首状态以外，每个 x 都有唯一入边 x−1 → x，计数在 `incoming_occurrence[x]` 和 `incoming_support[x]`。路径首位这两项填 0。另存的 `link_from → link_to` 是全部通向路径首位的实测边，含闭环。对应 `link_occurrence` 和 `link_support`。未列出的转移即使满足 30 bp 重叠也不计为观测边。
* `molecule` 为原匿名分子 ID；同一行的 `first` 给出两个 mate 的首状态。每端有 119 个步长，默认 +1。`jump` 为按分子、端、步展平后需替换的索引，替换值为 `step`。跨端不连边。弱/强连通分量的原内部编号未保留，可由有向边重算。
* `library.json` 给出本库实际跨度直方图、方向不明数及两来源份额。第四库仅保留该准备账本。触限停止后没有进入来源评分，不提供来源分解或真值归属。

## 只读核验

在仓库根目录运行，使用锁定环境。无需下载基因组或重新生成任何文库。

```sh
D=docs/m1-4-genome-morphology/e1-190
(cd "$D" && sha256sum -c SHA256SUMS)
uv run --frozen python "$D/graph.py"
```

例如从存档回查 E1-M1 第一个分子的两端。每个 (p, i) 为路径与偏移，双端之间的间隔未知。FR 的外跨度先验不能消除多重放置。

```python
from pathlib import Path
import sys
import numpy as np

root = Path("docs/m1-4-genome-morphology/e1-190")
sys.path.insert(0, str(root))
from graph import replay

data = dict(np.load(root / "E1-M1/graph.npz"))
ends = data["ends"]
starts = np.r_[0, ends[:-1]]
for mate in replay(data)[0]:
    paths = np.searchsorted(ends, mate, side="right")
    print(list(zip(paths.tolist(), (mate - starts[paths]).tolist())))
```
