# 生产包络扩展 — E5 校准 findings（含 strand-aware 修正）

Status: **revealed development**；校准尚未验证通过（ε_base 仍 ~19%，未回到 ~1%）。

## 1. 本轮修正：双链匹配（复用已审计原语）

E5 校准最初用「只匹配正链」的裸 k-mer 计数，导致真实 reads 命中率只有 ~50%（另一半是
反向链）。修正为复用 `occurrence_index.reverse_complement`，`strain_calibration.read_hits`
同时查正链 + 反向互补。

修正后实测命中率翻倍（正确）：Segatella 96.3%、O157 97.7%、K-12 84.8%。

## 2. 校准仍未通过

strand-aware 后：

| 量 | 值 | 期望 |
| --- | --- | --- |
| ε_base（from AB） | ~19% | ~1% |
| ε_base（from BA） | ~38% | ~1% |
| p_A 实测 / p_A 几何 | 0.54 | ≈1 |
| p_B 实测 / p_B 几何 | 2.84 | ≈1 |

## 3. 剩余 confound：partial FASTQ 读序偏置

p 实测仍与几何差 2~4 倍，且 A/B 不对称。主因是校准用了**每个 run 的前 34/40MB**（按
flowcell 顺序，非基因组均匀样本）。ε_base 反推 ~19% 大概率是此偏置的产物，不是模型本质。

## 4. 结论与下一步

- strand-aware 是必要修正，已落地（`read_hits` 复用 `reverse_complement`）；
- 「可重用分解」仍**未验证**——需在**无读序偏置的 reads**（完整 run 随机子采样，或全基因组
  均匀覆盖）上重测 ε_base，才能判断模型是否成立；
- 持久教训已入 Hindsight：写新测试前先自检是否已有已审计原语。
