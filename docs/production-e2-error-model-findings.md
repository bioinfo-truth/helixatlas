# 生产包络扩展 — E2 错误模型 findings

Status: **revealed development**；`qualification_claimed = false`（仍只覆盖 P4 包络）。

## 1. 交付

`helixatlas_path/read_errors.py` — 真实错误物化：
- 位置依赖 Phred（Illumina 式 tail：前 80bp Q40、后 20bp Q30）；
- 插入 + 删除（各 1e-5/base，Poisson，shift 下游 k-mer frame）。

替换错误向量化、indel 用 Poisson 采样，`apply_read_errors` 是 O(错误数) 的。

## 2. 结果（P4 heldout 基因组，8 seeds，G1–G4 全过）

| 臂 | 期望 r | 信号 read（A/B） | avg K=2 mass | top r | 判定 |
| --- | --- | --- | --- | --- | --- |
| r=2 | 2 | 1076 / 535 | 1.0 | 2 | commit K=2 ✓ |
| r=1/2 | 1/2 | 540 / 1071 | 1.0 | 1/2 | commit K=2 ✓ |
| r=1 | 1 | 803 / 808 | 0.0 | 1 | abstain ✓ |
| r=3 | 3 | 1216 / 395 | 1.0 | 3 | commit ✓ |

## 3. 结论

read 计数 factor graph 在「位置依赖 Phred + indel」错误模型下仍正确 commit/abstain，
鲁棒性确认。这正是 Hindsight 记录的开放项——「noisy materialization 下的 commit 规则
divergence」——在本模型下没有出现（commit 规则仍一致）。

## 4. 观察

- 信号 read 数只比 P4（Q40 替换-only）略低（如 r=3：1216 vs 1226），因为 1e-5 indel
  率很稀、Q30 tail 只影响最后 20bp，且唯一探针分散在全窗口，绝大多数 read 的 exact
  匹配不受影响；
- 更激进的压力测试（更高 indel 率 / 更低 Q）可作后续，找 commit 的失效边界。

## 5. 包络扩展进度

E1 K=3 ✅ → E2 indel+可变 Phred ✅ → E3 真实 reads → E4 菌株级。
