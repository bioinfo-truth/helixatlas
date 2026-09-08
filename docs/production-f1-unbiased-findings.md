# 生产包络 — F1 无偏真实 reads findings

Status: **revealed development**；`qualification_claimed = false`（仍只覆盖 P4 包络）。

## 1. 交付

完整 ENA run（K-12 `SRR13921545` R1 231MB、O157 `SRR1509643` R1 598MB）经 reservoir
采样（均匀、跨全 run，非读序偏置的前 N）→ 实测校准 `strain_calibration` 重跑。

## 2. 结果

| 量 | K-12 | O157 |
| --- | --- | --- |
| ε_base | **1.02%** | **0.58%** |
| p | 0.002245 | 0.009866 |
| 交叉率 | ε_AB=0.000514 | ε_BA=0.000696 |

| 臂 | 期望 r | 恢复 r |
| --- | --- | --- |
| r=1 | 1.0 | **1.0** ✓ |
| r=3 | 3.0 | **3.0** ✓ |

## 3. 结论

- **无偏 full-run reads 上，实测校准仍精确恢复丰度比**——E5 的 partial-FASTQ 读序偏置对
  p 的影响其实很小（partial p_A=0.00233 vs full 0.00224），之前「p_emp vs p_geo 差 3.7×」
  的根因不是读序偏置，而是 **p_geo 几何假设本身不成立**（真实覆盖非均匀）；实测 p 才是对的。
- ε_base ≈ 0.6~1.0%（K-12 仍偏高，与该 run 的 84.8% 匹配率一致，暂搁置）。

## 4. 通往真实宏基因组的下一步（F2）

F1 确认了「实测校准」在无偏真实 reads 上成立。下一步 F2 = **mock community**：已知组成的
真实测序样本（如 Zymo/ATCC mock），建参考 panel → 归属 reads → 恢复各菌株丰度 → 对照已知
组成。这是从「人工混合两菌株」到「真实宏基因组」的过渡。
