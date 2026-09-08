# 生产包络 — F2 mock community gate spec（frozen before refined outcomes）

Status: **frozen before outcomes**（本 gate spec 冻结于「提高采样密度后的 refined run」之前）。

## 材料（frozen）

- 样本：`ERR3890111`（ZymoBIOMICS Microbial Community Standard，WGS 配对端，R1）；
- 参考 panel：8 个 Zymo 细菌基因组（见 findings）；
- 方法：strand-aware k-mer 匹配（`occurrence_index.reverse_complement`），每 read 归到
  命中最多的参考，每参考采 500k 个 20-mer；
- reservoir 采样 200k reads（seed 固定）。

## Gates

| gate | 内容 |
| --- | --- |
| G1 全成员检出 | 8 个细菌参考每个的命中 read > 0 |
| G2 未归属受控 | 未归属率 < 15%（含 ~1% 酵母 + 低质量 read；采样稀疏应趋近 0） |
| G3 丰度方向 | 革兰氏阴性菌（E. coli / S. enterica / P. aeruginosa）的合计丰度 > 革兰氏阳性菌合计 |
| G4 归属性一致 | 单 read 命中最多的参考是唯一 argmax（无大量并列） |

## 诚实边界

- 理论组成是「按 DNA 质量 12%×8 + 2%×2」；测序丰度按 read 数，受基因组大小 + 裂解效率偏置，
  故 G3 只判**方向**（阴性 > 阳性），不做精确数值对照（精确观测组成需 Zymo 官方表，待补）；
- `qualification_claimed` 仍只覆盖 P4 包络。
