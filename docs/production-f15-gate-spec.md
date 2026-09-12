# 生产包络 — F15 int-keyed sphere gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

F14 的真实宏基因组 unitig 提取卡在「字符串键 sphere 慢/吃内存」上（30k reads 47s、100k 超时）。
F15 用 **int 键**（2-bit packing + 滚动编码，复用 `reference_sphere.encode_kmer`/`decode_kmer`）
实现内存高效版 `int_unitigs`，在更深采样（100k/300k reads）上重跑，看能否 form 出 ≥500bp
unitig（从而让 contig 级 composition 起跑）。

## 材料（frozen）

- `ERR16080110` R1，reservoir 采样 100k 与 300k reads（seed 固定）。

## 方法（frozen）

1. `int_debruijn.int_unitigs(reads, k=20, min_support=2, min_len=500)`；
2. 对 100k / 300k reads 各跑一次，记 wall-clock 秒数与 ≥500bp unitig 数/最长/中位。

## Gates

| gate | 内容 |
| --- | --- |
| G1 正确性 | `int_unitigs` 与 `WeightedSphere.unitigs` 在受控小例上输出**完全一致**（测试） |
| G2 速度 | 100k reads 在 int 键下完成（不超时），且显著快于字符串键（30k→47s 的外推） |
| G3 深度 | 300k reads 下 ≥500bp unitig 数 ≥ 1（更深采样能 form 出 contig 级窗口，供 F14 的 composition 起跑） |

## 诚实边界

- 若 300k 仍无 ≥500bp unitig，则深度仍是瓶颈（需全量 2.55M reads 或更深的真实数据），如实记录；
- int 键只解决「速度/内存」，不改变 unitig 的定义（与字符串版一致）；
- `qualification_claimed` 仍只覆盖 P4 包络。
