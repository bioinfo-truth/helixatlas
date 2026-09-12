# 生产包络 — F15 int-keyed sphere findings（revealed development）

Status: **revealed development**（`qualification_claimed: false`，仍只覆盖 P4 包络）。
Prereg: `docs/production-f15-gate-spec.md`（frozen before outcomes）。

## 结论一句话

int 键（2-bit packing + 滚动编码）把 unitig 提取从「字符串键 100k 超时」拉到「能跑」，
并确认 F14 的瓶颈是**深度**：unitig ≥500bp 数随采样从 30k→0、100k→14、300k→**1907** 条
（最长 2114bp）。**300k reads 已足以让 contig 级 composition 起跑**。

## Gate 结果

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 正确性 | `int_unitigs` 与 `WeightedSphere.unitigs` 受控小例输出完全一致 | ✅ GREEN |
| G2 速度 | 100k reads 76s 完成（字符串键版超时） | ✅ GREEN |
| G3 深度 | 300k reads → 1907 条 ≥500bp unitig | ✅ GREEN |

## 结果（unitig ≥500bp 随深度）

| reads | 耗时 | ≥500bp unitig | 最长 | 中位 |
| --- | --- | --- | --- | --- |
| 30k（F14） | 47s（字符串键） | **0** | 366 | 56 |
| 100k | **76s** | 14 | 816 | 571 |
| 300k | 958s（16min，含 swap） | **1907** | 2114 | 595 |

趋势清晰：**深度是瓶颈，int 键解掉了速度/内存的常数，300k 已 form 出足够的 contig 级窗口**。

## 诚实边界

- 300k 的 958s 里 `sys` 占 9.6min（swap）——int 键的 dict（~45M 键）仍 ~2–3GB，到了这台机器
  内存上限，靠 swap 才跑完；全量 2.55M reads 需进一步降内存（分块/落盘，或更大内存）；
- 300k 已满足「contig 级 composition 起跑」的前提，但 F14 的完整端到端（TNF 分 bin + 命名）
  尚未接上（下一步）；
- 单端（仅 R1），无 paired 长边；
- `qualification_claimed` 仍只覆盖 P4 包络。

## 交付物

- `helixatlas_path/int_debruijn.py` — `int_unitigs`（int 键 unitig 提取，滚动编码，复用
  `encode_kmer`/`decode_kmer`/`reverse_complement`）。
- `kmer_sphere_production_f15_int_sphere.py` — 100k/300k 深度 sweep runner。
- `tests/test_int_debruijn.py` — 与 `WeightedSphere.unitigs` 等价性 + min_len 过滤。
