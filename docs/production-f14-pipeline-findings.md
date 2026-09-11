# 生产包络 — F14 真实宏基因组端到端 pipeline findings（revealed development）

Status: **revealed development**（`qualification_claimed: false`，仍只覆盖 P4 包络）。
Prereg: `docs/production-f14-gate-spec.md`（frozen before outcomes）。

## 结论一句话

F14 把 reference-free 原语串起来了，但**得到一个诚实的关键负面结果**：真实宏基因组在采样深度
（30k reads ≈ 全数据 1.2%）下，**form 不出 ≥500bp 的 unitig（contig）**——最长只有 **366bp**、
中位 56bp、≥500bp 为 0。所以「contig 级 composition 分 bin」这一步**根本起不了**。瓶颈不是
算法，是**深度**（外加 sphere 的字符串键内存/速度不达标）。

## Gate 结果

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 端到端（≥1 非平凡簇） | 0 条 ≥500bp unitig → 0 簇 | ❌ RED |
| G2 结构 | 未达到（无 contig 可分 bin） | —（见下） |
| G3 命名 | 未达到 | — |
| G4 复用 | 全链复用 `WeightedSphere.unitigs`/`tetranucleotide_frequency`/`ReferenceSphere` | ✅ GREEN |

## 结果（30k reads，ERR16080110 R1）

- sphere：7.25M 不同 k-mer、7.21M 短边；
- unitig：**11644 条**，最长 **366bp**、中位 56bp，**≥500bp = 0**；
- 长度分布集中在 0–150bp（~1.1 万条），只有 26 条 ≥200bp。

## 为什么（把整条线收口的关键）

F8–F10 已证「contig 级 composition 需要 ≥500bp 窗口」。F14 证明：**真实宏基因组在浅采样下
form 不出 ≥500bp 的 contig**。这与 F4（64.5% singleton）同源——都是**深度不足**：

| phase | 深度 | 后果 |
| --- | --- | --- |
| F4 | 200k reads | coverage 平坦、singleton 主导、无 strain 峰 |
| F7 | 200k reads | read 级 TNF 噪声 > 物种信号 |
| F14 | 30k reads（全数据 1.2%） | unitig 最长 366bp，无 ≥500bp contig |

**根本瓶颈 = 测序深度**。全数据 2.55M reads（~8–13x）本应能 form 更长的 contig，但字符串键的
`WeightedSphere` 在 100k reads 就超时（30k reads 已要 ~47s），撑不到那个深度。

## 诚实结论

reference-free 的算法链（composition→contig→repeat→命名）在**受控/足够深度**下已验证成立；
在**真实宏基因组**上卡住的是**数据规模**，不是算法。要跑通真实数据，需要：

1. **内存高效的 sphere**（int 编码键，替换字符串键）——把 2.55M reads 塞进去；
2. 或 **更深的真实宏基因组数据集**（单样本 ≥20–30x）。

这是工程/数据问题，方向明确。

## 交付物

- `kmer_sphere_production_f14_pipeline.py` — 端到端 runner（含 0-contig 的诚实短路）。

## 诚实边界

- 单端（仅 R1），无 paired 长边；
- 30k reads 是采样（全数据 1.2%），不是全深度；
- `qualification_claimed` 仍只覆盖 P4 包络。
