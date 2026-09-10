# 生产包络 — F6 composition binning gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

F4 实测证明 coverage-only 的 reference-free binning 在真实宏基因组上不够（64.5% singleton、
无 strain 峰）：浅层多样性样本里 coverage 几乎处处 =1，不带信息。F6 补上**组合
（composition）**信号——四联体频率（tetranucleotide frequency, TNF），这是 MetaBAT2/
CONCOCT 的 composition 半边，**与深度无关**，即使 1x 也能按物种组成分群。

同时诚实刻画 composition 的边界：它分离**物种**，但不分离**近缘菌株**（K-12/RM9387/
O157 组成几乎相同）——菌株级解析须靠连通性（sphere 短边/长边的 SNP 变体），留给 F7。

## 材料（frozen）

- 参考（与 F5 同）：
  - `GCF_000005845.2` Escherichia coli K-12 MG1655；
  - `GCF_000801165.1` Escherichia coli RM9387；
  - `GCF_000732965.1` Escherichia coli O157:H7 EDL933；
  - `GCF_002224675.1` Segatella copri（外群，不同门）。
- 受控 contigs：每株参考切成不重叠 2kb 片段（每株 cap 2000 条），组成与覆盖无关。
- 真实样本：`ERR16080110`（F3/F4 同源），reservoir 采样 50k reads。

## 方法（frozen）

1. **TNF 原语**：4-mer 频率，**链对称**（4-mer 与其 reverse complement 合并，136 维，
   复用链方向教训——contig/read 可处任链）；L1 归一化后取欧氏距离。
2. **受控（距离比）**：计算 4 个参考 contigs 的两两 TNF 距离，报
   - 种间距离 `d_between` = Segatella vs 三株 E. coli 的均值；
   - 种内距离 `d_within` = 三株 E. coli 两两的均值；
   - 距离比 `r = d_between / d_within`。
3. **真实（分群）**：对 50k reads 算 TNF，k-means（K=8，seed 固定）分群，报
   - 非平凡簇数（size ≥ 1% 的簇）；
   - 各簇平均 GC（组成差异的代理）；
   - 与 F4 对照：F4 coverage-only 无 strain 峰，F6 composition 是否有 ≥3 个组成簇。

## Gates

| gate | 内容 |
| --- | --- |
| G1 种级分离 | 距离比 `r = d_between / d_within ≥ 3`（Segatella 与 E. coli 组成差异显著大于 E. coli 种内差异） |
| G2 菌株极限（诚实） | 三株 E. coli 两两 TNF 距离与种内散布同量级（比值 ≈ 1，即 `d_within` 不因菌株区分而变小）——composition 不分离近缘菌株 |
| G3 真实结构 | 50k reads 的 TNF 分群给出 ≥ 3 个非平凡组成簇，且簇间平均 GC 有实质差异（组成信号在 coverage 平坦处仍存在） |

## 诚实边界

- composition 是**物种级**信号；本步不宣称菌株解析（菌株须连通性，F7）；
- 100bp read 的 4-mer 频率是噪声估计（~97 个 4-mer），真实样本分群只做「结构存在性」断言，
  不做物种定量；
- 受控 contigs 是合成片段，非真实组装；只用于标定 TNF 的距离尺度与种/株分离能力；
- `qualification_claimed` 仍只覆盖 P4 包络。
