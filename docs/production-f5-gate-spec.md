# 生产包络 — F5 multiplicity-aware reference sphere gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

F3/F4 的注释用「last-wins」索引：`kmer -> 单个基因组`，跨物种共享的 k-mer 被
后加入的基因组**静默覆盖**。F3 的真实粪便宏基因组因此把同一株 E. coli 的 reads
拆到三个 E. coli 菌株（K-12 35.7% / RM9387 24.6% / O157 18.6%，合计 ~79%）。
这是**命名（naming）问题，不是算法问题**：菌株解析（strain resolution）是对的，
但 last-wins 把「共享 k-mer」强行归给某一个拥有者，破坏了重叠信息。

F5 把参考基因组预先标进带重数（multiplicity）的 sphere 数据结构：
`kmer -> 拥有者基因组元组`（保留全部拥有者，而不是覆盖）。这样注释既 alignment-free
又 overlap-aware：唯一 k-mer 精确指认菌株（高置信），共享 k-mer 明确报「与 X,Y 重叠」
而不是任意选一个。

## 材料（frozen）

- 参考（3 株 E. coli + 1 外群）：
  - `GCF_000005845.2` — Escherichia coli K-12 MG1655；
  - `GCF_000801165.1` — Escherichia coli RM9387；
  - `GCF_000732965.1` — Escherichia coli O157:H7 EDL933；
  - `GCF_002224675.1` — Segatella copri（外群，跨物种共享应≈0）。
- 受控命名测试 reads：由三株 E. coli 参考基因组用 `read_errors.apply_read_errors`
  模拟（固定 seed），每株 N=2000 reads × 100 bp。
- 真实样本（可选复注释）：`ERR16080110`（F3/F4 同源）。

## 方法（frozen）

1. **值基采样**：`encode(kmer) % stride == 0` 才收录（`stride=3`）。这是
   genome-independent 的确定采样——共享 k-mer 在每个拥有者里要么都收、要么都不收，
   重数精确；对比 F3/F4 的「按位置 stride」采样会破坏共享 k-mer 的重合。
2. **multi-owner 索引**：`dict[int, tuple[int, ...]]`，k-mer → 全部拥有者元组。
3. **strand-aware 匹配**：复用 `occurrence_index.reverse_complement`（审计过的原语）。
4. **overlap-aware 注释（单一阈值）**：一条 read 命中 k-mer 后，对每个基因组算
   support(g) = 命中 k-mer 中拥有者含 g 的比例；保留 support ≥ 0.95 的基因组。
   这是单一原则阈值（后验一致性质量 ≥ 0.95），不是手设的 N 个阈值，也**不用**严格
   交集（严格交集会被单个 cross-k-mer 击穿，见诚实边界）。结果：singleton → 精确指认
   （pinned）；>1 → 明确重叠簇（honest）；空 → 未归属。
5. **last-wins 对照**：同一 k-mer 集取「最后加入的拥有者」重建 F3/F4 索引，对比命名。

## Gates

| gate | 内容 |
| --- | --- |
| G1 结构 | 三株 E. coli 两两 Jaccard 落 0.60–0.85（有实质重叠，但可区分） |
| G2 外群 | Segatella 与任一 E. coli 的共享 k-mer 占比 < 1%（跨物种≈0） |
| G3 稳健性 | 对 100% 模拟 reads，support≥0.95 集合 ⊇ 真源（multi-owner 绝不自信地排错） |
| G4 精度与诚实 | pinned 到真源的 read 占比 ≥ 90%；非 pinned 的 read 一律是**含真源的重叠簇**（诚实歧义，绝无错误 singleton） |
| G5 对照 | last-wins 把真源 mis-name 的 read 占比被如实记录，显著高于 multi-owner 的错误率（0）；真实样本的 E. coli 三菌株碎片在 multi-owner 下坍缩为显式「E. coli 重叠簇」 |

## 诚实边界

- 本步只修**命名**：multi-owner 的 support≥0.95 集合是**下界健全**（不会自信排错真源），
  但可能歧义（共享 k-mer 不足以区分菌株时老实报「重叠簇」），不强行贴标签；
- 值基采样是近似（stride 决定分辨率），但重数方向严格无偏（共享 k-mer 不会因采样被
  拆成「唯一」）；
- 模拟 reads 是受控命名测试，不是菌株解析能力证明；
- `qualification_claimed` 仍只覆盖 P4 包络。
