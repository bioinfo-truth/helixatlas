# 生产包络 — F28 基因组大小归一丰度 findings（revealed development）

关联 gate spec：`production-f28-gate-spec.md`（frozen before outcomes）。

## 结论速览

**三个 gate 全部通过。** 把 F27 的「unitig 数/种」丰度改成 **genome-size 归一**（
`Σunitig长度 / 基因组长度`）后，排名明显纠正：`Faecalibacterium prausnitzii_E` 稳居第一
（normalized **0.2256**，是第二名的 **2.5×**）；`Veillonella rogosae` 从「与 F.prausnitzii
几乎并列（884 vs 977）」降到 **0.0885**；大基因组 `Bacteroides fragilis`（5.1Mbp）从 218
条 unitig 的「第 4」降到 0.0251。**near 档诚实归到属级**，暴露样本里存在大量近缘难拆的
`Veillonella`（near 档 82 万 bases 归 Veillonella 属）。

## 归一前后对比（top）

| 物种 | F27 raw unitig | F28 归一（bases/genome） | genome size |
| --- | --- | --- | --- |
| Faecalibacterium prausnitzii_E | 977 | **0.2256** | 3.39 Mbp |
| Veillonella rogosae | 884 | **0.0885** | 2.09 Mbp |
| Bacteroides fragilis | 218 | **0.0251** | 5.12 Mbp |
| Veillonella sp900552445 | 330 | 0.0016（near 档为主） | 2.03 Mbp |

**解读**：raw unitig 数高估了 `Veillonella rogosae`（基因组小、locus 少却 unitig 多）和
`Bacteroides fragilis`（基因组大、unitig 数被放大）；归一后 `F. prausnitzii_E` 是明确的第一
优势种。

## 三档 bases 分布

| tier | bases | 占比 |
| --- | --- | --- |
| exact | 1,172,895 | 36.8% |
| near | 1,011,158 | 31.7% |
| unknown | 1,004,559 | 31.5% |

**near 档属级 top**：Veillonella **822,176**（压倒性）、Faecalibacterium 86,050、
Bacteroides 9,365。→ 样本里 `Veillonella` 作为**属**是 co-dominant，但几乎全部落在 near 档
（近缘种间共享 k-mer 无法在种级拆开），F27 的 raw 计数把它拆散到多个 `Veillonella sp*`
各自显小，掩盖了它在属级的真实体量。

## Gates

| gate | 结果 |
| --- | --- |
| G1 复现 F27 三档 | **PASS**：4097 unitig，exact 1527 / near 1218 / unknown 1352 |
| G2 机制（bases/genome） | **PASS**：如 764565/3389503=0.2256 逐项可核验 |
| G3 诚实（near→属级、unknown 排除） | **PASS**：near 报属级、unknown 不计丰度、qualification_claimed=false |

## 诚实边界

- 归一值仍是「可组装部分的覆盖度代理」，非绝对丰度（无真值）；
- near 档只到属级，不强行拆种；
- exact 档里的 Veillonella 少量 unitig（rogosae 227 条 exact）只是整个 Veillonella 属的
  冰山一角，主体在 near 档。
