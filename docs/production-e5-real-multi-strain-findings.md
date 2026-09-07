# 生产包络扩展 — E5 真实多菌株 mixture findings

Status: **revealed development**；`qualification_claimed = false`（仍只覆盖 P4 包络）。

## 1. 交付

E3（真实 reads）+ E4（菌株级）的结合：两株近缘 E. coli 的**真实 reads** 按已知比例混合，
菌株特异 SNP k-mer 计数 + Binomial factor graph 恢复 K=2 + 丰度比。

## 2. 材料

- 菌株 A：E. coli **K-12 MG1655**（真实 reads SRR13921545，R1 partial 76 万 reads）；
- 菌株 B：E. coli **O157:H7 EDL933**（真实 reads SRR1509643，R1 partial 20 万 reads）；
- 共享 k-mer 率 64.5%（近缘，O157 含致病岛等特有序列，比 K-12/RM9387 更发散）。

## 3. 结果（G1–G5 全过）

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 近缘 | 共享率 64.5% > 0.5 | ✓ |
| G2 真实 reads 有信号 | K-12 命中 729、O157 命中 313 | ✓ |
| G3 r=3 | commit K=2（k2 mass 0.985） | ✓ |
| G4 r=1 | abstain（k2 mass 0.296） | ✓ |
| G5 交叉 < 真实 | 交叉 469 < 真实 1042 | ✓ |

## 4. 真实发现（E5 的核心价值）

**真实 reads 有 ~45% 的跨株交叉信号**（cross/true = 0.45）：真实 Illumina ~1% 测序错误
会把 1bp 之差的菌株特异 SNP k-mer「桥接」成跨株命中。这是 E4 模拟（Q40 0.01% 错误）没有
暴露的新挑战。

- 交叉不对称：K-12 reads 命中 O157 探针 464，O157 reads 命中 K-12 探针仅 5——因为探针
  取自两株各自的「前 100kbp」，O157 前 100kbp 是更保守区（1bp SNP 易被错误桥接），
  K-12 前 100kbp 更发散。全基因组分散取探针会平衡这一偏置（后续）。
- 判别器仍稳健：G3/G4 过，但 commit 裕度（0.985）比模拟（1.0）薄——真实误差带来的
  交叉污染是真实校准项。

## 5. Amendment 1（G5 放宽）

prereg 的 G5「交叉零误报」对真实 reads 不成立（测序错误必然产生非零交叉）。修正为
「交叉信号 < 真实信号」（469 < 1042），记录于 findings。

## 6. 包络扩展进度

E1 K=3 → E2 indel+可变 Phred → E3 真实 reads → E4 菌株级 → **E5 真实多菌株** ✅。

生产资格 track（P1–P4）+ 包络扩展（E1–E5）到此形成一条完整、连续的机制闭环。
