# V23 真实双 genome 材料 + 软后验接线 + 记号清理 — findings

Runners: `kmer_sphere_v23_k2.py`（#1）、`kmer_sphere_v23.py`（#2，已更新）
Result: `results/kmer_sphere_v23_k2.json`
Status: revealed-development, `qualification_claimed: false`.

## #1 真实双 genome 材料（genome-vs-copy）

两个合成 contig，repeat 都恰好出现两次（序列层 multiplicity 2）：

- **K=1（一个 genome，两个 copy）**：tandem `repeat + flank_X` 重复，两个 copy 的
  downstream flank 字面**相同**；
- **K=2（两个 genome，各一个 copy）**：两个 copy 的 downstream flank **不同**。

结果：

| 场景 | 真实 K | flow copy number | junction 字面 | 归属 K | 正确 |
| --- | --- | --- | --- | --- | --- |
| K1 | 1 | 2（歧义） | 相同 | 1 | ✓ |
| K2 | 2 | 2（歧义） | 不同 | 2 | ✓ |

即：**flow/copy number 在两个场景下都是 2（无法区分）**，flank-consistency
判别器正确归属 K=1 vs K=2。这补齐了 G1 在真实材料上的唯一缺口。

## #2 软后验接入 runner

`kmer_sphere_v23.py` 的 G2 改为走 `soft_fragment_placement_posterior`（Q40 质量加权
软后验），commit 判据统一为 posterior probability mass ≥ 0.95。Q40 下与硬后验结果
一致（near/far 仍 commit 到正确 copy），G1–G7 全过。

## #5 K 记号冲突

glossary 里「K 作为 k-mer 占位符」改为拼写全称（「一个 k-mer」/「reverse
complement」），`K` 现在**只表示 genome count**（与 V23 最少假设框架一致）。

## 校验

`check_wiki.py` 0 问题；root 251 / tests 492 全过。
