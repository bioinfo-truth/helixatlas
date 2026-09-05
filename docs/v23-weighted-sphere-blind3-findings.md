# V23 带权 sphere — 第三次盲样 findings（§8.5）

Status: **mechanism-level blind**；`qualification_claimed = false`。

## 1. Panel（frozen before outcomes）

6 个新 genome，ANI 与历史 360 accession ∪ v21z ∪ v21z2 ∪ blind1 ∪ blind2 全 cluster-disjoint，
每个带一个自然精确重复（2 拷贝 + spacer），新 seed `2026090501`，16 个候选检查后冻结。

| accession | organism | repeat | spacer |
| --- | --- | --- | --- |
| GCF_026651045.1 | Clostridium estertheticum | 247 | 98 |
| GCF_030252425.1 | Acidisoma cladoniae | 194 | 577 |
| GCF_014297575.1 | Dyella telluris | 175 | 99 |
| GCF_019297855.1 | Gymnodinialimonas ceratoperidi | 125 | 174 |
| GCF_030503675.1 | Lutimonas zeaxanthinifaciens | 185 | 520 |
| GCF_019343125.1 | Enterococcus lactis | 161 | 571 |

## 2. 结果（重放后，6/6 全过）

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 图构建 | 从 reads 建带权 sphere | 6/6 |
| G2 拷贝数 | flow ratio round = 2 | 6/6（实测 2.02–2.10） |
| G3 commit | top 拷贝数后验概率质量 ≥ 0.95 | 6/6（全 1.0） |
| G4 placement | 惰性 lift 定 copy 1 + copy 2 | 6/6 |
| G5 歧义弃权 | 孤立圈上 read abstain | 6/6 |
| G6 资源 | 图大小线性 | 6/6 |

## 3. Amendment 1（fixture 缺陷修正）

第一次 run 里 `GCF_026651045.1`（spacer=98，spacer 带内部 2× 重复）reference 为空 →
flow ratio NaN。根因：runner 把「interior」错实现成「spacer 内部」，排除了唯一 k-mer。
修正为「context 内部均匀覆盖区的 1× 唯一 k-mer」（见 `v23-weighted-sphere-blind3-amendment1.md`），
按 stopping rule 透明修正后重放一次。**这是 fixture 缺陷，非科学失败，也未改 panel/阈值/gate。**

## 4. 结论

带权 sphere 的统一表示（拷贝数 = flow ratio、placement = 惰性 lift）在**看不见答案的、
genome-disjoint 的新 panel** 上 6/6 通过。

但仍是 **mechanism-level**：reads 是模拟的（无测序错误）、每 genome 只测一个自然重复
locus。**生产资格鉴定**（真实 metagenome mixture + 完整 factor graph）仍是独立开放 track，
不在本盲样范围内。
