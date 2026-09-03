# V23 盲样资格认定 preregistration

Status: **frozen before outcomes**（本文件在跑任何 read outcome 前冻结）。
Source contract: `results/kmer_sphere_v23_blind_source_contract.json`（面板与 locus 冻结于此）。
Engine prereg: `docs/v23-minimum-hypothesis-inference-preregistration.md`（G1–G7 冻结于此，含
commit-threshold amendment）。
Design: `docs/v23-minimum-hypothesis-inference-design.md`。

## 1. Question and inference boundary

Does the V23 minimum-hypothesis engine — placement posterior with
**posterior probability mass ≥ 0.95** commit, sphere-flow copy number,
case-1/2/3 event classification, and minimum-genome attribution — pass its
G1–G7 gates on a **genome-disjoint blind panel** (fresh genomes never used in
development)?

## 2. Panel（frozen in the source contract）

六个与全部历史（含 V21z / V21z.2 已揭示 6 个）不相交的细菌基因组，各含一个
自然 repeat locus。accessions 见 source contract `panel` 字段（frozen）。

## 3. Frozen gates（复用 V23 引擎 G1–G7）

- G1 最少 genome：K=1（内部 copy number，非 K≥2）；
- G2 placement 后验 + commit：posterior probability mass ≥ 0.95 时 commit 且 top mode
  等于 truth；0 次错误 commit；
- G3 copy number（回归）：depth 20 恢复、depth 5/10 弃权、0 错误 commit；
- G4 事件分型（回归）：0 major-only 序列事件，24 受控事件按 multiplicity 分型；
- G5 三层独立（结构重述）；
- G6 证据所有权不变量（重述）；
- G7 资源包络（per-arm inference < 1.0 s 安全阀）。

## 4. Frozen quantities

- commit 阈值 = posterior probability mass ≥ 0.95（Plan A）；
- k = 20；read = 100；insert = 210；jitter 0/5；
- depth 20（copy-number gate）/ 5、10（abstention 边界）；
- Phred Q40（exact reads）。

## 5. Blind process

- 面板 genome-disjoint（与全部历史不相交），selection 在 read outcome 前冻结；
- truth（locus 几何）在 reveal 前**不参与**任何门控调参；跑一次；所有失败 gate 原样
  公布；
- `qualification_claimed` 取决于 outcome：全部 gate 通过才可主张 genome-disjoint
  qualification，否则记录为失败并进入下一轮修复。

## 6. Deliverables

- 本 prereg + source contract + selection audit；
- V23 盲样 runner + machine-readable result；
- findings。

## 7. Stopping rule

冻结 accessions、FASTA 哈希、locus、seed、gate 后才跑 outcome；不因失败改 panel /
分类器 / 阈值 / 深度 / 排除；fixture/audit 缺陷透明修正并记 amendment。
