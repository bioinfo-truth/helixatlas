# V23 针对性测试 spec（frozen before outcomes）

针对 V23 首次 pass 暴露的三处未验证点，做三项针对性测试。全部 revealed-development，
`qualification_claimed: false`。本文件冻结后再跑 outcome。

## Test A — 噪声/质量下的 placement：τ 何时真正判别 + BF vs mass 分歧

- **问题**：τ=20（Bayes factor）在什么质量 / flank 暴露长度下才成为真判别器？
  option 1（BF≥20）与 option 2（mass≥0.95）在哪分歧？
- **方法**：实现 quality-weighted **软后验**（full likelihood：逐碱基
  log-match/mismatch odds，`p=10^(-Q/10)`）。sweep `flank 暴露 F ∈ {1..20} bp`
  × `Phred Q ∈ {10, 20, 30, 40}`；对每个 (F, Q) 计算 top-mass、BF，记录两种
  commit 判定与分歧。
- **度量**：BF 与 mass 的 commit 判定随 (F, Q) 的变化；divergence 集合大小。

## Test B — 合成双 genome：genome-vs-copy 归属

- **问题**：最少 genome 归属能否区分「1 genome 2 copies」vs「2 genomes 1 copy
  each」？（两者 flow ratio 同为 2，需 flank 一致性区分）
- **方法**：合成两个 locus：A = 两个 copy **共享**相同 flank（→ K=1 + copy=2）；
  B = 两个 copy 有**不同** flank（→ K=2 + 各 copy=1）。用 flank 一致性（copy 的
  junction-spanning k-mer 是否指向同一 flank）来区分。
- **度量**：归属返回的 K 是否正确（A→1，B→2）。

## Test C — straddling 臂：loose/tight 连续谱

- **问题**：placement 后验的 BF 是否随 fragment 跨 junction 的位置连续变化？
- **方法**：tile fragment（insert 210）跨 `copy2_end`，sweep R1 起点
  `s ∈ [J−210, J)`；对每个 s 计算硬后验 BF（当前 `fragment_placement_posterior`）。
- **度量**：BF vs flank 暴露曲线；τ=20 的截断位置；确认当前硬后验在「有/无唯一
  锚点」两态间的行为。

## 冻结量

- k=20；insert=210；read=100；separation=110。
- Test A：Q ∈ {10,20,30,40}，F ∈ {1..20}（flank 暴露 bp）。
- Test B：两个合成 locus 的 repeat 长 150bp、spacer 80bp、flank 100bp。
- Test C：s sweep 步长 1bp。
