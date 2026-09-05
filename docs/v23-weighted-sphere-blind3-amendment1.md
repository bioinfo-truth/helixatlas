# V23 带权 sphere — 第三次盲样 Amendment 1（fixture 缺陷修正）

Status: 透明修正，记于第一次 blind3 重放前。

## 1. 第一次 run 失败情况

第一次 blind3 run 中，`GCF_026651045.1`（repeat=247，spacer=98）G2/G3 失败：
`flow_ratio = NaN`（`Mean of empty slice`），根因是 **reference k-mer 集合为空**。

## 2. 根因（fixture 缺陷，非科学失败）

该基因组的 spacer 只有 98bp，且 spacer 自身带一段内部 2× 重复：其 79 个 k-mer 里
56 个是 2×、23 个是 1×，**唯一（1×）的 k-mer 位于 spacer 两端**。

runner 把 prereg 的「interior k-mer」错实现成「spacer 的内部」（`range(20, len-20)`），
恰好把两端唯一的 k-mer 排除了，剩下全是 2× → reference 为空。

prereg 原意是「**上下文内部、均匀覆盖**的 1× 唯一 k-mer」（避开 context 左右边缘的
覆盖不足），不是「spacer 内部」。

## 3. 修正

reference 改为：context 中 `位置 ∈ [read_length−k, len(context)−read_length]` 的
局部 1× 唯一 k-mer（即均匀覆盖区内的唯一 k-mer，含 spacer 两端与 flank 内部）。

- 不改 panel / seed / 阈值 / 原语 / gate；
- 只改 reference 的构造（把「spacer 内部」纠正为「context 内部」）；
- repeat（局部恰好 2× 的 X k-mer）不变。

## 4. 重放

修正后按 stopping rule 重放一次（accepted replay），失败 gate 原样公布。
