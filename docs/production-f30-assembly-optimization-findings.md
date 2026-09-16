# 生产包络 — F30 int_unitigs 组装优化 findings（revealed development）

## 结论速览

诊断（`scripts/diag_assembly_bottleneck.py`，300k 真实 reads）定位到瓶颈是 **degrees 阶段
（76.5% 的耗时）**，而不是图构建或遍历。根因是 `int_unitigs` 建了 **1814 万个 predecessor
集合**（`pred = {x: set()}`）和 **1814 万个临时 list**（`outdeg` 的 list 推导），而 `pred`
集合在遍历里**根本没被用到**（只用来算 `len`）。改成**单遍 Counter 算 indeg/outdeg + 物化
过滤后的后继列表**后，组装 **2.16× 加速**（300k：1406s → 650s），产物逐位一致（578 tests 全绿）。

## 测量（300k 真实 reads，F27 同款抽样 seed 7）

| 阶段 | 旧耗时 | 占比 |
| --- | --- | --- |
| reservoir | 6.3s | — |
| graph build | 183.7s | 13% |
| node filter | 4.7s | — |
| **degrees（pred+indeg+outdeg）** | **1076.2s** | **76.5%** |
| traversal | 135.2s | 9.6% |
| **合计** | 1406.1s | 100% |

（distinct_kmers 42.67M，nodes_surviving 18.15M，raw_kmers 42.6M）

## 根因

旧 `int_unitigs`：

```python
pred = {x: set() for x in nodes}                       # 18M 个空 set
for x in nodes:
    for y in succ[x]:
        if y in nodes: pred[y].add(x)                  # 18M set.add
indeg = {x: len(pred[x]) for x in nodes}               # 18M len
outdeg = {x: len([y for y in succ[x] if y in nodes])}  # 18M 个 list + 18M len + 再扫一遍边
```

- `pred` 集合只用来算 `len`，遍历阶段从不读它；
- `outdeg` 对每个节点新建一个 list 再 `len`，等于把 42.6M 条边**扫了两遍**。

## 修复

单遍：边只扫一次，`indeg`/`outdeg` 用 Counter 增量，同时物化 `succ_in`（过滤后的后继列表）
给遍历用：

```python
succ_in = {x: [] for x in nodes}
indeg, outdeg = Counter(), Counter()
for x in nodes:
    sx = succ_in[x]
    for y in succ[x]:
        if y in nodes:
            sx.append(y); indeg[y] += 1; outdeg[x] += 1
...
while internal(cur):
    nxt = succ_in[cur][0]   # outdeg==1 => 恰好一个后继，O(1)
```

不再建 `pred` 集合，不再二次扫边，遍历的 `next(iter(... if y in nodes))` 生成器也换成 O(1)。

## 验证

- `tests.test_int_debruijn`（含 `test_matches_weighted_sphere_unitigs`）+ 全量 **578 tests 全绿**。
- 300k reads 产物：旧 1590 raw → 新 795 dedup（与旧 dedup 后一致）。
- 加速：1406s → 650s = **2.16×**（含 dedup；纯 `int_unitigs` 加速略高于此）。

## 诚实边界 / 剩余问题

- 这是**常数因子优化**（把 degrees 阶段的 36M 次 set/list 分配消除），**没有消除超线性**：
  F29 的「2× reads → 6× 时间」根因是**错误 k-mer 在 `min_support=2` 下二次增长**（覆盖率翻倍，
  错误 k-mer 出现 ≥2 次的概率近似平方），这与 degrees 阶段的低效是两回事。
- 下一步要彻底压超线性，需**覆盖自适应 min_support**（用 sphere 的 flow weight=平均覆盖动态设阈值）
  或 **flow-based tip 剪枝**——那会影响「恢复低丰度种」的灵敏度，需单独 gate 验证。

## 产物

- `scripts/diag_assembly_bottleneck.py`（分相计时诊断）
- `helixatlas_path/int_debruijn.py`（`int_unitigs` 优化）
