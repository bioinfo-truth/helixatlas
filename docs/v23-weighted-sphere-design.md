# V23 表示法 — 带权 sphere 图 + 惰性 occurrence-lift（设计草案）

状态：**已确认设计（owner 逐条确认 §7）**；本文件不是 prereg，确认后写 prereg，之后写代码。

## 1. 目标

把 V23 目前「三个独立因子」（placement / copy number / 事件）统一成**一张带权
sphere 图**，让坍缩、消歧、拷贝数都从图上的原语自然长出，而不是靠三个独立数值层
各自算。

## 2. 统一表示：一张带权图

```
节点 V = { 不同 k-mer 字面 }（塌缩）

三类信息 = 三类图原语：

  短边 E_s：  k-mer_i ────── k-mer_{i+1}     （1bp 邻接，来自 read 的 walk）
  长边 E_l：  k-mer_i ══════ k-mer_{i+110}   （paired 跳，来自 R1↔R2）
  权   w(u)： 节点 u 被多少 read 走过（出现计数）
```

一条 paired fragment = 图上一条「混合路径」：
`A ─短边→ R1的k-mer ─长边→ R2的k-mer ─短边→ B`（即 `A -- R1 -- R2 -- B`）。

## 3. 三类信息如何统一

| 已有代码 | 在统一图里的角色 |
| --- | --- |
| `sphere_automaton.py`（SpherePathEquivalence） | 短边（1bp 转移）+ 求交 + 商 |
| `raw_read_soft_factors.py`（paired-link） | 长边（110bp 跳） |
| `sphere_flow.py`（occurrence-count flow） | 权（出现计数 = 圈数） |

三者本来就在同一批代码里，V23 把它们拆成了三个独立层；本次把它们放回同一张图。

## 4. 坍缩 = 加边 + 加权（不是投票）

三个 O(1) 图运算：

1. **加短边**：一条 read 的 walk 里相邻 k-mer 之间加边；
2. **加长边**：一条 paired fragment 的 R1/R2 之间加 110bp 跳边；
3. **加权**：每个 k-mer 的出现次数 +1。

**坍缩结果**（查询原语）：

- **走通**：从锚点 A 到 B 的混合路径唯一 → 坐标确定；
- **圈数**：一个圈上节点的权 = 拷贝数（出现计数）；
- **歧义**：仍有多条混合路径 → 不 commit。

全程不物化路径集合；存的是「边集 + 权」，线性；路径是「沿边走出来的」。

## 5. 惰性 occurrence-lift（关键，避免穷举）

- **全局**保持塌缩（每个不同 k-mer 一个节点，所以有圈）；
- **只在消歧时、局部临时**把圈里的 k-mer 展开成 `(k-mer, occurrence)`；
- 用短边 + 长边 + 权，把一条 read 定到某个 occurrence；
- **用完即弃**，不物化全局 occurrence 图。

这样既拿到「展开才能消歧」的好处，又不回到「穷举路径」的指数复杂度。

## 6. 与既有机制的关系（澄清）

- 「唯一端锚定 + insert 传播坐标」（placement 的 junction fragment）= 长边 + 短边
  联合：一条长边把 R1/R2 连起来，R1 端的短边链给出唯一坐标，长边把坐标传到 R2 端。
- 「flow 数圈」（copy number）= 权；当左右边界 fragment 都括不到整个 repeat 时，
  权是兜底。
- 「约束求交 / 商」（自动机）= 短边 + 长边积累后，把不可达/等价的状态剪掉、合并。

## 7. 决策状态（已确认）

| # | 决策 | 状态 |
| --- | --- | --- |
| 1 | 长边 = 单条 110bp 跳（insert 210 是推论） | ✅ 按默认 |
| 2 | 权挂在节点（k-mer） | ✅ 按默认 |
| 3 | 惰性 lift 触发 = 圈上、且有条 read 需定 placement 时 | ✅ 按默认 |
| 4 | 路径唯一 = top path 的 posterior probability mass ≥ 0.95 | ✅ owner 确认 |
| 5 | 新术语「短边/长边/惰性 occurrence-lift」逐条确认后进 glossary | ✅ 按默认 |

全部落定。本草案即「已确认设计」，写 prereg 前不再改动。

## 8. 交付顺序

1. owner 确认 §7 → 修订本草案；
2. 写 prereg（冻结图结构、三类原语、查询原语、惰性 lift 触发、gate）；
3. 实现（把三份代码接回同一张图）；
4. 在自然 repeat + K≥2 mixture 上验证；
5. 新 panel 盲样。
