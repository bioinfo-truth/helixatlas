# V23 针对性测试 findings

Spec: `docs/v23-targeted-tests-spec.md`（frozen）
Runner: `kmer_sphere_v23_targeted.py`
Result: `results/kmer_sphere_v23_targeted.json`
Status: revealed-development, `qualification_claimed: false`.

## Test A — 噪声/质量下的 placement：τ 何时判别 + BF vs mass 分歧

Copy 层（「哪个 copy」）的 Bayes factor 是解析干净的：

```
BF = ((1-p)/p)^F ≈ 10^(F·Q/10),    mass = BF/(BF+1)
```

- τ=20 在 copy 层对应 `F·Q ≥ ~13`（例如 F=1 需 Q≥130；F=13 需 Q≥10；F=20 需 Q≥7）。
- **copy 层 BF 与 mass 等价**：`BF≥20 ⟺ mass≥0.95`（都 ≈ `F·Q≥13`），divergence = 0。
  这解释了 V23 首 pass 比较 arm 的「12 agree / 0 disagree」——在 copy 层两者是同一个
  规则的重写，不是巧合。

坐标层（1bp 位移歧义）才是两者真正分歧的地方：

| Q | 坐标 BF | 坐标 mass | BF≥20 | mass≥0.95 |
| --- | --- | --- | --- | --- |
| 13 | 18.95 | 0.90 | ✗ | ✗ |
| 14 | 24.12 | 0.92 | ✓ | ✗ |
| 15 | 30.62 | 0.94 | ✓ | ✗ |
| 16 | 38.81 | 0.95 | ✓ | ✗ |
| 17 | 49.12 | 0.96 | ✓ | ✓ |

即 **BF 在 Q≈13.2 就 commit，mass 要到 Q≈16.0 才 commit**——分歧带 Q∈[14,16]。
这定量回答了我此前的批评：τ=20 不是「永远退化」，它对应一个具体的质量阈值；而且
两种 commit 规则在「哪个 copy」上等价、在「哪个坐标」上分歧。

## Test B — 合成双 genome：flank 一致性区分 genome-vs-copy

- shared flank → `K=1`（copy=2）；distinct flank → `K=2`（各 copy=1）。
- flow ratio R=2 在两个 locus 上完全一样，**flow 单独无法区分**；只有 junction 字面
  （repeat 尾 + 下游 flank 头）一致性能区分。这确认了 G1 的「最少 genome」要成为真
  测试，必须加 flank 一致性这个判别器（`attribut_by_flank_consistency`）。

## Test C — straddling 臂：硬后验是 F=1 的阶跃，不是连续谱

- 硬后验在 **F≥1bp** 就 commit（`commit_threshold_flank_bp = 1`）：因为「repeat 尾 +
  1bp flank」的跨交界 20-mer 本身就是唯一的（μ=1），所以哪怕只露 1bp flank 也有唯一
  锚点。
- 因此 V22/V23 的**硬后验没有连续谱**——它是有/无唯一锚点的二值阶跃；我此前以为的
  「loose = 弱解析」在无噪硬模型下并不成立，loose（1bp flank）同样 commit。
- 真正的连续谱（以及 1bp flank 的脆弱性）只在**质量加权软后验**里出现（Test A 的
  `BF=10^(F·Q/10)` 随 F 平滑）。

## 三个测试合起来修正了什么

1. **τ=20 不退化**，但它在无噪 Q40 下被天文高的 BF 淹没；它只在低质量 / 短 flank 才
   真正「咬人」（copy 层 `F·Q<13`，坐标层 `Q<13.2`）。
2. **BF 与 mass 在 copy 层等价、在坐标层分歧**（Q 14–16）。之前「比较 arm 空转」的
   批评被精确定位：空转是因为只测了 copy 层。
3. **硬后验是 F=1 的阶跃**，不是连续谱；「loose/tight 连续化」必须落在软后验上，
   而不是硬 μ=1 计数上。

## 未做（仍开放）

- 真实两 genome 材料的 K=2 端到端（本测试用 flank 一致性判别器做了机制验证，非
  real data）；
- 软后验接入 `placement_posterior` 主模块（当前软后验只在测试脚本里以解析式体现）；
- 含噪 reads 的端到端物化（本测试用解析 likelihood，未 materialize 噪声 reads）。
