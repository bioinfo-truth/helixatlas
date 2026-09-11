# 生产包络 — F12 paired long-edge bridging gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机（对 F11 负面结论的自查修正）

F11 把「短读无法 reference-free 解析 repeat」下得太重。自查发现实现丢掉了 bridging 信息：F11
建 sphere 只 `add_walk`（当单端），**从未 `add_paired_link`**。而 sphere 的 long edge（paired
link）正是「repeat ↔ unique flank」的桥接证据。F12 用已有 `add_paired_link` 原语，量出正确边界：
**repeat ≤ insert（~210bp）有 bridging、可解析；> insert 无 bridging、不可解析**——与 E8 的长边
边界一致。

## 材料（frozen）

- 合成 genome：`A(500bp) + R(L) + R(L) + B(500bp)`（tandem repeat，两个相同拷贝 R1/R2，两侧
  unique A/B）；L 扫描 {50, 100, 150, 210, 300, 500, 1000}。
- paired reads（R1/R2 各 100bp，insert 210），均匀采样，固定 seed。

## 方法（frozen）

1. 对每个 L，建 `WeightedSphere`，**用 `add_walk`（短边）+ `add_paired_link`（长边）**；
2. 量「**跨 junction 的 bridging 长边**」：一条 paired link 的两端分别落在 repeat 拷贝的
   **两侧**（一端在 A 侧、另一端在 B 侧，即 fragment 跨过了一个 repeat 拷贝的边界）；
3. 画 bridging 长边数 vs L。

## Gates

| gate | 内容 |
| --- | --- |
| G1 短 repeat 有桥 | L ≤ 210 时，存在 bridging 长边（fragment 跨过 repeat junction）——repeat 可解析 |
| G2 长 repeat 无桥 | L > 210 时，bridging 长边 = 0——repeat 不可解析（诚实边界） |
| G3 边界与 E8 一致 | 桥接消失的拐点在 ~insert（210bp），与 E8「长边把可相位距离延到 ~insert」一致 |

## 诚实边界

- 本步只量「桥接证据是否存在」，不做完整 reference-free assembler；「可解析」指信息论上
  有桥接证据支撑（后续可据此实现 paired-aware 组装）；
- 合成 tandem repeat 是最小载体；真实 repeat（IS/转座子 ~1kb）大多 > insert，属 G2 不可解析侧；
- `qualification_claimed` 仍只覆盖 P4 包络。
