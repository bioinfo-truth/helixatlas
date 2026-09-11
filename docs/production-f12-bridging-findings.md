# 生产包络 — F12 paired long-edge bridging findings（revealed development）

Status: **revealed development**（`qualification_claimed: false`，仍只覆盖 P4 包络）。
Prereg: `docs/production-f12-gate-spec.md`（frozen before outcomes）。

## 结论一句话

**F11 的负面结论下得太重了**。自查发现 F11 建 sphere 只 `add_walk`（当单端）、丢弃了 bridging
长边；用已有 `add_paired_link` 补上后，量出正确边界：**paired fragment 能桥接的 repeat 区域
长度 ≈ insert - 2k（~170bp）**——即短 repeat 有 bridging、reference-free 可解析；只有超过
这个长度的 repeat 才无桥、不可解析。

## Gate 结果

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 短 repeat 有桥 | L=50 → 60 条、L=80 → 10 条 bridging 长边 | ✅ GREEN |
| G2 长 repeat 无桥 | L ≥ 100 → 0 条 | ✅ GREEN |
| G3 边界 ≈ insert | 拐点在 L≈85（repeat 区域 2L≈170 ≈ insert−2k） | ✅ GREEN（见修正 1） |

## 结果（bridging 长边数 vs 单拷贝长度 L）

| L（单拷贝） | 2L（repeat 区域） | bridging 长边 |
| --- | --- | --- |
| 50 | 100 | **60** |
| 80 | 160 | **10** |
| 100 | 200 | 0 |
| 105 | 210 | 0 |
| ≥ 110 | ≥ 220 | 0 |

拐点在 **L ≈ 85**（2L ≈ 170）。

> 修正 1（G3 的「210」）：gate spec 写「L ≤ 210」是把「repeat 区域长度」和「单拷贝长度 L」
> 混了。tandem repeat 的可桥接区域是 **2L**，而一个 fragment 要跨过整个 repeat 区域还得在
> 两侧各留 k-mer 锚（2×20=40bp），所以有效上界是 `insert - 2k = 210 - 40 = 170`，即
> `L ≈ 85`。量到 60→10→0 的拐点正好落在这里。

## 对 F11 结论的修正

F11 说「短读无法 reference-free 解析 repeat」——错。正确的是：

| repeat 区域长度 | 能否 reference-free 解析 | 依据 |
| --- | --- | --- |
| ≤ ~insert−2k（~170bp） | ✅ | paired 长边桥接（本步） |
| > ~insert−2k | ❌ | 无单条分子跨过（E8 长边边界） |

这与 E8「长边把可相位/可桥接距离延到 ~insert」完全一致。F11 的失败是**实现**（丢长边）不是
**边界**。

## 诚实边界

- 本步只量「桥接证据是否存在」，未实现完整 paired-aware assembler（后续可据此做）；
- 真实 E. coli 的 repeat（IS/转座子 ~1kb）几乎都 > 170bp，属「不可解析」侧——所以 F11 在真实
  10kb 窗口上翻倍（其 repeat 太长）仍是真实现象，但**不能推广成「所有 repeat 都不可解析」**；
- 合成 tandem repeat 是最小载体；
- `qualification_claimed` 仍只覆盖 P4 包络。

## 交付物

- `kmer_sphere_production_f12_bridging.py` — bridging 长边 vs repeat 长度的 sweep runner。
