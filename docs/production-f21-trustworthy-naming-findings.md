# 生产包络 — F21 可信命名 findings（revealed development）

Status: **revealed development**（`qualification_claimed: false`，仍只覆盖 P4 包络）。
Prereg: `docs/production-f21-gate-spec.md`（frozen before outcomes）。

## 结论一句话

把命名改成「overlap 集合（support ≥ 0.95）+ support 分布」后，**诚实暴露了命名机制的一个真问题**：
用 Zymo mock（panel = 真值，闭环）标定，**0.95 阈值只 pin 住 17.5% 的 unitig，82.5% 未归属**。
根因是**细菌种间共享 k-mer**——真源种的 support 只有 ~0.85–0.90（< 0.95），被「commit 阈值」
误判为「未归属」。**0.95 是 inference 的 commit 阈值，不是 naming 的归属阈值。**

## Gate 结果

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 overlap 报告 | 命名输出含 pinned / ambiguous / unattributed 三态 | ✅ GREEN |
| G2 mock 标定 | Zymo 闭环标定的 pinned 率 17.5% 被如实记录 | ✅ GREEN |
| G3 诚实 | ambiguous（0）与 unattributed（52）分开记录 | ✅ GREEN |

## Part (c)：Zymo mock 标定（最关键的发现）

300k mock reads → 63 条 unitig ≥500bp，对 10 个成员参考命名：

| 结果 | 数量 | 比例 |
| --- | --- | --- |
| pinned（support ≥ 0.95 单成员） | 11 | **17.5%** |
| ambiguous（≥ 0.95 多成员） | 0 | 0% |
| unattributed（无成员达 0.95） | 52 | **82.5%** |

**panel 就是真值（10 个成员），却只有 17.5% 被 pin 住**——这不是 panel 不全，是**阈值太严**。
细菌种间共享 ~10–20% 的 k-mer，所以真源种的 support ≈ 0.85–0.90，到不了 0.95，被归成
unattributed。

## Part (b)：overlap 命名（46-genome panel，795 unitig）

同样的 0.95 阈值下，真实宏基因组的簇里**大部分 unitig 被诚实标为 unattributed**（如簇 1 的
83/115、簇 3 的 106/123），少数 pin 到具体种（Roseburia hominis 77/80、Faecalibacterium
prausnitzii 32/41/67）。这比 F20 的「硬贴 top-match」诚实——不强行贴一个可能错的标签。

## 结论（命名机制的修正方向）

F21 用闭环标定把问题量化了：**命名不能用 0.95 这个 commit 阈值**。命名应该：

1. 报 **top-match + support + 边距**（top 与 second 的差），或用**相对 support**（top / 总命中），
   而不是绝对 0.95；
2. 或把「overlap 集合」的阈值降到 ~0.5（种间共享容忍度），配合「top 边距」区分唯一 vs 重叠。

下一步应扫阈值（如 0.5 / 0.7 / 0.9）在 Zymo mock 上重标定，找「pin 率高 + 错归属率低」的
甜点——这是纯实验，mock 已在手。

## 交付物

- `kmer_sphere_production_f21_trustworthy_naming.py` — overlap 命名 + Zymo 标定 runner。

## 诚实边界

- 0.95 阈值取自 F5 的 inference commit 规则，本步证明它**不适用**于 naming；
- Zymo 是闭环（panel=真值），衡量「机制」而非「panel 完整性」；
- `qualification_claimed` 仍只覆盖 P4 包络。
