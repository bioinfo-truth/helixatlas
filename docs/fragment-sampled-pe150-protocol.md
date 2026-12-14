# PE150 覆盖波动与 genome/copy 验收方案

开发种子 12691 用于预试。留出种子 12701–12704，每种覆盖、区域偏差和真值组合各 16 次独立计数抽样，每格合计 64 次，共 1,152 次。序列无测序错误，读长为双端各 150 bp，起点及重复区沿用 PE150 主线。源码与判据在正式运行前冻结。

| 源码 | SHA-256 |
| --- | --- |
| `scripts/fragment_sampled_flow.py` | `8361172adc622451c59a3dc0acfc70bb66b390e1623449d5833ae11d60f147e9` |
| `scripts/fragment_sampled_pipeline.py` | `ccacadb13cd80d512dbda046ae4b00aab7e4e84f05a0b1a6ebf4013369663d74` |
| `scripts/fragment_sampled_validation.py` | `9e19755feceeb8c0e90b3a34b350d5d412ee6d7e01d049fb35f8151e3a573bd6` |
| `scripts/fragment_joint_roles.py` | `f94355f30b4137a6b115157b023ab23f2b86ec1d710f04325de4a45606f1e2dd` |
| `scripts/fragment_calibrated_flow.py` | `7a772b0c05bab649ac1144444cc0677159e7ce56afcc50c46ee9c36d457f3819` |
| `scripts/fragment_multi_seed.py` | `9c0460d7837e54f4e220ea4b9ab4c8abd5531d1e0833d8e20f0d3135f3120da5` |
| `scripts/fragment_pe150_validation.py` | `a84ec528307ee0ebd0e6902d4dbcf23ee7465a5bb4bbdd359cd11022bc105d4e` |

## 采样模型与组态保留

计量采集中，每个来源及位点等位状态的独立物理分子数服从 Poisson 模型。均值为曝光量、丰度单位、copy 数和给定采样产额的乘积。区域偏差用外部给定的采样率区间表示。放置、配对条件、分子身份及连锁沿用有根局部问题。校准区使用已经观测到的碱基状态作为候选目录。背景支持、未知缺口和未放置的分子都可回查。计量来源有缺失放置、没有 marker 或没有完整校准率时，genome/copy 保持未解。

候选搜索包括 1 至 4 个输入丰度单位和最多两个可区分的来源，每区域每来源可有 1 或 2 copy。对每个候选，分别计算按来源的计数区间及汇总计数区间。区间两端分别取采样率下界和上界的 Poisson 分位数。以 Bonferroni 分配给两侧尾部、每个已计量状态和按来源加汇总的区间。标称联合覆盖为 95%，依赖候选正确、观测目录完整、采样率范围包含真值及给定 Poisson 模型。汇总量使用独立 Poisson 求和。使用共享采样率区间作外包络，接受集仍允许其中一些组态的联合范围比共享偏差模型更宽。[SciPy Poisson 分布接口](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.poisson.html)

一个候选需同时满足所有物理组的独立 ID 容量，每个可能布局的来源支持，及所有按来源和汇总的区间。用带上下界的整数流检验可行性。验收记录最少可行 genome 数及所有仍可行组态。无可行组态时报告模型冲突，预算触顶报告资源未解。新增配对证据可以缩小候选，未采到某一已由上下文支持的等位状态仍可按零计数检查。精确基线在相同物理计数上使用真实采样率的名义期望值作为每 copy 的精确产额。

## 留出设计

- 名义曝光量为 10、40、160，表示采样率为 1 时每丰度单位、每 copy 的期望分子数。均匀抽样时 marker、左右区的采样率都是 1。偏差模拟中真值依次为 `1、0.60、1.40`，给定校准区间为 `[1,1]、[0.55,0.65]、[1.35,1.45]`。校准区间独立于抽中的计数。
- 共享真值的 marker、左 A、左 G、右 A、右 G 的剂量为 `2、2、2、2、2`。单 genome 带 A/G 两种 copy 与两个等丰度 genome 分别带 AA、GG 双 copy 的期望观察相同。对同一抽样验证两种真值均可保留。初步可区分的两个 genome 对照剂量为 `2、1、2、1、2`。分离程度更高的对照为 `4、1、3、1、3`。系统输入来自实际 PE150 序列的放置和抽中的物理 ID，真值剂量仅用于模拟和验收。
- 正式矩阵固定由上下文 reads 核验的局部结构，替换测量队列中的物理 ID，隔离采样计数效应。另从原始 PE150 池重跑两个带和不带 A–A 跨区连锁的面板，以及 marker／区域角色可变的面板。验证加入连锁后接法收缩、代表性批量结果与从头运行一致。
- 96 个小整数流问题逐物理分子穷举；24 个 Poisson 区间直接验证两侧尾部。另验收测量中 G 为零、上下文仍支持 G 的情况，以及缺 marker、校准率不完整、资源耗尽和混合角色查询。

## 预定判据

共享真值每格单 genome 误分裂比例至多 5%，真实单 genome 组态保留比例至少 95%，两个观察等价真值同时保留至少 90%。两类区分对照的真实组态保留比例在每格至少为 95%。最高曝光 160 两类区分对照的正确排除单 genome 比例至少为 80%。较低曝光作为可区分边界的测量。每格同时报告单侧 95% 精确二项界限供解释，以经验比例判断预定门槛。未解和模型冲突均单列。检测率要求最少 genome 数为 2 且真实双来源组态仍在接受集内。

```shell
.venv/bin/python -m scripts.fragment_sampled_validation > results/fragment_sampled_pe150.json
.venv/bin/python -m scripts.fragment_sampled_pipeline input.json
```
