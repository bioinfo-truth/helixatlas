# PE150 密集主干的共享延展

共享延展已作为实验选项接入 fragment 局部求解。传入 `replace(config, share_positioned_starts=True)` 即可启用，默认配置继续运行原算法。测试使用第 4 阶段已揭盲的真实窗口和 PE150 合成对照。[预定验证范围](fragment-shared-extension-protocol.md)

## 两个算法计算的对象

在同一 seed 坐标系中，某一有向 read 端可以有多个起点。新版把这些起点组成位图，从一个双端 fragment 的任一端新发现的位置出发，检查另一端已知的位置、insert 范围及重叠序列。已核对的序列对与相对位移可复用。一条 read 端允许延展到的全部目标端和位移也可复用，整体平移后只登记新出现的放置。若某一放置的每个短词已在相同坐标经 seed 扫过，则所有可能的整端重叠目标都已被提名。此时可省去再传播一次。放置表仍区分方向、起点和序列，后续须用原有的分子证明及双端几何核验。

位图使用现有局部的有向序列与 seed 坐标。实现对坐标宽度至多 4,096 且坐标数乘有向端序列数至多一百万的完整双端窗口启用这种表示；较宽的窗口沿用逐项表示，候选的生物学门槛相同。[实现](../scripts/fragment_shared_extension.py)

## 高密度真实窗口

ERR14788593.1500910 来自 108 万对切片。共享与逐项版本使用相同的输入、seed、几何和证据门槛。首先按原 30 万次上限运行整个窗口。其次单独运行候选传播，给两个版本足够的操作额度完成该步骤，对完整的“有向端序列 → 所有起点”映射按统一顺序计算摘要。

| 完整传播的范围 | 新旧相同的放置数 | 旧版逐条访问的重叠关系 | 新版建表时写入的重叠关系 | 旧版 / 新版记账操作数 |
| --- | ---: | ---: | ---: | ---: |
| 首轮登记 | 74,931 | 1,849,715 | 3,784 | 22,515,734 / 167,365 |
| 随后的范围延展 | 64,219 | 1,651,087 | 3,617 | 19,282,410 / 153,601 |

关闭逐次访问计数，分别交替计时三次，完整首轮传播的中位耗时由 9.08 秒降至 0.91 秒，随后范围延展中的完整传播由 7.88 秒降至 0.85 秒，均单独核对全部起点的摘要。[完整传播计时](/Volumes/Data/helixatlas_data/fragment_shared_extension_v1/opt-in/closure-timing.json)

新版还要平移位图、求交和登记分子。表中的关系数量只描述复用方式。两个范围的全部放置集合逐项相同。[原始对照](/Volumes/Data/helixatlas_data/fragment_shared_extension_v1/opt-in/ERR14788593.1500910.json)

在正常 30 万次上限下，旧版在传播中返回资源未解，新版完成传播后在双端放置组合步骤返回资源未解。相同预建索引下，交替重复三次，整窗中位耗时由 4.46 秒增到 9.48 秒。该轮另用 3.59 秒读入并核对输入、20.17 秒构建共享索引。两版均返回 66 个候选分子和 17 个已支持分子；完整输出去除计时与操作数后，仅两处未解阶段字段有差别。在预定的较浅已解窗口 ERR14788593.335608，两版的科学输出完全相同，整窗中位数分别为 1.35 和 1.32 秒。[未解窗口的逐项差异](/Volumes/Data/helixatlas_data/fragment_shared_extension_v1/opt-in/dense-payload.json) · [已解窗口对照](/Volumes/Data/helixatlas_data/fragment_shared_extension_v1/opt-in/ERR14788593.335608.json)

在上述首轮 74,931 个候选端放置中，按分子的序列和质量分组后，将两端起点两两组合会得到 20,641,045 项。实际满足方向和 insert 几何的有 5,180,039 项，再要求两端重叠一致后剩 201,812 项。这仍是待证明的局部候选，单个物理 fragment 可占据多个备选。下一项实验可直接从已验证的相对位移生成兼容组合，检查是否能把延展节省的计算转化为整窗收益。[组合审计](/Volumes/Data/helixatlas_data/fragment_shared_extension_v1/opt-in/dense-payload.json)

## 稀疏分支与复杂度对照

在同一条 PE150 主干上放入 4、16、48 个自然错开起点的主干分子，另有两个独立起点 (12,82)、(20,90) 支持同一稀疏等位。三档均恢复两条局部路径，保留两个起点和全部物理 ID、备选与证明。48 个主干分子时，旧版逐项访问 18,576 次重叠关系，新版建立 7,516 项关系并执行 80 次位图平移。这批放置在 seed 扫描时已被提名，两版后续新发现的位置数均为零。该窗整体局部推断单次分别为 0.657 与 0.649 秒，尚无稳定的整窗速度优势。单独复制已有起点时，主干从 4 个物理分子加密至 64 个，稀疏分支仍固定为两个分子，共享版本的配对证明操作数始终为 1,678。[起点与物理证据对照](/Volumes/Data/helixatlas_data/fragment_shared_extension_v1/opt-in/synthetic.json) · [逐项访问与位图传播计数](/Volumes/Data/helixatlas_data/fragment_shared_extension_v1/opt-in/staggered-propagation.json)

固定 11 个物理分子，增加 0、1、2、4 处分支，每个窗口实际检查的路径状态为 0、6、14、30 个，需考虑的位点对为 0、0、1、6 个，新旧一致。16 组正反方向及隐藏、恢复连锁对照均与两路径穷举一致，8 组保留两种接法，8 组收敛为一种，连锁分子身份不变。其他核验包括 60 组小规模双端起点闭包穷举、PE150 重复序列的多重放置及单个物理分子的互斥放置。完整回归 693 项通过，PE150 理想主线去除耗时后与冻结结果一致。[穷举测试](../tests/test_fragment_shared_extension.py) · [回归记录](/Volumes/Data/helixatlas_data/fragment_shared_extension_v1/opt-in/tests.log)

可用 `.venv/bin/python -m scripts.fragment_shared_extension_validation BASELINE.py OUTPUT.json` 重放合成对照。保存的逐项版 SHA-256 与第 4 阶段冻结清单一致。[基线文件](/Volumes/Data/helixatlas_data/fragment_shared_extension_v1/fragment_occurrence_before.py) · [真实数据重放脚本](/Volumes/Data/helixatlas_data/fragment_shared_extension_v1/compare_opt_in.py)
