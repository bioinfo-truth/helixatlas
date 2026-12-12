# Fragment 内部邻域机制验收记录

日期：2026-10-14。DSH subagent 负责机制实现与测试，主代理负责设计约定、代码审查、独立 oracle、返工与最终验证。验收依据为 [fragment-neighborhood-acceptance.md](fragment-neighborhood-acceptance.md)。

## 本轮实现

`helixatlas_path/fragment_neighborhood.py` 以 seed paired fragment 定义两个条件性局部 frames，登记每个内部 occurrence。合法 incoming/outgoing 邻居由 sphere shift 惰性提供，实测 relations 和有序 pathlets 从原始 reads 单独登记；两者不可混同。

其它 fragments 不再需要包含完整 seed-end；共享 k-mer 的所有 placements 均保留。新观测可引入内部不同节点、边界节点及路径关系。按需评价单关系或有界关系组合，保留整分子的互斥 joint layouts、范围外与未共定位解释、逐碱基证据所有权。未观察的合法邻居保留，未测序 bridge 为 `None`，origin/copy/genome 保持未解。

本轮通过的是 **conditional seed-relative neighborhood / joint relation oracle**，不是完整 genome solver、物理 copy 定位或生产资格验证。

## 两个实际例子

1. Seed R1=`AACGTACG`，部分重叠 read=`CGTT`：在内部 `CGT` occurrence 引入 `CGT→GTT` 观测。四种潜在 successors `GTA/GTC/GTG/GTT` 全部保留；原 seed 对 GTA 的意见与新 read 对 GTT 的意见冲突，响应类从 2 类细分为 3 类，返回冲突未解，没有硬选唯一路径。
2. Seed R1=`ACG`，单分子的 read=`AACGATTTTCACGC`：两个互斥 placements 分别观察 A–A、C–C 的前后邻接。两个方向各自的 A/C marginal 均完全匹配，但 A–C/C–A 的任何单一 layout 至少一处 mismatch。16 个合法组合全部保留，联合兼容性 AA/CC 为 0，AC/CA 在 fallback Q20 下为 `log((0.01/3)/0.99) ≈ -5.693732`。该区别来自同一 read 的连续路径关系，不是拼接不同 placements 的局部最佳值。

可运行演示：

```sh
MPLCONFIGDIR=/private/tmp/helixatlas-mpl XDG_CACHE_HOME=/private/tmp/helixatlas-cache \
  .venv/bin/python -m scripts.demo_fragment_neighborhood
```

演示只输出开发机制 JSON，不写入或覆盖历史 artifacts；明确标记 `qualification_claimed=false`。

## 审查返工

- 潜在邻居与原始 observed steps 分开；重复 k-mer 的不同 occurrence 不合并为物理坐标。
- 单个 joint layout 必须一起解释多个查询，不能每个查询分别选一个 placement 再相加。未覆盖布局保留 `None` 意见和适用性，不能把未知的零分当作反证或既已定位的支持。
- 同 frame 的 source/target 任意重叠距离都检查逐碱基一致性，不只检查相邻 offset。逻辑矛盾属于固定共定位条件，不能转换成样本阴性。
- 同一个分子碱基可同时被 incoming/outgoing 或多个 k-mer 描述；以 frame/base-coordinate 去重为一个证据 atom，并保留原始 read index、quality 和 emissions。
- 范围外邻接不能绕过 radius 直接读原始碱基评分；保留范围外 query 审计及 residual。
- query 预算同时控制组合数与组合×joint-layout 评价成本。超过预算不返回评分前缀。
- Public RegionId 拒绝 bool/float offset，避免它们与真实整数 occurrence 键相等。

## 验证

- DSH 机制测试：14 项通过。
- 主代理独立验收：17 项通过，包括全部 64 个三碱基节点的双向 shift、内部部分 overlap、重复位置、同分子互斥布局联合 oracle、任意重叠坐标逻辑、同碱基表示不变性、直接坐标手算 fragment insert、独立分子去重/所有权、Q0、顺序/分批、不相关观测、范围与资源边界。
- 全量研究测试：636 项运行，635 项通过，1 项历史数据读取错误。
- 全量根目录测试：251 项运行，250 项通过，1 项历史数据读取错误。
- 合计：885 项通过，2 项因原始数据盘访问权限未完成；本轮 31 项新测试均通过。
- V19 发布校验：`valid=true`。Wiki/README 检查：13 个 Markdown 文件，0 issues。

两项未完成测试为 `test_each_alternate_shares_the_frozen_entrance_and_exit`（V21b）和 `test_materialized_panel_reproduces_frozen_loci`（V21z）。原始 `data/ncbi` 指向 `/Volumes/Data/helixatlas_data/ncbi`；直接读取对应 FASTA 也产生 `PermissionError: [Errno 1] Operation not permitted`。没有修改、跳过或回写这些历史测试/材料，也不将本次全量回归报告为全绿。恢复外置数据盘访问后应补验这两项。

## 剩余边界

- 招募目前只利用原 seed 两端的 k-mer；尚未递归招募仅与新登记 regions 相交的 reads。
- 两个 seed frames 的未知连接保持符号，未展开跨 copy 的联合 latent layouts 或 genome/copy 竞争模型。
- 联合 oracle 仅完整评价同一 layout 覆盖全部 queries 的关系；覆盖子集的局部观测留在 partial audit / 单关系评价，尚未实现把多个分子的部分观测组合成通用联合语言。
- max/OR 与质量意见不是校准 posterior；冲突与低兼容性解释保留。query 是有界枚举而非通用 quotient solver。
- 预算限定登记和查询阶段，不保证原始输入、单 read anchors/provenance 提取的流式内存上限。

下一步应设计保留多 placement 与来源的递归邻域招募，以及多个局部区域之间的部分观测联合约束；不能把本轮机制通过解释成传统组装成为核心推断前提。
