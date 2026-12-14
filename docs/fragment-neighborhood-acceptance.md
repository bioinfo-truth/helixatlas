# Fragment 局部邻域与观测约束：机制验收约定

日期：2026-10-14。此约定在新机制验收前记录，不修改历史冻结结果，也不是生物学资格验证。

## 问题与范围

局部问题不仅存在于已测序端点边沿。隐式 k-mer sphere 已许可每个局部状态的潜在邻居；观测携带有向连续路径、分子身份及配对关系，约束这些邻居及其组合。新增观测可以让更多区域进入计算范围，同时细分当前不可区分的解释。缺少观测不能被当作转移不存在。

首个机制以指定 seed paired fragment 的两个 read frames 为条件性局部坐标。支持部分 k-mer anchor、内部邻域及原始 observed pathlets，保留同 k-mer 的多 occurrences/placements。坐标框架和重叠并不证明物理共定位；seed origin、copy/genome 与未测序 bridge 均保持未解。不要求预先 assembly、major carrier 或参考序列。

## 验收

1. 每个内部 region 以 seed mate frame、相对 offset 和节点状态区分。同 k-mer 在不同 offset、两个 mate frames 中不能因 sequence identity 合并。
2. 潜在相邻转移由合法 sphere shift 惰性生成。每个已登记 source 有四个合法 successors，即使观测只支持其中一个；合法可能性与实测 edge/source provenance 分别保存。
3. 部分重叠 read 不含完整 seed-end 也可以提供内部关系意见。新增 raw read 可登记新的相邻局部 regions/pathlets；不能沿未观测转移无限生长、构造全局 graph 后改名 skeleton 或补造 bridge sequence。
4. 当前响应等价类必须保留不同 target 与未来相关状态，不把响应同分当作同一个 sequence node。新增证据细分/软重加权，生物学错误模型中的低兼容性成员不能硬删。
5. 同一 molecule 的多个 placements 是互斥解释。对联合关系在同一个 joint layout 中评估，再取 max/OR 一次；不能分别为多个 region 或两个 mates 选择最佳位置后相加。
6. 未覆盖 region 的 latent layout 是未知/neutral，不可误当作既已共定位的反证或支持。公开条件适用性和未评估 alternatives；没有匹配 anchors 不提供阴性结论。
7. 连续 read/pathlet 及 paired fragment 的来源与质量可追溯。共同 frame 上的 fragment geometry 使用该分子自身起点、方向和 read 长度；跨 seed frames 不直接相减，保持 symbolic relation。
8. 至少提供有界的多 region 联合关系机制，验证同一分子的连续/配对关系影响联合解释；该机制不是通用 minimum genome solver。条件 source/target 的 sphere 不相容属于局部逻辑约束，不能扩大成样本阴性调用。
9. 验证完全重复、输入排序、分批添加及 ID 一致重命名不改变语义；相同序列的不同 IDs 保留独立分子而不增加候选先验；不相关输入不改变 seed 邻域的解释。
10. 明确 region、placements/joint layouts、邻域范围及组合枚举预算。超限或范围外保留残余并返回未解，不返回评分前缀/截断后的唯一解。循环和重复状态保持 occurrence 差异，不无限展开。
11. 严格验证有效 ACGT、quality、molecule IDs、整数与有限几何参数；非法输入与生物冲突分别说明，不静默丢弃。

## 独立检查与交付

主代理对照直接字符串/坐标 oracle 检查合法 shifts、部分 overlap、重复位置、fragment 自身 insert、单分子联合评价和资源状态。DSH 负责机制实现与机制 tests；主代理提供独立 tests 并运行相关既有 tests、全量本地 CI 与发布/Wiki 校验。

交付包含实际数据流、至少一个内部区域的潜在/观测邻域示例、联合关系反例和明确的限制。不得把机制 fixture 通过称为真实宏基因组泛化、旧 seed copy 定位或通用 genome/copy 推断完成。
