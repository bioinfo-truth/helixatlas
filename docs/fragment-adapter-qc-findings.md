# 双端接头清理和 Treichel 复验

按[复验方案](fragment-adapter-qc-protocol.md)，对同一批 360,000 个原始配对先清理 R1 和 R2 的接头，再输出定长输入。逐项核对原始 ID、配对顺序、序列和碱基质量。原来仅裁最后一位的冻结切片与本次原始输入的前 150 位一致。该流程使用 Cutadapt 5.2 和配置的 Illumina TruSeq 接头，核对残余精确 25-mer 后再发布 PE150 FASTQ。[Cutadapt 用户指南](https://cutadapt.readthedocs.io/en/stable/guide.html) · [Illumina 接头说明](https://support.illumina.com/ko-kr/bulletins/2016/12/what-sequences-do-i-use-for-adapter-trimming.html)

| 清理结果 | 计数 |
| --- | ---: |
| 原始物理配对 | 360,000 |
| 两端都具备 150 个有效碱基 | 78,892 |
| 任一端不足 150 bp，按原 ID 另存 | 281,108 |
| 原始 mate 含已知接头 25 bp 前缀 | 456,863 |
| 定长输出 mate 含已知接头 25 bp 前缀 | 0 |

首轮 Cutadapt 诊断在先前定长切片上留下了 21 条可进入定长入口的已知接头 25-mer。新增精确前缀检查裁掉这些类型的残留。真实原始切片上，这一步额外裁了 796 条 R1 和 363 条 R2，其中也包含已被第一轮裁短的 reads。输入中两条触发大规模邻域传播的 R1 `ERR14788580.1221643` 和 `ERR14788580.1221644` 各保留 93 个有效碱基，配对仍可在短读文件与长度台账中追溯。

## 冻结窗口复验

12 个原 seed 均保留。以原 insert 几何、索引、局部重叠与求解预算重放，4 个完成局部求解，8 个返回局部证据不足。先前 4 个运行超时的窗口这次全部返回，其中 2 个完成局部求解，2 个缺少足够的局部证据。

窗口 `ERR14788580.1440008` 的第二轮命中从 **211,637 个配对序列组降到 2 个**。整个窗口的增量寻址约 12 ms，独立于读入与索引构建。它仍是证据不足窗口。独立参考在发现落盘后评分，原入口的 4 个可核对正确邻域放置全部复现。上次超时而未能复现的 `ERR14788580.1351987` 和 `ERR14788580.1554295` 均仍符合 PE150 长度并恢复正确坐标。

本轮验证了同一 Treichel 切片上由接头引起的问题已经修复。修剪后不足 150 bp 的 281,108 对仍待接入支持有效长度的局部入口。先前冻结的 Treichel 失败记录保留，新 inStrain 窗口的分支联合求解及第 3 阶段独立资格仍按[原判定](fragment-stage3-final-findings.md)记录。

## 重放与回归

使用 `python -m scripts.fragment_adapter_qc` 生成 `pe150/`、`short/`、有效长度台账及清理报告。`--adapters R1 R2` 可传入文库特定的已知接头。用新生成的两端 PE150 FASTQ 进入 seed 选择、索引和局部推断。Treichel 使用 `python -m scripts.fragment_adapter_qc_validation discover --stage STAGE --output OUTPUT`，先保存发现并计算校验值，再运行同模块的 `score` 子命令。与运行相同 Cutadapt 版本配合的 `synthetic --cutadapt PATH` 子命令核对两端接头、剪空、匹配变异、补充的精确前缀清理及质量保留。

外置盘 `validation/fragment_adapter_qc_treichel/` 保存短配对、清理结果、残留诊断、逐窗口发现及参考评分。664 项单元测试通过，默认 PE150 验收的非计时字段与冻结结果一致。
