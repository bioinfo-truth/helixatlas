# 生产包络扩展 — E3 真实 reads Amendment 1（材料修正）

Status: 透明修正，记于 E3 第一次有效 run 前。

## 1. 缺陷

第一次 E3 材料化时，把 `GCF_025151535.1` 的 BioSample 误写成 `SAMN19845250`（实际
biosample 是 `SAMN20222705`；`SAMN19845250` 是 SARS-CoV-2）。结果下载的 `SRR14935755`
是 **SARS-CoV-2** reads，与 Segatella 基因组 0 共享 k-mer，阳性门 G1 失败。

## 2. 修正

- 正确 run = **`SRR15171190`**（Segatella copri DSM 18205，R1 269MB + R2 291MB，
  ENA `SAMN20222705`）；
- 保留已下载的 `SRR14935755`（SARS-CoV-2）作为**第二个阴性对照**（跨门特异性更强的验证）。

## 3. 门不变

gate 结构不变，仅材料 run 从错误换成正确 + 增一个阴性对照。
