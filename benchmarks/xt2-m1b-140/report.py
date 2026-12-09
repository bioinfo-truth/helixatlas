"""Render #140 score and resource ledgers."""
from collections import Counter
import json
from pathlib import Path
from statistics import median
import sys


def read(path):
    return json.loads(path.read_text())


def span(values, digits=3):
    return f"{median(values):.{digits}f} [{min(values):.{digits}f}, {max(values):.{digits}f}]"


def emit(headers, rows):
    for row in [headers, ["---"] * len(headers), *rows]:
        print("| " + " | ".join(str(value) for value in row) + " |")
    print()


def metric(row, name, col):
    return [pair["metrics"][name][col] for pair in row["paired_repeats"]]


def main(data):
    specs = {row["case"]: row for row in read(data / "cases.json")}
    runs = [json.loads(line) for line in (data / "runs.jsonl").read_text().splitlines()]
    results = read(data / "paired_results.json")
    measured = [row for row in results if "scores" in row]
    same = [row for row in measured if row["same_quality"]]
    down = [row for row in same if row["scores"]["D"]["verification_requests"] < row["scores"]["C"]["verification_requests"]]
    equal = [row for row in same if row["scores"]["D"]["verification_requests"] == row["scores"]["C"]["verification_requests"]]
    faster = sum(max(metric(row, "wall_s", "ratio_D_over_C")) < 1 for row in same)
    slower = sum(min(metric(row, "wall_s", "ratio_D_over_C")) > 1 for row in same)
    matches = sum(row["exact_output_matches"] for row in measured)
    total = sum(spec["depth"] for spec in specs.values())
    uncapped = [row for row in same if all(
        row["scores"][view].get(key, 0) == 0 for view in "CD"
        for key in ("resource_unresolved", "truncated")
    )]
    transitions = Counter()
    for row in measured:
        transitions.update(row["transitions"])

    print("# #140 M1b 固定原型效率评估\n")
    print(f"{len(same)}/{len(results)} 个案例满足预登记同质量判据，逐目标一致 {matches:,}/{total:,}。"
          f"D 在 {len(down)}/{len(same)} 个同质量案例减少实际核验，有 {len(equal)} 个案例核验次数相同。"
          f"4 次配对均提速的案例有 {faster} 个，均变慢的案例有 {slower} 个。")
    if uncapped:
        clean_wall = [x for row in uncapped for x in metric(row, "wall_s", "ratio_D_over_C")]
        clean_faster = sum(max(metric(row, "wall_s", "ratio_D_over_C")) < 1 for row in uncapped)
        print(f"其中 {len(uncapped)} 个案例没有截断或资源未决，"
              f"墙钟 D/C 比 {span(clean_wall)}，4 次均提速 {clean_faster} 个。")
    print()

    print("## 判断质量与放置\n")
    print("各格以 C/D 顺序填写。完整输出须匹配独立参考中的完整路径与全部合法放置。"
          "按匿名案例和 fragment ID 配对，完整歧义集按既有协议计为合理未决。\n")
    quality, workload, costs, phases = [], [], [], []
    for result in results:
        name = result["case"]
        spec = specs[name]
        if "scores" not in result:
            quality.append((name, spec["depth"], "测量失败", "—", "—", "—", "—", "—", "—", "—"))
            continue

        def cd(field):
            return " / ".join(str(result["scores"][arm].get(field, 0)) for arm in "CD")

        quality.append((name, spec["depth"], cd("correct"), cd("wrong"), cd("unresolved"),
                        cd("complete_class_and_placements"), cd("resource_unresolved"),
                        cd("truncated"), cd("illegal_placement_targets"), result["exact_output_matches"]))
        shape = spec["shape"]
        structure = "/".join(str(shape[key]) for key in
                             ("split_vertices", "rejoin_vertices", "outgoing_branch_arms", "domain_paths"))
        workload.append((name, structure, cd("proposed_candidates"), cd("expanded_candidates"),
                         cd("verification_requests"), cd("cache_hits"), result["order_swaps"]))
        costs.append((name, span(metric(result, "wall_s", "C")), span(metric(result, "wall_s", "D")),
                      span(metric(result, "wall_s", "delta_D_minus_C")), span(metric(result, "wall_s", "ratio_D_over_C")),
                      span([v / 1024 for v in metric(result, "tree_peak_kib", "delta_D_minus_C")], 2),
                      span(metric(result, "tree_peak_kib", "ratio_D_over_C"))))
        phase_names = ("load_s", "index_s", "verify_s")
        phase_pairs = [span(metric(result, phase, arm)) for phase in phase_names for arm in "CD"]
        phases.append((name, *phase_pairs, span(metric(result, "embedding_s", "D")), span(metric(result, "shape_s", "D")),
                       span(metric(result, "output_s", "C")), span(metric(result, "output_s", "D")),
                       f"{result['scoring_seconds']:.3f}"))
    emit(("案例", "分母", "正确", "误判", "未决", "完整类和放置", "资源未决", "截断", "非法放置", "逐目标一致"), quality)
    resource = sum(row["scores"]["C"].get("resource_unresolved", 0) for row in same)
    if resource:
        print(f"同质量案例中，两组共同资源未决 {resource:,} 个。")
    print("逐目标转移为 " + "、".join(f"{state} {count:,}" for state, count in sorted(transitions.items())) + "。"
          "逐案例转移、未决原因及逐目标放置见机器可读回执。\n")

    print("## 核验工作量\n")
    emit(("案例", "分叉点 / 重汇点 / 分支臂 / 竞争路径", "提议 C/D", "展开 C/D",
          "核验 C/D", "缓存命中 C/D", "核验顺序变化目标"), workload)
    print("平行支路、短共享段串联和长共享段间隔分别为 parallel、short_series 和 long_corridor。"
          "同一家族按低复杂度 600 对、高复杂度 600 对、高复杂度 1,200 对排列。"
          "窗口无法封闭引起的零核验属于资源未决，单列于质量表。\n")
    print("## 端到端时间与峰值内存\n")
    print("每格为 4 次配对的中位数 [最小值, 最大值]。比值为 D/C，差值为 D−C。")
    if same:
        wall = [x for row in same for x in metric(row, "wall_s", "ratio_D_over_C")]
        rss = [x for row in same for x in metric(row, "tree_peak_kib", "ratio_D_over_C")]
        delta_rss = [x / 1024 for row in same for x in metric(row, "tree_peak_kib", "delta_D_minus_C")]
        peaks = [max(run["tree_peak_kib"] / 1024 for run in runs if run["arm"] == arm and "error" not in run) for arm in "CD"]
        print(f"同质量配对的墙钟比为 {span(wall)}，内存比为 {span(rss)}，内存差为 {span(delta_rss, 2)} MiB。"
              f"C/D 在全部测量中的最大峰值分别为 {peaks[0]:.2f} / {peaks[1]:.2f} MiB。")
    print()
    emit(("案例", "C 秒", "D 秒", "墙钟差秒", "墙钟比", "内存差 MiB", "内存比"), costs)
    baseline = next((row for row in measured if row["case"] == "baseline"), None)
    if baseline:
        first = baseline["paired_repeats"][0]["metrics"]["wall_s"]
        print(f"参照案例第一次配对的 C/D 分别耗时 {first['C']:.3f} 和 {first['D']:.3f} 秒。"
              "原值计入全部配对统计。\n")
    print("读入包括校验和与解码。核验包含共同请求响应。D 形态包含端口聚合、配对向量趋势和切向排序。"
          "完整墙钟包括解释器和沙盒启动、其他搜索及落盘，评分单列。\n")
    emit(("案例", "读入 C 秒", "读入 D 秒", "索引 C 秒", "索引 D 秒", "核验 C 秒", "核验 D 秒",
          "D 嵌入秒", "D 形态秒", "落盘 C 秒", "落盘 D 秒", "独立评分秒"), phases)

    print("## 解释范围\n")
    print("固定原型先构造局部候选请求。D 的形态改变送核顺序，共同核验器仍遍历请求中的候选。"
          "四次重复用于测量运行波动，三个公开开发家族用于机制比较。"
          "结论适用到该原型及登记结构，H2 判别、盲评和阶段晋级沿既有门槛。"
          "应用进程固定逻辑 CPU 8，输入文件每次发出页缓存回收建议，解释器和系统库由系统管理文件缓存。"
          "沙盒达到外层隔离，推断进程导入前启用子进程审计。单进程 RSS 高水位覆盖推断进程树。\n")
    print("## 证据与复跑\n")
    print("- [冻结方案](preregistration.md) · [版本与机器](environment.json) · "
          "[计量校正](metering-amendment.md) · [评分参考校正](reference-amendment.md)")
    print("- [案例及输入与参考哈希](oracle-recheck/cases.json) · [逐次原始测量](oracle-recheck/runs.jsonl) · "
          "[逐案例逐次差值与比值](oracle-recheck/paired_results.json)")
    print("- [逐目标 C/D 比较](oracle-recheck/target_comparison.json.gz) · [原 #137 参照报告](https://github.com/bioinfo-truth/helixatlas/blob/60fa7d7f9b9603d8d7fb1ec827a18034554ff8f5/results/xt2_m1_dev_v3_report.md)")
    print("- [复跑说明](reproduce.md)")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
