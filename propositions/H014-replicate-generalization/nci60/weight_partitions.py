"""NCI-60 leave-one-group-out weight selection over the same 10,000 partitions."""
import argparse
import csv
import io
import math
import runpy
from pathlib import Path
from statistics import fmean

HERE = Path(__file__).resolve().parent
N = 10_000
ARMS = ("heldout", "mixed", "exposed")


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def primary():
    with (HERE.parent / "results/weight_folds.csv").open(encoding="utf8", newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["panel"] == "nci"]
    check([int(r["test_unit"]) for r in rows] == [1,2,3,4,5] and all(
        (r["test_groups"], r["calibration_groups"]) == ("1","4") for r in rows), "NCI folds")
    return rows


def gaps(a, b, own, s, t, seen_mean):
    """E[(1NN - mean)^2] on the same training set. s,t sum nine residuals and squares."""
    # Omit the nearest (use b), or omit one of the eight others (keep a).
    r = 8*a - s
    clean = ((8*b-s+a)**2 + 8*r*r + 2*r*(s-a) + t-a*a)/(9*64)
    # With self included, its residual is fixed and the seven others have expected sum 7s/9.
    seen = own**2 - 2*own*(own+7*s/9)/8 + seen_mean
    return clean, seen


def group_moments(sides, perms, backend):
    import numpy as np
    # Each of the five blocks has ten cells. Keep three losses and the paired gap separately.
    groups = perms[:, :50].reshape(-1, 10)
    query = groups.ravel()
    out = np.zeros((len(groups), 2, 4))
    scale = backend["NCI"]["SCALE"]
    for x, y in (sides, sides[::-1]):
        order = backend["distance_order"](x)
        ranks = np.argsort(order, axis=2).astype(np.uint8)
        for j in range(x.shape[1]):
            rank = ranks[j][groups[:, :, None], groups[:, None, :]].reshape(-1, 10)
            rank.sort(axis=1)
            top = (x[order[j][query, rank[:, :4].T], j] - y[query, j]) / scale
            u, v = x[groups, j]/scale, y[groups, j]/scale
            own = (u-v).ravel()
            sums = u.sum(axis=1, keepdims=True)
            s = (sums - 10*v).ravel() - own
            t = ((u*u).sum(axis=1, keepdims=True)-2*v*sums+10*v*v).ravel() - own**2
            errors = backend["compressed"](top, own, s, t)
            g = gaps(top[0], top[1], own, s, t, errors[1][2])
            for arm in range(2):
                for i, z in enumerate((*errors[arm], g[arm])):
                    out[:, arm, i] += z.reshape(-1, 10).mean(axis=1)
    return (out/(2*x.shape[1])).reshape(-1, 5, 2, 4)


def crossfit(data):
    """Return weights and losses for all five folds, including the repeat-task control."""
    import numpy as np
    # Last axis: 3NN, 1NN, mean, paired gap. Only the other four blocks enter calibration.
    other = np.array([[j for j in range(5) if j != i] for i in range(5)])
    train = data[:, other].mean(axis=2)
    cal = np.stack([train[:, :, 0], .2*train[:, :, 0]+.8*train[:, :, 1], train[:, :, 1]], axis=2)
    _, one, avg, gap = np.moveaxis(cal, -1, 0)
    w = np.clip(np.divide(avg-one+gap, 2*gap, out=np.zeros_like(gap), where=gap>0), 0, 1)
    cols = {"w_"+rule:w[:, :, i] for i, rule in enumerate(ARMS)}
    for t, arm in enumerate(("heldout", "exposed")):
        _, one, avg, gap = np.moveaxis(data[:, :, t], -1, 0)
        for j, rule in enumerate(ARMS):
            z = w[:, :, j]
            cols[arm+"_using_"+rule] = (1-z)*avg + z*one - z*(1-z)*gap
    return cols


def rebuild():
    import numpy as np
    backend = runpy.run_path(str(HERE / "partition_compute.py"))
    nci = backend["NCI"]
    values, names, counts = nci["read"](nci["SOURCE"])
    tag, drugs, ordered = next(nci["panels"](values, names, counts))
    cells = sorted(ordered)
    check((tag, len(cells), len(drugs), backend["DRAWS"], backend["SEED"]) ==
          ("main", 51, 26, N, 20261227), "panel or randomization changed")
    sides = np.array([[[values[d, grid][pair[side]][c] for _, pair, d, grid, _ in drugs]
                       for c in cells] for side in (0, 1)], dtype=np.int64)
    default = np.array([[cells.index(c) for c in ordered]])
    refs = crossfit(group_moments(sides, default, backend))
    for key, arr in refs.items():
        np.testing.assert_allclose(arr[0], [float(r[key]) for r in primary()], rtol=0, atol=1e-9)

    rng = np.random.Generator(np.random.PCG64(backend["SEED"]))
    perms = np.array([rng.permutation(51) for _ in range(N)])
    data = np.concatenate([group_moments(sides, chunk, backend) for chunk in np.array_split(perms, 10)])
    # Verify the same partitions and baseline scores as the separate discrete-method check.
    for name, text in backend["summaries"](data[:, :, :, :3].mean(axis=1)).items():
        old, new = [list(csv.DictReader(io.StringIO(t))) for t in ((HERE/name).read_text(encoding="utf8"), text)]
        check(len(old) == len(new), name)
        for a,b in zip(old, new):
            for key in a:
                if key in ("measure","heldout","mixed"):
                    check(a[key] == b[key], name)
                else:
                    check(abs(float(a[key])-float(b[key])) < 1e-8, name)
    folds = crossfit(data)
    measures = {k:v.mean(axis=1) for k,v in folds.items()}
    measures["delta_w"] = measures["w_mixed"] - measures["w_heldout"]
    for arm in ("heldout", "exposed"):
        a, b = arm+"_using_heldout", arm+"_using_mixed"
        measures[arm+"_delta"] = measures[b] - measures[a]
        measures[arm+"_ratio_minus_one"] = measures[b]/measures[a]-1
    counts = (folds["heldout_using_mixed"] > folds["heldout_using_heldout"]).sum(axis=1)
    for i in range(6):
        measures["folds_worse_"+str(i)] = (counts==i).astype(float)
    s = io.StringIO()
    writer = csv.writer(s, lineterminator="\n")
    writer.writerow("measure,mean,p025,p25,p50,p75,p975,negative,zero,positive".split(","))
    for key, v in measures.items():
        writer.writerow([key, *(f"{x:.10f}" for x in (v.mean(), *np.quantile(v, [.025,.25,.5,.75,.975]))),
                         (v<0).sum(), (v==0).sum(), (v>0).sum()])
    return s.getvalue()


def report(text):
    stats = {}
    for row in csv.DictReader(io.StringIO(text)):
        name = row.pop("measure")
        signs = {k:int(row.pop(k)) for k in ("positive", "negative", "zero")}
        vals = {k:float(v) for k,v in row.items()}
        q = [vals[k] for k in ("p025", "p25", "p50", "p75", "p975")]
        check(name not in stats and all(map(math.isfinite, vals.values())) and q == sorted(q)
              and min(signs.values()) >= 0 and sum(signs.values()) == N, name)
        stats[name] = vals | signs
    def avg(k):
        return stats[k]["mean"]
    counts = [stats[f"folds_worse_{i}"]["positive"] for i in range(6)]
    check(sum(counts)==N and len(stats)==20 and all(
        avg(f"folds_worse_{i}")==x/N for i,x in enumerate(counts)), "fold counts")
    for arm in ("heldout", "exposed"):
        check(abs(avg(arm+"_using_mixed")-avg(arm+"_using_heldout")-avg(arm+"_delta"))<1e-8, arm)
        check(all(stats[arm+"_delta"][k]==stats[arm+"_ratio_minus_one"][k]
                  for k in ("positive","negative","zero")), "ratio signs")
    check(abs(avg("w_mixed")-avg("w_heldout")-avg("delta_w"))<1e-8, "weight difference")
    base = primary()
    c, m = (fmean(float(r["heldout_using_"+s]) for r in base) for s in ARMS[:2])
    worse = sum(float(r["heldout_using_mixed"])>float(r["heldout_using_heldout"]) for r in base)
    ratio = stats["heldout_ratio_minus_one"]
    lines = [
        "# H014 · 换一批分组，按重叠选权仍有代价吗？", "",
        f"**在未见组合上，{N:,} 次随机分组里有 {ratio['positive']:,} 次按重叠选权的总体 MSE 更高，"
        f"{ratio['negative']:,} 次更低。** 其中仅 {counts[5]:,} 次五个测试组的 MSE 全部升高。"
        "一个分组方案下，部分折次表现更好和总体误差更大可以同时发生。", "",
        f"这是看到[原分组](../results/weight_folds.csv)结果后追加的检验。原分组总体 MSE 为 "
        f"{c:.4f} 和 {m:.4f}（{m/c-1:+.2%}），五折中有 {worse} 折升高。"
        "本分析沿用[权重方案](../weight_protocol.md)，每次重新划分 NCI 主面板，"
        "在其余四组上分别选出严格留出权重与 80% 重叠权重，逐一到第五组计分。"
        "每次都重新调权。所有方向、药物及训练子集在组内等权。测试组不参与本折选权。", "",
        f"单近邻在组合预测中的权重由平均 {avg('w_heldout'):.4f} 升至 {avg('w_mixed'):.4f}。"
        f"五折平均权重在 {stats['delta_w']['positive']:,} 次划分中升高。"
        "这里先用每折自己的权重计分，不能拿平均权重代替各折权重。", "",
        "| 测试任务 | 按严格留出选权的平均 MSE | 按重叠选权的平均 MSE | 两个平均 MSE 之比减一 |",
        "| --- | ---: | ---: | ---: |",
    ]
    tasks = (("heldout","未见组合"),("exposed","已见组合再测"))
    for arm, label in tasks:
        a, b = (avg(arm+"_using_"+s) for s in ARMS[:2])
        lines.append(f"| {label} | {a:.6f} | {b:.6f} | {b/a-1:+.2%} |")
    lines += ["", "下表先在每次划分内对五折 MSE 求平均，再以按严格留出选权的结果为分母，取比值减一。"
              "正值表示按 80% 重叠选权误差更高。", "",
              "| 测试任务 | 升 / 平 / 降 | 平均 | P2.5 | P25 | P50 | P75 | P97.5 |",
              "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for arm, label in tasks:
        r = stats[arm+"_ratio_minus_one"]
        q = " | ".join(f"{r[k]:+.2%}" for k in ("mean","p025","p25","p50","p75","p975"))
        lines.append(f"| {label} | {r['positive']:,} / {r['zero']:,} / {r['negative']:,} | {q} |")
    lines += ["", "未见组合中，每次划分有多少个测试组的 MSE 升高？", "",
              "| 升高组数 | 0 | 1 | 2 | 3 | 4 | 5 |", "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
              "| 划分次数 | " + " | ".join(f"{x:,}" for x in counts) + " |", "",
              "沿用[前一次模拟](partitions.md)的 51 个细胞系、26 列、双方向、固定种子和 10,000 次随机排列。"
              "每次末位舍去一个，五组各十个，对八标签的 45 个子集精确求平均。药物和实验号仍共用。"
              "分位数描述同一面板的分组敏感性，不能当作跨研究置信区间。"
              "这里只比较两种调权目标，不能说明混合预测优于三近邻。", "",
              "第一条从[紧凑汇总](weight_partitions.csv)核对报告。第二条另用 NumPy 从 NCI 原件重建分组与折次，"
              "比对固定组的三种权重和六种测试误差，并复核此前单方法模拟的统计量及赢家计数。", "",
              "~~~powershell", "python -B -X utf8 propositions/H014-replicate-generalization/nci60/weight_partitions.py --check",
              "python -B -X utf8 propositions/H014-replicate-generalization/nci60/weight_partitions.py --source --check",
              "~~~", ""]
    return "\n".join(lines)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    csv_path = HERE / "weight_partitions.csv"
    text = rebuild() if args.source else csv_path.read_text(encoding="utf8")
    outputs = {HERE/"weight_partitions.md":report(text)}
    if args.source:
        outputs[csv_path] = text
    for path, content in outputs.items():
        if args.check:
            check(path.read_text(encoding="utf8")==content, path.name+" differs")
        else:
            path.write_text(content, encoding="utf8", newline="\n")
    print("NCI weight partitions", "verified" if args.check else "written")
