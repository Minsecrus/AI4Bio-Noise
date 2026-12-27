"""Post-hoc partition analysis. Offline summaries only unless --source is supplied."""
import argparse
import csv
import io
import math
import runpy
from pathlib import Path
from statistics import fmean, pvariance

HERE = Path(__file__).resolve().parent
MODELS = ("3NN", "1NN", "mean")
ARMS = ("heldout", "exposed", "mixed")
DRAWS = 10_000
FILES = ("partition_exact.csv", "partition_draws.csv", "partition_winners.csv")


def require(test, why):
    if not test:
        raise ValueError(why)


def rows(text):
    return list(csv.DictReader(io.StringIO(text)))


def read(name):
    return (HERE / name).read_text(encoding="utf8")


def decode(files):
    cells = [r["cell_id"] for r in rows(read("groups.csv")) if r["design"] == "main"]
    records = rows(files[FILES[0]])
    require(len(records) == 52 and len(set(cells)) == 51 and
            {r["omitted"] for r in records} == {"random", *cells}, "omitted cells")
    exact = {}
    for r in records:
        values = {key: float(v) for key, v in r.items() if key != "omitted"}
        require(set(values) == {f"{a}_{m}" for a in ARMS[:2] for m in MODELS} and all(
            0 < x < math.inf for x in values.values()), "MSE columns or values")
        for m in MODELS:
            values["mixed_"+m] = (values["heldout_"+m] + 4*values["exposed_"+m])/5
        exact[r["omitted"]] = values
    target = exact.pop("random")
    for key, x in target.items():
        require(abs(fmean(r[key] for r in exact.values()) - x) < 1e-8,
                "marginal MSE differs from mean of conditional MSEs")

    stats = {}
    for r in rows(files[FILES[1]]):
        key = r.pop("measure")
        require(key not in stats, "duplicate measure")
        signs = {name: int(r.pop(name)) for name in ("negative", "zero", "positive")}
        require(sum(signs.values()) == DRAWS and min(signs.values()) >= 0, "draw counts")
        row = {name: float(v) for name, v in r.items()}
        quantiles = [row[x] for x in ("p025", "p25", "p50", "p75", "p975")]
        require(sorted(quantiles) == quantiles and row["sd"] > 0 and
                all(math.isfinite(v) for v in row.values()), "simulation moments")
        stats[key] = row | signs
    require(len(stats) == 21, "missing draws")
    for key, x in target.items():
        r = stats[key]
        require(abs(r["mean"] - x) < 5*r["sd"]/math.sqrt(DRAWS), "simulation check "+key)
    for a in ARMS:
        for m in ("mean", "3NN"):
            gap = stats[a+"_1NN-minus-"+m]
            ratio = stats[a+"_1NN-over-"+m]
            require(all(gap[s] == ratio[s] for s in ("negative", "zero", "positive")), "signs")
            require(abs(stats[a+"_1NN"]["mean"] - stats[a+"_"+m]["mean"] -
                        gap["mean"]) < 1e-8, "mean gap")
    transitions = rows(files[FILES[2]])
    wins = {(r["heldout"], r["mixed"]): int(r["count"]) for r in transitions}
    require(len(transitions) == 9 and set(wins) == {(a,b) for a in MODELS for b in MODELS}
            and min(wins.values()) >= 0 and sum(wins.values()) == DRAWS, "winner matrix")
    for i, a in enumerate(("heldout", "mixed")):
        one_wins = sum(n for key, n in wins.items() if key[i] == "1NN")
        vs_mean, vs_three = (stats[a+"_1NN-minus-"+m]["negative"] for m in ("mean", "3NN"))
        require(max(0, vs_mean+vs_three-DRAWS) <= one_wins <= min(vs_mean, vs_three),
                "winner counts incompatible with pairwise comparisons")
    return target, exact, stats, wins


def report(files):
    target, exact, stats, wins = decode(files)
    def rel(data, alt="mean"):
        return data["heldout_1NN"]/data["heldout_"+alt]-1

    def gap(data):
        return data["heldout_1NN"]-data["heldout_mean"]

    ratio = stats["heldout_1NN-over-mean"]
    sim_gap = stats["heldout_1NN-minus-mean"]
    # Law of total variance for the MSE difference, never the per-partition ratio.
    between = pvariance(gap(r) for r in exact.values())
    total = sim_gap["sd"]**2
    lines = [
        "# H014 · NCI HTS384 的方法排序对分组有多敏感？", "",
        "看过[主分组和备用分组](report.md)方向相反后追加的检验。"
        "沿用 51 个完整细胞系、26 种药物、8 个标签和两个方向，在两个方向与所有药物上共用分组。"
        "每次取五组，每组十个，末位一个不用。[补充方案](partition_protocol.md)记录了统计口径。", "",
        f"**转用 eLife 选出的两种规则，结论受分组影响。** 在未见组合上，"
        f"单近邻的预期 MSE 比均值高 {rel(target):.2%}。但在 {DRAWS:,} 次随机重排中，"
        f"有 {ratio['negative']:,} 次单近邻胜过均值。"
        f"在 NCI 内部直接比较三种方法时，{wins['3NN','1NN']:,} 次从严格留出的三近邻换成均匀抽取的单近邻。"
        "后一个现象在这份面板上更稳定。", "",
        "## 所有划分的精确平均", "",
        "固定一个被保留的查询。与它同组的九个细胞系是从其余 50 个中均匀选出的。"
        "其中再均匀取八个，得到的每个八元子集等可能。强制重叠时固定自身，从其余候选取七个，同理。"
        "各查询保留概率相同，所以先对条件训练子集取期望，再对 51 个查询平均，正好等于随机分组的期望 MSE。"
        "各查询的误差可以相关。组内均匀抽取的命中概率始终是 8/10。", "",
        "| 评价 | 3NN | 1NN | 均值 | 1NN 减均值 | 1NN 相对均值 | 最低 |",
        "| --- | ---: | ---: | ---: | ---: | ---: | --- |",
    ]
    for a, name in zip(ARMS, ("严格留出", "强制重叠", "组内均匀")):
        errs = {m:target[a+"_"+m] for m in MODELS}
        b, m = errs["1NN"], errs["mean"]
        lines.append(f"| {name} | {errs['3NN']:.6f} | {b:.6f} | {m:.6f} | {b-m:+.6f} | "
                     f"{b/m-1:+.2%} | {min(errs, key=errs.get)} |")
    lines += [
        "", f"上表先对 MSE 求期望，再取比值减一。若改在 NCI 这份面板内部选方法，"
        f"单近邻对严格留出下最佳的三近邻高 {rel(target,'3NN'):.2%}。"
        "这是用同一面板重排比较三种方法，没有留出另一份独立数据评估选法。", "",
        "## 是末位没入组的那个细胞系造成的吗？", "",
        f"依次固定舍去一个细胞系，精确平均剩下 50 个的所有分组。51 个条件下，"
        f"单近邻相对均值的严格留出差异有 {sum(rel(r)>0 for r in exact.values())} 个为正，"
        f"范围为 {min(map(rel,exact.values())):+.2%} 至 {max(map(rel,exact.values())):+.2%}。"
        "对应的 51 个条件 MSE 等权平均，复原上表每个数值列的基础 MSE。", "",
        "| 分组 | 末位 | 实际分组下的相对变化 | 固定同一末位再平均其余分组 |",
        "| --- | --- | ---: | ---: |",
    ]
    for design, label in (("main", "主方案"), ("alternate", "换分组种子")):
        tail, = [r for r in rows(read("groups.csv")) if r["design"] == design and r["block"] == "tail"]
        saved = [r for r in rows(read("errors.csv")) if r["design"] == design and r["k"] == "8"]
        require(len(saved) == 30, "existing reference partitions")
        ref = {"heldout_"+m: fmean(float(r["heldout_mse"]) for r in saved if r["method"] == m)
               for m in MODELS}
        lines.append(f"| {label} | {tail['cell_name']} | {rel(ref):+.2%} | {rel(exact[tail['cell_id']]):+.2%} |")
    lines += [
        "", "对**单近邻 MSE 减去均值法 MSE** 的有符号差值应用全方差公式。"
        f"条件期望在 51 个末位之间的总体方差为 {between:.3f}。"
        f"全部随机分组的总方差用模拟估计为 {total:.3f}，前者约占 {between/total:.2%}。"
        "其余变异来自固定末位后如何分组。这个分解限于差值，不适用于比值或翻转次数。", "",
        "## 随机分组时每一种结果多常见", "",
        f"固定种子模拟 {DRAWS:,} 次，组内 45 个训练子集全部计算。"
        "正值表示单近邻误差较高，百分比为每次划分内的 MSE 比减一，分位数只刻画划分差异。", "",
        "| 严格留出时 1NN 相对 | 胜 / 平 / 负 | 平均 | P2.5 | P25 | P50 | P75 | P97.5 |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for m in ("mean", "3NN"):
        r = stats["heldout_1NN-over-"+m]
        q = " | ".join(f"{r[name]:+.2%}" for name in ("mean","p025","p25","p50","p75","p975"))
        lines.append(f"| {m} | {r['negative']:,} / {r['zero']:,} / {r['positive']:,} | {q} |")
    lines += [
        "", "同一划分下左列为严格留出的最低误差方法，后三列为组内均匀抽取的最低误差方法，各格为次数。", "",
        "| 严格留出 ＼ 组内均匀 | 3NN | 1NN | 均值 |", "| --- | ---: | ---: | ---: |",
    ]
    for m in MODELS:
        lines.append(f"| {m} | " + " | ".join(f"{wins[m,n]:,}" for n in MODELS) + " |")
    lines += [
        "", f"模拟的严格留出 MSE 差均值为 {sim_gap['mean']:+.4f}，精确值为 {gap(target):+.4f}。"
        f"模拟均值的计算标准误约为 {sim_gap['sd']/math.sqrt(DRAWS):.4f}。"
        "固定面板的多次重排不能提供对新研究的抽样置信区间。", "",
        "## 复算", "",
        "在仓库根目录执行。第一条用标准库检查[精确期望](partition_exact.csv)、"
        "[模拟汇总](partition_draws.csv)、[选法计数](partition_winners.csv)及报告。"
        "第二条从[原件](protocol.md)重建三张表，需要 NumPy 和本地源文件。去掉 --check 可重建相应结果。", "",
        "~~~powershell", "python -B -X utf8 propositions/H014-replicate-generalization/nci60/partitions.py --check",
        "python -B -X utf8 propositions/H014-replicate-generalization/nci60/partitions.py --source --check", "~~~", "",
        "[计算后端](partition_compute.py)用整数距离稳定排序，复用[次序统计量公式](../external/README.md)算精确期望。"
        "模拟中近邻方法只需查看前四个邻居。严格留出相当于从其他九个细胞系中去掉一个，"
        "前三个全保留有六种情况，另外三种分别由第四个替补。强制重叠相当于保留自身再去掉两个其他候选，"
        "入选的两个最近邻居在原排序中的位置为 (1,2)、(1,3)、(2,3)、(1,4)、(2,4)、(3,4)，"
        "分别出现 21、6、6、1、1、1 次。"
        "均值法按残差和与平方和直接计算。两份固定分组另与原[穷举计算](compute.py)核对。"
        "模拟汇总中 over 表示比值减一，minus 表示相减，sd 是划分间的样本标准差。",
    ]
    return "\n".join(lines)+"\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--source", nargs="?", const="default", help="use cached NCI data or specify a CSV path")
    args = parser.parse_args()
    if args.source:
        backend = runpy.run_path(str(HERE / "partition_compute.py"))
        files = backend["rebuild"](None if args.source == "default" else Path(args.source))
    else:
        files = {f: read(f) for f in FILES}
    result = report(files)
    outputs = dict(files) if args.source else {}
    outputs["partitions.md"] = result
    for name, text in outputs.items():
        if args.check:
            require(read(name) == text, name + " differs")
        else:
            (HERE / name).write_text(text, encoding="utf8", newline="\n")
    print("NCI-60 partitions", "from source" if args.source else "offline", "verified" if args.check else "written")


if __name__ == "__main__":
    main()
