"""Rebuild the PRISM report from small checked-in summaries using only the Python standard library."""
import argparse
import csv
import math
import runpy
from collections import defaultdict
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
EX = runpy.run_path(str(HERE / "extract.py"))
require = EX["require"]
MODELS = ("3NN", "1NN", "mean")
CELLS = set(product((1, 2, 3), (4, 8), MODELS))


def weighted(values, weights):
    return math.fsum(v*w for v, w in zip(values, weights, strict=True)) / sum(weights)


def rows(filename):
    with (HERE / filename).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def read():
    require(EX["digest"]((HERE / "protocol.md").read_text(encoding="utf8")) == EX["PROTOCOL"], "Protocol")
    meta, = rows("coverage.csv")
    meta = {k: int(v) for k, v in meta.items()}
    manifest = {}
    for r in rows("panels.csv"):
        key = r["design"], r["panel"]
        n = int(r["complete"])
        require(key not in manifest and n//10 == int(r["blocks"]) and n//10*10 == int(r["used"]), "Counting")
        manifest[key] = r
    base = {p for (d, p), r in manifest.items() if d == "main" and int(r["blocks"])}
    require(len(base) == 9 and meta["main_cells"] == 450, "Unexpected panel universe")
    data = defaultdict(dict)
    for r in rows("errors.csv"):
        d, p, i, k, m = r["design"], r["panel"], int(r["source"]), int(r["k"]), r["model"]
        b = int(r["blocks"])
        a, f = (float(r[col + "_mse"]) for col in ("heldout", "exposed"))
        require(all(math.isfinite(t) and t >= 0 for t in (a, f)), "Invalid MSE")
        if d == "first":
            require(p == "PREP001" and b == 1, "Diagnostic group")
        elif d.startswith(("exclude_", "mfi_exclude_")):
            test = d.split("exclude_")[1]
            require(test in base and p in base and p != test and b <= int(manifest["main", p]["blocks"]),
                    "Panel reuse in leave-one-out selection")
        else:
            require(b == int(manifest[d, p]["blocks"]), "Mismatched block count")
        key = (i, k, m)
        require(b > 0 and key not in data[d, p], "Empty or duplicated entry")
        data[d, p][key] = b, a, f, a + (k/10)*(f-a)
    for key, vals in data.items():
        require(set(vals) == CELLS and len({v[0] for v in vals.values()}) == 1, "Incomplete panel")
        for i in (1, 2, 3):
            require(vals[i, 4, "1NN"][2] == vals[i, 8, "1NN"][2], "Self must be the first neighbor")
    require(all(((d, p) in data) == bool(int(r["blocks"])) for (d, p), r in manifest.items()), "Coverage")
    require({d for d, _ in data} >= {"first", *("exclude_"+p for p in base)}, "Missing fold")
    require({(d, p, v[1,8,"mean"][0]) for (d,p),v in data.items() if d.startswith("exclude_")} ==
            {(d[4:], p, v[1,8,"mean"][0]) for (d,p),v in data.items() if d.startswith("mfi_exclude_")},
            "Different MFI calibration groups")
    for p in base:
        for field in ("members_sha256", "drugs_sha256", "blocks"):
            require(manifest["common", p][field] == manifest["mfi", p][field], "Endpoint mismatch")
        require(data["common", p] == data["main", p], "Published and MFI scopes now differ")
    return data, manifest, meta


def panels(data, design):
    return sorted(p for d, p in data if d == design)


def average(data, design="main", include=None, source=None, equal=False):
    keys = panels(data, design) if include is None else include
    require(keys and len(set(keys)) == len(keys), "Empty or duplicated panel")
    out = {}
    for k, m in product((4, 8), MODELS):
        values = [data[design, p][i, k, m] for p in keys for i in ((1, 2, 3) if source is None else (source,))]
        w = [1 if equal else v[0] for v in values]
        out[k, m] = tuple(weighted([v[j] for v in values], w) for j in (1, 2, 3))
    return out


def groups(data, d, names):
    return sum(data[d, p][1, 8, "mean"][0] for p in names)


def choose(losses, arm=0):
    return min(MODELS, key=lambda m: losses[8, m][arm])


def ratio(s, arm=0):
    return s[8, "1NN"][arm] / s[8, "mean"][arm] - 1


def folds(data, disjoint):
    out = []
    names = panels(data, "main")
    for p in names:
        d = "exclude_"+p if disjoint else "main"
        valid = [q for q in panels(data, d) if q != p]
        train = average(data, d, valid)
        test = average(data, include=[p])
        a, b = [choose(train, arm) for arm in (0, 2)]
        out.append((p, groups(data, d, valid), groups(data, "main", [p]), a, b, test[8, a][0], test[8, b][0]))
    return out


def report():
    data, inventory, meta = read()
    scores = average(data)
    main = panels(data, "main")
    extra = panels(data, "extension")
    n = groups(data, "main", main)
    plates = {p: int(r["complete"]) for (d, p), r in inventory.items() if d == "main"}
    require(len(plates) == 13 and n == 93 and not panels(data, "cross"), "Updated primary or cross-panel scope")
    lines = [
        "# H014 · PRISM 上，直接沿用同组合的另一次读数可靠吗？", "",
        f"**预测未见组合，单近邻比均值法多出 {ratio(scores):.2%} 的 MSE。即使训练集保证含有同组合，"
        f"单近邻仍多出 {ratio(scores, 1):.2%}。** 在此数据上，重叠降低近邻误差，但没有使它成为最佳方法。",
        "", "[计算前的判断与选择规则](protocol.md) · [原始数据与方法](README.md) · [逐板计数](panels.csv) · [误差表](errors.csv)",
        "", "## 固定 eLife 选出的两条规则", "",
        f"以发布的逐重复 log₂ 倍数变化为主终点。对 {len(plates)} 块板各自按标识预选 26 个药物位置，"
        f"其中 {len(main)} 块有完整十细胞系组，共 {n} 组、{n*260:,} 个药物与细胞系组合，"
        f"覆盖 {meta['main_cells']} 个不同细胞系。每组内轮换三个重复作训练来源、另外两个分别计分。"
        "跨板有细胞系复用。均方误差按组合等权。", "",
        "十个候选、八个标签。A 是 eLife 严格留出选出的均值法，B 是其允许重叠选出的单近邻。"
        "只以首行检验 B 对 A 的相对变化是否大于零。这里支持该方向。", "",
        "| 任务 | A 的 MSE | B 的 MSE | B/A−1 | B 较差的板数 |", "| --- | ---: | ---: | ---: | ---: |"]
    for label, arm in (("未见组合", 0), ("均匀抽样", 2), ("已见组合再测", 1)):
        worse = sum(ratio(average(data, include=[p]), arm) > 0 for p in main)
        lines.append(f"| {label} | {scores[8,'mean'][arm]:.6f} | {scores[8,'1NN'][arm]:.6f} | "
                     f"{ratio(scores, arm):+.2%} | {worse}/{len(main)} |")
    lines += ["", "## 如果在 PRISM 自己选方法", "",
              "| 标签数 | 方法 | 严格留出 | 均匀抽样 | 强制重叠 |", "| ---: | --- | ---: | ---: | ---: |"]
    for k, m in product((4, 8), MODELS):
        c, f, mix = scores[k, m]
        lines.append(f"| {k} | {m} | {c:.6f} | {mix:.6f} | {f:.6f} |")
    c, _, mix = scores[8, "3NN"]
    gain = scores[4, "3NN"][0]-c
    names = {"mean": "均值法", "1NN": "单近邻", "3NN": "三近邻"}
    a, b = (names[choose(scores, arm)] for arm in (0, 2))
    choice = f"均选{a}" if a == b else f"分别选{a}和{b}"
    lines += ["", f"八标签时严格留出和均匀抽样{choice}。"
              f"三近邻低估 {c-mix:.6f}（{1-mix/c:.2%}），严格留出从四个标签增加至八个的改善为 {gain:.6f}。"
              "误差低估与改变赢家是两件事。四标签时 eLife 两种规则均选三近邻，按规则迁移的选择代价为零。",
              "", "## 同一批组合换终点，另换药物面板", "",
              "| 口径 | 组数 | 未见 A | 未见 B | 未见 B/A−1 | 再测 B/A−1 | 严格 / 均匀最优 |",
              "| --- | ---: | ---: | ---: | ---: | ---: | --- |"]
    for label, d, equal, source in [("主面板按板等权", "main", True, None), ("MFI 共同组的发布终点", "common", False, None),
                                   ("同板 MFI 对照归一化", "mfi", False, None), ("后续不重用药物的面板", "extension", False, None),
                                   *((f"只用 X{i} 训练", "main", False, i) for i in (1, 2, 3))]:
        t = average(data, d, equal=equal, source=source)
        lines.append(f"| {label} | {groups(data, d, panels(data,d))} | {t[8,'mean'][0]:.6f} | {t[8,'1NN'][0]:.6f} | "
                     f"{ratio(t):+.2%} | {ratio(t,1):+.2%} | {choose(t)} / {choose(t,2)} |")
    n_ext = sum(d == "extension" for d, _ in inventory)
    absent = "、".join(f"{p}（{v}）" for p, v in sorted(plates.items()) if v < 10)
    leave = [ratio(average(data, include=[x for x in main if x != p])) for p in main]
    lines += ["", f"主板中不足十个完整细胞系的有 {absent}。依次去掉一块可评分主板，未见任务 B/A−1 的范围为"
              f" {min(leave):+.2%} 至 {max(leave):+.2%}。后续 {n_ext} 个面板有 {len(extra)} 个可评分，共"
              f" {groups(data, 'extension', extra)*260:,} 个组合、{meta['extension_cells']} 个不同细胞系。"
              "这些面板与主面板不共享入选药物标识，但仍共享板和细胞系。", "",
              f"每板取两列拼接的跨板面板只有 {inventory['cross','cross']['complete']} 个完整细胞系，按方案无法计算。"
              "同板 MFI 归一化保留全部主组。它不跨重复估计参数，但仍使用发布终点选出的完整样本，"
              "且两种终点的调整步骤不同，差异不能单独归因给 ComBat。",
              "", "## 先在其他板上选方法，再预测留出板的未见组合", "",
              "每次留出一个完整主面板，其余主面板决定选法。后一种设计从用于选择的各面板中先排除待评分的全部细胞系再分组。"
              "两种选法都在留出板相同标签集合上重新预测，误差按测试组数加权。", "",
              "| 待测板 | 测试组数 | 其余板组数 | 严格 / 均匀选择 | 再去同细胞后组数 | 严格 / 均匀选择 |",
              "| --- | ---: | ---: | --- | ---: | --- |"]
    plain, separate = folds(data, False), folds(data, True)
    for a, b in zip(plain, separate):
        lines.append(f"| {a[0]} | {a[2]} | {a[1]} | {a[3]} / {a[4]} | {b[1]} | {b[3]} / {b[4]} |")
    for label, fold in (("只留板", plain), ("留板且排除同细胞系", separate)):
        a, b = [weighted([row[j] for row in fold], [row[2] for row in fold]) for j in (5, 6)]
        lines += ["", f"{label}时，两种规则有 {sum(row[3]!=row[4] for row in fold)}/{len(fold)} 次选择不同。"
                  f"对应的未见组合 MSE 分别为 {a:.6f} 和 {b:.6f}，按允许重叠选法相对变化为 {b/a-1:+.2%}。"]
    lines += ["", "因此，固定从另一个面板带来的两种方法并比较，与在 PRISM 内按两种条件重新选方法，"
              "给出不同答案。仅前者出现较大差距。另见[允许连续调权后的留板复算](../results/weights.md)。"
              "项目未重做发布方的联合校正，也未独立收集新数据。"]
    return "\n".join(lines)+"\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    EX["save"]("report.md", report(), args.check)
    print("PRISM offline report", "verified" if args.check else "written")
