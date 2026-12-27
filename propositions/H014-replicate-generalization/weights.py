"""Offline H014 cross-fitting and moment checks. --source rebuilds gaps using NumPy."""
import argparse
import csv
import hashlib
import io
import math
import runpy
from pathlib import Path
from typing import NamedTuple

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
PROTOCOL = "be49bb2da423ec885810de9382d721a2bb67a9ab4f0e7c26c529a183ee011ae5"
LABELS = {"elife": "eLife", "gdsc": "GDSC", "nci": "NCI HTS384", "prism": "PRISM", "prism_mfi": "PRISM 同组 MFI"}
PANELS = ("prism", "nci", "gdsc", "prism_mfi")
METHODS = ("mean", "1NN", "3NN")
SCENARIOS = ("heldout", "mixed", "exposed")


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def load_base():
    require(hashlib.sha256((HERE/"weight_protocol.md").read_text(encoding="utf8").encode()).hexdigest()
            == PROTOCOL, "Weight protocol changed")
    s = runpy.run_path(str(HERE/"selection.py"))
    g = s["G"]
    n = runpy.run_path(str(HERE/"nci60/analyze.py"))
    p = runpy.run_path(str(HERE/"prism/analyze.py"))
    base = {}
    def add(key, groups, fn):
        require(key not in base and groups > 0, "Duplicate or empty unit")
        base[key] = groups, tuple(tuple(fn(m, arm) for m in METHODS) for arm in (0, 1))
    source = s["source"]()
    add(("elife", "", "1"), 1, lambda m, a: source[m, 8][a])
    external, _ = g["load"]()
    for block in g["blocks"]("H014"):
        scores = g["values"](external, "ln", subset=[block])
        add(("gdsc", "", str(block)), 1, lambda m, a: scores[m, 8][("clean", "seen")[a]])
    count, _, scores = n["load"]()["main"]
    for block in range(1, count//10+1):
        add(("nci", "", str(block)), 1, lambda m, a: n["risk"](scores, m, a, block=block))
    raw, _, _ = p["read"]()
    for d, unit in sorted(raw):
        if d not in ("main", "mfi") and not d.startswith(("exclude_", "mfi_exclude_")):
            continue
        scores = p["average"](raw, d, [unit])
        key = "prism_mfi" if d.startswith("mfi") else "prism", d.split("exclude_")[-1] if "exclude_" in d else "", unit
        add(key, p["groups"](raw, d, [unit]), lambda m, a: scores[8, m][a])
    return base


class Risk(NamedTuple):
    mean: float
    one: float
    three: float
    gap: float

    def at(self, w):
        require(0 <= w <= 1, "Not a convex combination")
        return (1-w)*self.mean + w*self.one - w*(1-w)*self.gap

    def best(self):
        return max(0., min(1., (self.mean-self.one+self.gap)/(2*self.gap))) if self.gap else 0.

    def winner(self):
        return min(("3NN", "1NN", "mean"), key=self.score)

    def score(self, model):
        return self[METHODS.index(model)]


def average(items):
    """Average risk coefficients, never the optimizers or relative changes."""
    weights, risks = zip(*items)
    return Risk(*(math.fsum(n*x for n, x in zip(weights, xs))/sum(weights) for xs in zip(*risks)))


def mix(arms):
    clean, exposed = arms
    return clean, average([(1, clean), (4, exposed)]), exposed


def read(base, text):
    units = {}
    for row in csv.DictReader(io.StringIO(text)):
        key = row["panel"], row["excluded"], row["unit"]
        require(key in base and key not in units, "Unknown or repeated prediction gap")
        n, scores = base[key]
        require(int(row["groups"]) == n and (not key[1] or key[1] != key[2]), "Inconsistent calibration fold")
        arms = tuple(Risk(*values, float(row[name+"_gap2"]))
                     for name, values in zip(("heldout", "exposed"), scores))
        for r in arms:
            require(all(0 <= x < math.inf for x in r)
                    and abs(r.mean+r.one-r.gap) <= 2*math.sqrt(r.mean*r.one)+1e-10, "Impossible joint losses")
        units[key] = n, mix(arms)
    require(units.keys() == base.keys(), "Missing prediction gaps")
    return units


def pool(parts):
    require(parts, "No calibration units")
    return (sum(n for n, _ in parts),
            tuple(average([(n, arms[i]) for n, arms in parts]) for i in range(3)))


def main_units(units, panel):
    return {unit: v for (d, omit, unit), v in units.items() if d == panel and not omit}


def check_moments(units):
    expected = {"elife": 1, "gdsc": 71, "nci": 5, "prism": 93, "prism_mfi": 93}
    moments = {}
    with (OUT/"direct_moments.csv").open(encoding="utf8", newline="") as f:
        for row in csv.DictReader(f):
            panel = row["panel"]
            n, (clean, _, hit) = pool(list(main_units(units, panel).values()))
            require(n == int(row["groups"]) == expected[panel] and panel not in moments, "Moment sample")
            v, t, h = (float(row[k]) for k in ("V", "T", "H"))
            require(v > 0 and abs(t) <= v and h >= 0, "Invalid centered moments")
            # n=10, k=8. V and T use divisor 9. All ordered pairs are weighted symmetrically.
            for a, b in [(clean.mean, h+.925*v+.2*t), (hit.mean, h+.925*v-.05*t),
                         (hit.one, h+1.8*(v-t)), (hit.gap, .875*v),
                         (hit.one-hit.mean, .875*(v-2*t)), (hit.best(), max(0, t/v))]:
                require(math.isclose(a, b, rel_tol=1e-10, abs_tol=2e-10), "Direct moment mismatch: "+panel)
            moments[panel] = (v, t, hit)
    require(moments.keys() == expected.keys(), "Incomplete moments")
    return moments


class Fold(NamedTuple):
    unit: str
    groups: int
    calibration: int
    weights: tuple
    scores: tuple
    choices: tuple


def calibration_splits(units, panel):
    """Yield the calibration and test losses separately, before selecting any weight."""
    tests = main_units(units, panel)
    require(len(tests) == {"prism": 9, "prism_mfi": 9, "gdsc": 71, "nci": 5}[panel], "Held-out units")
    for unit, (n, scores) in tests.items():
        # PRISM recomputes training groups after deleting the scored cells of the held-out plate.
        omit = unit if panel.startswith("prism") else ""
        training = [v for (d, o, name), v in units.items() if d == panel and o == omit and name != unit]
        yield unit, pool(training), (n, scores)


def folds(units, panel):
    for unit, (count, train), (n, scores) in calibration_splits(units, panel):
        yield Fold(unit, n, count, tuple(r.best() for r in train), scores,
                   tuple(r.winner() for r in train[:2]))


def evaluate(folds, arm, key):
    total = sum(f.groups for f in folds)
    return math.fsum(f.groups*key(f, f.scores[arm]) for f in folds)/total


def summary(folds):
    values = {}
    for arm in (0, 2):
        values[arm] = [evaluate(folds, arm, lambda f, r: r.at(f.weights[j])) for j in range(3)]
        values[arm] += [evaluate(folds, arm, lambda f, r: r.score(m)) for m in METHODS]
    discrete = [evaluate(folds, 0, lambda f, r: r.score(f.choices[j])) for j in (0, 1)]
    return values, discrete


def csv_folds(runs):
    stream = io.StringIO()
    out = csv.writer(stream, lineterminator="\n")
    out.writerow(["panel", "test_unit", "test_groups", "calibration_groups",
                  *("w_"+s for s in SCENARIOS),
                  *(a+"_using_"+s for a in ("heldout", "exposed") for s in SCENARIOS),
                  "choice_heldout", "choice_mixed", "heldout_by_choice_heldout", "heldout_by_choice_mixed"])
    for panel, runs_by_panel in runs.items():
        for f in runs_by_panel:
            losses = [f.scores[a].at(w) for a in (0, 2) for w in f.weights]
            out.writerow([panel, f.unit, f.groups, f.calibration,
                          *(f"{x:.12f}" for x in (*f.weights, *losses)), *f.choices,
                          *(f"{f.scores[0].score(m):.12f}" for m in f.choices)])
    return stream.getvalue()


def mean_weight(rows, j):
    return math.fsum(f.groups*f.weights[j] for f in rows)/sum(f.groups for f in rows)


def change(rows, arm):
    a, b = (evaluate(rows, arm, lambda f, r: r.at(f.weights[i])) for i in (0, 1))
    worse = sum(f.scores[arm].at(f.weights[1]) > f.scores[arm].at(f.weights[0]) for f in rows)
    return a, b, b/a-1, worse


def crossing(rows):
    # Fix both calibrated rules. Only vary the downstream fraction of repeat queries.
    a, b, *_ = change(rows, 0)
    c, d, *_ = change(rows, 2)
    x, y = b-a, d-c
    return x/(x-y) if x*y < 0 else None


def report(runs, moments):
    a, b, effect, worse = change(runs["prism"], 0)
    directions = {p: (change(r, 0), change(r, 2)) for p, r in runs.items()}
    lines = [
        "# H014 · 模型排名没变，调出的权重会变吗？", "",
        f"**PRISM 上，两种验证都选均值法。允许在均值和单近邻间连续调权后，"
        f"用 80% 重叠验证选权，预测未见组合的 MSE 从 {a:.6f} 变为 {b:.6f}（{effect:+.2%}）。** "
        f"九个留出板中，{worse} 个误差升高。改为预测已见组合的另一次读数，同样两套权重的相对差变为 "
        f"{directions['prism'][1][2]:+.2%}。", "",
        "[事后方案](../weight_protocol.md) · [每折权重和误差](weight_folds.csv) · "
        "[预测差平方](prediction_gaps.csv) · [原表直接复算的矩](direct_moments.csv) · [H014 总览](../README.md)", "",
        "## 训练和计分分开", "",
        "每次用十个候选中的八个标签，预测值取训练均值加上 w 倍的“单近邻预测减去训练均值”。"
        "w 为零时只用均值，w 为一时只用单近邻。对于同一训练子集，两个预测用完全相同的标签，"
        "相似度只由其余 25 列确定。穷举 45 个子集，先计每个预测的平方误差，再按查询是否入选分别平均。", "",
        "- [PRISM](../prism/report.md) 每次留出一个来源板。从其余板的完整名单删除所有参与该板计分的细胞系，再重分组。"
        "九折共 93 组、24,180 个组合。每折只用其他板选权，留出板自己的八个标签用于形成预测。"
        "选权和计分不共用入选药物标识和细胞系标识。",
        "- [NCI HTS384](../nci60/report.md) 和 [GDSC](../external/report.md) 分别轮流留出 5 组中的 1 组和 71 组中的 1 组。"
        "同一折两侧不共用细胞系，仍共用药物及实验号或平台。GDSC 用 LN_IC50。"
        "[eLife](report.md) 只有一组，仅核对后面的恒等式。",
        "- 已看过各方法的单独误差才提出调权问题。按方案只用 PRISM 发布终点的未见组合判断方向。"
        "看到调权结果后追加同一批 PRISM 组合的 MFI 替代终点和 NCI 重新分组。", "",
        "## 同一套权重在两种测试任务上的表现", "",
        "A 用严格留出验证选权，B 用均匀抽取验证选权，后者有 80% 概率含同一组合。"
        "表中权重按各折测试组数加权，仅用于描述。误差使用每一折自己的权重，先平均 MSE，再取 B/A 减一。", "",
        "| 面板 | A 的平均权重 | B 的平均权重 | B 权重较高的折数 | 未见组合 MSE 变化 | 其中升高 | 再测 MSE 变化 | 其中升高 |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for p, rows in runs.items():
        clean, seen = directions[p]
        up = sum(f.weights[1] > f.weights[0] for f in rows)
        lines.append(f"| {LABELS[p]} | {mean_weight(rows,0):.2%} | {mean_weight(rows,1):.2%} | {up}/{len(rows)} | "
                     f"{clean[2]:+.2%} | {clean[3]}/{len(rows)} | {seen[2]:+.2%} | {seen[3]}/{len(rows)} |")
    lines += ["", "![单近邻权重和两种测试目标上的相对误差](weights.png)", "",
              "PRISM 主分析的例外是 PREP008，见下表。改变归一化后方向相近，仍保留发布表的完整性筛选。"
              "两种终点共用同一批对象，差异不能单独归因于 ComBat。"
              "NCI 主分组五折中只有三折在未见组合上误差升高，另见[每次重新选权的 10,000 次重分组](../nci60/weight_partitions.md)。",
              "", "| PRISM 留出板 | 选权组数 | 测试组数 | A 权重 | B 权重 | 未见 A | 未见 B | B/A−1 |",
              "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for f in runs["prism"]:
        x, y, delta, _ = change([f], 0)
        lines.append(f"| {f.unit} | {f.calibration} | {f.groups} | {f.weights[0]:.2%} | {f.weights[1]:.2%} | "
                     f"{x:.6f} | {y:.6f} | {delta:+.2%} |")
    lines += ["", "### 强制重叠选权和三种单独方法的对照", "",
              "另加 C，即在选权时保证看到同一组合。每行的三种权重都在同一批留出对象上计分。"
              "不同面板的读数和单位不同，只在同一行内比较。", "",
              "| 面板 | 计分目标 | A | B | C | 均值 | 单近邻 | 三近邻 |",
              "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for p, rows in runs.items():
        values, _ = summary(rows)
        for arm, label in [(0,"未见"), (2,"再测")]:
            lines.append(f"| {LABELS[p]} | {label} | " + " | ".join(f"{v:.6f}" for v in values[arm]) + " |")
    lines += ["", "如果只在三个单独方法里选，每个面板内的全部折次都给出下表各自的选择。"
              "下表与上表共用留出折。特别是 NCI，未见组合上的三近邻仍优于两方法调权的结果。", "",
              "| 面板 | 严格留出选择 | 80% 重叠选择 | 两者在未见组合上的 MSE | 相对变化 |",
              "| --- | --- | --- | ---: | ---: |"]
    for p, rows in runs.items():
        (a, b), = {f.choices for f in rows}
        _, (u, v) = summary(rows)
        lines.append(f"| {LABELS[p]} | {a} | {b} | {u:.6f} / {v:.6f} | {v/u-1:+.2%} |")
    lines += ["", "## 为什么看到同一组合也可能输给均值？", "",
              "先看强制重叠。此时单近邻一定找回自己。对某个药物和十个细胞系，x、y 分别为训练与测试读数。"
              "将各自十个数减去各自均值，用 9 作分母计算训练方差与训练、测试的协方差。"
              "再对各组、药物和有序方向等权平均，分别记为 V 和 T。各方向对称，汇总测试方差也等于 V。", "",
              "给定八个入选对象的集合 S，强制重叠下查询在其中等概率出现。训练均值记作 x̄ₛ。"
              "把 (x̄ₛ + w(xᵢ−x̄ₛ) − yᵢ)² 展开，先对 S 内查询平均。"
              "因为 xᵢ−x̄ₛ 的均值为零，交叉项里可以把 yᵢ 换成 yᵢ−ȳₛ。"
              "再对全部八元子集平均，分母为 7 的样本方差和协方差期望分别等于对应的十人组统计量。"
              "而计分的分母是 8，因此", "",
              "    再测 MSE(w) − 再测 MSE(0) = (7/8) × (w² V − 2w T)", "",
              "**直接沿用同一组合的读数胜过均值，当且仅当 2T > V。** 只要 V 为正，"
              "整套样本上最佳权重就是把 T/V 限制在 [0,1]。这解释了单近邻为何可能有用却不值得全信。"
              "该比值用到了整套数据的测试读数，不能直接拿去给同一套数据调权。", "",
              "| 面板 | V | T | T/V | 再测单近邻减均值的 MSE |",
              "| --- | ---: | ---: | ---: | ---: |"]
    for p, (v, t, hit) in moments.items():
        lines.append(f"| {LABELS[p]} | {v:.6f} | {t:.6f} | {t/v:.4f} | {hit.one-hit.mean:+.6f} |")
    lines += ["", "这是在同一训练子集内比较两个预测的代数关系。T/V 为汇总矩之比，不能当作单个药物的平均相关系数，"
              "也没有分离实验噪声与真实差异。若改变选样机制，或单近邻不再必然找回自己，这条判据需要重算。", "",
              "## 实际预测中有多少是再测，才会改变选择？", "",
              "看到两项任务的方向相反后追加这项计算。固定已选的 A、B，未见与再测的 MSE 差分别为 d₀、d₁，"
              "均按 B 减 A。若将来每个查询都以相同概率 p 遇到再测，且两种条件内的误差分布保持不变，"
              "则总差为 (1−p)d₀ + p d₁。两条规则在 p = d₀/(d₀−d₁) 处打平。", "",
              "| 面板 | 未见差 d₀ | 再测差 d₁ | 打平时再测占比 |", "| --- | ---: | ---: | ---: |"]
    for p, rows in runs.items():
        (a,b,*_), (c,d,*_) = directions[p]
        q = crossing(rows)
        label = f"{q:.2%}" if q is not None else "无内部交点"
        lines.append(f"| {LABELS[p]} | {b-a:+.6f} | {d-c:+.6f} | {label} |")
    lines += ["", "在这几组假设下，低于交点时 A 的总体 MSE 较小，高于交点时 B 较小。"
              "这是对未来查询构成的假设，验证时 B 的重叠概率一直是 80%。"
              "[非均匀重叠的反例](../heterogeneity/README.md)说明只知道平均占比并不够。", "",
              "## 怎样重算", "",
              "同一训练子集的两份预测记作 a、b，令 D 为两预测之差的平方平均。"
              "对每个条件，R(w) = (1−w)R(0) + wR(1) − w(1−w)D。"
              "先对选权折内的 R(0)、R(1)、D 分别加权，再取 w = (R(0)−R(1)+D)/(2D) 并限制到 [0,1]。"
              "D 为零时取零。均匀抽取各项为严格留出和强制重叠按 1 比 4 的加权平均。", "",
              "第一条用标准库复算。后两条需 NumPy 和原件，按 [eLife](../data/README.md)、"
              "[GDSC](../external/README.md)、[NCI](../nci60/README.md)、[PRISM](../prism/README.md) 的说明准备缓存。", "",
              "~~~powershell", "python -B -X utf8 propositions/H014-replicate-generalization/weights.py --check",
              "python -B -X utf8 propositions/H014-replicate-generalization/verify_moments.py --check",
              "python -B -X utf8 propositions/H014-replicate-generalization/weights.py --source --check", "~~~", "",
              "[直接计算](../verify_moments.py)不读取误差表，H 为十人组两侧均值之差的平方平均。"
              "[逐子集计算](../weight_compute.py)核对均值、单近邻和两者各半的预测误差。"
              "[离线脚本](../weights.py)校验两条计算路径与各面板既有误差的一致性。"
              "去掉检查开关可重建输出。折次共享样本，且上游预处理或筛选可能使用测试信息。"
              "这些结果描述固定数据上的选法差异，不能作为新研究的置信区间或因果估计。", ""]
    return "\n".join(lines)


def save(name, text, check):
    path = OUT/name
    if check:
        require(path.read_text(encoding="utf8") == text, name+" differs")
    else:
        path.write_text(text, encoding="utf8", newline="\n")


def run(source=False, check=False):
    base = load_base()
    path = "prediction_gaps.csv"
    if source:
        text = runpy.run_path(str(HERE/"weight_compute.py"))["rebuild"](base)
        save(path, text, check)
    else:
        text = (OUT/path).read_text(encoding="utf8")
    units = read(base, text)
    moments = check_moments(units)
    runs = {panel: list(folds(units, panel)) for panel in PANELS}
    save("weight_folds.csv", csv_folds(runs), check)
    save("weights.md", report(runs, moments), check)
    print("H014 weights", {p: len(r) for p,r in runs.items()}, "verified" if check else "written")
    return runs, moments


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", action="store_true", help="Rebuild the paired prediction gaps from local data")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    run(args.source, args.check)
