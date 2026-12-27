"""Finite-panel overlap bounds and shared training sets for H014. Offline."""
import argparse
import csv
import io
import runpy
from fractions import Fraction
from itertools import combinations, product
from math import isclose
from pathlib import Path
from statistics import fmean

HERE = Path(__file__).resolve().parent
H = runpy.run_path(str(HERE.parent / "analyze.py"))
MODELS = ("1NN", "3NN", "mean")
PAIRS = tuple(combinations(range(3), 2))
SCALE = 10**12


def queries(cells, drugs):
    """Keep CSV precision as integers through the entire optimization."""
    rows = {}
    with (HERE.parent / "results/queries.csv").open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            key = int(r["k"]), r["drug"], r["cell"], r["model"], int(r["source_batch"])
            if key in rows:
                raise ValueError("查询重复")
            values = [Fraction(r[col + "_mse"]) * SCALE for col in ("heldout", "exposed", "mixed")]
            c, e, mixed = values
            if any(v < 0 or v.denominator != 1 for v in values) or abs((10-key[0])*c+key[0]*e-10*mixed) > 10:
                raise ValueError("查询精度或混合误差不符")
            rows[key] = tuple(map(int, values))
    if rows.keys() != set(product(H["BUDGETS"], drugs, cells, MODELS, H["BATCHES"])):
        raise ValueError("查询与面板不一致")
    return rows


def aggregate(rows, k, cells, drugs):
    """Rows are (vector of held-out sums, vector of exposure increments)."""
    out = []
    for drug, cell in product(drugs, cells):
        c, e = [tuple(sum(rows[k, drug, cell, m, b][arm] for b in H["BATCHES"]) for m in MODELS)
                for arm in (0, 1)]
        out.append((c, tuple(y-x for x, y in zip(c, e))))
    return out


def frontier(rows, block, pair, reverse=False):
    """Vectors at j/block for all j. Each block receives exactly j hits."""
    if block < 1 or len(rows) % block or not rows:
        raise ValueError("分层长度错误")
    i, j = pair
    base, change = zip(*rows)
    orders = [sorted(change[t:t+block], key=lambda s: s[i]-s[j], reverse=reverse)
              for t in range(0, len(rows), block)]
    curve = [tuple(map(sum, zip(*base)))]
    for increments in zip(*orders):
        curve.append(tuple(map(sum, zip(curve[-1], *increments))))
    return curve


def roots(points):
    """All zero components of a piecewise linear function on an equally spaced grid."""
    n = len(points)-1
    out = []
    for i, (a, b) in enumerate(zip(points, points[1:])):
        if not a and not b:
            left, right = Fraction(i, n), Fraction(i+1, n)
        elif a*b <= 0:
            left = right = (i + Fraction(a, a-b)) / n
        else:
            continue
        if out and out[-1][1] == left:
            left = out.pop()[0]
        out.append((left, right))
    return out


def margins(curve, pair):
    i, j = pair
    return [v[i]-v[j] for v in curve]


def interpolate(curve, q):
    if q < 0 or q > 1:
        raise ValueError("命中概率越界")
    s = q * (len(curve)-1)
    t = min(int(s), len(curve)-2)
    return tuple(a + (s-t)*(b-a) for a, b in zip(curve[t], curve[t+1]))


def select(features, cells, k):
    """All training-set choices here see only the source batch's auxiliary columns."""
    columns = list(features)
    rankings, radius = {}, {}
    for c in cells:
        distances = sorted((sum((features[h][c] - features[h][other])**2 for h in columns), other)
                           for other in cells if other != c)
        radius[c] = distances[0][0]
        for h in columns:
            rankings[c, h] = [other for _, other in sorted(
                (sum((features[t][c] - features[t][other])**2 for t in columns if t != h), other)
                for other in cells)]
    chosen = {name: frozenset(sorted(cells, key=lambda c: (sign * radius[c], c))[:k])
              for sign, name in ((-1, "isolated"), (1, "dense"))}
    diffs = {}
    for subset in combinations(cells, k):
        subset = frozenset(subset)
        gap = 0.
        for (c, h), order in rankings.items():
            values = features[h]
            a, u, v = [values[t] for t in order if t in subset][:3]
            gap += (a - values[c])**2 - ((a+u+v)/3 - values[c])**2
        diffs[subset] = gap / len(rankings)
    chosen["aux_min"] = min(diffs, key=diffs.get)
    chosen["aux_max"] = max(diffs, key=diffs.get)
    return chosen


def shared_scores(data, cells, drugs, b, drug, k):
    """Each subset is used for all ten queries. Selection features omit the target column."""
    chosen = select({h: {c: data[b, c, h] for c in cells} for h in drugs if h != drug}, cells, k)
    ranking, held = {}, {}
    for c in cells:
        order = H["neighbors"](data, cells, drugs, b, c, drug)
        ranking[c] = order
        held[c] = [data[t, c, drug] for t in H["BATCHES"] if t != b]
    labels = {c: data[b, c, drug] for c in cells}
    scores = {}
    for subset in combinations(cells, k):
        group = frozenset(subset)
        avg = fmean(labels[c] for c in subset)
        mse = [0., 0., 0.]
        for cell in cells:
            a, c, d = [labels[j] for j in ranking[cell] if j in group][:3]
            y, z = held[cell]
            for i, prediction in enumerate((a, (a+c+d)/3, avg)):
                mse[i] += ((prediction-y)**2 + (prediction-z)**2) / (2 * len(cells))
        scores[group] = tuple(mse)
    return scores, chosen


def average(rows):
    return tuple(map(fmean, zip(*rows)))


def shared(data, cells, drugs, k):
    blocks = [shared_scores(data, cells, drugs, b, d, k) for b, d in product(H["BATCHES"], drugs)]
    results = {"uniform": average([average(s.values()) for s, _ in blocks])}
    for name in ("dense", "isolated", "aux_min", "aux_max"):
        results[name] = average([s[pick[name]] for s, pick in blocks])
    for step in range(11):
        w = step / 10
        def objective(v):
            return w*v[0] + (1-w)*v[1] - v[2]
        results[f"oracle_w{w:.1f}"] = average([max(s.values(), key=objective) for s, _ in blocks])
    for i, j in PAIRS:
        for side, choose in (("min", min), ("max", max)):
            results[i, j, side] = average([choose(s.values(), key=lambda v: v[i]-v[j]) for s, _ in blocks])
    return results


def compute():
    data, cells, drugs = H["panel"]()
    rows = queries(cells, drugs)
    bounds, examples, cuts = [], [], {}
    for k in H["BUDGETS"]:
        q = Fraction(k, 10)
        records = aggregate(rows, k, cells, drugs)
        denom = SCALE * len(records) * len(H["BATCHES"])
        sets = shared(data, cells, drugs, k)
        for name, scores in sets.items():
            if isinstance(name, str):
                examples.append((k, "shared", name, *scores))
        for i, j in PAIRS:
            pair = (i, j)
            name = MODELS[i] + "-" + MODELS[j]
            for design, size in [("overall", len(records)), ("per_drug", len(cells))]:
                lo, hi = [frontier(records, size, pair, rev) for rev in (False, True)]
                unif = [lo[0], lo[-1]]
                curves = (lo, unif, hi)
                limits = [roots(margins(c, pair)) for c in curves]
                cuts[k, design, name] = limits
                natural = [tuple(float(z/denom) for z in interpolate(c, q)) for c in curves]
                if not all(isclose(a, b, rel_tol=0, abs_tol=1e-12)
                           for a, b in zip(natural[1], sets["uniform"])):
                    raise ValueError("共享训练集的均匀平均应与主分析相同")
                bounds.append((k, design, name, *(v[i]-v[j] for v in natural)))
                for side, v in (("min", natural[0]), ("max", natural[2])):
                    examples.append((k, design, name + "_" + side, *v))
            outcomes = [sets[i, j, "min"], sets["uniform"], sets[i, j, "max"]]
            bounds.append((k, "shared", name, *(v[i]-v[j] for v in outcomes)))
            for side, v in (("min", outcomes[0]), ("max", outcomes[2])):
                examples.append((k, "shared", name + "_" + side, *v))
    return bounds, examples, cuts


def tabulate(header, rows):
    text = io.StringIO()
    writer = csv.writer(text, lineterminator="\n")
    writer.writerow(header.split())
    for row in rows:
        writer.writerow([f"{v:.12f}" if isinstance(v, float) else v for v in row])
    return text.getvalue()


def results(bounds, examples, cuts):
    def fmt(ranges):
        return ";".join(f"{float(l):.12f}" if l == r else f"{float(l):.12f}..{float(r):.12f}"
                        for l, r in ranges)

    def rows():
        for k, design, name, *scores in examples:
            winner = [m for m, v in zip(MODELS, scores) if v == min(scores)]
            yield (k, design, name, *scores, scores[0]-scores[1], "/".join(winner))

    return {
        "bounds.csv": tabulate("k design pair minimum uniform maximum", bounds),
        "allocations.csv": tabulate("k design rule mse_1nn mse_3nn mse_mean gap_1nn_3nn winner", rows()),
        "crossings.csv": tabulate("k design pair minimum_zero uniform_zero maximum_zero",
                                  ((*key, *map(fmt, limits)) for key, limits in cuts.items())),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    for name, content in results(*compute()).items():
        path = HERE / name
        if args.check:
            if path.read_text(encoding="utf-8") != content:
                raise SystemExit(f"{name} 与复算不符")
        else:
            path.write_text(content, encoding="utf-8", newline="\n")
    print("H014 非均匀重叠与共享训练集检验完成")


if __name__ == "__main__":
    main()
