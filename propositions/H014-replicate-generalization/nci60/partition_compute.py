"""NCI-60 post-hoc permutation check. Optional NumPy backend for partitions.py."""
import csv
import io
import runpy
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NCI = runpy.run_path(str(HERE / "compute.py"))
EXPECTED = runpy.run_path(str(HERE.parent / "external/compute.py"))["expected"]
MODELS = ("3NN", "1NN", "mean")
SEED, DRAWS = 20261227, 10_000


def distance_order(x):
    """Integer input in cell-ID order. All-target distances minus target-only distances."""
    n, d = x.shape
    sentinel = np.iinfo(np.int64).max
    if (int(x.max()) - int(x.min()))**2 * d >= sentinel:
        raise OverflowError("distance calculation could overflow int64")
    sq = (x[:, None, :] - x[None, :, :])**2
    distance = sq.sum(axis=2, keepdims=True) - sq
    distance[np.arange(n), np.arange(n)] = sentinel
    return np.argsort(distance.transpose(2, 0, 1), axis=2, kind="stable")


def exact(sides, scale):
    """Mean MSE over all ten-cell partitions. Conditional samples are uniform in the pool."""
    n, d = sides.shape[1:]
    out = np.zeros((2, 3))
    for x, y in (sides, sides[::-1]):
        order = distance_order(x)[:, :, :-1]
        a = (x.T[np.arange(d)[:, None, None], order] - y.T[:, :, None]).reshape(-1, n - 1) / scale
        own = (x - y).T.ravel() / scale
        for seen in (0, 1):
            for j, m in enumerate((3, 1, 8)):
                out[seen, j] += EXPECTED(a, own, 8, m, bool(seen)).mean() / 2
    return out


def compressed(top, own, s, t):
    """Conditional MSEs at k=8. s and t are sums of nine residuals and their squares."""
    a, b, c, d = top
    # When one of nine is omitted, the first three stay unless a, b or c was omitted.
    held_three = (6*(a+b+c)**2 + (b+c+d)**2 + (a+c+d)**2 + (a+b+d)**2) / 81
    # With self included, two others are omitted. Count ways for each leading pair.
    seen_three = (21*(own+a+b)**2 + 6*((own+a+c)**2 + (own+b+c)**2) +
                  (own+a+d)**2 + (own+b+d)**2 + (own+c+d)**2) / (36*9)
    # Uniform omitted residuals give E[(sum selected / 8)^2].
    held_mean = (7*s*s + t) / (9*64)
    seen_mean = ((own+s)**2 - 4*(own+s)*s/9 + 2*t/9 + (s*s-t)/36) / 64
    return ((held_three, (8*a*a + b*b)/9, held_mean), (seen_three, own**2, seen_mean))


def simulate(sides, permutations, scale):
    """One row per permutation. Exact subset integration within every ten-cell group."""
    n, dim = sides.shape[1:]
    if permutations.ndim != 2 or permutations.shape[1] != n or n < 10 or not np.all(
            np.sort(permutations, axis=1) == np.arange(n)):
        raise ValueError("expected permutations of the whole panel")
    usable = n//10*10
    groups = permutations[:, :usable].reshape(-1, 10)
    q = groups.ravel()
    # All rows share one assignment. q's rank is last, so q never enters the first four.
    out = np.zeros((len(permutations), 2, 3))
    for x, y in (sides, sides[::-1]):
        order = distance_order(x)
        ranks = np.argsort(order, axis=2).astype(np.uint8)
        for j in range(dim):
            rank = ranks[j][groups[:, :, None], groups[:, None, :]].reshape(-1, 10)
            rank.sort(axis=1)
            top = (x[order[j][q, rank[:, :4].T], j] - y[q, j]) / scale
            label = x[groups, j] / scale
            target = y[groups, j] / scale
            own = label - target
            s = label.sum(axis=1, keepdims=True) - 10*target - own
            t = ((label*label).sum(axis=1, keepdims=True) - 2*target*label.sum(axis=1, keepdims=True)
                 + 10*target**2 - own**2)
            for seen, methods in enumerate(compressed(top, own.ravel(), s.ravel(), t.ravel())):
                for m, values in enumerate(methods):
                    out[:, seen, m] += values.reshape(-1, usable).mean(axis=1)
    return out / (dim*2)


def csv_text(rows):
    data = io.StringIO()
    csv.writer(data, lineterminator="\n").writerows(rows)
    return data.getvalue()


def summaries(mc):
    held, seen = mc[:, 0], mc[:, 1]
    mixed = (held + 4*seen)/5
    # MSE differences are in endpoint squared units. Ratios are fractions, not percentages.
    stats = [["measure", "mean", "sd", "p025", "p25", "p50", "p75", "p975", "negative", "zero", "positive"]]
    for arm, data in (("heldout", held), ("exposed", seen), ("mixed", mixed)):
        measures = dict(zip(MODELS, data.T))
        for alt in ("mean", "3NN"):
            measures["1NN-minus-"+alt] = measures["1NN"] - measures[alt]
            measures["1NN-over-"+alt] = measures["1NN"]/measures[alt]-1
        for key, values in measures.items():
            moments = [values.mean(), values.std(ddof=1), *np.quantile(values, [.025,.25,.5,.75,.975])]
            stats.append([arm+"_"+key, *(f"{x:.10f}" for x in moments), (values<0).sum(),
                          (values==0).sum(), (values>0).sum()])
    wins = [["heldout", "mixed", "count"]]
    for i, a in enumerate(MODELS):
        for j, b in enumerate(MODELS):
            wins.append([a, b, ((held.argmin(axis=1)==i) & (mixed.argmin(axis=1)==j)).sum()])
    return {"partition_draws.csv": csv_text(stats), "partition_winners.csv": csv_text(wins)}


def rebuild(source=None):
    values, names, counts = NCI["read"](source or NCI["SOURCE"])
    main, alternate = list(NCI["panels"](values, names, counts))[:2]
    tag, drugs, ordered = main
    cells = sorted(ordered)
    if (tag, len(cells), len(drugs)) != ("main", 51, 26) or cells != sorted(alternate[2]):
        raise ValueError("unexpected panel")
    sides = np.array([[[values[d, grid][pair[side]][c] for _, pair, d, grid, _ in drugs]
                       for c in cells] for side in (0, 1)], dtype=np.int64)
    scale = NCI["SCALE"]
    # Compare both existing partitions against the direct integer enumeration from compute.py.
    refs = np.array([[cells.index(c) for c in group] for group in (ordered, alternate[2])])
    with (HERE / "errors.csv").open(encoding="utf8", newline="") as f:
        saved = list(csv.DictReader(f))
    for tag, result in zip(("main", "alternate"), simulate(sides, refs, scale)):
        for arm, name in enumerate(("heldout_mse", "exposed_mse")):
            for j, model in enumerate(MODELS):
                obs = [float(r[name]) for r in saved if r["design"] == tag and
                       r["k"] == "8" and r["method"] == model]
                if len(obs) != 10 or abs(np.mean(obs)-result[arm,j]) > 1e-9:
                    raise ValueError("partition vs direct enumeration mismatch")
    table = [["omitted", *(f"{arm}_{m}" for arm in ("heldout", "exposed") for m in MODELS)]]
    for i, cell in enumerate([None]+cells):
        matrix = np.delete(sides, i-1, axis=1) if i else sides
        row = exact(matrix, scale).ravel()
        table.append([NCI["cell_id"](cell) if i else "random", *(f"{x:.10f}" for x in row)])
    rng = np.random.Generator(np.random.PCG64(SEED))
    perm = np.array([rng.permutation(len(cells)) for _ in range(DRAWS)])
    results = np.concatenate([simulate(sides, block, scale) for block in np.array_split(perm, 10)])
    return {"partition_exact.csv": csv_text(table), **summaries(results)}
