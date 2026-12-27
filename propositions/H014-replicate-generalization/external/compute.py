"""Rebuild sufficient statistics from local panel.csv. Needs NumPy only for this optional step."""
import argparse
import csv
import hashlib
import io
import math
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "data/raw/tier1_fulltext/H014-external"


def require(ok, why):
    if not ok:
        raise ValueError(why)


@lru_cache(None)
def ranks(n, k, m):
    # Probability that the last of the m selected nearest neighbours has a given rank.
    p = np.array([math.comb(r - 1, m - 1) * math.comb(n - r, k - m) / math.comb(n, k)
                  for r in range(1, n + 1)])
    require(abs(p.sum() - 1) < 1e-12, "rank mass")
    return p


def expected(a, own, k, m, exposed):
    """Rows are queries. Entries are train minus test ordered by distance, excluding self."""
    n = a.shape[1]
    take = k - int(exposed)
    count = m - int(exposed)
    add = own if exposed else np.zeros(len(a))
    if count == 0:
        return add ** 2
    if count == take:
        # Take the mean of every label in the subset; uniform sampling without replacement.
        return ((take * a.mean(axis=1) + add) ** 2 +
                take * (n - take) / (n - 1) * a.var(axis=1)) / m**2
    p = ranks(n, take, count)
    if count == 1:
        return np.sum((a + add[:, None]) ** 2 * p, axis=1) / m**2
    # Conditional on the last selected neighbour, the preceding count-1 entries
    # are a simple random sample from its prefix. Compute E(total^2) = Var + E^2.
    length = np.arange(n)
    mean = (np.cumsum(a, axis=1) - a) / np.maximum(1, length)
    second = (np.cumsum(a*a, axis=1) - a*a) / np.maximum(1, length)
    s = count - 1
    var = s * np.maximum(0, length - s) / np.maximum(1, length - 1) * np.maximum(0, second - mean**2)
    return np.sum(((s * mean + a + add[:, None]) ** 2 + var) * p, axis=1) / m**2


def scores(x, y):
    """Each target is omitted from the predictors. All queries receive equal weight."""
    n, d = x.shape
    dist = np.zeros((n, n))
    for j in range(d):
        dist += (x[:, None, j] - x[None, :, j]) ** 2
    parts, own = [], []
    for j in range(d):
        sub = dist - (x[:, None, j] - x[None, :, j]) ** 2
        np.fill_diagonal(sub, np.inf)
        require(sub.min() > 1e-12, "duplicate feature profile")
        order = np.argsort(sub, axis=1, kind="stable")[:, :-1]
        parts.append(x[order, j] - y[:, None, j])
        own.append(x[:, j] - y[:, j])
        if len(parts) == 3 or j == d - 1:
            yield np.vstack(parts), np.concatenate(own)
            parts.clear()
            own.clear()


def losses(x, y):
    results = defaultdict(float)
    for a, own in scores(x, y):
        for k in (4, 8):
            for method, m in (("1NN", 1), ("3NN", 3), ("mean", k)):
                for seen in (False, True):
                    results[k, method, seen] += expected(a, own, k, m, seen).sum()
    return {k: v/x.size for k, v in results.items()}


def blocks(ids, seed):
    if seed == "all":
        yield list(range(len(ids)))
        return
    order = sorted(range(len(ids)), key=lambda i: hashlib.sha256((seed + ":" + ids[i]).encode()).digest())
    for start in range(0, len(ids)-9, 10):
        yield sorted(order[start:start+10])


def rebuild(path):
    with path.open(encoding="utf8", newline="") as f:
        rows = list(csv.DictReader(f))
    cells = sorted({r["model"] for r in rows})
    drugs = sorted({(r["drug1"], r["drug2"]) for r in rows})
    lookup = {(r["model"], (r["drug1"], r["drug2"])): r for r in rows}
    require((len(cells), len(drugs), len(lookup), len(rows)) == (716, 26, 18616, 18616), "panel shape")
    stream = io.StringIO()
    out = csv.writer(stream, lineterminator="\n")
    out.writerow("endpoint,design,block,source,cells,drugs,k,model,heldout_mse,exposed_mse".split(","))
    for metric in ("ln", "auc"):
        values = np.array([[[float(lookup[c, d][metric + i]) for d in drugs] for c in cells] for i in ("1", "2")])
        for design in ("H014", "alternate", "same_id", "all"):
            keep = [i for i, (d1, d2) in enumerate(drugs) if design != "same_id" or d1 == d2]
            for group, ids in enumerate(blocks(cells, "H014" if design == "same_id" else design), 1):
                pair = values[:, ids, :][:, :, keep]
                for i in (0, 1):
                    got = losses(pair[i], pair[1-i])
                    for k in (4, 8):
                        for model in ("3NN", "1NN", "mean"):
                            out.writerow([metric, design, group, i+1, len(ids), len(keep), k, model,
                                          f"{got[k, model, False]:.12f}", f"{got[k, model, True]:.12f}"])
            print(metric, design, flush=True)
    return stream.getvalue()


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", type=Path, default=SOURCE)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    target = HERE / "errors.csv"
    text = rebuild(args.source / "panel.csv")
    if args.check:
        require(target.read_text(encoding="utf8") == text, "errors.csv differs")
    else:
        target.write_text(text, encoding="utf8", newline="\n")
