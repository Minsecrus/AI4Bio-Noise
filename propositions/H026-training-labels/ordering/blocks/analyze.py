"""Compare paired score blocks without claiming record identities."""
import argparse
import csv
import io
from itertools import permutations, product
from math import fsum, isfinite
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PARENT = runpy.run_path(str(HERE.parent / "analyze.py"))
SIZES = (131,) * 7 + (130,) * 3
GROUPS = (range(7), range(7, 10))
METHODS = {"PCP": "pc", "RFHC-GAC": "rf"}
CASES = tuple(product(METHODS, ("raw", "standardized"), (1, 2)))


def pairing_costs(positive, negative, reference, power):
    """One common strictly increasing subsequence per pair, unconstrained across pairs."""
    import numpy as np
    count, size = positive.shape
    n = reference.shape[1]
    a = abs(positive[:, :, None] - reference[0]) ** power
    b = abs(negative[:, :, None] - reference[1]) ** power
    costs = np.empty((count, count))
    used = set()
    for i in range(count):
        prev = np.zeros((count, n))
        diagonal = []
        for t in range(size):
            end = prev + a[i, t] + b[:, t]
            diagonal.append(end[i].copy())
            prev[:, 0] = np.inf
            prev[:, 1:] = np.minimum.accumulate(end[:, :-1], axis=1)
        costs[i] = end.min(axis=1)
        # Backtrack only the observed pairing. Earlier indices break ties.
        limit = n
        for row in reversed(diagonal):
            limit = int(row[:limit].argmin())
            used.add(limit)
    return costs, used


def scores(key):
    import numpy as np
    stem = PARENT["FILES"][key] + ".csv"
    path = "code_used_for_experiments/" + stem
    source, = [r for r in PARENT["read"]("../lineage/tables.csv") if r["path"] == path]
    data = PARENT["verified"](PARENT["ROOT"] / "neg" / ("EL_" + stem), source["sha256"],
                              PARENT["URL"] + path, False)
    table = np.loadtxt(io.BytesIO(data), delimiter=",")
    sizes = (sum(SIZES),) if key.endswith("_ref") else SIZES
    labels = [k for size in sizes for k in (1, 0) for _ in range(size)]
    if table.shape != (len(labels), 3) or list(table[:, 0]) != labels:
        raise ValueError(path)
    return np.array([table[table[:, 0] == k, 2] for k in (1, 0)])


def extract():
    import numpy as np
    rows, coverage = [], []
    for method, key in METHODS.items():
        blocks = np.array_split(scores(key), 10, axis=1)
        ref = scores(key + "_ref")
        for scale in ("raw", "standardized"):
            if scale == "standardized":
                for x in [*blocks, ref]:
                    x -= x.mean(axis=1, keepdims=True)
                    x /= x.std(axis=1, keepdims=True)
            for power in (1, 2):
                used = set()
                for group in GROUPS:
                    a, b = np.stack([blocks[i] for i in group], axis=1)
                    costs, indices = pairing_costs(a, b, ref, power)
                    used.update(indices)
                    for i, j in product(group, repeat=2):
                        value = costs[i - group.start, j - group.start]
                        rows.append(dict(method=method, scale=scale, power=power, pos=i+1, neg=j+1,
                                         cost=f"{value:.10f}"))
                coverage.append(dict(method=method, scale=scale, power=power, distinct=len(used),
                                     unused=sum(SIZES)-len(used)))
    return rows, coverage


def summarize(rows):
    cells = {(r["method"], r["scale"], int(r["power"]), int(r["pos"])-1, int(r["neg"])-1):
             float(r["cost"]) for r in rows}
    if len(cells) != len(rows) or len(rows) != len(CASES)*sum(len(g)**2 for g in GROUPS):
        raise ValueError("missing or repeated block pair")
    if not all(isfinite(x) and x >= 0 for x in cells.values()):
        raise ValueError("invalid cost")
    results = []
    for case in CASES:
        groups = [[fsum(cells[(*case, i, j)] for i, j in zip(group, perm))
                   for perm in permutations(group)] for group in GROUPS]
        values = [x + y for x, y in product(*groups)]
        original = values[0]
        others = min(values[1:])
        results.append(dict(method=case[0], scale=case[1], power=case[2], permutations=len(values),
                            observed=f"{original:.6f}", best_other=f"{others:.6f}",
                            mean=f"{fsum(values)/len(values):.6f}",
                            rank=1+sum(x < original for x in values), tied=values.count(original)))
    return results


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--verify-local", action="store_true")
    args = parser.parse_args()
    if args.verify_local:
        rows, coverage = extract()
        PARENT["output"]("blocks/costs.csv", rows, args.check)
        PARENT["output"]("blocks/coverage.csv", coverage, args.check)
    else:
        rows = PARENT["read"]("blocks/costs.csv")
    results = summarize(rows)
    PARENT["output"]("blocks/ranks.csv", results, args.check)
    for r in results:
        print(r["method"], r["scale"], r["power"], r["rank"], "/", r["permutations"])


if __name__ == "__main__":
    main()
