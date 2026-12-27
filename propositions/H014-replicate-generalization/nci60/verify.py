"""Second calculation of the primary NCI scores from source. No analysis imports."""
import argparse
import csv
import hashlib
import math
from collections import defaultdict
from decimal import Decimal
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "data/raw/tier1_fulltext/H014-scout/HTS384_DOSERESP.csv"
PAIR = ("2207HT02", "2210HT16")


def check(flag, message):
    if not flag:
        raise ValueError(message)


def independent_panel(path):
    raw = defaultdict(list)
    with path.open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            if (r["EXPID"] not in PAIR or r["NSC"] == "123127"
                    or r["PREFIX"] != "S" or r["CONCUNIT"] != "M"):
                continue
            c = int(r["PANELNBR"]), int(r["CELLNBR"])
            raw[int(r["NSC"]), r["EXPID"], c, float(r["LHICONC"])].append(
                (float(r["LCONC"]), r["M_GIPRCNT"]))
    valid = defaultdict(dict)
    for (d, exp, c, high), points in raw.items():
        grid = tuple(sorted(x for x, _ in points))
        if len(points) != 5 or len(set(grid)) != 5 or max(grid) != high or not all(y for _, y in points):
            continue
        valid[d, grid, exp][c] = float(sum(Decimal(y) for _, y in points)/5)
    common = {}
    for d, grid, exp in list(valid):
        if exp == PAIR[0]:
            shared = set(valid[d, grid, exp]).intersection(valid[d, grid, PAIR[1]])
            if len(shared) >= 10:
                check(d not in common, "Multiple eligible grids for primary drug")
                common[d] = (grid, shared)
    items = sorted(common, key=lambda d: (-len(common[d][1]), d))[:26]
    cells = set.intersection(*(common[d][1] for d in items))
    check((len(common), len(cells)) == (48, 51), "Primary pair coverage")
    with (HERE / "identifiers.csv").open(encoding="utf-8", newline="") as f:
        check(items == [int(r["nsc"]) for r in csv.DictReader(f) if r["design"] == "main"], "Primary drug order")
    ordered = sorted(cells, key=lambda c: hashlib.sha256(f"H014:{c[0]}:{c[1]}".encode()).hexdigest())
    return ordered, [{c: [valid[d, common[d][0], exp][c] for d in items] for c in cells} for exp in PAIR]


def verify(path):
    cells, sides = independent_panel(path)
    with (HERE / "errors.csv").open(encoding="utf-8", newline="") as f:
        expected = {(int(r["block"]), int(r["train_side"]), int(r["k"]), r["method"]):
                    [float(r[k]) for k in ("heldout_mse", "exposed_mse")]
                    for r in csv.DictReader(f) if r["design"] == "main"}
    checked = 0
    for b in range(5):
        group = cells[10*b:10*b+10]
        for side, train in enumerate(sides):
            test = sides[1-side]
            for k in (4, 8):
                loss = defaultdict(list)
                for j in range(26):
                    # Remove target explicitly before forming distances.
                    features = {c: train[c][:j]+train[c][j+1:] for c in group}
                    for c in group:
                        distances = {i: math.dist(features[i], features[c]) for i in group}
                        y = test[c][j]
                        for subset in combinations(group, k):
                            nearest = sorted(subset, key=lambda i: (i != c, distances[i], i))
                            for name, take in (("mean", k), ("1NN", 1), ("3NN", 3)):
                                pred = math.fsum(train[i][j] for i in nearest[:take])/take
                                loss[name, c in subset].append((pred-y)**2)
                for (name, seen), v in loss.items():
                    check(len(v) == 260*math.comb(9, k-int(seen)), "Subset count")
                    target = expected[b+1, side+1, k, name][seen]
                    check(math.isclose(math.fsum(v)/len(v), target, rel_tol=0, abs_tol=1e-8),
                          f"Score mismatch in {b+1}, {side+1}, {k}, {name}, {seen}")
                    checked += 1
    check(checked == 120, "Incomplete verification")
    print("NCI primary panel independently recalculated. All 120 group-level scores match.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, default=SOURCE)
    verify(p.parse_args().source)
