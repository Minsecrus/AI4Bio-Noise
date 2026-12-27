"""Rebuild the NCI-60 panels and exact subset losses. Python standard library only."""
import argparse
import csv
import hashlib
import io
import urllib.request
from collections import Counter, defaultdict
from decimal import Decimal
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "data/raw/tier1_fulltext/H014-scout/HTS384_DOSERESP.csv"
URL = ("https://wiki.nci.nih.gov/download/attachments/998965250/"
       "HTS384_DOSERESP.csv?version=3&modificationDate=1790099021997&api=v2")
SHA = "4088c00b6eea513c4d5add4e7052b53f66a13c4c541c42ef853f8658a9db8cba"
HEADER = ("EXPID PREFIX NSC CONCUNIT LHICONC LCONC M_GIPRCNT PANELCDE CELLNBR "
          "PANELNAME CELLNAME PANELNBR M_PTC").split()
SCALE = 50000  # Sum five published values, each in ten-thousandths.


def require(ok, why):
    if not ok:
        raise ValueError(why)


def endpoint(points, high):
    """Retain the entire sorted grid for matching, including all intermediate positions."""
    grid = tuple(sorted(x for x, _ in points))
    if len(grid) != 5 or len(set(grid)) != 5 or grid[-1] != high:
        return None
    vals = [y for _, y in points]
    if not all(y.is_finite() for y in vals):
        return None
    scaled = sum(vals) * 10000
    require(scaled == int(scaled), "More than four decimal places in data")
    return grid, int(scaled)


def read(source):
    require(hashlib.sha256(source.read_bytes()).hexdigest() == SHA, "NCI snapshot SHA-256 mismatch")
    curves = defaultdict(list)
    names, exps = {}, defaultdict(set)
    counts = Counter()
    with source.open(encoding="utf-8-sig", newline="") as f:
        rows = csv.reader(f)
        require(next(rows) == HEADER, "NCI header mismatch")
        for exp, prefix, nsc, unit, high, point, y, _, cell, _, name, panel, _ in rows:
            counts["rows"] += 1
            if prefix != "S" or unit != "M":
                continue
            c, d = (int(panel), int(cell)), int(nsc)
            require(name == names.setdefault(c, name), "cell key collision")
            exps[d].add(exp)
            if d == 123127:
                counts["excluded_rows"] += 1
                continue
            curves[exp, d, c, Decimal(high)].append((Decimal(point), Decimal(y or 'NaN')))
    counts.update(cells=len(names), experiments=len(set.union(*exps.values())), identifiers=len(exps))
    require([i for i, ids in exps.items() if len(ids) == counts["experiments"]] == [123127],
            "Unexpected ubiquitous NSC")
    values = defaultdict(lambda: defaultdict(dict))
    for (exp, d, c, high), points in curves.items():
        result = endpoint(points, high)
        if result is None:
            counts["excluded_curves"] += 1
            continue
        grid, value = result
        values[d, grid][exp][c] = value
        counts["curves"] += 1
    return values, names, counts


def choices(values):
    """Each option is (common cell count, EXPID pair, NSC, grid, cell set)."""
    def priority(r):
        return -r[0], r[1], r[3]

    options = defaultdict(dict)
    recent = {}
    for (d, grid), runs in values.items():
        for pair in combinations(sorted(runs), 2):
            common = runs[pair[0]].keys() & runs[pair[1]].keys()
            if len(common) < 10:
                continue
            candidate = (len(common), pair, d, grid, common)
            if d not in options[pair] or priority(candidate) < priority(options[pair][d]):
                options[pair][d] = candidate
            if all(e[:2] in {"24", "25", "26"} for e in pair):
                if d not in recent or priority(candidate) < priority(recent[d]):
                    recent[d] = candidate
    order = sorted(options, key=lambda p: (-len(options[p]), p))
    primary = order[0]
    other = next(p for p in order if not set(p) & set(primary))
    def ranked(rows):
        return sorted(rows.values(), key=lambda x: (-x[0], x[2]))
    return ranked(options[primary]), ranked(options[other]), ranked(recent), options


def cell_id(c):
    return f"{c[0]}:{c[1]}"


def panels(values, names, counts):
    all_drugs, other, recent, options = choices(values)
    counts["pairs"] = len(options)
    counts["repeated_nsc"] = len(set.union(*(set(m) for m in options.values())))
    counts["recent_nsc"] = len(recent)
    main, wide = all_drugs[:26], set.intersection(*(r[4] for r in all_drugs))
    for tag, drugs in [("main", main), ("alternate", main), ("drop", main),
                       ("wide", all_drugs), ("fixed", main), ("other", other[:26]),
                       ("recent", recent[:26])]:
        cells = wide if tag == "fixed" else set.intersection(*(r[4] for r in drugs))
        if tag == "drop":
            cells = {c for c in cells if names[c] not in {"SNB-19", "U251"}}
        seed = "alternate" if tag == "alternate" else "H014"
        ordered = sorted(cells, key=lambda c: hashlib.sha256((seed + ":" + cell_id(c)).encode()).digest())
        yield tag, drugs, ordered


SUBSETS = {(k, seen): [s for s in combinations(range(10), k) if (0 in s) == seen]
           for k in (4, 8) for seen in (False, True)}


def losses(x, y):
    """All 210 and 45 possible label subsets, compressed only by sorting each query once."""
    n, d = len(x), len(x[0])
    require(n == len(y) == 10 and d >= 4 and all(len(r) == d for r in x + y), "panel shape")
    total = defaultdict(int)
    for q in range(n):
        distances = [sum((a-b)**2 for a, b in zip(x[q], row)) for row in x]
        for j in range(d):
            order = sorted((i for i in range(n) if i != q),
                           key=lambda i: (distances[i] - (x[q][j]-x[i][j])**2, i))
            # Subtract the same target before averaging. All arithmetic up to division is integer.
            diff = [x[i][j] - y[q][j] for i in [q] + order]
            for (k, seen), subsets in SUBSETS.items():
                one = three = avg = 0
                for s in subsets:
                    one += diff[s[0]]**2
                    three += (diff[s[0]] + diff[s[1]] + diff[s[2]])**2
                    avg += sum(diff[i] for i in s)**2
                total[k, "1NN", seen] += one
                total[k, "3NN", seen] += three
                total[k, "mean", seen] += avg
    return {(k, model, seen): value / (n * d * len(SUBSETS[k, seen]) * SCALE**2 *
            {"1NN": 1, "3NN": 9, "mean": k*k}[model]) for (k, model, seen), value in total.items()}


def csv_text(rows):
    s = io.StringIO()
    csv.writer(s, lineterminator="\n").writerows(rows)
    return s.getvalue()


def rebuild(path):
    values, names, counts = read(path)
    manifest = [["design", "rank", "nsc", "exp1", "exp2", "common_cells", "grid_sha256"]]
    groups = [["design", "order", "cell_id", "cell_name", "block"]]
    errors = [["design", "block", "train_side", "drugs", "k", "method", "heldout_mse", "exposed_mse"]]
    for tag, drugs, cells in panels(values, names, counts):
        for rank, (coverage, pair, drug, grid, _) in enumerate(drugs, 1):
            key = "|".join(format(p.normalize(), "f") for p in grid)
            manifest.append([tag, rank, drug, *pair, coverage, hashlib.sha256(key.encode()).hexdigest()])
        end = len(cells) // 10 * 10
        for i, c in enumerate(cells):
            groups.append([tag, i+1, cell_id(c), names[c], i//10+1 if i < end else "tail"])
        require(len(drugs) >= 4 and end >= 10, "Insufficient data for " + tag)
        for start in range(0, end, 10):
            block = sorted(cells[start:start+10])
            sides = [[[values[d, grid][pair[side]][c] for _, pair, d, grid, _ in drugs]
                      for c in block] for side in (0, 1)]
            for side in (0, 1):
                result = losses(sides[side], sides[1-side])
                for k in (4, 8):
                    for method in ("3NN", "1NN", "mean"):
                        errors.append([tag, start//10+1, side+1, len(drugs), k, method,
                                       *(f"{result[k, method, seen]:.12f}" for seen in (False, True))])
    print(dict(counts))
    return {"counts.csv": csv_text([["measure", "count"], *sorted(counts.items())]),
            "identifiers.csv": csv_text(manifest), "groups.csv": csv_text(groups),
            "errors.csv": csv_text(errors)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--download", action="store_true", help="Fetch the pinned CSV if absent.")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.download and not args.source.exists():
        with urllib.request.urlopen(URL, timeout=90) as response:
            raw = response.read()
        require(hashlib.sha256(raw).hexdigest() == SHA, "NCI download SHA-256 mismatch")
        args.source.parent.mkdir(parents=True, exist_ok=True)
        args.source.write_bytes(raw)
    for filename, content in rebuild(args.source).items():
        path = HERE / filename
        if args.check:
            require(path.read_text(encoding="utf-8") == content, filename + " changed")
        else:
            path.write_text(content, encoding="utf-8", newline="\n")
    print("NCI-60 HTS384 source verified" if args.check else "NCI-60 HTS384 summaries written")
