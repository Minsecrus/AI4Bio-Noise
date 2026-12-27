"""Independent, optional H014 recheck from eLife 60352 S3. Uses no project imports.

Read the hash-pinned workbook, group on scan markers, recover technical means as
fractions and enumerate all training sets directly, including the mixed design.
Only after computing the results are the project's derived files opened.
"""
import argparse
import csv
import hashlib
import itertools
import math
import re
import statistics
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
XLSX = HERE.parents[1] / "data/raw/tier1_fulltext/H013/elife-60352-supp3.xlsx"
SHA256 = "1a796da5a6e8a46d49cc40e49251a7b0488af30f0c21f1d8701714ec8b1a9bd3"
MODELS = ("1NN", "3NN", "mean")


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def read_source(path):
    check(hashlib.sha256(path.read_bytes()).hexdigest() == SHA256, "S3 workbook version mismatch")
    with zipfile.ZipFile(path) as z:
        strings = ["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        xml = z.read("xl/worksheets/sheet1.xml")
    # The exact layout of this one immutable worksheet is checked, not a generic XLSX reader.
    cells = re.compile(rb'<c [^>]*?\br="([A-Q])\d+"[^>]*?( t="s")?><v>([^<]+)</v></c>')
    positions = set()
    plate_meta, dates, drugs, levels = {}, {}, set(), defaultdict(set)
    observations = defaultdict(list)
    for i, match in enumerate(re.finditer(rb"<row [^>]+>(.*?)</row>", xml)):
        if i < 2:
            continue
        row = {k.decode(): strings[int(v)] if shared else v.decode()
               for k, shared, v in cells.findall(match[1])}
        check(len(row) == 17, f"Incomplete row {i+1}")
        p, cell, scan = int(row["A"]), int(row["E"]), row["D"]
        check(plate_meta.setdefault(p, (cell, scan, row["C"])) == (cell, scan, row["C"]), "Plate mix")
        check(dates.setdefault(scan, row["B"]) == row["B"], "Mixed batch")
        positions.add((p, row["L"]))
        if row["N"] == "NA":
            continue
        d = int(row["N"])
        if d in (1034, 1862):
            check(row["M"].startswith("PC"), "Unexpected control")
            continue
        if d == 4000:
            check(row["M"] == "NC-1", "Unexpected reference")
        else:
            check(row["M"].startswith("L"), "Unexpected test label")
            drugs.add(d)
            levels[d].add(row["P"])
        observations[p, d].append(int(row["Q"]))
    check(len(positions) == 58652 and len(plate_meta) == 86, "Plate coverage")
    check(len(drugs) == 26 and len(set(dates.values())) == len(dates) == 3, "Batch or drug count")
    check(all(len(levels[d]) == 7 for d in drugs), "Inconsistent drug levels")
    # Batch numbers are nominal, assigned in block order rather than by calendar arithmetic.
    plates, panel = {}, defaultdict(list)
    for p, (c, scan, _) in plate_meta.items():
        b = list(dates).index(scan) + 1
        ref = observations[p, 4000]
        for d in drugs:
            values = observations[p, d]
            check(len(ref) == 126 and len(values) == 7, "Missing wells")
            panel[b, c, d].append(Fraction(18 * sum(values), sum(ref)))
            plates[b, p, c, d] = (len(ref), sum(ref), statistics.median(ref), sum(values), statistics.median(values))
    check(Counter(map(len, panel.values())) == {2: 104, 3: 676}, "Missing technical repeats")
    return plates, {k: float(sum(v) / len(v)) for k, v in panel.items()}


def direct(data, cross):
    """For a fixed query and budget, score all 210 or 45 training sets with no rank compression."""
    cells = sorted({c for b, c, d in data})
    drugs = sorted({d for b, c, d in data})
    days = (1, 2, 3)
    budgets = (8,) if cross else (4, 8)
    sets = {k: list(itertools.combinations(cells, k)) for k in budgets}
    assignments = list(itertools.permutations(days)) if cross else [(b, b, 0) for b in days]
    results = {}
    self_first = 0
    for train, query, test in assignments:
        for c, d in itertools.product(cells, drugs):
            remaining = [h for h in drugs if h != d]
            features = [data[query, c, h] for h in remaining]
            dist = {j: (math.dist(features, [data[train, j, h] for h in remaining]), j) for j in cells}
            self_first += int(min(dist, key=dist.get) == c)
            targets = [data[t, c, d] for t in days if t != train and (not test or t == test)]
            y, z = targets[0], targets[-1]
            midpoint = (y + z) / 2
            spread = (y - z) ** 2 / 4
            for k in budgets:
                buckets = {m: ([], [], [], []) for m in MODELS}
                for chosen in sets[k]:
                    ranked = sorted(chosen, key=dist.get)
                    values = [data[train, j, d] for j in ranked]
                    for model, pred in zip(MODELS, (values[0], sum(values[:3]) / 3, sum(values) / k)):
                        error = statistics.fmean((pred - target) ** 2 for target in targets)
                        out = buckets[model]
                        out[int(c in chosen)].append(error)
                        out[2].append(error)
                        if c not in chosen:
                            out[3].append((pred - midpoint) ** 2)
                for model, samples in buckets.items():
                    clean, seen, mixed, centered = map(statistics.fmean, samples)
                    check(abs(clean - centered - spread) < 1e-12, "Squared-error identity")
                    check(abs(mixed - (k * seen + (10-k) * clean) / 10) < 1e-12, "Subset identity")
                    results[model, k, train, c, d, query, test] = (clean, seen, mixed, spread, centered)
    return results, self_first


def aggregate(records, model, k, split=None):
    rows = [v for key, v in records.items()
            if key[:2] == (model, k) and (split is None or (key[2], *key[5:]) == split)]
    return tuple(map(statistics.fmean, zip(*rows)))


def crossing(records):
    a, b = [aggregate(records, m, 8) for m in MODELS[:2]]
    return (a[0] - b[0]) / (a[0] - b[0] + b[1] - a[1])


def compare_files(plates, scores, cross, first):
    """Validate every derived plate and main-query record plus the cross-batch tables."""
    with (HERE / "data/plates.csv").open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            key = tuple(int(r[name]) for name in ("batch", "plate", "cell", "drug"))
            values = tuple(float(r[name]) for name in ("n_reference", "reference_sum", "reference_median",
                                                        "signal_sum", "signal_median"))
            check(plates.pop(key, None) == values, f"Plate summary mismatch {key}")
    check(not plates, "Missing plate rows")
    pending = set(scores)
    with (HERE / "results/queries.csv").open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            b = int(r["source_batch"])
            key = (r["model"], int(r["k"]), b, int(r["cell"]), int(r["drug"]), b, 0)
            check(key in pending, f"Unknown or duplicated query {key}")
            pending.remove(key)
            for name, value in zip(("heldout_mse", "exposed_mse", "mixed_mse", "spread"), scores[key]):
                check(abs(float(r[name]) - value) < 5.1e-13, f"Mismatch in {name} {key}")
    check(not pending, "Missing queries")

    report = (HERE / "results/report.md").read_text(encoding="utf-8")
    control = (HERE / "results/cross_profiles.md").read_text(encoding="utf-8")
    for m in MODELS:
        for k in (4, 8):
            clean, seen, mixed, _, _ = aggregate(scores, m, k)
            check(f"| {m} | {k} | {mixed:.6f} | {clean:.6f} | {seen:.6f} |" in report,
                  f"Main table mismatch {m} {k}")
        clean, seen, mixed, _, _ = aggregate(cross, m, 8)
        check(f"| {m} | {mixed:.6f} | {clean:.6f} | {seen:.6f} | {(clean-mixed)/clean:.1%} |" in control,
              f"Cross-batch mismatch {m}")
    for s in itertools.permutations((1, 2, 3)):
        one, three = [aggregate(cross, m, 8, split=s) for m in MODELS[:2]]
        check(f"| {s[0]} | {s[1]} | {s[2]} | {one[0]-three[0]:+.6f} | {one[2]-three[2]:+.6f} |" in control,
              f"Cross-batch mismatch {s}")
    check(f"{crossing(scores):.1%}" in report and f"{crossing(cross):.1%}" in control, "Crossing mismatch")
    check(str(first) in control, "Self-match count mismatch")
    clean, _, _, spread, centered = aggregate(scores, "3NN", 8)
    for value in (spread, centered, 2*spread, clean - 2*spread):
        check(f"| {value:.6f} | {value/clean:.1%} |" in report, "Decomposition mismatch")
    print(f"Verified 2,236 plate summaries, {len(scores):,} queries and all six cross-batch splits.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=XLSX)
    args = parser.parse_args()
    plates, raw = read_source(args.source)
    main_scores, _ = direct(raw, False)
    cross_scores, first = direct(raw, True)
    for scores in (main_scores, cross_scores):
        for model in MODELS:
            for k in ((4, 8) if scores is main_scores else (8,)):
                print(model, k, "heldout, forced, mixed, spread, centered", *aggregate(scores, model, k))
        print("q* =", crossing(scores))
    print("cross first =", first)
    compare_files(plates, main_scores, cross_scores, first)


if __name__ == "__main__":
    main()
