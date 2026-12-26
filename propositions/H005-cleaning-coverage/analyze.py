"""Audit published aggregates. Never execute notebook cells or read measurements."""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import re
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
RESULTS = HERE / "results"
REV = "ad82d12bdc5a10b20e5a294c6be4478221339ac7"
HASHES = {
    "ChEMBL32_OverlappingIC50s-paper.ipynb": "245b7cb5ae9a543909fb6ed4b92dc6593b29faa3eeea09a989ca7087a989218d",
    "datasets/IC50_datasets.yaml": "43e249afacbad5b616d0e6dbac866a5b4a5a55e02b7edc2acc885118544225d1",
    "datasets/Ki_datasets.yaml": "24f4e8a343c75422a26a1823767208b23fbb4571c6426bb53c02442d996cffe8",
}
MCC = ("mcc5", "mcc6", "mcc7")
BASE = ("assay_pairs", "points", "r2", "tau", "mae", "gt03", "gt10")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(name):
    with (DATA / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def table(header, rows):
    buf = io.StringIO()
    out = csv.writer(buf, lineterminator="\n")
    out.writerow(header)
    out.writerows(rows)
    return buf.getvalue()


def catalog_counts(text, kind):
    # Constrained to the two exact catalog revisions. Count entries per object.
    blocks = re.split(r"^  (CHEMBL\d+-\d+):\s*$", text, flags=re.M)
    ids = blocks[1::2]
    require(len(ids) == len(set(ids)) == text.count("num_points:") > 0, kind)
    groups = defaultdict(list)
    for dataset, block in zip(ids, blocks[2::2]):
        target = dataset.split("-")[0]
        require(f"/{target}/" in block and f"activity_type: {kind}" in block, dataset)
        groups[target].append(int(re.search(r"num_points: (\d+)", block)[1]))
    counts = Counter((len(v), sum(x >= 500 for x in v)) for v in groups.values())
    return [(kind, n, k, count) for (n, k), count in sorted(counts.items())]


def extract(folder, published):
    def load(name):
        data = (folder / name).read_bytes()
        require(hashlib.sha256(data).hexdigest() == HASHES[name], f"Wrong snapshot: {name}")
        return data.decode()

    cells = json.loads(load("ChEMBL32_OverlappingIC50s-paper.ipynb"))["cells"]
    # The label MAE is ambiguous. Check the implementation as text, without
    # executing it. These definitions also justify the rounding bounds below.
    metric_code = "".join(cells[4]["source"]).partition("def show_comparison_paper(")[2]
    for fragment in ("median_absolute_error(xp,yp):.2f", "delts = np.abs(xp - yp)",
                     "npts = len(delts)", "frac1 = sum(delts > 0.3) / npts",
                     "frac2 = sum(delts > 1) / npts", "{frac1:.2f}", "{frac2:.2f}"):
        require(fragment in metric_code, f"Metric definition missing: {fragment}")

    def output(i):
        return "".join("".join(o.get("text", [])) for o in cells[i]["outputs"])

    observed, counts = [], []
    for r in published:
        i = int(r["cell"])
        require("show_comparison_paper(" in "".join(cells[i]["source"]), f"Metric call missing: {i}")
        text = output(i)
        metrics = re.search(
            r"(\d+) assay pairs.*?R2=([-.\d]+).*?Kendall Tau=([.\d]+), MAE=([.\d]+)\s+"
            r"(\d+) points.*?0\.3: ([.\d]+), fraction > 1\.0: ([.\d]+)", text, re.S)
        require(metrics, f"Missing output {i}")
        pairs, r2, tau, mae, n, lo, hi = metrics.groups()
        scores = []
        for threshold in (5, 6, 7):
            values = re.search(rf"bin={threshold}: [^\n]*?mcc=([-.\d]+)\s+"
                               r"\[\[(\d+), (\d+)\], \[(\d+), (\d+)\]\]", text)
            require(values, f"Missing counts {i}")
            scores.append(values[1])
            counts.append((i, threshold, *values.groups()[1:]))
        observed.append((i, pairs, n, r2, tau, mae, lo, hi, *scores))
    for r in read("supplement.csv"):
        match = re.search(r"num assay pairs: (\d+), num compound pairs: (\d+)", output(int(r["cell"])))
        require(match and match.groups() == (r["assay_pairs"], r["points"]), f"S1 {r}")
    catalog = []
    for kind in ("IC50", "Ki"):
        catalog.extend(catalog_counts(load(f"datasets/{kind}_datasets.yaml"), kind))
    return {
        "saved.csv": table(("cell", *BASE, *MCC), observed),
        "counts.csv": table(("cell", "threshold", "a", "b", "c", "d"), counts),
        "catalog.csv": table(("readout", "entries_per_object", "entries_ge500", "objects"), catalog),
    }


def catalog_summary(rows, kind):
    total = unique = kept = retained = 0
    for r in rows:
        if r["readout"] != kind:
            continue
        entries, ge, mult = (int(r[k]) for k in ("entries_per_object", "entries_ge500", "objects"))
        require(0 <= ge <= entries and mult > 0 and entries > 0, r)
        total += entries * mult
        unique += mult
        kept += ge * mult
        retained += int(ge > 0) * mult
    return total, unique, kept, retained


def compatible_counts(total, printed):
    """All integer counts that can give a stored two-decimal fraction."""
    require(total > 0, "Missing point denominator")
    counts = [k for k in range(total + 1) if f"{k/total:.2f}" == printed]
    require(counts, f"No integer count consistent with {printed} and N={total}")
    return counts[0], counts[-1]


def rounding_bounds(before, after):
    """Published default IC50 margins. A drop is loose minus strict, in pp."""
    n, m = int(before["points"]), int(after["points"])
    rows = []
    for metric in ("gt03", "gt10"):
        a, b = compatible_counts(n, before[metric])
        c, d = compatible_counts(m, after[metric])
        lower = Fraction(a, n) - Fraction(d, m)
        upper = Fraction(b, n) - Fraction(c, m)
        rows.append((before["readout"], before["scope"], metric, n, a, b, m, c, d,
                     str(lower), str(upper), f"{float(100*lower):.6f}", f"{float(100*upper):.6f}"))
    return table(("readout", "scope", "metric", "loose_n", "loose_min", "loose_max",
                  "strict_n", "strict_min", "strict_max", "min_drop_fraction",
                  "max_drop_fraction", "min_drop_pp", "max_drop_pp"), rows)


def analyze(published):
    saved = {r["cell"]: r for r in read("saved.csv")}
    require(len(saved) == len(read("saved.csv")) == len(published) == 10
            and set(saved) == {r["cell"] for r in published}, "Cell mismatch")
    checked = set()
    for r in read("counts.csv"):
        key = (r["cell"], "mcc" + r["threshold"])
        obs = saved[key[0]]
        a, b, c, d = (int(r[k]) for k in "abcd")
        require(key not in checked and min(a,b,c,d) >= 0 and a+b+c+d == int(obs["points"]), key)
        checked.add(key)
        mcc = (a*d - b*c) / math.sqrt((a+b)*(a+c)*(b+d)*(c+d))
        require(f"{mcc:.2f}" == obs[key[1]], key)
    require(checked == {(i, m) for i in saved for m in MCC}, "Missing MCC comparisons")
    require(len(read("supplement.csv")) == 8 and read("supplement.csv")[1] ==
            {"cell": "56", "assay_pairs": saved["9"]["assay_pairs"], "points": saved["9"]["points"]},
            "Table S1 baseline")
    diffs, comparisons = [], []
    indexed = {(r["readout"], r["scope"], r["curation"]): r for r in published}
    require(len(indexed) == 10, "Duplicate comparison group")
    for (kind, scope, stage), r in indexed.items():
        obs = saved[r["cell"]]
        for row in (r, obs):
            require(0 <= float(row["gt10"]) <= float(row["gt03"]) <= 1,
                    f"Non-nested thresholds in cell {r['cell']}")
        for metric in BASE + MCC:
            if float(r[metric]) != float(obs[metric]):
                diffs.append((kind, scope, stage, r["cell"], metric, r[metric], obs[metric]))
        if stage == "min":
            continue
        before = indexed[kind, scope, "min"]
        values = [f'{100*int(r[k])/int(before[k]):.3f}' for k in ("points","assay_pairs")]
        for k, factor in [("tau",1),("mae",1),("gt03",100),("gt10",100)]:
            values.append(f"{factor*(float(r[k])-float(before[k])):+.2f}")
        comparisons.append((kind, scope, stage, *values))
    summaries = [(kind, *catalog_summary(read("catalog.csv"), kind)) for kind in ("IC50","Ki")]
    return {
        "rounding_bounds.csv": rounding_bounds(indexed["IC50", "default", "min"],
                                               indexed["IC50", "default", "max"]),
        "coverage.csv": table(("readout","scope","curation","points_pct","assay_pairs_pct",
                               "delta_tau","delta_mae","delta_gt03_pp","delta_gt10_pp"), comparisons),
        "differences.csv": table(("readout","scope","curation","cell","metric","paper","saved"), diffs),
        "objects.csv": table(("readout","entries","unique_objects","entries_ge500","objects_ge500"),summaries)
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Compare without writing any files")
    parser.add_argument("--source", type=Path, help=f"Existing local copy of author repository at {REV}")
    args = parser.parse_args()
    published = read("published.csv")
    if args.source:
        for name, expected in extract(args.source, published).items():
            require((DATA / name).read_text(encoding="utf-8") == expected, f"Source changed: {name}")
        print("Notebook metric definitions, saved output, catalogs and 8 Table S1 count pairs verified.")
    for name, expected in analyze(published).items():
        path = RESULTS / name
        if args.check:
            require(path.read_text(encoding="utf-8") == expected, f"Changed: {name}")
        else:
            RESULTS.mkdir(exist_ok=True)
            path.write_text(expected, encoding="utf-8", newline="\n")
        print(name, len(expected.splitlines()) - 1)
    print("30 saved matrices checked. Object-weighted error: not identifiable from these aggregates.")


if __name__ == "__main__":
    main()
