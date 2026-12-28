"""Freeze anonymous strata and decisions using only H023 inputs. No later labels."""
import argparse
from collections import defaultdict
import csv
import hashlib
from io import StringIO
from math import fsum
from pathlib import Path
import runpy
import sys
import zipfile

BASE = Path(__file__).resolve().parent
OLD = BASE.parent / "H023-known-sites"
METRICS = runpy.run_path(str(OLD / "metrics.py"))
require, band = METRICS["require"], METRICS["band"]
RULES = ("primary", "positive", "strict", "depth5", "depth1", "reverse", "wt")
CUTS = dict.fromkeys(RULES, 10) | {"depth5": 5, "depth1": 1}
FIELDS = ("id", "old", "context", "lower", *RULES)


def csv_bytes(rows, fields):
    buf = StringIO(newline="")
    out = csv.DictWriter(buf, fieldnames=fields, lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
    return buf.getvalue().encode("utf8")


def strata(row):
    return row["context"], row["lower"]


def decisions(scores, depth):
    k, w = scores[:3], scores[3:]
    gap = min(w) - max(k)
    return [int(depth >= d and gap > g) for d, g in
            ((10, .10), (10, 0), (10, .20), (5, .10), (1, .10))] + [
                int(depth >= 10 and min(k) - max(w) > .10), 0]


def make_rows(positions):
    rows = []
    eligible = defaultdict(list)
    for i, (old, context, scores, depth) in enumerate(positions, 1):
        flags = [0]*len(RULES) if old else decisions(scores, depth)
        row = dict(id=i, old=int(old), context=context, lower=band(depth), **dict(zip(RULES, flags)))
        rows.append(row)
        if not old and depth >= 10:
            eligible[strata(row)].append((-fsum(scores[3:])/3, i))
    for group in eligible.values():
        n = sum(rows[i-1]["primary"] for _, i in group)
        for _, i in sorted(group)[:n]:
            rows[i-1]["wt"] = 1
    return rows


def from_source(root):
    sys.path.insert(0, str(OLD))
    try:
        h23 = runpy.run_path(str(OLD / "extract.py"))
    finally:
        sys.path.pop(0)
    h23["verify"](root)
    h22 = h23["H22"]
    with (root/"H023/known.txt").open(encoding="utf8") as f:
        old = {(r[0], int(r[1])): r[2] for r in csv.reader(f, delimiter="\t")}
    with zipfile.ZipFile(root / "H021" / h22["ARCHIVE"]) as z:
        samples = [h22["sample"](z, tag) for tag in METRICS["ORDER"]]
    keys = sorted(set.intersection(*(set(s) for s in samples)))
    contexts = {c:i for i,c in enumerate(sorted({k[2] for k in keys}), 1)}
    index, positions = {}, []
    for i, k in enumerate(keys, 1):
        chrom, window, context = k
        loc = chrom, int(window.split(":")[2])
        require(context[2] in "AT" and loc not in index, "center")
        strand = "+" if context[2] == "A" else "-"
        require(old.get(loc, strand) == strand, "strand")
        index[loc] = i, strand, context
        scores, depths = zip(*(s[k] for s in samples))
        positions.append((loc in old, contexts[context], scores, min(depths)))
    rows = make_rows(positions)
    require(len(rows) == 61163 and sum(r["old"] for r in rows) == 369, "H023")
    require(sum(r["primary"] for r in rows) == 206, "primary list")
    return rows, index


def digest(data):
    return hashlib.sha256(data.replace(b"\r\n", b"\n")).hexdigest()


def frozen(root=None):
    folder = BASE / "data"
    for line in (folder / "freeze.sha256").read_text().splitlines():
        sha, filename = line.split()
        require(digest((BASE / filename).read_bytes()) == sha, filename)
    table = (folder / "cohort.csv").read_bytes().replace(b"\r\n", b"\n")
    if root is not None:
        rows, index = from_source(root)
        require(csv_bytes(rows, FIELDS) == table, "cohort changed")
        return rows, index
    reader = csv.DictReader(StringIO(table.decode("utf8")))
    return [{k:int(v) for k,v in r.items()} for r in reader], None


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.check:
        data, _ = frozen(args.source)
    else:
        data, _ = from_source(args.source)
        folder = BASE / "data"
        folder.mkdir(exist_ok=True)
        with (folder / "cohort.csv").open("xb") as f:
            f.write(csv_bytes(data, FIELDS))
        with (folder / "freeze.sha256").open("x", encoding="utf8", newline="") as f:
            for name in ("protocol.md", "freeze.py", "data/cohort.csv"):
                f.write(f"{digest((BASE / name).read_bytes())}  {name}\n")
    print({rule:sum(r[rule] for r in data) for rule in RULES})
