"""Extract matched, structurally complete GDSC panels. Only the v8.5 fixed XLSX schema is accepted."""
import argparse
import collections
import csv
import hashlib
import io
import math
import re
import urllib.request
import xml.etree.ElementTree as ET
from decimal import Decimal, localcontext
from pathlib import Path
from statistics import median
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "data/raw/tier1_fulltext/H014-external"
BASE = "https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/"
HASHES = {1: "837b0686500fde75179e490de08f034abd9f882d8b0253d637bafe83e156dafd",
          2: "f950a7027be265f8a7a74220a27fd18cbd368485349bd8c2048e88bb1cd07560"}
EXCLUDE = set("753608 906830 905937 906793 905949 905939 908134 905962 909740 909776".split())
HEADER = "DATASET NLME_RESULT_ID NLME_CURVE_ID COSMIC_ID CELL_LINE_NAME SANGER_MODEL_ID TCGA_DESC DRUG_ID DRUG_NAME PUTATIVE_TARGET PATHWAY_NAME COMPANY_ID WEBRELEASE MIN_CONC MAX_CONC LN_IC50 AUC RMSE Z_SCORE".split()


def check(ok, why):
    if not ok:
        raise ValueError(why)


def table(path):
    # Stream unfragmented row elements from the pinned, single-sheet Excel export.
    with ZipFile(path) as z:
        strings = ["".join(e.itertext()) for e in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        check(strings[:19] == HEADER, "Header dictionary changed")
        with z.open("xl/worksheets/sheet1.xml") as src:
            tail = b""
            while True:
                block = src.read(1 << 20)
                if not block:
                    break
                rows = (tail + block).split(b"</row>")
                tail = rows.pop()
                for part in rows:
                    values = [""] * 19
                    for cell, kind, value in re.findall(rb'<c r="([A-S])\d+" t="([sn])"><v>([^<]+)</v>', part):
                        values[cell[0]-65] = strings[int(value)].strip() if kind == b"s" else value.decode()
                    if values == HEADER:
                        continue
                    check(all(values[i] for i in (0, 2, 7, 8, 13, 14, 15, 16)), f"Missing values {values}")
                    yield values
            check(tail.strip().endswith(b"</worksheet>"), "Worksheet truncated")


def load(path, i):
    check(hashlib.sha256(path.read_bytes()).hexdigest() == HASHES[i], "Wrong public file hash")
    drugs, sid, cos = [collections.defaultdict(set) for _ in range(3)]
    rows = {}
    n = 0
    for r in table(path):
        n += 1
        check(r[0] == f"GDSC{i}", "Wrong dataset")
        name, cell, cid = r[8], r[5], r[3]
        drugs[name].add(r[7])
        if cid in EXCLUDE or not cell.startswith("SIDM") or not cid.isdigit():
            continue
        sid[cell].add(cid)
        cos[cid].add(cell)
        key = (name, cell, cid)
        # Preserve decimal endpoints exactly. Prediction columns remain binary floats.
        item = (r[2], r[7], Decimal(r[13]), Decimal(r[14]), float(r[15]), float(r[16]))
        check(all(map(math.isfinite, item[2:])), "Nonfinite data")
        rows[key] = item if key not in rows else None
    valid = {k: r for k, r in rows.items() if r is not None and len(drugs[k[0]]) == 1
             and len(sid[k[1]]) == 1 and len(cos[k[2]]) == 1}
    print(i, n, "source rows", len(valid), "unique valid rows", flush=True)
    return valid, n


def select(keys):
    by_drug = collections.defaultdict(set)
    for name, sid, cid in keys:
        by_drug[name].add((sid, cid))
    drugs = sorted(by_drug, key=lambda x: (-len(by_drug[x]), x))[:26]
    cells = sorted(set.intersection(*(by_drug[d] for d in drugs))) if drugs else []
    return drugs, cells, len(by_drug)


def range_audit(a, b, shared, panel):
    """Compare reported endpoints, including a scale-invariant span check."""
    counts, ratios = io.StringIO(), io.StringIO()
    out = csv.writer(counts, lineterminator="\n")
    stats = csv.writer(ratios, lineterminator="\n")
    out.writerow("scope,drugs,pairs,rtol,min_match,max_match,both_match,span_match,rescalable".split(","))
    stats.writerow("scope,median_min2_min1,median_max2_max1,median_span1,median_span2,median_span2_span1".split(","))
    with localcontext() as ctx:
        ctx.prec = 60
        for label, keys in (("shared", shared), ("panel", panel)):
            for same_id in (False, True):
                scope = label + ("_id" if same_id else "")
                selected = [k for k in keys if not same_id or a[k][1] == b[k][1]]
                n = len({k[0] for k in selected})
                rows = [(*a[k][2:4], *b[k][2:4]) for k in selected]
                check(all(0 < u < v and 0 < x < y for u, v, x, y in rows), "Nonpositive or unordered limits")
                measures = [(x/u, y/v, v/u, y/x, y*u/(x*v)) for u, v, x, y in rows]
                stats.writerow([scope, *(f"{median(col):.10f}" for col in zip(*measures))])
                for tol in ("0", "0.000001", "0.01", "0.1"):
                    t = 1 - Decimal(tol)
                    mins = maxes = both = spans = scaled = 0
                    for u, v, x, y in rows:
                        low = min(u, x) >= t*max(u, x)
                        high = min(v, y) >= t*max(v, y)
                        mins += low
                        maxes += high
                        both += low and high
                        # A common multiplier for this pair must lie in both
                        # [t*x/u, x/(t*u)] and [t*y/v, y/(t*v)].
                        lo, hi = sorted((x*v, y*u))
                        spans += lo >= t*hi
                        scaled += lo >= t*t*hi
                    out.writerow([scope, n, len(rows), tol, mins, maxes, both, spans, scaled])
    return {"ranges.csv": counts.getvalue(), "ratios.csv": ratios.getvalue()}


def extract(folder, download):
    tables = []
    for i, digest in HASHES.items():
        file = folder / f"GDSC{i}_fitted_dose_response_27Oct23.xlsx"
        if not file.exists() and download:
            with urllib.request.urlopen(BASE + file.name, timeout=160) as reply:
                blob = reply.read()
            check(hashlib.sha256(blob).hexdigest() == digest, "Download hash mismatch")
            folder.mkdir(parents=True, exist_ok=True)
            file.write_bytes(blob)
        tables.append(load(file, i))
    (a, n), (b, m) = tables
    data, summary = io.StringIO(), io.StringIO()
    out = csv.writer(data, lineterminator="\n")
    counts = csv.writer(summary, lineterminator="\n")
    out.writerow("scope,model,cosmic,drug1,drug2,ln1,ln2,auc1,auc2".split(","))
    counts.writerow("scope,source1,source2,valid1,valid2,shared_names,selected_names,complete_models".split(","))
    shared = [k for k in a if k in b and a[k][0] != b[k][0]]
    strict = [k for k in shared if a[k][2:4] == b[k][2:4]]
    for label, keys in (("shared", shared), ("same_range", strict)):
        drugs, cells, num = select(keys)
        if label == "shared":
            panel = [(d, sid, cid) for sid, cid in cells for d in drugs]
        counts.writerow([label, n, m, len(a), len(b), num, len(drugs), len(cells)])
        print(label, num, len(drugs), len(cells))
        for sid, cid in cells:
            for d in drugs:
                x, y = a[d, sid, cid], b[d, sid, cid]
                out.writerow([label, sid, cid, x[1], y[1], x[4], y[4], x[5], y[5]])
    return {"panel.csv": data.getvalue(), "counts.csv": summary.getvalue(),
            **range_audit(a, b, shared, panel)}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", type=Path, default=SOURCE)
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    for fname, contents in extract(args.source, args.download).items():
        target = (args.source if fname == "panel.csv" else HERE) / fname
        if args.check:
            check(target.read_text(encoding="utf8") == contents, f"{fname} differs")
        else:
            target.write_text(contents, encoding="utf8", newline="\n")
