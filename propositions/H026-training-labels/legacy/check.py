"""Audit the four S3D columns against public, already aggregated tables."""
import argparse
import csv
import gzip
import hashlib
from pathlib import Path
import sys

from coverage_table import require, totals

BASE = Path(__file__).resolve().parent
ROOT = BASE.parents[2] / "data/raw/tier1_fulltext"
SAMPLES = [f"GSM{i}" for i in (*range(7033897, 7033925, 2), *range(7033925, 7033949))]
PANEL_D = [f"GSM{i}" for i in range(7033932, 7033948)]


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def reference():
    sys.path.insert(0, str(BASE.parents[1] / "H024-later-evidence"))
    from evidence import sheet
    sys.path.pop(0)
    sys.path.insert(0, str(BASE.parent))
    from extract import PANELS
    sys.path.pop(0)
    ids = PANELS["S3D"]
    table = sheet(ROOT / "H025/maz4.xlsx", 1, "Sheet1")
    selected = {}
    for i, r in enumerate(table, 1):
        if i in ids:
            require(r["W"] == "0" and r["AB"] == "NA", "S4")
            selected[i] = r["B"], int(float(r["C"])), r["G"]
        if i == max(ids):
            break
    table = list(sheet(ROOT / "H024/annotation.xlsx", 1, "sites"))[1:]
    sites = {(r["A"], int(r["B"]), r["C"]): r for r in table}
    require(len(sites) == len(table) == 1308, "supplement 6")
    targets = [selected[i] for i in ids]
    require([int(float(sites[k]["F"])) for k in targets] == [311, 242, 160, 128], "panel order")
    return sites, targets


def verify_tables(rows, sources):
    sys.path.insert(0, str(BASE.parents[1] / "H024-later-evidence"))
    from freeze import frozen
    sys.path.pop(0)
    for r in sources:
        path = ROOT / r["file"]
        require(hashlib.sha256(path.read_bytes()).hexdigest() == r["sha256"], path)
    cache = ROOT / "H026/legacy"
    geo = gzip.open(cache / "224836.soft.gz", "rt", encoding="utf8").read()
    inputs = {}
    for item in geo.split("^SAMPLE = ")[1:]:
        lines = item.splitlines()
        links = [x.split(" = ")[1] for x in lines if x.startswith("!Sample_supplementary_file")
                 and "_input_" in x.lower() and x.endswith(".rds.gz")]
        if not links:
            continue
        require(len(links) == 1 and "in house R-script" in item, "sample metadata")
        inputs[lines[0]] = links[0].replace("ftp://", "https://")
        panel = any("cell line: " + x in item for x in ("FW10388", "FW10389", "FW10386", "FW5737"))
        require(panel == (lines[0] in PANEL_D), "panel D samples")
    require(sorted(inputs) == SAMPLES, "GEO inputs")
    require(inputs == {Path(r["file"]).name.split(".")[0]:r["url"] for r in sources
                       if r["file"].endswith(".rds.gz")}, "GEO files")
    sites, targets = reference()
    _, index = frozen(ROOT)
    require(all(k[:2] not in index for k in targets), "EpiNano shared centers")
    targets = [(*k, sites[k]["K"]) for k in targets]
    for name, expected in rows.items():
        require(totals(cache / (name + ".rds.gz"), targets) == expected, name)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="read-only, also the default")
    parser.add_argument("--verify-local", action="store_true")
    args = parser.parse_args()
    raw = read(BASE / "coverage.csv")
    require([r["input"] for r in raw] == SAMPLES, "input series")
    rows = {r["input"]: [int(r[f"s3d{i}"]) for i in range(1, 5)] for r in raw}
    require(all(min(row) >= 0 and 255 not in row for row in rows.values()), "coverage bounds")
    for names, passed, full in [(SAMPLES, [31, 27, 35, 33], 25), (PANEL_D, [15, 13, 16, 16], 13)]:
        flags = [[v >= 255 for v in rows[name]] for name in names]
        require(list(map(sum, zip(*flags))) == passed, "per-column totals")
        require(sum(map(all, flags)) == full and all(map(any, flags)), "sample counts")
        print(f"{len(names)} inputs: {passed}, {sum(passed)}/{4*len(names)}, all four: {full}")
    sources = read(BASE / "sources.csv")
    require(len(sources) == len({r["file"] for r in sources}) == 45, "sources")
    if args.verify_local:
        verify_tables(rows, sources)
        print("GSE224836, S3D/S4, supplement 6 and EpiNano verified")


if __name__ == "__main__":
    main()
