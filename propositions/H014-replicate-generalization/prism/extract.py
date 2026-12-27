"""Verify the pinned Broad PRISM release and select panels by identifiers and completeness."""
import argparse
import csv
import hashlib
import io
import math
import re
import statistics
import urllib.request
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "data/raw/tier1_fulltext/H014-prism"
PROTOCOL = "9eeab157e69e144b5c00c736c092b9d9a8ebbe9709f31fa162dddfb8adce9cbf"
FILES = {
    "readme.txt": (20237700, "309310719fd96580d8f211ca12d501f6624c245b268aa29d8a5286b411f0c63f"),
    "logfold-change.csv": (20237703, "b15c36e90d9cccbd7caaa21c0c2b910cbadf6c4416457e781650f03412703f13"),
    "primary-mfi.csv": (20237706, "a97166f56122b417e2d658c324e2782bde29172144c9bc71b0bf1b25fb389a77"),
    "replicate-treatment-info.csv": (20237712, "00a6021d06c28c18035fbea9539499c8032b89c80fc2a9aef544e83114600fdf"),
    "cell-line-info.csv": (20237718, "c17174f48264fea0adb3eb4b2b1f2daf61b83999b0db6e4965338e3bd6a9fde2"),
    "pooling-info.csv": (20237721, "e25f81ebd90d01f7f770fb5ea5ce3115c4e2a71e80a437449c92f7c5d53b8a85"),
}
# GP_Supplementary_Table_S3, column G. Match literal normalized names, not aliases.
EXCLUDE = set("A375 HCT15 MHHES1 C32 A549 SW620 U2OS PC14 SNUC2B HT29".split())


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def verify(folder, download=False):
    require(digest((HERE / "protocol.md").read_text(encoding="utf8")) == PROTOCOL, "PRISM protocol changed")
    for suffix, (file_id, expected) in FILES.items():
        path = folder / ("primary-screen-" + suffix)
        if download and not path.exists():
            folder.mkdir(exist_ok=True, parents=True)
            with urllib.request.urlopen(f"https://ndownloader.figshare.com/files/{file_id}", timeout=150) as response:
                payload = response.read()
            require(hashlib.sha256(payload).hexdigest() == expected, f"Unexpected download for {suffix}")
            path.write_bytes(payload)
            del payload
        require(hashlib.sha256(path.read_bytes()).hexdigest() == expected, f"File mismatch for {suffix}")


def table(folder, name):
    with (folder / f"primary-screen-{name}.csv").open(encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle)


def matrix(folder, name, valid):
    """Stream only eligible rows. Index the original column names without transposing."""
    with (folder / f"primary-screen-{name}.csv").open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        require(header[0] == "" and len(set(header)) == len(header), f"{name} column names")
        rows, seen = {}, set()
        for row in reader:
            require(len(row) == len(header) and row[0] not in seen, f"{name} invalid row")
            seen.add(row[0])
            if row[0] in valid:
                rows[row[0]] = row[1:]
        require(rows.keys() == valid, f"{name} missing eligible lines")
    return {col: i for i, col in enumerate(header[1:])}, rows, len(seen)


def cell_ids(folder):
    all_rows = list(table(folder, "cell-line-info"))
    passing = [r for r in all_rows if r["passed_str_profiling"] == "TRUE" and r["row_name"] == r["depmap_id"]]
    pool = {r["row_name"]: r for r in table(folder, "pooling-info") if r["screen_id"] == "HTS"}
    names = {r["row_name"]: re.sub("[^A-Z0-9]", "", r["ccle_name"].split("_")[0].upper()) for r in passing}
    require(len(names) == len(passing) and all(pool[c]["passed_str_profiling"] == "TRUE" for c in names),
            "Inconsistent cell metadata")
    return sorted((c for c in names if names[c] not in EXCLUDE), key=lambda c: digest("H014P:cell:" + c)), len(names)


def drug_keys(row):
    return row["name"].casefold(), "-".join(row["broad_id"].split("-")[:2]), row["smiles"]


def treatments(folder, columns):
    rows = list(table(folder, "replicate-treatment-info"))
    ids = {r["column_name"] for r in rows}
    require(len(ids) == len(rows) and columns.keys() <= ids, "Treatment lookup")
    wells, controls = defaultdict(list), defaultdict(list)
    for r in rows:
        if r["screen_id"] != "HTS":
            continue
        if r["perturbation_type"] == "vehicle_control":
            controls[r["detection_plate"]].append(r["column_name"])
        if r["perturbation_type"] == "experimental_treatment" and Decimal(r["dose"]) == Decimal("2.5"):
            wells[r["compound_plate"], r["well"]].append(r)
    triples = []
    for (plate, well), group in sorted(wells.items()):
        group = sorted(group, key=lambda r: r["detection_plate"])
        if [r["detection_plate"] for r in group] != [plate + f"_X{i}" for i in (1, 2, 3)]:
            continue
        if not all(r["column_name"] in columns for r in group):
            continue
        tags = {(r["broad_id"], r["name"], r["smiles"]) for r in group}
        if len(tags) != 1 or any(x in ("", "NA") for x in next(iter(tags))):
            continue
        triples.append(group)
    counts = [Counter(keys) for keys in zip(*(drug_keys(t[0]) for t in triples))]
    plates = defaultdict(list)
    for t in triples:
        if all(c[k] == 1 for c, k in zip(counts, drug_keys(t[0]))):
            plates[t[0]["compound_plate"]].append(t)
    for drugs in plates.values():
        drugs.sort(key=lambda t: digest("H014P:drug:" + t[0]["broad_id"]))
    return plates, controls, (len(rows), len(wells), len(triples), sum(map(len, plates.values())))


def panel_list(plates):
    for plate, drugs in sorted(plates.items()):
        for i in range(len(drugs) // 26):
            yield ("main" if not i else "extension"), (plate if not i else f"{plate}-{i+1:02}"), drugs[i*26:i*26+26]
    if len(plates) == 13 and min(map(len, plates.values())) >= 2:
        yield "cross", "cross", [t for plate in sorted(plates) for t in plates[plate][:2]]


def numeric(value):
    return float(value) if value not in ("NA", "") else math.nan


def select(folder):
    """Return compact numerical panels. No raw matrices are written to the repository."""
    import numpy as np
    cells, passing = cell_ids(folder)
    index, rows, count = matrix(folder, "logfold-change", set(cells))
    plates, controls, coverage = treatments(folder, index)
    require((count, len(index), passing, len(cells)) == (578, 14081, 568, 559), "Cell or column universe changed")
    require(coverage[:2] == (17058, 3947), "Treatment universe changed")
    values = np.array([[numeric(v) for v in rows[c]] for c in cells])
    del rows
    raw_ids = set()
    panels = {}
    for design, panel, drugs in panel_list(plates):
        columns = [[index[t[i]["column_name"]] for t in drugs] for i in range(3)]
        # axes: cell, replicate, drug
        x = values[:, columns]
        keep = np.isfinite(x).all(axis=(1, 2))
        names = [c for c, ok in zip(cells, keep) if ok]
        panels[design, panel] = names, x[keep], drugs
        if design == "main":
            raw_ids.update(names)
    del values
    mfi_index, raw, _ = matrix(folder, "primary-mfi", raw_ids)
    divisors = {}
    for (design, panel), (names, x, drugs) in list(panels.items()):
        if design != "main":
            continue
        y = np.full_like(x, np.nan)
        for i, cell in enumerate(names):
            row = raw[cell]
            for j in range(3):
                plate = drugs[0][j]["detection_plate"]
                key = cell, plate
                if key not in divisors:
                    ctrl = [numeric(row[mfi_index[c]]) for c in controls[plate]]
                    ctrl = [v for v in ctrl if math.isfinite(v) and v > 0]
                    divisors[key] = statistics.median(ctrl) if len(ctrl) >= 16 else math.nan
                divisor = divisors[key]
                for k, t in enumerate(drugs):
                    val = numeric(row[mfi_index[t[j]["column_name"]]])
                    if val > 0 and math.isfinite(val) and divisor > 0:
                        y[i, j, k] = math.log2(val/divisor)
        blocks = len(names)//10
        valid = np.isfinite(y[:10*blocks]).reshape(blocks, 10, 3, 26).all(axis=(1, 2, 3))
        # The post-hoc MFI weight check regroups after removing the held-out
        # cells. Preserve complete tails for that step, never for scoring.
        use = np.r_[np.repeat(valid, 10), np.isfinite(y[10*blocks:]).all(axis=(1, 2))]
        kept = [c for c, flag in zip(names, use) if flag]
        for arm, matrix_values in (("mfi", y), ("common", x)):
            panels[arm, panel] = kept, matrix_values[use], drugs
    return panels, coverage


def manifest(panels, coverage):
    stream = io.StringIO()
    out = csv.writer(stream, lineterminator="\n")
    out.writerow(["design", "panel", "complete", "blocks", "used", "members_sha256", "drugs_sha256"])
    for (design, panel), (names, _, drugs) in sorted(panels.items()):
        take = len(names)//10*10
        out.writerow([design, panel, len(names), take//10, take, digest("\n".join(names[:take])),
                      digest("\n".join(t[0]["broad_id"] for t in drugs))])
    distinct = [len({cell for (d, _), (names, _, _) in panels.items() if d == arm
                     for cell in names[:len(names)//10*10]}) for arm in ("main", "extension")]
    return stream.getvalue(), ("metadata_rows,positions,triples,unique,main_cells,extension_cells\n" +
                               ",".join(map(str, (*coverage, *distinct))) + "\n")


def save(filename, text, check):
    target = HERE / filename
    if check:
        require(target.read_text(encoding="utf-8") == text, f"{filename} differs")
    else:
        target.write_text(text, encoding="utf-8", newline="\n")


def inputs(folder, check, download=False):
    verify(folder, download)
    panels, coverage = select(folder)
    for name, data in zip(("panels.csv", "coverage.csv"), manifest(panels, coverage)):
        save(name, data, check)
    print("PRISM selection", coverage, "main cells per panel",
          {p: len(v[0]) for (d, p), v in panels.items() if d == "main"}, flush=True)
    return panels


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    inputs(args.source, args.check, args.download)
